/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "KinematicParcel.H"
#include "forceSuSp.H"
#include "integrationScheme.H"
#include "meshTools.H"
#include "cloudSolution.H"
#include "Map.H"
#include "cellSet.H"
#include "wedgePolyPatch.H"
#include "exactAdvection.H"

// * * * * * * * * * * * * * * Local Functions  * * * * * * * * * * * * * * * //

namespace
{

// Axis of a wedge mesh: a point on it, its direction and the unit radial
// direction of the wedge centre plane (pointing into the mesh). valid = false
// for a mesh without wedge patches.
struct wedgeAxis
{
    bool valid = false;
    Foam::point origin = Foam::Zero;
    Foam::vector axis = Foam::Zero;
    Foam::vector radial = Foam::Zero;

    explicit wedgeAxis(const Foam::polyMesh& mesh)
    {
        using namespace Foam;

        const polyBoundaryMesh& pbm = mesh.boundaryMesh();

        label w1 = -1, w2 = -1;
        forAll(pbm, patchi)
        {
            if (isA<wedgePolyPatch>(pbm[patchi]) && pbm[patchi].size())
            {
                (w1 < 0 ? w1 : w2) = patchi;
            }
        }
        if (w1 < 0 || w2 < 0) return;

        const wedgePolyPatch& p1 = refCast<const wedgePolyPatch>(pbm[w1]);
        const wedgePolyPatch& p2 = refCast<const wedgePolyPatch>(pbm[w2]);

        axis = normalised(p1.axis());

        // The axis is the intersection of the two wedge planes
        const vector n1 = p1.n(), n2 = p2.n();
        const point c1 = p1.faceCentres()[0], c2 = p2.faceCentres()[0];
        const tensor M(n1, n2, axis);
        origin = inv(M) & vector(n1 & c1, n2 & c2, 0);

        radial = normalised(p1.centreNormal() ^ axis);
        const vector toMesh = average(mesh.cellCentres()) - origin;
        if ((toMesh & radial) < 0) radial = -radial;

        valid = true;
    }

    //- Rotate pt about the axis into the wedge centre plane
    Foam::point toCentrePlane(const Foam::point& pt) const
    {
        const Foam::vector v = pt - origin;
        const Foam::scalar za = v & axis;
        return origin + za*axis + Foam::mag(v - za*axis)*radial;
    }
};

} // End anonymous namespace


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class ParcelType>
Foam::label Foam::KinematicParcel<ParcelType>::maxTrackAttempts = 1;

template<class ParcelType>
Foam::boolList Foam::KinematicParcel<ParcelType>::isDegenerateCell_;

template<class ParcelType>
bool Foam::KinematicParcel<ParcelType>::degenerateCellsLoaded_ = false;


// * * * * * * * * * * *  Protected Member Functions * * * * * * * * * * * * //

template<class ParcelType>
void Foam::KinematicParcel<ParcelType>::ensureDegenerateCellsLoaded
(
    const polyMesh& mesh
)
{
    if (degenerateCellsLoaded_)
    {
        return;
    }
    degenerateCellsLoaded_ = true;
    isDegenerateCell_.setSize(mesh.nCells(), false);

    cellSet degenCells
    (
        mesh,
        "degenerateTetCells",
        IOobjectOption::READ_IF_PRESENT,
        IOobjectOption::NO_WRITE
    );

    for (const label celli : degenCells)
    {
        isDegenerateCell_[celli] = true;
    }

    if (degenCells.size())
    {
        Info<< "KinematicParcel: loaded " << degenCells.size()
            << " known-degenerate cells (cellSet degenerateTetCells) for "
            << "the parcel-tracking safeguard." << endl;
    }
}

template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::setCellValues
(
    TrackCloudType& cloud,
    trackingData& td
)
{
    tetIndices tetIs = this->currentTetIndices();

    td.rhoc() = td.rhoInterp().interpolate(this->coordinates(), tetIs);

    if (td.rhoc() < cloud.constProps().rhoMin())
    {
        if (debug)
        {
            WarningInFunction
                << "Limiting observed density in cell " << this->cell()
                << " to " << cloud.constProps().rhoMin() <<  nl << endl;
        }

        td.rhoc() = cloud.constProps().rhoMin();
    }

    td.Uc() = td.UInterp().interpolate(this->coordinates(), tetIs);

    td.muc() = td.muInterp().interpolate(this->coordinates(), tetIs);
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::calcDispersion
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    td.Uc() = cloud.dispersion().update
    (
        dt,
        this->cell(),
        U_,
        d_,
        rho_,
        td.Uc(),
        td.rhoc(),
        td.muc(),
        UTurb_,
        tTurb_,
        tTurbLoc_
    );
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::calcUCorrection
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    typename TrackCloudType::parcelType& p =
        static_cast<typename TrackCloudType::parcelType&>(*this);

    this->UCorrect_ = Zero;

    this->UCorrect_ =
        cloud.dampingModel().velocityCorrection(p, dt);

    this->UCorrect_ +=
        cloud.packingModel().velocityCorrection(p, dt);

}


template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::cellValueSourceCorrection
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    td.Uc() += cloud.UTrans()[this->cell()]/massCell(td);
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::calc
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt
)
{
    // Define local properties at beginning of time step
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    const scalar np0 = nParticle_;
    const scalar mass0 = mass();

    // Reynolds number
    const scalar Re = this->Re(td);


    // Sources
    //~~~~~~~~

    // Explicit momentum source for particle
    vector Su = Zero;

    // Linearised momentum source coefficient
    scalar Spu = 0.0;

    // Momentum transfer from the particle to the carrier phase
    vector dUTrans = Zero;


    // Motion
    // ~~~~~~

    // Calculate new particle velocity
    this->U_ =
        calcVelocity(cloud, td, dt, Re, td.muc(), mass0, Su, dUTrans, Spu); //add kappa for the diffusion implementation

    this->U_ += this->UCorrect_;

    // Accumulate carrier phase source terms
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    if (cloud.solution().coupledU())
    {
        // Update momentum transfer
        cloud.UTrans()[this->cell()] += np0*dUTrans;

        // Update momentum transfer coefficient
        cloud.UCoeff()[this->cell()] += np0*Spu;
    }
}


template<class ParcelType>
template<class TrackCloudType>
const Foam::vector Foam::KinematicParcel<ParcelType>::calcVelocity
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar dt,
    const scalar Re,
    const scalar mu,
    const scalar mass,
    const vector& Su,
    vector& dUTrans,
    scalar& Spu
) const
{
    const typename TrackCloudType::parcelType& p =
        static_cast<const typename TrackCloudType::parcelType&>(*this);
    typename TrackCloudType::parcelType::trackingData& ttd =
        static_cast<typename TrackCloudType::parcelType::trackingData&>(td);

    const typename TrackCloudType::forceType& forces = cloud.forces();


    //Pseudo-random motion of smaller particles due to diffusion
    //First the shifting, then the computation of velocity

    //Pseudo-Diffusion coefficient calculation
    //D = kappa*cloud.constProps().D0()*p.d()**beta

    //while (p inside the domain){    ---> checks if the random movement didn't move the particle outside the domain
    //  p.positions += sqrt(D*dt)*normDistr(0,1)
    //}

    // Momentum source due to particle forces
    const forceSuSp Fcp = forces.calcCoupled(p, ttd, dt, mass, Re, mu);
    const forceSuSp Fncp = forces.calcNonCoupled(p, ttd, dt, mass, Re, mu);
    const scalar massEff = forces.massEff(p, ttd, mass);

    /*
    // Proper splitting ...
    // Calculate the integration coefficients
    const vector acp = (Fcp.Sp()*td.Uc() + Fcp.Su())/massEff;
    const vector ancp = (Fncp.Sp()*td.Uc() + Fncp.Su() + Su)/massEff;
    const scalar bcp = Fcp.Sp()/massEff;
    const scalar bncp = Fncp.Sp()/massEff;

    // Integrate to find the new parcel velocity
    const vector deltaUcp =
        cloud.UIntegrator().partialDelta
        (
            U_, dt, acp + ancp, bcp + bncp, acp, bcp
        );
    const vector deltaUncp =
        cloud.UIntegrator().partialDelta
        (
            U_, dt, acp + ancp, bcp + bncp, ancp, bncp
        );
    const vector deltaT = deltaUcp + deltaUncp;
    */

    // Shortcut splitting assuming no implicit non-coupled force ...
    // Calculate the integration coefficients
    const vector acp = (Fcp.Sp()*td.Uc() + Fcp.Su())/massEff;
    const vector ancp = (Fncp.Su() + Su)/massEff;
    const scalar bcp = Fcp.Sp()/massEff;

    // Integrate to find the new parcel velocity
    const vector deltaU = cloud.UIntegrator().delta(U_, dt, acp + ancp, bcp);
    const vector deltaUncp = ancp*dt;
    const vector deltaUcp = deltaU - deltaUncp;

    // Calculate the new velocity and the momentum transfer terms
    vector Unew = U_ + deltaU;

    dUTrans -= massEff*deltaUcp;

    Spu = dt*Fcp.Sp();

    // Apply correction to velocity and dUTrans for reduced-D cases
    const polyMesh& mesh = cloud.pMesh();
    meshTools::constrainDirection(mesh, mesh.solutionD(), Unew);
    meshTools::constrainDirection(mesh, mesh.solutionD(), dUTrans);

    return Unew;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class ParcelType>
Foam::KinematicParcel<ParcelType>::KinematicParcel
(
    const KinematicParcel<ParcelType>& p
)
:
    ParcelType(p),
    active_(p.active_),
    typeId_(p.typeId_),
    nParticle_(p.nParticle_),
    nParticlesDecayed_(p.nParticlesDecayed_),
    nParcelsDecayed_(p.nParcelsDecayed_),
    d_(p.d_),
    dTarget_(p.dTarget_),
    U_(p.U_),
    rho_(p.rho_),
    age_(p.age_),
    tTurb_(p.tTurb_),
    tTurbLoc_(p.tTurbLoc_),
    UTurb_(p.UTurb_),
    UCorrect_(p.UCorrect_)
{}


template<class ParcelType>
Foam::KinematicParcel<ParcelType>::KinematicParcel
(
    const KinematicParcel<ParcelType>& p,
    const polyMesh& mesh
)
:
    ParcelType(p, mesh),
    active_(p.active_),
    typeId_(p.typeId_),
    nParticle_(p.nParticle_),
    nParticlesDecayed_(p.nParticlesDecayed_),
    nParcelsDecayed_(p.nParcelsDecayed_),
    d_(p.d_),
    dTarget_(p.dTarget_),
    U_(p.U_),
    rho_(p.rho_),
    age_(p.age_),
    tTurb_(p.tTurb_),
    tTurbLoc_(p.tTurbLoc_),
    UTurb_(p.UTurb_),
    UCorrect_(p.UCorrect_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class ParcelType>
template<class TrackCloudType>
bool Foam::KinematicParcel<ParcelType>::move
(
    TrackCloudType& cloud,
    trackingData& td,
    const scalar trackTime
)
{
    auto& p = static_cast<typename TrackCloudType::parcelType&>(*this);
    auto& ttd =
        static_cast<typename TrackCloudType::parcelType::trackingData&>(td);

    ttd.switchProcessor = false;
    ttd.keepParticle = true;

    const cloudSolution& solution = cloud.solution();
    const scalarField& cellLengthScale = cloud.cellLengthScale();
    const scalar maxCo = solution.maxCo();

    // Second-order (midpoint) sub-steps: see below. Off: explicit Euler with
    // the velocity at the start of the sub-step
    const bool midpoint =
        solution.dict().template getOrDefault<bool>("midpointTracking", false);

    // Safeguard against a parcel requiring an excessive (or effectively
    // unbounded) number of sub-cycles to complete its step-fraction, which
    // can happen when the local cell length scale is extremely small
    // relative to the parcel's per-timestep displacement (e.g. very thin
    // near-wall boundary-layer cells). A normal parcel needs roughly
    // 1/maxCo sub-cycles, so this is a generous but finite cap.
    label nSubCycles = 0;
    const label maxSubCycles = 1000;

    // Persistent (this processor, this run) count of how many separate
    // timesteps each parcel has needed forcing by the sub-cycle cap above,
    // keyed by origId(). A parcel that keeps needing forcing timestep after
    // timestep indicates genuinely corrupted tracking state (e.g. the
    // negative stepFraction values seen in practice) rather than a one-off,
    // so it is removed outright rather than left to accumulate further bad
    // state indefinitely.
    static Map<label> nTimesStuck;
    const label maxTimesStuck = 3;

    // Pre-computed, opt-in set of cells with a degenerate (negative/low
    // quality) tet decomposition, read once per run from a "degenerateTetCells"
    // cellSet if the case provides one under constant/polyMesh/sets/ (e.g.
    // built from checkMesh -allGeometry -allTopology's lowQualityTetFaces via
    // topoSet's faceToCell). Empty, with no behaviour change, for any case
    // that doesn't provide this file. A single call to trackToFace() below can
    // loop far longer than its own internal maxNBehind_ cap intends, in cells
    // where inverted tets keep resetting that cap's bookkeeping before it
    // trips - invisible to the sub-cycle cap above, since control never
    // returns from that one call. Checking cell membership here, before
    // tracking into it, avoids ever making that risky call for a cell already
    // known to be degenerate.
    //
    // The load itself is a collective MPI operation (cellSet/IOobject read)
    // and is normally already done by KinematicCloud::evolveCloud() before
    // any parcel reaches move() -- see ensureDegenerateCellsLoaded(). This
    // call is just the (idempotent, single-bool-check) fallback for that.
    ensureDegenerateCellsLoaded(cloud.pMesh());

    while (ttd.keepParticle && !ttd.switchProcessor && p.stepFraction() < 1)
    {
        const bool inDegenerateCell =
            isDegenerateCell_.size() && isDegenerateCell_[p.cell()];

        if (inDegenerateCell || ++nSubCycles > maxSubCycles)
        {
            const label nStuck = ++nTimesStuck(p.origId(), 0);
            const char* reason =
                inDegenerateCell
              ? "is in a known-degenerate cell"
              : "stuck after 1000 sub-cycles";

            if (nStuck >= maxTimesStuck)
            {
                WarningInFunction
                    << "Parcel " << p.origId() << " " << reason
                    << " for the " << nStuck << "th time (position "
                    << p.position() << ", cell " << p.cell() << ", mass "
                    << p.mass() << "). Removing this parcel from the "
                    << "simulation." << endl;
                ttd.keepParticle = false;
                break;
            }

            WarningInFunction
                << "Parcel " << p.origId() << " " << reason
                << " at position " << p.position() << " in cell "
                << p.cell() << " (stepFraction=" << p.stepFraction()
                << ", cellLengthScale=" << cellLengthScale[p.cell()]
                << "). Forcing completion of this timestep for this parcel ("
                << nStuck << " of " << maxTimesStuck
                << " allowed before removal)." << endl;
            p.stepFraction() = 1;
            break;
        }

        // Cache the current position, cell and step-fraction
        const point start = p.position();
        const scalar sfrac = p.stepFraction();

        // On a parcel's first sub-cycle, td's cached muc()/Tc() still hold
        // whatever the previously-processed parcel (elsewhere in the mesh)
        // left behind - setCellValues() below only refreshes them for the
        // *next* sub-cycle, using this sub-cycle's post-move position. Any
        // active displacement force needs them correctly set at *this*
        // parcel's current position before it can be queried below, so
        // force that refresh now, on sub-cycle 1 only, and only when a
        // displacement force is actually active (cheap check otherwise).
        if (nSubCycles == 1 && (midpoint || cloud.forces().hasDisplacement()))
        {
            p.setCellValues(cloud, ttd);
        }

        // Total displacement over the time-step
        vector s = trackTime*U_;

        // Cell length scale
        const scalar l = cellLengthScale[p.cell()];

        // Deviation from the mesh centre for reduced-D cases
        const vector d = p.deviationFromMeshCentre();

        // Fraction of the displacement to track in this loop. This is limited
        // to ensure that the both the time and distance tracked is less than
        // maxCo times the total value.
        scalar f = 1 - p.stepFraction();
        f = min(f, maxCo);
        f = min(f, maxCo*l/max(SMALL*l, mag(s)));

        // Diffusivity backing any active direct-displacement Brownian
        // motion (e.g. BrownianMotionForce's "displacement" switch; zero
        // when none are active - see calcDisplacement() below). Bound the
        // sub-step so the resulting random walk step, like the
        // deterministic one above, does not exceed maxCo*l in one go.
        const scalar Dbrownian = cloud.forces().displacementD(p, ttd);
        f = min(f, sqr(maxCo*l)/max(SMALL, 2*Dbrownian*trackTime));

        // Midpoint step: explicit Euler moves a parcel on a closed streamline
        // along the tangent, i.e. always outwards. Follow the sub-step to its
        // half with a copy of the particle and add the change of the carrier
        // velocity there, weighted by the parcel's (Stokes) response over the
        // half step: 1 for a tracer, 0 for a ballistic parcel
        bool usedExact = false;

        // Interpolations that can follow their own field exactly
        // (wedgeStreamFunction): the carrier part of the step is the end
        // point of the exact path, reached along the chord across internal
        // faces (track), so neither the face predictor below nor stops at
        // faces are needed
        const exactAdvection* exact =
            midpoint ? dynamic_cast<const exactAdvection*>(&ttd.UInterp())
                     : nullptr;
        const bool exactValid = exact && exact->advectionValid();

        if (midpoint && p.active())
        {
            // If the (Euler) sub-step would stop at a face, shorten it to end
            // there, so that the midpoint below is that of the step actually
            // taken. Otherwise a step cut short at a face moves with the
            // velocity half-way along the full step, which has turned too far
            // towards the centre of curvature: an O(delta^2) error at every
            // face crossing, which pulls parcels into vortex cores
            if (!exactValid)
            {
                particle pred(p);
                const scalar left = pred.trackToFace(f*s - d, 0);

                if (left > 0 && left < 0.99)
                {
                    f *= 1 - left;
                }
            }

            const scalar tau = rho_*sqr(d_)/max(VSMALL, 18*ttd.muc());
            const scalar w = 1 - exp(-0.5*f*trackTime/max(VSMALL, tau));

            const vector U0
            (
                ttd.UInterp().interpolate
                (
                    p.coordinates(),
                    p.currentTetIndices()
                )
            );

            if (exactValid)
            {
                // A parcel just received from another processor sits on the
                // processor face, possibly at a mesh point where several
                // faces meet; from there the straight move to the end point
                // can leave through the face it came in by, and it bounces
                // between the processors. Step a little into the cell first
                // (no time used)
                if (p.onBoundaryFace())
                {
                    const point xc = cloud.pMesh().cellCentres()[p.cell()];
                    p.track(1e-6*(xc - p.position()), 0);
                }

                const point x0 = p.position();
                point xe;
                scalar dtUsed = 0;
                const bool ok =
                    exact->advect(x0, p.cell(), f*trackTime, xe, dtUsed);

                if (ok && dtUsed > ROOTVSMALL*trackTime)
                {
                    // The path may have stopped early, just across a
                    // processor boundary: take only the time it used
                    usedExact = true;
                    f = min(f, dtUsed/trackTime);
                    const scalar w2 =
                        1 - exp(-0.5*f*trackTime/max(VSMALL, tau));
                    // The carrier part of the step is the exact path. The
                    // parcel's own velocity is not used as such: it was set
                    // at the end of the previous sub-step and, in a field
                    // that is constant per triangle, can be that of the
                    // triangle on the other side of an edge. Its slip
                    // against the carrier is, however, kept: a parcel that
                    // responds quickly (w2 -> 1) would otherwise ride the
                    // streamline exactly and never settle. U_ - U0 is that
                    // slip at the parcel's position, zero for a tracer and
                    // the terminal velocity for a heavy parcel (settling,
                    // and the drift of any other non-drag force)
                    s = (1 - w2)*s + w2*((xe - x0)/f + trackTime*(U_ - U0));
                }
            }
            else
            {
                particle probe(p);
                probe.track(0.5*f*s - d, 0);

                const vector Um
                (
                    ttd.UInterp().interpolate
                    (
                        probe.coordinates(),
                        probe.currentTetIndices()
                    )
                );

                s += w*trackTime*(Um - U0);
            }
        }

        if (p.active())
        {
            // Direct random position displacement over this sub-step
            // (zero unless a force model is in displacement mode), drawn
            // with this sub-step's own attempted duration f*trackTime and
            // folded into the same trackToFace() call as the deterministic
            // motion, so a face-hit truncates both together.
            const vector dXBrownian =
                cloud.forces().calcDisplacement(p, ttd, f*trackTime);

            // On a wedge the 3-D random step leaves the centre plane, and
            // -d projects it back, discarding the circumferential component:
            // the walk becomes planar in (r, z), loses the D/r radial drift
            // of axisymmetric diffusion and piles parcels up on the axis
            // (density ~ 1/r). Rotate the end point about the axis back into
            // the centre plane instead (exact for an axisymmetric field).
            static const wedgeAxis wedge(cloud.pMesh());

            if (usedExact)
            {
                // Along the chord to the end point of the exact path (plus
                // the random step), across internal faces: stopping at the
                // first face would leave the parcel on the chord, off the
                // path. Stops at boundary faces only
                const point x0 = p.position();
                const vector dx =
                    (wedge.valid && dXBrownian != vector::zero)
                  ? wedge.toCentrePlane(x0 + f*s + dXBrownian) - x0
                  : f*s - d + dXBrownian;
                p.track(dx, f);
            }
            else if (wedge.valid && dXBrownian != vector::zero)
            {
                const point x0 = p.position();
                p.trackToFace
                (
                    wedge.toCentrePlane(x0 + f*s + dXBrownian) - x0,
                    f
                );
            }
            else
            {
                // Track to the next face
                p.trackToFace(f*s - d + dXBrownian, f);
            }
        }
        else
        {
            // At present the only thing that sets active_ to false is a stick
            // wall interaction. We want the position of the particle to remain
            // the same relative to the face that it is on. The local
            // coordinates therefore do not change. We still advance in time and
            // perform the relevant interactions with the fixed particle.
            p.stepFraction() += f;
        }

        const scalar dt = (p.stepFraction() - sfrac)*trackTime;

        // Avoid problems with extremely small timesteps
        if (dt > ROOTVSMALL)
        {
            // Update cell based properties
            p.setCellValues(cloud, ttd);

            p.calcDispersion(cloud, ttd, dt);

            if (solution.cellValueSourceCorrection())
            {
                p.cellValueSourceCorrection(cloud, ttd, dt);
            }

            p.calcUCorrection(cloud, ttd, dt);

            p.calc(cloud, ttd, dt);
        }

        p.age() += dt;

        if (p.active() && p.onFace())
        {
            ttd.keepParticle = cloud.functions().postFace(p, ttd);
        }

        ttd.keepParticle = cloud.functions().postMove(p, dt, start, ttd);

        if (p.active() && p.onFace() && ttd.keepParticle)
        {
            p.hitFace(s, cloud, ttd);
        }

        const scalar nPartOld = p.nParticle();
        p.nParticle() *= exp(-cloud.constProps().lambda() * dt);
        p.nParticlesDecayed() += nPartOld - p.nParticle();

        if (p.d() < 1e-3 && cloud.constProps().tau() > 0)
        {
            p.d() *= exp(dt/cloud.constProps().tau());
        }
 
        if (p.nParticle() < 1)
        {
          p.nParticle() = 0;  
          ttd.keepParticle = false;
          p.nParticlesDecayed()++;
          p.nParcelsDecayed()++; 
        } 

    }

    return ttd.keepParticle;
}


template<class ParcelType>
template<class TrackCloudType>
bool Foam::KinematicParcel<ParcelType>::hitPatch
(
    TrackCloudType& cloud,
    trackingData& td
)
{
    auto& p = static_cast<typename TrackCloudType::parcelType&>(*this);
    auto& ttd =
        static_cast<typename TrackCloudType::parcelType::trackingData&>(td);

    const polyPatch& pp = p.mesh().boundaryMesh()[p.patch()];

    // Invoke post-processing model
    td.keepParticle = cloud.functions().postPatch(p, pp, ttd);

    if (isA<processorPolyPatch>(pp))
    {
        // Skip processor patches
        return false;
    }
    else if (cloud.surfaceFilm().transferParcel(p, pp, td.keepParticle))
    {
        // Surface film model consumes the interaction, i.e. all
        // interactions done
        return true;
    }
    else
    {
        // This does not take into account the wall interaction model
        // Just the polyPatch type. Then, a patch type which has 'rebound'
        // interaction model will count as escaped parcel while it is not
        if (!isA<wallPolyPatch>(pp) && !polyPatch::constraintType(pp.type()))
        {
            cloud.patchInteraction().addToEscapedParcels(nParticle_*mass());
        }

        // Invoke patch interaction model
        return cloud.patchInteraction().correct(p, pp, td.keepParticle);
    }
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::hitProcessorPatch
(
    TrackCloudType&,
    trackingData& td
)
{
    td.switchProcessor = true;
}


template<class ParcelType>
template<class TrackCloudType>
void Foam::KinematicParcel<ParcelType>::hitWallPatch
(
    TrackCloudType&,
    trackingData&
)
{
    // wall interactions are handled by the generic hitPatch method
}


template<class ParcelType>
void Foam::KinematicParcel<ParcelType>::transformProperties(const tensor& T)
{
    ParcelType::transformProperties(T);

    U_ = transform(T, U_);
}


template<class ParcelType>
void Foam::KinematicParcel<ParcelType>::transformProperties
(
    const vector& separation
)
{
    ParcelType::transformProperties(separation);
}


// * * * * * * * * * * * * * * IOStream operators  * * * * * * * * * * * * * //

#include "KinematicParcelIO.C"

// ************************************************************************* //
