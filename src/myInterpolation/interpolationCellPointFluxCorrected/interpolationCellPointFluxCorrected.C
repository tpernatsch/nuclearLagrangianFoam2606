/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "interpolationCellPointFluxCorrected.H"
#include "interpolationCellPointBoundary.H"
#include "volFields.H"
#include "pointFields.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * Local Functions  * * * * * * * * * * * * * * * //

namespace
{

using namespace Foam;

// Visit the tet-decomposition triangles of face facei (the same triangles
// tetIndices::faceTriIs uses): op(pb, pa, pc, S) with S the triangle area
// vector, oriented out of the owner cell
template<class Op>
inline void forAllFaceTris(const polyMesh& mesh, const label facei, Op op)
{
    const face& f = mesh.faces()[facei];
    const pointField& pts = mesh.points();
    const label b = max(mesh.tetBasePtIs()[facei], label(0));
    const label n = f.size();
    const label pb = f[b];

    for (label i = 1; i < n - 1; ++i)
    {
        const label pa = f[(b + i) % n];
        const label pc = f[(b + i + 1) % n];
        const vector S = 0.5*((pts[pa] - pts[pb]) ^ (pts[pc] - pts[pb]));
        op(pb, pa, pc, S);
    }
}


// B: point values -> net interpolated flux out of each cell
void cellNetFlux(const polyMesh& mesh, const vectorField& v, scalarField& r)
{
    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();

    r = 0;

    forAll(mesh.faces(), facei)
    {
        scalar flux = 0;
        forAllFaceTris
        (
            mesh, facei,
            [&](label pb, label pa, label pc, const vector& S)
            {
                flux += S & (v[pb] + v[pa] + v[pc])/3;
            }
        );

        r[own[facei]] += flux;
        if (facei < mesh.nInternalFaces())
        {
            r[nei[facei]] -= flux;
        }
    }
}


// B^T: cell multipliers -> point vectors (synchronised over processors)
void pointAdjoint(const polyMesh& mesh, const scalarField& lambda, vectorField& g)
{
    const labelList& own = mesh.faceOwner();
    const labelList& nei = mesh.faceNeighbour();

    g = Zero;

    forAll(mesh.faces(), facei)
    {
        scalar dl = lambda[own[facei]];
        if (facei < mesh.nInternalFaces())
        {
            dl -= lambda[nei[facei]];
        }

        forAllFaceTris
        (
            mesh, facei,
            [&](label pb, label pa, label pc, const vector& S)
            {
                const vector c = dl*S/3;
                g[pb] += c;
                g[pa] += c;
                g[pc] += c;
            }
        );
    }

    syncTools::syncPointList(mesh, g, plusEqOp<vector>(), vector::zero);
}


// Per-point projection keeping the boundary conditions of the point values
class pointProjection
{
    labelList nConstr_;     // -1: fixed (zero correction)
    vectorField n1_, n2_;

public:

    pointProjection(const volVectorField& psi)
    :
        nConstr_(psi.mesh().nPoints(), 0),
        n1_(psi.mesh().nPoints(), Zero),
        n2_(psi.mesh().nPoints(), Zero)
    {
        const polyBoundaryMesh& pbm = psi.mesh().boundaryMesh();

        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if (pp.coupled() || pp.empty())
            {
                continue;
            }

            const bool fixedPatch =
                !polyPatch::constraintType(pp.type())
             && psi.boundaryField()[patchi].fixesValue();

            const labelList& mp = pp.meshPoints();
            const vectorField& pn = pp.pointNormals();

            forAll(mp, i)
            {
                const label pi = mp[i];
                label& nc = nConstr_[pi];

                if (fixedPatch)
                {
                    nc = -1;
                }
                else if (nc == 0)
                {
                    n1_[pi] = pn[i];
                    nc = 1;
                }
                else if (nc == 1)
                {
                    if (mag(n1_[pi] ^ pn[i]) > 1e-6)
                    {
                        n2_[pi] = pn[i];
                        nc = 2;
                    }
                }
                else if (nc == 2)
                {
                    const vector t = n1_[pi] ^ n2_[pi];
                    if (mag(t & pn[i]) > 1e-6*mag(t))
                    {
                        nc = 3;
                    }
                }
            }
        }

        // A point fixed on any processor is fixed everywhere
        syncTools::syncPointList
        (
            psi.mesh(), nConstr_, minEqOp<label>(), labelMax
        );
    }

    vector operator()(const label pi, const vector& v) const
    {
        switch (nConstr_[pi])
        {
            case 0: return v;
            case 1: return v - (v & n1_[pi])*n1_[pi];
            case 2:
            {
                const vector t = normalised(n1_[pi] ^ n2_[pi]);
                return (v & t)*t;
            }
            default: return Zero;
        }
    }

    bool free(const label pi) const
    {
        return nConstr_[pi] >= 0 && nConstr_[pi] < 3;
    }
};

} // End anonymous namespace


// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

Foam::Pair<Foam::scalar> Foam::fluxCorrectPoints
(
    const volVectorField& psi,
    GeometricField<vector, pointPatchField, pointMesh>& psip
)
{
    const fvMesh& mesh = psi.mesh();
    const label nCells = mesh.nCells();
    const scalarField& V = mesh.V();
    vectorField& pv = psip.primitiveFieldRef();

    const pointProjection P(psi);

    // Initial residual
    scalarField r(nCells);
    cellNetFlux(mesh, pv, r);
    const scalar r0max = gMax(mag(r)/V);

    // Jacobi preconditioner: diag(B P B^T), and the cells B P cannot change
    scalarField diag(nCells, 0);
    {
        const cellList& cells = mesh.cells();
        const labelList& own = mesh.faceOwner();

        forAll(cells, celli)
        {
            Map<vector> coeff(32);
            for (const label facei : cells[celli])
            {
                const scalar sgn = (own[facei] == celli ? 1 : -1);
                forAllFaceTris
                (
                    mesh, facei,
                    [&](label pb, label pa, label pc, const vector& S)
                    {
                        const vector c = sgn*S/3;
                        coeff(pb, Zero) += c;
                        coeff(pa, Zero) += c;
                        coeff(pc, Zero) += c;
                    }
                );
            }
            forAllConstIters(coeff, iter)
            {
                diag[celli] += magSqr(P(iter.key(), iter.val()));
            }
        }
    }

    const scalar diagSmall = SMALL*max(gMax(diag), VSMALL);
    boolList active(nCells);
    forAll(diag, celli)
    {
        active[celli] = diag[celli] > diagSmall;
    }

    // A x = B P B^T x
    vectorField g(mesh.nPoints());
    auto applyA = [&](const scalarField& x, scalarField& y)
    {
        pointAdjoint(mesh, x, g);
        forAll(g, pi)
        {
            g[pi] = P(pi, g[pi]);
        }
        cellNetFlux(mesh, g, y);
        forAll(y, celli)
        {
            if (!active[celli]) y[celli] = 0;
        }
    };

    // Preconditioned conjugate gradients on A lambda = -r (active cells)
    scalarField b(-r);
    forAll(b, celli)
    {
        if (!active[celli]) b[celli] = 0;
    }

    // Warm start from the previous call's multipliers (the interpolation is
    // rebuilt every time step; on a frozen or slowly varying flow the
    // previous solution is already, or nearly, the answer)
    static scalarField lambdaPrev;

    scalarField lambda(nCells, 0);
    scalarField res(b);
    scalarField z(nCells), dir(nCells), Ad(nCells);

    if (lambdaPrev.size() == nCells)
    {
        lambda = lambdaPrev;
        applyA(lambda, Ad);
        res -= Ad;
    }

    forAll(z, celli)
    {
        z[celli] = active[celli] ? res[celli]/diag[celli] : 0;
    }
    dir = z;
    scalar rz = gSumProd(res, z);
    const scalar bNorm = sqrt(gSumSqr(b));

    label iter = 0;
    const label maxIter = 5000;
    const scalar tol = 1e-10;

    while (iter < maxIter && sqrt(gSumSqr(res)) > tol*bNorm)
    {
        applyA(dir, Ad);
        const scalar dAd = gSumProd(dir, Ad);
        if (mag(dAd) < VSMALL) break;

        const scalar alpha = rz/dAd;
        lambda += alpha*dir;
        res -= alpha*Ad;

        forAll(z, celli)
        {
            z[celli] = active[celli] ? res[celli]/diag[celli] : 0;
        }
        const scalar rzNew = gSumProd(res, z);
        dir = z + (rzNew/rz)*dir;
        rz = rzNew;
        ++iter;
    }

    lambdaPrev = lambda;

    // Correct the point values
    pointAdjoint(mesh, lambda, g);
    scalar duMax = 0;
    forAll(pv, pi)
    {
        const vector du = P(pi, g[pi]);
        pv[pi] += du;
        duMax = max(duMax, mag(du));
    }
    reduce(duMax, maxOp<scalar>());

    cellNetFlux(mesh, pv, r);
    const scalar r1max = gMax(mag(r)/V);

    static label nReport = 0;
    if (nReport < 3 || interpolationCellPointFluxCorrected<vector>::debug)
    {
        Info<< "cellPointFluxCorrected(" << psi.name() << "): max |net flux|/V "
            << r0max << " -> " << r1max << " 1/s, " << iter
            << " CG iterations, max |du| " << duMax << endl;
        ++nReport;
    }

    return Pair<scalar>(r0max, r1max);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::interpolationCellPointFluxCorrected<Type>::
interpolationCellPointFluxCorrected
(
    const GeometricField<Type, fvPatchField, volMesh>& psi
)
:
    interpolationCellPoint<Type>(psi)
{
    auto& psip =
        const_cast<GeometricField<Type, pointPatchField, pointMesh>&>
        (
            this->psip_
        );

    correctBoundaryPoints(psi, psip, true);
    fluxCorrectPoints(psi, psip);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeInterpolationType(interpolationCellPointFluxCorrected, vector);

    // Explicit instantiation, so that the class can also be used as a base
    template class interpolationCellPointFluxCorrected<vector>;
}

// ************************************************************************* //
