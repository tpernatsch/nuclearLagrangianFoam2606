/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

Application
    particleConcentrationFoam

Description
    Eulerian (concentration) counterpart of the Lagrangian particle runs of
    the heated pool, on a frozen flow.

    For every particle diameter d_i it solves, on the converged U, phi and T
    read from the start time,

        ddt(N_i) + div(phi, N_i) = laplacian(D_i, N_i) + S

    with the Brownian diffusivity of the Lagrangian BrownianMotion force,

        D_i = k_B T C_c / (3 pi mu d_i),  C_c = 1 + a (1.257 + 0.4 exp(-1.1/a)),
        a = 2 lambda / d_i,

    T the local carrier temperature and mu either constant (viscosity
    constant: as the parcels of runs without muFromTransport) or rho nu(T) of
    the case's own transport model (viscosity transport: as muFromTransport).

    S is a uniform volumetric source: the Eulerian form of the Lagrangian
    replacement of deposited parcels. The sticky patches take N = 0 (perfect
    sinks, set in 0/N). With ddtSchemes steadyState every time step is one
    outer iteration of the steady problem (under-relaxed with the
    relaxationFactors of N, deferred-correction schemes such as linearUpwind
    keep the implicit part an M-matrix); with Euler it marches in time. It
    stops when both the largest relative change of N in a step and the
    initial residual are below the tolerance.

    Drift (optional, drift yes): the particles are carried by their
    local-equilibrium velocity instead of the fluid's (Maxey 1987, Ferry &
    Balachandar 2001; the localEquilibrium model of src/flotation without its
    two-phase machinery), valid for particle Stokes numbers << 1,

        v_p = U + tau_p [(1 - rho/rho_p) g - (U.grad) U],
        tau_p = rho_p d^2 C_c / (18 mu),

    i.e. the settling velocity (gravity and buoyancy, as the Lagrangian gravity
    force) plus, with inertia yes, the inertial lag behind the steady flow's
    convective acceleration. The equation becomes
        ddt(N) + div(phi + phi_d, N) = laplacian(D, N) + S,
    phi_d = tau_p [(1 - rho/rho_p) g - (U.grad) U] . S_f. On the sticky
    patches the drift is absorbed: where phi_d points out of the domain the
    particles reaching the wall leave with the flux phi_d N_P of the wall
    cell (an implicit sink, the face value N = 0 would otherwise block it);
    where it points inward the wall emits nothing. On every other
    non-coupled patch the drift is zero (no flux through it).
    Not included: lift, hindered near-wall mobility and wall-normal
    interception, which the Lagrangian cloud has for the larger sizes.

    At every write it reports, per diameter and patch, the deposition flux
    into the patch J = -D dN/dn (+ max(phi_d, 0) N_P/|S_f| with drift), the
    mean concentration N_mean, the deposition velocity
    v_d = (integral J dA / A) / N_mean and the balance
    (sum of the patch fluxes)/(S V), and it writes the flux into the patches
    as the boundary values of the field J_<label> (deposition profiles).
    postProcessing/depositionVelocity.dat keeps its 8 columns (F the total
    flux); with drift, postProcessing/depositionFluxSplit.dat gives the
    diffusive and drift parts of F.

    Input: constant/particleConcentrationProperties, e.g.

        diameters   (1e-9 2e-9 5e-9 1e-8 2e-8);   // [m]
        labels      (1nm 2nm 5nm 10nm 20nm);       // field names N_<label>
        viscosity   constant;       // constant | transport
        mu          0.00450913;     // [Pa s], viscosity constant
        rho         4364.9;         // [kg/m3], viscosity transport: mu = rho nu
        lambda      1e-12;          // [m], Cunningham (as BrownianMotion)
        source      1;              // [1/m3/s]
        tolerance   1e-7;           // steady when max |dN|/max N < tolerance
        phiScale    1;              // verification only: 0 = pure diffusion
        drift       yes;            // optional (default no): settling + inertia
        rhoParticle 10980;          // [kg/m3], drift yes
        inertia     yes;            // drift yes: include -(U.grad)U (default yes)
        mode        transient;      // optional (default steady), see below
        N0          1;              // [1/m3] transient: initial uniform N
        replace     yes;            // transient: S = deposition / V (default yes)
        maxCo       0.8;            // transient: deltaT from the Courant number of
                                    // the particle flux (default 0.8, 0 = off)

    mode transient (fvSchemes ddt Euler, deltaT and endTime in seconds):
    marches in time from a uniform N0 (the cloud's volume-uniform injection)
    to endTime, without relaxation and without the steady stop, reporting at
    every write. With replace yes the source of each step is the total
    deposition flux of the previous step divided by the volume, the analogue
    of stickReplaceInteraction re-injecting deposited parcels uniformly: the
    particle number stays N0 V. Needed where no steady state exists, e.g.
    sizes that settle slower than the convection and get trapped in closed
    orbits (retention zones): their steady N grows without bound. deltaT is
    set from maxCo (controlDict deltaT is the upper limit; use writeControl
    adjustableRunTime so the writes stay on round times) and div(phi,N)
    should be bounded (e.g. Gauss vanLeer): linearUpwind gives negative N in
    the wall cells under strong settling. With D ~ 1e-14 m2/s (microns) the
    leakage out of the retention zones is numerical diffusion: the late-time
    v_d of those sizes depends on the scheme and the mesh.

    and a template 0/N (the boundary conditions of every N_<label>). With
    drift yes it also reads constant/g.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "physicoChemicalConstants.H"
#include "OFstream.H"
#include "uniformDimensionedFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Steady particle concentration with Brownian diffusion on a frozen"
        " flow (Eulerian counterpart of the Lagrangian heated-pool runs)"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary props
    (
        IOobject
        (
            "particleConcentrationProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const scalarList diameters(props.get<scalarList>("diameters"));
    const wordList labels(props.get<wordList>("labels"));
    if (labels.size() != diameters.size())
    {
        FatalErrorInFunction
            << "diameters and labels differ in length" << exit(FatalError);
    }
    const word viscosity(props.get<word>("viscosity"));
    const scalar lambda(props.getOrDefault<scalar>("lambda", 1e-12));
    const dimensionedScalar S
    (
        "S", dimless/dimVolume/dimTime, props.getOrDefault<scalar>("source", 1)
    );
    const scalar tolerance(props.getOrDefault<scalar>("tolerance", 1e-7));

    Info<< "Reading U, phi and T" << endl;
    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );
    volScalarField T
    (
        IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    // phiScale: verification only (0 = pure diffusion, which has exact solutions)
    const scalar phiScale(props.getOrDefault<scalar>("phiScale", 1));
    if (phiScale != 1)
    {
        Info<< "phi scaled by " << phiScale << " (verification)" << endl;
        phi *= phiScale;
    }

    // Carrier dynamic viscosity: constant, or rho nu(T) of the transport model
    volScalarField mu
    (
        IOobject("mu", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar(dimDynamicViscosity, Zero)
    );
    autoPtr<singlePhaseTransportModel> transport;
    if (viscosity == "constant")
    {
        mu = dimensionedScalar("mu", dimDynamicViscosity, props.get<scalar>("mu"));
    }
    else if (viscosity == "transport")
    {
        transport.reset(new singlePhaseTransportModel(U, phi));
        transport->correct();
        const dimensionedScalar rho("rho", dimDensity, props.get<scalar>("rho"));
        mu = rho*transport->nu();
    }
    else
    {
        FatalErrorInFunction
            << "viscosity must be constant or transport, not " << viscosity
            << exit(FatalError);
    }
    Info<< "mu: " << gMin(mu.primitiveField()) << " - " << gMax(mu.primitiveField())
        << " Pa s, T: " << gMin(T.primitiveField()) << " - "
        << gMax(T.primitiveField()) << " K" << nl << endl;

    const dimensionedScalar kB
    (
        "kB", dimEnergy/dimTemperature, constant::physicoChemical::k.value()
    );

    // Template with the boundary conditions of every concentration field
    const volScalarField Ntemplate
    (
        IOobject("N", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    PtrList<volScalarField> N(diameters.size());
    PtrList<volScalarField> D(diameters.size());
    forAll(diameters, i)
    {
        const scalar d = diameters[i];
        const scalar a = 2*lambda/d;
        const scalar cc = 1 + a*(1.257 + 0.4*Foam::exp(-1.1/a));

        N.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "N_" + labels[i],
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                Ntemplate
            )
        );
        D.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "D_" + labels[i],
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                kB*T*cc/(constant::mathematical::pi*3*mu*dimensionedScalar(dimLength, d))
            )
        );
        Info<< "N_" << labels[i] << ": d " << d << " m, C_c " << cc
            << ", D " << gMin(D[i].primitiveField()) << " - "
            << gMax(D[i].primitiveField()) << " m2/s" << endl;
    }

    // Sticky patches: those where every N has a fixed value (zero)
    const fvPatchList& patches = mesh.boundary();
    DynamicList<label> sinks;
    forAll(patches, patchi)
    {
        if (Ntemplate.boundaryField()[patchi].fixesValue())
        {
            sinks.append(patchi);
        }
    }

    const scalar V = gSum(mesh.V());

    // Drift: per size the particle flux phiP = phi + phi_d and the wall sink
    // coefficient kSink [1/s] of the cells next to sticky patches
    const bool drift(props.getOrDefault<Switch>("drift", false));
    PtrList<surfaceScalarField> phiP(diameters.size());
    PtrList<volScalarField::Internal> kSink(diameters.size());
    PtrList<scalarField> phidSink(diameters.size());   // phi_d on the sink faces, all sinks in a row

    if (drift)
    {
        const dimensionedScalar rhoP
        (
            "rhoP", dimDensity, props.get<scalar>("rhoParticle")
        );
        const dimensionedScalar rhoF("rho", dimDensity, props.get<scalar>("rho"));
        const bool inertia(props.getOrDefault<Switch>("inertia", true));

        const uniformDimensionedVectorField g
        (
            IOobject("g", runTime.constant(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE)
        );

        // body acceleration per unit tau: buoyancy-corrected gravity minus the
        // convective acceleration of the (steady, frozen) flow
        volVectorField acc
        (
            IOobject("acc", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            mesh,
            (1 - rhoF/rhoP)*g
        );
        if (inertia)
        {
            acc -= (U & fvc::grad(U));
        }
        const surfaceScalarField accSf(fvc::interpolate(acc) & mesh.Sf());
        const surfaceScalarField muf(fvc::interpolate(mu));

        Info<< nl << "Drift: rho_p " << rhoP.value() << " kg/m3, inertia "
            << inertia << ", |g| " << mag(g.value()) << " m/s2" << endl;

        forAll(diameters, i)
        {
            const scalar d = diameters[i];
            const scalar a = 2*lambda/d;
            const scalar cc = 1 + a*(1.257 + 0.4*Foam::exp(-1.1/a));
            const dimensionedScalar dp(dimLength, d);

            surfaceScalarField phid
            (
                "phid_" + labels[i], rhoP*sqr(dp)*cc/(18*muf)*accSf
            );

            // sink faces: keep phi_d for the absorbed flux, then no drift
            // through any non-coupled patch
            label nSink = 0;
            forAll(sinks, k) { nSink += patches[sinks[k]].size(); }
            phidSink.set(i, new scalarField(nSink));
            kSink.set
            (
                i,
                new volScalarField::Internal
                (
                    IOobject("kSink_" + labels[i], runTime.timeName(), mesh),
                    mesh,
                    dimensionedScalar(dimless/dimTime, Zero)
                )
            );
            label n = 0;
            forAll(sinks, k)
            {
                const label patchi = sinks[k];
                const scalarField& pd = phid.boundaryField()[patchi];
                const labelUList& fc = patches[patchi].faceCells();
                forAll(pd, facei)
                {
                    phidSink[i][n++] = pd[facei];
                    kSink[i][fc[facei]] += max(pd[facei], scalar(0))/mesh.V()[fc[facei]];
                }
            }
            forAll(patches, patchi)
            {
                if (!patches[patchi].coupled())
                {
                    phid.boundaryFieldRef()[patchi] = 0;
                }
            }

            const scalar vs =
                gMax(mag(rhoP*sqr(dp)*cc/(18*mu)*(1 - rhoF/rhoP)*g)().primitiveField());
            Info<< "N_" << labels[i] << ": tau_p max "
                << gMax((rhoP*sqr(dp)*cc/(18*mu))().primitiveField())
                << " s, settling velocity max " << vs << " m/s" << endl;

            phiP.set(i, new surfaceScalarField("phiP_" + labels[i], phi + phid));
        }
    }

    autoPtr<OFstream> splitPtr;
    if (drift && Pstream::master())
    {
        mkDir(runTime.globalPath()/"postProcessing");
        splitPtr.reset
        (
            new OFstream(runTime.globalPath()/"postProcessing"/"depositionFluxSplit.dat")
        );
        splitPtr() << "# time size patch flux_diffusive_per_s flux_drift_per_s" << endl;
    }

    autoPtr<OFstream> logPtr;
    if (Pstream::master())
    {
        mkDir(runTime.globalPath()/"postProcessing");
        logPtr.reset
        (
            new OFstream(runTime.globalPath()/"postProcessing"/"depositionVelocity.dat")
        );
        logPtr() << "# time size patch area_m2 flux_per_s Nmean_per_m3 v_d_m_s"
                 << " balance" << endl;
    }

    // Mode: steady (default; steadyState ddt, under-relaxed outer iterations,
    // stops when converged) or transient (Euler ddt, marches to endTime from
    // a uniform N0; with replace yes the source is the deposition of the
    // previous step spread over the volume, the stickReplace analogue that
    // keeps the particle number constant)
    const word mode(props.getOrDefault<word>("mode", "steady"));
    if (mode != "steady" && mode != "transient")
    {
        FatalErrorInFunction
            << "mode must be steady or transient, not " << mode << exit(FatalError);
    }
    const bool transient = (mode == "transient");
    const bool replace = transient && props.getOrDefault<Switch>("replace", true);
    scalarList Si(diameters.size(), S.value());    // source in effect per size [1/m3/s]

    if (transient)
    {
        const scalar N0(props.getOrDefault<scalar>("N0", 1));
        forAll(N, i)
        {
            if (gMax(N[i].primitiveField()) <= 0)      // not restarted from a field
            {
                N[i].primitiveFieldRef() = N0;
                N[i].correctBoundaryConditions();
            }
        }
        if (replace)
        {
            Si = 0;     // set from the deposition after the first step
        }
        Info<< nl << "Transient: N0 " << N0 << " 1/m3, source "
            << (replace ? "replace (deposition of the previous step / V)" : "uniform S")
            << nl << endl;
    }

    // Transient time step from the Courant number of the (frozen) particle
    // flux, largest over the sizes: constant, so computed once. maxCo 0 keeps
    // the controlDict deltaT. The explicit high-order correction of the
    // convection scheme is unstable above Co ~ 1.
    scalar dtCo = 0;
    if (transient)
    {
        const scalar maxCo(props.getOrDefault<scalar>("maxCo", 0.8));
        if (maxCo > 0)
        {
            scalar coPerS = VSMALL;    // Co per unit time step [1/s]
            forAll(N, i)
            {
                const surfaceScalarField& flux = drift ? phiP[i] : phi;
                coPerS = max
                (
                    coPerS,
                    0.5*gMax(fvc::surfaceSum(mag(flux))().primitiveField()/mesh.V().field())
                );
            }
            dtCo = min(maxCo/coPerS, runTime.deltaTValue());
            runTime.setDeltaT(dtCo);
            Info<< "Transient: maxCo " << maxCo << " -> deltaT " << dtCo
                << " s (controlDict deltaT is the upper limit)" << nl << endl;
        }
    }

    // first face of each sticky patch in phidSink
    labelList sinkStart(sinks.size(), 0);
    for (label k = 1; k < sinks.size(); ++k)
    {
        sinkStart[k] = sinkStart[k-1] + patches[sinks[k-1]].size();
    }

    // deposition flux density [1/m2/s] into sticky patch k of size i
    auto patchFlux = [&]
    (
        const label i, const label k, scalarField& fluxDiff, scalarField& fluxDrift
    )
    {
        const label patchi = sinks[k];
        const scalarField& magSf = mesh.magSf().boundaryField()[patchi];
        fluxDiff = -D[i].boundaryField()[patchi]*N[i].boundaryField()[patchi].snGrad();
        fluxDrift.setSize(magSf.size());
        fluxDrift = 0;
        if (drift)
        {
            const scalarField NP(N[i].boundaryField()[patchi].patchInternalField());
            forAll(fluxDrift, facei)
            {
                fluxDrift[facei] =
                    max(phidSink[i][sinkStart[k] + facei], scalar(0))*NP[facei]/magSf[facei];
            }
        }
    };

    Info<< nl << (transient ? "Marching in time" : "Marching to the steady state")
        << nl << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << endl;

        scalar maxChange = 0;
        scalar maxResidual = 0;

        forAll(N, i)
        {
            volScalarField& Ni = N[i];
            const scalarField N0(Ni.primitiveField());

            fvScalarMatrix NEqn
            (
                fvm::ddt(Ni)
              + fvm::div(drift ? phiP[i] : phi, Ni, "div(phi,N)")
              - fvm::laplacian(D[i], Ni, "laplacian(D,N)")
             ==
                dimensionedScalar(S.dimensions(), Si[i])
            );
            if (drift)
            {
                NEqn += fvm::Sp(kSink[i], Ni);     // drift absorbed by the sticky walls
            }
            if (!transient)
            {
                NEqn.relax();
            }
            maxResidual = max(maxResidual, NEqn.solve("N").initialResidual());

            const scalar dN = gMax(mag(Ni.primitiveField() - N0)());
            const scalar Nmax = max(gMax(Ni.primitiveField()), VSMALL);
            maxChange = max(maxChange, dN/Nmax);

            if (replace)
            {
                scalar F = 0;
                scalarField fd, fr;
                forAll(sinks, k)
                {
                    patchFlux(i, k, fd, fr);
                    F += gSum((fd + fr)*mesh.magSf().boundaryField()[sinks[k]]);
                }
                Si[i] = F/V;
            }
        }

        Info<< "    max relative change " << maxChange
            << ", max initial residual " << maxResidual << endl;

        const bool steady =
            !transient && maxChange < tolerance && maxResidual < tolerance;

        if (runTime.writeTime() || steady)
        {
            forAll(N, i)
            {
                const volScalarField& Ni = N[i];
                const scalar Nmean = gSum(Ni.primitiveField()*mesh.V())/V;

                volScalarField J
                (
                    IOobject
                    (
                        "J_" + labels[i],
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh,
                    dimensionedScalar(dimless/dimArea/dimTime, Zero),
                    fvPatchFieldBase::calculatedType()
                );

                scalar total = 0;
                const scalar SV = max(Si[i], VSMALL)*V;    // source in effect x volume
                Info<< "    " << labels[i] << ": N_mean " << Nmean;
                forAll(sinks, k)
                {
                    const label patchi = sinks[k];
                    const scalarField& magSf = mesh.magSf().boundaryField()[patchi];
                    scalarField fluxDiff, fluxDrift;
                    patchFlux(i, k, fluxDiff, fluxDrift);
                    const scalarField flux(fluxDiff + fluxDrift);
                    J.boundaryFieldRef()[patchi] = flux;

                    const scalar A = gSum(magSf);
                    const scalar F = gSum(flux*magSf);
                    const scalar Fdiff = gSum(fluxDiff*magSf);
                    const scalar Fdrift = gSum(fluxDrift*magSf);
                    if (splitPtr)
                    {
                        splitPtr() << runTime.timeName() << ' ' << labels[i] << ' '
                            << patches[patchi].name() << ' ' << Fdiff
                            << ' ' << Fdrift << endl;
                    }
                    total += F;
                    const scalar vd = (A > 0 && Nmean > 0) ? F/A/Nmean : 0;

                    Info<< ", " << patches[patchi].name() << " v_d " << vd;
                    if (Pstream::master())
                    {
                        logPtr() << runTime.timeName() << ' ' << labels[i] << ' '
                            << patches[patchi].name() << ' ' << A << ' ' << F
                            << ' ' << Nmean << ' ' << vd << ' '
                            << total/SV << endl;
                    }
                }
                Info<< " m/s, balance " << total/SV << endl;
                J.write();
            }
            runTime.writeNow();
        }

        if (steady)
        {
            Info<< nl << "Steady: max relative change " << maxChange
                << " < " << tolerance << nl << endl;
            break;
        }

        runTime.printExecutionTime(Info);

        if (dtCo > 0)
        {
            runTime.setDeltaT(dtCo);    // adjustableRunTime shortens it to hit the writes
        }
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
