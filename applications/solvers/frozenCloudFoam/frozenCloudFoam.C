/*---------------------------------------------------------------------------*\
License
    This file is part of a user application, built against OpenFOAM v2606.

Application
    frozenCloudFoam

Description
    Lagrangian tracking only, on a frozen flow. Reads U and T (and phi, if
    present) at the start time and evolves the clouds of the fvOptions (e.g.
    nuclearCloudSourceSingle) once per time step. The flow is not solved.

    Use a fixed deltaT equal to the flow run's: the cloud's sub-step is
    maxCo*deltaT wherever a parcel moves less than a cell per step.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "fvOptions.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Lagrangian tracking only, on a frozen flow (U, T read once)."
    );

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    Info<< "Reading the frozen fields U and T\n" << endl;

    volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    volScalarField T
    (
        IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::READ_IF_PRESENT, IOobject::NO_WRITE),
        fvc::flux(U)
    );

    // registers "transportProperties": the cloud's muFromTransport reads nu from it
    singlePhaseTransportModel laminarTransport(U, phi);

    #include "createFvOptions.H"

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        laminarTransport.correct();
        fvOptions.correct(U);

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
