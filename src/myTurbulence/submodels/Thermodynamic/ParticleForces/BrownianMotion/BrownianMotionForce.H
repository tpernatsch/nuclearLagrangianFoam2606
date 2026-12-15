/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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

Class
    Foam::BrownianMotionForce

Description
    Calculates particle Brownian motion force.

    Reference:
    \verbatim
        Li, A., & Ahmadi, G. (1992).
        Dispersion and deposition of spherical particles from point sources
        in a turbulent channel flow.
        Aerosol science and technology,
        16(4), 209-226.
    \endverbatim

    Entries
    \table
        Property | Description                            | Type | Reqd | Deflt
        lambda   | Molecular free path length             | scalar | yes  | -
        turbulence | Use turbulence                       | bool | yes | -
        spherical | Spherical instead of cubic distribution | bool | no  | true
        displacement | Direct random position displacement each sub-step (overdamped Langevin), instead of a random force on the velocity ODE. Not valid with turbulence. | bool | no | false
        gradDDrift | With displacement: add the drift grad(D) dt to the random step | bool | no | true
    \endtable

Note
    With displacement the random step alone, sqrt(2 D dt) xi with D taken at
    the parcel, is the Ito walk: its density obeys ddt(N) = laplacian(D N), so
    parcels collect where D is small (a closed box ends with N ~ 1/D). The
    drift grad(D) dt restores Fick's law, ddt(N) = div(D grad(N)). D = k_B T
    C_c/(3 pi mu d), and grad(T/mu) is the Gauss linear cell gradient of the
    carrier fields, evaluated once per cloud evolution.

    The treatment changed from cubic to spherical around v1606.
    Reinstate support for cubic via spherical (true/false) switch after v2306.

SourceFiles
    BrownianMotionForce.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_BrownianMotionForce_H
#define Foam_BrownianMotionForce_H

#include "ParticleForce.H"
#include "Random.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class BrownianMotionForce Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class BrownianMotionForce
:
    public ParticleForce<CloudType>
{
    // Private Data

        //- Reference to the cloud random number generator
        Random& rndGen_;

        //- Molecular free path length [m]
        const scalar lambda_;

        //- Pointer to the turbulence kinetic energy field
        const volScalarField* kPtr_;

        //- Turbulence flag
        bool turbulence_;

        //- Local ownership of the turbulence k field
        bool ownK_;

        //- Spherical vs cubic (transitional)
        bool useSpherical_;

        //- Treat Brownian motion as a direct random displacement each
        //- sub-step (overdamped Langevin / Euler-Maruyama), instead of as
        //- a random force on the velocity ODE. Default off: exactly
        //- today's force-based behaviour unless explicitly enabled.
        //- Not valid together with turbulence (fatal at construction).
        bool displacement_;

        //- Add the drift grad(D) dt to the random displacement (default on;
        //- only with displacement)
        bool gradDDrift_;

        //- Cell gradient of T/mu of the carrier (gradDDrift only)
        autoPtr<volVectorField> gradTmuPtr_;


    // Private Member Functions

        //- Return the k field from the turbulence model
        tmp<volScalarField> kModel() const;


public:

    //- Runtime type information
    TypeName("BrownianMotion");


    // Constructors

        //- Construct from mesh
        BrownianMotionForce
        (
            CloudType& owner,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Construct copy
        BrownianMotionForce(const BrownianMotionForce& bmf);

        //- Construct and return a clone
        virtual autoPtr<ParticleForce<CloudType>> clone() const
        {
            return autoPtr<ParticleForce<CloudType>>
            (
                new BrownianMotionForce<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~BrownianMotionForce();


    // Member Functions

    // Access

        //- The molecular free path length [m]
        scalar lambda() const noexcept { return lambda_; }

        //- The turbulence flag
        bool turbulence() const noexcept { return turbulence_; }

        //- Whether direct-displacement mode is active
        virtual bool hasDisplacement() const { return displacement_; }


        // Evaluation

            //- Cache fields
            virtual void cacheFields(const bool store);

            //- Calculate the coupled force
            virtual forceSuSp calcCoupled
            (
                const typename CloudType::parcelType& p,
                const typename CloudType::parcelType::trackingData& td,
                const scalar dt,
                const scalar mass,
                const scalar Re,
                const scalar muc
            ) const;

            //- Direct random position displacement (displacement mode only)
            virtual vector calcDisplacement
            (
                const typename CloudType::parcelType& p,
                const typename CloudType::parcelType::trackingData& td,
                const scalar dt
            ) const;

            //- Stokes-Einstein-Cunningham diffusivity (displacement mode only)
            virtual scalar displacementD
            (
                const typename CloudType::parcelType& p,
                const typename CloudType::parcelType::trackingData& td
            ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "BrownianMotionForce.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
