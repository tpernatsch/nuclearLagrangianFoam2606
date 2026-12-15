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

\*---------------------------------------------------------------------------*/

#include "BrownianMotionForce.H"
#include "mathematicalConstants.H"
#include "fundamentalConstants.H"
#include "demandDrivenData.H"
#include "turbulenceModel.H"
#include "gaussGrad.H"

using namespace Foam::constant;

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

template<class CloudType>
Foam::tmp<Foam::volScalarField>
Foam::BrownianMotionForce<CloudType>::kModel() const
{
    const objectRegistry& obr = this->owner().mesh();
    const word turbName =
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            this->owner().U().group()
        );

    const turbulenceModel* turb = obr.findObject<turbulenceModel>(turbName);

    if (turb)
    {
        return turb->k();
    }

    FatalErrorInFunction
        << "Turbulence model not found in mesh database" << nl
        << "Database objects include: " << obr.sortedToc()
        << abort(FatalError);

    return nullptr;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::BrownianMotionForce<CloudType>::BrownianMotionForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, true),
    rndGen_(owner.rndGen()),
    lambda_(this->coeffs().getScalar("lambda")),
    kPtr_(nullptr),
    turbulence_(this->coeffs().getBool("turbulence")),
    ownK_(false),
    useSpherical_(this->coeffs().getOrDefault("spherical", true)),
    displacement_(this->coeffs().getOrDefault("displacement", false)),
    gradDDrift_(this->coeffs().getOrDefault("gradDDrift", true)),
    gradTmuPtr_(nullptr)
{
    if (displacement_ && turbulence_)
    {
        FatalErrorInFunction
            << "displacement yes; is not valid together with "
            << "turbulence yes; - the turbulent branch is a different "
            << "(k-based) closure, not the thermal overdamped-Langevin "
            << "displacement derived for the non-turbulent branch."
            << exit(FatalError);
    }

    if (displacement_)
    {
        Info<< "    Brownian displacement: drift grad(D) dt "
            << (gradDDrift_ ? "on" : "off") << endl;
    }
}


template<class CloudType>
Foam::BrownianMotionForce<CloudType>::BrownianMotionForce
(
    const BrownianMotionForce& bmf
)
:
    ParticleForce<CloudType>(bmf),
    rndGen_(bmf.rndGen_),
    lambda_(bmf.lambda_),
    kPtr_(nullptr),
    turbulence_(bmf.turbulence_),
    ownK_(false),
    useSpherical_(bmf.useSpherical_),
    displacement_(bmf.displacement_),
    gradDDrift_(bmf.gradDDrift_),
    gradTmuPtr_(nullptr)
{}


// * * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::BrownianMotionForce<CloudType>::~BrownianMotionForce()
{
    if (ownK_)
    {
        deleteDemandDrivenData(kPtr_);
        ownK_ = false;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::BrownianMotionForce<CloudType>::cacheFields(const bool store)
{
    if (displacement_ && gradDDrift_)
    {
        if (store)
        {
            // Carrier temperature: T, or T.<phase> for a phase's cloud
            const word TName
            (
                IOobject::groupName("T", this->owner().U().group())
            );
            const volScalarField* TPtr =
                this->mesh().template findObject<volScalarField>(TName);

            if (!TPtr)
            {
                FatalErrorInFunction
                    << "Carrier temperature " << TName << " not found; it is "
                    << "needed for the drift grad(D) dt of the Brownian "
                    << "displacement (gradDDrift no; switches it off)"
                    << exit(FatalError);
            }

            // Gauss linear, independent of the case's gradSchemes
            gradTmuPtr_.reset
            (
                fv::gaussGrad<scalar>(this->mesh()).calcGrad
                (
                    (*TPtr/this->owner().mu())(),
                    "grad(TByMu)"
                ).ptr()
            );
        }
        else
        {
            gradTmuPtr_.clear();
        }
    }

    if (turbulence_)
    {
        if (store)
        {
            tmp<volScalarField> tk = kModel();
            if (tk.movable())
            {
                // Take ownership
                kPtr_ = tk.ptr();
                ownK_ = true;
            }
            else
            {
                kPtr_ = &tk.cref();
                ownK_ = false;
            }
        }
        else
        {
            if (ownK_)
            {
                deleteDemandDrivenData(kPtr_);
                ownK_ = false;
            }
        }
    }
}


template<class CloudType>
Foam::forceSuSp Foam::BrownianMotionForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{
    forceSuSp value(Zero);

    if (displacement_)
    {
        // Brownian motion is instead applied as a direct position
        // displacement (see calcDisplacement()) - no velocity-ODE
        // contribution, to avoid double-counting the same physics.
        return value;
    }

    const scalar dp = p.d();
    const scalar Tc = td.Tc();

    const scalar alpha = 2.0*lambda_/dp;
    const scalar cc = 1.0 + alpha*(1.257 + 0.4*exp(-1.1/alpha));

    // Boltzmann constant
    const scalar kb = physicoChemical::k.value();

    scalar f = 0;
    if (turbulence_)
    {
        const label celli = p.cell();
        const volScalarField& k = *kPtr_;
        const scalar kc = k[celli];
        const scalar Dp = kb*Tc*cc/(3*mathematical::pi*muc*dp);
        f = sqrt(2.0*sqr(kc)*sqr(Tc)/(Dp*dt));
    }
    else
    {
        const scalar s0 =
            216*muc*kb*Tc/(sqr(mathematical::pi)*pow5(dp)*sqr(p.rho())*cc);
        f = mass*sqrt(mathematical::pi*s0/dt);
    }

    Random& rnd = this->owner().rndGen();

    if (useSpherical_)
    {
        // To generate a spherical distribution:
        const scalar theta = rnd.sample01<scalar>()*twoPi;
        const scalar u = 2*rnd.sample01<scalar>() - 1;

        const scalar a = sqrt(1 - sqr(u));
        const vector dir(a*cos(theta), a*sin(theta), u);

        value.Su() = f*mag(rnd.GaussNormal<scalar>())*dir;
    }
    else
    {
        // Generate a cubic distribution (3 independent directions)
        value.Su() = f*rnd.GaussNormal<vector>();

        // OLD CODE for cubic distribution
        // const scalar sqrt2 = sqrt(2.0);
        // for (direction dir = 0; dir < vector::nComponents; dir++)
        // {
        //     const scalar x = rnd.sample01<scalar>();
        //     const scalar eta = sqrt2*Math::erfInv(2*x - 1.0);
        //     value.Su()[dir] = f*eta;
        // }
    }

    return value;
}


template<class CloudType>
Foam::scalar Foam::BrownianMotionForce<CloudType>::displacementD
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td
) const
{
    if (!displacement_)
    {
        return 0;
    }

    const scalar dp = p.d();
    const scalar Tc = td.Tc();
    const scalar muc = td.muc();

    const scalar alpha = 2.0*lambda_/dp;
    const scalar cc = 1.0 + alpha*(1.257 + 0.4*exp(-1.1/alpha));

    const scalar kb = physicoChemical::k.value();

    return kb*Tc*cc/(3*mathematical::pi*muc*dp);
}


template<class CloudType>
Foam::vector Foam::BrownianMotionForce<CloudType>::calcDisplacement
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt
) const
{
    if (!displacement_)
    {
        return Zero;
    }

    const scalar D = displacementD(p, td);

    Random& rnd = this->owner().rndGen();

    // Cubic (3 independent components) sampling - the exact isotropic
    // 3-D Gaussian the diffusion equation's Green's function requires,
    // not the "spherical" scheme used by the force-based calcCoupled().
    vector dX(sqrt(2.0*D*dt)*rnd.GaussNormal<vector>());

    // Drift of a walk with varying D (see the class description):
    // grad(D) = D/(T/mu) grad(T/mu)
    if (gradTmuPtr_)
    {
        dX += dt*D*td.muc()/td.Tc()*gradTmuPtr_()[p.cell()];
    }

    return dX;
}


// ************************************************************************* //
