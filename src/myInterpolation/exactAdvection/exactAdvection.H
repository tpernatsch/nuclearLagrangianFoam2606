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

Class
    Foam::exactAdvection

Description
    Interface of velocity interpolations that can follow their own field
    exactly over a time interval (e.g. piecewise-linear stream functions).
    Header only (all virtuals inline), so that users can dynamic_cast to it
    without linking the library that implements it.

\*---------------------------------------------------------------------------*/

#ifndef Foam_exactAdvection_H
#define Foam_exactAdvection_H

#include "point.H"
#include "label.H"
#include "scalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class exactAdvection
{
public:

    virtual ~exactAdvection() {}

    //- Is exact advection available (e.g. false on a non-wedge mesh)
    virtual bool advectionValid() const { return false; }

    //- End point x1 of the path of the field through x0 (in cell celli)
    //  over the time dt. dtUsed < dt if the path left this processor's
    //  part of the mesh: x1 is then just across the processor boundary.
    //  False if it could not be followed
    virtual bool advect
    (
        const point& x0,
        const label celli,
        const scalar dt,
        point& x1,
        scalar& dtUsed
    ) const
    {
        return false;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
