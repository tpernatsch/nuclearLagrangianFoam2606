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
    Foam::interpolationCellPointNormalFree
    Foam::interpolationCellPointNoSlip

Description
    cellPoint interpolation of a vector field with the point values on the
    boundary corrected. volPointInterpolation averages the boundary face values
    around a point, and on a one-cell wedge every point also sits on the two
    wedge patches, whose face values are the cell values: a slip free surface
    then keeps a normal velocity at its points and parcels are advected through
    it.

    cellPointNormalFree: the normal component is removed at the points of every
    non-constraint patch (walls, slip and other plain patches).
    cellPointNoSlip: as cellPointNormalFree, and the point value is zero on
    fixedValue patches (no-slip walls).

    Constraint patches (wedge, empty, symmetry, cyclic, processor) are left to
    the point constraints of volPointInterpolation.

SourceFiles
    interpolationCellPointBoundary.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_interpolationCellPointBoundary_H
#define Foam_interpolationCellPointBoundary_H

#include "interpolationCellPoint.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Correct the boundary point values of psip (see Description)
void correctBoundaryPoints
(
    const volVectorField& psi,
    GeometricField<vector, pointPatchField, pointMesh>& psip,
    const bool noSlip
);


template<class Type>
class interpolationCellPointNormalFree
:
    public interpolationCellPoint<Type>
{
public:

    TypeName("cellPointNormalFree");

    explicit interpolationCellPointNormalFree
    (
        const GeometricField<Type, fvPatchField, volMesh>& psi
    );
};


template<class Type>
class interpolationCellPointNoSlip
:
    public interpolationCellPoint<Type>
{
public:

    TypeName("cellPointNoSlip");

    explicit interpolationCellPointNoSlip
    (
        const GeometricField<Type, fvPatchField, volMesh>& psi
    );
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
