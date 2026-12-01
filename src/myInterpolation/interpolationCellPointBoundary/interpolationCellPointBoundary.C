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

#include "interpolationCellPointBoundary.H"
#include "volFields.H"
#include "pointFields.H"
#include "primitivePatchInterpolation.H"

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

void Foam::correctBoundaryPoints
(
    const volVectorField& psi,
    GeometricField<vector, pointPatchField, pointMesh>& psip,
    const bool noSlip
)
{
    const polyBoundaryMesh& pbm = psi.mesh().boundaryMesh();
    vectorField& pv = psip.primitiveFieldRef();

    // Normal component off on every plain patch (corner points: on both)
    forAll(pbm, patchi)
    {
        const polyPatch& pp = pbm[patchi];

        if (pp.coupled() || polyPatch::constraintType(pp.type()))
        {
            continue;
        }

        const labelList& mp = pp.meshPoints();
        const vectorField& pn = pp.pointNormals();

        forAll(mp, i)
        {
            vector& v = pv[mp[i]];
            v -= (v & pn[i])*pn[i];
        }
    }

    // No-slip walls: the patch value (last, so it wins at corner points)
    if (noSlip)
    {
        forAll(pbm, patchi)
        {
            const polyPatch& pp = pbm[patchi];

            if
            (
                pp.coupled()
             || polyPatch::constraintType(pp.type())
             || !psi.boundaryField()[patchi].fixesValue()
            )
            {
                continue;
            }

            const vectorField fv
            (
                primitivePatchInterpolation(pp).faceToPointInterpolate
                (
                    psi.boundaryField()[patchi]
                )
            );

            const labelList& mp = pp.meshPoints();

            forAll(mp, i)
            {
                pv[mp[i]] = fv[i];
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::interpolationCellPointNormalFree<Type>::interpolationCellPointNormalFree
(
    const GeometricField<Type, fvPatchField, volMesh>& psi
)
:
    interpolationCellPoint<Type>(psi)
{
    correctBoundaryPoints
    (
        psi,
        const_cast<GeometricField<Type, pointPatchField, pointMesh>&>
        (
            this->psip_
        ),
        false
    );
}


template<class Type>
Foam::interpolationCellPointNoSlip<Type>::interpolationCellPointNoSlip
(
    const GeometricField<Type, fvPatchField, volMesh>& psi
)
:
    interpolationCellPoint<Type>(psi)
{
    correctBoundaryPoints
    (
        psi,
        const_cast<GeometricField<Type, pointPatchField, pointMesh>&>
        (
            this->psip_
        ),
        true
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    // Vector fields only (the correction is a velocity condition)
    makeInterpolationType(interpolationCellPointNormalFree, vector);
    makeInterpolationType(interpolationCellPointNoSlip, vector);
}

// ************************************************************************* //
