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
    Foam::interpolationCellPointFluxCorrected

Description
    cellPointNoSlip interpolation of a velocity field whose point values are
    corrected so that the interpolated field carries no net volume flux out of
    any cell.

    Inside a cell the cellPoint interpolant is linear on each tet (cell centre,
    face base point, two face points). The tets of one cell share their inner
    faces, and the face triangles carry point values only, so the net flux of
    the interpolant out of a cell is

        r_c = sum_faces sum_tris S_tri . (u_a + u_b + u_c)/3

    independent of the cell-centre value. With r_c != 0 a uniform parcel cloud
    advected by the interpolant does not stay uniform: parcels pile up in cells
    with r_c < 0, whatever the time step (the bias converges to the exact
    trajectories of a compressible field).

    The point values are changed by the minimum-norm correction
        du = P B^T lambda,   (B P B^T) lambda = -r
    (B: point values -> cell net flux, P: per-point projection keeping the
    boundary conditions: zero on no-slip walls, tangential on slip and wedge
    patches), solved by matrix-free conjugate gradients. After it every cell
    has zero net interpolated flux, up to the cells whose every point is
    fixed (e.g. a cell with all its points on no-slip walls).

    The tets inside a cell keep a (zero-mean) divergence: the correction
    removes the cell-level accumulation only.

    The CG is warm-started from the previous call's multipliers (one field per
    run: meant for the single carrier velocity), so a frozen flow costs the
    full solve once and a residual check afterwards.

    Parallel: point sums are synchronised; the boundary projection is built
    per processor (a point on a slip patch of one processor only is treated
    as free on the others). Relative tolerance 1e-10, 5000 iterations.

SourceFiles
    interpolationCellPointFluxCorrected.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_interpolationCellPointFluxCorrected_H
#define Foam_interpolationCellPointFluxCorrected_H

#include "interpolationCellPoint.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Correct psip so that the cellPoint interpolant has zero net flux out of
//  every cell. Returns (max |r_c|/V_c) before and after.
Pair<scalar> fluxCorrectPoints
(
    const volVectorField& psi,
    GeometricField<vector, pointPatchField, pointMesh>& psip
);


template<class Type>
class interpolationCellPointFluxCorrected
:
    public interpolationCellPoint<Type>
{
public:

    TypeName("cellPointFluxCorrected");

    explicit interpolationCellPointFluxCorrected
    (
        const GeometricField<Type, fvPatchField, volMesh>& psi
    );
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
