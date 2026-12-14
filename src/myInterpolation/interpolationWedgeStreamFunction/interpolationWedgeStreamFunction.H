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
    Foam::interpolationWedgeStreamFunction

Description
    Velocity interpolation for axisymmetric (wedge) meshes from a Stokes
    stream function, exactly divergence-free in the axisymmetric sense.

    With s = r^2/2, an axisymmetric incompressible flow is an ordinary 2-D
    incompressible flow in the (s, z) plane (r dr dz = ds dz):
        ds/dt = r u_r = -dpsi/dz,     dz/dt = u_z = dpsi/ds
    psi is defined at the 2-D nodes of the mesh (front/back point pairs).
    The volume flux through a face between nodes i and j, over the wedge
    angle alpha, is -alpha (psi_j - psi_i) to the right of i -> j; psi is the
    least-squares fit to the face fluxes phi (exact when every cell
    balances), with psi = 0 on the axis. Each cell's slice polygon (its face
    on a wedge patch) is fanned into triangles in (s, z) from a centre node,
    whose psi is fitted to the cell-centre velocity. psi is linear in (s, z)
    on each triangle, so
        u_z = dpsi/ds,   u_r = -(dpsi/dz)/r
    is exactly divergence-free, finite on the axis, has zero normal velocity
    on walls and on the free surface, and moving in (s, z) along it keeps
    psi constant.

    Only the (barycentric, tetIndices) interpolate is replaced, the one the
    parcel tracking uses. Parcels are assumed on the wedge centre plane.
    Falls back to plain cellPoint on non-wedge meshes.

    Parallel: psi is solved once for the whole mesh on the master (nodes
    matched across processors by their (r, z)); triangles are local, and a
    path leaving the local mesh stops just across the processor boundary.

    With midpointTracking, KinematicParcel moves parcels to the end point of
    the exact path (advect) instead of taking a midpoint step.

SourceFiles
    interpolationWedgeStreamFunction.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_interpolationWedgeStreamFunction_H
#define Foam_interpolationWedgeStreamFunction_H

#include "interpolationCellPoint.H"
#include "FixedList.H"
#include "exactAdvection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

template<class Type>
class interpolationWedgeStreamFunction
:
    public interpolationCellPoint<Type>,
    public exactAdvection
{
    // Private Data

        bool valid_;
        point origin_;
        vector axis_;

        //- (s, z) of each triangle's vertices, and its (dpsi/ds, dpsi/dz)
        List<FixedList<vector2D, 3>> triSZ_;
        List<vector2D> triGrad_;

        //- Triangles of each cell, and the cell of each triangle
        labelListList cellTris_;
        labelList triCell_;

        //- Radial direction of the wedge centre plane (for parcels on the axis)
        vector ec_;


    // Private Member Functions

        void build();

        vector2D toSZ(const point& x, scalar& r, vector& er) const;

        //- Triangle containing sz in cell celli or its neighbours; if none,
        //  the nearest (found = false), -1 if the cell has no triangles
        label findTri
        (
            const label celli,
            const vector2D& sz,
            bool& found
        ) const;


public:

    TypeName("wedgeStreamFunction");

    explicit interpolationWedgeStreamFunction
    (
        const GeometricField<Type, fvPatchField, volMesh>& psi
    );


    // Member Functions

        using interpolationCellPoint<Type>::interpolate;

        virtual Type interpolate
        (
            const barycentric& coordinates,
            const tetIndices& tetIs,
            const label facei = -1
        ) const;

        virtual bool advectionValid() const
        {
            return valid_;
        }

        //- Exact path in (s, z): straight with constant speed in each
        //  triangle, so psi is kept to rounding error
        virtual bool advect
        (
            const point& x0,
            const label celli,
            const scalar dt,
            point& x1,
            scalar& dtUsed
        ) const;
};

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
