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

#include "interpolationWedgeStreamFunction.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvcFlux.H"
#include "wedgePolyPatch.H"
#include "tetIndices.H"
#include "HashTable.H"
#include "processorPolyPatch.H"
#include "boundBox.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Type>
Foam::vector2D Foam::interpolationWedgeStreamFunction<Type>::toSZ
(
    const point& x,
    scalar& r,
    vector& er
) const
{
    const vector v = x - origin_;
    const scalar z = v & axis_;
    const vector vr = v - z*axis_;
    r = mag(vr);
    er = (r > VSMALL) ? vr/r : vector::zero;
    return vector2D(0.5*r*r, z);
}


template<class Type>
void Foam::interpolationWedgeStreamFunction<Type>::build()
{
    const fvMesh& mesh = this->psi_.mesh();
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    const label nProcs = UPstream::nProcs();
    const label myProc = UPstream::myProcNo();

    // Wedge geometry. Computed by every processor, then the master's copy is
    // used everywhere, so that all processors map points identically
    label w1 = -1, w2 = -1;
    forAll(pbm, patchi)
    {
        if (isA<wedgePolyPatch>(pbm[patchi]) && pbm[patchi].size())
        {
            (w1 < 0 ? w1 : w2) = patchi;
        }
    }
    bool geomOk = (w1 >= 0 && w2 >= 0);
    reduce(geomOk, andOp<bool>());
    if (!geomOk)
    {
        return;
    }

    scalar alpha = 0;
    {
        const wedgePolyPatch& p1 = refCast<const wedgePolyPatch>(pbm[w1]);
        const wedgePolyPatch& p2 = refCast<const wedgePolyPatch>(pbm[w2]);
        axis_ = normalised(p1.axis());
        const vector n1 = p1.n(), n2 = p2.n();
        const point c1 = p1.faceCentres()[0], c2 = p2.faceCentres()[0];
        const tensor M(n1, n2, axis_);
        origin_ = inv(M) & vector(n1 & c1, n2 & c2, 0);
        alpha =
            constant::mathematical::pi - acos(max(-1.0, min(1.0, n1 & n2)));
    }
    Pstream::broadcasts(UPstream::worldComm, axis_, origin_, alpha);

    const scalar cosHalf = cos(0.5*alpha);

    // 2-D nodes: points with the same (r, z), keyed by the rounded (r, z),
    // so that a node gets the same key on every processor
    const boundBox bb(pts, true);
    const scalar tol = 1e-8*mag(bb.span());

    labelList nodeOf(pts.size());
    DynamicList<vector2D> nodeSZ;
    DynamicList<scalar> nodeR;
    DynamicList<label> nodeKeys;
    {
        HashTable<label, FixedList<label, 2>> keyToNode(2*pts.size());
        forAll(pts, pi)
        {
            scalar r; vector er;
            const vector2D sz = toSZ(pts[pi], r, er);
            FixedList<label, 2> key;
            key[0] = label(std::llround(r/tol));
            key[1] = label(std::llround(sz.y()/tol));
            auto iter = keyToNode.find(key);
            if (iter.good())
            {
                nodeOf[pi] = iter.val();
            }
            else
            {
                // The cell's slice of the centre plane has its corners at
                // the midpoints of the front/back point pairs: r cos(alpha/2)
                const scalar rc = r*cosHalf;
                nodeOf[pi] = nodeSZ.size();
                keyToNode.insert(key, nodeSZ.size());
                nodeSZ.append(vector2D(0.5*rc*rc, sz.y()));
                nodeR.append(rc);
                nodeKeys.append(key[0]);
                nodeKeys.append(key[1]);
            }
        }
    }
    const label nLocalNodes = nodeSZ.size();

    // Face fluxes: the solver's phi if registered, else the flux of U
    tmp<surfaceScalarField> tphi;
    if (mesh.foundObject<surfaceScalarField>("phi"))
    {
        tphi.cref(mesh.lookupObject<surfaceScalarField>("phi"));
    }
    else
    {
        tphi = fvc::flux(this->psi_);
    }
    const surfaceScalarField& phi = tphi();

    // Local edges: target psi_j - psi_i = -Q_right/(2 tan(alpha/2)).
    // A processor face is on both processors: counted on the lower rank only
    DynamicList<label> eIJ;
    DynamicList<scalar> eC;
    label nSkipped = 0;

    forAll(faces, facei)
    {
        scalar flux = 0;
        if (facei < mesh.nInternalFaces())
        {
            flux = phi[facei];
        }
        else
        {
            const label patchi = pbm.whichPatch(facei);
            const polyPatch& pp = pbm[patchi];
            if (patchi == w1 || patchi == w2 || pp.empty())
            {
                continue;
            }
            if (pp.coupled())
            {
                const auto* procPp = isA<processorPolyPatch>(pp);
                if (!procPp)
                {
                    ++nSkipped;     // cyclics: not supported
                    continue;
                }
                if (procPp->myProcNo() > procPp->neighbProcNo())
                {
                    continue;
                }
            }
            flux = phi.boundaryField()[patchi][facei - pp.start()];
        }

        // Distinct nodes of the face
        label ni = -1, nj = -1, nOther = 0;
        for (const label pi : faces[facei])
        {
            const label n = nodeOf[pi];
            if (ni < 0) ni = n;
            else if (n != ni && nj < 0) nj = n;
            else if (n != ni && n != nj) ++nOther;
        }
        if (nj < 0 || nOther)
        {
            ++nSkipped;
            continue;
        }

        // Is the face area vector to the right of i -> j in the (r, z) plane?
        scalar rc; vector erc;
        toSZ(mesh.faceCentres()[facei], rc, erc);
        const vector& S = mesh.faceAreas()[facei];
        const vector2D S2(S & erc, S & axis_);
        const vector2D t(nodeR[nj] - nodeR[ni], nodeSZ[nj].y() - nodeSZ[ni].y());
        const vector2D nRight(t.y(), -t.x());
        const scalar Qright = ((nRight & S2) > 0) ? flux : -flux;

        eIJ.append(ni);
        eIJ.append(nj);
        eC.append(-Qright/(2*tan(0.5*alpha)));    // planar face, centre-plane nodes
    }

    // Pinned nodes (psi = 0): the axis, and in a closed domain (no net flux
    // through any non-coupled boundary) every boundary node, so that the
    // walls and the free surface are exact streamlines
    labelList pinnedLocal(nLocalNodes, 0);
    forAll(nodeR, n)
    {
        if (nodeR[n] < 10*tol) pinnedLocal[n] = 1;
    }
    {
        scalar bFlux = 0;
        scalar allFlux = sum(mag(phi.primitiveField()));
        forAll(pbm, patchi)
        {
            if (patchi == w1 || patchi == w2 || pbm[patchi].coupled()) continue;
            bFlux += sum(mag(phi.boundaryField()[patchi]));
        }
        reduce(bFlux, sumOp<scalar>());
        reduce(allFlux, sumOp<scalar>());
        if (bFlux < 1e-10*max(allFlux, VSMALL))
        {
            forAll(pbm, patchi)
            {
                if
                (
                    patchi == w1 || patchi == w2
                 || pbm[patchi].coupled() || pbm[patchi].empty()
                )
                {
                    continue;
                }
                for (const label pi : pbm[patchi].meshPoints())
                {
                    pinnedLocal[nodeOf[pi]] = 1;
                }
            }
        }
    }

    // Global least-squares problem, on the master: gather the nodes (by
    // key), the edges and the pinned flags of every processor
    List<labelList> gKeys(nProcs), gEdges(nProcs), gPinned(nProcs);
    List<scalarList> gC(nProcs);
    gKeys[myProc] = nodeKeys;
    gEdges[myProc] = eIJ;
    gPinned[myProc] = pinnedLocal;
    gC[myProc] = eC;
    Pstream::gatherList(gKeys);
    Pstream::gatherList(gEdges);
    Pstream::gatherList(gPinned);
    Pstream::gatherList(gC);

    List<scalarList> gPsi(nProcs);
    label nNodes = 0, nEdges = 0, nPinned = 0, iter = 0;
    scalar misRel = 0;

    if (UPstream::master())
    {
        HashTable<label, FixedList<label, 2>> keyToG;
        labelListList gOf(nProcs);
        forAll(gKeys, proci)
        {
            const labelList& k = gKeys[proci];
            gOf[proci].setSize(k.size()/2);
            forAll(gOf[proci], n)
            {
                FixedList<label, 2> key;
                key[0] = k[2*n];
                key[1] = k[2*n + 1];
                auto it = keyToG.find(key);
                if (it.good())
                {
                    gOf[proci][n] = it.val();
                }
                else
                {
                    const label g = keyToG.size();
                    keyToG.insert(key, g);
                    gOf[proci][n] = g;
                }
            }
        }
        nNodes = keyToG.size();

        boolList pinned(nNodes, false);
        DynamicList<label> eI, eJ;
        DynamicList<scalar> eCg;
        forAll(gOf, proci)
        {
            forAll(gOf[proci], n)
            {
                if (gPinned[proci][n]) pinned[gOf[proci][n]] = true;
            }
            const labelList& e = gEdges[proci];
            for (label k = 0; k < e.size()/2; ++k)
            {
                eI.append(gOf[proci][e[2*k]]);
                eJ.append(gOf[proci][e[2*k + 1]]);
                eCg.append(gC[proci][k]);
            }
        }
        nEdges = eI.size();
        forAll(pinned, n) if (pinned[n]) ++nPinned;
        if (!nPinned)
        {
            pinned[0] = true;
        }

        // L psi = b (graph Laplacian of the edges), Jacobi-PCG
        scalarField diag(nNodes, 0), b(nNodes, 0);
        forAll(eI, e)
        {
            diag[eI[e]] += 1; diag[eJ[e]] += 1;
            b[eI[e]] -= eCg[e]; b[eJ[e]] += eCg[e];
        }
        auto applyL = [&](const scalarField& x, scalarField& y)
        {
            y = 0;
            forAll(eI, e)
            {
                const scalar d = x[eJ[e]] - x[eI[e]];
                y[eI[e]] -= d;
                y[eJ[e]] += d;
            }
            forAll(y, n) if (pinned[n]) y[n] = 0;
        };

        static scalarField psiPrev;
        scalarField psiG(nNodes, 0);
        if (psiPrev.size() == nNodes) psiG = psiPrev;
        forAll(psiG, n) if (pinned[n]) psiG[n] = 0;
        forAll(b, n) if (pinned[n]) b[n] = 0;

        scalarField res(nNodes), z(nNodes), dir(nNodes), Ad(nNodes);
        applyL(psiG, Ad);
        res = b - Ad;
        forAll(z, n) z[n] = (pinned[n] || diag[n] <= 0) ? 0 : res[n]/diag[n];
        dir = z;
        scalar rz = sum(res*z);
        const scalar bNorm = max(sqrt(sum(sqr(b))), VSMALL);
        while (iter < 20000 && sqrt(sum(sqr(res))) > 1e-12*bNorm)
        {
            applyL(dir, Ad);
            const scalar dAd = sum(dir*Ad);
            if (mag(dAd) < VSMALL) break;
            const scalar a = rz/dAd;
            psiG += a*dir;
            res -= a*Ad;
            forAll(z, n) z[n] = (pinned[n] || diag[n] <= 0) ? 0 : res[n]/diag[n];
            const scalar rzNew = sum(res*z);
            dir = z + (rzNew/rz)*dir;
            rz = rzNew;
            ++iter;
        }
        psiPrev = psiG;

        // Mismatch of the fit, relative to the rms flux
        scalar mis = 0, ref = 0;
        forAll(eI, e)
        {
            mis += sqr(psiG[eJ[e]] - psiG[eI[e]] - eCg[e]);
            ref += sqr(eCg[e]);
        }
        misRel = sqrt(mis/max(ref, VSMALL));

        forAll(gOf, proci)
        {
            gPsi[proci].setSize(gOf[proci].size());
            forAll(gOf[proci], n)
            {
                gPsi[proci][n] = psiG[gOf[proci][n]];
            }
        }
    }

    Pstream::broadcast(gPsi);
    Pstream::broadcasts
    (
        UPstream::worldComm, nNodes, nEdges, nPinned, iter, misRel
    );
    const scalarList& psiN = gPsi[myProc];

    // Cell triangles from each cell's face on the first wedge patch (local)
    const cellList& cells = mesh.cells();
    cellTris_.setSize(cells.size());
    DynamicList<FixedList<vector2D, 3>> tSZ;
    DynamicList<vector2D> tG;
    DynamicList<label> tC;
    label nBadCells = 0;
    ec_ = Zero;
    scalar fitErr = 0, fitRef = 0;

    forAll(cells, celli)
    {
        label wf = -1;
        for (const label facei : cells[celli])
        {
            if (!mesh.isInternalFace(facei) && pbm.whichPatch(facei) == w1)
            {
                wf = facei;
                break;
            }
        }
        if (wf < 0)
        {
            ++nBadCells;
            continue;
        }

        // Polygon of distinct nodes
        DynamicList<label> poly;
        for (const label pi : faces[wf])
        {
            const label n = nodeOf[pi];
            if (poly.empty() || (poly.last() != n && poly.first() != n))
            {
                poly.append(n);
            }
        }
        if (poly.size() < 3)
        {
            ++nBadCells;
            continue;
        }

        vector2D c(Zero);
        for (const label n : poly) c += nodeSZ[n];
        c /= poly.size();

        scalar rC; vector erC;
        toSZ(mesh.cellCentres()[celli], rC, erC);
        if (mag(ec_) < 0.5) ec_ = erC;
        const vector& Uc = this->psi_[celli];
        const scalar Ur = Uc & erC, Uz = Uc & axis_;

        // Gradient per triangle: g = g0 + psiC*h
        const label nT = poly.size();
        List<vector2D> g0(nT), h(nT);
        List<scalar> A(nT), rk(nT);
        for (label k = 0; k < nT; ++k)
        {
            const vector2D& a = nodeSZ[poly[k]];
            const vector2D& bb = nodeSZ[poly[(k + 1) % nT]];
            const scalar m11 = a.x() - c.x(), m12 = a.y() - c.y();
            const scalar m21 = bb.x() - c.x(), m22 = bb.y() - c.y();
            const scalar det = m11*m22 - m12*m21;
            A[k] = 0.5*mag(det);
            rk[k] = sqrt(2*max((a.x() + bb.x() + c.x())/3, VSMALL));
            if (mag(det) < VSMALL)
            {
                g0[k] = Zero; h[k] = Zero; A[k] = 0;
                continue;
            }
            // inverse of [[m11 m12][m21 m22]]
            const scalar i11 = m22/det, i12 = -m12/det, i21 = -m21/det, i22 = m11/det;
            const scalar pa = psiN[poly[k]], pb = psiN[poly[(k + 1) % nT]];
            g0[k] = vector2D(i11*pa + i12*pb, i21*pa + i22*pb);
            h[k] = -vector2D(i11 + i12, i21 + i22);
        }

        scalar num = 0, den = 0;
        for (label k = 0; k < nT; ++k)
        {
            const scalar r = rk[k];
            const scalar e1 = g0[k].x() - Uz;
            const scalar e2 = -g0[k].y()/r - Ur;
            num += A[k]*(h[k].x()*e1 + (-h[k].y()/r)*e2);
            den += A[k]*(sqr(h[k].x()) + sqr(h[k].y()/r));
        }
        const scalar psiC = (den > VSMALL) ? -num/den : 0;

        labelList& ct = cellTris_[celli];
        ct.setSize(nT);
        for (label k = 0; k < nT; ++k)
        {
            FixedList<vector2D, 3> v;
            v[0] = c;
            v[1] = nodeSZ[poly[k]];
            v[2] = nodeSZ[poly[(k + 1) % nT]];
            ct[k] = tSZ.size();
            tSZ.append(v);
            const vector2D g = g0[k] + psiC*h[k];
            tG.append(g);
            tC.append(celli);

            const scalar r = rk[k];
            fitErr += A[k]*(sqr(g.x() - Uz) + sqr(-g.y()/r - Ur));
            fitRef += A[k]*(sqr(Uz) + sqr(Ur));
        }
    }

    triSZ_.transfer(tSZ);
    triGrad_.transfer(tG);
    triCell_.transfer(tC);
    valid_ = true;

    reduce(fitErr, sumOp<scalar>());
    reduce(fitRef, sumOp<scalar>());
    reduce(nBadCells, sumOp<label>());
    reduce(nSkipped, sumOp<label>());

    static label nReport = 0;
    if (nReport < 3 || debug)
    {
        Info<< "wedgeStreamFunction(" << this->psi_.name() << "): alpha "
            << alpha << ", " << nNodes << " nodes, " << nEdges << " edges ("
            << nSkipped << " faces skipped), " << nPinned << " pinned nodes, "
            << iter << " CG iterations, flux mismatch (rms rel) "
            << misRel << ", velocity fit (rms rel) "
            << sqrt(fitErr/max(fitRef, VSMALL)) << ", " << nBadCells
            << " cells without triangles";
        if (UPstream::parRun())
        {
            Info<< ", " << nProcs << " processors";
        }
        Info<< endl;
        ++nReport;
    }
}


template<class Type>
Foam::label Foam::interpolationWedgeStreamFunction<Type>::findTri
(
    const label celli,
    const vector2D& sz,
    bool& found
) const
{
    found = true;
    auto inside = [&](const label t, scalar& minB)
    {
        const FixedList<vector2D, 3>& v = triSZ_[t];
        const vector2D e1 = v[1] - v[0], e2 = v[2] - v[0], d = sz - v[0];
        const scalar det = e1.x()*e2.y() - e1.y()*e2.x();
        if (mag(det) < VSMALL) { minB = -GREAT; return false; }
        const scalar b1 = (d.x()*e2.y() - d.y()*e2.x())/det;
        const scalar b2 = (e1.x()*d.y() - e1.y()*d.x())/det;
        minB = min(min(b1, b2), 1 - b1 - b2);
        return minB >= -1e-9;
    };

    label best = -1;
    scalar bestB = -GREAT, mb;

    for (const label t : cellTris_[celli])
    {
        if (inside(t, mb)) return t;
        if (mb > bestB) { bestB = mb; best = t; }
    }

    const fvMesh& mesh = this->psi_.mesh();
    for (const label nb : mesh.cellCells()[celli])
    {
        for (const label t : cellTris_[nb])
        {
            if (inside(t, mb)) return t;
            if (mb > bestB) { bestB = mb; best = t; }
        }
    }
    for (const label pi : mesh.cellPoints()[celli])
    {
        for (const label nb : mesh.pointCells()[pi])
        {
            for (const label t : cellTris_[nb])
            {
                if (inside(t, mb)) return t;
                if (mb > bestB) { bestB = mb; best = t; }
            }
        }
    }

    found = false;
    return best;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::interpolationWedgeStreamFunction<Type>::interpolationWedgeStreamFunction
(
    const GeometricField<Type, fvPatchField, volMesh>& psi
)
:
    interpolationCellPoint<Type>(psi),
    valid_(false),
    origin_(Zero),
    axis_(Zero),
    ec_(Zero)
{
    build();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Type Foam::interpolationWedgeStreamFunction<Type>::interpolate
(
    const barycentric& coordinates,
    const tetIndices& tetIs,
    const label facei
) const
{
    if (!valid_)
    {
        return interpolationCellPoint<Type>::interpolate(coordinates, tetIs, facei);
    }

    const triFace tri(tetIs.faceTriIs(this->pMesh_));
    const pointField& pts = this->pMesh_.points();
    const point x =
        this->pMesh_.cellCentres()[tetIs.cell()]*coordinates[0]
      + pts[tri[0]]*coordinates[1]
      + pts[tri[1]]*coordinates[2]
      + pts[tri[2]]*coordinates[3];

    scalar r; vector er;
    const vector2D sz = toSZ(x, r, er);
    bool found;
    const label t = findTri(tetIs.cell(), sz, found);
    if (t < 0)
    {
        return interpolationCellPoint<Type>::interpolate(coordinates, tetIs, facei);
    }

    const vector2D& g = triGrad_[t];
    const scalar uz = g.x();
    const scalar ur = (r > VSMALL) ? -g.y()/r : 0;

    return ur*er + uz*axis_;
}


template<class Type>
bool Foam::interpolationWedgeStreamFunction<Type>::advect
(
    const point& x0,
    const label celli,
    const scalar dt,
    point& x1,
    scalar& dtUsed
) const
{
    x1 = x0;
    dtUsed = 0;
    if (!valid_)
    {
        return false;
    }

    scalar r0; vector er;
    vector2D p = toSZ(x0, r0, er);
    if (r0 < VSMALL) er = ec_;
    const point base = x0 - (((x0 - origin_) & axis_)*axis_) - r0*er;

    bool found;
    label t = findTri(celli, p, found);
    if (t < 0)
    {
        return false;
    }

    scalar tLeft = dt;
    label nCross = 0;
    while (tLeft > 0 && nCross < 10000)
    {
        const FixedList<vector2D, 3>& v = triSZ_[t];
        const vector2D& g = triGrad_[t];
        const vector2D vel(-g.y(), g.x());     // (ds/dt, dz/dt)
        const scalar magV = mag(vel);
        if (magV < VSMALL)
        {
            tLeft = 0;      // at rest
            break;
        }

        // Barycentric coordinates of p and their rates
        const vector2D e1 = v[1] - v[0], e2 = v[2] - v[0], d = p - v[0];
        const scalar det = e1.x()*e2.y() - e1.y()*e2.x();
        if (mag(det) < VSMALL)
        {
            tLeft = 0;
            break;
        }
        FixedList<scalar, 3> lam, dlam;
        lam[1] = (d.x()*e2.y() - d.y()*e2.x())/det;
        lam[2] = (e1.x()*d.y() - e1.y()*d.x())/det;
        lam[0] = 1 - lam[1] - lam[2];
        dlam[1] = (vel.x()*e2.y() - vel.y()*e2.x())/det;
        dlam[2] = (e1.x()*vel.y() - e1.y()*vel.x())/det;
        dlam[0] = -dlam[1] - dlam[2];

        scalar tExit = GREAT;
        for (label i = 0; i < 3; ++i)
        {
            if (dlam[i] < 0)
            {
                tExit = min(tExit, max(lam[i], scalar(0))/(-dlam[i]));
            }
        }

        if (tExit >= tLeft)
        {
            p += tLeft*vel;
            tLeft = 0;
            break;
        }

        // To the edge, then a small step into the next triangle (well
        // beyond the 1e-9 tolerance of findTri, or the point may still
        // count as inside this triangle)
        p += tExit*vel;
        tLeft -= tExit;
        const scalar h = min(1e-7*sqrt(mag(det)), tLeft*magV);
        const vector2D pn = p + (h/magV)*vel;
        const label tn = findTri(triCell_[t], pn, found);
        p = pn;
        tLeft -= h/magV;
        if (!found || tn < 0)
        {
            // Out of the local triangles: across a processor boundary (or
            // an open boundary). Stop just beyond it; the rest of the time
            // is taken on the other side
            break;
        }
        t = tn;
        ++nCross;
    }

    if (nCross >= 10000)
    {
        tLeft = 0;      // give up: stay at the last point
    }
    dtUsed = dt - max(tLeft, scalar(0));

    const scalar r1 = sqrt(2*max(p.x(), scalar(0)));
    x1 = base + p.y()*axis_ + r1*er;
    return true;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeInterpolationType(interpolationWedgeStreamFunction, vector);
}

// ************************************************************************* //
