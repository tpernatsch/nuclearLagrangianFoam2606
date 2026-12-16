#!/usr/bin/env python3
"""Fine-grid reference for the deposition of small particles in a wedge case of setupCase.py.

Solves dN/dt + div(u N) = div(D grad N) - settling + uniform replacement in (r, z), N = 0 on all walls and on the
free surface, on its own grid, graded to the walls. The flow is frozen: the nodal stream function psi of the mesh
fluxes phi (as interpolationWedgeStreamFunction) is interpolated with a cubic spline and the new fluxes are its
differences, so every cell conserves volume exactly. Central convection (no numerical diffusion), BDF2 in time.
Use it instead of particleConcentrationFoam on wedges: on the case mesh that solver is up to several times off
(analysis/EkanayakeLiftForce.pdf, B.8).

usage: python3 referenceDeposition.py <case>/eulerian [options]     (after particleConcentrationFoam: its D_<label> are read)
  --sizes d1nm,d100nm   labels (default: all up to 1 um)
  --tend 2000           [s] end of the transient, from a uniform N = 1 (0: steady state only)
  --windows 1000-2000,1750-2000     averaging windows of the transient [s]
  --cells 160x400       cells in r and z (default 160 x 400; 160 x 600 above 50 mm height)
  --dt 1                [s] time step
Each size is solved on this grid and on one 1.6 times coarser; the change of v_d between them is the last column.

Output in <case>/eulerian/postProcessing:
  referenceDeposition.dat   columns as depositionVelocity.dat with 'steady' or the window as time, plus grid_change.
                            steady: unit source, N_mean = residence time; windows: N_mean = 1
  reference_<label>.npz     rf, zf (cell faces), psi, N_steady, N_end (mean 1), J_<patch> (steady flux / N_mean, along the patch)
Not included: inertia, lift, changes of the flow in time. Compare parcels with the SAME time window, not with 'steady':
100 nm particles are still far from it after 2000 s."""
import argparse, os, re, sys, time, warnings
warnings.filterwarnings("ignore", message="A NumPy version")
try:
    import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
    from scipy.interpolate import RectBivariateSpline, griddata
    from scipy.optimize import brentq
except (ImportError, AttributeError):       # a newer numpy in ~/.local breaks the system scipy: retry without ~/.local
    if sys.flags.no_user_site or __name__ != "__main__":
        raise
    print("scipy does not load with the numpy of ~/.local: restarting with python3 -s", flush=True)
    sys.stderr.flush(); os.execv(sys.executable, [sys.executable, "-s", *sys.argv])
trapz = getattr(np, "trapezoid", None) or np.trapz

PATCH = {"inner": "innerWall", "side": "outerWall", "bottom": "bottom", "top": "freeSurface"}


def read_list(path):
    t = open(path).read()
    m = re.search(r"\n(\d+)\s*\n?\(\n", t)
    return int(m[1]), t[m.end():]


def internal(path):
    t = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", t)
    if not m:
        raise SystemExit(f"{path}: no non-uniform internalField")
    return np.array(t[m.end():].split(None, int(m[1]))[:int(m[1])], float), t


def stream_function(e):
    """Nodal psi (u_z = dpsi/ds, u_r = -(dpsi/dz)/r, s = r^2/2) of the closed flow phi on a tensor-product wedge mesh."""
    pm = os.path.join(e, "constant/polyMesh")
    n, t = read_list(f"{pm}/points"); P = np.array([l.strip("()").split() for l in t.split("\n")[:n]], float)
    n, t = read_list(f"{pm}/faces"); F = [list(map(int, re.search(r"\((.*)\)", l)[1].split())) for l in t.split("\n")[:n]]
    n, t = read_list(f"{pm}/owner"); own = np.array(t.split(None, n)[:n], int)
    nI, t = read_list(f"{pm}/neighbour"); nei = np.array(t.split(None, nI)[:nI], int)
    phi = np.zeros(len(F)); q, _ = internal(f"{e}/0/phi"); phi[:nI] = q
    rp, zp = np.hypot(P[:, 0], P[:, 1]), P[:, 2]; far = rp > 1e-6
    alpha = 2 * np.abs(np.arctan2(P[far, 1], P[far, 0])).max()
    if not 1e-3 < alpha < 0.3:
        raise SystemExit(f"{e}: not a wedge about the z axis (angle {np.degrees(alpha):.3g} deg)")
    key = np.c_[np.round(rp * np.cos(alpha / 2) / 1e-9), np.round(zp / 1e-9)].astype(np.int64)
    uq, inv = np.unique(key, axis=0, return_inverse=True); inv = inv.ravel(); R, Z = uq.T * 1e-9
    ru, zu = np.unique(R), np.unique(Z)
    if len(ru) * len(zu) != len(uq):
        raise SystemExit(f"{e}: the (r, z) mesh is not a tensor product")
    cc = np.zeros((own.max() + 1, 2)); cn = np.zeros(len(cc))
    for c, f in list(zip(own, F)) + list(zip(nei, F[:nI])):
        for p in set(inv[f]):
            cc[c] += R[p], Z[p]; cn[c] += 1
    cc /= cn[:, None]
    I, J, B, wall = [], [], [], set(np.where(R < 1e-8)[0])
    for i, f in enumerate(F):
        k = list(dict.fromkeys(inv[f]))
        if len(k) != 2:
            continue                                        # wedge faces
        a, b = k; nr, nz = Z[b] - Z[a], R[a] - R[b]
        s = np.sign(((R[a] + R[b]) / 2 - cc[own[i], 0]) * nr + ((Z[a] + Z[b]) / 2 - cc[own[i], 1]) * nz)
        I.append(a); J.append(b); B.append(-s * phi[i] / (2 * np.tan(alpha / 2)))
        if i >= nI:
            wall |= {a, b}
    M, B = len(I), np.array(B)
    A = sp.csr_matrix((np.r_[np.ones(M), -np.ones(M)], (np.r_[:M, :M], np.r_[J, I])), shape=(M, len(uq)))
    fr = np.setdiff1d(np.arange(len(uq)), list(wall)); psi = np.zeros(len(uq)); Af = A[:, fr]
    psi[fr] = sla.spsolve((Af.T @ Af).tocsc(), Af.T @ B)
    mis = np.sqrt(((A @ psi - B) ** 2).mean() / (B ** 2).mean())
    print(f"stream function: {len(ru)} x {len(zu)} nodes, flux mismatch {mis:.1e}")
    if mis > 1e-3:
        raise SystemExit("the fluxes are not those of a closed, volume-conserving flow (inlet or outlet?)")
    G = np.zeros((len(ru), len(zu))); G[np.searchsorted(ru, R), np.searchsorted(zu, Z)] = psi
    return ru, zu, G, cc, alpha


def graded(L, n, h, two):
    """n + 1 tanh-clustered points on [0, L], first cell h at the far end (two: at both ends)."""
    f = ((lambda b, x: .5 * (1 + np.tanh(b * (x - .5)) / np.tanh(b / 2))) if two else (lambda b, x: np.tanh(b * x) / np.tanh(b)))
    b = brentq(lambda b: L * (1 - f(b, 1 - 1 / n)) - h, 1e-3, 60)
    x = L * f(b, np.linspace(0, 1, n + 1)); x[0], x[-1] = 0, L
    return x


class Solver:
    def __init__(s, flow, Dc, vs, nr, nz, h0):
        ru, zu, G, cc, alpha = flow; Rw, H = ru[-1], zu[-1] - zu[0]; Ri = ru[0] if ru[0] > 1e-6 else 0.
        s.rf, s.zf = Ri + graded(Rw - Ri, nr, h0, Ri > 0), graded(H, nz, h0, True); rf, zf = s.rf, s.zf
        sf = rf ** 2 / 2; ds, dz = np.diff(sf), np.diff(zf); rc, zc = .5 * (rf[1:] + rf[:-1]), .5 * (zf[1:] + zf[:-1])
        x = lambda r: (r ** 2 - Ri ** 2) / (Rw ** 2 - Ri ** 2)
        s.psi = RectBivariateSpline(x(ru), (zu - zu[0]) / H, G, s=0)(x(rf), zf / H)
        s.psi[[0, -1]] = 0; s.psi[:, [0, -1]] = 0
        Fr, Fz = -np.diff(s.psi, axis=1), np.diff(s.psi, axis=0)
        X = np.stack(np.meshgrid(rc, zc + zu[0], indexing="ij"), -1)
        D, near = griddata(cc, Dc, X, "linear"), griddata(cc, Dc, X, "nearest"); D = np.where(np.isnan(D), near, D)
        s.shape, n = (nr, nz), nr * nz; id = np.arange(n).reshape(nr, nz); T = []
        add = lambda a, b, v: T.append((np.ravel(a), np.ravel(b), np.ravel(v)))

        def faces(L, R, F, g):                              # equal weights: skew-symmetric convection, stable on any grid
            for c, v in ((L, .5 * F + g), (R, .5 * F - g)):
                add(L, c, v); add(R, c, -v)
        har = lambda a, b: 2 / (1 / a + 1 / b)
        faces(id[:-1], id[1:], Fr[1:-1], har(D[1:], D[:-1]) * (rf[1:-1] / np.diff(rc))[:, None] * dz)
        faces(id[:, :-1], id[:, 1:], Fz[:, 1:-1] - vs * ds[:, None], har(D[:, 1:], D[:, :-1]) * ds[:, None] / np.diff(zc))
        S = {"side": (id[-1], D[-1] * Rw * dz / (Rw - rc[-1]), Rw * H), "bottom": (id[:, 0], (D[:, 0] / zc[0] + vs) * ds, ds.sum()),
             "top": (id[:, -1], D[:, -1] * ds / (H - zc[-1]), ds.sum())}
        if Ri > 0:
            S = {"inner": (id[0], D[0] * Ri * dz / (rc[0] - Ri), Ri * H), **S}
        s.sink, s.w, k2 = S, np.zeros(n), 2 * np.tan(alpha / 2)
        for c, g, _ in S.values():
            add(c, c, g); np.add.at(s.w, c, g)
        s.V = np.outer(ds, dz).ravel(); s.Vt = s.V.sum(); s.Vw = s.Vt * k2
        s.area = {k: a * k2 for k, (_, _, a) in S.items()}; s.A = {k: a for k, (_, _, a) in S.items()}
        s.len = {k: (dz if k in ("inner", "side") else ds) * (Ri if k == "inner" else Rw if k == "side" else 1) for k in S}
        r, c, v = (np.concatenate(q) for q in zip(*T)); s.K = sp.csr_matrix((v, (r, c)), shape=(n, n))

    def flux(s, N):
        return {k: float(g @ N[c]) / s.A[k] for k, (c, g, _) in s.sink.items()}     # v_d for mean N = 1 [m/s]

    def steady(s):
        N = sla.splu(s.K.tocsc()).solve(s.V)
        return N * s.Vt / (s.V @ N)

    def transient(s, tend, dt):
        """Uniform start, deposited particles put back uniformly (implicit, Sherman-Morrison). Returns N(tend), t, v_d(t)."""
        def lu(a):
            L = sla.splu((a * sp.diags(s.V) + s.K).tocsc()); x = L.solve(s.V / s.Vt)
            return lambda b: (lambda y: y + x * (s.w @ y) / (1 - s.w @ x))(L.solve(b))
        N = np.ones(len(s.V)); t, f, dep = [], [], 0.
        step = lu(20 / dt)
        for i in range(20):                                 # first dt: 20 backward-Euler steps
            N = step(s.V * N * 20 / dt); dep += s.w @ N * dt / 20 / s.Vt
        t.append(dt); f.append(list(s.flux(N).values())); No = np.ones(len(N)); step = lu(1.5 / dt); excess = 0.
        for i in range(2, int(round(tend / dt)) + 1):
            No, N = N, step(s.V * (2 * N - .5 * No) / dt); dep += s.w @ N * dt / s.Vt
            t.append(i * dt); f.append(list(s.flux(N).values()))
            if i % 50 == 0:
                excess = max(excess, N.max() - 1 - dep)
        # maximum principle: N <= 1 + fraction deposited
        return N, np.array(t), np.array(f), excess


def diameter(label):
    m = re.fullmatch(r"d([\dp.]+)(nm|um)", label)
    return float(m[1].replace("p", ".")) * (1e-9 if m[2] == "nm" else 1e-6)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("eulerian"); ap.add_argument("--sizes"); ap.add_argument("--tend", type=float, default=2000.)
    ap.add_argument("--windows", default="1000-2000,1750-2000"); ap.add_argument("--cells"); ap.add_argument("--dt", type=float, default=1.)
    o = ap.parse_args(); e = o.eulerian.rstrip("/")
    txt = open(f"{e}/constant/particleConcentrationProperties").read()
    num = lambda k: float(re.search(rf"^{k}\s+([\d.eE+-]+)\s*;", txt, re.M)[1])
    drift = re.search(r"^drift\s+(\w+)", txt, re.M)[1] in ("yes", "on", "true")
    labels = o.sizes.split(",") if o.sizes else re.search(r"^labels\s*\(([^)]*)\)", txt, re.M)[1].split()
    skip = [x for x in labels if diameter(x) > 1e-6 * (1 + 1e-9)]; labels = [x for x in labels if x not in skip]
    if skip:
        print("skipped, above 1 um (inertia and lift matter, no steady state):", *skip)
    times = sorted((x for x in os.listdir(e) if re.fullmatch(r"\d+(\.\d+)?", x) and os.path.exists(f"{e}/{x}/D_{labels[0]}")), key=float)
    if not times:
        raise SystemExit(f"{e}: no D_{labels[0]}; run particleConcentrationFoam first")
    flow = stream_function(e); H = flow[1][-1] - flow[1][0]
    nr, nz = map(int, o.cells.split("x")) if o.cells else (160, 600 if H > .05 else 400)
    win = [(w, *map(float, w.split("-"))) for w in o.windows.split(",")] if o.tend > 0 else []
    for w, a, b in win:
        if not 0 <= a < b <= o.tend * (1 + 1e-9):
            raise SystemExit(f"window {w} is not inside 0-{o.tend:g} s")
    out = f"{e}/postProcessing"; os.makedirs(out, exist_ok=True)
    with open(f"{out}/referenceDeposition.dat", "w") as fo:
        fo.write("# time size patch area_m2 flux_per_s Nmean_per_m3 v_d_m_s balance grid_change\n")
        for lb in labels:
            t0 = time.time(); d = diameter(lb); D, _ = internal(f"{e}/{times[-1]}/D_{lb}")
            vs = (num("rhoParticle") - num("rho")) * 9.81 * d * d / (18 * num("mu")) if drift else 0.
            h0 = float(np.clip(1.5e-6 * (d / 1e-9) ** -.24, 1e-7, 2e-6)); res = []
            for k in (1.6, 1):                              # the coarser grid first: only for grid_change
                s = Solver(flow, D, vs, round(nr / k), round(nz / k), h0 * k); st = s.steady(); r = {"steady": s.flux(st)}
                if win:
                    N, t, f, ex = s.transient(o.tend, o.dt)
                    for w, a, b in win:
                        m = (t >= a) & (t <= b); r[w] = dict(zip(s.sink, trapz(f[m], t[m], axis=0) / np.ptp(t[m])))
                res.append(r)
            print(f"{lb}: {nr} x {nz}, first cell {1e6 * h0:.2f} um, max N steady {st.max():.3f}"
                  + (f", at {o.tend:g} s {N.max():.3f} (above the limit 1 + deposited by {max(ex, 0):.4f})" if win else "") + f", {time.time() - t0:.0f} s", flush=True)
            for w, v in res[1].items():
                tot = sum(v[p] * s.area[p] for p in v); Nm = s.Vw / tot if w == "steady" else 1.; bal = 0.
                for p in v:
                    q = v[p] * s.area[p] * Nm; bal += q / (tot * Nm)
                    fo.write(f"{w} {lb} {PATCH[p]} {s.area[p]:.10g} {q:.10g} {Nm:.10g} {v[p]:.10g} {bal:.10g} {v[p] / res[0][w][p] - 1:.4f}\n")
                vt = tot / sum(s.area.values()); c = sum(res[0][w][p] * s.area[p] for p in v) / sum(s.area.values())
                print(f"  {w:>10} v_d [um/s] all {1e6 * vt:.4g} ({100 * (vt / c - 1):+.1f} % on refining)  " + "  ".join(f"{PATCH[p]} {1e6 * v[p]:.4g}" for p in v), flush=True)
            fo.flush()
            J = {f"J_{PATCH[p]}": g * st[c] / s.len[p] for p, (c, g, _) in s.sink.items()}
            np.savez(f"{out}/reference_{lb}.npz", rf=s.rf, zf=s.zf, psi=s.psi, N_steady=st.reshape(s.shape),
                     **({"N_end": N.reshape(s.shape)} if win else {}), **J)


if __name__ == "__main__":
    main()
