"""
fea_check.py: modal FEA of any design (params.py overrides), to check the Ritz model.

AI-assisted (Claude), per course AI policy.
Same model as plate_fea.py (Kirchhoff plate, Morley elements, scikit-fem; geometry from params.py),
copied here because plate_fea.py runs everything at import and is left unchanged.
Adds: (1) symmetry labels for each mode, (2) the in-air near/far level difference (ILD) by modal
superposition: each FEA mode is a 1-DOF oscillator with unit modal mass, squeeze-film damping and
the sound load projected on its shape (same damping, load and electrode averaging as ritz_model.py).
"""
import math
import sys

import numpy as np
import triangle
from matplotlib.tri import LinearTriInterpolator, Triangulation
from shapely.geometry import Polygon, box
from shapely.ops import unary_union
from skfem import Basis, BilinearForm, ElementTriMorley, MeshTri, asm, condense, solve
from skfem.helpers import dd, ddot, eye, trace
from skfem.utils import solver_eigen_scipy_sym

import params
from spec_check import UM


# ---------- copied from plate_fea.py (unchanged physics) ----------
def forms(E, nu, rho, t):
    C = lambda S: E / (1 + nu) * (S + nu / (1 - nu) * eye(trace(S), 2))
    k = BilinearForm(lambda u, v, w: t**3 / 12.0 * ddot(C(dd(u)), dd(v)))
    m = BilinearForm(lambda u, v, w: rho * t * u * v)
    return k, m


def mesh_poly(poly, h_fine, h_coarse, fine):
    V, S, holes = [], [], []
    def add_ring(coords):
        pts = list(coords)[:-1]; start = len(V)
        for a, b in zip(pts, pts[1:] + pts[:1]):
            L = math.dist(a, b); mid = ((a[0]+b[0])/2, (a[1]+b[1])/2)
            n = max(1, math.ceil(L / (h_fine if fine(*mid) else h_coarse)))
            V.extend([(a[0] + (b[0]-a[0]) * i / n, a[1] + (b[1]-a[1]) * i / n) for i in range(n)])
        idx = list(range(start, len(V))); S.extend(zip(idx, idx[1:] + idx[:1]))
    add_ring(poly.exterior.coords)
    for r in poly.interiors:
        add_ring(r.coords); rp = Polygon(r).representative_point(); holes.append((rp.x, rp.y))
    d = dict(vertices=np.array(V), segments=np.array(S))
    if holes: d["holes"] = np.array(holes)
    tri = triangle.triangulate(d, f"pq30a{0.433 * h_coarse**2:.3f}")
    return MeshTri(tri["vertices"].T, tri["triangles"].T)


def device(P):
    """Released POLY1 outline (um): plate x in [-s, s] (across the wings), y in [-W/2, W/2] (pivot line)."""
    s, W2, Sl = P.L_WING, P.W_PLATE / 2, P.SLIT
    rects = [box(-s, -W2, s, W2), box(-P.LEG_W/2, W2, P.LEG_W/2, W2 + P.L_LEG),
             box(-P.LEG_W/2, -W2 - P.L_LEG, P.LEG_W/2, -W2)]
    for sg in (1, -1):
        X = lambda u, v: (min(sg*u, sg*v), max(sg*u, sg*v)); x0 = s; b = P.SPR_BEAM; yf = W2 - P.SPR_FOLD
        for (u, v), ys in [((x0, x0+Sl), [(-P.SPR_GAP_IN/2, P.SPR_GAP_IN/2)]), ((x0+Sl, x0+Sl+b), [(-W2, W2)]),
                           ((x0+Sl+b, x0+2*Sl+b), [(yf, W2), (-W2, -yf)]), ((x0+2*Sl+b, x0+2*Sl+2*b), [(-W2, W2)]),
                           ((x0+2*Sl+2*b, x0+3*Sl+2*b+P.STEM_L), [(-P.STEM_W/2, P.STEM_W/2)])]:
            for y0, y1 in ys:
                rects.append(box(X(u, v)[0], y0, X(u, v)[1], y1))
    Y_LEG, X_STEM = W2 + P.L_LEG, s + 3*Sl + 2*P.SPR_BEAM + P.STEM_L
    clamp = lambda x: (np.abs(x[1]) > Y_LEG - 1e-3) | (np.abs(x[0]) > X_STEM - 1e-3)
    fine = lambda x, y: abs(x) > s - 5 or (abs(x) < P.LEG_W and abs(y) > W2 - 10)
    return unary_union(rects), clamp, fine


# ---------- modal analysis and in-air response ----------
def run(h_fine=5.0, h_coarse=40.0, nmodes=8, **over):
    P = params.get(**over)
    E, nu, rho, t = P.E_POLY, P.NU_POLY, P.RHO_POLY, P.T_POLY1 * UM
    poly, clamp, fine = device(P)
    mesh_um = mesh_poly(poly, h_fine, h_coarse, fine)
    m = MeshTri(mesh_um.p * UM, mesh_um.t)
    ib = Basis(m, ElementTriMorley())
    kf, mf = forms(E, nu, rho, t)
    K, M = asm(kf, ib), asm(mf, ib)
    D = ib.get_dofs(m.facets_satisfying(lambda x: clamp(x / UM), boundaries_only=True)).all()
    lam, X = solve(*condense(K, M, D=D), solver=solver_eigen_scipy_sym(k=nmodes, sigma=0.0))
    f = np.sqrt(np.abs(lam)) / (2 * np.pi)
    w = X[ib.nodal_dofs[0]]                          # vertex deflections, unit modal mass
    x, y = mesh_um.p                                 # um

    # symmetry of each mode across the pivot line (x) and along it (y)
    tri = Triangulation(x, y, mesh_um.t.T)
    def parity(wi, flip):
        g = LinearTriInterpolator(tri, wi)
        xm, ym = (-x, y) if flip == "x" else (x, -y)
        wm = np.asarray(g(xm, ym).filled(np.nan))
        ok = ~np.isnan(wm)
        return np.sum(wi[ok] * wm[ok]) / np.sum(wi[ok] ** 2)
    labels = []
    for i in range(len(f)):
        px, py = parity(w[:, i], "x"), parity(w[:, i], "y")
        labels.append(("rock" if px < -0.5 else "even" if px > 0.5 else "mix") + "/" +
                      ("even-y" if py > 0.5 else "odd-y" if py < -0.5 else "mix-y"))

    # lumped vertex areas (m^2) on the plate only
    tri_area = 0.5 * np.abs(np.cross(mesh_um.p[:, mesh_um.t[1]] - mesh_um.p[:, mesh_um.t[0]],
                                     mesh_um.p[:, mesh_um.t[2]] - mesh_um.p[:, mesh_um.t[0]], axis=0))
    Av = np.zeros(mesh_um.p.shape[1])
    for k in range(3):
        np.add.at(Av, mesh_um.t[k], tri_area / 3)
    Av *= UM**2
    on_plate = (np.abs(x) <= P.L_WING) & (np.abs(y) <= P.W_PLATE / 2)

    # squeeze-film damping per area: same Skvor numbers as hand_calcs.py / ritz_model.py
    holes, *_ = params.hole_grid(P)
    Nh = sum(1 for (hx, hy) in holes if hy > 0)
    A = P.W_PLATE * P.L_WING * UM**2
    r0, hg = P.BP_HOLE_D / 2 * UM, P.T_OX2 * UM
    Ar = Nh * np.pi * r0**2 / A
    B = Ar / 2 - Ar**2 / 8 - np.log(Ar) / 4 - 3 / 8
    b = (12 * P.MU_AIR * A**2 * B / (Nh * np.pi * hg**3)
         + 8 * P.MU_AIR * (P.T_SIN * UM) * A**2 / (Nh * np.pi * r0**4)) / A
    Wp = Av * on_plate
    C = b * (w * Wp[:, None]).T @ w                   # modal damping matrix

    # electrode averages (C1 over x > 0, C2 over x < 0)
    in_y = np.abs(y) <= P.W_PLATE / 2 - P.ELEC_INSET
    in_x = (np.abs(x) >= P.BP_GAP / 2) & (np.abs(x) <= P.L_WING - P.ELEC_INSET)
    e1 = ((x > 0) & in_x & in_y) * Av; e1 /= e1.sum()
    e2 = ((x < 0) & in_x & in_y) * Av; e2 /= e2.sum()

    def ild_at(freq):
        om = 2 * np.pi * freq
        load = np.exp(1j * om / P.C_AIR * (x * UM)) * Wp     # 1 Pa from +90 deg (the C1 side first)
        F = w.T @ load
        q = np.linalg.solve(np.diag(lam) - om**2 * np.eye(len(f)) + 1j * om * C, F)
        u = w @ q
        return 20 * np.log10(abs(e1 @ u) / abs(e2 @ u))

    i_r = next(i for i, l in enumerate(labels) if l.startswith("rock/even-y"))
    i_t = next(i for i, l in enumerate(labels) if l.startswith("even/even-y"))
    return dict(f=f, labels=labels, f_r=f[i_r], f_t=f[i_t], ild=ild_at(f[i_r]),
                ndof=ib.N, ntri=mesh_um.t.shape[1])


if __name__ == "__main__":
    import ritz_model as rz
    v2 = dict(T_POLY1=6.0, W_PLATE=1250.0, SPR_BEAM=6.0, LEG_W=5.3)
    # A Kirchhoff plate gives a strip J = w t^3/3 (thin-strip limit). For the near-square v2 leg
    # (5.3 x 6 um) that is ~2.7x Roark's J, so also run the FEA with the leg narrowed to the width
    # whose plate J equals Roark's J: torsion right, bending too soft. The two runs bracket the truth.
    a_, b_ = max(v2["LEG_W"], v2["T_POLY1"]), min(v2["LEG_W"], v2["T_POLY1"])
    J = a_ * b_**3 * (1 / 3 - 0.21 * (b_ / a_) * (1 - b_**4 / (12 * a_**4)))
    w_eq = 3 * J / v2["T_POLY1"] ** 3
    cases = [("v1 (current)", {}, {}),
             ("v2 (proposed), FEA legs true width (torsion too stiff)", v2, v2),
             ("v2 (proposed), FEA legs %.2f um wide (torsion = Roark)" % w_eq, dict(v2, LEG_W=w_eq), v2)]
    if len(sys.argv) > 1 and sys.argv[1] == "fine":
        mesh = dict(h_fine=2.5, h_coarse=20.0)
    else:
        mesh = dict(h_fine=5.0, h_coarse=40.0)
    def ritz(strips, over):
        d = rz.build(strips=strips, **over)
        fr, ft = rz.modes(d["K"], d["M"], rz.ODD)[0], rz.modes(d["K"], d["M"], rz.EVEN)[0]
        d = rz.bias(d)
        return fr, ft, rz.ild(d, fr, K=d["K"])                     # 0 V, at its own f_r

    k31 = lambda fr, ft: ((ft / fr) ** 2 - 1) / 2
    for name, over_fea, over in cases:
        r = run(**mesh, **over_fea)
        print("%s  [%d triangles, %d DOFs]" % (name, r["ntri"], r["ndof"]))
        print("  FEA modes (kHz): " + ", ".join("%.2f %s" % (fi / 1e3, l) for fi, l in zip(r["f"], r["labels"])))
        print("  %-34s %8s %8s %6s %7s" % ("", "rock kHz", "in-ph kHz", "k3/k1", "ILD dB"))
        print("  %-34s %8.2f %8.2f %6.2f %7.1f" % ("FEA (Kirchhoff plate)", r["f_r"] / 1e3, r["f_t"] / 1e3,
                                                  k31(r["f_r"], r["f_t"]), r["ild"]))
        for strips, lab in (("plate", "Ritz, legs as plate strips (=FEA)"), ("beam", "Ritz, legs as beams (design)")):
            fr, ft, il = ritz(strips, over)
            print("  %-34s %8.2f %8.2f %6.2f %7.1f   (rock %+.0f %%, in-ph %+.0f %% vs FEA)"
                  % (lab, fr / 1e3, ft / 1e3, k31(fr, ft), il, 100 * (fr / r["f_r"] - 1), 100 * (ft / r["f_t"] - 1)))
