"""
fig_fea_modes_3d.py: 3D views of the FEA mode shapes for the report (Fig. fea).

AI-assisted (Claude), per course AI policy.
Same model as plate_fea.py / fea_check.py (Kirchhoff plate, Morley elements, scikit-fem, geometry from
params.py); it only reuses fea_check's geometry, mesh and forms, and keeps each mode shape for plotting.
Panels: v1 rocking, in-phase (plate sag), a tip-spring mode, twist, pitch; v2 in-phase (sag fixed).
Colour = signed deflection (red up, blue down, grey ~0); deflection exaggerated; dark outlines so the
10 um springs and legs stay visible.

Run:  python fig_fea_modes_3d.py [out.png]      (caches the solves in the system temp folder)
"""
import os
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.tri import LinearTriInterpolator, Triangulation
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from skfem import Basis, ElementTriMorley, MeshTri, asm, condense, solve
from skfem.utils import solver_eigen_scipy_sym

import params
from fea_check import device, forms, mesh_poly
from spec_check import UM

V2 = dict(T_POLY1=6.0, W_PLATE=1250.0, SPR_BEAM=6.0, LEG_W=5.3)
MESH = dict(h_fine=2.5, h_coarse=20.0)          # the "fine" mesh of plate_fea.py


def solve_modes(nmodes, **over):
    P = params.get(**over)
    poly, clamp, fine = device(P)
    mu = mesh_poly(poly, MESH["h_fine"], MESH["h_coarse"], fine)
    m = MeshTri(mu.p * UM, mu.t)
    ib = Basis(m, ElementTriMorley())
    kf, mf = forms(P.E_POLY, P.NU_POLY, P.RHO_POLY, P.T_POLY1 * UM)
    K, M = asm(kf, ib), asm(mf, ib)
    D = ib.get_dofs(m.facets_satisfying(lambda x: clamp(x / UM), boundaries_only=True)).all()
    lam, X = solve(*condense(K, M, D=D), solver=solver_eigen_scipy_sym(k=nmodes, sigma=0.0))
    f = np.sqrt(np.abs(lam)) / (2 * np.pi)
    w = X[ib.nodal_dofs[0]]
    bf = mu.facets[:, mu.boundary_facets()]
    anchors = np.array([[0, P.W_PLATE / 2 + P.L_LEG], [0, -P.W_PLATE / 2 - P.L_LEG],
                        [P.L_WING + 3 * P.SLIT + 2 * P.SPR_BEAM + P.STEM_L, 0],
                        [-(P.L_WING + 3 * P.SLIT + 2 * P.SPR_BEAM + P.STEM_L), 0]])
    return dict(p=mu.p, t=mu.t, bf=bf, f=f, w=w, anchors=anchors, s=P.L_WING, W=P.W_PLATE)


def cached(tag, nmodes, **over):
    fn = os.path.join(tempfile.gettempdir(), "ormia_fea3d_%s.npz" % tag)
    if os.path.exists(fn):
        return dict(np.load(fn))
    d = solve_modes(nmodes, **over)
    np.savez(fn, **d)
    return d


def kind(d, i):
    """Rough name of mode i from its symmetry and where it moves most."""
    x, y = d["p"]
    wi = d["w"][:, i]
    on_plate = (np.abs(x) <= d["s"]) & (np.abs(y) <= d["W"] / 2)
    if np.abs(wi[~on_plate]).max() > 2 * np.abs(wi[on_plate]).max():
        return "spring"
    g = LinearTriInterpolator(Triangulation(x, y, d["t"].T), wi)
    def parity(xm, ym):
        wm = np.asarray(g(xm, ym).filled(np.nan)); ok = ~np.isnan(wm)
        return np.sum(wi[ok] * wm[ok]) / np.sum(wi[ok] ** 2)
    odd_x, odd_y = parity(-x, y) < -0.5, parity(x, -y) < -0.5
    return {(True, False): "rocking", (False, False): "in-phase",
            (True, True): "twist", (False, True): "pitch"}[(odd_x, odd_y)]


# colours: diverging blue <-> red with a mid-grey zero (visible on white). Springs, legs and anchors go in the SAME Poly3DCollection as the plate, so matplotlib's per-polygon depth sort hides what is
# behind the plate (separate line/scatter artists would always be drawn on top).
CMAP = LinearSegmentedColormap.from_list("bgr", ["#0f4a96", "#519ced", "#cfcfcf", "#f07272", "#b51f20"])
ANCHOR, ANCHOR_EDGE = "#f2a600", "#5c4300"   # clamped anchors: bright amber squares
SHADE = 0.72                                 # springs/legs: plate colours darkened so thin parts read


def panel(ax, d, i, title, zfrac=0.13, flip=1.0):
    x, y = d["p"]
    wi = flip * d["w"][:, i] / np.abs(d["w"][:, i]).max()
    L = max(np.ptp(x), np.ptp(y))
    z = wi * zfrac * L
    P = np.c_[x, y, z]
    tri = d["t"].T
    cx, cy = x[tri].mean(axis=1), y[tri].mean(axis=1)
    on_plate = (np.abs(cx) <= d["s"]) & (np.abs(cy) <= d["W"] / 2)
    polys, fc, ec, lw = [], [], [], []
    col = CMAP(Normalize(-1, 1)(wi[tri].mean(axis=1)))
    for k in np.flatnonzero(on_plate):                      # plate: coloured by deflection
        polys.append(P[tri[k]]); fc.append(col[k]); ec.append(col[k]); lw.append(0.15)
    for k in np.flatnonzero(~on_plate):                     # springs, legs, stems: same colour scale, darker
        c = (col[k][0] * SHADE, col[k][1] * SHADE, col[k][2] * SHADE, 1.0)
        polys.append(P[tri[k]]); fc.append(c); ec.append(c); lw.append(0.45)
    h = 30.0                                                # clamped anchors: flat amber squares at z = 0
    for ax0, ay0 in d["anchors"]:
        polys.append(np.array([[ax0 - h, ay0 - h, 0], [ax0 + h, ay0 - h, 0], [ax0 + h, ay0 + h, 0], [ax0 - h, ay0 + h, 0]]))
        fc.append(ANCHOR); ec.append(ANCHOR_EDGE); lw.append(0.4)
    ax.add_collection3d(Poly3DCollection(polys, facecolors=fc, edgecolors=ec, linewidths=lw))
    ax.set_xlim(x.min(), x.max()); ax.set_ylim(y.min(), y.max()); ax.set_zlim(-zfrac * L, zfrac * L)
    ax.set_box_aspect((np.ptp(x), np.ptp(y), 2 * zfrac * L), zoom=1.12)
    ax.view_init(elev=28, azim=-60)
    ax.set_axis_off()
    ax.set_title(title, fontsize=6.5, pad=0, y=0.93)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "fea_modes_3d.png"
    v1 = cached("v1", 8)
    v2 = cached("v2", 4, **V2)
    for name, d in (("v1", v1), ("v2", v2)):
        print(name, ", ".join("%.2f kHz %s" % (fi / 1e3, kind(d, i)) for i, fi in enumerate(d["f"])))

    k1 = [kind(v1, i) for i in range(len(v1["f"]))]
    k2 = [kind(v2, i) for i in range(len(v2["f"]))]
    pick = [(v1, k1.index("rocking"), "v1 rocking"), (v1, k1.index("in-phase"), "v1 in-phase (sag)"),
            (v1, k1.index("spring"), "v1 tip spring"), (v1, k1.index("twist"), "v1 twist"),
            (v1, k1.index("pitch"), "v1 pitch"), (v2, k2.index("in-phase"), "v2 in-phase (no sag)")]

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 7})
    fig = plt.figure(figsize=(3.45, 2.2), dpi=800)
    for k, (d, i, lab) in enumerate(pick):
        ax = fig.add_subplot(2, 3, k + 1, projection="3d")
        x, y = d["p"]
        wi = d["w"][:, i]
        right = wi[x > 0].mean() if lab.endswith("rocking") else wi[(np.abs(x) < 50) & (np.abs(y) < 50)].mean()
        panel(ax, d, i, "%s\n%.2f kHz" % (lab, d["f"][i] / 1e3), flip=np.sign(right) or 1.0,
              zfrac=0.09 if "spring" in lab else 0.13)
    fig.subplots_adjust(left=0, right=1, bottom=-0.04, top=1.0, wspace=0, hspace=-0.22)
    fig.savefig(out, dpi=800, facecolor="white")
    print("saved", out)
