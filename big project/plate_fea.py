"""Modal FEA of the released POLY1 structure (plate + torsion legs + folded tip springs).
Kirchhoff thin-plate model (Morley elements, scikit-fem), out-of-plane modes, in vacuum.
Geometry and materials come from params.py, the same source as the layout and hand calcs."""
import sys, math, numpy as np
sys.path.insert(0, "/home/claude/mems")
import params, triangle
from shapely.geometry import box, Polygon, Point
from shapely.ops import unary_union
from skfem import MeshTri, Basis, ElementTriMorley, BilinearForm, asm, condense, solve
from skfem.helpers import dd, ddot, trace, eye
from skfem.utils import solver_eigen_scipy_sym

P = params.get()
E, NU, RHO, T = P.E_POLY, P.NU_POLY, P.RHO_POLY, P.T_POLY1 * 1e-6

def forms(E, nu, rho, t):
    C = lambda S: E / (1 + nu) * (S + nu / (1 - nu) * eye(trace(S), 2))
    k = BilinearForm(lambda u, v, w: t**3 / 12.0 * ddot(C(dd(u)), dd(v)))
    m = BilinearForm(lambda u, v, w: rho * t * u * v)
    return k, m

def modal(mesh_um, clamp_fn, nmodes, E=E, nu=NU, rho=RHO, t=T):
    m = MeshTri(mesh_um.p * 1e-6, mesh_um.t)                       # µm -> m
    ib = Basis(m, ElementTriMorley())
    kf, mf = forms(E, nu, rho, t)
    K, M = asm(kf, ib), asm(mf, ib)
    D = ib.get_dofs(m.facets_satisfying(lambda x: clamp_fn(x * 1e6), boundaries_only=True)).all()
    lam, X = solve(*condense(K, M, D=D), solver=solver_eigen_scipy_sym(k=nmodes, sigma=0.0))
    w = X[ib.nodal_dofs[0]]                                          # vertex deflections
    return np.sqrt(np.abs(lam)) / (2 * np.pi), w, ib.N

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

# ---------- 1) element check: clamped square plate, Leissa: omega1 = 35.985*sqrt(D/(rho t a^4)) ----------
a = 1000.0
sq = mesh_poly(box(0, 0, a, a), 20, 20, lambda x, y: False)
f_sq, _, _ = modal(sq, lambda x: np.zeros(x.shape[1], bool) | True, 1)
Dp = E * T**3 / (12 * (1 - NU**2))
f_exact = 35.985 * math.sqrt(Dp / (RHO * T * (a * 1e-6)**4)) / (2 * math.pi)
print(f"[check] clamped square plate: FEA {f_sq[0]:.1f} Hz vs exact {f_exact:.1f} Hz ({100*(f_sq[0]/f_exact-1):+.2f}%)")

# ---------- 2) device geometry (identical to ormia_plate_shell.step) ----------
s, W2, Sl = P.L_WING, P.W_PLATE / 2, P.SLIT
rects = [box(-s, -W2, s, W2), box(-P.LEG_W/2, W2, P.LEG_W/2, W2 + P.L_LEG), box(-P.LEG_W/2, -W2 - P.L_LEG, P.LEG_W/2, -W2)]
for sg in (1, -1):
    X = lambda u, v: (min(sg*u, sg*v), max(sg*u, sg*v)); x0 = s; b = P.SPR_BEAM; yf = W2 - P.SPR_FOLD
    for (u, v), ys in [((x0, x0+Sl), [(-P.SPR_GAP_IN/2, P.SPR_GAP_IN/2)]), ((x0+Sl, x0+Sl+b), [(-W2, W2)]),
                       ((x0+Sl+b, x0+2*Sl+b), [(yf, W2), (-W2, -yf)]), ((x0+2*Sl+b, x0+2*Sl+2*b), [(-W2, W2)]),
                       ((x0+2*Sl+2*b, x0+3*Sl+2*b+P.STEM_L), [(-P.STEM_W/2, P.STEM_W/2)])]:
        for y0, y1 in ys: rects.append(box(*X(u, v)[:1], y0, X(u, v)[1], y1) if False else box(X(u, v)[0], y0, X(u, v)[1], y1))
dev = unary_union(rects)
Y_LEG, X_STEM = W2 + P.L_LEG, s + 3*Sl + 2*P.SPR_BEAM + P.STEM_L
clamp = lambda x: (np.abs(x[1]) > Y_LEG - 1e-3) | (np.abs(x[0]) > X_STEM - 1e-3)
fine = lambda x, y: abs(x) > s - 5 or (abs(x) < P.LEG_W and abs(y) > W2 - 10)

results = {}
for tag, hf, hc in [("coarse", 5.0, 40.0), ("fine", 2.5, 20.0)]:
    mesh = mesh_poly(dev, hf, hc, fine)
    f, w, ndof = modal(mesh, clamp, 8)
    results[tag] = (mesh, f, w)
    print(f"[{tag}] {mesh.t.shape[1]} triangles, {ndof} DOFs:", ", ".join(f"{x/1e3:.2f}" for x in f), "kHz")
np.savez("/home/claude/fea/modes.npz", p=results["fine"][0].p, t=results["fine"][0].t, f=results["fine"][1], w=results["fine"][2],
         fc=results["coarse"][1])
