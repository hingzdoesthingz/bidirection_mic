"""
Ormia-inspired rocking-beam microphone, PolyMUMPs version.
Geometry follows Stalder (UT Austin, 2019) Table 3.1; transduction changed from
AlN strain sensing to Poly0 capacitive electrodes under the beam ends.
Units: um. Origin at beam center. 0.25 um grid.

Made with help of Claude Code
"""
import gdstk
from shapely.geometry import box, Polygon, MultiPolygon, Point
from shapely.ops import unary_union

# ---------- Course (MUMPs Rev 7) GDS layer numbers ----------
L = dict(POLY0=13, ANCHOR1=43, DIMPLE=50, POLY1=45, P1P2VIA=47,
         ANCHOR2=52, POLY2=49, METAL=51, HOLE0=41, HOLE1=0, HOLE2=1, HOLEM=48)

# ---------- Stalder dimensions (Table 3.1) ----------
Lb, Wb = 500.0, 250.0          # beam (x, y)
Lpiv, Wpiv = 53.75, 10.0       # torsion pivot
Ws1, Ws2 = 57.5, 52.5          # spring arm width (top), leg width (side)
Ds1, Ds2 = 117.5, 130.0        # anchored arm root width, side attachment height
slit = 10.0
hx, hy = Lb/2, Wb/2            # 250, 125

def mirror_y(g):  # reflect across x-axis
    from shapely.affinity import scale
    return scale(g, 1, -1, origin=(0, 0))
def mirror_x(g):
    from shapely.affinity import scale
    return scale(g, -1, 1, origin=(0, 0))

# ---------- POLY2 structure ----------
beam = box(-hx, -hy, hx, hy)
arm_y0, arm_y1 = hy + slit, hy + slit + Ws1                  # 135 .. 192.5
x_out = hx + slit + Ws2                                       # 312.5
arm = box(-x_out, arm_y0, x_out, arm_y1)
piv_top = hy + Lpiv                                           # 178.75
pivot_slits = unary_union([box(Wpiv/2, arm_y0, Wpiv/2 + slit, piv_top),
                           box(-Wpiv/2 - slit, arm_y0, -Wpiv/2, piv_top)])
arm = arm.difference(pivot_slits)
pivot = box(-Wpiv/2, hy, Wpiv/2, arm_y1)
leg = box(hx + slit, slit/2, x_out, arm_y1)                   # 260..312.5, 5..192.5
tab = box(hx, slit/2, hx + slit, Ds2/2)                       # 250..260, 5..65
anchor_blk = box(-Ds1/2, arm_y1, Ds1/2, arm_y1 + 50.0)        # 192.5..242.5 (Dout=50)
top = unary_union([arm, pivot, leg, mirror_x(leg), tab, mirror_x(tab), anchor_blk])
poly2_dev = unary_union([beam, top, mirror_y(top)])

# ---------- ANCHOR2 (Poly2 -> Poly0 shield), J: Poly2 encloses by 5 ----------
anc2_top = anchor_blk.buffer(-5.0, join_style=2)
anchor2 = unary_union([anc2_top, mirror_y(anc2_top)])

# ---------- Poly1 landing posts (over-travel / anti-stiction stops) ----------
post_cx, post_cy, post_w, a1_w = 237.5, 75.0, 15.0, 5.0
posts, anc1_posts = [], []
for sx in (-1, 1):
    for sy in (-1, 1):
        cx, cy = sx*post_cx, sy*post_cy
        posts.append(box(cx-post_w/2, cy-post_w/2, cx+post_w/2, cy+post_w/2))
        anc1_posts.append(box(cx-a1_w/2, cy-a1_w/2, cx+a1_w/2, cy+a1_w/2))
posts_u = unary_union(posts)

# ---------- POLY0: sense electrodes, traces, shield (beam net) ----------
eR = box(105.0, -115.0, 220.0, 115.0)
eL = mirror_x(eR)
pad_c = {"L": (-560.0, 0.0), "R": (560.0, 0.0), "B": (0.0, 420.0)}
def pbox(c, s): return box(c[0]-s/2, c[1]-s/2, c[0]+s/2, c[1]+s/2)
trR = box(220.0, -3.0, pad_c["R"][0]-65.0, 3.0)
trL = mirror_x(trR)
sense_R = unary_union([eR, trR, pbox(pad_c["R"], 130)])
sense_L = unary_union([eL, trL, pbox(pad_c["L"], 130)])
keepout = unary_union([eR, trR, eL, trL]).buffer(5.0, join_style=2)
shield = poly2_dev.buffer(5.0, join_style=2).difference(keepout)
beam_trace = box(-5.0, 240.0, 5.0, pad_c["B"][1]-65.0+1)
shield = unary_union([shield, beam_trace, pbox(pad_c["B"], 130)])
poly0 = unary_union([shield, sense_R, sense_L])

# ---------- HOLE2 release holes (5x5 on 25 um pitch) ----------
hole_s, pitch = 5.0, 25.0
suspended = poly2_dev.difference(anchor_blk).difference(mirror_y(anchor_blk))
allowed = suspended.buffer(-5.0, join_style=2).difference(posts_u.buffer(2.0, join_style=2))
holes = []
n = int(400/pitch) + 2
for i in range(-n, n+1):
    for j in range(-n, n+1):
        cx, cy = i*pitch, j*pitch + pitch/2
        h = box(cx-hole_s/2, cy-hole_s/2, cx+hole_s/2, cy+hole_s/2)
        if allowed.contains(h):
            holes.append(h)
hole2 = unary_union(holes)

# ---------- Bond pad stack (handbook Fig 2.20 style) ----------
pads = {"POLY1": [], "ANCHOR1": [], "POLY2": [], "P1P2VIA": [], "METAL": []}
for c in pad_c.values():
    pads["POLY1"].append(pbox(c, 120)); pads["ANCHOR1"].append(pbox(c, 110))
    pads["POLY2"].append(pbox(c, 110)); pads["P1P2VIA"].append(pbox(c, 100))
    pads["METAL"].append(pbox(c, 100))

layers = {
    "POLY0": poly0,
    "ANCHOR1": unary_union(anc1_posts + pads["ANCHOR1"]),
    "POLY1": unary_union(posts + pads["POLY1"]),
    "P1P2VIA": unary_union(pads["P1P2VIA"]),
    "ANCHOR2": anchor2,
    "POLY2": unary_union([poly2_dev] + pads["POLY2"]),
    "METAL": unary_union(pads["METAL"]),
    "HOLE2": hole2,
}

# ---------- Write GDS ----------
def to_polys(g):
    geoms = g.geoms if hasattr(g, "geoms") else [g]
    out = []
    for p in geoms:
        # gdstk has no holes-in-polygon; subtract interiors via boolean
        outer = gdstk.Polygon(list(p.exterior.coords)[:-1])
        if p.interiors:
            inners = [gdstk.Polygon(list(r.coords)[:-1]) for r in p.interiors]
            out += gdstk.boolean(outer, inners, "not")
        else:
            out.append(outer)
    return out

lib = gdstk.Library("ORMIA_MUMPS", unit=1e-6, precision=1e-9)
cell = lib.new_cell("ORMIA_ROCKING_MIC")
for name, g in layers.items():
    for poly in to_polys(g):
        poly.layer = L[name]; poly.datatype = 0
        cell.add(poly)
lib.write_gds("ormia_mic_polymumps.gds")          # written next to this script

# Optional DXF copy for AutoCAD (pip install ezdxf); one AutoCAD layer per mask
try:
    import ezdxf
    doc = ezdxf.new("R2010"); doc.header["$INSUNITS"] = 13   # microns
    names = {v: k for k, v in L.items()}
    for poly in cell.polygons:
        lname = names[poly.layer]
        if lname not in doc.layers: doc.layers.add(lname)
        doc.modelspace().add_lwpolyline([tuple(p) for p in poly.points], close=True,
                                         dxfattribs={"layer": lname})
    doc.saveas("ormia_mic_polymumps.dxf")
except ImportError:
    pass

# ---------- Rule checks (Rev 7 Table 2.3 / 2.7, EZ-MUMPs 5 um target) ----------
def enclosed(outer, inner, d):
    return outer.buffer(1e-6).contains(inner.buffer(d, join_style=2).buffer(-1e-6))
def min_width_ok(g, w):
    opened = g.buffer(-w/2 + 1e-3, join_style=2).buffer(w/2 - 1e-3, join_style=2)
    return g.difference(opened).area < 1e-3
def min_space_ok(g, s):
    geoms = list(g.geoms) if hasattr(g, "geoms") else [g]
    for i, a in enumerate(geoms):
        for b in geoms[i+1:]:
            if a.distance(b) < s - 1e-6: return False
    return True

checks = []
checks.append(("POLY0 min width 2 / space 2", min_width_ok(poly0, 2) and min_space_ok(poly0, 2)))
checks.append(("POLY2 min width 2 / space 2", min_width_ok(layers["POLY2"], 2) and min_space_ok(layers["POLY2"], 2)))
checks.append(("HOLE2 min 3 / space 3", all(h.bounds[2]-h.bounds[0] >= 3 for h in holes) and min_space_ok(hole2, 3)))
checks.append(("J  POLY2 encloses ANCHOR2 by 5", enclosed(poly2_dev, anchor2, 5)))
checks.append(("E  POLY0 encloses ANCHOR2 by 5", enclosed(shield, anchor2, 5)))
checks.append(("B  POLY0 encloses ANCHOR1 by 4 (posts+pads)", enclosed(poly0, layers["ANCHOR1"], 4)))
checks.append(("A  ANCHOR1 to other POLY0 net >= 4", unary_union(anc1_posts).distance(unary_union([eR, eL])) >= 4))
checks.append(("G  POLY1 encloses ANCHOR1 by 4", enclosed(layers["POLY1"], layers["ANCHOR1"], 4)))
checks.append(("C  POLY0 encloses POLY1 by 4", enclosed(poly0, layers["POLY1"], 4)))
checks.append(("Q  POLY2 extends past POLY1 posts by 4", enclosed(poly2_dev, posts_u, 4)))
checks.append(("H  POLY1 encloses VIA by 4", enclosed(layers["POLY1"], layers["P1P2VIA"], 4)))
checks.append(("L  POLY2 encloses VIA by 4", enclosed(layers["POLY2"], layers["P1P2VIA"], 4)))
checks.append(("M  POLY2 encloses METAL by 3", enclosed(layers["POLY2"], layers["METAL"], 3)))
checks.append(("Sense electrodes isolated from shield (>=5)", shield.distance(sense_R) >= 5 - 1e-6 and shield.distance(sense_L) >= 5 - 1e-6))

# S: no suspended Poly2 point farther than 15 um from an etch front (edge or hole)
import numpy as np
front = suspended.boundary.union(hole2.boundary)
susp_solid = suspended.difference(hole2)
minx, miny, maxx, maxy = susp_solid.bounds
worst = 0
for x in np.arange(minx, maxx, 2.5):
    for y in np.arange(miny, maxy, 2.5):
        p = Point(x, y)
        if susp_solid.contains(p):
            worst = max(worst, p.distance(front))
checks.append((f"S  release: worst undercut path {worst:.1f} um (<=15)", worst <= 15))

if __name__ == "__main__":
    for name, ok in checks:
        print(("PASS " if ok else "FAIL ") + name)
    import shapely
    print("holes:", len(holes))
    print("electrode area each (um^2):", eR.difference(hole2).area)
    print("die bbox:", layers["POLY0"].bounds)
