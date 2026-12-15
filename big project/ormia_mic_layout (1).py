"""
Ormia-inspired rocking-plate capacitive microphone: parametric KLayout layout.

Device concept (top view):
  The DEVICE cell is drawn with its long axis along y. The TOP cell places it rotated
  90 deg clockwise, so the plate is landscape: the +y wing is the RIGHT wing (C1) and
  the -y wing is the LEFT wing (C2).
  - One poly-Si plate split functionally into two wings (right / left) that rock
    about the pivot line on two torsion legs at the centre (the "pivot").
  - Each wing tip is tied to the anchored frame by a slit-defined folded spring
    (three slits: inner with centre gap, middle full-width, outer with centre gap
    + a short stem). These set the end stiffness (k1, k2 in the Miles model).
  - The plate is released from the surrounding poly field by narrow slits
    (narrow so they limit acoustic leakage).
  - A continuous perforated SiN backplate sits above, anchored on posts over the
    frame. Its poly-Si electrode is split at the pivot line -> two capacitors
    C1 (right wing) and C2 (left wing) for differential read-out.
  - 3 bond pads: C1, C2 (backplate electrodes) and COM (plate / frame poly1).

Process (same flow as the conventional mic): isolation oxide -> POLY1 plate ->
sacrificial oxide (ANCHOR, DIMPLE) -> SiN backplate + POLY2 electrode ->
CONTACT + METAL -> backside DRIE CAVITY -> HF release.

Run either
  * inside KLayout: Macros > Macro Development > Python > paste & run, or
  * standalone:     pip install klayout ; python ormia_mic_layout.py
params.py must sit in the same folder (all geometry/thickness/material values live there).
Output: ormia_mic.gds  (cells: TOP, DEVICE, XSEC_AA, XSEC_BB). Units: um.
"""

try:
    import klayout.db as db          # standalone python module
except ImportError:                  # inside the KLayout application
    import pya as db

# =============================================================================
# SHARED PARAMETERS: all geometry, thicknesses and materials live in params.py
# (the same file hand_calcs.py imports). Edit params.py, not this script.
# =============================================================================
import os, sys
_here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
sys.path.insert(0, _here)
import params
P = params.get()
globals().update(vars(P))   # W_PLATE, SLIT, T_POLY1, ... and derived WH, YT, Y0, ... FX, FY

OUT_GDS = os.path.join(_here, "ormia_mic.gds")

# =============================================================================
# LAYERS (GDS layer, datatype)
# =============================================================================
L_CAVITY  = (1, 0)   # backside DRIE (drawn = etched)
L_POLY1   = (2, 0)   # plate, springs, legs, frame (drawn = kept)
L_ANCHOR  = (3, 0)   # openings in ox2 for SiN posts
L_DIMPLE  = (4, 0)   # partial ox2 etch -> bumps under backplate
L_SIN     = (5, 0)   # SiN backplate (drawn = kept, holes cut out)
L_POLY2   = (6, 0)   # backplate electrodes + traces + C1/C2 pads
L_CONTACT = (7, 0)   # ox2 opening to POLY1 for COM pad
L_METAL   = (8, 0)   # bond pad metal
L_TEXT    = (63, 0)  # labels, cut lines
L_XS_SUB  = (101, 0) # cross-section: substrate
L_XS_OX1  = (102, 0) # cross-section: remaining oxide 1
L_XS_OX2  = (103, 0) # cross-section: remaining oxide 2

layout = db.Layout()
layout.dbu = 0.001
DBU = layout.dbu


def u(v):
    """um -> database units"""
    return int(round(v / DBU))


def box(x1, y1, x2, y2):
    return db.Box(u(min(x1, x2)), u(min(y1, y2)), u(max(x1, x2)), u(max(y1, y2)))


def R(*boxes):
    r = db.Region()
    for b in boxes:
        r.insert(b)
    return r


def mirror4(x1, y1, x2, y2):
    """box plus its mirror images about x = 0 and y = 0"""
    return R(box(x1, y1, x2, y2), box(-x1, y1, -x2, y2),
             box(x1, -y1, x2, -y2), box(-x1, -y1, -x2, -y2))


def mirror_y(x1, y1, x2, y2):
    """box plus its mirror image about y = 0"""
    return R(box(x1, y1, x2, y2), box(x1, -y1, x2, -y2))


def circle(cx, cy, d, n=24):
    return db.Polygon.ellipse(box(cx - d / 2, cy - d / 2, cx + d / 2, cy + d / 2), n)


# ---- slits -----------------------------------------------------------------
slits = db.Region()
slits += mirror4(SPR_GAP_IN / 2, YT, WH + SLIT, YT + SLIT)         # inner slit (gap at centre)
slits += mirror_y(-(WH - SPR_FOLD), Y0, WH - SPR_FOLD, Y0 + SLIT)  # middle slit (stops short of sides)
slits += mirror4(STEM_W / 2, Y1, WH + SLIT, Y2)                    # outer slit (gap = stem)
slits += mirror4(STEM_W / 2, Y1, STEM_W / 2 + SLIT, Y_REL)         # stem slits
slits += mirror4(WH, LEG_W / 2, WH + SLIT, Y2)                     # side slits (break at legs)
slits += mirror4(WH, LEG_W / 2, X_REL, LEG_W / 2 + SLIT)           # leg slits
slits.merge()

# ---- POLY1: frame minus slits, minus cut-outs under C1/C2 pads ----------------
pad_c1 = box(-PAD / 2, Y_PAD - PAD / 2, PAD / 2, Y_PAD + PAD / 2)
pad_c2 = box(-PAD / 2, -Y_PAD - PAD / 2, PAD / 2, -Y_PAD + PAD / 2)
pad_com = box(X_COM - PAD / 2, -PAD / 2, X_COM + PAD / 2, PAD / 2)
poly1 = R(box(-FX, -FY, FX, FY)) - slits
poly1 -= R(pad_c1, pad_c2).sized(u(PAD_P1_CLR))
poly1.merge()

# ---- back cavity -----------------------------------------------------------
cavity = R(box(-(WH + SLIT + CAV_MARGIN), -(Y2 + CAV_MARGIN), WH + SLIT + CAV_MARGIN, Y2 + CAV_MARGIN))

# ---- acoustic holes (over the whole plate) ----------------------------------
holes = db.Region()
hole_pts, nx, ny, x0, y0 = params.hole_grid(P)
for cx, cy in hole_pts:
    holes.insert(circle(cx, cy, BP_HOLE_D))
holes.merge()
if XSEC_A_X is None:
    XSEC_A_X = min((x0 + i * BP_HOLE_PITCH for i in range(nx)), key=lambda v: abs(v - W_PLATE / 4))

# ---- SiN backplate ---------------------------------------------------------
sin = R(box(-X_SIN, -Y_SIN, X_SIN, Y_SIN)) - holes

# ---- POLY2 electrodes, traces, C1/C2 pads ----------------------------------
elec = mirror_y(-(WH - ELEC_INSET), BP_GAP / 2, WH - ELEC_INSET, YT - ELEC_INSET)
elec -= holes.sized(u(ELEC_HOLE_CLR))
traces = mirror_y(-TRACE_W / 2, YT - ELEC_INSET, TRACE_W / 2, Y_PAD - PAD / 2)
poly2 = (elec + traces + R(pad_c1, pad_c2)).merged()

# ---- ANCHOR: SiN posts on anchored frame + full anchors under C1/C2 pads -----
anchorable = (poly1 & R(box(-X_SIN, -Y_SIN, X_SIN, Y_SIN))).sized(-u(UNDERCUT + POST_CLR))
anchorable -= cavity.sized(u(UNDERCUT + POST_CLR))
anchorable -= traces.sized(u(POST_CLR))          # keep posts out from under traces
anchor = db.Region()
x_ring, y_ring = WH + SLIT + BP_OVERLAP / 2, Y2 + BP_OVERLAP / 2   # posts right beside the slits
nxp, nyp = int(X_SIN // POST_PITCH), int(Y_SIN // POST_PITCH)
ring = [(sx * x_ring, k * POST_PITCH) for sx in (-1, 1) for k in range(-nyp, nyp + 1)]
ring += [(k * POST_PITCH, sy * y_ring) for sy in (-1, 1) for k in range(-nxp, nxp + 1)]
grid = [(i * POST_PITCH, j * POST_PITCH) for i in range(-nxp, nxp + 1) for j in range(-nyp, nyp + 1)]
placed = []
for (x, y) in ring + grid:                       # ring first, then fill; symmetric about both axes
    if any(abs(x - px) < POST_PITCH * 0.6 and abs(y - py) < POST_PITCH * 0.6 for px, py in placed):
        continue
    p = R(box(x - POST / 2, y - POST / 2, x + POST / 2, y + POST / 2))
    if (p - anchorable).is_empty():
        anchor += p
        placed.append((x, y))
anchor += R(pad_c1, pad_c2)
anchor.merge()

# ---- DIMPLES (between holes, over the plate) --------------------------------
dimple = db.Region()
step = max(1, int(round(DIMPLE_PITCH / BP_HOLE_PITCH)))
for i in range(0, nx - 1, step):
    for j in range(0, ny - 1, step):
        cx = x0 + (i + 0.5) * BP_HOLE_PITCH
        cy = y0 + (j + 0.5) * BP_HOLE_PITCH
        dimple.insert(box(cx - DIMPLE / 2, cy - DIMPLE / 2, cx + DIMPLE / 2, cy + DIMPLE / 2))

# ---- CONTACT + METAL --------------------------------------------------------
contact = R(pad_com).sized(-u(CONTACT_IN))
metal = R(pad_com) + R(pad_c1, pad_c2).sized(-u(METAL_IN))

# =============================================================================
# WRITE DEVICE CELL
# =============================================================================
li = {k: layout.layer(*v) for k, v in dict(
    CAVITY=L_CAVITY, POLY1=L_POLY1, ANCHOR=L_ANCHOR, DIMPLE=L_DIMPLE, SIN=L_SIN,
    POLY2=L_POLY2, CONTACT=L_CONTACT, METAL=L_METAL, TEXT=L_TEXT,
    XS_SUB=L_XS_SUB, XS_OX1=L_XS_OX1, XS_OX2=L_XS_OX2).items()}

top = layout.create_cell("TOP")
dev = layout.create_cell("DEVICE")
for name, reg in [("CAVITY", cavity), ("POLY1", poly1), ("ANCHOR", anchor),
                  ("DIMPLE", dimple), ("SIN", sin), ("POLY2", poly2),
                  ("CONTACT", contact), ("METAL", metal)]:
    dev.shapes(li[name]).insert(reg)


def label(cell, text, x, y, size=40.0):
    t = db.Text(text, db.Trans(db.Point(u(x), u(y))))
    t.size = u(size)
    cell.shapes(li["TEXT"]).insert(t)


label(dev, "C1", 0, Y_PAD + PAD / 2 + 30)
label(dev, "C2", 0, -Y_PAD - PAD / 2 - 70)
label(dev, "COM", X_COM - 40, PAD / 2 + 30)
# cut lines
dev.shapes(li["TEXT"]).insert(db.Path([db.Point(u(XSEC_A_X), u(-FY)), db.Point(u(XSEC_A_X), u(FY))], u(4)))
dev.shapes(li["TEXT"]).insert(db.Path([db.Point(u(-FX), u(XSEC_B_Y)), db.Point(u(FX), u(XSEC_B_Y))], u(4)))
label(dev, "A", XSEC_A_X + 15, FY - 60)
label(dev, "A'", XSEC_A_X + 15, -FY + 20)
label(dev, "B", -FX + 20, XSEC_B_Y + 15)
label(dev, "B'", FX - 70, XSEC_B_Y + 15)
# rotate 90 deg clockwise: landscape view, +y wing (C1) on the right, -y wing (C2) on the left
top.insert(db.CellInstArray(dev.cell_index(), db.Trans.R270))

# =============================================================================
# CROSS-SECTIONS (post-release, film thickness x Z_EXAG, substrate not to scale)
# =============================================================================
hf_access_ox1 = (cavity + slits).sized(u(UNDERCUT))
ox1_left = R(box(-FX, -FY, FX, FY)) - cavity - hf_access_ox1
sin_fp = R(box(-X_SIN, -Y_SIN, X_SIN, Y_SIN))
hf_access_ox2 = (slits + holes).sized(u(UNDERCUT))
ox2_left = (sin_fp.sized(-u(UNDERCUT)) - hf_access_ox2 - anchor - cavity.sized(u(UNDERCUT))) & poly1

Z_OX1 = T_OX1
Z_P1 = T_OX1 + T_POLY1
Z_OX2 = Z_P1 + T_OX2
Z_SIN = Z_OX2 + T_SIN
Z_P2 = Z_SIN + T_POLY2


def intervals(reg, along_y, at):
    """1-D intervals of region `reg` on a cut line (um)."""
    e = 0.5
    strip = R(box(at - e, -FY, at + e, FY)) if along_y else R(box(-FX, at - e, FX, at + e))
    out = []
    for p in (reg & strip).merged().each():
        b = p.bbox()
        lo, hi = (b.bottom, b.top) if along_y else (b.left, b.right)
        out.append((lo * DBU, hi * DBU))
    return sorted(out)


def zbox(cell, layer, s1, s2, z1, z2):
    z = lambda v: v * Z_EXAG if v >= 0 else v
    cell.shapes(li[layer]).insert(box(s1, z(z1), s2, z(z2)))


def build_xsec(name, along_y, at, y_offset):
    c = layout.create_cell(name)
    span = FY if along_y else FX
    # substrate (minus cavity)
    cav = intervals(cavity, along_y, at)
    pts = sorted({-span, span, *[v for iv in cav for v in iv]})
    for a, b in zip(pts[:-1], pts[1:]):
        mid = (a + b) / 2
        if not any(lo <= mid <= hi for lo, hi in cav):
            zbox(c, "XS_SUB", a, b, -T_SUB_DRAW, 0)
    for a, b in intervals(ox1_left, along_y, at):
        zbox(c, "XS_OX1", a, b, 0, Z_OX1)
    for a, b in intervals(poly1, along_y, at):
        zbox(c, "POLY1", a, b, Z_OX1, Z_P1)
    for a, b in intervals(ox2_left, along_y, at):
        zbox(c, "XS_OX2", a, b, Z_P1, Z_OX2)
    p1 = intervals(poly1, along_y, at)
    for a, b in intervals(anchor, along_y, at):           # SiN posts
        mid = (a + b) / 2
        base = Z_P1 if any(lo <= mid <= hi for lo, hi in p1) else Z_OX1
        zbox(c, "SIN", a, b, base, Z_OX2)
    for a, b in intervals(sin, along_y, at):
        zbox(c, "SIN", a, b, Z_OX2, Z_SIN)
    for a, b in intervals(poly2, along_y, at):
        zbox(c, "POLY2", a, b, Z_SIN, Z_P2)
    for a, b in intervals(metal, along_y, at):
        mid = (a + b) / 2
        on_com = any(lo <= mid <= hi for lo, hi in intervals(contact.sized(u(CONTACT_IN)), along_y, at))
        zb = Z_P1 if on_com else Z_P2
        zbox(c, "METAL", a, b, zb, zb + T_METAL)
    lab = name.replace("XSEC_", "")
    label(c, f"{lab[0]}", -span, Z_P2 * Z_EXAG + 30)
    label(c, f"{lab[1]}'", span - 60, Z_P2 * Z_EXAG + 30)
    label(c, f"Section {lab[0]}-{lab[1]}' (films x{Z_EXAG:g}, substrate not to scale)",
          -span + 120, -T_SUB_DRAW - 70, 30)
    top.insert(db.CellInstArray(c.cell_index(), db.Trans(db.Point(0, u(y_offset)))))
    return c


build_xsec("XSEC_AA", True, XSEC_A_X, -FX - 500)     # device is rotated: its half-height is FX
build_xsec("XSEC_BB", False, XSEC_B_Y, -FX - 1000)

opts = db.SaveLayoutOptions()
opts.gds2_max_vertex_count = 4000   # split huge perforated polygons (GDS record limit)
layout.write(OUT_GDS, opts)

# =============================================================================
# DESIGN-RULE SANITY CHECKS
# =============================================================================
checks = [
    ("legs release by undercut (LEG_W <= 2*UNDERCUT)", LEG_W <= 2 * UNDERCUT),
    ("stem releases by undercut (STEM_W <= 2*UNDERCUT)", STEM_W <= 2 * UNDERCUT),
    ("ox2 releases between holes (pitch - d <= 2*UNDERCUT)", BP_HOLE_PITCH - BP_HOLE_D <= 2 * UNDERCUT),
    ("spring fold wider than beam (SPR_FOLD >= SPR_BEAM)", SPR_FOLD >= SPR_BEAM),
    ("posts placed", anchor.count() > 2),
]
print(f"wrote {OUT_GDS}")
print(f"chip {2*FX:.0f} x {2*FY:.0f} um | plate {W_PLATE:.0f} x {2*L_WING:.0f} um | "
      f"holes {len(hole_pts)} | posts {anchor.count()-2} | dimples {dimple.count()}")
for txt, ok in checks:
    print(("  OK   " if ok else "  FAIL ") + txt)
