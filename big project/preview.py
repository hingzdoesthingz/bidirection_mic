"""Render PNG previews of ormia_mic.gds (top view, zooms, cross-sections)."""
import sys
import klayout.db as db
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly
from matplotlib.lines import Line2D

gds = sys.argv[1] if len(sys.argv) > 1 else "ormia_mic.gds"
ly = db.Layout(); ly.read(gds); dbu = ly.dbu

STYLE = {  # (layer, dt): (name, face, alpha, z)
    (1, 0): ("CAVITY (backside DRIE)", "#888780", 0.25, 1),
    (2, 0): ("POLY1 plate / frame", "#7F77DD", 0.45, 2),
    (5, 0): ("SiN backplate", "#F0997B", 0.25, 3),
    (6, 0): ("POLY2 electrodes", "#D85A30", 0.55, 4),
    (3, 0): ("ANCHOR posts", "#1D9E75", 0.9, 5),
    (4, 0): ("DIMPLE", "#085041", 0.9, 6),
    (7, 0): ("CONTACT", "#378ADD", 0.9, 7),
    (8, 0): ("METAL pads", "#BA7517", 0.85, 8),
}
XS = {
    (101, 0): ("Si substrate", "#B4B2A9"),
    (102, 0): ("Oxide 1 (left after release)", "#5DCAA5"),
    (2, 0): ("POLY1 plate", "#7F77DD"),
    (103, 0): ("Oxide 2 (left after release)", "#9FE1CB"),
    (5, 0): ("SiN backplate / posts", "#F0997B"),
    (6, 0): ("POLY2 electrode", "#D85A30"),
    (8, 0): ("Metal", "#BA7517"),
}


def polys(cell, layer, dt, clip=None):
    idx = ly.find_layer(layer, dt)
    if idx is None:
        return []
    reg = db.Region(cell.begin_shapes_rec(idx)).merged()
    if clip is not None:
        reg = reg & db.Region(db.Box(*[int(v / dbu) for v in clip]))
    out = []
    for p in reg.each():
        hull = [(pt.x * dbu, pt.y * dbu) for pt in p.each_point_hull()]
        holes = [[(pt.x * dbu, pt.y * dbu) for pt in p.each_point_hole(h)] for h in range(p.holes())]
        out.append((hull, holes))
    return out


def draw_top(ax, cell, clip, title, legend=True):
    for (l, d), (nm, fc, a, z) in sorted(STYLE.items(), key=lambda kv: kv[1][3]):
        for hull, holes in polys(cell, l, d, clip):
            ax.add_patch(MPoly(hull, closed=True, fc=fc, ec=fc, lw=0.3, alpha=a, zorder=z))
            for h in holes:
                ax.add_patch(MPoly(h, closed=True, fc="white", ec=fc, lw=0.3, alpha=1, zorder=z + 0.1))
    ax.set_xlim(clip[0], clip[2]); ax.set_ylim(clip[1], clip[3]); ax.set_aspect("equal")
    ax.set_title(title, fontsize=10); ax.tick_params(labelsize=7)
    ax.set_xlabel("x (µm)", fontsize=8); ax.set_ylabel("y (µm)", fontsize=8)
    if legend:
        hs = [Line2D([0], [0], marker="s", ls="", mfc=v[1], mec=v[1], alpha=min(1, v[2] + .3), ms=8, label=v[0])
              for k, v in STYLE.items()]
        ax.legend(handles=hs, fontsize=7, loc="upper left", bbox_to_anchor=(1.02, 1))


# Draw the device as placed in the TOP cell (rotated to landscape: C1 = right wing,
# C2 = left wing). Clips below are in these rotated TOP-cell coordinates.
dev = ly.cell("TOP")
bb = next(i for i in dev.each_inst() if i.cell.name == "DEVICE").dbbox()
# text / cut lines
def draw_text(ax, cell, clip):
    idx = ly.find_layer(63, 0)
    it = cell.begin_shapes_rec(idx)
    while not it.at_end():
        sh = it.shape()
        tr = it.dtrans()                       # placement of the cell this shape is in
        if sh.is_text():
            t = tr * sh.dtext
            if clip[0] <= t.x <= clip[2] and clip[1] <= t.y <= clip[3]:
                ax.text(t.x, t.y, t.string, fontsize=8, color="#2C2C2A", zorder=20)
        elif sh.is_path():
            pts = [(p.x, p.y) for p in (tr * sh.dpath).each_point()]
            if all(clip[0] <= x <= clip[2] and clip[1] <= y <= clip[3] for x, y in pts):
                ax.plot(*zip(*pts), ls="--", lw=0.6, color="#444441", zorder=19)
        it.next()

fig, ax = plt.subplots(1, 1, figsize=(14, 9))
full = (bb.left, bb.bottom, bb.right, bb.top)
draw_top(ax, dev, full, "Top view, all masks (left wing = C2, right wing = C1)")
draw_text(ax, dev, full)
plt.tight_layout()
plt.savefig("ormia_mic_topview.png", dpi=160, bbox_inches="tight")

# mechanical-layer zooms (POLY1 + cavity + posts only, so the 3 um slits show)
MECH = {(1, 0), (2, 0), (3, 0)}
saved = dict(STYLE)
for k in list(STYLE):
    if k not in MECH:
        del STYLE[k]
STYLE[(2, 0)] = ("POLY1 (slits = gaps)", "#534AB7", 0.85, 2)
STYLE[(1, 0)] = ("CAVITY outline", "#888780", 0.35, 3)
fig, axs = plt.subplots(1, 2, figsize=(10, 9), gridspec_kw=dict(width_ratios=[1, 1.4]))
draw_top(axs[0], dev, (975, -120, 1125, 545), "Zoom: upper half of right wing tip\n(inner / middle / outer slit, stem)", legend=False)
draw_top(axs[1], dev, (-70, 440, 70, 640), "Zoom: upper pivot leg")
plt.tight_layout()
plt.savefig("ormia_mic_slits_zoom.png", dpi=160)
STYLE.clear(); STYLE.update(saved)

# cross-sections
fig, axs = plt.subplots(2, 1, figsize=(16, 7))
for ax, name, ttl in [(axs[0], "XSEC_AA", "Section A–A′ (along the plate, left wing to right wing, through one row of holes)"),
                      (axs[1], "XSEC_BB", "Section B–B′ (across the plate at the pivot, through the legs)")]:
    c = ly.cell(name)
    b = c.dbbox()
    for (l, d), (nm, fc) in XS.items():
        for hull, holes in polys(c, l, d):
            ax.add_patch(MPoly(hull, closed=True, fc=fc, ec="none", zorder=2 if l != 101 else 1))
    ax.set_xlim(b.left, b.right); ax.set_ylim(-70, 200)
    ax.set_title(ttl + "  —  films ×20 vertical, substrate not to scale", fontsize=10)
    ax.set_xlabel("position along cut (µm)", fontsize=8); ax.set_yticks([]); ax.tick_params(labelsize=7)
hs = [Line2D([0], [0], marker="s", ls="", mfc=v[1], mec=v[1], ms=9, label=v[0]) for v in XS.values()]
axs[0].legend(handles=hs, fontsize=7, ncol=7, loc="upper center", bbox_to_anchor=(0.5, -0.18))
plt.tight_layout()
plt.savefig("ormia_mic_xsections.png", dpi=160)

# zoomed cross-section of one region (tip + spring) for readability
fig, axs = plt.subplots(1, 2, figsize=(16, 4))
for ax, name, xl, ttl in [(axs[0], "XSEC_AA", (850, 1450), "A–A′ zoom: right wing tip, slit spring, frame, C1 pad"),
                          (axs[1], "XSEC_BB", (380, 900), "B–B′ zoom: plate edge, pivot leg, frame, COM pad")]:
    c = ly.cell(name)
    for (l, d), (nm, fc) in XS.items():
        for hull, holes in polys(c, l, d):
            ax.add_patch(MPoly(hull, closed=True, fc=fc, ec="none"))
    ax.set_xlim(*xl); ax.set_ylim(-70, 200); ax.set_title(ttl, fontsize=10)
    ax.set_yticks([]); ax.tick_params(labelsize=7); ax.set_xlabel("position along cut (µm)", fontsize=8)
axs[1].legend(handles=hs, fontsize=7, loc="upper right")
plt.tight_layout()
plt.savefig("ormia_mic_xsection_zoom.png", dpi=160)
print("ok")
