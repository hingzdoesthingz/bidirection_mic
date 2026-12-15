"""
fig_layout_zoom.py: one-column mask layout with magnifier bubbles (report Fig. layout).

AI-assisted (Claude), per course AI policy.
Draws the DEVICE cell of ormia_mic.gds (rotated as in the TOP cell: C1 wing on the right, COM pad at the
bottom) and two magnified views: the torsion leg (pivot) and the folded tip spring + stem.

Run:  python fig_layout_zoom.py [out.png] [all|poly1]     (bubble content: all layers, or POLY1 only)
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch

from matplotlib.patches import PathPatch
from matplotlib.path import Path

import params
from fea_check import device
from gds_read import read_cell

# layer: (name for legend, face colour, alpha), drawn in this order
STYLE = {1: ("Slits / back cavity (open)", "#8f8a82", 1.0),
         2: ("POLY1 frame (anchored)", "#cbc7f3", 1.0),
         0: ("POLY1 plate, legs, springs (released)", "#7f77dd", 1.0),
         5: ("SiN backplate (holes)", "#f0997b", 0.45),
         6: ("POLY2: electrodes C1 | C2", "#d85a30", 0.85),
         3: ("Backplate posts (ANCHOR)", "#1f9e74", 1.0),
         4: ("Dimples", "#0b4f3f", 1.0),
         8: ("Cr/Au pads", "#ba7517", 1.0)}
ZOOMS = [dict(c=(0.0, 785.0), r=80.0, tag="leg"),           # top torsion leg (TOP-cell coords, um)
         dict(c=(540.0, 0.0), r=75.0, tag="spring")]        # right tip spring + stem


def released_patch(**kw):
    """Released POLY1 (plate, legs, springs, stems) from the FEA outline; same frame as the TOP cell."""
    poly, _, _ = device(params.get())
    polys = getattr(poly, "geoms", [poly])
    verts, codes = [], []
    for pg in polys:
        for ring in [pg.exterior, *pg.interiors]:
            c = np.asarray(ring.coords)
            verts += list(c); codes += [Path.MOVETO] + [Path.LINETO] * (len(c) - 2) + [Path.CLOSEPOLY]
    return PathPatch(Path(verts, codes), fc=STYLE[0][1], ec="none", **kw)


def load(path="ormia_mic.gds"):
    polys = read_cell(path, "DEVICE")
    return {k[0]: [np.c_[p[:, 1], -p[:, 0]] for p in v] for k, v in polys.items()}   # R270, as in TOP


def draw(ax, L, layers, clip=None, lw=0.0):
    for lay in layers:
        if lay == 0:
            pp = released_patch()
            ax.add_patch(pp)
            if clip is not None:
                pp.set_clip_path(clip)
            continue
        if lay not in L:
            continue
        name, col, a = STYLE[lay]
        pc = PolyCollection(L[lay], facecolors=col, edgecolors="none", alpha=a, linewidths=lw)
        if clip is not None:
            pc.set_clip_path(clip)
        ax.add_collection(pc)


def tangents(c1, r1, c2, r2):
    """External tangent points (display coords) of two circles."""
    c1, c2 = np.asarray(c1, float), np.asarray(c2, float)
    D = np.linalg.norm(c2 - c1); d = (c2 - c1) / D; n = np.array([-d[1], d[0]])
    s = (r2 - r1) / D; c = np.sqrt(max(0.0, 1 - s * s))
    out = []
    for sg in (1, -1):
        m = -s * d + sg * c * n
        out.append((c1 + r1 * m, c2 + r2 * m))
    return out


def label(ax, text, xy, xytext):
    ax.annotate(text, xy=xy, xytext=xytext, fontsize=5.3, color="#191919", ha="center", va="center",
                arrowprops=dict(arrowstyle="-", color="#191919", lw=0.5, shrinkA=0, shrinkB=0),
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), zorder=10)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "layout_zoom.png"
    mode = sys.argv[2] if len(sys.argv) > 2 else "all"
    L = load()
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 6})
    fig = plt.figure(figsize=(3.45, 2.85), dpi=800)

    # ---- main view: the die
    ax = fig.add_axes([0.0, 0.165, 0.56, 0.83])
    draw(ax, L, [1, 2, 0, 5, 6, 3, 4, 8])
    X0, X1, Y0, Y1 = -1059, 1059, -1303, 1303
    ax.set_xlim(X0 - 10, X1 + 10); ax.set_ylim(Y0 - 10, Y1 + 10); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(plt.Rectangle((X0, Y0), X1 - X0, Y1 - Y0, fc="none", ec="#555555", lw=0.5))
    for t, xy in (("C2\nwing", (-250, 330)), ("C1\nwing", (250, 330))):
        ax.text(*xy, t, ha="center", va="center", fontsize=5.5, color="white", weight="bold",
                bbox=dict(boxstyle="round,pad=0.2", fc="#3b3486", ec="none", alpha=0.9))
    for t, xy in (("C2", (-800, 140)), ("C1", (800, 140)), ("COM", (0, -1185))):
        ax.text(*xy, t, ha="center", va="center", fontsize=5.5, color="#191919", weight="bold")
    ax.plot([-950, -450], [-1215, -1215], color="#191919", lw=1.2, solid_capstyle="butt")   # scale bar
    ax.text(-700, -1150, "500 µm", ha="center", va="bottom", fontsize=5.3)

    # ---- bubbles
    size = 1.0                                                   # bubble diameter, inches
    w, h = size / 3.45, size / 2.85
    spots = [(0.615, 0.6), (0.615, 0.2)]
    bubble_layers = [2, 0, 5, 6, 3, 4, 8] if mode == "all" else [2, 0]
    fig.canvas.draw()
    for z, (bx, by) in zip(ZOOMS, spots):
        bax = fig.add_axes([bx, by, w, h])
        bax.set_xlim(z["c"][0] - z["r"], z["c"][0] + z["r"]); bax.set_ylim(z["c"][1] - z["r"], z["c"][1] + z["r"])
        bax.set_aspect("equal"); bax.axis("off")
        clip = Circle((0.5, 0.5), 0.5, transform=bax.transAxes)
        bax.add_patch(Circle((0.5, 0.5), 0.5, transform=bax.transAxes, fc=STYLE[1][1], ec="none", zorder=0))
        draw(bax, L, bubble_layers, clip=clip)
        bax.add_patch(Circle((0.5, 0.5), 0.5, transform=bax.transAxes, fc="none", ec="#444444", lw=0.8, zorder=11,
                             clip_on=False))
        ax.add_patch(Circle(z["c"], z["r"], fc="none", ec="#444444", lw=0.6, zorder=5))   # marker on the die
        # magnifier cone: external tangents between the marker and the bubble
        fig.canvas.draw()
        c1 = ax.transData.transform(z["c"]); r1 = ax.transData.transform((z["c"][0] + z["r"], z["c"][1]))[0] - c1[0]
        c2 = bax.transAxes.transform((0.5, 0.5)); r2 = bax.transAxes.transform((1.0, 0.5))[0] - c2[0]
        for p, q in tangents(c1, r1, c2, r2):
            P, Q = fig.transFigure.inverted().transform([p, q])
            fig.add_artist(Line2D([P[0], Q[0]], [P[1], Q[1]], color="#444444", lw=0.5))
        cx, cy = z["c"]
        if z["tag"] == "leg":
            label(bax, "torsion\nleg", (cx, cy + 30), (cx - 42, cy + 30))
            label(bax, "slit", (cx + 11.5, cy + 50), (cx + 40, cy + 50))
            label(bax, "frame", (cx + 45, cy + 5), (cx + 45, cy + 5))
            label(bax, "plate", (cx, cy - 55), (cx, cy - 55))
        else:
            label(bax, "tip spring", (cx - 23, cy + 40), (cx + 38, cy + 40))
            label(bax, "stem", (cx + 20, cy), (cx + 38, cy - 35))
            label(bax, "plate", (cx - 52, cy + 8), (cx - 52, cy + 8))

    keys = (0, 2, 1, 5, 6, 3, 8)
    names = [STYLE[k][0] for k in keys]
    handles = [Patch(fc=STYLE[k][1], alpha=STYLE[k][2], ec="none") for k in keys]
    fig.legend(handles, names, loc="lower center", ncol=2, fontsize=5.3, frameon=False, handlelength=1.1,
               handleheight=0.9, columnspacing=0.8, labelspacing=0.2, handletextpad=0.4, bbox_to_anchor=(0.5, -0.01))
    fig.savefig(out, dpi=800, facecolor="white")
    print("saved", out)
