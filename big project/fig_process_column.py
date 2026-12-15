"""
fig_process_column.py: one-column fabrication process flow for the report (Fig. process).

AI-assisted (Claude), per course AI policy.
8 steps (i.-viii., as in Sec. 4), 2 rows x 4 schematic cross-sections through both wings.
Not to scale: films are thickened so each one is visible; thicknesses are given in the legend.

Run:  python fig_process_column.py [out.png]
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

C = dict(si="#b5b1aa", ox1="#5bc8a0", p1="#7f77dd", sac="#a6e3d0", sin="#f0997b", p2="#d85a30", au="#ba7517")
LEG = [("si", "Si (500 µm)"), ("ox1", "Oxide (1 µm)"), ("p1", "POLY1 (3 µm)"), ("sac", "Sac. oxide (4 µm)"),
       ("sin", "SiN (1 µm)"), ("p2", "POLY2 (0.5 µm)"), ("au", "Cr/Au (0.5 µm)")]
STEPS = ["i. Oxide", "ii. POLY1", "iii. Sac. oxide", "iv. SiN", "v. POLY2", "vi. Cr/Au", "vii. DRIE",
         "viii. HF release"]

# drawn thicknesses (arbitrary units), panel is 100 wide
Y_SI, T_OX, T_P1, T_SAC, T_SIN, T_P2, T_AU = 14.0, 2.2, 3.6, 6.0, 2.2, 1.6, 2.0
y_ox, y_p1 = Y_SI, Y_SI + T_OX
y_sac = y_p1 + T_P1
y_sin = y_sac + T_SAC
y_p2 = y_sin + T_SIN
SLITS = [(19, 21), (79, 81)]               # release slits: plate | springs / frame
POSTS = [(9, 12), (88, 91)]                # ANCHOR openings -> SiN posts on the POLY1 frame
CONTACT = (93, 100)                        # CONTACT opening for the COM pad
CAV = (23, 77)                             # backside DRIE cavity under the plate
HOLES = [(26 + 7 * k, 29 + 7 * k) for k in range(7)]   # backplate holes over the plate


def r(ax, x0, x1, y0, h, key):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, h, facecolor=C[key], edgecolor="none"))


def spans(x0, x1, gaps):
    """Pieces of [x0, x1] with the gaps removed."""
    out, a = [], x0
    for g0, g1 in sorted(gaps):
        if g0 > a: out.append((a, g0))
        a = max(a, g1)
    if a < x1: out.append((a, x1))
    return out


def draw(ax, step):
    released, etched = step >= 8, step >= 7
    for a, b in (spans(0, 100, [CAV]) if etched else [(0, 100)]):
        r(ax, a, b, 0, Y_SI, "si")
    for a, b in (spans(0, 100, [CAV]) if released else [(0, 100)]):
        r(ax, a, b, y_ox, T_OX, "ox1")
    if step >= 2:
        for a, b in spans(0, 100, SLITS):
            r(ax, a, b, y_p1, T_P1, "p1")
    if 3 <= step and not released:
        for a, b in spans(0, 100, POSTS + ([CONTACT] if step >= 6 else [])):
            r(ax, a, b, y_sac, T_SAC, "sac")
        for a, b in SLITS:
            r(ax, a, b, y_p1, T_P1, "sac")
    if released:                            # oxide stays only outside the posts
        r(ax, 0, POSTS[0][0], y_sac, T_SAC, "sac"); r(ax, POSTS[1][1], CONTACT[0], y_sac, T_SAC, "sac")
    if step >= 4:
        for a, b in spans(POSTS[0][0], POSTS[1][1], HOLES):
            r(ax, a, b, y_sin, T_SIN, "sin")
        for a, b in POSTS:
            r(ax, a, b, y_sac, T_SAC, "sin")
    if step >= 5:
        for a, b in spans(14, 86, HOLES + [(49, 51)]):
            r(ax, a, b, y_p2, T_P2, "p2")
    if step >= 6:
        r(ax, 14, 20, y_p2 + T_P2, T_AU, "au")      # pad on POLY2 (C1 / C2)
        r(ax, 94.5, 99, y_p1 + T_P1, T_AU, "au")      # COM pad on the POLY1 frame (CONTACT)
    ax.set_xlim(-1, 101); ax.set_ylim(-0.5, y_p2 + T_P2 + T_AU + 0.5)
    ax.set_aspect("auto"); ax.axis("off")


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "process_column.png"
    plt.rcParams.update({"font.family": "sans-serif", "font.size": 6.5})
    fig, axs = plt.subplots(2, 4, figsize=(3.45, 1.55), dpi=800)
    for k, ax in enumerate(axs.flat):
        draw(ax, k + 1)
        ax.set_title(STEPS[k], fontsize=6.5, pad=2, loc="left", x=0.0)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.9, bottom=0.2, wspace=0.12, hspace=0.6)
    fig.legend([Patch(facecolor=C[k]) for k, _ in LEG], [l for _, l in LEG], loc="lower center", ncol=4,
               fontsize=5.6, frameon=False, handlelength=1.1, handleheight=0.9, columnspacing=0.8,
               labelspacing=0.25, handletextpad=0.4, bbox_to_anchor=(0.5, 0.0))
    fig.savefig(out, dpi=800, facecolor="white")
    print("saved", out)
