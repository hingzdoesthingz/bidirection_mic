"""
fig_polar_v2.py: polar response of the proposed v2 design for the report (Fig. polar).

AI-assisted (Claude), per course AI policy.
Uses ritz_model.py unchanged (Rayleigh-Ritz, at bias, in air): electrode-average deflection of the
right wing (C1) and the left wing (C2) for a 1 Pa plane wave from angle theta, at the resonance f_r
and at both ends of the S3 band (2.6 and 3.6 kHz). Each frequency is in dB relative to its own maximum,
so the gap between the two wings at 90 deg is the ILD.

Run:  python fig_polar_v2.py [out.png]
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ritz_model as rz

V2 = dict(T_POLY1=6.0, W_PLATE=1250.0, SPR_BEAM=6.0)       # legs retuned (5.3 um) so f_r = 3.1 kHz at bias
COLORS = ["#257de0", "#f47230", "#00b894"]                # categorical slots 1-3 (validated all-pairs)
FLOOR = -20.0                                             # dB at the centre of the plot

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "polar_v2.png"
    d = rz.retune(**V2)
    print("v2: legs %.2f um, f_r %.0f Hz at %.1f V" % (d["p"].LEG_W, d["f_r"], d["V_b"]))
    th = np.arange(-180, 181, 2.0)
    freqs = [(2600.0, "2.6 kHz"), (d["f_r"], "%.1f kHz ($f_r$)" % (d["f_r"] / 1e3)), (3600.0, "3.6 kHz")]

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 7})
    fig = plt.figure(figsize=(3.4, 1.75), dpi=800)
    ax = fig.add_axes([0.035, 0.11, 0.46, 0.78], projection="polar")      # polar left, legend right
    ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)       # 0 deg = front, +90 deg = right (Fig. 1)
    for (f, lab), c in zip(freqs, COLORS):
        n1, n2 = [], []
        for t in th:
            a, _ = rz.respond(d, f, t)
            n1.append(abs(d["e1"] @ a)); n2.append(abs(d["e2"] @ a))
        n1, n2 = np.array(n1), np.array(n2)
        ref = max(n1.max(), n2.max())
        L1, L2 = [np.maximum(20 * np.log10(v / ref), FLOOR) for v in (n1, n2)]
        i90 = np.argmin(abs(th - 90))
        ild = L1[i90] - L2[i90]
        print("%-16s ILD(90) %.1f dB" % (lab, ild))
        ax.plot(np.radians(th), L1 - FLOOR, color=c, lw=1.0, label="%s, ILD %.1f dB" % (lab, ild))
        ax.plot(np.radians(th), L2 - FLOOR, color=c, lw=1.0, ls=(0, (3, 1.5)))
    ticks = [-15, -10, -5]           # outer ring = 0 dB
    ax.set_rticks([t - FLOOR for t in ticks]); ax.set_yticklabels([])
    ax.set_rlim(0, -FLOOR)
    for t in ticks:                   # ring labels on the 45 deg line, white backing so curves don't cross them
        ax.text(np.radians(45), t - FLOOR, ("\u2212%d dB" if t == ticks[-1] else "\u2212%d") % -t, fontsize=5.5,
                color="#555555", ha="center", va="center", zorder=10,
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.9))
    ax.set_thetagrids(range(0, 360, 45), ["0°", "45°", "90°", "135°", "180°", "-135°", "-90°", "-45°"], fontsize=6)
    ax.grid(color="#d9d9d9", lw=0.5); ax.spines["polar"].set_color("#999999")
    ax.tick_params(axis="x", pad=-2, colors="#191919")
    h, l = ax.get_legend_handles_labels()
    h += [plt.Line2D([], [], color="#666666", lw=1.2), plt.Line2D([], [], color="#666666", lw=1.2, ls=(0, (3, 1.5)))]
    l += ["right wing (C1)", "left wing (C2)"]
    fig.legend(h, l, loc="center left", ncol=1, fontsize=6, frameon=False, handlelength=2.0,
               labelspacing=0.45, borderaxespad=0, bbox_to_anchor=(0.56, 0.5))
    fig.savefig(out, dpi=800, facecolor="white")
    print("saved", out)
