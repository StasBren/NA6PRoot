#!/usr/bin/env python3
"""Cell geometry figure (frozen model): 9 anodes (30 um, pitch 3 mm, 2100 V) at v = 0, grounded cathodes at v = +-3 mm,
U strips on the upper cathode (U = w - 0.1 u), V strips on the lower (V = w + 0.1 u), pitch 1.7 mm, contiguous.
Wire diameter is drawn enlarged (marked); all other dimensions to scale."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import style as S

P, GAP, PITCH, TAN = 1.7, 3.0, 3.0, 0.1


def panel_3d(ax):
    U0, U1, W0, W1 = -7.5, 7.5, -6.0, 6.0
    for v, col, nm in ((GAP, S.UC, "U"), (-GAP, S.VC, "V")):
        ax.add_collection3d(Poly3DCollection([[(U0, W0, v), (U1, W0, v), (U1, W1, v), (U0, W1, v)]], facecolor=col, alpha=0.10, edgecolor=col, lw=0.8))
        sgn = +1 if nm == "U" else -1
        for n in range(-6, 7):
            c = (n + 0.5) * P
            uu = np.linspace(U0, U1, 2); ww = c + sgn * TAN * uu
            m = (ww > W0) & (ww < W1)
            if m.sum() == 2:
                ax.plot(uu, ww, [v, v], color=col, lw=0.9, alpha=0.9)
    for k in (-2, -1, 0, 1, 2):
        ax.plot([3 * k, 3 * k], [W0, W1], [0, 0], color=S.K2C if abs(k) <= 1 else S.INK, lw=1.8)
    ax.text2D(0.02, 0.86, "U cathode (upper)", transform=ax.transAxes, color=S.UC, fontsize=9)
    ax.text2D(0.02, 0.80, "anode wires (along w)", transform=ax.transAxes, color=S.INK, fontsize=9)
    ax.text2D(0.02, 0.74, "V cathode (lower)", transform=ax.transAxes, color=S.VC, fontsize=9)
    ax.set_xlabel("u [mm]", labelpad=-2); ax.set_ylabel("w [mm]  (along the wires)", labelpad=-2); ax.set_zlabel("v", labelpad=-6)
    ax.set_xlim(U0, U1); ax.set_ylim(W0, W1); ax.set_zlim(-3.5, 3.5)
    ax.set_box_aspect((15, 12, 7))
    ax.view_init(elev=16, azim=-58)
    ax.tick_params(labelsize=7, pad=0)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor((1, 1, 1, 0)); a.pane.set_edgecolor("#E3E6EA")
    ax.grid(False)
    ax.set_title("3D view (5 of the 9 wires shown)", fontsize=10.5, loc="left", pad=0)


def panel_section(ax):
    ax.axhspan(GAP, GAP + 0.25, color=S.UC, alpha=0.85, lw=0)
    ax.axhspan(-GAP - 0.25, -GAP, color=S.VC, alpha=0.85, lw=0)
    ax.text(-13.2, GAP + 0.4, "U cathode: strips, 0 V  (v = +3 mm)", color=S.UC, fontsize=9.5, va="bottom")
    ax.text(-13.2, -GAP - 0.4, "V cathode: strips, 0 V  (v = −3 mm)", color=S.VC, fontsize=9.5, va="top")
    for k in range(-4, 5):
        ax.plot([3 * k], [0], "o", ms=6.5, color=S.K2C if abs(k) <= 1 else S.INK, zorder=4)
        ax.text(3 * k, -0.55, f"{k:+d}" if k else "0", ha="center", va="top", fontsize=8, color=S.INK2)
    ax.text(5.6, -1.75, "anodes: 30 µm diameter (drawn enlarged), 2100 V", ha="center", fontsize=8.5, color=S.INK)
    a = FancyArrowPatch((0, 1.5), (3, 1.5), arrowstyle="<->", mutation_scale=10, color=S.INK2); ax.add_patch(a)
    ax.text(1.5, 1.65, "pitch 3 mm", ha="center", fontsize=8.5, color=S.INK2)
    a = FancyArrowPatch((10.6, 0), (10.6, GAP), arrowstyle="<->", mutation_scale=10, color=S.INK2); ax.add_patch(a)
    ax.text(10.85, 1.5, "3 mm", fontsize=8.5, color=S.INK2, va="center")
    ax.annotate("", xy=(-10.5, 2.7), xytext=(-10.5, 0.5), arrowprops=dict(arrowstyle="-|>", color=S.UC, lw=1.2))
    ax.annotate("", xy=(-10.5, -2.7), xytext=(-10.5, -1.2), arrowprops=dict(arrowstyle="-|>", color=S.VC, lw=1.2))
    ax.text(-10.2, 1.9, "ions born above\na wire drift to U", fontsize=8, color=S.UC, va="center")
    ax.text(-10.2, -1.95, "ions born below\na wire drift to V", fontsize=8, color=S.VC, va="center")
    ax.text(5.6, -2.45, "red: wires −1, 0, +1 covered by the K2A table", ha="center", fontsize=8.5, color=S.K2C)
    ax.set_xlim(-13.5, 13.5); ax.set_ylim(-4.6, 4.6); ax.set_aspect("equal")
    ax.set_xlabel("u, across the wires  [mm]"); ax.set_ylabel("v  [mm]")
    ax.set_title("cross-section: 9 anodes between two cathodes (Ar/CO₂ 70:30)", fontsize=10.5, loc="left")


def panel_top(ax):
    U0, U1, W0, W1 = -7.5, 7.5, -5.5, 5.5
    for k in (-2, -1, 0, 1, 2):
        ax.axvline(3 * k, color=S.K2C if abs(k) <= 1 else "#9AA0A6", lw=1.6, zorder=1)
    uu = np.array([U0, U1])
    for n in range(-6, 7):
        c = (n + 0.5) * P
        ax.plot(uu, c + TAN * uu, color=S.UC, lw=1.1, alpha=0.9)
        ax.plot(uu, c - TAN * uu, color=S.VC, lw=1.1, alpha=0.9)
    a = FancyArrowPatch((5.6, 0.5 * P + 0.56), (5.6, 1.5 * P + 0.56), arrowstyle="<->", mutation_scale=9, color=S.UC); ax.add_patch(a)
    ax.text(5.8, P + 0.56, "1.7 mm", color=S.UC, fontsize=8.5, va="center")
    ax.text(0.0, -0.2, "blue: U strip edges (upper cathode)\norange: V strip edges (lower cathode)\nboth seen from above; red/grey: wires",
            transform=ax.transAxes, fontsize=8.3, va="top")
    ax.text(0.62, -0.2, "U = w − 0.1u,  V = w + 0.1u\ntilt ±5.7° (tan = 0.1)\nw = (U + V)/2,  u = (V − U)/0.2",
            transform=ax.transAxes, fontsize=8.3, va="top")
    ax.set_xlim(U0, U1); ax.set_ylim(W0, W1); ax.set_aspect("equal")
    ax.set_xlabel("u, across the wires  [mm]"); ax.set_ylabel("w, along the wires  [mm]")
    ax.set_title("top view: strips almost perpendicular to the wires", fontsize=10.5, loc="left")


def main():
    fig = plt.figure(figsize=(14.2, 5.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.45, 0.95], wspace=0.22, left=0.0, right=0.99, bottom=0.2, top=0.92)
    panel_3d(fig.add_subplot(gs[0], projection="3d"))
    panel_section(fig.add_subplot(gs[1]))
    panel_top(fig.add_subplot(gs[2]))
    S.save(fig, "geometry")


if __name__ == "__main__":
    main()
