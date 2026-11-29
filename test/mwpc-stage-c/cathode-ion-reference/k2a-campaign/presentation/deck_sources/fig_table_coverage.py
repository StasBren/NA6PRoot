#!/usr/bin/env python3
"""What the K2A response table covers in space (frozen kernel r14t72edge5): start points only in tiny discs around
wires -1, 0, +1 (14 log radii 15-135 um x 72 angles); the drift paths from those start points (computed once, here with
the independent field/drift); strip offsets D = +-10.2 mm in 0.17 mm steps along the wire, reused anywhere along w by
integer-strip recentering. Paths are from single_ion.py (same field model)."""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

import single_ion as SI
import style as S

AX = json.load(open("/home/claude/pres/data/upload_20261128_143502/kernel/green_axes.json"))
R = np.array(AX["r_um"]); P = 1.7


def main():
    fig = plt.figure(figsize=(14.5, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.6, 0.85, 1.0], wspace=0.25, left=0.04, right=0.99, bottom=0.22, top=0.88)
    # (a) cell with precomputed paths
    ax = fig.add_subplot(gs[0])
    ax.axhspan(3, 3.2, color=S.UC, lw=0); ax.axhspan(-3.2, -3, color=S.VC, lw=0)
    for k in range(-4, 5):
        tab = abs(k) <= 1
        if tab:
            for th in np.radians(np.arange(2.5, 360, 15.0)):
                s = SI.drift(3 * k + 0.0178 * np.cos(th), 0.0178 * np.sin(th))
                ax.plot(s.y[0], s.y[1], color=S.K2C, lw=0.6, alpha=0.55, zorder=1)
        ax.plot([3 * k], [0], "o", ms=7, color=S.K2C if tab else S.INK, zorder=3)
        ax.text(3 * k, -0.45, f"{k:+d}" if k else "0", ha="center", va="top", fontsize=8.5, color=S.INK2, zorder=4,
                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.8))
    ax.text(-13.2, 3.3, "U cathode", color=S.UC, fontsize=9.5); ax.text(-13.2, -3.3, "V cathode", color=S.VC, fontsize=9.5, va="top")
    ax.text(0.0, -0.36, "red lines: the ion paths stored in the table (every 3rd angle drawn).\nThey start only on wires −1, 0, +1, within 0.135 mm of the wire centre.",
            transform=ax.transAxes, fontsize=9, color=S.K2C, va="top")
    ax.text(10.5, 0.7, "wires ±2…±4:\nno table entries\n→ event refused", ha="center", fontsize=8.5, color=S.INK)
    ax.set_xlim(-13.5, 13.5); ax.set_ylim(-4.0, 4.0); ax.set_aspect("equal")
    ax.set_xlabel("u, across the wires  [mm]"); ax.set_ylabel("v  [mm]")
    ax.set_title("(a) cross-section: where table ions start, and their paths", fontsize=10.5, loc="left")
    # (b) zoom on one wire: the start-point grid
    ax = fig.add_subplot(gs[1])
    th = np.radians((np.arange(72) + 0.5) * 5)
    ax.add_patch(Circle((0, 0), 15, color="#9AA0A6", zorder=1))
    ax.add_patch(Circle((0, 0), 18.36, color=S.K2C, alpha=0.18, zorder=2, lw=0))
    for r in R:
        ax.add_patch(Circle((0, 0), r, fill=False, lw=0.5, color=S.INK2, alpha=0.6, zorder=2))
    rr, tt = np.meshgrid(R, th)
    ax.plot((rr * np.cos(tt)).ravel(), (rr * np.sin(tt)).ravel(), ".", ms=1.6, color=S.INK, zorder=3)
    ax.text(0, 0, "wire\n30 µm", ha="center", va="center", fontsize=7.5, color="white", zorder=4)
    ax.text(0.0, -0.17, "14 radii (15–135 µm, log-spaced) × 72 angles\n= 1008 start points per wire.\nRed band: where real clouds are (r_eff 16.1–18.4 µm).",
            transform=ax.transAxes, fontsize=9, va="top")
    ax.set_xlim(-140, 140); ax.set_ylim(-140, 140); ax.set_aspect("equal")
    ax.set_xlabel("u − 3k  [µm]", labelpad=1); ax.set_ylabel("v  [µm]")
    ax.set_title("(b) zoom on one wire: the start points", fontsize=10.5, loc="left")
    # (c) along the wire: D grid and reuse by whole-strip shifts
    ax = fig.add_subplot(gs[2])
    for n in range(-9, 10):
        ax.add_patch(Rectangle(((n - 0.5) * P, 0.0), P, 1.0, fill=False, ec=S.UC, lw=0.8))
        ax.add_patch(Rectangle(((n - 0.5) * P, -1.6), P, 1.0, fill=False, ec=S.UC, lw=0.8))
    ax.add_patch(Rectangle((-10.2, 0.0), 20.4, 1.0, color=S.K2C, alpha=0.12, lw=0))
    D = np.arange(-60, 61) * 0.17
    ax.plot(D, np.full_like(D, 1.12), "|", ms=4, color=S.K2C)
    ax.plot([0.4], [0.5], "o", ms=8, color=S.K2C)
    ax.text(0, 1.4, "table covers strip offsets D = ±10.2 mm\naround the cloud (121 values)", ha="center", fontsize=8.5, color=S.K2C)
    ax.plot([0.4 + 5 * P], [-1.1], "o", ms=8, color=S.K2C, alpha=0.5)
    ax.add_patch(FancyArrowPatch((0.4, 0.0), (0.4 + 5 * P, -0.65), arrowstyle="-|>", mutation_scale=11, color=S.INK2))
    ax.text(-15.3, -1.1, "cloud 5 strips further →", fontsize=8.5, va="center")
    ax.text(0.0, -0.17, "The field is the same all along the wire, so a cloud anywhere along w =\n\"which strip\" (a whole-number shift of the result)\n+ \"where on that strip\" (D, from the table).",
            transform=ax.transAxes, fontsize=9, va="top")
    ax.set_xlim(-15.8, 15.8); ax.set_ylim(-2.9, 2.2)
    ax.set_yticks([]); ax.set_xlabel("w, along the wire  [mm]  (U strips shown)")
    ax.set_title("(c) along the wire: strip offsets, reused by shifting", fontsize=10.5, loc="left")
    S.save(fig, "table_coverage")


if __name__ == "__main__":
    main()
