#!/usr/bin/env python3
"""Explanatory diagrams for the PI slides on strip charge versus muon incidence (2026-12-07).

Schematic geometry is to scale (gap ±3 mm, anode pitch 3 mm, strip pitch 1.7 mm, stereo tan 0.1); the strip-charge
bars use a Gaussian footprint of RMS 1.45 strips (the measured width at normal incidence) and are illustrations, not
simulation output. The measured points in figure D3 are read from the strip_incidence_v2 scan analysis
(pi_questions.py strips -> scan_q2/strips/profiles.csv); the toy events in D3 are illustrations with a stated seed.

  python3 pi_strip_incidence_diagrams.py --scan-profiles R/strip_incidence_v2/scan_q2/strips/profiles.csv --out NEW_DIR
Writes D1_geometry.png, D2_side_view.png, D3_centroid.png, D4_parallax.png, D5_anode.png (refuses to overwrite).
"""
import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

GAP, APITCH, SP, TAN = 3.0, 3.0, 1.7, 0.1          # mm, mm, mm, stereo
W0STR = 1.45                                         # footprint RMS at normal incidence (strips, measured)
INK, MUTED, LINE = "#16202E", "#4A5568", "#C9CED4"
UC, VC, WIRE, ACC, RED = "#1F4E9E", "#D9822B", "#C8102E", "#2F5D9E", "#C8102E"
GREEN = "#2E7D38"
plt.rcParams.update({"font.family": ["Inter", "DejaVu Sans"], "font.size": 15, "axes.edgecolor": INK,
                     "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.linewidth": 1.0, "figure.facecolor": "white", "savefig.dpi": 200,
                     "mathtext.fontset": "dejavusans"})


def strip_bars(ax, centers_mm, charges, y0, h, w_lo, w_hi, color, label=None):
    """Bars of induced strip charge (Gaussian footprint of RMS W0STR strips) for avalanches at centers_mm."""
    edges = np.arange(math.floor(w_lo / SP) - 0.5, math.ceil(w_hi / SP) + 0.5, 1.0) * SP
    sig = W0STR * SP
    q = np.zeros(len(edges) - 1)
    from math import erf
    for c, a in zip(centers_mm, charges):
        cdf = np.array([0.5 * (1 + erf((e - c) / (sig * math.sqrt(2)))) for e in edges])
        q += a * np.diff(cdf)
    q /= q.max()
    for i in range(len(q)):
        if edges[i] < w_lo - 1e-9 or edges[i + 1] > w_hi + 1e-9:
            continue
        ax.add_patch(Rectangle((edges[i] + 0.06, y0), SP - 0.12, h * q[i], color=color, alpha=0.85, lw=0))
    ax.plot([w_lo, w_hi], [y0, y0], color=INK, lw=1)
    cen = float((np.array(centers_mm) * np.array(charges)).sum() / np.sum(charges))
    return cen


def cathodes_wv(ax, w_lo, w_hi, wire_label=True):
    ax.add_patch(Rectangle((w_lo, GAP), w_hi - w_lo, 0.35, color=UC, lw=0))
    ax.add_patch(Rectangle((w_lo, -GAP - 0.35), w_hi - w_lo, 0.35, color=VC, lw=0))
    ax.plot([w_lo, w_hi], [0, 0], color=WIRE, lw=2.2, zorder=2)
    if wire_label:
        ax.text(w_hi - 0.1, 0.18, "anode wire (runs along w)", ha="right", va="bottom", fontsize=12, color=WIRE)


def d1_geometry(out):
    fig, (a, b) = plt.subplots(1, 2, figsize=(16.6, 6.2), gridspec_kw=dict(width_ratios=[1.05, 1]))
    # (a) top view: wires along w, U strips nearly along u
    U0, U1, W0, W1 = -7.5, 7.5, -5.6, 5.6
    for n in range(-5, 5):
        c = (n + 0.5) * SP
        uu = np.array([U0, U1])
        ys = c + TAN * uu
        if n % 2 == 0:
            a.fill_between(uu, ys, ys + SP, color=UC, alpha=0.07, lw=0)
        a.plot(uu, ys, color=UC, lw=0.9, alpha=0.8)
    for k in range(-2, 3):
        a.axvline(APITCH * k, color=WIRE, lw=1.8)
    # track A: theta_w = 45 deg, projection along w (6 mm)
    a.add_patch(FancyArrowPatch((-4.5, -3.0), (-4.5, 3.0), arrowstyle="-|>", mutation_scale=22, lw=4, color=INK))
    a.text(-4.25, 3.5, "track tilted ALONG the wires\n(θw = 45°): projection 6 mm\n→ crosses 3.5 strips", fontsize=13, va="bottom", ha="left", color=INK,
           bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    # track B: theta_u = 30 deg, projection along u (3.46 mm)
    a.add_patch(FancyArrowPatch((2.0, -3.6), (5.46, -3.6 + TAN * 0), arrowstyle="-|>", mutation_scale=22, lw=4, color=GREEN))
    a.text(3.7, -4.0, "track tilted ACROSS the wires (θu = 30°):\nprojection 3.5 mm along the strips → 0.2 strip", fontsize=13,
           ha="center", va="top", color=GREEN, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    a.set_xlim(U0, U1); a.set_ylim(W0 - 0.9, W1); a.set_aspect("equal")
    a.set_xlabel("u  (across the wires)  [mm]"); a.set_ylabel("w  (along the wires)  [mm]")
    a.set_title("Top view: anode wires (red) and U strips (blue, pitch 1.7 mm, tilt 5.7°)", loc="left", fontsize=15)
    # (b) definitions in 2 side views
    b.axis("off")
    b.text(0.0, 0.98, "What the strips measure", fontsize=19, weight="bold", va="top")
    lines = [("Strips run almost across the wires, so a strip number is a position ALONG the wire:",
              "U = (w − 0.1·u)/1.7 mm,  V = (w + 0.1·u)/1.7 mm."),
             ("Electrons drift in the (u, v) plane to a wire. The field has no w component,",
              "so every avalanche keeps the w of the electron that started it."),
             ("θw = atan(dw/dv): tilt in the plane that contains the wire.",
              "The avalanches spread along the wire over 6 mm × tan θw → several strips."),
             ("θu = atan(du/dv): tilt across the wires. The electrons reach different wires,",
              "but at the same w → the strip pattern hardly moves (only via the 5.7° stereo tilt)."),
             ("Distance to the anode d: where in the 3 mm wire cell the track crosses.",
              "Avalanches always sit on a wire, so the footprint shape cannot depend on d.")]
    y = 0.86
    for i, (l1, l2) in enumerate(lines):
        b.text(0.0, y, f"{i + 1}", fontsize=22, color=ACC, weight="bold", va="top")
        b.text(0.06, y, l1 + "\n" + l2, fontsize=14.2, va="top", color=INK, linespacing=1.35)
        y -= 0.175
    fig.tight_layout()
    fig.savefig(out / "D1_geometry.png"); plt.close(fig)


def d2_side(out, prof):
    fig = plt.figure(figsize=(16.6, 7.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.42, wspace=0.16)
    meas = {0: 1.45, 20: 1.49, 45: 1.71}
    series = {0: "U: |theta_w| -0.1-2.5 deg", 20: "U: |theta_w| 17.5-25.0 deg", 45: "U: |theta_w| 37.5-50.0 deg"}
    pv = prof[prof.figure == "profile_vs_theta_w"]
    ref = pv[pv.series == series[0]]
    for j, tw in enumerate((0, 20, 45)):
        ax = fig.add_subplot(gs[0, j])
        t = math.tan(math.radians(tw))
        w_lo, w_hi = -5.0, 5.0
        cathodes_wv(ax, w_lo, w_hi, wire_label=False)
        ax.plot([-GAP * t, GAP * t], [-GAP, GAP], color=INK, lw=2.6, zorder=3)
        vs = np.array([-2.5, -1.5, -0.6, 0.6, 1.5, 2.5])
        ws = vs * t
        ax.scatter(ws, vs, s=45, color=INK, zorder=4)
        for wv, vv in zip(ws, vs):
            ax.annotate("", xy=(wv, 0.1 * np.sign(vv)), xytext=(wv, vv), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1, ls=(0, (3, 2))))
        ax.scatter(ws, np.zeros_like(ws), marker="*", s=170, color=WIRE, zorder=5)
        if tw > 0:
            ax.annotate("", xy=(GAP * t, -0.9), xytext=(-GAP * t, -0.9), arrowprops=dict(arrowstyle="<->", color=WIRE, lw=1.8))
            ax.text(-4.85, 2.75, f"avalanches spread over\n6 mm × tan {tw}° = {6 * t:.1f} mm", ha="left", va="top", fontsize=12.5, color=WIRE)
        else:
            ax.text(-4.85, 2.75, "all avalanches at\nthe same w", ha="left", va="top", fontsize=12.5, color=WIRE)
        ax.set_title(f"θw = {tw}°", fontsize=18, weight="bold", loc="left")
        ax.set_xlim(w_lo, w_hi); ax.set_ylim(-3.6, 3.6); ax.set_aspect("equal")
        ax.set_xlabel("w  (along the wire)  [mm]", fontsize=13); ax.set_yticks([-3, 0, 3])
        if j == 0:
            ax.set_ylabel("v  [mm]")
            ax.text(w_hi - 0.1, 0.2, "anode wire", ha="right", va="bottom", fontsize=12, color=WIRE)
            ax.text(w_hi - 0.1, 2.55, "U cathode", ha="right", va="top", fontsize=12, color=UC)
            ax.text(w_hi - 0.1, -2.55, "V cathode", ha="right", va="bottom", fontsize=12, color=VC)
        b = fig.add_subplot(gs[1, j])
        x = pv[pv.series == series[tw]]
        if tw > 0:
            b.plot(ref.x_mean, ref["mean"], color=LINE, lw=3, label="θw ≈ 0°")
        b.plot(x.x_mean, x["mean"], "o-", color=UC, ms=5, lw=2, label=f"θw = {tw}°")
        b.set_xlim(-6, 6); b.set_ylim(0, 0.34)
        b.set_xlabel("strip offset from the track  [strips]", fontsize=13)
        if j == 0:
            b.set_ylabel("fraction of plane\ncharge per strip", fontsize=13)
        b.text(0.03, 0.93, f"RMS width {meas[tw]:.2f} strips", transform=b.transAxes, fontsize=13.5, color=UC, va="top", weight="bold")
        b.text(0.03, 0.78, "simulated, U plane, 100 ns", transform=b.transAxes, fontsize=11.5, color=MUTED, va="top")
        if tw > 0:
            b.legend(fontsize=11, loc="upper right", frameon=False)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.94, bottom=0.09)
    fig.savefig(out / "D2_side_view.png"); plt.close(fig)


def toy_event(rng, tw, big_at=None):
    """Illustrative clusters along a track: Poisson count (2.5/mm of path), sizes mostly 1-3 electrons, optional
    delta electron; per-electron avalanche gain exponential-like (Gamma, shape 1.5)."""
    t = math.tan(math.radians(tw))
    path = 2 * GAP / math.cos(math.radians(tw))
    k = rng.poisson(2.5 * path)
    vs = np.sort(rng.uniform(-GAP, GAP, k))
    sz = rng.choice([1, 1, 1, 1, 1, 1, 2, 2, 3, 4], size=k)
    if big_at is not None:
        vs = np.append(vs, big_at); sz = np.append(sz, 40)
    q = np.array([rng.gamma(1.5, 1 / 1.5, s).sum() for s in sz])
    return vs * t, vs, q


def d3_centroid(out, prof):
    fig = plt.figure(figsize=(16.6, 7.2))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.2], height_ratios=[1.25, 1], wspace=0.25, hspace=0.38)
    tw = 45
    t = math.tan(math.radians(tw))
    for j, (seed, big, title) in enumerate(((11, None, "event A: charge spread evenly"),
                                             (5, 2.2, "event B: one δ-electron near the U side"))):
        ax = fig.add_subplot(gs[0, j])
        rng = np.random.default_rng(seed)
        ws, vs, q = toy_event(rng, tw, big)
        w_lo, w_hi = -5.0, 5.0
        cathodes_wv(ax, w_lo, w_hi, wire_label=False)
        ax.plot([-GAP * t, GAP * t], [-GAP, GAP], color=INK, lw=2.2, zorder=3)
        ax.scatter(ws, vs, s=18 + 9 * q, color=INK, alpha=0.85, zorder=4)
        ax.scatter(ws, np.zeros_like(ws), marker="*", s=20 + 14 * q, color=WIRE, alpha=0.8, zorder=5)
        ax.set_title(title, fontsize=15, loc="left")
        ax.set_xlim(w_lo, w_hi); ax.set_ylim(-3.6, 3.6); ax.set_aspect("equal")
        ax.set_yticks([-3, 0, 3]); ax.set_xlabel("w  [mm]", fontsize=13)
        if j == 0:
            ax.set_ylabel("v  [mm]")
        b = fig.add_subplot(gs[1, j])
        cen = strip_bars(b, ws, q, 0, 1.0, -5.95, 5.95, UC)
        b.axvline(0, color=INK, lw=1.6, ls=(0, (4, 3)))
        b.axvline(cen, color=RED, lw=2.8)
        b.text(0.03, 1.12, "track", transform=b.transAxes, fontsize=12.5, color=INK, va="top")
        b.text(0.97, 1.12, f"centroid {cen / SP:+.2f} strips", transform=b.transAxes, fontsize=12.5, color=RED, va="top", ha="right", weight="bold")
        b.set_xlim(-6, 6); b.set_ylim(0, 1.15); b.set_yticks([])
        b.set_xlabel("w  [mm]   (bars: strip charge, sketch)", fontsize=12.5)
    ax = fig.add_subplot(gs[:, 2])
    th = np.linspace(0, 47, 200)
    Ls = 6 * np.tan(np.radians(th)) / SP
    s0 = 0.10
    r = prof[(prof.figure == "resolution_vs_theta_w")]
    for neff, ls, lab in ((1, "--", "1 lump: all charge at one random point"), (7, "-", "≈ 7 equal lumps: matches"), (50, ":", "50 equal electrons (no fluctuations)")):
        ax.plot(th, np.sqrt(s0 ** 2 + (Ls / math.sqrt(12)) ** 2 / neff), ls=ls, color=INK if neff == 7 else MUTED, lw=2, label=lab)
    for ser, mk, col in (("U 100 ns", "o", UC), ("V 100 ns", "s", VC)):
        x = r[r.series == ser]
        ax.errorbar(x.x_mean, x["mean"], yerr=x["sem"], fmt=mk, color=col, ms=8, label=f"simulated, {ser[0]} plane", zorder=4)
    ax.set_xlim(0, 47); ax.set_ylim(0, 1.0)
    ax.set_xlabel("|θw|  [deg]"); ax.set_ylabel("RMS of centroid − track  [strips]")
    ax.legend(fontsize=11.5, loc="upper left", frameon=False)
    ax.text(46, 0.025, "σ ≈ √( 0.10² + (L/√12)² / N_eff )\nL = 6 mm · tan θw / 1.7 mm  (strips)", fontsize=12, color=MUTED, va="bottom", ha="right")
    ax.set_title("scan: 1,350 muons per angle, 100 ns", fontsize=15, loc="left")
    fig.subplots_adjust(left=0.05, right=0.99, bottom=0.1, top=0.94)
    fig.savefig(out / "D3_centroid.png"); plt.close(fig)


def d4_parallax(out):
    fig, (a, b) = plt.subplots(1, 2, figsize=(16.6, 6.4), gridspec_kw=dict(width_ratios=[1.35, 1]))
    tw = 35
    t = math.tan(math.radians(tw))
    w_lo, w_hi = -6, 6
    cathodes_wv(a, w_lo, w_hi, wire_label=False)
    a.text(w_lo + 0.1, 0.12, "anode wire", color=WIRE, fontsize=12, va="bottom")
    a.text(w_lo + 0.1, GAP + 0.45, "U cathode (U strips)", color=UC, fontsize=13, va="bottom")
    a.text(w_lo + 0.1, -GAP - 0.45, "V cathode (V strips)", color=VC, fontsize=13, va="top")
    a.plot([-GAP * t, GAP * t], [-GAP, GAP], color=INK, lw=2.6, zorder=3)
    vs = np.linspace(-2.6, 2.6, 8)
    for vv in vs:
        ww = vv * t
        col = UC if vv > 0 else VC
        a.scatter([ww], [vv], s=55, color=col, zorder=4)
        a.annotate("", xy=(ww, 0.08 * np.sign(vv)), xytext=(ww, vv), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1, ls=(0, (3, 2))))
        # ion leaving the wire towards the cathode on the side the electron came from
        a.annotate("", xy=(ww + 0.25, 1.7 * np.sign(vv)), xytext=(ww + 0.25, 0.15 * np.sign(vv)),
                   arrowprops=dict(arrowstyle="-|>", color=col, lw=2.2))
    a.text(2.4, 0.9, "ions from the upper\nhalf drift up, towards U", color=UC, fontsize=12.5, va="center")
    a.text(-5.85, -0.9, "ions from the lower\nhalf drift down, towards V", color=VC, fontsize=12.5, va="center")
    for v_eff, col, nm in ((0.36, UC, "U"), (-0.36, VC, "V")):
        a.plot([v_eff * t], [v_eff], marker="D", ms=12, color=col, mec="white", mew=1.5, zorder=6)
    a.plot([0], [0], marker="o", ms=11, color="white", mec=INK, mew=2, zorder=6)
    a.annotate("U measures the track here\n(v_eff = +0.36 mm at 7 µs)", xy=(0.36 * t, 0.36), xytext=(-5.85, 2.1), fontsize=12, color=UC,
               arrowprops=dict(arrowstyle="-", color=UC, lw=1.2))
    a.annotate("V measures it here\n(v_eff = −0.36 mm)", xy=(-0.36 * t, -0.36), xytext=(2.4, -2.3), fontsize=12, color=VC,
               arrowprops=dict(arrowstyle="-", color=VC, lw=1.2))
    a.set_xlim(w_lo, w_hi); a.set_ylim(-3.9, 3.9); a.set_aspect("equal")
    a.set_xlabel("w  (along the wire)  [mm]"); a.set_ylabel("v  [mm]")
    a.set_title(f"θw = {tw}°: ions move towards the cathode on their side", fontsize=15, loc="left")
    b.axis("off")
    b.text(0.0, 0.98, "Parallax between the two planes", fontsize=19, weight="bold", va="top")
    txt = ("An ion moving towards a cathode induces more and more\n"
           "charge on that cathode. The upper half-track feeds ions\n"
           "towards U, the lower half towards V.\n\n"
           "So U measures w at a point above mid-gap and V below it:\n"
           "residual = v_eff × tan θw / 1.7 mm   (strips).\n\n"
           "v_eff grows while the ions travel:")
    b.text(0.0, 0.86, txt, fontsize=14.2, va="top", linespacing=1.38)
    rows = [("integration", "U plane", "V plane"), ("100 ns", "+0.07 mm", "−0.07 mm"), ("500 ns", "+0.12 mm", "−0.12 mm"), ("7 µs", "+0.36 mm", "−0.36 mm")]
    y = 0.30
    for i, row in enumerate(rows):
        for xo, c in zip((0.02, 0.36, 0.66), row):
            b.text(xo, y, c, fontsize=14.5, weight="bold" if i == 0 else "normal", color=(UC if xo == 0.36 and i else VC if xo == 0.66 and i else INK), va="top")
        y -= 0.075
    b.text(0.0, -0.02, "It is far below the 1.5 mm half-gap: each cathode also sees the ions\nmoving away from it, and by 7 µs the ions have covered only part of the gap.",
           fontsize=12.5, color=MUTED, va="top")
    fig.tight_layout()
    fig.savefig(out / "D4_parallax.png"); plt.close(fig)


def d5_anode(out):
    fig, axs = plt.subplots(1, 2, figsize=(16.6, 5.9))
    for ax, d, title in ((axs[0], 0.0, "track over a wire (d = 0)"), (axs[1], 1.5, "track half-way between wires (d = 1.5 mm)")):
        ax.add_patch(Rectangle((-4.6, GAP), 9.2, 0.3, color=UC, lw=0))
        ax.add_patch(Rectangle((-4.6, -GAP - 0.3), 9.2, 0.3, color=VC, lw=0))
        for k in (-1, 0, 1):
            ax.plot([APITCH * k], [0], "o", ms=10, color=WIRE, zorder=5)
        ax.plot([d, d], [-GAP, GAP], color=INK, lw=2.6)
        if d == 0:
            for s in (1, -1):
                ax.annotate("", xy=(0, 0.22 * s), xytext=(0, 2.7 * s), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.6, ls=(0, (3, 2))))
            ax.text(0.35, 1.3, "electrons arrive from above\nand below: avalanche on the\ntop and bottom of the wire", fontsize=12.5, va="center")
        else:
            for s in (1, -1):
                for vv in (2.6, 1.2):
                    for k, sgn in ((0, -1), (1, 1)):
                        xw = APITCH * k
                        ax.annotate("", xy=(xw - 0.2 * sgn, 0.05 * s), xytext=(d, vv * s),
                                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.2, ls=(0, (3, 2)),
                                                    connectionstyle=f"arc3,rad={0.35 * s * sgn}"))
            ax.text(-4.4, 1.6, "electrons split between two\nwires and arrive from the side:\navalanche on the side of the wire", fontsize=12.5, va="center")
        ax.set_xlim(-4.6, 4.6); ax.set_ylim(-3.6, 3.6); ax.set_aspect("equal")
        ax.set_xlabel("u  (across the wires)  [mm]"); ax.set_yticks([-3, 0, 3])
        ax.set_title(title, fontsize=15, loc="left")
    axs[0].set_ylabel("v  [mm]")
    fig.text(0.5, 0.015, "Same strip footprint in both cases. Simulated plane charge / ion charge: 12.1% → 11.2% at 100 ns, 19.7% → 19.4% at 500 ns, 31.4% → 29.7% at 7 µs.",
             ha="center", fontsize=12.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(out / "D5_anode.png"); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan-profiles", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    if out.exists():
        raise SystemExit(f"{out} exists (refusing overwrite)")
    prof = pd.read_csv(a.scan_profiles)
    out.mkdir(parents=True)
    d1_geometry(out); d2_side(out, prof); d3_centroid(out, prof); d4_parallax(out); d5_anode(out)
    print("PASS diagrams ->", out)


if __name__ == "__main__":
    main()
