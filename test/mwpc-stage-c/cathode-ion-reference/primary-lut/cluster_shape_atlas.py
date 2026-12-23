#!/usr/bin/env python3
"""ATLAS-style cluster-shape figure from the tables written by `cluster_shape.py plot DIR`.

  python3 cluster_shape_atlas.py DIR [--font-size 8]
reads DIR/summary.json and DIR/plotdata/*.csv, writes DIR/atlas/ (new directory, never overwritten):
  cluster_shape_atlas.png/.pdf   2x2 panels sized for a slide (6.56 x 4.92 in)
  cluster_shape_{a,b,c,d}.png/.pdf  the same panels one by one
Style: Helvetica (TeX Gyre Heros), ticks inside on all sides with minor ticks, axis titles at the axis ends,
bold-italic experiment label + "Simulation", frameless legends, Poisson error bars on the histogram.
"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.ticker import AutoMinorLocator, LogLocator, NullFormatter
import argparse, csv, json
from pathlib import Path
from types import SimpleNamespace
import glob
HEROS = sorted(glob.glob("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-*.otf")
               + glob.glob("/usr/share/texlive/texmf-dist/fonts/opentype/public/tex-gyre/texgyreheros-*.otf"))
for f in HEROS:
    fm.fontManager.addfont(f)
# Helvetica clone if installed (apt install tex-gyre), else Liberation Sans / Arial (same metrics), else DejaVu Sans
FONTS = ["TeX Gyre Heros", "Helvetica", "Nimbus Sans", "Liberation Sans", "Arial", "DejaVu Sans"]
FS = 8.0
d = None
FONT = next(f for f in FONTS if any(e.name == f for e in fm.fontManager.ttflist))


def style():
  plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": FONTS, "mathtext.fontset": "custom", "mathtext.rm": FONT,
    "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold", "font.size": FS,
    "axes.labelsize": FS, "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS * 0.9,
    "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.minor.visible": True, "ytick.minor.visible": True, "xtick.major.size": 6, "ytick.major.size": 6,
    "xtick.minor.size": 3, "ytick.minor.size": 3, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.minor.width": 0.6, "ytick.minor.width": 0.6, "legend.frameon": False, "legend.handlelength": 1.6,
    "lines.markersize": 4, "errorbar.capsize": 0, "axes.labelpad": 2})


def load(dirp):
    """The plot tables as the panels use them (0-100 ns unless stated)."""
    dirp = Path(dirp)
    rows = lambda n: list(csv.DictReader(open(dirp / "plotdata" / f"{n}.csv")))
    summ = json.loads((dirp / "summary.json").read_text())
    off = list(range(-6, 7))
    prof = {}
    for T in (100, 500, 7000):
        m = {float(r["offset_strips"]): float(r["mean_fraction"]) for r in rows("profile")
             if r["reference"] == "track_min_window" and int(r["time_ns"]) == T}
        prof[T] = [m[o] for o in off]
    cont = {}
    for T in (100, 500):
        rr = sorted((r for r in rows("containment") if int(r["time_ns"]) == T), key=lambda r: int(r["lead_plus_minus"]))
        cont[T] = ([float(r["mean"]) for r in rr], [float(r["p01"]) for r in rr])
    tw, tw_lo, tw_n = {}, None, None
    for T in (100, 500):
        rr = sorted((r for r in rows("width_vs_theta_w") if int(r["time_ns"]) == T), key=lambda r: float(r["theta_w_lo"]))
        tw[T] = {k: [float(r[s]) for r in rr] for k, s in (("med", "median"), ("p16", "p16"), ("p84", "p84"))}
        tw_lo, tw_n = [float(r["theta_w_lo"]) for r in rr], [int(r["n"]) for r in rr]
    wh_lo, wh, over = 1.25, {}, 0
    for T in (100, 500, 7000):
        rr = sorted((r for r in rows("width_hist") if int(r["time_ns"]) == T), key=lambda r: float(r["width_lo"]))
        wh[T] = [int(r["count"]) for r in rr if wh_lo - 1e-6 <= float(r["width_lo"]) < 3.5 - 1e-6]
        if T == 100:
            over = int(rr[-1]["count"])           # the last bin holds every width clipped above the range
    min_planes = summ["t100"]["min_window_muon_planes"]
    return SimpleNamespace(off=off, prof=prof, cont=cont, tw=tw, tw_lo=tw_lo, tw_n=tw_n, wh_lo=wh_lo, wh=wh,
                           wh_over=over, planes=summ["t100"]["muon_planes"], min_planes=min_planes,
                           width_median=summ["t100"]["width_median"], wmin=summ["window_strips_min"])

RED, BLUE = "#D7191C", "#2B5BA8"

def label(ax, x, y, lines, ha="left"):
    """ATLAS-style label: bold italic experiment name, then 'Simulation', then info lines."""
    if ha == "left":
        t = ax.text(x, y, "NA60+", transform=ax.transAxes, ha="left", va="top", fontsize=FS * 1.1, fontweight="bold", style="italic")
        ax.annotate("Simulation", xy=(1, 0), xycoords=t, xytext=(4, 0), textcoords="offset points", ha="left", va="bottom", fontsize=FS * 1.1)
    else:
        t = ax.text(x, y, "Simulation", transform=ax.transAxes, ha="right", va="top", fontsize=FS * 1.1)
        ax.annotate("NA60+", xy=(0, 0), xycoords=t, xytext=(-4, 0), textcoords="offset points", ha="right", va="bottom",
                    fontsize=FS * 1.1, fontweight="bold", style="italic")
    for i, l in enumerate(lines, 1):
        ax.text(x, y - i * 0.09, l, transform=ax.transAxes, ha=ha, va="top", fontsize=FS * 0.9)

def axes(ax, xl, yl):
    ax.set_xlabel(xl, loc="right"); ax.set_ylabel(yl, loc="top")

def panel_a(ax):
    o = np.array(d.off)[1:-1]
    ax.plot(o, np.array(d.prof[100])[1:-1], "o", color="k", label="0–100 ns")
    ax.plot(o, np.array(d.prof[7000])[1:-1], "s", mfc="none", mec=RED, ms=5.5, label="0–7000 ns (end of K2A window)")
    ax.plot(o, np.array(d.prof[100])[1:-1], "-", color="k", lw=0.6)
    ax.set_yscale("log"); ax.set_ylim(1e-3, 30); ax.set_xlim(-5.7, 5.7)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10))); ax.yaxis.set_minor_formatter(NullFormatter())
    axes(ax, "Strip offset from the track [strips]", "Mean fraction of plane charge")
    label(ax, 0.05, 0.95, [f"{d.wmin}-strip windows, {d.min_planes:,} planes"])
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.0))
    ax.text(0.95, 0.95, "(a)", transform=ax.transAxes, ha="right", va="top")

def panel_b(ax):
    n = 2 * np.arange(6) + 1
    mean, p01 = d.cont[100]
    ax.plot(n, mean, "o-", color="k", lw=0.8, label="Mean")
    ax.plot(n, p01, "s--", color=RED, mfc="none", ms=5.5, lw=0.8, label="Worst 1% of planes")
    ax.axhline(1, color="0.6", lw=0.6, ls=":")
    ax.set_xlim(0, 12); ax.set_ylim(0.2, 1.3); ax.set_xticks(n)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2)); ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes(ax, "Strips kept around the lead strip", "Fraction of plane charge")
    label(ax, 0.05, 0.95, [f"0–100 ns, {d.planes:,} planes"])
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.02))
    ax.annotate("5 strips: 0.91 (0.84)", (5, 0.907), (5.6, 0.62), fontsize=FS * 0.9,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="0.3"))
    ax.text(0.95, 0.95, "(b)", transform=ax.transAxes, ha="right", va="top")

def panel_c(ax):
    e = d.wh_lo + 0.05 * np.arange(46); c = 0.5 * (e[1:] + e[:-1])
    ax.stairs(d.wh[7000], e, color=RED, lw=1.0, label="0–7000 ns")
    h = np.array(d.wh[100], float); m = h > 0
    ax.errorbar(c[m], h[m], yerr=np.sqrt(h[m]), fmt="o", color="k", ms=3, elinewidth=0.7, label="0–100 ns")
    ax.set_yscale("log"); ax.set_ylim(0.5, 3e7); ax.set_xlim(1.25, 3.5)
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10))); ax.yaxis.set_minor_formatter(NullFormatter())
    axes(ax, "RMS cluster width [strips]", "Planes / 0.05 strips")
    label(ax, 0.95, 0.95, [f"{d.planes:,} planes; 100 ns median {d.width_median:.2f}", f"{d.wh_over} planes above 3.95 not shown"], ha="right")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.66))
    ax.text(0.05, 0.95, "(c)", transform=ax.transAxes, ha="left", va="top")

def panel_d(ax):
    x = np.array(d.tw_lo) + 2.5; t = d.tw[100]
    ax.fill_between(x, t["p16"], t["p84"], color="#F2D16B", lw=0, label="16–84% of planes")
    ax.plot(x, t["med"], "o-", color="k", lw=0.8, label="Median")
    ax.set_xlim(0, 45); ax.set_ylim(1.40, 1.90)
    ax.xaxis.set_minor_locator(AutoMinorLocator(5)); ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes(ax, r"$|\theta_w|$ [degrees]", "RMS cluster width [strips]")
    label(ax, 0.05, 0.95, [f"0–100 ns, {sum(d.tw_n):,} planes"])
    h, l = ax.get_legend_handles_labels()
    ax.legend(h[::-1], l[::-1], loc="upper left", bbox_to_anchor=(0.0, 0.74))
    ax.text(0.95, 0.95, "(d)", transform=ax.transAxes, ha="right", va="top")

PANELS = dict(a=panel_a, b=panel_b, c=panel_c, d=panel_d)
def main():
    global d, FS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dir"); ap.add_argument("--font-size", type=float, default=8.0)
    a = ap.parse_args()
    d = load(a.dir)
    out = Path(a.dir) / "atlas"
    out.mkdir()                                   # fails if it exists: earlier figures are never overwritten
    FS = a.font_size; style()
    fig, ax = plt.subplots(2, 2, figsize=(6.56, 4.92))
    for x, f in zip(ax.ravel(), PANELS.values()):
        f(x)
    fig.tight_layout(h_pad=0.8, w_pad=1.0)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"cluster_shape_atlas.{ext}", dpi=300)
    FS = 11.0; style()
    for k, f in PANELS.items():
        g, x = plt.subplots(figsize=(4.4, 3.6)); f(x); g.tight_layout()
        for ext in ("png", "pdf"):
            g.savefig(out / f"cluster_shape_{k}.{ext}", dpi=300)
        plt.close(g)
    print("wrote", out, "font:", FONT)


if __name__ == "__main__":
    main()
