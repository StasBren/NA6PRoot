"""ATLAS/ROOT-like matplotlib style shared by the MWPC response-study figures.

Helvetica clone (TeX Gyre Heros) if installed, else Liberation Sans / Arial (same metrics); ticks inside on all four
sides with minor ticks; axis titles at the axis ends; bold-italic experiment label + "Simulation"; frameless legends.
U and V keep one colour each in every figure; integration times keep one marker fill each.
"""
import glob

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager as fm  # noqa: E402
from matplotlib.ticker import AutoMinorLocator  # noqa: E402

for _f in sorted(glob.glob("/usr/share/texmf/fonts/opentype/public/tex-gyre/texgyreheros-*.otf")
                 + glob.glob("/usr/share/texlive/texmf-dist/fonts/opentype/public/tex-gyre/texgyreheros-*.otf")):
    fm.fontManager.addfont(_f)
FONTS = ["TeX Gyre Heros", "Helvetica", "Nimbus Sans", "Liberation Sans", "Arial", "DejaVu Sans"]
FONT = next(f for f in FONTS if any(e.name == f for e in fm.fontManager.ttflist))

COL = {"U": "#2B5BA8", "V": "#D7191C", "k": "black", "grey": "0.45", "band": "#F2D16B", "green": "#1A9850",
       "purple": "#7B3294", "orange": "#E66101"}
FILL = {100: "full", 500: "none"}          # 100 ns filled markers, 500 ns open markers, everywhere
LS = {100: "-", 500: "--"}
FS = 11.0


def style(fs=11.0):
    global FS
    FS = fs
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": FONTS, "mathtext.fontset": "custom", "mathtext.rm": FONT,
        "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold", "font.size": fs, "axes.labelsize": fs,
        "xtick.labelsize": fs, "ytick.labelsize": fs, "legend.fontsize": fs * 0.85, "axes.linewidth": 0.9,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True, "xtick.major.size": 7, "ytick.major.size": 7,
        "xtick.minor.size": 3.5, "ytick.minor.size": 3.5, "legend.frameon": False, "legend.handlelength": 1.6,
        "lines.markersize": 5, "errorbar.capsize": 0, "axes.labelpad": 3, "figure.facecolor": "white",
        "savefig.facecolor": "white", "pdf.fonttype": 42})


def label(ax, x, y, lines, ha="left", step=0.075):
    """'NA60+ Simulation' plus info lines, in axes coordinates."""
    big = FS * 1.1
    if ha == "left":
        t = ax.text(x, y, "NA60+", transform=ax.transAxes, ha="left", va="top", fontsize=big, fontweight="bold",
                    style="italic")
        ax.annotate("Simulation", xy=(1, 0), xycoords=t, xytext=(4, 0), textcoords="offset points", ha="left",
                    va="bottom", fontsize=big)
    else:
        t = ax.text(x, y, "Simulation", transform=ax.transAxes, ha="right", va="top", fontsize=big)
        ax.annotate("NA60+", xy=(0, 0), xycoords=t, xytext=(-4, 0), textcoords="offset points", ha="right",
                    va="bottom", fontsize=big, fontweight="bold", style="italic")
    for i, s in enumerate(lines, 1):
        ax.text(x, y - i * step, s, transform=ax.transAxes, ha=ha, va="top", fontsize=FS * 0.85)


def axes(ax, xl, yl, minor=True):
    ax.set_xlabel(xl, loc="right")
    ax.set_ylabel(yl, loc="top")
    if minor:
        if ax.get_xscale() == "linear":
            ax.xaxis.set_minor_locator(AutoMinorLocator())
        if ax.get_yscale() == "linear":
            ax.yaxis.set_minor_locator(AutoMinorLocator())


def tag(ax, s, x=None, y=None):
    """panel letter above the frame, top left: never on the data."""
    ax.text(0.0, 1.015, s, transform=ax.transAxes, ha="left", va="bottom", fontsize=FS, fontweight="bold")


def save(fig, path_stem):
    """PDF (vector) and 300 dpi PNG."""
    fig.savefig(f"{path_stem}.pdf")
    fig.savefig(f"{path_stem}.png", dpi=300)
    plt.close(fig)
