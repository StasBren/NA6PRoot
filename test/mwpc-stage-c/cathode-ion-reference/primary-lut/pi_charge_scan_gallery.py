#!/usr/bin/env python3
"""Alternative presentations of the particle-gun charge scan (charge_scan_gun.py), to choose figures for the talk.

  python3 pi_charge_scan_gallery.py P10_TABLE/crossings.csv [--p4 P4_TABLE/crossings.csv] --out NEW_DIR

Fixed points: d_in = 0, 0.75, 1.45 mm x theta_u = -20, 0, +20 deg at theta_w = 0 (2,000 muons each, no folding);
the mirror point (d_in = -0.75 mm, theta_u = +20) is used only in the mirror check.  Each variant is one PNG
(Vxx_name.png).  Inputs are read-only; the output directory must be new.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
DS = (0.0, 0.75, 1.45)
TUS = (-20, 0, 20)
IDRE = r"^cg_p(?P<p>[0-9.]+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{2})_tw(?P<tw>[+-]\d{2})_\d{5}$"
SPEC = (("N0", "N$_0$ (primary electrons)"), ("Q_aval_fC", "Q$_{aval}$ [fC]"),
        ("Q_U_t100_fC", "Q$_U$, 0–100 ns [fC]"), ("Q_V_t100_fC", "Q$_V$, 0–100 ns [fC]"))
ASYM = (("A0", "A$_0$ (primary)"), ("A_aval", "A$_{aval}$ (avalanche)"),
        ("A_UV_t100", "A$_{UV}$, 0–100 ns"), ("A_UV_t500", "A$_{UV}$, 0–500 ns"))


def load(path):
    D = pd.read_csv(Path(path).expanduser())
    m = D.id.str.extract(IDRE)
    if m.isna().any().any():
        sys.exit(f"{path}: not a charge_scan_gun table")
    D["d_set"], D["tu_set"], D["tw_set"] = m.d.astype(int) / 1000.0, m.tu.astype(int), m.tw.astype(int)
    D["p_set"] = m.p.astype(float)
    D["f_mid"] = np.where(D.k_mid == D.k_L, D.Q_L_fC, D.Q_R_fC) / D.Q_aval_fC
    return D[D.complete]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("p10")
    ap.add_argument("--p4")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import atlas_style as S
    import matplotlib
    import matplotlib.ticker
    import matplotlib.pyplot as plt
    from scipy.stats import ks_2samp
    S.style(10.5)
    out = Path(a.out).expanduser()
    if out.exists():
        sys.exit(f"refusing to overwrite existing {out}")
    out.mkdir(parents=True)
    D = load(a.p10)
    P4 = load(a.p4) if a.p4 else None
    X = D[(D.tw_set == 0) & (D.d_set >= 0)]
    COL = {-20: S.COL["U"], 0: "black", 20: S.COL["V"]}
    MK = {0.0: "o", 0.75: "s", 1.45: "^"}
    TUL = {-20: "θ$_u$ = −20°", 0: "θ$_u$ = 0°", 20: "θ$_u$ = +20°"}
    SEL = "particle gun, μ$^\\pm$ 10 GeV/c, θ$_w$ = 0, 2,000 muons per point"
    info = {}

    def g(d, tu, T=X):
        return T[(T.d_set == d) & (T.tu_set == tu)]

    def head(fig, text=SEL, y=0.985):
        fig.text(0.99, y, text, ha="right", va="top", fontsize=8.5)

    def save(fig, name, note):
        fig.savefig(out / f"{name}.png", dpi=170)
        plt.close(fig)
        info[name] = note

    xpos = {(d, tu): i * 4 + j for i, d in enumerate(DS) for j, tu in enumerate(TUS)}

    def ladder_axes(ax):
        ax.set_xticks([1, 5, 9])
        ax.set_xticklabels([f"d$_{{in}}$ = {d:.2f} mm" for d in DS])
        for x in (3, 7):
            ax.axvline(x, color="0.85", lw=0.8)
        ax.set_xlim(-0.8, 10.8)

    # ---------------------------------------------------------------- V03 spectra as cumulative distributions
    fig, axs = plt.subplots(3, 4, figsize=(15, 9), sharex="col", sharey=True)
    for i, d in enumerate(DS):
        for k, (q, ql) in enumerate(SPEC):
            ax = axs[i, k]
            for tu in TUS:
                v = np.sort(g(d, tu)[q].to_numpy(float))
                ax.plot(v, np.arange(1, len(v) + 1) / len(v), color=COL[tu], lw=1.5, label=TUL[tu])
            ax.set_xscale("log")
            ax.axhline(0.5, color="0.7", lw=0.6, ls=":")
            S.axes(ax, ql if i == 2 else "", f"d$_{{in}}$ = {d:.2f} mm\nfraction below" if k == 0 else "")
    axs[0, 0].legend(loc="upper left", fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.96)); head(fig); S.label(axs[0, 0], 0.0, 1.12, [], step=0.07)
    save(fig, "V03_spectra_cumulative", "Spectra as cumulative distributions (rows: entry offset; columns: stage). "
         "Curves that lie on top of each other have the same distribution; a horizontal gap is a shift of the charge scale.")

    # ---------------------------------------------------------------- V04 spectra quantile ladder
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.6))
    for ax, (q, ql) in zip(axs, SPEC):
        allmed = X[q].median()
        ax.axhline(allmed, color="0.75", lw=0.8)
        for d in DS:
            for tu in TUS:
                v = g(d, tu)[q].to_numpy(float)
                p = np.percentile(v, [2.28, 15.87, 50, 84.13, 97.72])
                x = xpos[(d, tu)]
                ax.plot([x, x], [p[0], p[4]], color=COL[tu], lw=0.9)
                ax.plot([x, x], [p[1], p[3]], color=COL[tu], lw=4, solid_capstyle="butt")
                ax.plot([x], [p[2]], MK[d], color="white", mec=COL[tu], ms=6, zorder=5)
        ax.set_yscale("log")
        ladder_axes(ax)
        S.axes(ax, "", ql)
    for tu in TUS:
        axs[0].plot([], [], color=COL[tu], lw=4, label=TUL[tu])
    axs[0].legend(loc="upper left", fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.9)); head(fig, SEL + " · marker: median · thick: 16–84% · thin: 2.3–97.7% · grey line: median of all points")
    S.label(axs[0], 0.0, 1.12, [], step=0.07)
    save(fig, "V04_spectra_quantile_ladder", "Spectra summarised by quantiles: one bar per point, grouped by entry offset and coloured by angle. "
         "The thin bar reaches into the Landau tail.")

    # ---------------------------------------------------------------- V05 spectra median matrices
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.2))
    for ax, (q, ql) in zip(axs, SPEC):
        allmed = X[q].median()
        Mx = np.array([[g(d, tu)[q].median() / allmed - 1 for tu in TUS] for d in DS]) * 100
        im = ax.imshow(Mx, cmap="RdBu_r", vmin=-20, vmax=20)
        for i in range(3):
            for j in range(3):
                med = g(DS[i], TUS[j])[q].median()
                ax.text(j, i, f"{med:.3g}\n{Mx[i, j]:+.0f}%", ha="center", va="center", fontsize=9)
        ax.set_xticks(range(3)); ax.set_xticklabels(["−20°", "0°", "+20°"])
        ax.set_yticks(range(3)); ax.set_yticklabels([f"{d:.2f} mm" for d in DS] if q == "N0" else [])
        ax.set_xlabel("θ$_u$"); ax.set_title(f"median {ql}", fontsize=10)
        ax.minorticks_off()
    axs[0].set_ylabel("d$_{in}$")
    cb = fig.colorbar(im, ax=axs, fraction=0.015, pad=0.01); cb.set_label("median vs all points [%]")
    head(fig, SEL + " · cell text: median and its difference from the median of all nine points")
    save(fig, "V05_spectra_median_matrix", "Medians as a 3×3 table per stage, coloured by the deviation from the median of all points.")

    # ---------------------------------------------------------------- V08 asymmetry profiles at the gun points
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.4))
    for ax, (q, ql) in zip(axs, ASYM):
        for tu, off in zip(TUS, (-0.03, 0, 0.03)):
            mu = np.array([g(d, tu)[q].mean() for d in DS]); sd = np.array([g(d, tu)[q].std() for d in DS])
            n = np.array([len(g(d, tu)) for d in DS])
            x = np.array(DS) + off
            ax.fill_between(x, mu - sd, mu + sd, color=COL[tu], alpha=0.10, lw=0)
            ax.errorbar(x, mu, yerr=sd / np.sqrt(n), fmt="o-", color=COL[tu], ms=5, lw=1.3, label=TUL[tu])
        ax.axhline(0, color="0.6", lw=0.8)
        ax.set_xticks(DS)
        S.axes(ax, "d$_{in}$ [mm]", f"mean {ql}")
    axs[0].legend(loc="lower left", fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.9)); head(fig, SEL + " · points: mean ± standard error · band: ± SD")
    S.label(axs[0], 0.0, 1.12, [], step=0.07)
    save(fig, "V08_asymmetry_profiles", "Mean asymmetry against entry offset for the three angles (band = spread from muon to muon).")

    # ---------------------------------------------------------------- V09 asymmetry mean / SD matrices
    fig, axs = plt.subplots(2, 4, figsize=(15, 7.4))
    for k, (q, ql) in enumerate(ASYM):
        sdall = X[q].std()
        Mm = np.array([[g(d, tu)[q].mean() for tu in TUS] for d in DS])
        Ms = np.array([[g(d, tu)[q].std() for tu in TUS] for d in DS])
        for r, (Mx, cmap, vmin, vmax, lab) in enumerate(((Mm / sdall, "RdBu_r", -1, 1, "mean"),
                                                       (Ms / sdall, "Greens", 0, 1.4, "SD"))):
            ax = axs[r, k]
            im = ax.imshow(Mx, cmap=cmap, vmin=vmin, vmax=vmax)
            raw = Mm if r == 0 else Ms
            for i in range(3):
                for j in range(3):
                    dark = abs(Mx[i, j]) > 0.6 if r == 0 else Mx[i, j] > 0.9
                    ax.text(j, i, f"{raw[i, j]:+.3f}" if r == 0 else f"{raw[i, j]:.3f}", ha="center", va="center", fontsize=9,
                            color="white" if dark else "black")
            ax.set_xticks(range(3)); ax.set_xticklabels(["−20°", "0°", "+20°"])
            ax.set_yticks(range(3)); ax.set_yticklabels([f"{d:.2f} mm" for d in DS] if k == 0 else [])
            ax.minorticks_off()
            ax.set_title(f"{lab} of {ql}", fontsize=10)
            if r == 1:
                ax.set_xlabel("θ$_u$")
            if k == 0:
                ax.set_ylabel("d$_{in}$")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    head(fig, SEL + " · colour: value / SD of all points (mean: red = U side, blue = V side) · text: raw value")
    save(fig, "V09_asymmetry_matrices", "Mean (top) and spread (bottom) of each asymmetry as 3×3 tables; colours are in units of each stage's overall spread, "
         "so the four columns can be compared directly.")

    # ---------------------------------------------------------------- V10 asymmetry quantile ladder
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.6))
    for ax, (q, ql) in zip(axs, ASYM):
        for d in DS:
            for tu in TUS:
                v = g(d, tu)[q].to_numpy(float)
                p = np.percentile(v, [2.28, 15.87, 50, 84.13, 97.72])
                x = xpos[(d, tu)]
                ax.plot([x, x], [p[0], p[4]], color=COL[tu], lw=0.9)
                ax.plot([x, x], [p[1], p[3]], color=COL[tu], lw=4, solid_capstyle="butt")
                ax.plot([x], [v.mean()], MK[d], color="white", mec=COL[tu], ms=6, zorder=5)
        ax.axhline(0, color="0.6", lw=0.8)
        ladder_axes(ax)
        S.axes(ax, "", ql)
    for tu in TUS:
        axs[0].plot([], [], color=COL[tu], lw=4, label=TUL[tu])
    axs[0].legend(loc="lower left", fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.9)); head(fig, SEL + " · marker: mean · thick: 16–84% · thin: 2.3–97.7%")
    S.label(axs[0], 0.0, 1.12, [], step=0.07)
    save(fig, "V10_asymmetry_quantile_ladder", "Asymmetries summarised by quantiles, same layout as the spectrum ladder (V04).")

    # ---------------------------------------------------------------- V11 pooled correlations
    pairs = (("A0", "A_aval", "A$_0$", "A$_{aval}$", (-1, 1)), ("A_aval", "A_UV_t100", "A$_{aval}$", "A$_{UV}$, 0–100 ns", (-0.15, 0.15)),
             ("A0", "A_UV_t100", "A$_0$", "A$_{UV}$, 0–100 ns", (-0.15, 0.15)))
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
    for ax, (xc, yc, xl, yl, ylim) in zip(axs, pairs):
        x, y = X[xc].to_numpy(float), X[yc].to_numpy(float)
        ax.hist2d(x, y, bins=[np.linspace(-1, 1, 61), np.linspace(*ylim, 61)], cmap="viridis", cmin=1,
                  norm=matplotlib.colors.LogNorm())
        e = np.linspace(-1, 1, 21); c = 0.5 * (e[1:] + e[:-1])
        mb = [y[(x >= e[i]) & (x < e[i + 1])] for i in range(20)]
        ax.errorbar(c, [v.mean() if len(v) > 20 else np.nan for v in mb], yerr=[v.std() if len(v) > 20 else np.nan for v in mb],
                    fmt="o", color="white", mec="black", ms=4, ecolor="black", lw=0.9)
        r = np.corrcoef(x, y)[0, 1]; sl = np.polyfit(x, y, 1)[0]
        ax.text(0.03, 0.95, f"N = {len(x):,}\nr = {r:+.3f}\nslope {sl:+.3f}", transform=ax.transAxes, va="top", fontsize=8.5,
                color="white", bbox=dict(fc="black", alpha=0.5, ec="none"))
        S.axes(ax, xl, yl)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); head(fig, SEL + " · all nine points pooled · points: mean ± SD in bins")
    S.label(axs[0], 0.0, 1.1, [], step=0.07)
    save(fig, "V11_correlations_pooled", "Event-by-event links, all nine points pooled: avalanche vs primary, cathodes vs avalanche, cathodes vs primary.")

    # ---------------------------------------------------------------- V12 correlation per point (3x3)
    for xc, yc, xl, yl, ylim, nm in (("A_aval", "A_UV_t100", "A$_{aval}$", "A$_{UV}$, 0–100 ns", (-0.15, 0.15), "V12a_corr_grid_AUV_vs_Aaval"),
                                     ("A0", "A_aval", "A$_0$", "A$_{aval}$", (-1, 1), "V12b_corr_grid_Aaval_vs_A0"),
                                     ("A_aval", "A_UV_t500", "A$_{aval}$", "A$_{UV}$, 0–500 ns", (-0.2, 0.2), "V12c_corr_grid_AUV500_vs_Aaval"),
                                     ("A0", "A_UV_t100", "A$_0$", "A$_{UV}$, 0–100 ns", (-0.15, 0.15), "V12d_corr_grid_AUV_vs_A0"),
                                     ("A0", "A_UV_t500", "A$_0$", "A$_{UV}$, 0–500 ns", (-0.2, 0.2), "V12e_corr_grid_AUV500_vs_A0")):
        fig, axs = plt.subplots(3, 3, figsize=(12, 9), sharex=True, sharey=True)
        for i, d in enumerate(DS):
            for j, tu in enumerate(TUS):
                ax = axs[i, j]; G_ = g(d, tu)
                x, y = G_[xc].to_numpy(float), G_[yc].to_numpy(float)
                ax.hist2d(x, y, bins=[np.linspace(-1, 1, 41), np.linspace(*ylim, 41)], cmap="viridis", cmin=1)
                r = np.corrcoef(x, y)[0, 1]; sl = np.polyfit(x, y, 1)[0]
                ax.text(0.04, 0.95, f"r = {r:+.3f}\nslope {sl:+.3f}", transform=ax.transAxes, va="top", fontsize=8.5,
                        color="white", bbox=dict(fc="black", alpha=0.5, ec="none"))
                if i == 0: ax.set_title(TUL[tu], fontsize=10, color=COL[tu])
                if j == 0: ax.set_ylabel(f"d$_{{in}}$ = {d:.2f} mm\n{yl}", fontsize=9)
                if i == 2: ax.set_xlabel(xl)
        fig.tight_layout(rect=(0, 0, 1, 0.95)); head(fig)
        S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
        save(fig, nm, f"{yl} against {xl} at each of the nine points, with r and slope per point.")

    # ---------------------------------------------------------------- V13 correlation matrices
    links = (("A0", "A_aval", "A$_{aval}$ vs A$_0$"), ("A_aval", "A_UV_t100", "A$_{UV}$ vs A$_{aval}$"),
             ("A0", "A_UV_t100", "A$_{UV}$ vs A$_0$"))
    fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.4))
    for ax, (xc, yc, lab) in zip(axs, links):
        Mx = np.array([[np.corrcoef(g(d, tu)[xc], g(d, tu)[yc])[0, 1] for tu in TUS] for d in DS])
        im = ax.imshow(Mx, cmap="viridis", vmin=0.5, vmax=1.0)
        for i in range(3):
            for j in range(3):
                ax.text(j, i, f"{Mx[i, j]:.3f}", ha="center", va="center", fontsize=10, color="white" if Mx[i, j] < 0.8 else "black")
        ax.set_xticks(range(3)); ax.set_xticklabels(["−20°", "0°", "+20°"]); ax.set_xlabel("θ$_u$")
        ax.set_yticks(range(3)); ax.set_yticklabels([f"{d:.2f} mm" for d in DS] if xc == "A0" and yc == "A_aval" else []); ax.minorticks_off()
        ax.set_title(f"Pearson r: {lab}", fontsize=10)
    axs[0].set_ylabel("d$_{in}$")
    fig.colorbar(im, ax=axs, fraction=0.02, pad=0.01).set_label("r")
    head(fig, SEL + " · A$_{UV}$ at 0–100 ns")
    save(fig, "V13_correlation_matrices", "Correlation coefficients of the three links at each point, as 3×3 tables.")

    # ---------------------------------------------------------------- V14 transfer of the means
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.8))
    for ax, (xc, yc, xl, yl) in zip(axs, (("A0", "A_aval", "mean A$_0$", "mean A$_{aval}$"),
                                         ("A_aval", "A_UV_t100", "mean A$_{aval}$", "mean A$_{UV}$, 0–100 ns"))):
        for d in DS:
            for tu in TUS:
                G_ = g(d, tu)
                ax.errorbar(G_[xc].mean(), G_[yc].mean(), xerr=G_[xc].std() / np.sqrt(len(G_)), yerr=G_[yc].std() / np.sqrt(len(G_)),
                            fmt=MK[d], color=COL[tu], ms=7, mfc="white" if tu == 0 else COL[tu])
        ax.axhline(0, color="0.7", lw=0.7); ax.axvline(0, color="0.7", lw=0.7)
        S.axes(ax, xl, yl)
    for d in DS:
        axs[1].plot([], [], MK[d], color="0.3", ms=7, label=f"d$_{{in}}$ = {d:.2f} mm")
    for tu in TUS:
        axs[1].plot([], [], "s", color=COL[tu], ms=7, label=TUL[tu])
    axs[1].legend(loc="upper left", fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.92)); head(fig, SEL + " · one marker per point, error bars: standard error")
    S.label(axs[0], 0.0, 1.1, [], step=0.07)
    save(fig, "V14_transfer_of_means", "Where the average imbalance is created: the mean avalanche asymmetry against the mean primary asymmetry "
         "(left, all A$_0$ ≈ 0) and the mean cathode asymmetry against the mean avalanche asymmetry (right, a straight line).")

    # ---------------------------------------------------------------- V15/V16 momentum comparison
    if P4 is not None:
        Y = P4[(P4.tw_set == 0) & (P4.d_set >= 0)]
        fig, axs = plt.subplots(2, 4, figsize=(15, 7.6))
        for k, (q, ql) in enumerate(SPEC):
            ax = axs[0, k]
            hi = np.percentile(X[q], 99.5); e = np.geomspace(max(1, np.percentile(X[q], 0.2)), hi, 41)
            for T, col, ls, lab in ((X, "black", "-", "10 GeV/c"), (Y, S.COL["V"], "--", "4 GeV/c")):
                v = T[q].to_numpy(float)
                ax.hist(v, e, density=True, histtype="step", color=col, ls=ls, lw=1.5,
                        label=f"{lab}: median {np.median(v):.3g}")
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            S.axes(ax, ql, "fraction per unit" if k == 0 else ""); ax.legend(loc="lower left", fontsize=8, frameon=False)
        for k, (q, ql) in enumerate(ASYM):
            ax = axs[1, k]
            lim = 1 if q in ("A0", "A_aval") else 0.15
            e = np.linspace(-lim, lim, 41)
            for T, col, ls, lab in ((X, "black", "-", "10 GeV/c"), (Y, S.COL["V"], "--", "4 GeV/c")):
                v = T[q].to_numpy(float)
                ax.hist(v, e, density=True, histtype="step", color=col, ls=ls, lw=1.5, label=f"{lab}: SD {v.std():.3f}")
            S.axes(ax, ql, "fraction per unit" if k == 0 else ""); ax.legend(loc="upper right", fontsize=8, frameon=False)
            ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
        fig.tight_layout(rect=(0, 0, 1, 0.95)); head(fig, "particle gun, θ$_w$ = 0, nine points pooled (17,999 muons per momentum)")
        S.label(axs[0, 0], 0.0, 1.12, [], step=0.07)
        save(fig, "V15_momentum_pooled", "10 against 4 GeV/c, nine points pooled: charge spectra (top, log–log) and asymmetries (bottom).")
        fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
        for k, (q, ql) in enumerate(SPEC):
            r_ = [g(d, tu, Y)[q].median() / g(d, tu)[q].median() for d in DS for tu in TUS]
            axs[0].plot(np.arange(9) + 0.12 * (k - 1.5), r_, "os^D"[k], ms=6, label=ql, color=("0.4", "black", S.COL["V"], S.COL["U"])[k])
        axs[0].axhline(1, color="0.6", lw=0.8)
        for k, (q, ql) in enumerate(ASYM):
            r_ = [g(d, tu, Y)[q].std() / g(d, tu)[q].std() for d in DS for tu in TUS]
            axs[1].plot(np.arange(9) + 0.12 * (k - 1.5), r_, "os^D"[k], ms=6, label=ql, color=("0.4", "black", S.COL["V"], S.COL["U"])[k])
        axs[1].axhline(1, color="0.6", lw=0.8)
        labs = [f"{d:.2f}\n{tu:+d}°".replace("-", "−") for d in DS for tu in TUS]
        for ax, yl in zip(axs, ("median at 4 GeV/c / median at 10 GeV/c", "SD at 4 GeV/c / SD at 10 GeV/c")):
            ax.set_xticks(range(9)); ax.set_xticklabels(labs, fontsize=8)
            S.axes(ax, "point: d$_{in}$ [mm] / θ$_u$", yl); ax.legend(loc="lower left", fontsize=7.5, frameon=False, ncol=2)
            ax.set_ylim(0.8, 1.15)
        fig.tight_layout(rect=(0, 0, 1, 0.92)); head(fig, "particle gun, θ$_w$ = 0, 2,000 muons per point and momentum")
        S.label(axs[0], 0.0, 1.1, [], step=0.07)
        save(fig, "V16_momentum_per_point", "Per point: the ratio of the medians (left) and of the asymmetry spreads (right), 4 over 10 GeV/c.")

    # ---------------------------------------------------------------- V17 mirror check
    mA = D[(D.d_set == -0.75) & (D.tu_set == 20) & (D.tw_set == 0)]
    mB = D[(D.d_set == 0.75) & (D.tu_set == -20) & (D.tw_set == 0)]
    if len(mA) and len(mB):
        fig, axs = plt.subplots(1, 4, figsize=(15, 4.3))
        for ax, (q, ql, e) in zip(axs, (("N0", "N$_0$", np.geomspace(8, 400, 31)), ("A0", "A$_0$", np.linspace(-1, 1, 31)),
                                         ("A_aval", "A$_{aval}$", np.linspace(-1, 1, 31)), ("A_UV_t100", "A$_{UV}$, 0–100 ns", np.linspace(-0.12, 0.12, 31)))):
            ax.hist(mB[q], e, density=True, color="0.8", label="d$_{in}$ = +0.75 mm, θ$_u$ = −20°")
            ax.hist(mA[q], e, density=True, histtype="step", color=S.COL["V"], lw=1.6, label="d$_{in}$ = −0.75 mm, θ$_u$ = +20°")
            p = ks_2samp(mA[q], mB[q]).pvalue
            ax.text(0.03, 0.95, f"KS p = {p:.2f}", transform=ax.transAxes, va="top", fontsize=9)
            if q == "N0":
                ax.set_xscale("log")
            S.axes(ax, ql, "fraction per unit" if q == "N0" else "")
            ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
        axs[-1].legend(loc="upper right", fontsize=7.5, frameon=False)
        fig.tight_layout(rect=(0, 0, 1, 0.9)); head(fig, "particle gun, μ$^\\pm$ 10 GeV/c, 2,000 muons each: a configuration and its mirror image in u")
        S.label(axs[0], 0.0, 1.12, [], step=0.07)
        save(fig, "V17_mirror_check", "Mirror check: a track and its mirror image across the wire give the same distributions (Kolmogorov–Smirnov p-values).")
    (out / "gallery.json").write_text(json.dumps(info, indent=1, ensure_ascii=False))
    print(f"wrote {out} ({len(info)} figures)")


if __name__ == "__main__":
    main()
