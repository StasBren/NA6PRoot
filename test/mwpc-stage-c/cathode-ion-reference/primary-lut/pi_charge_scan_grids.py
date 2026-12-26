#!/usr/bin/env python3
"""Supplement to pi_charge_scan.py: 3 x 3 grids (rows = entrance offset, columns = transverse-angle class), one
group per panel, for every asymmetry, plus one grid with the four upper/lower asymmetries superimposed.

  python3 pi_charge_scan_grids.py TABLE_DIR/crossings.csv --out NEW_DIR [--sample native]

Selection as pi_charge_scan_wide.py: complete traversals, |theta_w| < 10 deg, folded (d_in, theta_u) ->
(-d_in, -theta_u) so that d_in >= 0 (A_LR changes sign under the fold).  Rows |d_in| = 0-0.25, 0.5-1.0, 1.25-1.5 mm;
columns theta_u = -30..-10, -5..+5, +10..+30 deg.
Single grids: the group (coloured line, dashed = mean) over the distribution of ALL selected crossings (grey,
unit area), with N, mean and SD.
Superimposed grid: A0, A_aval, A_UV (100 ns) and A_UV (500 ns) on one axis.  They differ in size by a factor ~10, so
each is divided by its own SD over all selected crossings ("A / SD_all"); the grey reference then has unit spread
for every asymmetry, and the panels compare shapes and shifts in units of each stage's overall spread.
Charge spectra in the same layout (log scale; last bin = overflow): N0, Q_aval, the share of Q_aval on the nearest
wire, Q_U and Q_V at 100 and 500 ns; plus one grid with N0, Q_aval, Q_U and Q_V (100 ns) superimposed, each divided by
its median over all selected crossings, so that the shapes (peak, width, tail) of the four stages can be compared.
--gun: a crossing table of charge_scan_gun.py (ids cg_p..._d..._tu..._tw...): rows are the exact entry offsets
0, 0.75, 1.45 mm, columns theta_u = -20, 0, +20 deg, theta_w = 0 only, no folding (the mirror point is left out).
Reads the crossing table only (read-only); every output directory is new.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ROWS = (("0–0.25", 0.0, 0.25), ("0.5–1.0", 0.5, 1.0), ("1.25–1.5", 1.25, 1.5))
CLASSES = (("θ$_u$ −30° to −10°", -30.01, -10.0), ("θ$_u$ −5° to +5°", -5.0, 5.0), ("θ$_u$ +10° to +30°", 10.0, 30.01))
ASYM = (("A0", "A$_0$ (primary electrons, birth side)", 1.0),
        ("A_aval", "A$_{aval}$ (avalanche formation side)", 1.0),
        ("A_UV_t100", "A$_{UV}$, 0–100 ns", 0.12),
        ("A_UV_t500", "A$_{UV}$, 0–500 ns", 0.20),
        ("A_LR", "A$_{LR}$, geometric wire pair (left/right)", 1.0))


def fresh(p):
    p = Path(p).expanduser()
    if p.exists():
        sys.exit(f"refusing to overwrite existing {p}")
    p.mkdir(parents=True)
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sample", default="native")
    ap.add_argument("--gun", action="store_true", help="table from charge_scan_gun.py (fixed points)")
    ap.add_argument("--offsets", type=float, nargs=3, default=(0.0, 0.75, 1.45),
                    help="--gun: the three entry offsets d_in [mm] for the rows (default 0 0.75 1.45; fine design: e.g. 0 0.75 1.375)")
    ap.add_argument("--angle", type=int, default=20, help="--gun: |theta_u| [deg] of the outer columns (-angle, 0, +angle)")
    ap.add_argument("--window", choices=("100", "500", "both"), default="both",
                    help="cathode integration window(s) to show: 0-100 ns, 0-500 ns or both (default both, as before)")
    a = ap.parse_args()
    drop = {"100": "_t500", "500": "_t100"}.get(a.window)

    def keep(q):
        return drop is None or drop not in q
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(10.5)
    D = pd.read_csv(Path(a.table).expanduser())
    out = fresh(a.out)
    colr = [S.COL["U"], "black", S.COL["V"]]
    if a.gun:
        m = D.id.str.extract(r"^cg_p(?P<p>[0-9.]+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{2})_tw(?P<tw>[+-]\d{2})_\d{5}$")
        if m.isna().any().any():
            sys.exit("--gun: ids are not charge_scan_gun ids")
        D["d_set"], D["tu_set"], D["tw_set"] = m.d.astype(int) / 1000.0, m.tu.astype(int), m.tw.astype(int)
        X = D[D["complete"] & (D.tw_set == 0) & (D.d_set >= 0)].copy()
        p_lab = f"{float(m.p.iloc[0]):g} GeV/c"
        OFF, ANG = tuple(round(d, 3) for d in a.offsets), (-a.angle, 0, a.angle)
        X = X[X.d_set.round(3).isin(OFF) & X.tu_set.isin(ANG)].copy()
        if X.groupby(["d_set", "tu_set"]).ngroups != 9:
            sys.exit(f"--gun: the table does not hold all nine points d_in {OFF} x theta_u {ANG}")
        ROWL = [f"d$_{{in}}$ = {d:g} mm" for d in OFF]
        COLL = [f"θ$_u$ = {t:+d}°".replace("-", "−") if t else "θ$_u$ = 0°" for t in ANG]
        nper = int(X.groupby(["d_set", "tu_set"]).size().median())
        sel = f"particle gun, μ$^\\pm$ {p_lab}, θ$_w$ = 0, {nper:,} muons per point, no folding"
        ref = "all nine points"

        def group(i, j):
            return X[(X.d_set.round(3) == OFF[i]) & (X.tu_set == ANG[j])]
    else:
        X = D[(D["sample"] == a.sample) & D["complete"] & (D["theta_w_deg"].abs() < 10)].copy()
        neg = X.d_in_mm < 0
        X["d_f"] = np.where(neg, -X.d_in_mm, X.d_in_mm)
        X["tu_f"] = np.where(neg, -X.theta_u_deg, X.theta_u_deg)
        X["A_LR"] = np.where(neg, -X.A_LR, X.A_LR)
        ROWL = [f"|d$_{{in}}$| {r[0]} mm" for r in ROWS]
        COLL = [c[0] for c in CLASSES]
        what = "Geant4 muon crossings" if a.sample == "native" else "controlled muons"
        sel = f"{what}, complete, |θ$_w$| < 10°, folded to d$_{{in}}$ ≥ 0"
        ref = "all selected crossings"

        def group(i, j):
            _, dlo, dhi = ROWS[i]
            _, tlo, thi = CLASSES[j]
            return X[(X.d_f >= dlo) & (X.d_f <= dhi) & (X.tu_f >= tlo) & (X.tu_f <= thi)]
    X["f_mid"] = np.where(X.k_mid == X.k_L, X.Q_L_fC, X.Q_R_fC) / X.Q_aval_fC
    tag = ("gun_" + p_lab.split()[0] + ("" if (a.angle == 20 and tuple(a.offsets) == (0.0, 0.75, 1.45)) else f"_tu{a.angle}")) if a.gun else a.sample

    stats = []
    # ---- one grid per asymmetry
    for q, ql, lim in (t for t in ASYM if keep(t[0])):
        e = np.linspace(-lim, lim, 31 if lim < 1 else 26)
        allv = X[q].dropna().to_numpy(float)
        fig, axs = plt.subplots(3, 3, figsize=(12, 8.4), sharex=True, sharey=True)
        for i in range(3):
            for j in range(3):
                ax = axs[i, j]
                v = group(i, j)[q].dropna().to_numpy(float)
                ax.hist(np.clip(allv, -lim, lim - 1e-12), e, density=True, color="0.82")
                ax.hist(np.clip(v, -lim, lim - 1e-12), e, density=True, histtype="step", color=colr[j], lw=1.6)
                ax.axvline(v.mean(), color=colr[j], ls="--", lw=1)
                ax.axvline(0, color="0.55", lw=0.6)
                ax.text(0.03, 0.95, f"N = {len(v):,}\nmean {v.mean():+.3f}\nSD {v.std(ddof=1):.3f}",
                        transform=ax.transAxes, va="top", fontsize=8)
                if i == 0:
                    ax.set_title(COLL[j], fontsize=10, color=colr[j])
                if j == 0:
                    ax.set_ylabel(f"{ROWL[i]}\nfraction per unit", fontsize=9)
                if i == 2:
                    ax.set_xlabel(ql, fontsize=9.5)
                stats.append(dict(quantity=q, row=ROWL[i], column=COLL[j],
                                  n=int(len(v)), mean=float(v.mean()), sd=float(v.std(ddof=1)),
                                  mean_over_sd_all=float(v.mean() / allv.std(ddof=1)),
                                  sd_over_sd_all=float(v.std(ddof=1) / allv.std(ddof=1))))
        fig.tight_layout(rect=(0, 0, 1, 0.93))
        S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
        fig.text(0.99, 0.975, sel, ha="right", va="top", fontsize=8.5)
        fig.text(0.99, 0.952, f"grey: {ref} ({len(allv):,} crossings, unit area) · line: the group · dashed: group mean",
                 ha="right", va="top", fontsize=8.5)
        S.save(fig, str(out / f"{tag}_grid_{q}"))
        plt.close(fig)
    # ---- the upper/lower asymmetries superimposed, each in units of its overall SD
    SUP = (("A0", "A$_0$", dict(color="0.65", fill=True, alpha=0.55, histtype="stepfilled")),
           ("A_aval", "A$_{aval}$", dict(color="black", lw=1.5, histtype="step")),
           ("A_UV_t100", "A$_{UV}$ 100 ns", dict(color=S.COL["V"], lw=1.5, histtype="step")),
           ("A_UV_t500", "A$_{UV}$ 500 ns", dict(color=S.COL["U"], lw=1.4, ls="--", histtype="step")))
    SUP = tuple(t for t in SUP if keep(t[0]))
    sd_all = {q: float(X[q].std(ddof=1)) for q, _, _ in SUP}
    e = np.linspace(-3.5, 3.5, 29)
    fig, axs = plt.subplots(3, 3, figsize=(14, 8.6), sharex=True, sharey=True)
    for i in range(3):
        for j in range(3):
            ax = axs[i, j]
            G = group(i, j)
            lines = []
            for q, lab, kw in SUP:
                v = G[q].dropna().to_numpy(float) / sd_all[q]
                ax.hist(np.clip(v, -3.5, 3.5 - 1e-12), e, density=True,
                        label=f"{lab} / {sd_all[q]:.3f}" if (i, j) == (0, 2) else None, **kw)
                lines.append(f"{lab}: {v.mean():+.2f} ± {v.std(ddof=1):.2f}")
            ax.axvline(0, color="0.55", lw=0.6)
            ax.text(0.03, 0.95, f"N = {len(G):,}\n" + "\n".join(lines), transform=ax.transAxes, va="top", fontsize=7)
            if i == 0:
                ax.set_title(COLL[j], fontsize=10, color=colr[j])
            if j == 0:
                ax.set_ylabel(f"{ROWL[i]}\nfraction per unit", fontsize=9)
            if i == 2:
                ax.set_xlabel(f"A / SD of A over {ref}", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 0.84, 0.93))
    h, l = axs[0, 2].get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.845, 0.86), fontsize=8.5, frameon=False,
               title=f"each divided by its SD\nover {ref}", title_fontsize=8)
    S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
    fig.text(0.99, 0.975, sel, ha="right", va="top", fontsize=8.5)
    fig.text(0.99, 0.952, "panel text: mean ± SD in units of SD$_{all}$ · same crossings in every curve of a panel",
             ha="right", va="top", fontsize=8.5)
    S.save(fig, str(out / f"{tag}_grid_all_asymmetries_scaled"))
    plt.close(fig)
    # ---- charge spectra, one grid each (log scale, last bin = overflow)
    SPEC = (("N0", "primary electrons N$_0$", 250.0, S.COL["U"]),
            ("Q_aval_fC", "Q$_{aval}$ [fC]", 1500.0, None),
            ("f_mid", "share of Q$_{aval}$ on the wire nearest the track at v = 0", 1.0, None),
            ("Q_U_t100_fC", "Q$_U$, all stored strips, 0–100 ns [fC]", 200.0, None),
            ("Q_V_t100_fC", "Q$_V$, all stored strips, 0–100 ns [fC]", 200.0, None),
            ("Q_U_t500_fC", "Q$_U$, all stored strips, 0–500 ns [fC]", 350.0, None),
            ("Q_V_t500_fC", "Q$_V$, all stored strips, 0–500 ns [fC]", 350.0, None))
    for q, ql, hi, _ in (t for t in SPEC if keep(t[0])):
        e = np.linspace(0, hi, 41)
        allv = X[q].replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)
        fig, axs = plt.subplots(3, 3, figsize=(12, 8.4), sharex=True, sharey=True)
        for i in range(3):
            for j in range(3):
                ax = axs[i, j]
                v = group(i, j)[q].replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)
                ax.hist(np.clip(allv, 0, hi - 1e-9), e, density=True, color="0.82")
                ax.hist(np.clip(v, 0, hi - 1e-9), e, density=True, histtype="step", color=colr[j], lw=1.6)
                ax.axvline(np.median(v), color=colr[j], ls="--", lw=1)
                ax.set_yscale("log")
                p16, p50, p84 = np.percentile(v, [15.87, 50, 84.13])
                sk = (p84 + p16 - 2 * p50) / (p84 - p16) if p84 > p16 else float("nan")
                fmt = ".3f" if q == "f_mid" else ".3g"
                ovf = ""
                if q != "f_mid":
                    ax.axvspan(e[-2], e[-1], facecolor="none", edgecolor="0.45", hatch="////", lw=0, zorder=0)
                    ovf = f"\noverflow > {hi:g}: {100 * np.mean(v >= hi):.1f}%"
                ax.text(0.93 if q != "f_mid" else 0.03, 0.95,
                        f"N = {len(v):,}\nmedian {p50:{fmt}}\n16–84%: {p16:{fmt}}–{p84:{fmt}}\nrobust skew {sk:.2f}{ovf}",
                        transform=ax.transAxes, va="top", ha="right" if q != "f_mid" else "left", fontsize=8)
                if i == 0:
                    ax.set_title(COLL[j], fontsize=10, color=colr[j])
                if j == 0:
                    ax.set_ylabel(f"{ROWL[i]}\nfraction per unit", fontsize=9)
                if i == 2:
                    ax.set_xlabel(ql, fontsize=9.5)
                stats.append(dict(quantity=q, row=ROWL[i], column=COLL[j], n=int(len(v)), median=float(p50),
                                  p16=float(p16), p84=float(p84), robust_skew=float(sk), mean=float(v.mean()),
                                  median_over_median_all=float(p50 / np.median(allv))))
        fig.tight_layout(rect=(0, 0, 1, 0.93))
        S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
        fig.text(0.99, 0.975, sel, ha="right", va="top", fontsize=8.5)
        fig.text(0.99, 0.952, f"grey: {ref} ({len(allv):,} crossings, unit area) · line: the group · dashed: group median · "
                 "robust skew = (P84 + P16 − 2 P50)/(P84 − P16) · hatched last bin: every value above the axis (overflow)", ha="right", va="top", fontsize=8)
        S.save(fig, str(out / f"{tag}_grid_{q}"))
        plt.close(fig)
    # ---- four charge spectra superimposed, each divided by its median over the reference
    SUPS = (("N0", "N$_0$", dict(color="0.65", alpha=0.55, histtype="stepfilled")),
            ("Q_aval_fC", "Q$_{aval}$", dict(color="black", lw=1.5, histtype="step")),
            ("Q_U_t100_fC", "Q$_U$ 100 ns", dict(color=S.COL["V"], lw=1.5, histtype="step")),
            ("Q_V_t100_fC", "Q$_V$ 100 ns", dict(color=S.COL["U"], lw=1.4, ls="--", histtype="step")))
    if a.window == "500":
        SUPS = tuple((q.replace("_t100", "_t500"), lab.replace("100 ns", "500 ns"), kw) for q, lab, kw in SUPS)
    med_all = {q: float(X[q].median()) for q, _, _ in SUPS}
    e = np.linspace(0, 6, 49)
    fig, axs = plt.subplots(3, 3, figsize=(14, 8.6), sharex=True, sharey=True)
    for i in range(3):
        for j in range(3):
            ax = axs[i, j]
            G = group(i, j)
            lines = []
            for q, lab, kw in SUPS:
                v = G[q].dropna().to_numpy(float) / med_all[q]
                ax.hist(np.clip(v, 0, 6 - 1e-9), e, density=True,
                        label=f"{lab} / {med_all[q]:.3g}" if (i, j) == (0, 2) else None, **kw)
                p16, p50, p84 = np.percentile(v, [15.87, 50, 84.13])
                lines.append(f"{lab}: median {p50:.2f}, 84% {p84:.2f}")
            ax.set_yscale("log")
            ax.axvspan(e[-2], e[-1], facecolor="none", edgecolor="0.45", hatch="////", lw=0, zorder=0)
            ax.axvline(1, color="0.55", lw=0.6)
            ax.text(0.94, 0.95, f"N = {len(G):,}\n" + "\n".join(lines), transform=ax.transAxes, va="top", ha="right", fontsize=7)
            if i == 0:
                ax.set_title(COLL[j], fontsize=10, color=colr[j])
            if j == 0:
                ax.set_ylabel(f"{ROWL[i]}\nfraction per unit", fontsize=9)
            if i == 2:
                ax.set_xlabel(f"charge / its median over {ref}", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 0.84, 0.93))
    h, l = axs[0, 2].get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.845, 0.86), fontsize=8.5, frameon=False,
               title=f"each divided by its median\nover {ref}", title_fontsize=8)
    S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
    fig.text(0.99, 0.975, sel, ha="right", va="top", fontsize=8.5)
    fig.text(0.99, 0.952, "panel text: median and 84th percentile in units of the reference median · hatched last bin: overflow (> 6 × median)",
             ha="right", va="top", fontsize=8.5)
    S.save(fig, str(out / f"{tag}_grid_all_spectra_scaled"))
    plt.close(fig)
    # ---- event-by-event links at each of the nine points (gun only)
    if a.gun:
        for xc, yc, xl, yl, ylim, nm in (("A0", "A_aval", "A$_0$", "A$_{aval}$", (-1, 1), "corr_Aaval_vs_A0"),
                                         ("A_aval", "A_UV_t100", "A$_{aval}$", "A$_{UV}$, 0–100 ns", (-0.15, 0.15), "corr_AUV_vs_Aaval"),
                                         ("A0", "A_UV_t100", "A$_0$", "A$_{UV}$, 0–100 ns", (-0.15, 0.15), "corr_AUV_vs_A0")):
            if not keep(yc):
                continue
            fig, axs = plt.subplots(3, 3, figsize=(12, 9), sharex=True, sharey=True)
            for i in range(3):
                for j in range(3):
                    ax = axs[i, j]
                    G = group(i, j)
                    x, y = G[xc].to_numpy(float), G[yc].to_numpy(float)
                    ax.hist2d(x, y, bins=[np.linspace(-1, 1, 41), np.linspace(*ylim, 41)], cmap="viridis", cmin=1)
                    r, sl = np.corrcoef(x, y)[0, 1], np.polyfit(x, y, 1)[0]
                    ax.text(0.04, 0.95, f"r = {r:+.3f}\nslope {sl:+.3f}", transform=ax.transAxes, va="top", fontsize=8.5,
                            color="white", bbox=dict(fc="black", alpha=0.5, ec="none"))
                    stats.append(dict(quantity=f"{yc}_vs_{xc}", row=ROWL[i], column=COLL[j], n=int(len(G)), r=float(r), slope=float(sl)))
                    if i == 0:
                        ax.set_title(COLL[j], fontsize=10, color=colr[j])
                    if j == 0:
                        ax.set_ylabel(f"{ROWL[i]}\n{yl}", fontsize=9)
                    if i == 2:
                        ax.set_xlabel(xl)
            fig.tight_layout(rect=(0, 0, 1, 0.95))
            S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
            fig.text(0.99, 0.985, sel + " · one muon = one entry; r and slope per point", ha="right", va="top", fontsize=8.5)
            S.save(fig, str(out / f"{tag}_grid_{nm}"))
            plt.close(fig)
    pd.DataFrame(stats).to_csv(out / f"{tag}_grid_stats.csv", index=False, float_format="%.6g")
    (out / "grids.json").write_text(json.dumps(dict(table=str(a.table), sample=("gun " + p_lab) if a.gun else a.sample,
                                                    n_selected=int(len(X)), sd_all=sd_all, median_all=med_all), indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
