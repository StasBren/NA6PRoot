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
    a = ap.parse_args()
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(10.5)
    D = pd.read_csv(Path(a.table).expanduser())
    X = D[(D["sample"] == a.sample) & D["complete"] & (D["theta_w_deg"].abs() < 10)].copy()
    neg = X.d_in_mm < 0
    X["d_f"] = np.where(neg, -X.d_in_mm, X.d_in_mm)
    X["tu_f"] = np.where(neg, -X.theta_u_deg, X.theta_u_deg)
    X["A_LR"] = np.where(neg, -X.A_LR, X.A_LR)
    out = fresh(a.out)
    colr = [S.COL["U"], "black", S.COL["V"]]
    what = "Geant4 muon crossings" if a.sample == "native" else "controlled muons"
    sel = f"{what}, complete, |θ$_w$| < 10°, folded to d$_{{in}}$ ≥ 0"

    def group(i, j):
        _, dlo, dhi = ROWS[i]
        _, tlo, thi = CLASSES[j]
        return X[(X.d_f >= dlo) & (X.d_f <= dhi) & (X.tu_f >= tlo) & (X.tu_f <= thi)]

    stats = []
    # ---- one grid per asymmetry
    for q, ql, lim in ASYM:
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
                    ax.set_title(CLASSES[j][0], fontsize=10, color=colr[j])
                if j == 0:
                    ax.set_ylabel(f"|d$_{{in}}$| {ROWS[i][0]} mm\nfraction per unit", fontsize=9)
                if i == 2:
                    ax.set_xlabel(ql, fontsize=9.5)
                stats.append(dict(quantity=q, d_rows=ROWS[i][0], theta_u_class=CLASSES[j][0].replace("θ$_u$", "theta_u"),
                                  n=int(len(v)), mean=float(v.mean()), sd=float(v.std(ddof=1)),
                                  mean_over_sd_all=float(v.mean() / allv.std(ddof=1)),
                                  sd_over_sd_all=float(v.std(ddof=1) / allv.std(ddof=1))))
        fig.tight_layout(rect=(0, 0, 1, 0.93))
        S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
        fig.text(0.99, 0.975, sel, ha="right", va="top", fontsize=8.5)
        fig.text(0.99, 0.952, f"grey: all {len(allv):,} selected crossings (unit area) · line: the group · dashed: group mean",
                 ha="right", va="top", fontsize=8.5)
        S.save(fig, str(out / f"{a.sample}_grid_{q}"))
        plt.close(fig)
    # ---- the four upper/lower asymmetries superimposed, each in units of its overall SD
    SUP = (("A0", "A$_0$", dict(color="0.65", fill=True, alpha=0.55, histtype="stepfilled")),
           ("A_aval", "A$_{aval}$", dict(color="black", lw=1.5, histtype="step")),
           ("A_UV_t100", "A$_{UV}$ 100 ns", dict(color=S.COL["V"], lw=1.5, histtype="step")),
           ("A_UV_t500", "A$_{UV}$ 500 ns", dict(color=S.COL["U"], lw=1.4, ls="--", histtype="step")))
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
                ax.set_title(CLASSES[j][0], fontsize=10, color=colr[j])
            if j == 0:
                ax.set_ylabel(f"|d$_{{in}}$| {ROWS[i][0]} mm\nfraction per unit", fontsize=9)
            if i == 2:
                ax.set_xlabel("A / SD of A over all selected crossings", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 0.84, 0.93))
    h, l = axs[0, 2].get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.845, 0.86), fontsize=8.5, frameon=False,
               title="each divided by its SD\nover all selected crossings", title_fontsize=8)
    S.label(axs[0, 0], 0.0, 1.3, [], step=0.07)
    fig.text(0.99, 0.975, sel, ha="right", va="top", fontsize=8.5)
    fig.text(0.99, 0.952, "panel text: mean ± SD in units of SD$_{all}$ · same crossings in every curve of a panel",
             ha="right", va="top", fontsize=8.5)
    S.save(fig, str(out / f"{a.sample}_grid_all_asymmetries_scaled"))
    plt.close(fig)
    pd.DataFrame(stats).to_csv(out / f"{a.sample}_grid_stats.csv", index=False, float_format="%.6g")
    (out / "grids.json").write_text(json.dumps(dict(table=str(a.table), sample=a.sample, n_selected=int(len(X)),
                                                    sd_all=sd_all), indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
