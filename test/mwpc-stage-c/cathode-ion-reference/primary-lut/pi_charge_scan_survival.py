#!/usr/bin/env python3
"""Supplement to pi_charge_scan.py: how much of the primary upper/lower imbalance survives, as a function of the
number of primary electrons, plus the direct A_UV versus A0 link.

Reads the crossing table written by `pi_charge_scan.py table` (read-only) and writes one figure and one JSON file
into a NEW directory (refuses to overwrite).

  python3 pi_charge_scan_survival.py TABLE_DIR/crossings.csv --out NEW_DIR [--sample native]

Selection (same as the correlation figure of pi_charge_scan.py): complete traversals, |theta_w| < 45 deg.
Panel (a): SD of A0 in bins of N0, with the value expected if the N0 electrons were placed independently with equal
probability above and below the plane, sqrt(<1/N0>) (binomial).  A larger observed SD means correlated electrons
(clusters) dominate the imbalance.  Panel (b): Pearson r of A_aval vs A0, A_UV vs A0 and A_UV vs A_aval in the same
bins.  Panel (c): A_UV (0-100 ns) against A0 for all selected crossings, with the profile mean +- SD.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
EDGES = [0, 20, 25, 30, 35, 40, 50, 60, 80, 120, 10**9]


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
    import matplotlib
    import matplotlib.ticker
    import matplotlib.pyplot as plt
    S.style(10.5)
    D = pd.read_csv(Path(a.table).expanduser())
    X = D[(D["sample"] == a.sample) & D["complete"] & (D["theta_w_deg"].abs() < 45)].reset_index(drop=True)
    out = fresh(a.out)
    rows = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = X[(X.N0 >= lo) & (X.N0 < hi)]
        n = len(m)
        if n < 50:
            continue
        sd = float(m.A0.std(ddof=1))
        rows.append(dict(N0_lo=lo, N0_hi=hi, n=n, N0_median=float(m.N0.median()), sd_A0=sd,
                         sd_A0_err=sd / np.sqrt(2 * (n - 1)), sd_binomial=float(np.sqrt(np.mean(1.0 / m.N0))),
                         r_aval_A0=float(np.corrcoef(m.A0, m.A_aval)[0, 1]),
                         r_UV100_A0=float(np.corrcoef(m.A0, m.A_UV_t100)[0, 1]),
                         r_UV100_aval=float(np.corrcoef(m.A_aval, m.A_UV_t100)[0, 1])))
    T = pd.DataFrame(rows)
    x = T.N0_median.to_numpy()
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.6))
    ax = axs[0]
    ax.errorbar(x, T.sd_A0, yerr=T.sd_A0_err, fmt="o-", color="black", ms=4, label="simulation")
    ax.plot(x, T.sd_binomial, "s--", color=S.COL["U"], ms=4, mfc="white", label=r"independent electrons, $\sqrt{\langle 1/N_0 \rangle}$")
    ax.set_xscale("log")
    ax.set_ylim(0, 0.8)
    S.axes(ax, "median N$_0$ in the bin (primary electrons)", "SD of A$_0$")
    ax.legend(loc="upper left", fontsize=8.5, frameon=False, bbox_to_anchor=(0.0, 0.88))
    ax = axs[1]
    ax.plot(x, T.r_aval_A0, "o-", color="black", ms=4, label="A$_{aval}$ vs A$_0$")
    ax.plot(x, T.r_UV100_A0, "s-", color=S.COL["V"], ms=4, label="A$_{UV}$ (0–100 ns) vs A$_0$")
    ax.plot(x, T.r_UV100_aval, "^-", color=S.COL["U"], ms=4, label="A$_{UV}$ (0–100 ns) vs A$_{aval}$")
    ax.set_xscale("log")
    ax.set_ylim(0.5, 1.02)
    S.axes(ax, "median N$_0$ in the bin (primary electrons)", "Pearson r within the bin")
    ax.legend(loc="lower right", fontsize=8.5, frameon=False)
    ax = axs[2]
    xx, yy = X.A0.to_numpy(float), X.A_UV_t100.to_numpy(float)
    ax.hist2d(xx, yy, bins=[np.linspace(-1, 1, 81), np.linspace(-0.2, 0.2, 81)], cmap="viridis", cmin=1,
              norm=matplotlib.colors.LogNorm())
    e = np.linspace(-1, 1, 21)
    c = 0.5 * (e[1:] + e[:-1])
    mb = [yy[(xx >= e[i]) & (xx < e[i + 1])] for i in range(20)]
    mu = np.array([v.mean() if len(v) >= 20 else np.nan for v in mb])
    sd = np.array([v.std(ddof=1) if len(v) >= 20 else np.nan for v in mb])
    ax.errorbar(c, mu, yerr=sd, fmt="o", color="white", mec="black", ms=4, ecolor="black", lw=0.9)
    r = float(np.corrcoef(xx, yy)[0, 1])
    sl = float(np.polyfit(xx, yy, 1)[0])
    S.axes(ax, "A$_0$ (primary electrons, birth side)", "A$_{UV}$, 0–100 ns")
    ax.text(0.03, 0.95, f"N = {len(xx):,}\nr = {r:+.3f}\nslope {sl:+.3f}", transform=ax.transAxes, va="top",
            fontsize=8.5, color="white", bbox=dict(fc="black", alpha=0.5, ec="none"))
    S.label(axs[0], 0.03, 1.12, [], step=0.07)
    for axx in axs[:2]:
        axx.set_xticks([20, 30, 50, 100, 200])
        axx.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        axx.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for k, axx in enumerate(axs):
        axx.text(0.97, 0.04 if k != 1 else 0.96, f"({'abc'[k]})", transform=axx.transAxes, ha="right",
                 va="bottom" if k != 1 else "top", fontsize=10)
    fig.tight_layout()
    S.save(fig, str(out / f"{a.sample}_survival_vs_N0"))
    T.to_csv(out / f"{a.sample}_survival_vs_N0.csv", index=False, float_format="%.6g")
    (out / "survival.json").write_text(json.dumps(dict(table=str(a.table), sample=a.sample, n=int(len(X)),
                                                       A_UV100_vs_A0=dict(pearson=r, slope=sl),
                                                       bins=rows), indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
