#!/usr/bin/env python3
"""Supplement to pi_charge_scan.py: the upper/lower asymmetries of the three stages against the entrance offset
|d_in| for three transverse-angle classes, using wide bins so that every point has hundreds of crossings.

Reads the crossing table written by `pi_charge_scan.py table` (read-only); writes one figure, one CSV and one JSON
into a NEW directory (refuses to overwrite).

  python3 pi_charge_scan_profiles.py TABLE_DIR/crossings.csv --out NEW_DIR

Folding: (d_in, theta_u) -> (-d_in, -theta_u) maps every crossing onto d_in >= 0.  The mirror u -> -u leaves the
upper/lower split (a split in v) unchanged, so A0, A_aval and A_UV are not modified by the fold.
Rows: Geant4 crossings (native; complete traversals, |theta_w| < 10 deg, theta_u classes -30..-10, -5..+5,
+10..+30 deg after folding) and controlled muons (scan; |theta_w| <= 10 deg, theta_u = -20, 0, +20 deg exactly).
Columns: A0, A_aval, A_UV (0-100 ns), A_UV (0-500 ns).  Points: mean with its standard error; band: +- SD.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
DEDGES = np.linspace(0.0, 1.5, 7)
COLS = [("A0", "A$_0$ (primary electrons)"), ("A_aval", "A$_{aval}$ (avalanche formation)"),
        ("A_UV_t100", "A$_{UV}$, 0–100 ns"), ("A_UV_t500", "A$_{UV}$, 0–500 ns")]


def fresh(p):
    p = Path(p).expanduser()
    if p.exists():
        sys.exit(f"refusing to overwrite existing {p}")
    p.mkdir(parents=True)
    return p


def fold(X):
    X = X.copy()
    neg = X.d_in_mm < 0
    X["d_f"] = np.where(neg, -X.d_in_mm, X.d_in_mm)
    X["tu_f"] = np.where(neg, -X.theta_u_deg, X.theta_u_deg)
    return X


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rows", default="native,scan", help="native, scan or both (one figure row each)")
    a = ap.parse_args()
    ROWSEL = [r for r in a.rows.split(",") if r]
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(10.5)
    D = pd.read_csv(Path(a.table).expanduser())
    out = fresh(a.out)
    nat = fold(D[(D["sample"] == "native") & D["complete"] & (D["theta_w_deg"].abs() < 10)])
    scn = fold(D[(D["sample"] == "scan") & D["complete"] & (D["theta_w_deg"].abs() <= 10.01)])
    classes = {
        "native": [("θ$_u$ −30° to −10°", (nat.tu_f >= -30.01) & (nat.tu_f <= -10)),
                   ("θ$_u$ −5° to +5°", nat.tu_f.abs() <= 5),
                   ("θ$_u$ +10° to +30°", (nat.tu_f >= 10) & (nat.tu_f <= 30.01))],
        "scan": [("θ$_u$ = −20°", (scn.tu_f + 20).abs() < 0.01),
                 ("θ$_u$ = 0°", scn.tu_f.abs() < 0.01),
                 ("θ$_u$ = +20°", (scn.tu_f - 20).abs() < 0.01)]}
    data = {"native": nat, "scan": scn}
    colr = [S.COL["U"], "black", S.COL["V"]]
    fig, axs = plt.subplots(len(ROWSEL), 4, figsize=(15, 3.9 * len(ROWSEL) - 0.4 * (len(ROWSEL) - 1)), sharex=True, squeeze=False)
    rows, counts = [], {}
    c = 0.5 * (DEDGES[1:] + DEDGES[:-1])
    for i, sample in enumerate(ROWSEL):
        X = data[sample]
        for (lab, sel), col, off in zip(classes[sample], colr, (-0.02, 0.0, 0.02)):
            Y = X[sel.to_numpy()]
            counts[f"{sample}: {lab}"] = int(len(Y))
            for j, (q, ql) in enumerate(COLS):
                mu, se, sd, nn = [], [], [], []
                for k in range(len(c)):
                    v = Y.loc[(Y.d_f >= DEDGES[k]) & (Y.d_f < DEDGES[k + 1]), q].dropna().to_numpy(float)
                    n = len(v)
                    nn.append(n)
                    if n >= 10:
                        mu.append(v.mean()); sd.append(v.std(ddof=1)); se.append(v.std(ddof=1) / np.sqrt(n))
                    else:
                        mu.append(np.nan); sd.append(np.nan); se.append(np.nan)
                    rows.append(dict(sample=sample, angle_class=lab.replace("$_u$", "_u"), quantity=q,
                                     d_lo=DEDGES[k], d_hi=DEDGES[k + 1], n=n, mean=mu[-1], sem=se[-1], sd=sd[-1]))
                mu, se, sd = map(np.array, (mu, se, sd))
                ax = axs[i, j]
                ax.fill_between(c, mu - sd, mu + sd, color=col, alpha=0.10, lw=0)
                ax.errorbar(c + off, mu, yerr=se, fmt="o-", color=col, ms=4, lw=1.2,
                            label=f"{lab} (N = {len(Y):,})" if j == 0 else None)
        for j, (q, ql) in enumerate(COLS):
            ax = axs[i, j]
            ax.axhline(0, color="0.6", lw=0.8)
            lim = 0.6 if q in ("A0", "A_aval") else (0.06 if q == "A_UV_t100" else 0.10)
            ax.set_ylim(-lim, lim)
            S.axes(ax, "|d$_{in}$|, entrance offset from the nearest wire [mm]" if i == len(ROWSEL) - 1 else "",
                   ("Geant4 muons: " if sample == "native" else "controlled muons: ") + "mean ± SD" if j == 0 else "")
            if i == 0:
                ax.set_title(ql, fontsize=10.5)
        axs[i, 0].legend(loc="lower left", fontsize=8, frameon=False)
    NOTE = {"native": "Geant4 muon crossings, |θ$_w$| < 10°", "scan": "controlled 10 GeV/c muons, |θ$_w$| ≤ 10°"}
    for i, sample in enumerate(ROWSEL):
        axs[i, 0].text(0.03, 0.97, NOTE[sample], transform=axs[i, 0].transAxes, va="top", fontsize=8.5)
    S.label(axs[0, 0], 0.03, 1.16, [], step=0.07)
    fig.tight_layout()
    tag = "" if ROWSEL == ["native", "scan"] else "_" + "_".join(ROWSEL)
    S.save(fig, str(out / f"asymmetry_profiles_vs_entrance{tag}"))
    pd.DataFrame(rows).to_csv(out / "asymmetry_profiles_vs_entrance.csv", index=False, float_format="%.6g")
    (out / "profiles.json").write_text(json.dumps(dict(table=str(a.table), counts=counts, d_edges=list(DEDGES)), indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
