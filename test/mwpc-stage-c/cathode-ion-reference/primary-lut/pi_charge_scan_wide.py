#!/usr/bin/env python3
"""Supplement to pi_charge_scan.py: the small multiples of the charge-scan brief with WIDE bins, so that every
curve of the Geant4 sample holds hundreds to thousands of crossings.

Layout (one figure per stage): rows = entrance offset |d_in| = 0, 0.75, 1.5 mm (window +- 0.25 mm, after folding),
columns = charge spectra and the signed upper/lower asymmetry, colours = three transverse-angle classes.
Reads the crossing table written by `pi_charge_scan.py table` (read-only); writes figures, one CSV of the curve
statistics and one JSON into a NEW directory (refuses to overwrite).

  python3 pi_charge_scan_wide.py TABLE_DIR/crossings.csv --out NEW_DIR [--sample native]

Selection: complete traversals, |theta_w| < 10 deg.  Folding (d_in, theta_u) -> (-d_in, -theta_u) maps every
crossing onto d_in >= 0; the upper/lower split (in v) is unchanged by the mirror u -> -u, while A_LR changes sign
(left and right swap), so A_LR is sign-flipped for folded crossings.
Stages: primary (N0, A0); avalanche (Q_aval, fraction of Q_aval on the wire nearest the track at v = 0, A_aval);
cathode at 100 and 500 ns (Q_U, Q_V on all stored strips, A_UV); sharing (A_LR for the geometric wire pair).
Spectra are normalised to unit area; the last bin holds the overflow.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
ROWS = ((0.0, 0.0, 0.25), (0.75, 0.5, 1.0), (1.5, 1.25, 1.5))
CLASSES = (("θ$_u$ −30° to −10°", -30.01, -10.0), ("θ$_u$ −5° to +5°", -5.0, 5.0), ("θ$_u$ +10° to +30°", 10.0, 30.01))


def fresh(p):
    p = Path(p).expanduser()
    if p.exists():
        sys.exit(f"refusing to overwrite existing {p}")
    p.mkdir(parents=True)
    return p


def robust_skew(v):
    p16, p50, p84 = np.percentile(v, [15.87, 50, 84.13])
    return float((p84 + p16 - 2 * p50) / (p84 - p16)) if p84 > p16 else float("nan")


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
    X["A_LR"] = np.where(neg, -X.A_LR, X.A_LR)   # left and right swap under the mirror u -> -u
    X["Q_U_plus_V_t100"] = X.Q_U_t100_fC + X.Q_V_t100_fC
    X["f_mid"] = np.where(X.k_mid == X.k_L, X.Q_L_fC, X.Q_R_fC) / X.Q_aval_fC
    out = fresh(a.out)
    STAGES = {
        "primary": [("N0", "primary electrons N$_0$", np.linspace(0, 300, 61), True),
                    ("A0", "A$_0$ (birth side)", np.linspace(-1, 1, 41), False)],
        "avalanche": [("Q_aval_fC", "Q$_{aval}$ [fC]", np.linspace(0, 2000, 51), True),
                      ("f_mid", "fraction of Q$_{aval}$ on the nearest wire", np.linspace(0, 1, 41), True),
                      ("A_aval", "A$_{aval}$ (formation side)", np.linspace(-1, 1, 41), False)],
        "cathode_t100": [("Q_U_t100_fC", "Q$_U$, all stored strips, 0–100 ns [fC]", np.linspace(0, 250, 51), True),
                         ("Q_V_t100_fC", "Q$_V$, all stored strips, 0–100 ns [fC]", np.linspace(0, 250, 51), True),
                         ("A_UV_t100", "A$_{UV}$, 0–100 ns", np.linspace(-0.15, 0.15, 61), False)],
        "cathode_t500": [("Q_U_t500_fC", "Q$_U$, all stored strips, 0–500 ns [fC]", np.linspace(0, 400, 51), True),
                         ("Q_V_t500_fC", "Q$_V$, all stored strips, 0–500 ns [fC]", np.linspace(0, 400, 51), True),
                         ("A_UV_t500", "A$_{UV}$, 0–500 ns", np.linspace(-0.15, 0.15, 61), False)],
        "sharing": [("A_LR", "A$_{LR}$ = (Q$_R$ − Q$_L$)/(Q$_R$ + Q$_L$), geometric pair", np.linspace(-1, 1, 41), False)],
    }
    colr = [S.COL["U"], "black", S.COL["V"]]
    stats = []
    for stage, cols in STAGES.items():
        nc = len(cols)
        fig, axs = plt.subplots(3, nc, figsize=(4.6 * nc + 0.6, 9.6), squeeze=False)
        for i, (dt, dlo, dhi) in enumerate(ROWS):
            R = X[(X.d_f >= dlo) & (X.d_f <= dhi)]
            for (lab, tlo, thi), col in zip(CLASSES, colr):
                Y = R[(R.tu_f >= tlo) & (R.tu_f <= thi)]
                for j, (q, ql, edges, logy) in enumerate(cols):
                    v = Y[q].replace([np.inf, -np.inf], np.nan).dropna().to_numpy(float)
                    ax = axs[i, j]
                    if len(v) == 0:
                        continue
                    vv = np.clip(v, edges[0], edges[-1] - 1e-9)
                    ax.hist(vv, bins=edges, density=True, histtype="step", color=col, lw=1.4,
                            label=(f"{lab}: N = {len(v):,}, median {np.median(v):.3g}" if not q.startswith("A")
                                   else f"mean {v.mean():+.3f}, SD {v.std(ddof=1):.3f}"))
                    if logy:
                        ax.set_yscale("log")
                    stats.append(dict(stage=stage, quantity=q, d_target=dt, d_lo=dlo, d_hi=dhi,
                                      angle_class=lab.replace("θ$_u$", "theta_u"), n=int(len(v)),
                                      mean=float(v.mean()), sd=float(v.std(ddof=1)) if len(v) > 1 else float("nan"),
                                      median=float(np.median(v)), p16=float(np.percentile(v, 15.87)),
                                      p84=float(np.percentile(v, 84.13)), robust_skew=robust_skew(v),
                                      frac_at_plus1=float(np.mean(v >= 0.999)) if q.startswith("A") else float("nan"),
                                      frac_at_minus1=float(np.mean(v <= -0.999)) if q.startswith("A") else float("nan")))
            for j, (q, ql, edges, logy) in enumerate(cols):
                ax = axs[i, j]
                S.axes(ax, ql if i == 2 else "", "fraction per unit" if j == 0 else "")
                ax.legend(loc="upper right", fontsize=7.2, frameon=False)
                if j == 0:
                    ax.text(0.03, 0.06, f"|d$_{{in}}$| = {dlo:.2f}–{dhi:.2f} mm", transform=ax.transAxes, fontsize=9)
                if logy:
                    lo, hi = ax.get_ylim()
                    ax.set_ylim(lo, hi * 30)
                elif q.startswith("A"):
                    ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
        S.label(axs[0, 0], 0.03, 1.13, [], step=0.07)
        axs[0, -1].text(1.0, 1.04, ("Geant4 muon crossings" if a.sample == "native" else "controlled muons")
                        + ", complete, |θ$_w$| < 10°, folded to d$_{in}$ ≥ 0", transform=axs[0, -1].transAxes,
                        ha="right", fontsize=8.5)
        fig.tight_layout()
        S.save(fig, str(out / f"{a.sample}_{stage}_wide"))
        plt.close(fig)
    T = pd.DataFrame(stats)
    T.to_csv(out / f"{a.sample}_wide_stats.csv", index=False, float_format="%.6g")
    (out / "wide.json").write_text(json.dumps(dict(table=str(a.table), sample=a.sample, n_selected=int(len(X)),
                                                   rows=ROWS, classes=[c[0] for c in CLASSES]), indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
