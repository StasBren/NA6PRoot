#!/usr/bin/env python3
"""Fine particle-gun scan in entry offset and angle (charge_scan_gun.py --design fine): mean, spread and side switching of
the upper/lower asymmetries against d_in and against x, the point where the track crosses the wire plane (2026-12-26).

  python3 pi_charge_scan_xscan.py FINE_TABLE/crossings.csv --out NEW_DIR [--prediction LUTMAP_DIR/prediction.csv]

Particle-gun muons only (no Geant4 sample on these plots).  Cathode sums: 0-100 ns window.
x = distance from the nearest wire to where the track crosses the wire plane (v = 0), signed so that x > 0 when the
upper half of the track is the half nearer that wire; x = +-1.5 mm is the same place (midway between two wires).
Perpendicular tracks have no sign; they are drawn at x = d_in as open markers.
Rows with theta_w != 0 or d_in < 0 are ignored, so the main-design table (12 points) also works.

Outputs (new directory): xscan_mean_vs_d, xscan_mean_vs_x, xscan_sd_vs_x, xscan_switching_vs_x, xscan_mean_maps,
xscan_charges_vs_d (.png and .pdf), xscan_points.csv, xscan_summary.json.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
V_GAS = 2.99987792969
IDRE = r"^cg_p(?P<p>[0-9.]+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{2})_tw(?P<tw>[+-]\d{2})_\d{5}$"
ASYM = (("A0", "A$_0$ (primary electrons, birth side)"), ("A_aval", "A$_{aval}$ (avalanche formation side)"),
        ("A_UV_t100", "A$_{UV}$ (cathode sums, 0–100 ns)"), ("A_LR", "A$_{LR}$ (sharing between neighbouring wires)"))
CHG = (("N0", "median N$_0$"), ("Q_aval_fC", "median Q$_{aval}$ [fC]"), ("Q_U_t100_fC", "median Q$_U$, 0–100 ns [fC]"),
       ("Q_V_t100_fC", "median Q$_V$, 0–100 ns [fC]"))


def xcross(d, tu):
    uc = d + V_GAS * math.tan(math.radians(tu))
    uc = (uc + 1.5) % 3.0 - 1.5
    return -math.copysign(1.0, tu) * uc if tu else abs(uc)     # perpendicular: x = |d| (no sign: both halves equally near)


def load(path):
    D = pd.read_csv(Path(path).expanduser())
    m = D.id.str.extract(IDRE)
    if m.isna().any().any():
        sys.exit(f"{path}: not a charge_scan_gun table")
    D["d_set"], D["tu_set"], D["tw_set"], D["p_set"] = m.d.astype(int) / 1000.0, m.tu.astype(int), m.tw.astype(int), m.p.astype(float)
    D = D[D.complete & (D.tw_set == 0) & (D.d_set >= 0)].copy()
    D["same_share"] = D.same_side_fC / D.Q_aval_fC
    D["two_wires"] = (D.n_wires_5pct >= 2).astype(float)
    return D


def per_point(D):
    rows = []
    for (d, tu), g in D.groupby(["d_set", "tu_set"]):
        r = dict(d_in_mm=d, theta_u_deg=int(tu), x_mm=xcross(d, tu), n=len(g))
        for q, _ in ASYM:
            v = g[q].dropna()
            r[f"{q}_mean"], r[f"{q}_sem"], r[f"{q}_sd"] = v.mean(), v.sem(), v.std(ddof=1)
        for q, _ in CHG:
            r[f"{q}_median"] = g[q].median()
        r["same_share_mean"], r["two_wires_share"] = g.same_share.mean(), g.two_wires.mean()
        r["A_aval_one_wire_mean"] = g[g.two_wires == 0].A_aval.mean()
        r["A_aval_two_wires_mean"] = g[g.two_wires == 1].A_aval.mean()
        rows.append(r)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("--out", required=True)
    ap.add_argument("--prediction", help="prediction.csv from lut_side_switch_map.py (drawn as lines on the A_aval panels)")
    a = ap.parse_args()
    out = Path(a.out).expanduser()
    if out.exists():
        sys.exit(f"refusing to overwrite existing {out}")
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(10.5)
    D = load(a.table)
    P = per_point(D)
    TU = sorted(P.theta_u_deg.unique())
    p_lab = f"{D.p_set.iloc[0]:g}"
    nper = int(P.n.median())
    sel = f"particle gun, μ$^\\pm$ {p_lab} GeV/c, θ$_w$ = 0, entry through the lower (V) face, ≈{nper:,} muons per point"
    amax = max(abs(t) for t in TU) or 1
    col = {t: ("black" if t == 0 else (plt.cm.Blues if t < 0 else plt.cm.Reds)(0.35 + 0.6 * abs(t) / amax)) for t in TU}
    lab = {t: f"θ$_u$ = {t:+d}°".replace("-", "−") if t else "θ$_u$ = 0°" for t in TU}
    PR = pd.read_csv(a.prediction) if a.prediction else None
    out.mkdir(parents=True)
    P.to_csv(out / "xscan_points.csv", index=False, float_format="%.6g")

    def save(fig, name):
        fig.savefig(out / f"{name}.png", dpi=170)
        fig.savefig(out / f"{name}.pdf")
        plt.close(fig)

    def head(fig, extra=""):
        fig.text(0.99, 0.99, sel + extra, ha="right", va="top", fontsize=8.5)

    # ---- mean of each asymmetry against d_in and against x
    for xc, xl, name in (("d_in_mm", "entry offset d$_{in}$ at the lower gas face [mm]", "xscan_mean_vs_d"),
                         ("x_mm", "x: where the track crosses the wire plane, from the nearest wire [mm]", "xscan_mean_vs_x")):
        fig, axs = plt.subplots(2, 2, figsize=(13, 9))
        for ax, (q, ql) in zip(axs.flat, ASYM):
            for t in TU:
                Pt = P[P.theta_u_deg == t].sort_values(xc)
                ax.errorbar(Pt[xc], Pt[f"{q}_mean"], yerr=Pt[f"{q}_sem"], fmt="o-" if xc == "d_in_mm" else "o",
                            ms=4, lw=1.3, color=col[t], label=lab[t], mfc="white" if (t == 0 and xc == "x_mm") else col[t])
                if PR is not None and q == "A_aval" and t != 0 and (PR.theta_u_deg == t).any():
                    R = PR[PR.theta_u_deg == t].sort_values("d_in_mm")
                    xs, ys = R[xc].to_numpy(float), R.A_pred_cells.to_numpy(float)
                    cut = np.flatnonzero(np.abs(np.diff(xs)) > 0.5) + 1      # x wraps at the cell boundary
                    ax.plot(np.insert(xs, cut, np.nan), np.insert(ys, cut, np.nan), "-", color=col[t], lw=1, alpha=0.8)
            ax.axhline(0, color="0.6", lw=0.8)
            S.axes(ax, xl, "mean " + ql)
        axs[0, 0].legend(fontsize=7.5, frameon=False, ncol=3, loc="upper left")
        if PR is not None:
            axs[0, 1].plot([], [], "k-", lw=1, label="lines: predicted from the LUT switching map")
            axs[0, 1].legend(fontsize=7.5, frameon=False, loc="upper left")
        S.label(axs[0, 0], 0.0, 1.12, [], step=0.07)
        head(fig, " · error bars: standard error of the mean")
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        save(fig, name)

    # ---- spread of each asymmetry against x
    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    for ax, (q, ql) in zip(axs.flat, ASYM):
        for t in TU:
            Pt = P[P.theta_u_deg == t].sort_values("x_mm")
            ax.plot(Pt.x_mm, Pt[f"{q}_sd"], "o", ms=4, color=col[t], label=lab[t], mfc="white" if t == 0 else col[t])
        S.axes(ax, "x [mm]", "SD of " + ql)
        ax.set_ylim(bottom=0)
    axs[0, 0].legend(fontsize=7.5, frameon=False, ncol=3, loc="lower left")
    S.label(axs[0, 0], 0.0, 1.12, [], step=0.07)
    head(fig, " · spread from muon to muon at each point")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "xscan_sd_vs_x")

    # ---- side switching and two-wire crossings against x
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
    for t in TU:
        Pt = P[P.theta_u_deg == t].sort_values("x_mm")
        axs[0].plot(Pt.x_mm, 1 - Pt.same_share_mean, "o", ms=4, color=col[t], label=lab[t], mfc="white" if t == 0 else col[t])
        axs[1].plot(Pt.x_mm, Pt.two_wires_share, "o", ms=4, color=col[t], mfc="white" if t == 0 else col[t])
        axs[2].plot(Pt.x_mm, Pt.A_aval_one_wire_mean, "o", ms=4, color=col[t], mfc="white" if t == 0 else col[t])
    S.axes(axs[0], "x [mm]", "share of Q$_{aval}$ formed on the other side")
    S.axes(axs[1], "x [mm]", "share of crossings with ≥ 2 wires above 5% of Q$_{aval}$")
    S.axes(axs[2], "x [mm]", "mean A$_{aval}$, crossings on ONE wire only")
    axs[2].axhline(0, color="0.6", lw=0.8)
    axs[0].legend(fontsize=7.5, frameon=False, ncol=2)
    S.label(axs[0], 0.0, 1.1, [], step=0.07)
    head(fig, " · open: θ$_u$ = 0 at x = d$_{in}$")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    save(fig, "xscan_switching_vs_x")

    # ---- maps of the means in the (theta_u, d_in) plane
    ds = sorted(P.d_in_mm.unique())
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
    for ax, (q, ql) in zip(axs, ASYM[:3]):
        M = np.full((len(ds), len(TU)), np.nan)
        for _, r in P.iterrows():
            M[ds.index(r.d_in_mm), TU.index(r.theta_u_deg)] = r[f"{q}_mean"]
        vm = max(np.nanmax(np.abs(P[f"{'A_aval' if q == 'A0' else q}_mean"])), 1e-3)   # A0 on the A_aval scale
        im = ax.imshow(M, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-vm, vmax=vm)
        ax.set_xticks(range(len(TU)))
        ax.set_xticklabels([f"{t:+d}".replace("-", "−") for t in TU], fontsize=8)
        ax.set_yticks(range(len(ds)))
        ax.set_yticklabels([f"{d:.3g}" for d in ds], fontsize=8)
        ax.minorticks_off()
        ax.set_xlabel("θ$_u$ [deg]")
        ax.set_ylabel("d$_{in}$ [mm]")
        ax.set_title("mean " + ql + (" (A$_{aval}$ colour scale)" if q == "A0" else ""), fontsize=9.5)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    head(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    save(fig, "xscan_mean_maps")

    # ---- median charges against d_in
    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    for ax, (q, ql) in zip(axs.flat, CHG):
        for t in TU:
            Pt = P[P.theta_u_deg == t].sort_values("d_in_mm")
            ax.plot(Pt.d_in_mm, Pt[f"{q}_median"], "o-", ms=4, lw=1.3, color=col[t], label=lab[t])
        S.axes(ax, "entry offset d$_{in}$ [mm]", ql)
    axs[0, 0].legend(fontsize=7.5, frameon=False, ncol=3, loc="upper left")
    S.label(axs[0, 0], 0.0, 1.12, [], step=0.07)
    head(fig)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "xscan_charges_vs_d")

    T = P[P.theta_u_deg != 0]
    summ = dict(table=str(a.table), points=len(P), crossings=int(P.n.sum()), angles=[int(t) for t in TU], offsets_mm=[float(d) for d in ds],
                corr_mean_Aaval_vs_mean_AUV=float(np.corrcoef(T.A_aval_mean, T.A_UV_t100_mean)[0, 1]) if len(T) > 2 else None,
                max_abs_mean=dict((q, float(P[f"{q}_mean"].abs().max())) for q, _ in ASYM),
                max_abs_mean_A0_over_sem=float((P.A0_mean.abs() / P.A0_sem).max()))
    (out / "xscan_summary.json").write_text(json.dumps(summ, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
