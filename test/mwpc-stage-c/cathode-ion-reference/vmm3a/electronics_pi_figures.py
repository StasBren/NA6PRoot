#!/usr/bin/env python3
"""PI figures for the VMM3a electronics study, from the vmm_electronics_c33.py outputs (ROOT/ATLAS-like style:
black axes and titles, inward ticks). Simulation only: acceptance, not measured efficiency.

usage: electronics_pi_figures.py <electronics_root> <out_dir>
  electronics_root holds scan_tp200/, scan_tp25_50_100/, veff/ (and optionally binning/).
"""
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

E_FC = 1.602176634e-4
GAS_COL = {"native": "black", "50000": "#2E7D32", "60000": "#1F5FBF", "70000": "#E08A00", "80000": "#7B3FA0"}
GAS_LAB = {"native": "gas gain 3.6e4 (native)", "50000": "5e4", "60000": "6e4", "70000": "7e4", "80000": "8e4"}


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.edgecolor": "black",
                         "axes.labelcolor": "black", "axes.titlecolor": "black", "axes.titlesize": 13,
                         "axes.linewidth": 1.2, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
                         "ytick.right": True, "xtick.minor.visible": True, "ytick.minor.visible": True,
                         "xtick.color": "black", "ytick.color": "black", "legend.frameon": False})


def tag(ax, sub, x=0.03, y=0.06, ha="left", va="bottom"):
    ax.text(x, y + 0.07, "NA60+ MWPC simulation", transform=ax.transAxes, fontsize=11, fontweight="bold", ha=ha, va=va)
    ax.text(x, y, sub, transform=ax.transAxes, fontsize=9.5, ha=ha, va=va)


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def main():
    root, out = Path(sys.argv[1]).expanduser(), Path(sys.argv[2]).expanduser()
    if out.exists() and any(out.iterdir()):
        sys.exit(f"STOP: {out} exists and is not empty")
    out.mkdir(parents=True, exist_ok=True)
    style()
    t200 = root / "scan_tp200" / "tp200"
    A = pd.read_csv(t200 / "acceptance.csv")
    R = pd.read_csv(t200 / "resolution.csv")
    R = R[R["subset"].isna()]
    AM = pd.read_csv(t200 / "amplitudes.csv")
    A["gas"], R["gas"], AM["gas"] = A.gas.astype(str), R.gas.astype(str), AM.gas.astype(str)

    # 1 -- acceptance vs physical threshold, ENC 1000 and 2000
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.8), sharey=True)
    for ax, enc in zip(axs, (1000.0, 2000.0)):
        for g in ("native", "50000", "60000", "70000", "80000"):
            z = A[(A.gas == g) & (A.enc_e == enc)].sort_values("theta_fC")
            ax.errorbar(z.theta_fC, z.both_frac, [z.both_frac - z.both_lo68, z.both_hi68 - z.both_frac], fmt="-",
                        lw=1.6, color=GAS_COL[g], label=GAS_LAB[g])
        sig = enc * E_FC
        for k in (4, 5, 6):
            ax.axvline(k * sig, color="grey", ls=":", lw=1)
            ax.text(k * sig, 1.025, f"{k}σ", ha="center", fontsize=8, color="grey")
        for v in (40, 60, 80):
            ax.axvline(v / 3.0, color="#C62828", ls="--", lw=0.9)
        ax.text(13.6, 0.97, "beam test\n40/60/80 mV\nat 3 mV/fC", color="#C62828", fontsize=8, va="top")
        ax.axhline(0.99, color="grey", lw=0.6)
        ax.axhline(0.95, color="grey", lw=0.6)
        ax.set_xscale("log")
        ax.set_xlim(0.45, 30)
        ax.set_ylim(0.28, 1.06)
        ax.set_xlabel("threshold, physical input charge (fC)")
        ax.set_title(f"ENC = {enc:.0f} e  (σ = {sig:.2f} fC)")
        tag(ax, "977 muons x 10 noise draws, Tp = 200 ns")
    axs[0].set_ylabel("U and V both detected (fraction)")
    axs[0].legend(loc="center left", fontsize=9)
    save(fig, out, "pi01_acceptance_vs_threshold")

    # 2 -- resolution vs threshold: noise and neighbours
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 8.4), sharex=True)
    for col, g in enumerate(("native", "80000")):
        for enc, ls in ((0.0, ":"), (1000.0, "--"), (2000.0, "-")):
            for m, c in (("ind", "black"), ("nb_gated", "#C62828")):
                z = R[(R.gas == g) & (R.enc_e == enc) & (R["mode"] == m) & ~R.families.str.contains("C:")]
                z = z.sort_values("theta_fC")
                z = z[z.theta_fC <= 10.0]
                lab = f"{'strips above threshold' if m == 'ind' else '+ neighbours'}, ENC {enc:.0f} e"
                axs[0, col].plot(z.theta_fC, z.u_sigma68, ls=ls, color=c, lw=1.6, label=lab)
                axs[1, col].plot(z.theta_fC, z.w_sigma68 * 1000, ls=ls, color=c, lw=1.6)
        axs[0, col].set_title(GAS_LAB[g] if g != "native" else "native gas gain 3.6e4")
        axs[1, col].set_xlabel("threshold, physical input charge (fC)")
        axs[1, col].set_xscale("log")
    axs[0, 0].set_ylabel("σ68(u)  (mm)")
    axs[1, 0].set_ylabel("σ68(w)  (µm)")
    h, l = axs[0, 1].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=9, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("NA60+ MWPC simulation: 977 muons x 10 noise draws, Tp = 200 ns, σ68 of the residual",
                 fontsize=11, fontweight="bold", y=0.995)
    for ax in axs[0]:
        ax.set_ylim(0.6, 2.0)
    for ax in axs[1]:
        ax.set_ylim(60, 230)
    save(fig, out, "pi02_resolution_vs_threshold")

    # 3 -- operating window in mV per electronics gain: max threshold for 99/95 % and the 5 sigma noise floor
    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    gains = np.array([3, 4.5, 6, 9, 12, 16.0])
    for g in ("native", "50000", "80000"):
        z = A[(A.gas == g) & (A.enc_e == 0)].sort_values("theta_fC")
        t99 = z[z.both_lo68 >= 0.99].theta_fC.max()
        t95 = z[z.both_lo68 >= 0.95].theta_fC.max()
        ax.plot(gains, t99 * gains, "-o", color=GAS_COL[g], label=f"{GAS_LAB[g]}: 99 % (θ ≤ {t99:.2f} fC)")
        ax.plot(gains, t95 * gains, "--", color=GAS_COL[g], lw=1, label=f"{GAS_LAB[g]}: 95 % (θ ≤ {t95:.2f} fC)")
    for enc, c in ((1000, "#9E9E9E"), (2000, "#616161")):
        ax.fill_between(gains, 0, 5 * enc * E_FC * gains, color=c, alpha=0.25, lw=0)
        ax.text(16.3, 5 * enc * E_FC * 16, f"5σ, ENC {enc}", fontsize=8, va="center")
    for v in (40, 60, 80):
        ax.plot([3], [v], marker="x", color="#C62828", ms=9, mew=2)
    ax.text(3.35, 60, "beam-test settings\n(40/60/80 mV at 3 mV/fC)", color="#C62828", fontsize=8, va="center")
    ax.set_xlabel("electronics gain (mV/fC)")
    ax.set_ylabel("threshold above baseline (mV)")
    ax.set_xticks(gains)
    ax.set_xticklabels([f"{x:g}" for x in gains])
    ax.minorticks_off()
    ax.set_ylim(0, 90)
    ax.set_xlim(2.5, 19.5)
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    ax.set_title("threshold window: below the line, above the shaded noise floor")
    save(fig, out, "pi03_threshold_window_mV")

    # 4 -- saturation: events whose lead strip exceeds 1040 mV, and lead-strip P99 in mV
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6))
    z0 = AM[(AM.enc_e == 0) & (AM.plane == "U")].set_index("gas")
    for g in ("native", "50000", "60000", "70000", "80000"):
        fr = [100 * z0.loc[g, f"frac_events_lead_sat_{x:g}mVfC_1040mV"] for x in gains]
        axs[0].plot(gains, fr, "-o", color=GAS_COL[g], label=GAS_LAB[g])
        axs[1].plot(gains, z0.loc[g, "lead_p99_fC"] * gains, "-o", color=GAS_COL[g])
    axs[1].axhline(1040, color="black", ls="--", lw=1)
    axs[1].text(10.2, 520, "dashed: 1040 mV =\n1200 mV max - 160 mV baseline", fontsize=8)
    axs[0].set_ylabel("muons with a clipped lead strip (%)")
    axs[1].set_ylabel("lead-strip amplitude, 99th percentile (mV)")
    for ax in axs:
        ax.set_xlabel("electronics gain (mV/fC)")
        ax.set_xticks(gains)
        ax.set_xticklabels([f"{x:g}" for x in gains])
        ax.minorticks_off()
    axs[0].legend(fontsize=8)
    axs[0].set_title("saturation is a few % of muons at most")
    axs[1].set_title("only the Landau / δ-electron tail reaches it")
    save(fig, out, "pi04_saturation")

    # 5 -- peaking time with ENC from the capacitance model (C = 100 pF) and at fixed ENC
    rows = []
    for tp, td in ((25, root / "scan_tp25_50_100" / "tp25"), (50, root / "scan_tp25_50_100" / "tp50"),
                   (100, root / "scan_tp25_50_100" / "tp100"), (200, t200)):
        a = pd.read_csv(td / "acceptance.csv")
        r = pd.read_csv(td / "resolution.csv")
        r = r[r["subset"].isna()]
        a["gas"], r["gas"] = a.gas.astype(str), r.gas.astype(str)
        for g in ("native", "80000"):
            encs = sorted(a[a.gas == g].enc_e.unique())
            for C in (50, 100, 150):
                enc_c = 400 + 8 * C * math.sqrt(200 / tp)
                e = min(encs, key=lambda x: abs(x - enc_c))
                if abs(e - enc_c) > 2:
                    continue
                s = a[(a.gas == g) & (a.enc_e == e) & a.families.str.contains("C:5sigma")].iloc[0]
                q = r[(r.gas == g) & (r.enc_e == e) & r.families.str.contains("C:5sigma") & (r["mode"] == "nb_gated")].iloc[0]
                rows.append(dict(tp=tp, gas=g, C=C, enc=e, both=s.both_frac, lo=s.both_lo68, hi=s.both_hi68,
                                 u=q.u_sigma68, w=q.w_sigma68))
    T = pd.DataFrame(rows)
    T.to_csv(out / "pi05_peaking_time_table.csv", index=False)
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6))
    for g, mk in (("native", "o"), ("80000", "s")):
        for C, c in ((50, "#2E7D32"), (100, "black"), (150, "#C62828")):
            z = T[(T.gas == g) & (T.C == C)].sort_values("tp")
            lab = f"{'native' if g == 'native' else '8e4'}, C = {C} pF"
            axs[0].errorbar(z.tp, z.both, [z.both - z.lo, z.hi - z.both], fmt="-" + mk, color=c, ms=5,
                            mfc="white" if g == "80000" else c, label=lab)
            axs[1].plot(z.tp, z.u, "-" + mk, color=c, ms=5, mfc="white" if g == "80000" else c)
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xticks([25, 50, 100, 200])
        ax.set_xticklabels(["25", "50", "100", "200"])
        ax.minorticks_off()
        ax.set_xlabel("peaking time (ns)")
    axs[0].axhline(0.99, color="grey", lw=0.6)
    axs[0].axhline(0.95, color="grey", lw=0.6)
    axs[0].set_ylabel("both detected at 5σ threshold")
    axs[1].set_ylabel("σ68(u) at 5σ, with neighbours (mm)")
    axs[0].legend(fontsize=8, loc="lower right")
    axs[0].set_title("ENC = 400 e + 8 e/pF · C · sqrt(200 ns / Tp)")
    axs[1].set_title("longer shaping wins on both counts")
    save(fig, out, "pi05_peaking_time")

    # 6 -- v_eff decomposition
    V = pd.read_csv(root / "veff" / "veff_closure.csv")

    def val(fit, col):
        r = V[V.fit.str.startswith(fit)]
        return float(r[col].iloc[0]), float(r[col + "_err"].iloc[0]) if col + "_err" in r else float("nan")

    items = [("common mode, least squares", *val("common (U+V)/2 vs w-tilt", "common_w_mm")),
             ("common mode, |res| < 3σ68", *val("common (mm) vs dw/dv, |residual| < 3", "slope_mm")),
             ("common: avalanche positions", *val("avalanche part, common", "common_w_mm")),
             ("common: avalanche positions, |res| < 3σ68", *val("avalanche part, common, |residual| < 3", "slope_mm")),
             ("common: induction", *val("induction part, common", "common_w_mm")),
             ("difference mode (V-U)/2", *val("difference (V-U)/2 vs w-tilt", "diff_w_mm")),
             ("difference: avalanche positions", *val("avalanche part, difference", "diff_w_mm")),
             ("difference: induction", *val("induction part, difference", "diff_w_mm"))]
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    y = np.arange(len(items))[::-1]
    for yy, (lab, v, e) in zip(y, items):
        c = "black" if lab.startswith("common") else "#C62828"
        ax.errorbar(v, yy, xerr=e, fmt="o", color=c, capsize=3)
    ax.axvline(0, color="grey", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([i[0] for i in items], fontsize=9)
    ax.minorticks_off()
    ax.set_xlabel("slope of residual vs track slope dw/dv (mm)")
    ax.set_title("U: 0.230 + 0.065 = 0.295 mm;   V: 0.230 - 0.065 = 0.165 mm")
    save(fig, out, "pi06_veff_decomposition")
    print(f"figures -> {out}")


if __name__ == "__main__":
    main()
