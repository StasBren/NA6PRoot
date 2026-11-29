#!/usr/bin/env python3
"""From the single-ion table to a cloud's signal, step by step, on one worked example: the compact cloud 1 of the
ten-numbers slide (60 ions, upper side; same seed). Strips: U0 directly above the wire, V0 directly below, D = 0.
Same independent field/drift (single_ion.py) and frozen weighting LUT as the other figures; the 'table' entries are
single-ion signals G(r, theta, tau) computed with that code (here at the cloud's exact r_eff, no interpolation).

steps_1_sum     : cloud = sum of its ions' tabulated signals (4 ions highlighted)
steps_2_bins    : 72 angle bins: weights a_m, table signal vs angle at 7 us, binned sum vs ion by ion
steps_3_fourier : weights as a short Fourier series (+ up/down term); why few terms suffice (G(theta) is smooth
                  except for the U/V jump at 0 and 180 deg)
steps_4_kernels : swap the sums: the six K2A kernels = fixed angle-weighted sums of the 72 table signals
steps_5_eval    : run time: weights x kernels at 7 us (waterfall), and the partial sums over time
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import cm
from matplotlib.patches import Circle, Wedge

import figs_cloud as FC
import single_ion as SI
import style as S

M = 72
TH = (np.arange(M) + 0.5) * 2 * np.pi / M
DEG = np.degrees(TH)
DOFF = 0.5                    # mm: cloud 0.5 mm off the strip centre, so that every term contributes
T = FC.TAU[1:] / 1e3          # us, log grid 1 ns..7 us
GREY = "#9AA0A6"
HL = ["#1F4E9E", "#2E7D38", "#7B3FA0", "#D9822B"]
plt.rcParams.update({"xaxis.labellocation": "right", "yaxis.labellocation": "top"})   # ATLAS: axis titles at the ends


def atl(ax, x=0.04, y=0.95, ha="left", extra=None):
    S.label(ax, x=x, y=y, ha=ha, size=10, extra=extra)


def logx(ax, xl="time after the avalanche"):
    ax.set_xscale("log"); ax.set_xlim(1e-3, 7.0)
    ax.set_xticks([1e-3, 1e-2, 1e-1, 1]); ax.set_xticklabels(["1 ns", "10 ns", "100 ns", "1 µs"])
    ax.set_xlabel(xl)


def hemi_basis():
    sm = np.sign(np.sin(TH)); sp = sm - sm.mean()
    for n in (1, 2):
        for b in (np.cos(n * TH), np.sin(n * TH)):
            sp = sp - b * (sp @ b) / (b @ b)
    return sm, sp


def main():
    c1, _ = FC.make_clouds()
    r, th = c1
    th = np.mod(th, 2 * np.pi)
    mo = FC.moments(r, th)
    P_ = FC.Paths()
    D = np.array([DOFF])
    # per-ion signals (2 sides, tau), relative to the start
    ions = np.array([P_.cloud(np.array([ri]), np.array([ti]), D)[:, 0] for ri, ti in zip(r, th)])   # (60, 2, tau)
    full = ions.mean(0)                                                                               # per ion of the cloud
    # table at the cloud's r_eff: G(theta_m)
    G = np.array([P_.cloud(np.array([mo["r_eff"]]), np.array([t]), D)[:, 0] for t in TH])          # (72, 2, tau)
    G = G[:, :, 1:]; ions = ions[:, :, 1:]; full = full[:, 1:]
    # step 2: 72 bins
    a_bin = np.bincount(np.minimum((th / (2 * np.pi) * M).astype(int), M - 1), minlength=M) / len(th)
    binned = np.tensordot(a_bin, G, axes=(0, 0))
    # step 3: series
    sm, sp = hemi_basis()
    beta = None

    def series(nmax, hemi):
        nonlocal beta
        a = np.ones(M)
        for n in range(1, nmax + 1):
            a = a + 2 * (mo[f"C{n}"] * np.cos(n * TH) + mo[f"S{n}"] * np.sin(n * TH))
        a = a / M
        if hemi:
            beta = float((mo["A"] - a @ sm) / (sp @ sm)); a = a + beta * sp
        return a

    a_k2a = series(2, True)
    # step 4: kernels (per unit coefficient), as stored: K0 = (1/M) sum G, Kc_n = (2/M) sum cos(n th) G, KA = sum s_perp G
    K = {"K₀": G.mean(0)}
    for n in (1, 2):
        K[f"Kc{n}"] = (2 / M) * np.tensordot(np.cos(n * TH), G, axes=(0, 0))
        K[f"Ks{n}"] = (2 / M) * np.tensordot(np.sin(n * TH), G, axes=(0, 0))
    K["K_A"] = np.tensordot(sp, G, axes=(0, 0))
    coef = {"K₀": 1.0, "Kc1": mo["C1"], "Ks1": mo["S1"], "Kc2": mo["C2"], "Ks2": mo["S2"], "K_A": beta}
    k2a = sum(coef[k] * K[k] for k in K)
    assert np.allclose(k2a, np.tensordot(a_k2a, G, axes=(0, 0)), rtol=1e-10, atol=1e-14)

    out = {"D_mm": DOFF, "moments": mo, "beta": beta, "n_ions": int(len(th)), "r_eff_um": mo["r_eff"]}
    for side, nm in ((0, "U0"), (1, "V0")):
        out[nm] = {"ion_by_ion_7us": float(full[side, -1]), "binned_7us": float(binned[side, -1]),
                   "k2a_7us": float(k2a[side, -1]),
                   "binned_rel": float(binned[side, -1] / full[side, -1] - 1), "k2a_rel": float(k2a[side, -1] / full[side, -1] - 1),
                   "binned_L2": float(np.linalg.norm(binned[side] - full[side]) / np.linalg.norm(full[side])),
                   "k2a_L2": float(np.linalg.norm(k2a[side] - full[side]) / np.linalg.norm(full[side])),
                   "terms_7us": {k: float(coef[k] * K[k][side, -1]) for k in K},
                   "kernels_7us": {k: float(K[k][side, -1]) for k in K}}
    out["coef"] = coef
    pick = [int(np.argmin(th)), int(np.argsort(th)[len(th) // 2]), int(np.argmax(th)), int(np.argmax(r))]
    out["highlight"] = [{"r_um": float(r[i]), "theta_deg": float(np.degrees(th[i])), "U0_7us": float(ions[i, 0, -1]),
                         "V0_7us": float(ions[i, 1, -1])} for i in pick]

    # ------------------------------------------------------------------ step 1
    fig = plt.figure(figsize=(14.6, 4.5))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.1, 1.1], wspace=0.3, left=0.04, right=0.99, bottom=0.16, top=0.89)
    ax = fig.add_subplot(gs[0])
    ax.add_patch(Circle((0, 0), FC.RW, color=GREY, zorder=1))
    ax.text(0, 0, "anode\n30 µm", ha="center", va="center", fontsize=7.5, color="white")
    x, y = r * np.cos(th), r * np.sin(th)
    ax.plot(x, y, "o", ms=3.4, color=S.K2C, alpha=0.45, zorder=2)
    for c, i in zip(HL, pick):
        ax.plot(x[i], y[i], "o", ms=8, color=c, mec="white", mew=1.0, zorder=3)
    ax.axhline(0, color=S.GRID, lw=0.8, zorder=0)
    ax.text(-27, 24, "→ U cathode", fontsize=8.5, color=S.UC); ax.text(-27, -26, "→ V cathode", fontsize=8.5, color=S.VC)
    ax.set_xlim(-28, 28); ax.set_ylim(-28, 28); ax.set_aspect("equal")
    ax.set_xlabel("u − 3k  [µm]"); ax.set_ylabel("v  [µm]")
    ax.set_title("(a) the cloud: 60 ions (4 marked)", fontsize=10.5, loc="left")
    atl(ax, x=0.97, ha="right")
    for k, (side, nm) in enumerate(((0, "U strip above (U0)"), (1, "V strip below (V0)"))):
        ax = fig.add_subplot(gs[1 + k])
        for j in range(len(th)):
            ax.plot(T, ions[j, side], color=GREY, lw=0.5, alpha=0.35)
        for c, i in zip(HL, pick):
            ax.plot(T, ions[i, side], color=c, lw=1.4)
        ax.plot(T, full[side], color=S.INK, lw=2.8, label="cloud = average of the 60 ions")
        logx(ax); ax.set_ylabel("induced charge  [e per ion]")
        ax.set_title(f"({'bc'[k]}) {nm}: one table signal per ion", fontsize=10.5, loc="left")
        atl(ax); ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8.5)
        ax.text(0.97, 0.05, f"cloud at 7 µs: {full[side, -1]:.4f} e per ion\n(grey: all 60 ions; coloured: the marked ones)",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8.3, color=S.INK2)
    S.save(fig, "steps_1_sum")

    # ------------------------------------------------------------------ step 2
    fig = plt.figure(figsize=(14.6, 4.5))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.1, 1.1], wspace=0.32, left=0.04, right=0.99, bottom=0.16, top=0.89)
    ax = fig.add_subplot(gs[0])
    ax.add_patch(Circle((0, 0), FC.RW, color=GREY, zorder=1))
    amax = a_bin.max()
    for m in range(M):
        ax.add_patch(Wedge((0, 0), FC.RW + 1.5 + 10 * a_bin[m] / amax, 5 * m, 5 * (m + 1), width=10 * a_bin[m] / amax + 1e-6,
                           color=S.K2C if a_bin[m] > 0 else "none", alpha=0.75, lw=0))
        a0 = np.radians(5 * m)
        ax.plot([FC.RW * np.cos(a0), (FC.RW + 12.5) * np.cos(a0)], [FC.RW * np.sin(a0), (FC.RW + 12.5) * np.sin(a0)],
                color=S.GRID, lw=0.3, zorder=0)
    ax.add_patch(Circle((0, 0), mo["r_eff"], fill=False, ls="--", lw=1.0, color=S.INK, zorder=3))
    ax.text(0, 0, "anode", ha="center", va="center", fontsize=7.5, color="white")
    ax.set_xlim(-30, 30); ax.set_ylim(-30, 30); ax.set_aspect("equal")
    ax.set_xlabel("u − 3k  [µm]"); ax.set_ylabel("v  [µm]")
    ax.set_title("(a) ions counted in 72 bins of 5°", fontsize=10.5, loc="left")
    ax.text(0.0, -0.2, "bar length = a_m, fraction of the charge in bin m\n(all ions placed at r_eff = %.1f µm, dashed)" % mo["r_eff"],
            transform=ax.transAxes, fontsize=8.5, va="top")
    ax = fig.add_subplot(gs[1])
    ax.plot(DEG, G[:, 0, -1], "o-", ms=3, lw=1.2, color=S.UC, label="U0 (strip above)")
    ax.plot(DEG, G[:, 1, -1], "o-", ms=3, lw=1.2, color=S.VC, label="V0 (strip below)")
    ax2 = ax.twinx()
    ax2.bar(DEG, a_bin, width=4.6, color=S.K2C, alpha=0.25, label="a_m of the example cloud")
    ax2.set_ylim(0, 1.0); ax2.set_yticks([]); ax2.minorticks_off()
    ax.set_xlim(0, 360); ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_xlabel("start angle θ around the wire  [deg]"); ax.set_ylabel("one-ion signal at 7 µs  [e]")
    ax.axvspan(180, 360, color=S.VC, alpha=0.05)
    ax.set_title("(b) table: one ion's signal vs its angle (7 µs)", fontsize=10.5, loc="left")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.set_ylim(0.035, 0.235)
    ax.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, 0.875), fontsize=8.0)
    ym = 0.5 * (G[:, 0, -1].max() + G[:, 0, -1].min())
    ax.text(90, ym, "ion starts above\nthe wire (→ U)", ha="center", va="center", fontsize=8.3, color=S.UC)
    ax.text(270, ym, "ion starts below\nthe wire (→ V)", ha="center", va="center", fontsize=8.3, color=S.VC)
    atl(ax, x=0.355)
    ax = fig.add_subplot(gs[2])
    for side, c in ((0, S.UC), (1, S.VC)):
        ax.plot(T, full[side], color=S.INK, lw=2.6, label="ion by ion (60 lookups)" if side == 0 else None)
        ax.plot(T, binned[side], color=c, lw=1.5, ls="--", label=("72 bins at r_eff: Σ a_m G(θ_m)" if side == 0 else None))
    logx(ax); ax.set_ylabel("induced charge  [e per ion]")
    atl(ax); ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8.3)
    ax.text(0.97, 0.05, "at 7 µs vs ion by ion:\nU0 %+.2f %%, V0 %+.2f %%" % (100 * out["U0"]["binned_rel"], 100 * out["V0"]["binned_rel"]),
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5, color=S.INK2)
    ax.text(0.55, 0.55, "upper curve: U0\nlower curve: V0", transform=ax.transAxes, ha="right", fontsize=8.3, color=S.INK2)
    ax.set_title("(c) cloud signal from the 72 weighted bins", fontsize=10.5, loc="left")
    S.save(fig, "steps_2_bins")

    # ------------------------------------------------------------------ step 3
    fig = plt.figure(figsize=(14.6, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.05, 1.05], wspace=0.42, left=0.04, right=0.99, bottom=0.15, top=0.89)
    ax = fig.add_subplot(gs[0])
    pats = [("1", np.ones(M), 1.0), ("cos θ", np.cos(TH), mo["C1"]), ("sin θ", np.sin(TH), mo["S1"]),
            ("cos 2θ", np.cos(2 * TH), mo["C2"]), ("sin 2θ", np.sin(2 * TH), mo["S2"]), ("up/down s⊥", sp / np.abs(sp).max(), beta)]
    names = ["1", "C₁", "S₁", "C₂", "S₂", "β"]
    for i, ((pn, p, cval), lab) in enumerate(zip(pats, names)):
        y0 = -2.6 * i
        ax.axhline(y0, color=S.GRID, lw=0.6)
        ax.plot(DEG, y0 + (p - 0.4 if i == 0 else p), color=S.INK, lw=1.4)
        ax.text(-12, y0, pn, ha="right", va="center", fontsize=9)
        ax.text(372, y0, f"× {lab} = {cval:+.2f}" if i else "× 1", ha="left", va="center", fontsize=8.5,
                color=S.K2C if i else S.INK2)
    ax.set_xlim(0, 360); ax.set_xticks([0, 90, 180, 270, 360]); ax.set_yticks([]); ax.minorticks_off()
    ax.set_ylim(-2.6 * 5 - 1.4, 1.4)
    ax.set_xlabel("θ  [deg]")
    ax.set_title("(a) six fixed patterns; the cloud sets their weights", fontsize=10.5, loc="left", x=-0.12)
    ax = fig.add_subplot(gs[1])
    ax.bar(DEG, a_bin * M, width=4.6, color="#D9DCE0", label="a_m of the cloud (72 bins)")
    for lab, a, ls, col in (("ring only", series(0, False), ":", GREY), ("+ C₁, S₁", series(1, False), "--", S.VC),
                            ("+ C₂, S₂", series(2, False), "-.", S.UC), ("+ up/down: K2A", a_k2a, "-", S.K2C)):
        ax.plot(DEG, a * M, ls=ls, color=col, lw=1.8, label=lab)
    ax.axhline(0, color=S.MUTED, lw=0.7)
    ax.set_xlim(0, 360); ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_xlabel("θ  [deg]"); ax.set_ylabel("weight × 72  (1 = uniform)")
    ax.set_ylim(-3.2, 21); atl(ax)
    ax.legend(fontsize=8.0, loc="upper right")
    ax.set_title("(b) the series replaces the 72 bin weights", fontsize=10.5, loc="left")
    # (c) why: one ion's signal vs angle is smooth -> only the cloud's low harmonics matter
    ax = fig.add_subplot(gs[2])
    def proj(g, nmax):
        B = np.array([np.ones(M)] + [f(n * TH) for n in range(1, nmax + 1) for f in (np.cos, np.sin)]).T
        cfit, *_ = np.linalg.lstsq(B, g, rcond=None)
        return B @ cfit
    for side, c, nm in ((0, S.UC, "U0"), (1, S.VC, "V0")):
        g = G[:, side, -1]
        ax.plot(DEG, g, "o", ms=3.2, color=c, label=f"table: {nm} signal of one ion, 7 µs")
        ax.plot(DEG, proj(g, 2), "-", color=S.INK, lw=1.0, label="harmonics n ≤ 2 of it" if side == 0 else None)
        out[f"{nm}_G7us_n2_maxdev_rel"] = float(np.max(np.abs(g - proj(g, 2))) / g.max())
    ax.axvspan(180, 360, color=S.VC, alpha=0.05)
    ax.set_xlim(0, 360); ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_xlabel("start angle θ  [deg]"); ax.set_ylabel("one-ion signal at 7 µs  [e]")
    ax.set_ylim(0.03, 0.25)
    atl(ax); ax.legend(fontsize=8.0, loc="upper left", bbox_to_anchor=(0.0, 0.88))
    ax.set_title("(c) why a few terms suffice", fontsize=10.5, loc="left")
    S.save(fig, "steps_3_fourier")

    # ------------------------------------------------------------------ step 4
    fig = plt.figure(figsize=(14.6, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.0, 1.0], wspace=0.32, left=0.04, right=0.99, bottom=0.15, top=0.89)
    ax = fig.add_subplot(gs[0])
    cmap = plt.get_cmap("twilight_shifted")
    for m in range(M):
        ax.plot(T, G[m, 0], color=cmap(m / M), lw=0.9)
    logx(ax); ax.set_ylabel("U0 induced charge, one ion  [e]")
    sc = cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 360))
    cb = fig.colorbar(sc, ax=ax, pad=0.01, fraction=0.05, ticks=[0, 90, 180, 270, 360]); cb.set_label("start angle θ  [deg]", fontsize=9)
    ax.set_title("(a) the 72 table signals at one radius (U0)", fontsize=10.5, loc="left")
    atl(ax)
    sty = {"K₀": ("-", S.INK), "Kc1": ("--", S.VC), "Ks1": ("-", S.VC), "Kc2": ("--", S.UC), "Ks2": ("-", S.UC), "K_A": ("-", S.K2C)}
    lab = {"K₀": "K₀ = (1/72) Σ G", "Kc1": "Kc₁ = (2/72) Σ cos θ_m G", "Ks1": "Ks₁ = (2/72) Σ sin θ_m G",
           "Kc2": "Kc₂ = (2/72) Σ cos 2θ_m G", "Ks2": "Ks₂ = (2/72) Σ sin 2θ_m G", "K_A": "K_A = Σ s⊥_m G"}
    for k, (side, nm) in enumerate(((0, "U0"), (1, "V0"))):
        ax = fig.add_subplot(gs[1 + k])
        for kk in K:
            ls, c = sty[kk]
            ax.plot(T, K[kk][side], ls=ls, color=c, lw=1.7 if kk != "K₀" else 2.4, label=lab[kk])
        ax.axhline(0, color=S.MUTED, lw=0.6)
        logx(ax); ax.set_ylabel("kernel value  [e]")
        ax.set_title(f"({'bc'[k]}) the six K2A kernels, {nm}", fontsize=10.5, loc="left")
        atl(ax)
        if k == 0:
            ax.legend(fontsize=7.8, loc="upper left", bbox_to_anchor=(0.0, 0.88))
    S.save(fig, "steps_4_kernels")

    # ------------------------------------------------------------------ step 5
    fig = plt.figure(figsize=(14.6, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.0], wspace=0.3, left=0.05, right=0.99, bottom=0.2, top=0.89)
    ax = fig.add_subplot(gs[0])
    keys = list(K)
    xl = ["1·K₀", "C₁·Kc₁", "S₁·Ks₁", "C₂·Kc₂", "S₂·Ks₂", "β·K_A"]
    wd = 0.38
    for side, c, dx in ((0, S.UC, -wd / 2), (1, S.VC, wd / 2)):
        cum = 0.0
        for i, kk in enumerate(keys):
            v = coef[kk] * K[kk][side, -1]
            ax.bar(i + dx, v, bottom=cum, width=wd, color=c, alpha=0.85, edgecolor="white", lw=0.8,
                   label=("U0 (above)" if side == 0 else "V0 (below)") if i == 0 else None)
            ax.text(i + dx, max(cum, cum + v) + 0.002, f"{v:+.4f}", rotation=90, ha="center", va="bottom", fontsize=6.8, color=S.INK2)
            cum += v
        ax.bar(len(keys) + dx, cum, width=wd, color=c, alpha=0.45, edgecolor=c, lw=1.0)
        ax.text(len(keys) + dx, cum + 0.004, f"{cum:.4f}", rotation=90, ha="center", va="bottom", fontsize=6.8, color=S.INK2)
        ax.plot([len(keys) + dx - wd / 2, len(keys) + dx + wd / 2], [full[side, -1]] * 2, color=S.INK, lw=2.2,
                label="ion by ion" if side == 0 else None)
    ax.axhline(0, color=S.MUTED, lw=0.7)
    ax.set_xticks(range(len(keys) + 1)); ax.set_xticklabels(xl + ["sum"], fontsize=8.8)
    ax.minorticks_off(); ax.tick_params(axis="x", which="both", top=False)
    ax.set_ylabel("contribution at 7 µs  [e per ion]")
    ax.set_ylim(0, 0.25); atl(ax)
    ax.legend(fontsize=8.3, loc="upper left", bbox_to_anchor=(0.5, 1.0))
    ax.set_title("(a) weight × kernel, term by term (7 µs)", fontsize=10.5, loc="left")
    parts = [("ring only", 0), ("+ C₁, S₁", 2), ("+ C₂, S₂", 4), ("+ up/down: K2A", 5)]
    stl = [(":", GREY), ("--", S.VC), ("-.", S.UC), ("-", S.K2C)]
    for k, (side, nm) in enumerate(((0, "U0 (strip above)"), (1, "V0 (strip below)"))):
        ax = fig.add_subplot(gs[1 + k])
        ax.plot(T, full[side], color=S.INK, lw=2.6, label="ion by ion (60 ions)")
        txt = []
        for (pl, upto), (ls, c) in zip(parts, stl):
            q = sum(coef[kk] * K[kk][side] for kk in keys[:upto + 1])
            ax.plot(T, q, ls=ls, color=c, lw=1.7, label=pl)
            txt.append(f"{pl:<16s}{100 * (q[-1] / full[side, -1] - 1):+7.1f} %")
        logx(ax); ax.set_ylabel("induced charge  [e per ion]")
        ax.set_title(f"({'bc'[k]}) {nm}: partial sums", fontsize=10.5, loc="left")
        atl(ax)
        if k == 0:
            ax.legend(fontsize=7.8, loc="upper left", bbox_to_anchor=(0.0, 0.88))
        ax.text(0.97, 0.04, "at 7 µs vs ion by ion:\n" + "\n".join(txt), transform=ax.transAxes, ha="right", va="bottom",
                fontsize=7.6, family="DejaVu Sans Mono", color=S.INK2)
    S.save(fig, "steps_5_eval")

    json.dump(out, open(SI.OUT / "steps.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
