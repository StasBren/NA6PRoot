#!/usr/bin/env python3
"""Worked example: one primary electron -> (planned primary LUT draw) -> ten numbers -> K2A table lookup -> strips.

The drawn record is the schematic compact cloud of the ten-numbers slide (typical of archived 2100 V clouds); the
primary-LUT itself does not exist yet (planned). Strip signals: the K2A formula evaluated with the independent
field/drift + frozen weighting LUT at the cloud's exact r_eff and D (no table interpolation), as the other figures.

worked_primary : (a) primary start, its LUT cell (0.1 x 0.2 mm grid), electron field line to wire 0; (b) zoom: cloud
worked_topview : U and V strip planes seen from above: cloud position, strips 6-8, D for each strip
worked_lookup  : (a) six kernels read for strip U7 (D = +0.5 mm); (b) weight x kernel, the sum, vs ion by ion
worked_signals : induced charge on U6-U8 and V6-V8 vs clock time, N = 6 fC, t = 40 ns, incl. prompt electron step
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle

import figs_cloud as FC
import fig_steps as FS
import single_ion as SI
import style as S

P = 1.7
U0, V0, W0, T0 = 0.33, 0.87, 12.35, 2.0            # primary (mm, ns)
DW, DELAY, NFC = 0.05, 38.0, 6.0                    # drawn record
WC, TC = W0 + DW, T0 + DELAY                         # cloud: w = 12.40 mm, t = 40 ns
DU = WC - 7 * P                                      # = +0.50 mm from the centre of U7 (and V7, since u = 0)
STR = {6: DU + P, 7: DU, 8: DU - P}                  # D used for strips 6, 7, 8
M = 72
TH = (np.arange(M) + 0.5) * 2 * np.pi / M
GREY = "#9AA0A6"


def field_line(u, v, ds=0.004, nmax=20000):
    pts = [(u, v)]
    for _ in range(nmax):
        eu, ev = SI.efield(u, v); e = np.hypot(eu, ev)
        u, v = u - ds * eu / e, v - ds * ev / e                 # electron: against E
        r = np.hypot(u, v)
        if r < 0.2:
            ds = 0.0005
        if r < FC.RW * 1e-3:
            break
        pts.append((u, v))
    return np.array(pts)


def main():
    c1, _ = FC.make_clouds()
    r, th = c1
    mo = FC.moments(r, th)
    sm, sp = FS.hemi_basis()
    a = (1 + 2 * sum(mo[f"C{n}"] * np.cos(n * TH) + mo[f"S{n}"] * np.sin(n * TH) for n in (1, 2))) / M
    beta = float((mo["A"] - a @ sm) / (sp @ sm)); a = a + beta * sp
    P_ = FC.Paths()
    D = np.array([STR[6], STR[7], STR[8]])
    G = np.array([P_.cloud(np.array([mo["r_eff"]]), np.array([t]), D) for t in TH])           # (72, 2, 3, tau) rel.
    G0 = np.array([P_.phi(mo["r_eff"], t, D)[:, :, 0] for t in TH])                           # (72, 2, 3) prompt
    full = P_.cloud(r, th, D[1:2])[:, 0]                                                       # ion by ion, D = 0.5
    T = FC.TAU
    K = {"K₀": G.mean(0)}
    for n in (1, 2):
        K[f"Kc{n}"] = (2 / M) * np.tensordot(np.cos(n * TH), G, axes=(0, 0))
        K[f"Ks{n}"] = (2 / M) * np.tensordot(np.sin(n * TH), G, axes=(0, 0))
    K["K_A"] = np.tensordot(sp, G, axes=(0, 0))
    coef = {"K₀": 1.0, "Kc1": mo["C1"], "Ks1": mo["S1"], "Kc2": mo["C2"], "Ks2": mo["S2"], "K_A": beta}
    Q = sum(coef[k] * K[k] for k in K)                                                         # (2, 3, tau) per ion
    prompt = np.tensordot(a, G0, axes=(0, 0))                                                  # (2, 3)
    out = {"primary": [U0, V0, W0, T0], "cloud_w": WC, "cloud_t": TC, "N_fC": NFC, "D": STR, "coef": coef,
           "U7_kernels_7us": {k: float(K[k][0, 1, -1]) for k in K}, "prompt_per_ion": prompt.tolist(),
           "fC_7us": {f"{'UV'[s]}{n}": float(NFC * (Q[s, j, -1] + prompt[s, j])) for s in (0, 1) for j, n in enumerate((6, 7, 8))},
           "U7_ion_by_ion_7us": float(full[0, -1]), "U7_k2a_7us": float(Q[0, 1, -1])}

    # ------------------------------------------------------------------ (1) primary and its cell
    fig = plt.figure(figsize=(10.8, 5.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.05, left=0.05, right=0.99, bottom=0.13, top=0.9)
    ax = fig.add_subplot(gs[0])
    ax.axhspan(3.0, 3.15, color=S.UC, lw=0); ax.axhspan(-3.15, -3.0, color=S.VC, lw=0)
    for x in np.arange(-1.5, 1.5001, 0.1):
        ax.plot([x, x], [-3, 3], color=S.GRID, lw=0.35, zorder=0)
    for y in np.arange(-3.0, 3.0001, 0.2):
        ax.plot([-1.5, 1.5], [y, y], color=S.GRID, lw=0.35, zorder=0)
    iu, iv = int(np.floor((U0 + 1.5) / 0.1)), int(np.floor((V0 + 3.0) / 0.2))
    ax.add_patch(Rectangle((-1.5 + 0.1 * iu, -3 + 0.2 * iv), 0.1, 0.2, color=S.K2C, alpha=0.85, lw=0, zorder=1))
    fl = field_line(U0, V0)
    ax.plot(fl[:, 0], fl[:, 1], color=S.GREEN, lw=1.6, zorder=3, label="electron path to the wire (field line)")
    ax.plot([U0], [V0], "*", ms=13, color=S.GREEN, mec="white", zorder=4, label="primary electron (from Heed)")
    ax.plot([0], [0], "o", ms=7, color=S.INK, zorder=4)
    ax.text(0.06, -0.12, "wire 0", fontsize=9, va="top")
    ax.annotate(f"cell ({iu}, {iv})", xy=(-1.5 + 0.1 * iu + 0.1, -3 + 0.2 * iv + 0.1), xytext=(-1.4, 1.75), fontsize=9.5,
                color=S.K2C, arrowprops=dict(arrowstyle="-|>", color=S.K2C, lw=0.9))
    ax.text(-1.45, 3.3, "U cathode", color=S.UC, fontsize=9); ax.text(-1.45, -3.3, "V cathode", color=S.VC, fontsize=9, va="top")
    ax.set_xlim(-1.55, 1.55); ax.set_ylim(-3.6, 3.6); ax.set_aspect("equal")
    ax.set_xlabel("u − 3k, across the wires  [mm]"); ax.set_ylabel("v  [mm]")
    ax.set_anchor("W")
    ax.legend(loc="upper left", fontsize=8.3, bbox_to_anchor=(1.02, 0.62), borderaxespad=0)
    ax.set_title("(a) the primary and its cell (grid: 0.1 mm × 0.2 mm, 30 × 30 per wire)", fontsize=10.5, loc="left")
    FS.atl(ax, x=1.03, y=0.98)
    ax.text(1.03, 0.80, f"start: u = {U0:+.2f} mm, v = {V0:+.2f} mm\nw = {W0:.2f} mm, t₀ = {T0:.0f} ns\n→ nearest wire 0, cell ({iu}, {iv})",
            transform=ax.transAxes, fontsize=9, va="top", color=S.INK2)
    ax = fig.add_subplot(gs[1])
    ax.add_patch(Circle((0, 0), FC.RW, color=GREY, zorder=1))
    ax.text(0, 0, "anode\n30 µm", ha="center", va="center", fontsize=8, color="white")
    m = np.hypot(fl[:, 0], fl[:, 1]) < 0.06
    ax.plot(fl[m, 0] * 1e3, fl[m, 1] * 1e3, color=S.GREEN, lw=1.6, zorder=3)
    ax.plot(r * np.cos(th), r * np.sin(th), "o", ms=3.6, color=S.K2C, alpha=0.7, zorder=4, label="ion cloud of the drawn record")
    ax.add_patch(Circle((0, 0), mo["r_eff"], fill=False, ls="--", lw=1.0, color=S.INK, zorder=2))
    ax.annotate("", xy=(30 * mo["C1"], 30 * mo["S1"]), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=S.INK, lw=1.5), zorder=5)
    ax.set_xlim(-45, 45); ax.set_ylim(-45, 45); ax.set_aspect("equal")
    ax.set_xlabel("u − 3k  [µm]"); ax.set_ylabel("v  [µm]")
    ax.set_title("(b) zoom on wire 0: the avalanche's ion cloud", fontsize=10.5, loc="left")
    ax.text(0.03, 0.03, f"r_eff = {mo['r_eff']:.1f} µm (dashed), direction (C₁, S₁) = ({mo['C1']:.2f}, {mo['S1']:.2f}) (arrow)",
            transform=ax.transAxes, fontsize=8.3, color=S.INK2)
    ax.legend(loc="upper right", fontsize=8.3)
    S.save(fig, "worked_primary")

    # ------------------------------------------------------------------ (2) top view: strips and D
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.9), gridspec_kw={"wspace": 0.25, "left": 0.06, "right": 0.99, "bottom": 0.13, "top": 0.9})
    for k, (ax, nm, sg, c) in enumerate(((axs[0], "U", -1, S.UC), (axs[1], "V", +1, S.VC))):
        uu = np.array([-3.8, 3.8])
        for kk in (-1, 0, 1):
            ax.axvline(3 * kk, color=S.K2C if kk == 0 else GREY, lw=1.4, zorder=1)
        for n in range(5, 10):
            lo = (n - 0.5) * P
            ax.plot(uu, lo - sg * 0.1 * uu, color=c, lw=1.0)               # strip edge: U = w - 0.1u -> w = U + 0.1u
            if n in (6, 7, 8):
                ax.plot(uu, n * P - sg * 0.1 * uu, color=c, lw=0.7, ls=":")
                ax.text(3.55, n * P - sg * 0.1 * 3.55, f"{nm}{n}", color=c, fontsize=9.5, va="center", ha="right",
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none"))
        ax.plot([0], [WC], "o", ms=9, color=S.K2C, zorder=5)
        ax.text(0.15, WC + 0.12, "cloud (w = 12.40 mm)", color=S.K2C, fontsize=9)
        if k == 0:
            ax.plot([U0], [W0], "*", ms=12, color=S.GREEN, mec="white", zorder=5)
            ax.text(U0 + 0.15, W0 - 0.35, "primary start\n(projected)", color=S.GREEN, fontsize=8.5)
        for j, (n, dx) in enumerate(((6, -1.35), (7, -0.45), (8, -0.9))):
            yc = n * P
            ax.annotate("", xy=(dx, WC), xytext=(dx, yc - sg * 0.1 * dx), arrowprops=dict(arrowstyle="<->", color=S.INK2, lw=1.0))
            ax.text(dx - 0.08, 0.5 * (WC + yc), f"D = {STR[n]:+.2f}", fontsize=8.3, ha="right", va="center", color=S.INK2,
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
        ax.set_xlim(-3.8, 3.8); ax.set_ylim(8.9, 15.2)
        ax.set_xlabel("u, across the wires  [mm]"); ax.set_ylabel("w, along the wires  [mm]")
        ax.set_title(f"({'ab'[k]}) {'upper' if k == 0 else 'lower'} cathode, {nm} strips seen from above "
                     f"({nm} = w {'−' if k == 0 else '+'} 0.1u)", fontsize=10.5, loc="left")
    FS.atl(axs[1], x=0.03, y=0.97)
    S.save(fig, "worked_topview")

    # ------------------------------------------------------------------ (3) lookup and mixing for U7
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.6), gridspec_kw={"wspace": 0.25, "left": 0.06, "right": 0.99, "bottom": 0.14, "top": 0.9})
    t = T[1:] / 1e3
    sty = {"K₀": ("-", S.INK), "Kc1": ("--", S.VC), "Ks1": ("-", S.VC), "Kc2": ("--", S.UC), "Ks2": ("-", S.UC), "K_A": ("-", S.K2C)}
    nmk = {"K₀": "K₀", "Kc1": "Kc₁", "Ks1": "Ks₁", "Kc2": "Kc₂", "Ks2": "Ks₂", "K_A": "K_A"}
    nmc = {"K₀": "1", "Kc1": "C₁", "Ks1": "S₁", "Kc2": "C₂", "Ks2": "S₂", "K_A": "β"}
    ax = axs[0]
    for kk in K:
        ls, c = sty[kk]; ax.plot(t, K[kk][0, 1, 1:], ls=ls, color=c, lw=2.2 if kk == "K₀" else 1.6, label=f"{nmk[kk]}: {K[kk][0, 1, -1]:+.4f} at 7 µs")
    ax.axhline(0, color=S.MUTED, lw=0.6)
    FS.logx(ax, "time after the avalanche τ"); ax.set_ylabel("kernel value  [e per ion]")
    ax.set_title("(a) read: the six stored kernels at (wire 0, r_eff, D = +0.50 mm)", fontsize=10.5, loc="left")
    FS.atl(ax); ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8.3)
    ax = axs[1]
    for kk in K:
        ls, c = sty[kk]; ax.plot(t, coef[kk] * K[kk][0, 1, 1:], ls=ls, color=c, lw=1.4, label=f"{nmc[kk]} × {nmk[kk]} ({nmc[kk]} = {coef[kk]:+.2f})")
    ax.plot(t, full[0, 1:], color=S.GREY if hasattr(S, "GREY") else GREY, lw=5, alpha=0.6, label="ion by ion (60 ions), for comparison")
    ax.plot(t, Q[0, 1, 1:], color=S.K2C, lw=2.0, label=f"sum = U7 per ion: {Q[0, 1, -1]:.4f} at 7 µs")
    ax.axhline(0, color=S.MUTED, lw=0.6)
    FS.logx(ax, "time after the avalanche τ"); ax.set_ylabel("contribution  [e per ion]")
    ax.set_title("(b) mix: weight each kernel by the cloud's numbers and add", fontsize=10.5, loc="left")
    FS.atl(ax); ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8.0)
    S.save(fig, "worked_lookup")

    # ------------------------------------------------------------------ (4) scale, shift: strip signals
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 4.6), gridspec_kw={"wspace": 0.25, "left": 0.06, "right": 0.99, "bottom": 0.14, "top": 0.9})
    clock = np.r_[np.geomspace(10, TC - 1e-6, 40), TC + T]            # ns
    for s, (ax, nm, c) in enumerate(((axs[0], "U", S.UC), (axs[1], "V", S.VC))):
        for j, (n, ls) in enumerate(((6, ":"), (7, "-"), (8, "--"))):
            q = np.r_[np.zeros(40), NFC * (Q[s, j] + prompt[s, j])]
            ax.plot(clock / 1e3, q, ls=ls, color=c, lw=2.2 if n == 7 else 1.6, label=f"{nm}{n} (D = {STR[n]:+.2f} mm): {q[-1]:.2f} fC at 7.04 µs")
        ax.axvline(TC / 1e3, color=S.K2C, lw=1.0, ls="--")
        ax.text(TC / 1e3 * 1.08, 0.02, "cloud time t = 40 ns:\nprompt electron step,\nthen the ions' signal",
                transform=ax.get_xaxis_transform(), fontsize=8.3, color=S.K2C, va="bottom")
        ax.set_xscale("log"); ax.set_xlim(0.01, 7.2)
        ax.set_xticks([0.01, 0.1, 1]); ax.set_xticklabels(["10 ns", "100 ns", "1 µs"])
        ax.set_xlabel("clock time (event time)"); ax.set_ylabel("induced charge on the strip  [fC]")
        ax.set_ylim(0, 1.25 if s == 0 else 0.42)
        ax.set_title(f"({'ab'[s]}) {nm} strips: N × mix, shifted by t", fontsize=10.5, loc="left")
        FS.atl(ax); ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=8.3)
    S.save(fig, "worked_signals")
    json.dump(out, open(SI.OUT / "worked.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
