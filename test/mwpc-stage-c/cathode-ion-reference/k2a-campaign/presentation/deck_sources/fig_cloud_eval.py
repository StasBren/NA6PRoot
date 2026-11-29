#!/usr/bin/env python3
"""How K2A evaluates a cloud: the (schematic) compact cloud 1 of the ten-numbers slide, its angular distribution and the
partial sums of the K2A series (ring, + n=1, + n=2, + hemisphere term), compared with the ion-by-ion signal, on the
U strip above and the V strip below. Same independent field/drift and frozen weighting LUT as the other figures."""
import json

import matplotlib.pyplot as plt
import numpy as np

import figs_cloud as FC
import style as S

M = 72
TH = (np.arange(M) + 0.5) * 2 * np.pi / M


def main():
    c1, _ = FC.make_clouds()                    # same seed as the ten-numbers slide
    r, th = c1
    mo = FC.moments(r, th)
    P_ = FC.Paths()
    D = np.array([0.0])
    full = P_.cloud(r, th, D)                                     # ion by ion
    node = np.array([P_.cloud(np.array([mo["r_eff"]]), np.array([t]), D)[:, 0] for t in TH])   # (72, 2, tau)
    sm = np.sign(np.sin(TH)); sp = sm - sm.mean()
    for n in (1, 2):
        for b in (np.cos(n * TH), np.sin(n * TH)):
            sp = sp - b * (sp @ b) / (b @ b)

    def series(nmax, hemi):
        a = np.ones(M)
        for n in range(1, nmax + 1):
            a = a + 2 * (mo[f"C{n}"] * np.cos(n * TH) + mo[f"S{n}"] * np.sin(n * TH))
        a = a / M
        if hemi:
            beta = (mo["A"] - a @ sm) / (sp @ sm); a = a + beta * sp
        return a

    parts = [("ring only (K₀)", series(0, False), ":", "#9AA0A6"), ("+ direction (C₁, S₁)", series(1, False), "--", S.VC),
             ("+ elongation (C₂, S₂)", series(2, False), "-.", S.UC), ("+ up/down term (A): K2A", series(2, True), "-", S.K2C)]
    fig = plt.figure(figsize=(14.6, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.95, 1.1, 1.1], wspace=0.3, left=0.05, right=0.99, bottom=0.15, top=0.88)
    # (a) angular distribution
    ax = fig.add_subplot(gs[0])
    deg = np.degrees(TH)
    hist, edges = np.histogram(np.degrees(th) % 360, bins=36, range=(0, 360))
    ax.bar(edges[:-1] + 5, hist / hist.sum() / 10.0, width=9.5, color="#D9DCE0", label="ions of the cloud (histogram)")
    for lab, a, ls, col in parts:
        ax.plot(deg, a / (2 * np.pi / M) * np.pi / 180, ls=ls, color=col, lw=1.8, label=lab)
    ax.axhline(0, color=S.MUTED, lw=0.7)
    ax.axvspan(180, 360, color=S.VC, alpha=0.05)
    ax.text(90, -0.004, "upper half → U", ha="center", fontsize=8.5, color=S.UC); ax.text(270, -0.004, "lower half → V", ha="center", fontsize=8.5, color=S.VC)
    ax.set_xlim(0, 360); ax.set_xticks([0, 90, 180, 270, 360])
    ax.set_xlabel("angle around the wire θ  [deg]"); ax.set_ylabel("fraction of ions per degree")
    ax.legend(fontsize=7.8, loc="upper right")
    ax.set_title("(a) the cloud's angular shape, term by term", fontsize=10.5, loc="left")
    # (b, c) signals
    t = FC.TAU[1:] / 1e3
    out = {}
    for k, (side, nm) in enumerate(((0, "U strip above the wire (U0)"), (1, "V strip below the wire (V0)"))):
        ax = fig.add_subplot(gs[1 + k])
        f = full[side, 0, 1:]
        ax.plot(t, f, color=S.S0C, lw=2.6, label="ion by ion (60 ions)")
        for lab, a, ls, col in parts:
            q = np.tensordot(a, node[:, side, 1:], axes=(0, 0))
            ax.plot(t, q, ls=ls, color=col, lw=1.7, label=lab)
            out.setdefault(nm, {})[lab] = float(q[-1] / f[-1] - 1)
        ax.set_xscale("log"); ax.set_xlim(1e-3, 7.0)
        ax.set_xticks([1e-3, 1e-2, 1e-1, 1]); ax.set_xticklabels(["1 ns", "10 ns", "100 ns", "1 µs"])
        ax.set_xlabel("time after the avalanche (0–7 µs)"); ax.set_ylabel("induced charge per ion  [e]")
        ax.set_title(f"({'bc'[k]}) {nm}", fontsize=10.5, loc="left")
        if k == 0:
            ax.legend(fontsize=7.8, loc="upper left")
        txt = "\n".join(f"{lab.split(':')[0]:<26s} {100 * v:+6.1f} %" for lab, v in out[nm].items())
        ax.text(0.97, 0.04, "at 7 µs vs ion by ion:\n" + txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.6,
                family="DejaVu Sans Mono", color=S.INK2)
    S.save(fig, "cloud_eval")
    json.dump({"moments": mo, "at_7us_rel": out}, open(FC.SI.OUT / "cloud_eval.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
