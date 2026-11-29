#!/usr/bin/env python3
"""Cloud maps of a typical event (0219) and the two wire-domain refusals (0664, 0599) from the preflight moments:
each cloud at (its wire's u = 3k mm, its U-strip-frame position D_U), area ~ charge; red = on a table wire (-1, 0, +1),
black = on wires 2, 3 (no table). Track u in the cell = u_in - patch_shift (frame metadata)."""
import csv, glob, json
import numpy as np, matplotlib.pyplot as plt
import style as S
PF = "/home/claude/pres/data/upload_20261128_143502/preflight/moments_nonsealed"
INFO = {"0219": "typical: 20 clouds, 163 fC\nall on wire 0 → evaluated, PASS",
        "0664": "736 clouds, 5006 fC (31× more)\nwires 0–3 → refused (78 % of charge off-table)",
        "0599": "375 clouds, 2887 fC (18× more)\nwires 0–3 → refused (50 % of charge off-table)"}
TH = {"0219": (2.4, -1.0), "0664": (2.0, -4.3), "0599": (11.9, -2.9)}
fig, axs = plt.subplots(1, 3, figsize=(14.5, 5.4), sharey=False, gridspec_kw={"wspace": 0.25})
rng = np.random.default_rng(0)
for ax, slot in zip(axs, ("0219", "0664", "0599")):
    f = glob.glob(f"{PF}/chunk_*/muon_{slot}.moments.csv")[0]; fr = json.load(open(f + ".frame.json"))
    R = list(csv.DictReader(open(f)))
    k = np.array([int(r["wire"]) for r in R]); N = np.array([float(r["N_fC"]) for r in R]); D = np.array([float(r["D_U_mm"]) for r in R])
    u = 3.0 * k + rng.uniform(-0.6, 0.6, len(k))
    for kk in range(-4, 5):
        ax.axvline(3 * kk, color=S.K2C if abs(kk) <= 1 else "#C9CED4", lw=1.0 if abs(kk) <= 1 else 0.8, zorder=0)
    ax.axvspan(-4.5, 4.5, color=S.K2C, alpha=0.05, zorder=0)
    tab = np.abs(k) <= 1
    ax.scatter(u[tab], D[tab], s=6 + 4 * N[tab], color=S.K2C, alpha=0.55, lw=0, label="cloud on a table wire (−1, 0, +1)")
    ax.scatter(u[~tab], D[~tab], s=6 + 4 * N[~tab], color=S.INK, alpha=0.55, lw=0, label="cloud on wire 2 or 3: no table")
    ut = fr["u_in_mm"] - 10 * fr["patch_shift_cm"]
    ax.axvline(ut, color=S.UC, ls="--", lw=1.4, zorder=1)
    ax.text(ut + 0.2, ax.get_ylim()[1] if False else 0, "", fontsize=1)
    ax.set_xlim(-13.5, 13.5)
    ax.set_xticks(3 * np.arange(-4, 5)); ax.set_xticklabels([f"{x:+d}" if x else "0" for x in range(-4, 5)])
    ax.set_xlabel("anode wire (3 mm apart; dots spread for visibility)"); ax.set_ylabel("position along the wire, D_U  [mm]")
    ax.set_title(f"muon {slot}: " + INFO[slot], fontsize=9.8, loc="left")
    lo, hi = D.min(), D.max(); pad = max(0.6, 0.25 * (hi - lo)); ax.set_ylim(lo - pad, hi + pad)
    ax.text(0.0, -0.2, f"muon crosses at u = {ut:+.1f} mm (blue dashed)\nincidence θ_u = {TH[slot][0]:.1f}°, θ_w = {TH[slot][1]:.1f}°\n→ the track itself spans only {6 * np.tan(np.radians(abs(TH[slot][0]))):.1f} mm in u",
            transform=ax.transAxes, fontsize=9, va="top", color=S.INK2)
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=S.K2C, ms=8, alpha=.6), Line2D([], [], marker="o", ls="", color=S.INK, ms=8, alpha=.6),
                    Line2D([], [], color=S.UC, ls="--")], labels=["cloud on a table wire (−1, 0, +1); area ∝ charge", "cloud on wire 2 or 3: no table entries", "where the muon itself crosses"],
           loc="lower center", ncol=3, fontsize=9.5, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.subplots_adjust(bottom=0.3)
S.save(fig, "event_maps")
