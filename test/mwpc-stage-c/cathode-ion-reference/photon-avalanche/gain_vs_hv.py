"""Gain against anode voltage for models A, B, C and the preliminary measured values. usage: gain_vs_hv.py HVDIR CAMPDIR OUTDIR"""
import sys, os, csv, glob, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "primary-lut"))
from atlas_style import style, plt
style(11.); hv, camp, out = sys.argv[1:4]; rng = np.random.default_rng(3)
MEAS = {1950: 28e3, 2000: 70e3, 2050: 130e3}   # preliminary, quoted by the group on 28 Dec 2026; no errors or conditions given
M = [("reference", "A: Penning 0.57 (LUT2)", "k", "o"), ("cascade", "B: detailed de-excitation", "#2B5BA8", "s"), ("photons", "C: B + photons", "#D7191C", "D")]
def load(fs):
    r = [x for f in fs for x in csv.DictReader(open(f))]; assert r and all(int(x["check"]) == 0 and int(x["ok"]) == 1 for x in r)
    return {k: np.array([float(x[k]) for x in r]) for k in ("ions", "sd", "photon_frac")}
ok = {tuple(l.split()[:3]) for l in open(f"{hv}/status.txt") if l.split()[3] == "0"}
def files(m, V): return glob.glob(f"{camp}/{m}_[0-9]_events.csv") if V == 2100 else [f"{hv}/{m}_{V}_{c}_events.csv" for c in range(9) if (m, str(V), str(c)) in ok]
R = {}
for m, *_ in M:
    for V in (1950, 2000, 2050, 2100):
        d = load(files(m, V)); q = d["ions"]; g = q >= 256; b = rng.integers(0, len(q), (2000, len(q)))
        R[f"{m} {V}"] = dict(n=len(q), mean=q.mean(), err=q[b].mean(1).std(), survivors=q[q > 0].mean(), n256=int(g.sum()), gt20=int((d["sd"][g] > 20).sum()), gt30=int((d["sd"][g] > 30).sum()), photon_charge=float((np.nan_to_num(d["photon_frac"]) * q).sum() / q.sum()))
fig, ax = plt.subplots(1, 2, figsize=(12, 5)); fig.subplots_adjust(left=.075, right=.985, wspace=.24, top=.84, bottom=.13); v0 = np.array([1950, 2000, 2050, 2100])
for a in ax:
    for k, (m, l, c, mk) in enumerate(M):
        y = np.array([R[f"{m} {V}"]["mean"] for V in v0]); e = np.array([R[f"{m} {V}"]["err"] for V in v0]); w = 1 / (e / y)
        p, cov = np.polyfit(v0 - 2000, np.log(y), 1, w=w, cov="unscaled"); R[f"{m} doubling_V"] = [np.log(2) / p[0], np.log(2) / p[0]**2 * cov[0, 0]**.5]
        if a is ax[0]: a.errorbar(v0, y, e, fmt=mk, c=c, ms=6, label=f"{l}: doubles every {np.log(2)/p[0]:.0f} V"); a.plot(v0, np.exp(np.polyval(p, v0 - 2000)), c=c, lw=1)
        else:
            z = np.array([MEAS[V] for V in v0[:3]]); a.errorbar(v0[:3] + 2 * (k - 1), z / y[:3], z * e[:3] / y[:3]**2, fmt=mk + "-", c=c, ms=6, lw=1, label=l)
vm = np.array(list(MEAS)); ym = np.array(list(MEAS.values())); s = np.polyfit(vm, np.log(ym), 1)[0]; R["measured doubling_V"] = np.log(2) / s
ax[0].plot(vm, ym, "*", c="#E68A00", mec="k", ms=15, label=f"measured, preliminary: doubles every {np.log(2)/s:.0f} V", zorder=5)
ax[0].set(yscale="log", xlabel="anode voltage [V]", ylabel="gas gain (mean ions per primary electron)", xlim=(1930, 2120), ylim=(5e3, 6e5)); ax[0].legend(fontsize=9, loc="upper left")
ax[1].axhline(1, c="0.5", lw=1, ls="--"); ax[1].set(xlabel="anode voltage [V]", ylabel="measured gain / simulated gain", xlim=(1930, 2070), ylim=(0, 7)); ax[1].legend(fontsize=9, loc="upper left")
fig.text(.075, .94, "Gas gain against anode voltage", fontsize=13, weight="bold")
fig.text(.075, .89, "Garfield++, 3+3 mm cell, 3 mm pitch, 30 µm wire, Ar/CO$_2$ 70:30, 760 Torr, 20 °C; 36 start positions; statistical errors; the measured points have no quoted error", fontsize=9, color="0.35")
fig.savefig(f"{out}/gain_vs_hv.png", dpi=150); json.dump(R, open(f"{out}/gain_vs_hv.json", "w"), indent=1, default=float)
for k, x in R.items(): print(k, {a: round(float(b), 3) for a, b in x.items()} if isinstance(x, dict) else x)
