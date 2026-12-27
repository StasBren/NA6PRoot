"""Model D (measured Penning strength + photons) against A. usage: model_d_analysis.py CAMP_A_DIR CAMP_D_DIR OUTDIR"""
import sys, os, csv, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "primary-lut"))
try: from atlas_style import style, plt
except ImportError: from event_display import style, plt
style(11.)
a, dd, out = sys.argv[1:4]; rng = np.random.default_rng(11)
def load(src, m):
    done = sorted({int(l.split()[1]) for l in open(f"{src}/status.txt") if l.split()[0] == m and l.split()[2] == "0"})
    r = [x for c in done for x in csv.DictReader(open(f"{src}/{m}_{c}_events.csv"))]
    d = {k: np.array([float(x[k]) for x in r]) for k in r[0] if k != "mode"}
    assert (d["check"] == 0).all() and (d["ok"] == 1).all() and (d["crossed_wire"] == 0).all() and (d["out_of_gas"] == 0).all(); return d
M = [("A", "A: LUT2 physics", "k", load(a, "reference")), ("Dh", "D, photon yield × 0.5", "#8DB4D9", load(dd, "Dh")), ("D1", "D: measured Penning + photons", "#D7191C", load(dd, "D1")), ("D2", "D, photon yield × 2", "#7B3294", load(dd, "D2"))]
S = {}
for k, l, c, d in M:
    q = d["ions"]; g = q >= 256; s = d["sd"][g]; n = len(q); sv = np.sign(d["v_mm"]); opp = np.where(q > 0, .5 * (1 - sv * d["A"]), 0)
    d["opp"], d["g"] = opp, g; f = lambda i: (opp[i] * q[i]).sum() / q[i].sum(); b = lambda F: float(np.std([F(rng.integers(0, n, n)) for _ in range(2000)]))
    S[k] = dict(n=n, n256=int(g.sum()), zero=float((q == 0).mean()), mean_ions=q.mean(), mean_ions_err=q.std() / n**.5, sd_median=np.median(s), sd_max=s.max(), **{f"n_gt{t}": int((s > t).sum()) for t in (20, 30, 45, 60)}, opposite=f(np.arange(n)), opposite_err=b(f), absA_gt09=float((abs(d["A"][g]) > .9).mean()))
    if k != "A":
        p = np.nan_to_num(d["photon_frac"]); dA = np.nan_to_num(np.where(q > 0, sv * d["direct_A"], 0)); o0 = np.where(q > 0, .5 * (1 - dA), 0); qd = d["direct_ions"]
        h = lambda i: (opp[i] * q[i]).sum() / q[i].sum() - (o0[i] * qd[i]).sum() / qd[i].sum(); z = abs(d["A"] - d["direct_A"])[g]
        d["dA"] = z; S[k].update(photon_charge=(p * q).sum() / q.sum(), photon_charge_err=b(lambda i: (p[i] * q[i]).sum() / q[i].sum()), opposite_from_photons=h(np.arange(n)), opposite_from_photons_err=b(h), dA_gt01=float((z > .1).mean()), n_dA_gt01=int((z > .1).sum()), dA_rms=float(np.sqrt((z**2).mean())), r_all=float((d["penning"] + d["photo_penning"] + d["photoion"]).sum() / d["exc_high"].sum()))
json.dump(S, open(f"{out}/model_d_summary.json", "w"), indent=1, default=float)
fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.7)); fig.subplots_adjust(left=.055, right=.99, wspace=.25, top=.83, bottom=.13)
e = np.arange(5, 95, 2.5)
for k, l, c, d in M:
    s = d["sd"][d["g"]]; ax[0].hist(s, e, histtype="step", color=c, lw=1.6, weights=np.full(len(s), 1 / len(s)), label=f"{l}\n  N {len(s)}, median {np.median(s):.1f}°, > 30°: {(s>30).sum()} ({100*(s>30).mean():.1f}%)")
ax[0].set(yscale="log", ylim=(1e-3, 200), xlim=(5, max(60, max(S[k]["sd_max"] for k in S) + 5)), xlabel="angular SD of one avalanche [deg]", ylabel="fraction of avalanches / 2.5°"); ax[0].legend(fontsize=8.2, loc="upper right", labelspacing=.35)
for k, l, c, d in M:
    q = np.log10(d["ions"][d["g"]]); ax[1].hist(q, np.arange(2.4, 6.2, .2), histtype="step", color=c, lw=1.6, weights=np.full(len(q), 1 / len(q)), label=f'{l}: mean {S[k]["mean_ions"]/1e3:.1f} ± {S[k]["mean_ions_err"]/1e3:.1f} thousand')
ax[1].set(xlabel="log$_{10}$(ions in the avalanche)", ylabel="fraction of avalanches / 0.2", ylim=(0, ax[1].get_ylim()[1] * 1.35)); ax[1].legend(fontsize=8.2, loc="upper left")
for k, l, c, d in M[1:]:
    z = np.sort(d["dA"]); ax[2].step(z, 100 * (1 - np.arange(len(z)) / len(z)), c=c, lw=1.6, label=f"{l}: {100*S[k]['dA_gt01']:.0f}% above 0.1")
ax[2].set(ylabel="avalanches with a larger change [%]", xlim=(0, 1.2), yscale="log", ylim=(.1, 100)); ax[2].legend(fontsize=8.2)
ax[2].set_xlabel("|A(all ions) − A(without photon-born ions)|")
fig.text(.055, .94, "Photon effect at the measured Penning strength", fontsize=13, weight="bold")
fig.text(.055, .885, "Garfield++, one primary electron per avalanche, Ar/CO$_2$ 70:30, 760 Torr, 2100 V, 30 µm wire; 36 start positions; at least 256 ions (means include zeros)", fontsize=9.5, color="0.35")
fig.savefig(f"{out}/model_d.png", dpi=150)
for k in S: print(k, {x: round(float(y), 4) for x, y in S[k].items()})
Z = [(256, 3e4), (3e4, 1e5), (1e5, 1e8)]
for k, l, c, d in M: print(k, "by size n,>20,>30", [(int(m.sum()), int((d["sd"][m] > 20).sum()), int((d["sd"][m] > 30).sum())) for lo, hi in Z for m in [(d["ions"] >= lo) & (d["ions"] < hi)]], "by u n,>30", [(float(u), int((d["g"] & (d["u_mm"] == u)).sum()), int((d["sd"][d["g"] & (d["u_mm"] == u)] > 30).sum())) for u in np.unique(d["u_mm"])])
