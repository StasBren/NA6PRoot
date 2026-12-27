"""Compare models A/B/C on the independent single-electron grid. usage: campaign_analysis.py CAMPDIR OUTDIR"""
import sys, os, glob, csv, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "primary-lut"))
try:
    from atlas_style import style, plt
except ImportError:
    from event_display import style, plt
style(11.)
src, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
M = [("reference", "A: effective Penning 0.57 (LUT2)", "k"), ("cascade", "B: explicit de-excitation", "#2B5BA8"), ("photons", "C: B + photon transport", "#D7191C")]
F = "u_mm v_mm ions electrons sd arc90 direct_sd direct_arc90 A direct_ions photon_frac far_photoion_frac far_transfer_frac n_far photoion photo_penning wire wire_ions other_wire_ions check ok crossed_wire out_of_gas".split()
def load(m):
    done = {l.split()[1] for l in open(f"{src}/status.txt") if l.split()[0] == m and l.split()[2] == "0"}  # finished jobs only
    r = [x for c in sorted(done, key=int) for x in csv.DictReader(open(f"{src}/{m}_{c}_events.csv"))]
    d = {k: np.array([float(x[k]) for x in r]) for k in F}
    assert (d["check"] == 0).all() and (d["ok"] == 1).all() and (d["crossed_wire"] == 0).all() and (d["out_of_gas"] == 0).all()
    d["opp"] = .5 * (1 - np.sign(d["v_mm"]) * d["A"]); return d
D = {m: load(m) for m, _, _ in M}
def wilson(k, n):
    if n == 0: return (np.nan,) * 3
    p, z = k / n, 1.; c = (p + z*z/2/n) / (1 + z*z/n); h = z * np.sqrt(p*(1-p)/n + z*z/4/n/n) / (1 + z*z/n); return p, max(0, p - c + h), max(0, c + h - p)
rng = np.random.default_rng(7)
def boot(f, n, B=1000): return float(np.std([f(rng.integers(0, n, n)) for _ in range(B)]))
S = {}
for m, _, _ in M:
    d = D[m]; g = d["ions"] >= 256; q = d["ions"]; n = len(q); s = d["sd"][g]
    o = lambda i: (d["opp"][i][q[i] > 0] * q[i][q[i] > 0]).sum() / q[i].sum()
    S[m] = dict(n=n, no_ions=float((q == 0).mean()), mean_ions=q.mean(), mean_ions_err=q.std() / n**.5, n256=int(g.sum()), sd_median=np.median(s), sd_mean=s.mean(), sd_p95=np.percentile(s, 95), sd_max=s.max(),
        direct_sd_median=np.median(d["direct_sd"][g]), direct_sd_max=np.nanmax(d["direct_sd"][g]), arc90_median=np.median(d["arc90"][g]), **{f"f_sd_gt{t}": float((s > t).mean()) for t in (20, 30, 45, 60)}, **{f"n_sd_gt{t}": int((s > t).sum()) for t in (20, 30, 45, 60)},
        absA_gt09=float((np.abs(d["A"][g]) > .9).mean()), opposite_charge=float(o(np.arange(n))), opposite_err=boot(o, n), photon_charge=float((d["photon_frac"] * q).sum() / q.sum()),
        photoion_charge=float((d["far_photoion_frac"] * q).sum() / q.sum()), transfer_charge=float((d["far_transfer_frac"] * q).sum() / q.sum()), photoion_per_1e5=float(1e5 * d["photoion"].sum() / q.sum()), far_per_1e5=float(1e5 * d["n_far"].sum() / q.sum()), other_wire=float(d["other_wire_ions"].sum() / q.sum()))
U = np.unique(D["photons"]["u_mm"]); S["by_u"] = {}
for m, _, _ in M:
    d = D[m]; g = d["ions"] >= 256; S["by_u"][m] = [dict(u=u, n=int((g & (d["u_mm"] == u)).sum()), gt20=int((d["sd"][g & (d["u_mm"] == u)] > 20).sum()), gt30=int((d["sd"][g & (d["u_mm"] == u)] > 30).sum()), med=float(np.median(d["sd"][g & (d["u_mm"] == u)])), opp=float((d["opp"] * d["ions"])[g & (d["u_mm"] == u)].sum() / d["ions"][g & (d["u_mm"] == u)].sum())) for u in U]
B = [256, 1e4, 3e4, 1e5, 2e5, 1e7]; S["by_size"] = {}
for m, _, _ in M:
    d = D[m]; S["by_size"][m] = [dict(lo=a, hi=b, n=int(k.sum()), gt20=int((d["sd"][k] > 20).sum()), gt30=int((d["sd"][k] > 30).sum()), med=float(np.median(d["sd"][k])) if k.any() else None) for a, b in zip(B, B[1:]) for k in [(d["ions"] >= a) & (d["ions"] < b)]]
json.dump(S, open(f"{out}/campaign_summary.json", "w"), indent=1, default=float)
sub = "Garfield++, one primary electron per avalanche, Ar/CO$_2$ 70:30, 760 Torr, 2100 V, 30 µm wire; avalanches with at least 256 ions"
fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.6)); fig.subplots_adjust(left=.055, right=.99, wspace=.25, top=.83, bottom=.13)
e = np.arange(5, 75, 2.5)
for m, l, c in M:
    s = D[m]["sd"][D[m]["ions"] >= 256]; ax[0].hist(s, e, histtype="step", color=c, lw=1.6, weights=np.full(len(s), 1 / len(s)), label=f"{l}\n  N {len(s)}, median {np.median(s):.1f}°, > 30°: {100*(s>30).mean():.1f}%")
ax[0].set(yscale="log", ylim=(1e-3, 40), xlim=(5, 72), xlabel="angular SD of one avalanche [deg]", ylabel="fraction of avalanches / 2.5°"); ax[0].legend(fontsize=8.3, loc="upper right", labelspacing=.35)
for k, (m, l, c) in enumerate(M):
    b = S["by_u"][m]; w = np.array([wilson(x["gt20"], x["n"]) for x in b]); ax[1].errorbar(U + (k - 1) * .018, 100 * w[:, 0], yerr=100 * w[:, 1:].T, fmt="osDv"[k], c=c, ms=5, lw=1.2)
    b = S["by_u"][m]; ax[2].plot(U, [100 * x["opp"] for x in b], "osDv"[k] + "-", c=c, ms=5, lw=1.2, label=l)
ax[1].set(xlabel="start of the electron |u| from the wire [mm]", ylabel="avalanches with angular SD > 20° [%]", ylim=(0, None)); ax[2].set(xlabel="start of the electron |u| from the wire [mm]", ylabel="charge on the opposite side of the wire plane [%]", ylim=(0, None)); ax[2].legend(fontsize=8.5)
fig.text(.055, .94, "Photons add a tail of very wide avalanches; the typical width does not change", fontsize=13, weight="bold"); fig.text(.055, .885, sub, fontsize=9.5, color="0.35")
fig.savefig(f"{out}/campaign.png", dpi=150)
for k in ("reference", "cascade", "photons"): print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in S[k].items()})
for t in ("by_u", "by_size"):
    for m in S[t]: print(t, m, [(x.get("u", x.get("lo")), x["n"], x["gt20"], x["gt30"], round(x["med"], 1) if x["med"] else None, round(x["opp"], 3) if "opp" in x else "") for x in S[t][m]])
