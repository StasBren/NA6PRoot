"""Event displays of single-electron avalanches with photon ancestry (input: photon_ancestry ..., dump option).
usage: event_display.py PREFIXDIR OUTDIR SEED [SEED ...]   (files PREFIXDIR/disp<seed>_{ions,tracks,paths}_<seed>.*)"""
import sys, os, csv
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "primary-lut"))
try:
    from atlas_style import style, plt
except ImportError:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    def style(fs=11.): plt.rcParams.update({"font.size": fs, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True, "legend.frameon": False, "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"]})
style(11.)
DIR, CI, CT = "#8A9BB0", "#D7191C", "#E68A00"   # direct avalanche, CO2 photoionisation, reabsorbed resonance photon
def show(src, out, seed):
    d = np.fromfile(f"{src}/disp{seed}_ions_{seed}.f32", "f4").reshape(-1, 8)
    ev = next(csv.DictReader(open(f"{src}/disp{seed}_events.csv")))
    pi = list(csv.DictReader(open(f"{src}/disp{seed}_photoionisations.csv")))
    tr = {int(x["photon"]): x for x in csv.DictReader(open(f"{src}/disp{seed}_tracks_{seed}.csv"))}
    pa = np.genfromtxt(f"{src}/disp{seed}_paths_{seed}.csv", delimiter=",", skip_header=1)
    b = d[:, 4].astype(int); phi = np.degrees(np.arctan2(d[:, 1], d[:, 0]))
    kind = np.zeros(b.max() + 2, int)                        # colour of a branch = how its first pair was made
    for k, x in enumerate(pi, 1): kind[k] = int(x["kind"])
    kk = kind[b]; col = np.where(kk == 0, DIR, np.where(kk == 2, CI, CT))
    fig = plt.figure(figsize=(12.4, 6.3)); g = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], wspace=.2, hspace=.42, left=.06, right=.985, top=.88, bottom=.2)
    ax = fig.add_subplot(g[:, 0]); L = 150
    for q in (0, 3, 2):
        m = np.where(kk == q)[0]; m = np.random.default_rng(1).permutation(m)[:25000]
        ax.scatter(d[m, 0], d[m, 1], s=.5, c=col[m], lw=0, alpha=.5, rasterized=True, zorder=2)
    ax.add_patch(plt.Circle((0, 0), 15, fc="#3a3a3a", ec="k", zorder=5)); ax.text(0, 0, "wire", color="w", ha="center", va="center", fontsize=8, zorder=6)
    p0 = pa[pa[:, 0] == 0]; ax.plot(p0[:, 2], p0[:, 3], c="k", lw=.7, zorder=3, label="primary electron")
    big = sorted(range(1, len(pi) + 1), key=lambda k: -int(pi[k - 1]["own_ions"]))[:3]
    for k in range(1, len(pi) + 1):
        x = pi[k - 1]; t = tr[int(x["photon"])]; c = CI if x["kind"] == "2" else CT; main = k in big and int(x["own_ions"]) > .005 * len(d)
        ax.plot([float(t["x0_um"]), float(t["x1_um"])], [float(t["y0_um"]), float(t["y1_um"])], c=c, lw=1.8 if main else .7, ls="--", zorder=4)
        ax.plot(float(t["x1_um"]), float(t["y1_um"]), "*", c=c, mec="k", mew=.5, ms=12 if main else 6, zorder=7)
        if main:
            q = pa[pa[:, 0] == k]; ax.plot(q[:, 2], q[:, 3], c="k", lw=.6, alpha=.8, zorder=3)
            ax.annotate(f"{float(x['energy_eV']):.1f} eV, {float(x['displacement_um']):.0f} µm\n{100*int(x['own_ions'])/len(d):.0f}% of the ions", (float(t["x1_um"]), float(t["y1_um"])), xytext=(8, 8), textcoords="offset points", fontsize=9, color=c, zorder=8, bbox=dict(fc="white", ec="none", alpha=.75, pad=1))
    ax.set(xlim=(-L, L), ylim=(-L, L), xlabel="x from wire centre [µm]", ylabel="v [µm]"); ax.set_aspect("equal")
    h = [plt.Line2D([], [], marker="o", ls="", c=c, ms=6) for c in (DIR, CI, CT)] + [plt.Line2D([], [], c="k", lw=1), plt.Line2D([], [], c="0.3", ls="--", marker="*", ms=9)]
    ax.legend(h, ["ions: direct avalanche", "ions: started by CO$_2$ photoionisation", "ions: started by a reabsorbed Ar photon", "electron trajectory", "photon path and absorption point"], loc="lower left", bbox_to_anchor=(-.1, -.27), ncol=3, fontsize=8.3, handletextpad=.5, labelspacing=.35, columnspacing=.9)
    a = fig.add_subplot(g[0, 1]); e = np.arange(-180, 181, 5)
    a.hist([phi[kk == q] for q in (0, 3, 2)], e, stacked=True, color=[DIR, CT, CI]); a.set(xlim=(-180, 180), xlabel="azimuth of ion birth around the wire [deg]", ylabel="ions / 5°"); a.set_xticks(range(-180, 181, 60))
    a.set_ylim(0, a.get_ylim()[1] * 1.3)
    a.text(.985, .94, f"all ions: SD {float(ev['sd']):.1f}°, 90% arc {float(ev['arc90']):.0f}°\ndirect avalanche only: SD {float(ev['direct_sd']):.1f}°, 90% arc {float(ev['direct_arc90']):.0f}°", transform=a.transAxes, ha="right", va="top", fontsize=9.5)
    c = fig.add_subplot(g[1, 1]); t = d[:, 3] - d[:, 3].min(); tb = np.arange(0, np.percentile(t, 99.8) + .1, .1)
    c.hist([t[kk == q] for q in (0, 3, 2)], tb, stacked=True, color=[DIR, CT, CI]); c.set(xlabel="time after the first ionisation [ns]", ylabel="ions / 0.1 ns", xlim=(0, tb[-1]))
    fig.text(.06, .95, f"One primary electron, seed {seed}: start u = {float(ev['u_mm']):g} mm, v = {float(ev['v_mm']):g} mm, {len(d):,} ions", fontsize=12.5, weight="bold")
    fig.text(.06, .912, "Garfield++ microscopic, model C (explicit de-excitation + photon transport), Ar/CO$_2$ 70:30, 760 Torr, 2100 V, 30 µm wire", fontsize=9.5, color="0.35")
    fig.savefig(f"{out}/event_{seed}.png", dpi=150); plt.close(fig)
if __name__ == "__main__":
    os.makedirs(sys.argv[2], exist_ok=True)
    for s in sys.argv[3:]: show(sys.argv[1], sys.argv[2], int(s))
