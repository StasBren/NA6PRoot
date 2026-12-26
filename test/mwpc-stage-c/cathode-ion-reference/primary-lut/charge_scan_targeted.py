#!/usr/bin/env python3
"""Targeted particle-gun scans at 10 GeV/c, the zero-delay test and the lost-crossing audit (2026-12-26).

Uses the frozen chain unchanged (Heed -> LUT2, one draw per crossing -> central33 K2A).  Cathode window: 0-500 ns.
Every output directory is new.  See run_charge_scan_targeted.sh for the full sequence.

  prepare       sample 'scan' of $ROOT/strip_incidence_<tag> (then the stages of strip_incidence_scan.py)
                  A: d_in = 0,       theta_u = +15, 22.5, atan(pitch/2 / V), 27.5, 25, 35 deg   (-theta_u is its mirror image)
                  B: d_in = 0.75 mm, theta_u = +-12, 13, atan(pitch/4 / V), 15, 16, 17.5 deg
                  W: d_in = 0.75 mm, theta_u = -20, 0, +20 deg x theta_w = 10, 20, 30, 45 deg
                  2,000 muons per point, 4,000 at the three special angles.  V = 2.99987792969 mm (simulated half gap).
  predict       mean A_aval of points A and B from the frozen LUT alone, written BEFORE the run (blind test)
  audit         which prepared crossings are missing from the crossing tables, and at which stage they were lost
  zd-prepare    copies of the moments of the perpendicular points of chargegun_p10_v1 with t_ns = 0 for every cloud
  zd-analyse    cathode charge per avalanche charge against time, with real and with zero avalanche times
  analyse       figures and tables of the targeted scans (needs the main and fine gun tables)
  selftest      synthetic checks

Ids: ct_<tag>_d{um}_tu{millideg}_tw{millideg}_{k}.  The tag is part of the id, and Heed and LUT seeds are hashes of the
id, so runs with different tags are independent.  (The older gun ids did not contain the run name: the main and fine
runs therefore share ionisation and LUT draws at their six common points.)
"""
import argparse
import csv
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
V = 2.99987792969
SALT = "charge-scan-targeted-20261226"
TAG0 = "chargegun_targeted_p10_v1"
SP_A, SP_B = math.degrees(math.atan(1.5 / V)), math.degrees(math.atan(0.75 / V))
IDRE = re.compile(r"^ct_(?P<tag>.+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{5})_tw(?P<tw>[+-]\d{5})_(?P<k>\d{5})$")
OLDRE = r"^cg_p(?P<p>[0-9.]+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{2})_tw(?P<tw>[+-]\d{2})_(?P<k>\d{5})$"
W = 500                                          # cathode window [ns]
STAGES = (("A0", "A$_0$"), ("A_aval", "A$_{aval}$"), (f"A_UV_t{W}", f"A$_{{UV}}$, 0–{W} ns"))


def points(n=2000):
    for tu in (15.0, 22.5, 25.0, SP_A, 27.5, 35.0):
        yield "A", 0.0, tu, 0.0, 2 * n if tu == SP_A else n
    for a in (12.0, 13.0, SP_B, 15.0, 16.0, 17.5):
        for tu in (-a, a):
            yield "B", 0.75, tu, 0.0, 2 * n if a == SP_B else n
    for tu in (-20.0, 0.0, 20.0):
        for tw in (10.0, 20.0, 30.0, 45.0):
            yield "W", 0.75, tu, tw, n


def ident(tag, d, tu, tw, k):
    return f"ct_{tag}_d{round(d * 1000):+05d}_tu{round(tu * 1000):+06d}_tw{round(tw * 1000):+06d}_{k:05d}"


def new_dir(p):
    p = Path(p).expanduser()
    if p.exists():
        sys.exit(f"refusing to overwrite existing {p}")
    p.mkdir(parents=True)
    return p


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ================================================================================================== prepare
def cmd_prepare(a):
    import primary_lut as PL
    import strip_incidence_scan as SI
    SI.need(re.fullmatch(r"[A-Za-z0-9.-]+(_[A-Za-z0-9.-]+)*", a.tag), "tag: letters, digits, . - _ only")
    SI.need(abs(SI.V_GAS - V) < 1e-12, "gas half gap differs from strip_incidence_scan.V_GAS")
    R = Path(a.root).expanduser().resolve()
    out = R / ("strip_incidence_" + a.tag)
    SI.need(not out.exists(), "refusing overwrite " + str(out))
    ld = R / "lut_20261130T190842Z"
    seal = json.loads((R / "fast10k_pilot100_v1/manifest.json").read_text())
    for k, n in (("lut_json_sha256", "lut.json"), ("lut_npz_sha256", "lut.npz")):
        SI.need(PL.sha256(ld / n) == seal[k], "LUT hash")
    rows, ev, plan = [], {}, []
    for scan, d, tu, tw, n in points(a.per_point):
        rng = PL.rng_for(SALT, a.tag, f"{a.momentum:g}", d, repr(tu), repr(tw))
        du, dw = V * math.tan(math.radians(tu)), V * math.tan(math.radians(tw))
        for k in range(n):
            wire = 3.0 * int(rng.integers(20, 40))
            wmid = 100.0 + rng.uniform(0.0, 1.7)
            umid = wire + d + du
            row = dict(station=1, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-V, v_out_mm=V, w_in_mm=wmid - dw,
                       w_out_mm=wmid + dw, theta_u_in_deg=tu, theta_w_in_deg=tw,
                       path_length_mm=2 * math.sqrt(du ** 2 + V ** 2 + dw ** 2), edep_eV=0.0)
            SI.add(rows, ev, ident(a.tag, d, tu, tw, k), row, 13 if k % 2 == 0 else -13, float(a.momentum))
        plan.append(dict(scan=scan, d_in_mm=d, theta_u_deg=tu, theta_w_deg=tw, muons=n))
    j = SI.unique_seeds(rows)
    out.mkdir()
    SI.write_sample(out / "scan", j, ev)
    PL.jwrite(out / "plan.json", dict(status="PREPARED", momentum_GeV=float(a.momentum), tag=a.tag, points=plan, crossings=len(j),
                                      seed_collisions_resolved=int((j.seed != pd.DataFrame(rows).seed).sum()), lut=str(ld)))
    print(f"prepared {len(j)} crossings in {len(plan)} points -> {out}/scan")


def cmd_predict(a):
    import lut_side_switch_map as LM
    out = Path(a.out).expanduser()
    if out.exists():
        sys.exit(f"refusing to overwrite existing {out}")
    ld = Path(a.root).expanduser() / "lut_20261130T190842Z"
    grid = json.loads((ld / "lut.json").read_text())["grid"]
    grid.setdefault("n_du", int(round((1.5 - grid["du_lo_mm"]) / grid["du_bin_mm"])))
    grid.setdefault("n_v", int(round((3.0 - grid["v_lo_mm"]) / grid["v_bin_mm"])))
    z = dict(np.load(ld / "lut.npz"))
    R = LM.record_charges(z)
    _, rec, cel = LM.lookups(R, LM.cell_means(z, R, grid), grid)
    rows = [dict(kind="curve", d_in_mm=d, theta_u_deg=t, A_pred_cells=LM.predict(cel, d, t), A_pred_records=LM.predict(rec, d, t))
            for d in (0.0, 0.75) for t in np.arange(-36, 36.01, 0.5)]
    rows += [dict(kind="point", d_in_mm=d, theta_u_deg=t, A_pred_cells=LM.predict(cel, d, t), A_pred_records=LM.predict(rec, d, t))
             for s, d, t, w, n in points() if s != "W"]
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False, float_format="%.8g")
    print(f"wrote {out}  sha256 {sha(out)}  {time.strftime('%Y-%m-%d %H:%M:%S')}")


# ================================================================================================== audit
def cmd_audit(a):
    R = Path(a.root).expanduser()
    out = Path(a.out).expanduser()
    if out.exists():
        sys.exit(f"refusing to overwrite existing {out}")
    rows, tot = [], []
    for tag in a.tags:
        d = R / f"strip_incidence_{tag}" / "scan"
        jobs = pd.read_csv(d / "heed_jobs.csv", usecols=["id"]).id
        st = pd.read_csv(d / "heed" / "status.csv").set_index("id")
        k2 = set(pd.read_csv(d / "k2a_jobs.csv", usecols=["id"]).id)
        ev = pd.read_csv(d / "run" / "events.csv", usecols=["id", "class", "k2a_status", "charge_fC", "blocked_charge_fC"]).set_index("id")
        tab = set(pd.read_csv(R / f"pi_charge_scan_table_{tag}" / "crossings.csv", usecols=["id"]).id)
        tot.append((tag, len(jobs), int((st.status == "HEED_COMPLETE").sum()), len(k2), int((ev["class"] != "BLOCKED").sum()), len(tab)))
        for i in jobs[~jobs.isin(tab)]:
            hs = str(st.status.get(i, "MISSING"))
            stage = "Heed" if hs != "HEED_COMPLETE" else "moments" if i not in k2 else "K2A" if i not in ev.index or ev["class"][i] == "BLOCKED" else "table"
            rows.append(dict(tag=tag, id=i, lost_at=stage, heed_status=hs, k2a_class=ev["class"].get(i, ""), k2a_status=ev.k2a_status.get(i, ""),
                             charge_fC=ev.charge_fC.get(i, np.nan), blocked_charge_fC=ev.blocked_charge_fC.get(i, np.nan)))
    pd.DataFrame(rows).to_csv(out, index=False)
    print("run | prepared | Heed complete | moments | K2A accepted | in table")
    for t in tot:
        print(" | ".join(map(str, t)))
    print(pd.DataFrame(rows).to_string(index=False) if rows else "no lost crossings")


# ================================================================================================== zero-delay test
ZD = "strip_incidence_chargegun_p10_v1"
ZDRE = re.compile(r"^cg_p10_d\+(0000|0750|1450)_tu\+00_tw\+00_\d{5}$")


def zero_times(src, dst):
    """copy a moments file with t_ns = 0; every other field is copied as text.  Returns (charge-weighted mean, SD) of t_ns"""
    with open(src, newline="") as f:
        r = list(csv.reader(f))
    it, iq = r[0].index("t_ns"), r[0].index("N_fC")
    t, q = np.array([float(x[it]) for x in r[1:]]), np.array([float(x[iq]) for x in r[1:]])
    for x in r[1:]:
        x[it] = "0.0"
    with open(dst, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(r)
    m = float(np.average(t, weights=q))
    return m, float(math.sqrt(np.average((t - m) ** 2, weights=q)))


def cmd_zd_prepare(a):
    R = Path(a.root).expanduser().resolve()
    J = pd.read_csv(R / ZD / "scan" / "k2a_jobs.csv", dtype=str, keep_default_na=False)
    J = J[J.id.map(lambda i: bool(ZDRE.match(i)))].copy()
    if not len(J):
        sys.exit("no perpendicular crossings found")
    out = new_dir(a.out)
    (out / "moments").mkdir()
    T, paths = [], []
    for i, p in zip(J.id, J.moments_path):
        q = out / "moments" / f"{i}.moments.csv"
        m, s = zero_times(p, q)
        T.append((i, m, s))
        paths.append(str(q))
    J["moments_path"] = paths
    J.to_csv(out / "k2a_jobs.csv", index=False)
    pd.DataFrame(T, columns=["id", "t_mean_ns", "t_sd_ns"]).to_csv(out / "times.csv", index=False)
    print(f"prepared {len(J)} zero-delay crossings -> {out}")


KT = (50, 100, 200, 500, 1000, 2000, 5000, 7000)


def cmd_zd_analyse(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    R, zd = Path(a.root).expanduser(), Path(a.zd).expanduser()
    base = pd.read_csv(R / ZD / "scan" / "run" / "events.csv").set_index("id")
    zero = pd.read_csv(zd / "run" / "events.csv").set_index("id")
    ok = [i for i in zero.index if i in base.index and base["class"][i] != "BLOCKED" and zero["class"][i] != "BLOCKED"]
    base, zero = base.loc[ok], zero.loc[ok]
    if not np.allclose(base.charge_fC, zero.charge_fC, rtol=1e-9):
        sys.exit("avalanche charge differs between the two versions")
    d = pd.Series([int(i.split("_d+")[1][:4]) / 1000 for i in ok], index=ok)
    t = pd.read_csv(zd / "times.csv").set_index("id").loc[ok]
    fr = {n: pd.DataFrame({k: sum(E[f"{p}_{c}_fC_t{k}"] for p in "UV" for c in ("ion", "electron")) / E.charge_fC for k in KT})
          for n, E in (("real", base), ("zero", zero))}
    out = new_dir(a.out)
    rows = []
    for n, F in fr.items():
        for x, g in F.groupby(d):
            for k in KT:
                rows.append(dict(times=n, d_in_mm=x, t_ns=k, n=len(g), mean=g[k].mean(), sem=g[k].sem()))
    T = pd.DataFrame(rows)
    ref = T[T.d_in_mm == 0].set_index(["times", "t_ns"])["mean"]
    T["deficit"] = [1 - m / ref[(n, k)] for n, k, m in zip(T.times, T.t_ns, T["mean"])]
    T["deficit_sem"] = [math.hypot(s / m, r) * m / ref[(n, k)] for n, k, m, s, r in zip(
        T.times, T.t_ns, T["mean"], T["sem"], [T[(T.times == n) & (T.t_ns == k) & (T.d_in_mm == 0)]["sem"].iloc[0] / ref[(n, k)] for n, k in zip(T.times, T.t_ns)])]
    T.to_csv(out / "zero_delay.csv", index=False, float_format="%.6g")
    D = sorted(d.unique())
    col = dict(zip(D, ("black", S.COL["U"], S.COL["V"])))
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.9))
    for x in D:
        ax[0].hist(np.clip(t.t_mean_ns[d == x], 0, 119.9), np.linspace(0, 120, 61), histtype="step", density=True, color=col[x], lw=1.6,
                   label=f"d$_{{in}}$ = {x:g} mm: mean {t.t_mean_ns[d == x].mean():.1f} ns")
        for n, ls, mk in (("real", "-", "o"), ("zero", "--", "s")):
            g = T[(T.times == n) & (T.d_in_mm == x)]
            ax[1].plot(g.t_ns, 100 * g["mean"], ls=ls, marker=mk, mfc=col[x] if n == "real" else "white", color=col[x], ms=5)
            if x > 0:
                ax[2].errorbar(g.t_ns, 100 * g.deficit, 100 * g.deficit_sem, ls=ls, marker=mk, mfc=col[x] if n == "real" else "white", color=col[x],
                               ms=5, label=f"d$_{{in}}$ = {x:g} mm, {'real avalanche times' if n == 'real' else 'all avalanches at t = 0'}")
    S.axes(ax[0], "charge-weighted avalanche time of the crossing [ns]", "fraction per ns")
    ax[0].legend(fontsize=8.5)
    for q in ax[1:]:
        q.set_xscale("log")
    ax[2].axhline(0, color="0.6", lw=0.8)
    S.axes(ax[1], "integration time [ns]", "(Q$_U$ + Q$_V$) / Q$_{aval}$ [%]", minor=False)
    S.axes(ax[2], "integration time [ns]", "deficit relative to d$_{in}$ = 0 [%]", minor=False)
    ax[1].text(0.04, 0.93, "solid: real avalanche times\ndashed: all avalanches at t = 0", transform=ax[1].transAxes, va="top", fontsize=9)
    ax[2].legend(fontsize=8.5)
    fig.text(0.01, 0.985, "NA60+ Simulation · particle gun, 10 GeV/c, θ$_u$ = θ$_w$ = 0 · the same avalanches in both versions", va="top", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out / "zero_delay.png", dpi=170)
    fig.savefig(out / "zero_delay.pdf")
    print(T[T.t_ns.isin((100, 500)) & (T.d_in_mm > 0)].to_string(index=False))
    print(f"wrote {out}")


# ================================================================================================== analyse
def load(path):
    D = pd.read_csv(Path(path).expanduser(), low_memory=False)
    new = D.id.str.startswith("ct_").all()
    m = D.id.str.extract(IDRE if new else OLDRE)
    if m.d.isna().any():
        sys.exit(f"{path}: unknown ids")
    f = 1000.0 if new else 1.0
    D["d_set"], D["tu_set"], D["tw_set"] = m.d.astype(int) / 1000, m.tu.astype(int) / f, m.tw.astype(int) / f
    return D[D.complete]


def stats(g):
    r = dict(n=len(g))
    for q in ("A0", "A_aval", f"A_UV_t{W}", "A_UV_t100"):
        v = g[q].dropna()
        r.update({f"{q}_mean": v.mean(), f"{q}_sem": v.sem(), f"{q}_sd": v.std(ddof=1), f"{q}_sd_err": v.std(ddof=1) / math.sqrt(2 * (len(v) - 1))})
    for q in ("N0", "Q_aval_fC", f"Q_U_t{W}_fC", f"Q_V_t{W}_fC"):
        p = np.percentile(g[q], [15.87, 50, 84.13])
        r.update({f"{q}_p16": p[0], f"{q}_median": p[1], f"{q}_p84": p[2]})
    r.update(N0_per_mm_median=(g.N0 / g.path_mm).median(), Q_aval_per_mm_median=(g.Q_aval_fC / g.path_mm).median(),
             induced_fraction_mean=((g[f"Q_U_t{W}_fC"] + g[f"Q_V_t{W}_fC"]) / g.Q_aval_fC).mean(), two_wires=(g.n_wires_5pct >= 2).mean())
    for a, b in ((0, 1), (1, 2), (0, 2)):
        x, y = STAGES[a][0], STAGES[b][0]
        h = g[[x, y]].dropna()
        nz = h[(h[x] != 0) & (h[y] != 0)]
        r[f"r_{x}_{y}"] = np.corrcoef(h[x], h[y])[0, 1]
        r[f"same_sign_{x}_{y}"] = (np.sign(nz[x]) == np.sign(nz[y])).mean()
    return r


def matched_sd(g, ref, q, nbin=8):
    """SD of q in g after reweighting its N0 spectrum to that of ref (quantile bins of the pooled N0)"""
    e = np.unique(np.quantile(np.r_[g.N0, ref.N0], np.linspace(0, 1, nbin + 1)))
    e[0], e[-1] = -np.inf, np.inf
    i, j = np.digitize(g.N0, e) - 1, np.digitize(ref.N0, e) - 1
    ng, nr = np.bincount(i, minlength=len(e) - 1), np.bincount(j, minlength=len(e) - 1)
    w = (nr[i] / max(len(ref), 1)) / ng[i]
    x = g[q].to_numpy(float)
    ok = np.isfinite(x)
    m = np.average(x[ok], weights=w[ok])
    return math.sqrt(np.average((x[ok] - m) ** 2, weights=w[ok]))


def cmd_analyse(a):
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(11)
    N, M, F = load(a.new), load(a.main), load(a.fine)
    # main run at its own points; the fine run only where the main run has none (they share muons at the common points)
    M = M[M.d_set.isin((0.0, 0.75))].assign(run="main")
    F = F[F.d_set.isin((0.0, 0.75)) & ~F.tu_set.isin((-20, 0, 20))].assign(run="fine")
    A = pd.concat([N.assign(run="targeted"), M, F], ignore_index=True)
    out = new_dir(a.out)
    T = pd.DataFrame([dict(run=r, d_in_mm=d, theta_u_deg=u, theta_w_deg=w, **stats(g)) for (r, d, u, w), g in A.groupby(["run", "d_set", "tu_set", "tw_set"])])
    P = pd.read_csv(a.prediction)
    C, Q = P[P.kind == "curve"], P[P.kind == "point"]
    T.to_csv(out / "points.csv", index=False, float_format="%.6g")
    head = f"NA60+ Simulation · particle gun, μ$^\\pm$ 10 GeV/c, "
    # ---- 1. means against theta_u
    fig, ax = plt.subplots(2, 3, figsize=(15.5, 9), sharex=True)
    for i, d in enumerate((0.0, 0.75)):
        z = T[(T.d_in_mm == d) & (T.theta_w_deg == 0)]
        k = np.arange(-2, 3)
        wires, mids = np.degrees(np.arctan((3 * k - d) / V)), np.degrees(np.arctan((3 * k + 1.5 - d) / V))
        for j, (q, lab) in enumerate(STAGES):
            x = ax[i, j]
            for t in wires:
                x.axvline(t, color="0.55", lw=1)
            for t in mids:
                x.axvline(t, color="0.55", lw=1, ls="--")
            x.axhline(0, color="0.6", lw=0.8)
            if q == "A_aval":
                c = C[C.d_in_mm == d]
                x.plot(c.theta_u_deg, c.A_pred_cells, "-", color=S.COL["orange"], lw=1.4, label="LUT prediction (written before the run)")
            for r, mk, fc in (("fine", "o", "white"), ("main", "s", "white"), ("targeted", "o", S.COL["U"])):
                h = z[z.run == r]
                x.errorbar(h.theta_u_deg, h[f"{q}_mean"], h[f"{q}_sem"], fmt=mk, color=S.COL["U"], mfc=fc, ms=5.5, label=f"{r} run")
            x.set_xlim(-37, 37)
            S.axes(x, "θ$_u$ [deg]", "mean " + lab)
            x.set_title(f"d$_{{in}}$ = {d:g} mm", fontsize=11)
    ax[0, 0].set_ylim(-0.3, 0.3); ax[1, 0].set_ylim(-0.3, 0.3)
    ax[0, 1].legend(fontsize=8)
    fig.text(0.01, 0.99, head + "θ$_w$ = 0 · vertical lines: predicted zeros, solid = track crosses the wire plane at a wire, dashed = halfway between wires", va="top", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(out / "mean_vs_theta_u.png", dpi=170); fig.savefig(out / "mean_vs_theta_u.pdf"); plt.close(fig)
    # ---- 2. theta_w scan at d_in = 0.75 mm
    z = T[(T.d_in_mm == 0.75) & T.theta_u_deg.isin((-20, 0, 20)) & ((T.run == "targeted") | (T.run == "main"))]
    raw = A[(A.d_set == 0.75) & A.tu_set.isin((-20, 0, 20)) & A.run.isin(("targeted", "main"))]
    col, lt = {-20: S.COL["U"], 0: "black", 20: S.COL["V"]}, {-20: "θ$_u$ = −20°", 0: "θ$_u$ = 0°", 20: "θ$_u$ = +20°"}
    fig, ax = plt.subplots(2, 3, figsize=(15.5, 9))
    ms = []
    for t in (-20, 0, 20):
        h = z[z.theta_u_deg == t].sort_values("theta_w_deg")
        ref = raw[(raw.tu_set == t) & (raw.tw_set == 0)]
        for j, (q, lab) in enumerate(STAGES):
            ax[0, j].errorbar(h.theta_w_deg, h[f"{q}_mean"], h[f"{q}_sem"], fmt="o-", color=col[t], label=lt[t])
            ax[1, j].errorbar(h.theta_w_deg, h[f"{q}_sd"], h[f"{q}_sd_err"], fmt="o-", color=col[t], label=lt[t])
            y = [matched_sd(raw[(raw.tu_set == t) & (raw.tw_set == w)], ref, q) for w in h.theta_w_deg]
            ax[1, j].plot(h.theta_w_deg, y, "s--", color=col[t], mfc="white", ms=5)
            ms += [dict(theta_u_deg=t, theta_w_deg=w, quantity=q, sd=s, sd_err=e, sd_same_N0=v) for w, s, e, v in zip(h.theta_w_deg, h[f"{q}_sd"], h[f"{q}_sd_err"], y)]
    for j, (q, lab) in enumerate(STAGES):
        ax[0, j].axhline(0, color="0.6", lw=0.8)
        S.axes(ax[0, j], "θ$_w$, angle along the wires [deg]", "mean " + lab)
        S.axes(ax[1, j], "θ$_w$, angle along the wires [deg]", "SD of " + lab)
        ax[1, j].set_ylim(0, 1.35 * ax[1, j].get_ylim()[1])
    ax[0, 0].set_ylim(-0.3, 0.3); ax[0, 0].legend(fontsize=9)
    ax[1, 0].text(0.04, 0.95, "open squares: reweighted to the N$_0$ spectrum at θ$_w$ = 0", transform=ax[1, 0].transAxes, va="top", fontsize=9)
    fig.text(0.01, 0.99, head + "d$_{in}$ = 0.75 mm, 2,000 muons per point", va="top", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(out / "asymmetry_vs_theta_w.png", dpi=170); fig.savefig(out / "asymmetry_vs_theta_w.pdf"); plt.close(fig)
    pd.DataFrame(ms).to_csv(out / "theta_w_sd_matched_N0.csv", index=False, float_format="%.6g")
    fig, ax = plt.subplots(2, 3, figsize=(15.5, 9))
    for x, (q, lab) in zip(ax.flat, (("N0_median", "median N$_0$"), ("N0_per_mm_median", "median N$_0$ per mm of path"), ("Q_aval_per_mm_median", "median Q$_{aval}$ per mm [fC/mm]"),
                                     (f"Q_U_t{W}_fC_median", f"median Q$_U$, 0–{W} ns [fC]"), ("induced_fraction_mean", f"mean (Q$_U$ + Q$_V$)/Q$_{{aval}}$, 0–{W} ns"),
                                     ("two_wires", "share of crossings with ≥ 2 wires above 5%"))):
        for t in (-20, 0, 20):
            h = z[z.theta_u_deg == t].sort_values("theta_w_deg")
            x.plot(h.theta_w_deg, h[q], "o-", color=col[t], label=lt[t])
        x.set_ylim(0, 1.25 * x.get_ylim()[1])
        S.axes(x, "θ$_w$, angle along the wires [deg]", lab)
    ax[0, 0].legend(fontsize=9)
    fig.text(0.01, 0.99, head + "d$_{in}$ = 0.75 mm, 2,000 muons per point", va="top", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(out / "charge_vs_theta_w.png", dpi=170); fig.savefig(out / "charge_vs_theta_w.pdf"); plt.close(fig)
    # ---- numbers
    t = T[(T.run == "targeted") & (T.theta_w_deg == 0)].copy()
    q = [Q[(Q.d_in_mm == d) & (np.abs(Q.theta_u_deg - u) < 6e-4)].A_pred_cells.iloc[0] for d, u in zip(t.d_in_mm, t.theta_u_deg)]
    pull = (t.A_aval_mean - q) / t.A_aval_sem
    print(t.assign(prediction=q, pull=pull)[["d_in_mm", "theta_u_deg", "n", "A_aval_mean", "A_aval_sem", "prediction", "pull", f"A_UV_t{W}_mean", f"A_UV_t{W}_sem"]].round(4).to_string(index=False))
    print(f"blind LUT prediction of A_aval: chi2/n = {np.mean(pull ** 2):.2f} over {len(t)} points")
    print(f"wrote {out}")


# ================================================================================================== selftest
def selftest():
    import tempfile
    P = list(points())
    assert len(P) == 30 and sum(p[4] for p in P) == 66000
    assert abs(V * math.tan(math.radians(SP_A)) - 1.5) < 1e-12 and abs(V * math.tan(math.radians(SP_B)) - 0.75) < 1e-12
    ids = [ident(TAG0, d, u, w, 1) for _, d, u, w, _ in P]
    assert len(set(ids)) == 30 and all(IDRE.match(i)["tag"] == TAG0 for i in ids)
    try:
        import strip_incidence_scan as SI
        rows, ev = [], {}
        for _, d, u, w, _ in P:
            du, dw = V * math.tan(math.radians(u)), V * math.tan(math.radians(w))
            SI.add(rows, ev, ident(TAG0, d, u, w, 0), dict(station=1, u_in_mm=60 + d, u_out_mm=60 + d + 2 * du, v_in_mm=-V, v_out_mm=V, w_in_mm=100 - dw, w_out_mm=100 + dw,
                   theta_u_in_deg=u, theta_w_in_deg=w, path_length_mm=2 * math.sqrt(du ** 2 + V ** 2 + dw ** 2), edep_eV=0.0), 13, 10.0)
        s1 = SI.unique_seeds(rows).seed
        assert set(s1).isdisjoint(SI.seed_of(i.replace(TAG0, "other")) for i in ids)
        note = f"{len(rows)} geometries accepted by the chain"
    except ImportError as e:
        note = f"chain geometry not tested here ({e})"
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / "a.csv").write_text("primary,wire,t_ns,N_fC,A\n1,20,10.0,1.0000000001,0.5\n2,20,30.0,3.0,-0.5\n")
        m, s = zero_times(td / "a.csv", td / "b.csv")
        assert abs(m - 25) < 1e-6 and (td / "b.csv").read_text() == "primary,wire,t_ns,N_fC,A\n1,20,0.0,1.0000000001,0.5\n2,20,0.0,3.0,-0.5\n"
    r = np.random.default_rng(1)
    n0 = r.integers(10, 100, 20000)
    g, h = (pd.DataFrame(dict(N0=x, q=r.normal(0, 1 / np.sqrt(x)))) for x in (n0 * 2, n0))
    assert abs(matched_sd(h, h, "q") - h.q.std()) < 0.002
    print("selftest OK: 30 points, 66,000 muons, ids and special angles, zero-delay copy, N0 matching;", note)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    root = "~/na6p/primary_lut_2100_runs"
    p = sp.add_parser("prepare"); p.add_argument("--root", default=root); p.add_argument("--tag", default=TAG0)
    p.add_argument("--momentum", type=float, default=10.0); p.add_argument("--per-point", type=int, default=2000)
    p = sp.add_parser("predict"); p.add_argument("--root", default=root); p.add_argument("--out", required=True)
    p = sp.add_parser("audit"); p.add_argument("--root", default=root); p.add_argument("--tags", nargs="+", required=True); p.add_argument("--out", required=True)
    p = sp.add_parser("zd-prepare"); p.add_argument("--root", default=root); p.add_argument("--out", required=True)
    p = sp.add_parser("zd-analyse"); p.add_argument("--root", default=root); p.add_argument("--zd", required=True); p.add_argument("--out", required=True)
    p = sp.add_parser("analyse")
    for k in ("new", "main", "fine", "prediction", "out"):
        p.add_argument("--" + k, required=True)
    sp.add_parser("selftest")
    a = ap.parse_args()
    {"prepare": cmd_prepare, "predict": cmd_predict, "audit": cmd_audit, "zd-prepare": cmd_zd_prepare, "zd-analyse": cmd_zd_analyse,
     "analyse": cmd_analyse, "selftest": lambda a: selftest()}[a.cmd](a)


if __name__ == "__main__":
    main()
