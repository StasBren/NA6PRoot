#!/usr/bin/env python3
"""Cluster shape on the strip planes: what the 11-strip window holds (Claude, 2026-12-23).

Reads the existing fast-chain waveforms of the strip_incidence_v2 native sample (Geant4 crossings, Heed + LUT2 +
central33 K2A; no new simulation) and, per accepted crossing and plane, the signed charge on each of its strips
integrated from 0 to 100, 500 and 7000 ns (ions + prompt electrons). Geometry (track strip coordinate, angles) is taken
from the per-muon table of pi_questions.py strips for the same run.

  python3 cluster_shape.py selftest
  python3 cluster_shape.py extract --run RUN --per-muon strips_per_muon.csv --out NEW
  python3 cluster_shape.py plot NEW

extract writes charges.npz (N x 2 planes x 3 times x n strips, labels, track strip coordinate) and meta.json.
plot writes figures and small plot-data CSVs (plotdata/) and summary.json:
  * mean signed strip profile against offset from the track (strips) and from the lead strip, |fraction| on log scale;
  * containment: fraction of the plane charge within lead +-n strips (mean, 5th and 1st percentile);
  * per-muon RMS width (positive charges, as pi_questions.py), median and 16-84 % against |theta_w|;
  * number of strips with >= 5 % / >= 10 % of the plane charge;
  * charge on the two outermost strips of the window, negative charge fraction, and an estimate of the charge beyond
    the window from an exponential fit to the mean profile tail (offsets 2.5-5 strips from the track, crossings with
    the minimum window only).
The window per plane is the strips under the track's ionisation plus 5 on each side (K2A half_strips = 5): 11 for a
track normal to the chamber, more for tilted tracks; plot handles windows of any width (padded arrays).
Every output directory is new (refuses to overwrite).
"""
import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TIMES = (100, 500, 7000)
PLANES = ("U", "V")


def die(msg):
    sys.exit("cluster_shape: " + msg)


def fresh(p):
    p = Path(p).expanduser().resolve()
    if p.exists():
        die(f"{p} exists (refusing overwrite)")
    p.mkdir(parents=True)
    return p


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ----------------------------------------------------------------------------------------------------- metrics
def metrics(q, labels, x):
    """q (..., n) signed strip charges; labels (n,) ints; x track strip coordinate (...).  Returns dict of arrays."""
    tot = q.sum(-1)
    qp = np.clip(q, 0, None)
    sp = qp.sum(-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        cen = (qp * labels).sum(-1) / sp
        width = np.sqrt(np.clip((qp * (labels - cen[..., None]) ** 2).sum(-1) / sp, 0, None))
        frac = q / tot[..., None]
    lead = np.argmax(q, -1)
    n = q.shape[-1]
    k = np.arange(n)
    dist = np.abs(k - lead[..., None])
    cont = np.stack([np.where(dist <= m, frac, 0).sum(-1) for m in range(6)], -1)
    return dict(tot=tot, width=width, frac=frac, lead=lead, cont=cont,
                n5=(frac >= .05).sum(-1), n10=(frac >= .10).sum(-1),
                edge=frac[..., 0] + frac[..., -1], neg=-np.clip(frac, None, 0).sum(-1),
                lead_frac=np.take_along_axis(frac, lead[..., None], -1)[..., 0],
                lead_offset=labels[lead] - x)


def tail_outside(off, prof, half_window, lo=2.5, hi=5.0):
    """Fit log(mean fraction) = a + b|off| on lo <= |off| <= hi (positive means only) and integrate the fitted tail
    beyond the window edge on both sides, in units of the plane charge (strip-integrated profile, 1-strip bins)."""
    m = (np.abs(off) >= lo) & (np.abs(off) <= hi) & (prof > 0)
    if m.sum() < 3:
        return float("nan"), float("nan")
    b, a = np.polyfit(np.abs(off[m]), np.log(prof[m]), 1)
    if b >= 0:
        return float("nan"), float(b)
    # sum over the strips just beyond the window, at |offset| = half_window+1, +2, ... on both sides
    first = math.exp(a + b * (half_window + 1))
    return float(2 * first / (1 - math.exp(b))), float(b)


# ----------------------------------------------------------------------------------------------------- extract
def extract(a):
    import pandas as pd
    MC = load("mip_chain_c33", "mip_chain_c33.py")
    run = MC.Run(a.run)
    acc = run.accepted()
    pm = pd.read_csv(a.per_muon, dtype={"event": str}).set_index("event")
    need = ["x_track_U", "x_track_V", "abs_theta_w_deg", "theta_u_deg", "abs_d_anode_mm"]
    for c in need:
        if c not in pm.columns:
            die(f"{a.per_muon} lacks column {c}")
    rows = [r for r in acc.itertuples(index=False) if r.id in pm.index]
    if not rows:
        die("no accepted crossing of the run is in the per-muon table")
    n = max(max(int(r.nU), int(r.nV)) for r in rows)
    N = len(rows)
    Q = np.full((N, 2, len(TIMES), n), np.nan, np.float32)
    L = np.zeros((N, 2, n), np.int64)
    nstr = np.zeros((N, 2), np.int16)
    X = np.zeros((N, 2))
    geo = np.zeros((N, 3))
    ids = []
    for i, r in enumerate(rows):
        w = run.waves(r)
        dt = float(r.dt_ns)
        g = pm.loc[r.id]
        for j, p in enumerate(PLANES):
            labels, ion, ele = w[p]
            m = len(labels)
            nstr[i, j] = m
            L[i, j, :m] = labels
            for t, T in enumerate(TIMES):
                nb = int(math.floor(T / dt + 1e-9))
                Q[i, j, t, :m] = (ion[:, :nb] + ele[:, :nb]).sum(1) * dt
            X[i, j] = float(g[f"x_track_{p}"])
        geo[i] = (g.abs_theta_w_deg, g.theta_u_deg, g.abs_d_anode_mm)
        ids.append(r.id)
        if (i + 1) % 5000 == 0:
            print(f"{i + 1}/{N}", flush=True)
    out = fresh(a.out)
    np.savez_compressed(out / "charges.npz", Q=Q, labels=L, n_strips=nstr, x_track=X, geo=geo, ids=np.array(ids))
    (out / "meta.json").write_text(json.dumps(dict(run=str(Path(a.run).resolve()), per_muon=str(Path(a.per_muon).resolve()),
                                                   crossings=N, accepted_in_run=int(len(acc)), times_ns=TIMES,
                                                   strips_per_plane=sorted({int(v) for v in nstr.ravel()}),
                                                   geo_columns=["abs_theta_w_deg", "theta_u_deg", "abs_d_anode_mm"]),
                                              indent=2))
    print("wrote", out)


# ----------------------------------------------------------------------------------------------------- plot
def plot(a):
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = Path(a.dir)
    z = np.load(d / "charges.npz")
    Q, L, NS, X, G = z["Q"].astype(float), z["labels"].astype(float), z["n_strips"].astype(int), z["x_track"], z["geo"]
    N, _, _, nmax = Q.shape
    k = np.arange(nmax)
    valid = k[None, None, :] < NS[..., None]                       # N x 2 x nmax
    L = np.where(valid, L, np.nan)
    pd_dir = fresh(d / "plotdata")
    nmin = int(NS.min())
    counts = np.bincount(NS.ravel())
    summ = dict(crossings=int(N), window_strips_min=nmin, window_strips_max=int(NS.max()),
                window_strips_fraction_min=float((NS == nmin).mean()),
                window_strips_median=float(np.median(NS)), times_ns=TIMES,
                note="window = strips under the track's ionisation plus 5 on each side (K2A half_strips = 5)")
    off_edges = np.arange(-7.5, 7.51, 1.0)
    offc = .5 * (off_edges[1:] + off_edges[:-1])
    lead_edges = np.arange(-10.5, 10.51, 1.0)
    leadc = .5 * (lead_edges[1:] + lead_edges[:-1])
    prof_rows, cont_rows, width_rows, nstr_rows, tw_rows, win_rows = [], [], [], [], [], []
    for m_ in range(len(counts)):
        if counts[m_]:
            win_rows.append(dict(window_strips=m_, muon_planes=int(counts[m_])))
    tw_edges = np.array([0, 5, 10, 15, 20, 25, 30, 35, 40, 45])
    hist_edges = np.arange(0.5, 4.01, 0.05)
    atw = np.repeat(G[:, 0:1], 2, 1)
    narrow = NS == nmin                                            # windows of the minimum width: untruncated tracks
    for t, T in enumerate(TIMES):
        q = np.where(valid, Q[:, :, t, :], np.nan)
        tot = np.nansum(q, -1)
        qp = np.clip(np.nan_to_num(q), 0, None)
        Lz = np.nan_to_num(L)
        with np.errstate(invalid="ignore", divide="ignore"):
            cen = (qp * Lz).sum(-1) / qp.sum(-1)
            width = np.sqrt(np.clip((qp * (Lz - cen[..., None]) ** 2).sum(-1) / qp.sum(-1), 0, None))
            frac = q / tot[..., None]
        lead = np.nanargmax(np.where(valid, q, -np.inf), -1)
        dist = np.abs(k[None, None, :] - lead[..., None])
        fz = np.nan_to_num(frac)
        cont = np.stack([np.where(dist <= m, fz, 0).sum(-1) for m in range(6)], -1)
        ok = np.isfinite(width) & (tot > 0)
        n5, n10 = (fz >= .05).sum(-1), (fz >= .10).sum(-1)
        last = NS - 1
        edge = fz[..., 0] + np.take_along_axis(fz, last[..., None], -1)[..., 0]
        neg = -np.clip(fz, None, 0).sum(-1)
        lead_frac = np.take_along_axis(fz, lead[..., None], -1)[..., 0]
        # mean profile against offset from the track (minimum-width windows only) and from the lead strip (all)
        sel = ok & narrow
        off_track = (L - X[..., None])[sel]
        f = fz[sel]
        vv = valid[sel]
        s_, _ = np.histogram(off_track[vv], off_edges, weights=f[vv])
        for o, m_ in zip(offc, s_ / sel.sum()):
            prof_rows.append(dict(time_ns=T, reference="track_min_window", offset_strips=o, mean_fraction=m_))
        off_lead = (k[None, None, :] - lead[..., None]).astype(float)[ok]
        f2, v2 = fz[ok], valid[ok]
        s2, _ = np.histogram(off_lead[v2], lead_edges, weights=f2[v2])
        for o, m_ in zip(leadc, s2 / ok.sum()):
            prof_rows.append(dict(time_ns=T, reference="lead_all", offset_strips=o, mean_fraction=m_))
        for m_ in range(6):
            v = cont[..., m_][ok]
            cont_rows.append(dict(time_ns=T, lead_plus_minus=m_, mean=float(v.mean()), p05=float(np.percentile(v, 5)),
                                  p01=float(np.percentile(v, 1))))
        h, _ = np.histogram(np.clip(width[ok], None, hist_edges[-1] - 1e-9), hist_edges)
        for lo, hi, cc in zip(hist_edges[:-1], hist_edges[1:], h):
            width_rows.append(dict(time_ns=T, width_lo=lo, width_hi=hi, count=int(cc)))
        for m_ in range(0, 16):
            nstr_rows.append(dict(time_ns=T, n_strips=m_, count_ge5=int(((n5 == m_) & ok).sum()),
                                  count_ge10=int(((n10 == m_) & ok).sum())))
        for lo, hi in zip(tw_edges[:-1], tw_edges[1:]):
            sl = ok & (atw >= lo) & (atw < hi)
            if sl.sum() > 20:
                v = width[sl]
                tw_rows.append(dict(time_ns=T, theta_w_lo=lo, theta_w_hi=hi, n=int(sl.sum()), median=float(np.median(v)),
                                    p16=float(np.percentile(v, 16)), p84=float(np.percentile(v, 84)),
                                    edge_mean=float(edge[sl].mean()), window_median=float(np.median(NS[sl]))))
        tr = [r for r in prof_rows if r["time_ns"] == T and r["reference"] == "track_min_window"]
        out_est, slope = tail_outside(np.array([r["offset_strips"] for r in tr]), np.array([r["mean_fraction"] for r in tr]),
                                      half_window=(nmin - 1) / 2)
        summ[f"t{T}"] = dict(
            muon_planes=int(ok.sum()), min_window_muon_planes=int(sel.sum()),
            width_median=float(np.median(width[ok])), width_mean=float(width[ok].mean()),
            width_p16=float(np.percentile(width[ok], 16)), width_p84=float(np.percentile(width[ok], 84)),
            width_median_theta_w_lt10=float(np.median(width[ok & (atw < 10)])),
            width_median_min_window=float(np.median(width[sel])),
            n5_median=float(np.median(n5[ok])), n10_median=float(np.median(n10[ok])),
            lead_frac_median=float(np.median(lead_frac[ok])),
            contained_lead_pm1_mean=float(cont[..., 1][ok].mean()), contained_lead_pm2_mean=float(cont[..., 2][ok].mean()),
            contained_lead_pm2_p01=float(np.percentile(cont[..., 2][ok], 1)),
            contained_lead_pm5_mean=float(cont[..., 5][ok].mean()),
            edge_strips_mean=float(edge[ok].mean()), edge_strips_p99=float(np.percentile(edge[ok], 99)),
            edge_strips_mean_min_window=float(edge[sel].mean()),
            negative_fraction_mean=float(neg[ok].mean()),
            beyond_min_window_tail_estimate=out_est, tail_log_slope_per_strip=slope)
    for name, rows in (("profile", prof_rows), ("containment", cont_rows), ("width_hist", width_rows),
                       ("nstrips", nstr_rows), ("width_vs_theta_w", tw_rows), ("window_sizes", win_rows)):
        with open(pd_dir / f"{name}.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    (d / "summary.json").write_text(json.dumps(summ, indent=2))

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    col = {100: "#1F5FBF", 500: "#D55E00", 7000: "#6A3D9A"}
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for T in TIMES:
        tr = [r for r in prof_rows if r["time_ns"] == T and r["reference"] == "track_min_window"]
        o = np.array([r["offset_strips"] for r in tr]); m = np.array([r["mean_fraction"] for r in tr])
        ax[0].plot(o[m > 0], m[m > 0], "o-", color=col[T], label=f"{T} ns")
        if (m < 0).any():
            ax[0].plot(o[m < 0], -m[m < 0], "o", mfc="white", color=col[T])
        cr = [r for r in cont_rows if r["time_ns"] == T]
        ax[1].plot([r["lead_plus_minus"] for r in cr], [r["mean"] for r in cr], "o-", color=col[T], label=f"{T} ns, mean")
        ax[1].plot([r["lead_plus_minus"] for r in cr], [r["p01"] for r in cr], "s--", color=col[T], mfc="white",
                   label=f"{T} ns, 1st percentile")
        wr = [r for r in width_rows if r["time_ns"] == T]
        ax[2].stairs([r["count"] for r in wr], [wr[0]["width_lo"]] + [r["width_hi"] for r in wr], color=col[T], label=f"{T} ns")
    ax[0].set_yscale("log"); ax[0].set_xlabel(f"strip offset from the track ({nmin}-strip windows)")
    ax[0].set_ylabel("mean |fraction of plane charge| (open: negative)")
    ax[1].set_xlabel("strips kept: lead +- n"); ax[1].set_ylabel("fraction of the plane charge"); ax[1].set_ylim(0, 1.05)
    ax[2].set_xlabel("RMS cluster width per muon and plane (strips)"); ax[2].set_ylabel("muon-planes")
    for x in ax:
        x.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(d / "cluster_shape.png", dpi=150)
    print(json.dumps(summ, indent=2))


# ----------------------------------------------------------------------------------------------------- selftest
def selftest():
    labels = np.arange(100, 111)
    x = 105.2
    q = np.exp(-0.5 * ((labels - x) / 1.0) ** 2)
    m = metrics(q[None], labels, np.array([x]))
    assert abs(m["width"][0] - 1.0) < .02, m["width"]
    assert m["lead"][0] == 5 and abs(m["cont"][0, 5] - 1) < 1e-12
    off = np.arange(-30, 31, 1.0)
    prof = np.exp(-0.8 * np.abs(off)); prof /= prof.sum()
    est, b = tail_outside(off, prof, 5)
    true = prof[np.abs(off) > 5].sum()
    assert abs(b + .8) < 1e-9 and abs(est - true) / true < .05, (est, true, b)
    print("selftest passed")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = cli.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract"); e.add_argument("--run", required=True); e.add_argument("--per-muon", required=True); e.add_argument("--out", required=True)
    p = sub.add_parser("plot"); p.add_argument("dir")
    sub.add_parser("selftest")
    a = cli.parse_args()
    if a.cmd == "extract":
        extract(a)
    elif a.cmd == "plot":
        plot(a)
    else:
        selftest()
