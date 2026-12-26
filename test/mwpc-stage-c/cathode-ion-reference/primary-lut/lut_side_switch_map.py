#!/usr/bin/env python3
"""Where does avalanche charge form on the other side of the wire plane from its primary electron?  (2026-12-26)

Read-only look into the frozen LUT2 (lut.npz + lut.json); no simulation is run and nothing in the LUT is changed.

Background: in the particle-gun charge scan the mean A0 is zero at every point and the avalanche charge per electron
does not depend on the birth side, yet tilted tracks have a mean A_aval of up to +-0.2.  All of it comes from charge
whose avalanche forms on the opposite side of the wire plane to its electron's birth, and the sign follows x, the
distance from the nearest wire to the point where the track crosses the wire plane.  This script measures the
side-switching share in the LUT itself, as a function of the birth point, and predicts the mean A_aval of a straight
track from it.

  python3 lut_side_switch_map.py --out NEW_DIR [--lut $R/lut_20261130T190842Z] [--gun TABLE.csv ...]
  python3 lut_side_switch_map.py selftest

Two versions of the map:
  records : every Garfield++ record on its own, in fine bins of its own birth point (what the drift physics gives);
  cells   : what the chain actually draws: a record picked uniformly from the pool of the birth point's LUT cell
            (cell draw, as in strip_incidence_scan.py), so the share is averaged over the cell (default 0.1 x 0.2 mm).
If both predict the gun points, the effect is the drift physics in the records; if only 'cells' does, it comes from
the cell averaging.

Frame (folded, as in the LUT): du = |u - u_wire| in [0, 1.5] mm, v = |v| in [0, 3] mm; a record's birth side is
'upper' in this frame, and its cloud's upper charge is N (1 + A) / 2, so the switched charge is N (1 - A) / 2.

Prediction for a straight track (entry at v = -3 mm, u = u_wire + d_in, slope tan(theta_u)): electrons spread evenly
along v; each takes the mean same-side and switched charge of its (du, v) bin; predicted mean A_aval =
(Q_upper - Q_lower) / (Q_upper + Q_lower).  This is the expected value from the map alone (no clusters, no
event-by-event ratio), meant to test the mechanism, not to replace the chain.

Outputs (new directory): switch_maps.png/.pdf, switch_profiles.png/.pdf, prediction.png/.pdf, prediction.csv,
map_records.csv, map_cells.csv, summary.json.  --gun overlays particle-gun points (charge_scan_gun.py tables) only.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
PITCH = 3.0
V_GAS = 2.99987792969
IDRE = r"^cg_p(?P<p>[0-9.]+)_d(?P<d>[+-]\d{4})_tu(?P<tu>[+-]\d{2})_tw(?P<tw>[+-]\d{2})_\d{5}$"
FINE = 0.025                                   # record-map bin [mm]
PRED_D = np.round(np.arange(0.0, 1.5, 0.025), 3)
PRED_TU = (-30, -20, -10, -5, 5, 10, 20, 30)


def record_charges(z):
    """per record: birth (du, v) in the folded frame, same-side and switched cloud charge [fC]"""
    first, n = z["rec_first"].astype(np.int64), z["rec_n"].astype(np.int64)
    N, A = z["cl_N_fC"].astype(float), z["cl_A"].astype(float)
    owner = np.repeat(np.arange(len(n)), n)
    start = np.cumsum(n) - n                                   # position of each record's first cloud in 'owner' order
    idx = np.repeat(first, n) + (np.arange(int(n.sum())) - np.repeat(start, n))
    same = np.bincount(owner, weights=N[idx] * (1 + A[idx]) / 2, minlength=len(n))
    sw = np.bincount(owner, weights=N[idx] * (1 - A[idx]) / 2, minlength=len(n))
    return pd.DataFrame(dict(du=z["rec_du"].astype(float), v=z["rec_v"].astype(float), same=same, sw=sw,
                             cell=z["rec_cell"].astype(int)))


def cell_means(z, R, grid):
    """mean same-side and switched charge of the record pool each LUT cell draws from"""
    ps, pi = z["pool_start"].astype(np.int64), z["pool_idx"].astype(np.int64)
    nc = len(ps) - 1
    cid = np.repeat(np.arange(nc), np.diff(ps))
    cnt = np.maximum(np.diff(ps), 1)
    same = np.bincount(cid, weights=R.same.to_numpy()[pi], minlength=nc) / cnt
    sw = np.bincount(cid, weights=R.sw.to_numpy()[pi], minlength=nc) / cnt
    iu, iv = np.arange(nc) // grid["n_v"], np.arange(nc) % grid["n_v"]
    return pd.DataFrame(dict(cell=np.arange(nc), du_lo=grid["du_lo_mm"] + iu * grid["du_bin_mm"],
                             v_lo=grid["v_lo_mm"] + iv * grid["v_bin_mm"], pool=np.diff(ps), same=same, sw=sw))


def record_map(R):
    nu, nv = int(round(1.5 / FINE)), int(round(3.0 / FINE))
    iu = np.clip((R.du.to_numpy() / FINE).astype(int), 0, nu - 1)
    iv = np.clip((R.v.to_numpy() / FINE).astype(int), 0, nv - 1)
    k = iu * nv + iv
    n = np.bincount(k, minlength=nu * nv)
    same = np.bincount(k, weights=R.same, minlength=nu * nv)
    sw = np.bincount(k, weights=R.sw, minlength=nu * nv)
    M = pd.DataFrame(dict(du_lo=(np.arange(nu * nv) // nv) * FINE, v_lo=(np.arange(nu * nv) % nv) * FINE, records=n,
                          same=np.where(n > 0, same / np.maximum(n, 1), np.nan), sw=np.where(n > 0, sw / np.maximum(n, 1), np.nan)))
    return M, nu, nv


def predict(lookup, d, tu, steps=1200):
    v = np.linspace(-V_GAS, V_GAS, steps + 1)
    v = 0.5 * (v[1:] + v[:-1])
    u = d + (v + V_GAS) * math.tan(math.radians(tu))
    du = (u + PITCH / 2) % PITCH - PITCH / 2
    same, sw = lookup(np.abs(du), np.abs(v))
    up = np.where(v > 0, same, sw).sum()
    low = np.where(v > 0, sw, same).sum()
    return (up - low) / (up + low) if up + low > 0 else np.nan


def xcross(d, tu):
    """x: where the track crosses the wire plane, from the nearest wire; > 0 when the upper half is the nearer half"""
    uc = d + V_GAS * math.tan(math.radians(tu))
    uc = (uc + PITCH / 2) % PITCH - PITCH / 2
    return -math.copysign(1.0, tu) * uc if tu else 0.0


def lookups(R, C, grid):
    M, nu, nv = record_map(R)
    s_rec = M.same.fillna(0).to_numpy().reshape(nu, nv)
    w_rec = M.sw.fillna(0).to_numpy().reshape(nu, nv)
    s_c, w_c = C.same.to_numpy(), C.sw.to_numpy()

    def rec(du, v):
        iu = np.clip((du / FINE).astype(int), 0, nu - 1)
        iv = np.clip((v / FINE).astype(int), 0, nv - 1)
        return s_rec[iu, iv], w_rec[iu, iv]

    def cel(du, v):
        iu = np.clip(np.floor((du - grid["du_lo_mm"]) / grid["du_bin_mm"]).astype(int), 0, grid["n_du"] - 1)
        iv = np.clip(np.floor((v - grid["v_lo_mm"]) / grid["v_bin_mm"]).astype(int), 0, grid["n_v"] - 1)
        c = iu * grid["n_v"] + iv
        return s_c[c], w_c[c]
    return M, rec, cel


def load_gun(paths):
    out = []
    for p in paths:
        D = pd.read_csv(Path(p).expanduser())
        m = D.id.str.extract(IDRE)
        if m.isna().any().any():
            sys.exit(f"{p}: not a charge_scan_gun table")
        D["d_set"], D["tu_set"], D["tw_set"] = m.d.astype(int) / 1000.0, m.tu.astype(int), m.tw.astype(int)
        D = D[D.complete & (D.tw_set == 0) & (D.d_set >= 0)]
        g = D.groupby(["d_set", "tu_set"]).A_aval.agg(["mean", "sem", "size"]).reset_index()
        g["x"] = [xcross(d, t) for d, t in zip(g.d_set, g.tu_set)]
        out.append(g)
    return pd.concat(out, ignore_index=True) if out else None


def run(lut_dir, out, gun):
    import atlas_style as S
    import matplotlib.pyplot as plt
    S.style(10.5)
    meta = json.loads((lut_dir / "lut.json").read_text())
    grid = meta["grid"]
    if not grid.get("fold", True):
        sys.exit("this script expects the folded LUT frame")
    grid.setdefault("n_du", int(round((1.5 - grid["du_lo_mm"]) / grid["du_bin_mm"])))
    grid.setdefault("n_v", int(round((3.0 - grid["v_lo_mm"]) / grid["v_bin_mm"])))
    z = dict(np.load(lut_dir / "lut.npz"))
    R = record_charges(z)
    C = cell_means(z, R, grid)
    M, rec, cel = lookups(R, C, grid)
    out.mkdir(parents=True)
    M.to_csv(out / "map_records.csv", index=False)
    C.to_csv(out / "map_cells.csv", index=False)
    share = lambda s, w: np.where(s + w > 0, w / np.maximum(s + w, 1e-30), np.nan)

    # ---- maps
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8), gridspec_kw=dict(width_ratios=[1, 1, 1]))
    nu, nv = int(round(1.5 / FINE)), int(round(3.0 / FINE))
    Mr = share(M.same.to_numpy(), M.sw.to_numpy()).reshape(nu, nv)
    Mc = share(C.same.to_numpy(), C.sw.to_numpy()).reshape(grid["n_du"], grid["n_v"])
    for ax, Mx, ext, ttl, vmax in ((axs[0], Mr, (0, 1.5, 0, 3), "Garfield++ records (bins 25 µm)", 0.5),
                                   (axs[1], Mc, (grid["du_lo_mm"], 1.5, grid["v_lo_mm"], 3), f"LUT cells as drawn ({grid['du_bin_mm']} × {grid['v_bin_mm']} mm)", 0.5),
                                   (axs[2], Mr, (0, 1.5, 0, 3), "records, zoom near the wire plane", 0.5)):
        im = ax.imshow(Mx.T, origin="lower", extent=ext, aspect="auto", cmap="viridis", vmin=0, vmax=vmax, interpolation="nearest")
        S.axes(ax, "birth |u − u$_{wire}$| [mm]", "birth |v| (distance from the wire plane) [mm]")
        ax.set_title(ttl, fontsize=10)
    axs[2].set_ylim(0, 0.6)
    fig.colorbar(im, ax=axs, fraction=0.02, pad=0.01).set_label("share of avalanche charge formed on the other side")
    fig.text(0.99, 0.99, "frozen LUT2, folded frame (du = 0 and 1.5 mm, v = 0 are mirror planes)", ha="right", va="top", fontsize=8.5)
    fig.savefig(out / "switch_maps.png", dpi=170)
    fig.savefig(out / "switch_maps.pdf")
    plt.close(fig)

    # ---- profiles against v for bands of du
    fig, ax = plt.subplots(figsize=(7.5, 5))
    bands = [(0.0, 0.3), (0.3, 0.6), (0.6, 0.9), (0.9, 1.2), (1.2, 1.5)]
    cols = plt.cm.viridis(np.linspace(0.05, 0.9, len(bands)))
    vb = np.arange(0, 1.0 + 1e-9, 0.025)
    prof = {}
    for (lo, hi), col in zip(bands, cols):
        Rb = R[(R.du >= lo) & (R.du < hi)]
        k = np.digitize(Rb.v, vb) - 1
        y = [Rb.sw[k == i].sum() / max((Rb.sw[k == i] + Rb.same[k == i]).sum(), 1e-30) if (k == i).sum() >= 10 else np.nan
             for i in range(len(vb) - 1)]
        ax.plot(0.5 * (vb[1:] + vb[:-1]), y, "-", color=col, lw=1.8, label=f"records, |du| {lo:.1f}–{hi:.1f} mm")
        Cb = C[(C.du_lo >= lo - 1e-9) & (C.du_lo < hi - 1e-9)]
        g = Cb.groupby("v_lo").apply(lambda t: t.sw.sum() / max((t.sw + t.same).sum(), 1e-30))
        g = g[g.index < 1.0]
        ax.step(list(g.index) + [g.index[-1] + grid["v_bin_mm"]], list(g.values) + [g.values[-1]], where="post", color=col, lw=1, ls="--")
        prof[f"{lo:.1f}-{hi:.1f}"] = [None if not np.isfinite(t) else round(float(t), 4) for t in y[:12]]
    ax.plot([], [], "k--", lw=1, label="LUT cells as drawn")
    S.axes(ax, "birth |v| (distance from the wire plane) [mm]", "share formed on the other side")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "switch_profiles.png", dpi=170)
    fig.savefig(out / "switch_profiles.pdf")
    plt.close(fig)

    # ---- prediction for straight tracks
    rows = [dict(d_in_mm=d, theta_u_deg=t, x_mm=xcross(d, t), A_pred_records=predict(rec, d, t), A_pred_cells=predict(cel, d, t))
            for t in PRED_TU for d in PRED_D]
    P = pd.DataFrame(rows)
    P.to_csv(out / "prediction.csv", index=False)
    G = load_gun(gun) if gun else None
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    tcol = {t: (plt.cm.Blues if t < 0 else plt.cm.Reds)(0.35 + 0.6 * abs(t) / 30) for t in PRED_TU}
    for ax, xc, xl in ((axs[0], "d_in_mm", "entry offset d$_{in}$ [mm]"), (axs[1], "x_mm", "x: where the track crosses the wire plane, from the nearest wire [mm]")):
        for t in PRED_TU:
            Pt = P[P.theta_u_deg == t].sort_values("d_in_mm").reset_index(drop=True)
            xs, yc, yr = Pt[xc].to_numpy(float), Pt.A_pred_cells.to_numpy(float), Pt.A_pred_records.to_numpy(float)
            cut = np.flatnonzero(np.abs(np.diff(xs)) > 0.5) + 1          # x wraps at the cell boundary: break the line there
            xs, yc, yr = (np.insert(arr, cut, np.nan) for arr in (xs, yc, yr))
            ax.plot(xs, yc, "-", color=tcol[t], lw=1.6, label=f"θ$_u$ = {t:+d}°".replace("-", "−") if xc == "d_in_mm" else None)
            ax.plot(xs, yr, ":", color=tcol[t], lw=1.4)
        if G is not None:
            for t, g in G.groupby("tu_set"):
                if t == 0:
                    continue
                c = tcol.get(t, "black")
                ax.errorbar(g["d_set" if xc == "d_in_mm" else "x"], g["mean"], yerr=g["sem"], fmt="o", ms=5, color=c, mfc="white", mew=1.4)
        ax.axhline(0, color="0.6", lw=0.8)
        S.axes(ax, xl, "mean A$_{aval}$")
    axs[0].plot([], [], "k-", label="predicted from LUT cells (as drawn)")
    axs[0].plot([], [], "k:", label="predicted from the records")
    if G is not None:
        axs[0].plot([], [], "o", color="0.3", mfc="white", label="particle gun (full chain)")
    axs[0].legend(fontsize=7.5, frameon=False, ncol=2)
    S.label(axs[0], 0.0, 1.1, [], step=0.07)
    fig.text(0.99, 0.99, "prediction: electrons spread evenly along a straight track, each with the mean same-side / switched charge of its birth bin",
             ha="right", va="top", fontsize=8.5)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out / "prediction.png", dpi=170)
    fig.savefig(out / "prediction.pdf")
    plt.close(fig)
    summ = dict(lut=str(lut_dir), grid=grid, records=len(R), cells=len(C),
                switched_share_all=float(R.sw.sum() / (R.sw + R.same).sum()),
                switched_share_by_v_band_records={b: prof[b] for b in prof}, v_band_edges_mm=[round(float(t), 3) for t in vb[:13]])
    if G is not None:
        Gm = G.merge(P, left_on=["d_set", "tu_set"], right_on=["d_in_mm", "theta_u_deg"], how="inner")
        summ["gun_vs_prediction"] = [dict(d=float(r.d_set), tu=int(r.tu_set), gun=round(float(r["mean"]), 4), sem=round(float(r["sem"]), 4),
                                          cells=round(float(r.A_pred_cells), 4), records=round(float(r.A_pred_records), 4)) for _, r in Gm.iterrows()]
    (out / "summary.json").write_text(json.dumps(summ, indent=1))
    print(f"wrote {out}")


def selftest():
    """synthetic LUT whose switching share rises with distance from the wire near the plane: the prediction must give
    A > 0 for x > 0, A < 0 for x < 0, zero at x = 0, and the cell and record maps must agree on a smooth map"""
    import tempfile
    rng = np.random.default_rng(5)
    grid = dict(fold=True, du_bin_mm=0.1, v_bin_mm=0.2, du_lo_mm=0.0, v_lo_mm=0.0, n_du=15, n_v=15)
    n = 60000
    du, v = rng.uniform(0, 1.5, n), rng.uniform(0, 3, n)
    psw = 0.5 * np.exp(-v / 0.15) * (du / 1.5)            # switching only near the plane, more far from the wire
    A = 1 - 2 * psw                                        # one cloud per record, N = 1
    cell = np.clip((du / 0.1).astype(int), 0, 14) * 15 + np.clip((v / 0.2).astype(int), 0, 14)
    by = [np.flatnonzero(cell == c) for c in range(225)]
    ps = np.r_[0, np.cumsum([len(b) for b in by])]
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        np.savez(td / "lut.npz", rec_first=np.arange(n), rec_n=np.ones(n, int), rec_cell=cell, rec_du=du, rec_v=v,
                 pool_start=ps, pool_idx=np.concatenate(by), cl_N_fC=np.ones(n), cl_A=A)
        (td / "lut.json").write_text(json.dumps(dict(grid=grid)))
        z = dict(np.load(td / "lut.npz"))
        R = record_charges(z)
        assert np.allclose(R.sw, psw) and np.allclose(R.same + R.sw, 1)
        C = cell_means(z, R, grid)
        _, rec, cel = lookups(R, C, grid)
        for d in (0.0, 0.25, 0.75, 1.0, 1.375):
            for t in (-20, -10, 10, 20):
                x, ar, ac = xcross(d, t), predict(rec, d, t), predict(cel, d, t)
                if abs(x) > 0.15 and abs(abs(x) - 1.5) > 0.15:
                    assert np.sign(ar) == np.sign(x) and np.sign(ac) == np.sign(x), (d, t, x, ar, ac)
                assert abs(ar - ac) < 0.03, (d, t, ar, ac)
        assert abs(predict(rec, 0.0, 0)) < 1e-9 and abs(xcross(0.75, -20) - (0.75 - V_GAS * math.tan(math.radians(20)))) < 1e-9
    print("selftest OK: record and cell maps, sign of the predicted mean A_aval follows x")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", default="run", choices=["run", "selftest"])
    ap.add_argument("--lut", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs/lut_20261130T190842Z")
    ap.add_argument("--gun", nargs="*", default=[], help="charge_scan_gun.py crossing tables to overlay (gun points only)")
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.mode == "selftest":
        return selftest()
    if not a.out:
        sys.exit("--out NEW_DIR is required")
    out = Path(a.out).expanduser()
    if out.exists():
        sys.exit(f"refusing to overwrite existing {out}")
    run(a.lut.expanduser(), out, a.gun)


if __name__ == "__main__":
    main()
