#!/usr/bin/env python3
"""Follow-up to the discussion with Sasha of 27 December 2026.  Read-only on every existing run; new outputs only.

  prepare   finer grid at 10 GeV/c: 16 entry points (0 ... 1.4 mm in 0.1 mm steps, 1.45 mm) x 13 angles theta_u
            (-30 ... +30 deg in 5 deg steps), theta_w = 0; then the unchanged stages of strip_incidence_scan.py
  azimuth   how far does ONE avalanche spread around its wire in the frozen LUT2 (Garfield++, no photons)?
            r1 = |<exp(i phi)>| of the ion births; Gaussian-equivalent FWHM = 2.355 sqrt(-2 ln r1)
  wires     per muon, from the existing moments files: upper/lower charge on each wire separately, and the
            charge-weighted mean height of the ion births <sin phi> (upper = v > 0)
  selftest"""
import argparse, math, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
D = tuple(round(.1 * i, 3) for i in range(15)) + (1.45,)
TU = tuple(range(-30, 31, 5))


def fresh(p):
    p = Path(p).expanduser()
    if p.exists(): sys.exit(f"refusing to overwrite existing {p}")
    p.mkdir(parents=True); return p


def prepare(a):
    import charge_scan_targeted as CT
    CT.points = lambda n: [("G", d, float(t), 0.0, n) for d in D for t in TU]
    CT.SALT = "sasha-dense-20261227"
    CT.cmd_prepare(a)


def azimuth(a):
    out = fresh(a.out); z = np.load(Path(a.root).expanduser() / "lut_20261130T190842Z/lut.npz")
    C = pd.DataFrame({k: z["cl_" + k].astype(float) for k in ("N_fC", "C1", "S1", "A", "rows")})
    C["r1"] = np.hypot(C.C1, C.S1).clip(upper=1 - 1e-9)
    C["r1c"] = np.sqrt(((C.rows * C.r1 ** 2 - 1) / (C.rows - 1).clip(lower=1)).clip(1e-6, 1 - 1e-9))   # finite-sample correction
    C["fwhm_deg"] = np.degrees(2.3548 * np.sqrt(-2 * np.log(C.r1c)))
    G = C[C.rows >= 50]; e = np.array([0, 1, 2, 4, 8, 16, 32, 1e9]); w = G.N_fC / G.N_fC.sum()
    T = G.groupby(pd.cut(G.N_fC, e), observed=True).agg(clouds=("N_fC", "size"), mean_charge_fC=("N_fC", "mean"), mean_r1=("r1c", "mean"), median_fwhm_deg=("fwhm_deg", "median"), mean_abs_A=("A", lambda v: v.abs().mean()), share_charge=("N_fC", lambda v: v.sum() / G.N_fC.sum()))
    T.to_csv(out / "azimuth_by_charge.csv", float_format="%.6g")
    h, ed = np.histogram(G.fwhm_deg.clip(upper=359.9), np.arange(0, 361, 5)); hw = np.histogram(G.fwhm_deg.clip(upper=359.9), ed, weights=G.N_fC)[0]
    pd.DataFrame(dict(lo_deg=ed[:-1], hi_deg=ed[1:], clouds=h, charge_fC=hw)).to_csv(out / "azimuth_hist.csv", index=False, float_format="%.6g")
    print(T.round(3).to_string()); print(f"clouds {len(G)} of {len(C)} (at least 50 stored ions); charge-weighted mean r1 {(w * G.r1c).sum():.3f}")


def wires(a):
    base = Path(a.root).expanduser() / ("strip_incidence_" + a.tag) / "scan"; out = Path(a.out).expanduser()
    if out.exists(): sys.exit(f"refusing to overwrite existing {out}")
    if not (base / "k2a_jobs.csv").is_file(): sys.exit(f"missing {base}/k2a_jobs.csv")
    T = pd.read_csv(a.table, low_memory=False).set_index("id"); R = []; files = sorted((base / "moments").glob("*.moments.csv"))
    for f in files:
        i = f.name[:-len(".moments.csv")]
        if i not in T.index: continue
        m = pd.read_csv(f); n, s, w = m.N_fC.to_numpy(float), m.A.to_numpy(float), m.wire.to_numpy(int); k = int(T.at[i, "k_ref"]); q = n.sum()
        if q <= 0: continue
        r = dict(id=i, Q_fC=q, A_aval=(n * s).sum() / q, mean_sin=(n * m.S1).sum() / q, mean_cos=(n * m.C1).sum() / q, clouds=len(m))
        for j in (-1, 0, 1):
            g = w == k + j; Q = n[g].sum(); r[f"Q_wire{j:+d}_fC"] = Q; r[f"A_wire{j:+d}"] = (n[g] * s[g]).sum() / Q if Q > 0 else np.nan
        R.append(r)
    R = pd.DataFrame(R)
    if not len(R): sys.exit("no muon of the table has a moments file")
    d = (R.A_aval - T.A_aval.reindex(R.id).to_numpy()).abs().max()
    if d > 1e-6: sys.exit(f"A_aval differs from the table by {d}")
    out.parent.mkdir(parents=True, exist_ok=True); R.to_csv(out, index=False, float_format="%.7g"); print(f"{len(R)} muons -> {out}; A_aval equals the table within {d:.1e}")


def selftest(a):
    rng = np.random.default_rng(1)
    with tempfile.TemporaryDirectory() as t:
        t = Path(t); L = t / "lut_20261130T190842Z"; L.mkdir(); n = 3000; sig = math.radians(40); o = {k: [] for k in ("N_fC", "C1", "S1", "A", "rows")}
        for _ in range(n):
            p = rng.uniform(0, 2 * np.pi) + rng.normal(0, sig, 256)
            for k, v in zip(o, (rng.exponential(5), np.cos(p).mean(), np.sin(p).mean(), np.sign(np.sin(p)).mean(), 256)): o[k].append(v)
        np.savez(L / "lut.npz", **{"cl_" + k: np.array(v) for k, v in o.items()}); azimuth(argparse.Namespace(root=t, out=t / "az")); r = pd.read_csv(t / "az/azimuth_by_charge.csv"); assert abs(r.median_fwhm_deg.mean() - 2.3548 * 40) < 2
        b = t / "strip_incidence_x/scan"; (b / "moments").mkdir(parents=True); (b / "k2a_jobs.csv").write_text("id\n")
        pd.DataFrame(dict(wire=[5, 5, 6], N_fC=[1., 3., 4.], A=[1., -1., .5], S1=[.8, -.8, .3], C1=[0., 0., .5])).to_csv(b / "moments/m1.moments.csv", index=False); pd.DataFrame(dict(id=["m1"], k_ref=[5], A_aval=[0.])).to_csv(t / "tab.csv", index=False)
        wires(argparse.Namespace(root=t, tag="x", table=t / "tab.csv", out=t / "w.csv")); w = pd.read_csv(t / "w.csv").iloc[0]; assert abs(w["A_wire+0"] + .5) < 1e-6 and abs(w["A_wire+1"] - .5) < 1e-6 and abs(w.mean_sin + .05) < 1e-6
    assert len(D) * len(TU) == 208; print("SELFTEST PASS")


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); s = p.add_subparsers(dest="c", required=True)
for c in ("prepare", "azimuth", "wires", "selftest"):
    q = s.add_parser(c); q.add_argument("--root", default="~/na6p/primary_lut_2100_runs")
    if c == "prepare": q.add_argument("--tag", required=True); q.add_argument("--per-point", type=int, default=1000); q.add_argument("--momentum", type=float, default=10.)
    if c in ("azimuth", "wires"): q.add_argument("--out", required=True)
    if c == "wires": q.add_argument("--tag", required=True); q.add_argument("--table", required=True)
if __name__ == "__main__": a = p.parse_args(); globals()[a.c](a)
