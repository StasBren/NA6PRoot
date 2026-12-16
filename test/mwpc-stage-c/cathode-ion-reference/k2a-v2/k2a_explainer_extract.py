#!/usr/bin/env python3
"""Real-data extracts for the detailed K2A explanation deck (Claude, 2026-12-16).

DIAGNOSTIC ONLY. Writes one new folder, $R/k2a_explainer_<tag>; reads and never modifies:
  frozen central33 v2 kernel (K.npy, kernel.json)                 production kernel, pinned by sha256
  central33 v1 full RKF ion paths (paths/vertices.f64, grid.csv)    the 1,656 paths the kernel was built from
  frozen spectral weighting LUT (+ its module)                     the same weighting potential as S0 and the kernel
  full_crossing_lut2_validation_v1 (micro/main_s*/{reservoir,clouds}.csv, electrons.csv, selection.csv)
                                                                   real microscopic clouds, up to 64 sampled ions each
  S0 transport executable + frozen Ar+ mobility                    only to re-drift the ions of 3 example clouds
All input hashes are checked against the frozen records (central33 v2 summary.json, c33_s0_crossings_v1 plan.json).

What it computes (all on the frozen inputs, nothing fitted):
  1. G: single-ion induced charge per unit charge, exactly as build_central.py does it (path position at tau,
     phi from the LUT, minus phi at tau[0]), for all 23 radii x 72 start angles, on the 11 strips of a cloud at
     D0 = 0.51 mm (a D node: every strip lands on a node), at a subset of the kernel's tau nodes plus 100/500/1000/7000 ns.
  2. Check: the kernel basis B (7 x 72, as in build_central.py) applied to G reproduces the frozen K at those nodes.
  3. For every cloud of the full-crossing sample: its sampled ions summed one by one through G (linear in ln r and in
     angle, the cloud at one time and one D like K2A), against the moment models K0, K1, K1A, K2, K2A built from the
     SAME sampled ions with the evaluator's coefficient formula (K2AStripEvaluatorCentral33.hh). Isolates the
     angular/radial compression; table interpolation in D and time is not involved.
  4. Three real muon example clouds (on top / wrapped / below): ions, moments, the five models, the ion-by-ion table
     sum, and S0: every sampled ion re-drifted by the frozen S0 transport, each at its own w.
  5. Pictures: the 72 central33 paths from r = 15 um, the weighting potential of one U strip over the cross-section.
Each output file stays below ~1 MB so that it can be copied off the machine.

  python3 k2a_explainer_extract.py [--tag v1] [--workers-free]
"""
import argparse
import hashlib
import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EFC = 1.602176634e-4                      # fC per elementary charge
PITCH, TAN, WIRE_R_MM = 1.7, 0.1, 0.015
OFF = np.arange(-5, 6)                    # 11 strips, as the evaluator (half_strips = 5)
D0 = 0.51                                 # mm, a D node (3 x 0.17)
EXTRA_TAU = [100.0, 500.0, 1000.0, 7000.0]
REPORT_TAU = [100.0, 500.0, 7000.0]
MODELS = [("K0", 0, False), ("K1", 1, False), ("K1A", 1, True), ("K2", 2, False), ("K2A", 2, True)]


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def pinned(path, expected, what):
    path = Path(path)
    need(path.is_file(), f"missing {what}: {path}")
    got = sha(path)
    need(got == expected, f"{what} hash mismatch: {path} {got} != {expected}")
    return path


# --------------------------------------------------------------------------- basis (build_central.py, unchanged)
def basis(M):
    th = (np.arange(M) + .5) * 2 * np.pi / M
    sm = np.sign(np.sin(th))
    B = [np.full(M, 1 / M)]
    for n in (1, 2):
        B.extend([2 / M * np.cos(n * th), 2 / M * np.sin(n * th)])
    for n in (1, 2):
        sp = sm - sm.mean()
        for j in range(1, n + 1):
            for b in (np.cos(j * th), np.sin(j * th)):
                sp = sp - b * (sp @ b) / (b @ b)
        B.append(sp)
    return th, sm, np.asarray(B)          # rows K0 Kc1 Ks1 Kc2 Ks2 KA1 KA2


def coefficients(M, th, sm, B, nmax, hemi, C1, S1, C2, S2, A):
    """Evaluator coefficients (K2AStripEvaluatorCentral33.hh) -> weights on the 7 basis rows."""
    w = np.zeros(7)
    w[0] = 1.0
    Cn = {1: (C1, S1), 2: (C2, S2)}
    a0s = sm.sum() / M
    for n in range(1, nmax + 1):
        w[2 * n - 1], w[2 * n] = Cn[n]
        cm = (np.cos(n * th) @ sm, np.sin(n * th) @ sm)
        a0s += (2.0 / M) * (Cn[n][0] * cm[0] + Cn[n][1] * cm[1])
    if hemi:
        row = 4 + nmax                    # KA1 -> 5, KA2 -> 6
        w[row] = (A - a0s) / (B[row] @ sm)
    return w


# --------------------------------------------------------------------------- inputs
def load_inputs(a):
    R = a.root.resolve()
    plan = json.loads((R / "c33_s0_crossings_v1/plan.json").read_text())["hashes"]
    v2 = json.loads((R / "k2a_central33_v2/summary.json").read_text())["sha256"]
    kdir = R / "k2a_central33_v2/kernel"
    for name in ("K.npy", "kernel.json"):
        pinned(kdir / name, v2[str(kdir / name)], "central33 v2 " + name)
        need(plan[str(kdir / name)] == v2[str(kdir / name)], "plan and v2 summary disagree on " + name)
    meta = json.loads((kdir / "kernel.json").read_text())
    ax = meta["green_axes"]
    need(meta["basis"] == ["K0", "Kc1", "Ks1", "Kc2", "Ks2", "KA1", "KA2"], "basis names")
    grid = Path(ax["grid"])
    pinned(grid / "vertices.f64", v2[str(grid / "vertices.f64")], "central33 RKF vertices")
    pinned(grid / "grid.csv", v2[str(grid / "grid.csv")], "central33 grid.csv")
    lut_path = Path(ax["lut"])
    pinned(lut_path, ax["lut_sha256"], "spectral weighting LUT")
    mods = [p for p in plan if p.endswith("p3_spectral_weighting_lut.py")]
    need(len(mods) == 1, "weighting module not in the S0 plan")
    mod_path = pinned(mods[0], plan[mods[0]], "weighting module")
    greens = [p for p in plan if p.endswith("p3_green_grid_paths")]
    mobs = [p for p in plan if "IonMobility" in p]
    need(len(greens) == 1 and len(mobs) == 1, "S0 transport/mobility not in the S0 plan")
    green = pinned(greens[0], plan[greens[0]], "S0 transport executable")
    mobility = pinned(mobs[0], plan[mobs[0]], "Ar+ mobility")
    sys.path.insert(0, str(mod_path.parent))
    spec = importlib.util.spec_from_file_location("p3_spectral_weighting_lut", mod_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    need(abs(mod.P - PITCH) < 1e-12 and abs(mod.A - TAN) < 1e-12, "weighting model pitch/stereo")
    lut = mod.WeightingLUT(lut_path)
    K = np.load(kdir / "K.npy", mmap_mode="r")
    need(list(K.shape) == meta["shape"], "K shape")
    seal = dict(l.split("=", 1) for l in (grid / "complete.txt").read_text().splitlines() if "=" in l)
    nv = int(seal["vertices"])
    V = np.memmap(grid / "vertices.f64", dtype="<f8", mode="r", shape=(nv, 3))
    rows = pd.read_csv(grid / "grid.csv")
    return dict(R=R, K=K, ax=ax, lut=lut, V=V, rows=rows, green=green, mobility=mobility,
                hashes={"K.npy": v2[str(kdir / "K.npy")], "kernel.json": v2[str(kdir / "kernel.json")],
                        "vertices.f64": v2[str(grid / "vertices.f64")], "lut": ax["lut_sha256"],
                        "module": plan[mods[0]], "green": plan[greens[0]], "mobility": plan[mobs[0]]})


# --------------------------------------------------------------------------- 1. G from the archived paths
def compute_G(inp, tau_out, Ds):
    ax, V, rows, lut = inp["ax"], inp["V"], inp["rows"], inp["lut"]
    r, theta = np.asarray(ax["r_um"]), np.asarray(ax["theta_deg"])
    nr, M, nt, ns = len(r), len(theta), len(tau_out), len(Ds)
    G = np.empty((2, nr, M, ns, nt))
    PHI0 = np.empty((2, nr, M, ns))
    paths = []
    off = 0
    for ir in range(nr):
        for it in range(M):
            row = rows.iloc[ir * M + it]
            n = int(row.vertices)
            need(int(row.first_vertex) == off and math.isclose(row.r_um, r[ir], rel_tol=1e-13)
                 and math.isclose(row.theta_deg, theta[it], rel_tol=1e-13), "grid row identity")
            v = np.asarray(V[off:off + n])
            off += n
            need(abs(v[0, 0]) < 1e-8 and np.all(np.diff(v[:, 0]) > 0), "invalid path")
            x = np.column_stack([np.interp(tau_out, v[:, 0], v[:, i]) for i in (1, 2)])
            for si, sgn in enumerate((1.0, -1.0)):
                phi = lut.upper(np.repeat(sgn * x, ns, axis=0), np.tile(Ds, nt)).reshape(nt, ns)
                G[si, ir, it] = (phi - phi[0]).T
                PHI0[si, ir, it] = phi[0]
            if ir == 0:
                k = np.unique(np.linspace(0, n - 1, 160).astype(int))
                paths.append(v[k].astype(np.float32))
        print(f"  G radius {ir + 1}/{nr}", flush=True)
    return G, PHI0, paths


# --------------------------------------------------------------------------- 3. clouds
def load_clouds(R):
    D = R / "full_crossing_lut2_validation_v1"
    res = pd.concat([pd.read_csv(p, float_precision="round_trip") for p in sorted((D / "micro").glob("main_s*/reservoir.csv"))],
                    ignore_index=True)
    cl = pd.concat([pd.read_csv(p, float_precision="round_trip") for p in sorted((D / "micro").glob("main_s*/clouds.csv"))],
                   ignore_index=True)
    el = pd.read_csv(D / "electrons.csv")
    sel = pd.read_csv(D / "selection.csv")
    pdg = el.merge(sel[["source", "panel_id", "pdg"]], on=["source", "panel_id"], how="left").set_index("id").pdg.fillna(0)
    return res, cl, pdg


def interp_G(G, lnr_nodes, M, r_um, th):
    """Linear in ln r and (periodic) in angle; returns (2, n_ions, ns, nt)."""
    lr = np.log(r_um)
    j = np.clip(np.searchsorted(lnr_nodes, lr) - 1, 0, len(lnr_nodes) - 2)
    fr = np.clip((lr - lnr_nodes[j]) / (lnr_nodes[j + 1] - lnr_nodes[j]), 0.0, 1.0)
    x = np.mod(th, 2 * np.pi) * M / (2 * np.pi) - 0.5
    i0 = np.floor(x).astype(int)
    ft = x - i0
    i0 %= M
    i1 = (i0 + 1) % M
    out = 0
    for jj, wr in ((j, 1 - fr), (j + 1, fr)):
        for ii, wt in ((i0, 1 - ft), (i1, ft)):
            out = out + G[:, jj, ii] * (wr * wt)[None, :, None, None]
    return out


def moments(q, r_um, th):
    n = q.sum()
    m = lambda a: float(np.dot(q, a) / n)  # noqa: E731
    return dict(N_fC=float(n), r_eff_um=math.exp(m(np.log(r_um))), C1=m(np.cos(th)), S1=m(np.sin(th)),
                C2=m(np.cos(2 * th)), S2=m(np.sin(2 * th)), A=m(np.sign(np.sin(th))))


def model_Q(G, lnr_nodes, Bk, th_g, sm, mo):
    """Per-unit-charge models at r_eff: K = B.G interpolated linearly in ln r (as the evaluator), x coefficients."""
    lr = math.log(mo["r_eff_um"])
    j = int(np.clip(np.searchsorted(lnr_nodes, lr) - 1, 0, len(lnr_nodes) - 2))
    fr = (lr - lnr_nodes[j]) / (lnr_nodes[j + 1] - lnr_nodes[j])
    Kr = (1 - fr) * np.tensordot(Bk, G[:, j], axes=(1, 1)) + fr * np.tensordot(Bk, G[:, j + 1], axes=(1, 1))
    out = {}
    M = len(th_g)
    for name, nmax, hemi in MODELS:
        w = coefficients(M, th_g, sm, Bk, nmax, hemi, mo["C1"], mo["S1"], mo["C2"], mo["S2"], mo["A"])
        out[name] = np.tensordot(w, Kr, axes=(0, 0))            # (2, ns, nt)
    return out, fr, j


def cloud_metrics(Qi, Qm, it_rep):
    """Errors relative to the cloud's total induced charge on both planes at each reported time."""
    row = {}
    tot = Qi[:, :, it_rep].sum(axis=(0, 1))                   # (nrep,)
    sU = Qi[0][:, it_rep].sum(axis=0) / tot
    for name, Q in Qm.items():
        d = Q[:, :, it_rep] - Qi[:, :, it_rep]                 # (2, ns, nrep)
        for k, t in enumerate(REPORT_TAU):
            row[f"{name}_maxstrip_{int(t)}"] = float(np.abs(d[:, :, k]).max() / tot[k])
            row[f"{name}_dU_{int(t)}"] = float(d[0, :, k].sum() / tot[k])
            sm_ = Q[0, :, it_rep[k]].sum() / Q[:, :, it_rep[k]].sum()
            row[f"{name}_dshare_{int(t)}"] = float(sm_ - sU[k])
    for k, t in enumerate(REPORT_TAU):
        row[f"Ushare_{int(t)}"] = float(sU[k])
        row[f"Qtot_{int(t)}"] = float(tot[k])
    return row


# --------------------------------------------------------------------------- 4. S0 re-drift for the examples
def s0_cloud(inp, u, v, w_rel, q, tau_out, Ds):
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        pts = td / "points.csv"
        np.savetxt(pts, np.column_stack((u, v, np.zeros(len(u)))), delimiter=",", header="u_mm,v_mm,t_ns",
                   comments="", fmt="%.17g")
        r = subprocess.run([str(inp["green"]), str(inp["mobility"]), str(td / "paths"), "--points", str(pts)],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        need(r.returncode == 0, f"S0 transport failed (exit {r.returncode}); its output:\n{r.stdout[-3000:]}\n"
             "(exit 127 = a shared library was not found: export LD_LIBRARY_PATH=$HOME/na6p/install/garfieldpp/lib:$LD_LIBRARY_PATH "
             "and source $HOME/na6p/install/root/bin/thisroot.sh)")
        ex = td / "paths"
        seal = dict(l.split("=", 1) for l in (ex / "complete.txt").read_text().splitlines() if "=" in l)
        nv = int(seal["vertices"])
        rr = pd.read_csv(ex / "ions.csv")
        need(len(rr) == len(u) and (ex / "vertices.f64").stat().st_size == 40 * nv, "S0 transport census")
        V = np.fromfile(ex / "vertices.f64", dtype="<f8").reshape(nv, 5)
        Q = np.zeros((2, len(Ds), len(tau_out)))
        drawn = []
        for i in range(len(u)):
            p = V[int(rr.first_vertex[i]):int(rr.first_vertex[i]) + int(rr.vertices[i])]
            need(abs(p[0, 1] - u[i]) < 1e-8 and abs(p[0, 2] - v[i]) < 1e-8, "S0 path start")
            x = np.column_stack([np.interp(tau_out, p[:, 0], p[:, k]) for k in (1, 2)])
            for si, sgn in enumerate((1.0, -1.0)):
                Dj = Ds + w_rel[i]
                phi = inp["lut"].upper(np.repeat(sgn * x, len(Ds), axis=0), np.tile(Dj, len(tau_out))).reshape(len(tau_out), len(Ds))
                phi0 = inp["lut"].upper(np.repeat([[sgn * p[0, 1], sgn * p[0, 2]]], len(Ds), axis=0), Dj)
                Q[si] += q[i] * (phi - phi0[None, :]).T
            k = np.unique(np.linspace(0, len(p) - 1, 120).astype(int))
            drawn.append(p[k][:, :3].astype(np.float32))
    return Q, drawn


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="v1")
    a = ap.parse_args()
    t_start = time.time()
    inp = load_inputs(a)
    R = inp["R"]
    out = R / ("k2a_explainer_" + a.tag)
    need(not out.exists(), f"refusing to overwrite {out}")
    ax, K = inp["ax"], inp["K"]
    r_nodes, tau = np.asarray(ax["r_um"]), np.asarray(ax["tau_ns"])
    lnr = np.log(r_nodes)
    Dk = np.asarray(ax["D_mm"])
    dd = float(ax["dD_mm"])
    Ds = D0 - PITCH * OFF
    Didx = np.rint((Ds - Dk[0]) / dd).astype(int)
    need(np.allclose(Dk[Didx], Ds, rtol=0, atol=1e-9), "strip offsets are not D nodes")
    sub = np.unique(np.r_[np.arange(0, len(tau), 4), len(tau) - 1, [int(np.argmin(abs(tau - x))) for x in EXTRA_TAU]])
    tau_out = np.unique(np.r_[tau[sub], EXTRA_TAU])
    need(tau_out[0] == tau[0], "first output time must be the kernel's first node")
    node_cols = np.searchsorted(tau_out, tau[sub])
    th_g, sm, Bk = basis(len(ax["theta_deg"]))
    print(f"inputs pinned; {len(tau_out)} times, strips D = {np.round(Ds, 3).tolist()}", flush=True)
    # start-up probe of the S0 transport (two ions), so a missing library fails now, not after the table
    s0_cloud(inp, np.array([0.0, 0.0]), np.array([0.0175, -0.0175]), np.zeros(2), np.ones(2), tau_out[:3], Ds[:1])
    print("S0 transport probe OK", flush=True)

    # 1. G
    G, PHI0, paths15 = compute_G(inp, tau_out, Ds)
    # 2. check against the frozen kernel at the shared nodes
    Kn = np.asarray(K[:, :, 0][:, :, :, Didx][:, :, :, :, sub], dtype=np.float64)        # (7,2,23,11,nsub)
    BG = np.einsum("bm,srmdt->bsrdt", Bk, G.astype(np.float32).astype(np.float64)[..., node_cols])
    scale = np.abs(Kn[0]).max()
    kcheck = dict(max_abs=float(np.abs(BG - Kn).max()), max_abs_over_maxK0=float(np.abs(BG - Kn).max() / scale),
                  per_basis_max_abs=[float(np.abs(BG[b] - Kn[b]).max()) for b in range(7)])
    print("kernel check", kcheck, flush=True)

    # 3. all clouds
    res, cl, pdg = load_clouds(R)
    it_rep = np.array([int(np.argmin(abs(tau_out - t))) for t in REPORT_TAU])
    need(np.allclose(tau_out[it_rep], REPORT_TAU), "report times")
    stats, keep = [], {}
    for (cid, dk), c in res.groupby(["id", "dk"], sort=True):
        q = EFC * c.birth_weight.to_numpy()
        x, y = c.u_mm.to_numpy() - 3.0 * dk, c.v_mm.to_numpy()
        r_um, th = 1e3 * np.hypot(x, y), np.arctan2(y, x)
        if r_um.max() > r_nodes[-1] or r_um.min() < r_nodes[0] - 1e-3:
            stats.append(dict(id=cid, dk=int(dk), status="outside_r_grid", n_ions=len(c)))
            continue
        mo = moments(q, r_um, th)
        Qi = np.einsum("i,sidt->sdt", q, interp_G(G, lnr, len(th_g), r_um, th))
        Qm, _, _ = model_Q(G, lnr, Bk, th_g, sm, mo)
        Qm = {k: mo["N_fC"] * v for k, v in Qm.items()}
        row = dict(id=cid, dk=int(dk), status="ok", n_ions=len(c), pdg=int(pdg.get(cid, 0)), **mo,
                   r_min_um=float(r_um.min()), r_max_um=float(r_um.max()))
        row.update(cloud_metrics(Qi, Qm, it_rep))
        stats.append(row)
        keep[(cid, int(dk))] = (c, q, r_um, th, mo, Qi, Qm)
    S = pd.DataFrame(stats)
    ok = S[S.status == "ok"]
    print(f"clouds: {len(S)} total, {len(ok)} inside the radial grid", flush=True)

    # 4. examples: real muon clouds with many sampled ions
    mu = ok[(ok.pdg.abs() == 13) & (ok.n_ions >= 48)]
    if len(mu) < 20:
        mu = ok[ok.n_ions >= 48]
    picks = {}
    medN = mu.N_fC.median()
    for name, sel in (("top", mu[(mu.A >= 0.999) & (mu.S1 >= 0.8)]), ("wrapped", mu[mu.A.abs() <= 0.25]),
                      ("below", mu[(mu.A <= -0.999) & (mu.S1 <= -0.8)])):
        if len(sel):
            picks[name] = sel.iloc[int(np.argmin((sel.N_fC - medN).abs().to_numpy()))]
    ex = {}
    for name, row in picks.items():
        c, q, r_um, th, mo, Qi, Qm = keep[(row.id, int(row.dk))]
        u = c.u_mm.to_numpy() - 3.0 * row.dk
        v = c.v_mm.to_numpy()
        w_rel = c.w_mm.to_numpy() - np.dot(q, c.w_mm.to_numpy()) / q.sum()
        Q0, drawn = s0_cloud(inp, u, v, w_rel, q, tau_out, Ds)
        _, fr, j = model_Q(G, lnr, Bk, th_g, sm, mo)
        ex[name] = dict(row=row, u=u, v=v, w_rel=w_rel, q=q, Qi=Qi, Qm=Qm, Q0=Q0, drawn=drawn, fr=fr, j=j)
        print(f"example {name}: {row.id} dk={row.dk} N={mo['N_fC']:.3f} fC ions={len(q)} A={mo['A']:.3f}", flush=True)

    # 5. weighting potential map of the strip at D = 0 (U plane) and its neighbour
    gu, gv = np.arange(-7.5, 7.5001, 0.05), np.arange(-3.0, 3.0001, 0.05)
    gv[0], gv[-1] = -2.9999999, 2.9999999
    UU, VV = np.meshgrid(gu, gv, indexing="xy")
    P = np.column_stack((UU.ravel(), VV.ravel()))
    wmap = np.stack([inp["lut"].upper(P, np.full(len(P), d)).reshape(UU.shape) for d in (0.0, -PITCH)]).astype(np.float32)
    wd = np.arange(-6.0, 6.0001, 0.02)
    hts = np.array([0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 2.9])
    wprof = np.stack([inp["lut"].upper(np.repeat([[0.0, h]], len(wd), axis=0), wd) for h in hts]).astype(np.float32)

    # ---------------------------------------------------------------- write (each file < ~1 MB)
    out.mkdir()
    f32 = lambda x: np.asarray(x, dtype=np.float32)  # noqa: E731
    small = [i for i, rr in enumerate(r_nodes) if rr < 30.0]
    for si, side in enumerate("UV"):
        np.save(out / f"G_{side}_r15to30.npy", f32(G[si][small]))                 # (5, 72, 11, nt)
        np.save(out / f"K_{side}_r15to60.npy", f32(K[[0, 1, 2, 3, 4, 6], si, 0][:, :9][:, :, Didx]))   # (6, 9, 11, 200)
    np.savez(out / "G_center.npz", G=f32(G[:, :, :, 5]), PHI0=f32(PHI0[:, :, :, 5]))   # strip offset 0, all radii
    np.savez(out / "K_center.npz", K=f32(K[:, :, 0][:, :, :, Didx[5]]))                # (7, 2, 23, 200)
    info = ["dk", "n_ions", "pdg", "N_fC", "r_eff_um", "C1", "S1", "C2", "S2", "A", "r_min_um", "r_max_um"]
    err = [c for c in ok.columns if c not in info and c not in ("id", "status")]
    np.savez(out / "clouds_info.npz", cols=np.array(info), X=f32(ok[info].to_numpy(dtype=float)),
             n_outside_r_grid=int((S.status != "ok").sum()))
    for part, models in (("a", ("K0_", "K1_", "K1A_")), ("b", ("K2_", "K2A_", "Ushare_", "Qtot_"))):
        cols = [c for c in err if c.startswith(models)]
        np.savez(out / f"clouds_err_{part}.npz", cols=np.array(cols), X=f32(ok[cols].to_numpy(dtype=float)))
    exs = {}
    for name, e in ex.items():
        exs[f"{name}_ions"] = f32(np.column_stack((e["u"], e["v"], e["w_rel"], e["q"])))
        exs[f"{name}_Qion"] = f32(e["Qi"])
        exs[f"{name}_S0"] = f32(e["Q0"])
        for m in e["Qm"]:
            exs[f"{name}_{m}"] = f32(e["Qm"][m])
        exs[f"{name}_moments"] = f32([e["row"][k] for k in ("N_fC", "r_eff_um", "C1", "S1", "C2", "S2", "A")])
        exs[f"{name}_paths"] = np.concatenate(e["drawn"]) if e["drawn"] else np.zeros((0, 3), np.float32)
        exs[f"{name}_pathlen"] = np.array([len(d) for d in e["drawn"]])
    np.savez(out / "examples.npz", **exs)
    np.savez(out / "pictures.npz", paths15=np.concatenate(paths15), pathlen=np.array([len(p) for p in paths15]),
             wmap=wmap, gu=f32(gu), gv=f32(gv), wd=f32(wd), hts=f32(hts), wprof=wprof)
    meta = dict(status="DIAGNOSTIC_ONLY", created=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                inputs=inp["hashes"], tau_out=tau_out.tolist(), tau_kernel=tau.tolist(), r_um=r_nodes.tolist(),
                theta_deg=list(ax["theta_deg"]), D_strips_mm=Ds.tolist(), strip_offsets=OFF.tolist(), D0_mm=D0,
                radii_in_G_files=[float(r_nodes[i]) for i in small], K_files_radii=r_nodes[:9].tolist(),
                K_files_basis=["K0", "Kc1", "Ks1", "Kc2", "Ks2", "KA2"], kernel_check=kcheck,
                clouds_total=int(len(S)), clouds_ok=int(len(ok)),
                examples={k: dict(id=str(e["row"].id), dk=int(e["row"].dk), n_ions=int(len(e["q"])),
                                  pdg=int(e["row"].pdg), r_interp=[int(e["j"]), float(e["fr"])]) for k, e in ex.items()},
                conventions=["G = phi(x(tau)) - phi(x(tau[0])) per unit charge, x -> -x for the lower (V) plane",
                             "strip offset k has D = D0 - 1.7 k; the cloud sits 0.51 mm towards +k of strip 0",
                             "ion-by-ion table sum: linear in ln r and angle, one time and one D per cloud",
                             "S0 examples: every sampled ion re-drifted (frozen transport, 9-wire field), own w, cloud time",
                             "errors in clouds.npz are relative to the cloud's U+V induced charge at that time"],
                wall_s=round(time.time() - t_start, 1))
    (out / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    sizes = {p.name: p.stat().st_size for p in sorted(out.iterdir())}
    print(json.dumps(dict(out=str(out), sizes=sizes, kernel_check=kcheck, clouds_ok=int(len(ok)),
                          examples=meta["examples"], wall_s=meta["wall_s"]), indent=1))


if __name__ == "__main__":
    main()
