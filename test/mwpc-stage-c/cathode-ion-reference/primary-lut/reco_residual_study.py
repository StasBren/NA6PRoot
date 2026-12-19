#!/usr/bin/env python3
"""Reconstruction residuals: parallax symmetry, the +45 deg peak, theta_u and anode sharing (Claude, 2026-12-19).

Same fast chain as theta_u_reco_scan.py / strip_consistency_poisson_v2: 10 GeV/c gun muons, Poisson ionisation from
LUT2, LUT2 avalanches, frozen central33 K2A (kernel id S.KID), charge on every strip integrated from 0 to 100 and 500 ns,
all-strip centroid per plane.  Conventions (identical to the earlier runs):
  U = (w - 0.1 u)/1.7, V = (w + 0.1 u)/1.7 strips;  dU = centroid_U - track_U (strips, track at mid-gap v = 0)
  w_rec - w = 0.85 (dU + dV) mm,  u_rec - u = 8.5 (dV - dU) mm

  python3 reco_residual_study.py check                      self-tests and plan; writes nothing
  python3 reco_residual_study.py extract-tilt [--tag v1]    re-analysis of the existing strip_consistency_poisson_v2
                                                            theta_w sample (no new simulation): true distance to the
                                                            wire, avalanche charge per anode, centroid variants
  python3 reco_residual_study.py finish [--tag v1]          centroids and per_event.csv from an existing run directory
  python3 reco_residual_study.py run [--tag v1]             NEW simulation, two sets:
      mirror  theta_u = 0, per pair index k one draw (D, phi, n) and one random seed shared by
              A  theta_w = +45, (D, phi)
              B  theta_w = -45, (-D, -phi), ionisation and clouds rotated by 180 deg about v through the wire
                 (u -> -u, w -> -w): the exact image of A, so r(B) = -r(A) event by event if the chain is symmetric
              C  theta_w = -45, (D, -phi), ionisation and clouds reflected in w only: same crossing, tilt reversed
              D  theta_w = 0,   (D, phi);   E  theta_w = 0, (-D, -phi) rotated image of D
      grid    theta_w in {-45,-30,-15,0,15,30,45} x theta_u in {-30,-20,-10,0,10,20,30}, independent seeds
Every output directory is new (refuses to overwrite); readable CSV parts of at most 1.2 MB are written for transfer.
Avalanche charge per anode is the LUT2 cloud charge N_fC summed per wire, NOT a thresholded electronics signal.
"""
import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import strip_incidence_scan as S  # noqa: E402

PL, F = S.PL, S.F
ION = PL.ION
SALT = "reco-residual-study-20261219"
NB, DT = 700, 10.0
TIMES = (100, 500)
VG = S.V_GAS
GRID_TW = (-45, -30, -15, 0, 15, 30, 45)
GRID_TU = (-30, -20, -10, 0, 10, 20, 30)
BYTES_PER_MUON = 70_000                     # measured: theta_u_reco_scan_v1 waveforms.f32 = 647 MB / 10000 muons
LIMIT = 1_200_000


def git_rev():
    try:
        return subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


# ------------------------------------------------------------------------------------------------ ionisation
def generate(model, p0, p1, bg, rng, flip_u=False, flip_w=False):
    """Copy of IonizationModel.generate (spread='empirical') with optional sign flips of the cluster offsets.
    With both flags False it must reproduce model.generate exactly (checked in self_test)."""
    L = float(np.linalg.norm(p1 - p0))
    lam = model.lam_for(bg)
    ncl = int(rng.poisson(lam * L))
    sizes = model.sizes[rng.integers(len(model.sizes), size=ncl)].astype(int)
    pts = p0 + rng.random(ncl)[:, None] * (p1 - p0)
    stats = {"lambda_per_mm": lam, "chord_mm": L, "clusters": ncl, "electrons_original": int(sizes.sum()),
             "electrons_dropped_outside_gas": 0, "template_subset": 0, "template_resampled_larger_than_any": 0,
             "template_none": 0}
    sgn = np.array([-1.0 if flip_u else 1.0, 1.0, -1.0 if flip_w else 1.0])
    pos, cid = [], []
    for j in range(ncl):
        o = model.offsets(int(sizes[j]), rng, stats) * sgn
        x = pts[j] + o
        keep = np.abs(x[:, 1]) < ION.HALF_GAP_MM
        stats["electrons_dropped_outside_gas"] += int((~keep).sum())
        pos.append(x[keep]); cid.append(np.full(int(keep.sum()), j))
    X = np.concatenate(pos) if pos else np.zeros((0, 3))
    cidx = np.concatenate(cid) if cid else np.zeros(0, int)
    k0 = np.rint(X[:, 0] / 3.0).astype(int)
    df = pd.DataFrame({"primary": np.arange(len(X)), "cluster": cidx, "k0": k0, "du0_mm": X[:, 0] - 3.0 * k0,
                       "v0_mm": X[:, 1], "w0_mm": X[:, 2], "t0_ns": np.zeros(len(X))})
    stats["electrons_kept"] = int(len(X))
    return df, stats


def cloud_source(lut, rng, flip_w):
    def f(x):
        cs = lut.draw(x.du0_mm, x.v0_mm, rng)
        return [dict(c, dw_mm=-c["dw_mm"]) for c in cs] if flip_w else cs
    return f


def make_row(umid, wmid, tw, tu):
    du, dw = VG * math.tan(math.radians(tu)), VG * math.tan(math.radians(tw))
    return dict(station=1, pdg=13, momentum_GeV=10.0, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-VG, v_out_mm=VG,
                w_in_mm=wmid - dw, w_out_mm=wmid + dw, theta_u_in_deg=float(tu), theta_w_in_deg=float(tw),
                path_length_mm=math.sqrt((2 * du) ** 2 + (2 * VG) ** 2 + (2 * dw) ** 2), edep_eV=0.0)


def per_wire(m, center, umid):
    """Avalanche charge per anode relative to the wire nearest to the track at mid-gap."""
    q = m.groupby("wire").N_fC.sum()
    tot = float(q.sum())
    kn = int(round((umid - center) / 3.0))
    d = dict(D_true=float(umid - (center + 3.0 * kn)), n_wires=int((q > 0).sum()), n_wires_1pct=int((q > 0.01 * tot).sum()),
             n_wires_5pct=int((q > 0.05 * tot).sum()), lead_off=int(q.idxmax() - kn), lead_frac=float(q.max() / tot),
             du_wire_lead=float(center + 3.0 * q.idxmax() - umid),
             du_wire_mean=float(center + 3.0 * (q.index.to_numpy() * q.to_numpy()).sum() / tot - umid))
    for o in (-2, -1, 0, 1, 2):
        d[f"q{o:+d}"] = float(q.get(kn + o, 0.0) / tot)
    return d


def centroids(cur, lab, track):
    """All-strip, 3-strip and 5-strip (around the largest strip) centroids minus the track (strips)."""
    out = {}
    for T in TIMES:
        for p in "UV":
            qq = cur[p][:, :T // 10].sum(1) * DT
            L = lab[p]
            Q = qq.sum()
            out[f"Q{p}{T}"] = float(Q)
            out[f"d{p}{T}"] = float((L * qq).sum() / Q - track[p]) if Q > 0 else float("nan")
            k = int(L[np.argmax(qq)])
            for n in (3, 5):
                sel = np.abs(L - k) <= n // 2
                qs = qq[sel]
                out[f"d{p}{T}_{n}"] = float((L[sel] * qs).sum() / qs.sum() - track[p]) if qs.sum() > 0 else float("nan")
    return out


class Waves:
    def __init__(self, run):
        self.evs = pd.read_csv(run / "events.csv").set_index("id")
        self.raw = np.memmap(run / "waveforms.f32", dtype=np.uint8, mode="r")

    def usable(self, ident):
        return ident in self.evs.index and str(self.evs.loc[ident, "k2a_usable"]).lower() == "true"

    def get(self, ident):
        e = self.evs.loc[ident]
        o, nU, nV = int(e.wf_offset), int(e.nU), int(e.nV)
        lab = {"U": np.array([int(x) for x in str(e.U_strips).split()]), "V": np.array([int(x) for x in str(e.V_strips).split()])}
        ion = np.frombuffer(self.raw[o:o + 4 * NB * (nU + nV)].tobytes(), dtype="<f4").astype(float).reshape(nU + nV, NB)
        o2, ne = o + 4 * NB * (nU + nV), int(e.neU) + int(e.neV)
        tr = np.frombuffer(self.raw[o2:o2 + 12 * ne].tobytes(), dtype=np.dtype([("s", "<i4"), ("b", "<i4"), ("v", "<f4")]))
        cur = {"U": ion[:nU].copy(), "V": ion[nU:].copy()}
        for i, t in enumerate(tr):
            cur["U" if i < int(e.neU) else "V"][t["s"], t["b"]] += t["v"]
        return cur, lab


def save_parts(df, out, stem):
    df.to_csv(out / f"{stem}.csv", index=False, float_format="%.6g")
    n = 1
    while True:
        chunks = [df.iloc[ix].to_csv(index=False, float_format="%.5g") for ix in np.array_split(np.arange(len(df)), n)]
        if max(len(c.encode()) for c in chunks) <= LIMIT:
            break
        n += 1
    for j, c in enumerate(chunks):
        (out / f"{stem}_part{j + 1}of{n}.csv").write_text(c)
    return n


# ------------------------------------------------------------------------------------------------ self test
def self_test(R, verbose=True):
    lut = PL.LUT(R / "lut_20261130T190842Z", "cell")
    assert lut.ion is not None, "LUT2 has no Poisson ionisation model"
    fold = bool(lut.grid.fold)
    rep = dict(lut_fold=fold)
    # 1. the copied generator reproduces the original exactly
    row = make_row(51.3, 100.0, 45, 0)
    p0, p1, frame, mom = F.geometry(row)
    a, _ = lut.ion.generate(p0, p1, mom / ION.MU_MASS_GEV, PL.rng_for(SALT, "selftest"), spread="empirical")
    b, _ = generate(lut.ion, p0, p1, mom / ION.MU_MASS_GEV, PL.rng_for(SALT, "selftest"))
    rep["generator_copy_identical"] = bool(a.shape == b.shape and np.allclose(a.to_numpy(float), b.to_numpy(float), rtol=0, atol=0))
    # 2. rotated partner: primaries are the exact rotated image (u -> -u, w -> -w about the crossing)
    rowB = make_row(51.0 - 0.3, 100.0, -45, 0)
    q0, q1, frB, _ = F.geometry(rowB)
    c, _ = generate(lut.ion, q0, q1, mom / ION.MU_MASS_GEV, PL.rng_for(SALT, "selftest"), flip_u=True, flip_w=True)
    uA = b.du0_mm + 3 * b.k0 + 10 * frame["patch_shift_cm"] - 51.3
    uB = c.du0_mm + 3 * c.k0 + 10 * frB["patch_shift_cm"] - 50.7
    wA = b.w0_mm - VG * math.tan(math.radians(45))
    wB = c.w0_mm + VG * math.tan(math.radians(45))
    rep["rotated_primaries_exact"] = bool(len(b) == len(c) and np.allclose(uA, -uB, atol=1e-9) and np.allclose(wA, -wB, atol=1e-9)
                                          and np.allclose(b.v0_mm, c.v0_mm, atol=0))
    # 3. the LUT2 draw of the mirrored primary gives the mirrored clouds (needs a folded LUT)
    same = []
    for x, y in zip(b.head(40).itertuples(index=False), c.head(40).itertuples(index=False)):
        r1, r2 = PL.rng_for(SALT, "cl", x.primary), PL.rng_for(SALT, "cl", x.primary)
        ca, cb = lut.draw(x.du0_mm, x.v0_mm, r1), lut.draw(y.du0_mm, y.v0_mm, r2)
        same.append(len(ca) == len(cb) and all(abs(p["dk"] + q["dk"]) < 1e-12 and abs(p["N_fC"] - q["N_fC"]) < 1e-9
                                               and abs(p["C1"] + q["C1"]) < 1e-9 for p, q in zip(ca, cb)))
    rep["mirrored_clouds_exact"] = bool(all(same))
    rep["kernel_id"] = S.KID
    rep["c33_binary"] = str(R / "pi_c33_build_v1/k2a_waveforms_central33")
    rep["c33_binary_exists"] = (R / "pi_c33_build_v1/k2a_waveforms_central33").exists()
    if verbose:
        print(json.dumps(rep, indent=1))
    return lut, rep


# ------------------------------------------------------------------------------------------------ run
def plan(a):
    mirror = 5 * a.pairs
    grid = len(GRID_TW) * len(GRID_TU) * a.grid_per_point
    return dict(mirror_muons=mirror, grid_muons=grid, total=mirror + grid,
                disk_GB_estimate=round(BYTES_PER_MUON * (mirror + grid) / 1e9, 2))


def cmd_run(a, R):
    OUT = R / ("reco_residual_scan_" + a.tag)
    if OUT.exists():
        raise SystemExit(f"refusing to overwrite {OUT}")
    pl = plan(a)
    free = shutil.disk_usage(R).free / 1e9
    print("plan", json.dumps(pl), f"free {free:.1f} GB", flush=True)
    if free < 1.5 * pl["disk_GB_estimate"]:
        raise SystemExit(f"not enough disk: need about {1.5 * pl['disk_GB_estimate']:.1f} GB free, have {free:.1f} GB")
    lut, rep = self_test(R, verbose=False)
    if not (rep["generator_copy_identical"] and rep["rotated_primaries_exact"]):
        raise SystemExit("self test failed: " + json.dumps(rep))
    OUT.mkdir()
    (OUT / "moments").mkdir()
    rng0 = np.random.default_rng(20261219)
    rows, jobs, fails = [], [], []
    wires = {}
    t0 = time.time()

    def muon(ident, setname, k, variant, tw, tu, D, phi, n, seed, flip_u=False, flip_w=False):
        umid, wmid = 51.0 + D, 1.7 * n + 5.1 + phi
        row = make_row(umid, wmid, tw, tu)
        p0, p1, frame, mom = F.geometry(row)
        rng = PL.rng_for(SALT, seed)
        prim, info = generate(lut.ion, p0, p1, mom / ION.MU_MASS_GEV, rng, flip_u, flip_w)
        m = PL.moments_rows(prim, frame, cloud_source(lut, rng, flip_w))
        center = 10 * frame["patch_shift_cm"]
        tU, tV = (wmid - 0.1 * umid) / 1.7, (wmid + 0.1 * umid) / 1.7
        rec = dict(id=ident, set=setname, pair=k, variant=variant, theta_w=tw, theta_u=tu, D_mm=D, phi_mm=phi,
                   umid=umid, wmid=wmid, trackU=tU, trackV=tV, fU=tU - math.floor(tU), fV=tV - math.floor(tV),
                   center_mm=center, electrons=int(len(prim)), clusters=int(info["clusters"]),
                   Q_fC=float(m.N_fC.sum()) if len(m) else 0.0,
                   prim_u=float((prim.du0_mm + 3 * prim.k0 + center - umid).mean()) if len(prim) else 0.0,
                   prim_w=float((prim.w0_mm - (wmid - row["w_in_mm"])).mean()) if len(prim) else 0.0,
                   prim_v=float(prim.v0_mm.mean()) if len(prim) else 0.0)
        if len(m):
            f = OUT / "moments" / f"{ident}.moments.csv"
            PL.write_moments(m, f)
            jobs.append((ident, str(f), 0.0, len(prim), "poisson", 1))
            rec.update(per_wire(m, center, umid))
        return rec

    def ok_geometry(D):
        return abs(abs(D) - 1.5) > 1e-6

    # ---- mirror set
    k = 0
    while k < a.pairs:
        D, phi, n = float(rng0.uniform(-1.5, 1.5)), float(rng0.uniform(-0.85, 0.85)), int(rng0.integers(40, 80))
        if not ok_geometry(D):
            continue
        seed = f"pair|{k}"
        try:
            batch = [muon(f"mirA_p45_{k:05d}", "mirror", k, "A", 45, 0, D, phi, n, seed),
                     muon(f"mirB_m45_{k:05d}", "mirror", k, "B", -45, 0, -D, -phi, n, seed, True, True),
                     muon(f"mirC_m45_{k:05d}", "mirror", k, "C", -45, 0, D, -phi, n, seed, False, True),
                     muon(f"mirD_000_{k:05d}", "mirror", k, "D", 0, 0, D, phi, n, seed + "|0"),
                     muon(f"mirE_000_{k:05d}", "mirror", k, "E", 0, 0, -D, -phi, n, seed + "|0", True, True)]
        except Exception as e:  # noqa: BLE001
            if "two-wire boundary" in str(e):
                continue
            fails.append(f"pair {k}")
            with open(OUT / "failures.txt", "a") as fh:
                fh.write(f"=== pair {k}\n{traceback.format_exc()}\n")
            if len(fails) > 50:
                raise RuntimeError("more than 50 failures, see failures.txt")
            k += 1
            continue
        rows += batch
        k += 1
        if k % 1000 == 0:
            print(f"mirror pairs {k}/{a.pairs}, {round(time.time() - t0)} s", flush=True)
    # ---- grid
    for tw in GRID_TW:
        for tu in GRID_TU:
            j = 0
            while j < a.grid_per_point:
                D, phi, n = float(rng0.uniform(-1.5, 1.5)), float(rng0.uniform(-0.85, 0.85)), int(rng0.integers(40, 80))
                ident = f"grid_tw{tw:+03d}_tu{tu:+03d}_{j:05d}"
                try:
                    rows.append(muon(ident, "grid", j, "G", tw, tu, D, phi, n, ident))
                except Exception as e:  # noqa: BLE001
                    if "two-wire boundary" in str(e):
                        continue
                    fails.append(ident)
                    with open(OUT / "failures.txt", "a") as fh:
                        fh.write(f"=== {ident}\n{traceback.format_exc()}\n")
                    if len(fails) > 50:
                        raise RuntimeError("more than 50 failures, see failures.txt")
                j += 1
            print(f"grid theta_w {tw:+d} theta_u {tu:+d} done, {round(time.time() - t0)} s", flush=True)
    ev = pd.DataFrame(rows)
    ev.to_csv(OUT / "gun_events.csv", index=False)
    with open(OUT / "k2a_jobs.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(F.COLS)
        w.writerows(jobs)
    print(f"generated {len(ev)} muons, {len(fails)} failures, {round(time.time() - t0)} s; running central33", flush=True)
    subprocess.run([str(R / "pi_c33_build_v1/k2a_waveforms_central33"), "--kernel", str(R / "k2a_central33_v2/kernel"),
                    "--kernel-id", S.KID, "--manifest", str(OUT / "k2a_jobs.csv"), "--out", str(OUT / "run")],
                   check=True, stdout=open(OUT / "waveforms.log", "w"), stderr=subprocess.STDOUT)
    print("central33 done", round(time.time() - t0), "s", flush=True)
    finish(OUT, ev, dict(plan=pl, generated=len(ev), failures=len(fails), self_test=rep, seconds_generate_and_c33=round(time.time() - t0)))


def finish(OUT, ev, extra):
    """Centroids from the central33 waveforms of OUT/run; writes per_event.csv, its parts and meta.json (never overwrites)."""
    if (OUT / "per_event.csv").exists() or (OUT / "meta.json").exists():
        raise SystemExit(f"refusing to overwrite per_event.csv / meta.json in {OUT}")
    t0 = time.time()
    W = Waves(OUT / "run")
    keep = [c for c in ev.columns if c not in ("umid", "wmid", "center_mm")]
    per = []
    for r in ev.to_dict("records"):          # dict rows: column names such as 'q-2' are kept as they are
        if not W.usable(r["id"]):
            continue
        cur, lab = W.get(r["id"])
        d = {c: r[c] for c in keep}
        d.update(centroids(cur, lab, {"U": r["trackU"], "V": r["trackV"]}))
        per.append(d)
        if len(per) % 10000 == 0:
            print("centroids", len(per), round(time.time() - t0), "s", flush=True)
    P = pd.DataFrame(per)
    nparts = save_parts(P, OUT, "per_event")
    meta = dict(script="reco_residual_study.py", git_rev=git_rev(), kernel_id=S.KID, lut="lut_20261130T190842Z",
                salt=SALT, rng0_seed=20261219, usable=len(P), parts=nparts, seconds_centroids=round(time.time() - t0),
                conventions="U=(w-0.1u)/1.7, V=(w+0.1u)/1.7 strips; dU=centroid_U-track_U at v=0; w_rec-w=0.85(dU+dV) mm; u_rec-u=8.5(dV-dU) mm", **extra)
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1, default=str) + "\n")
    print(json.dumps(meta, indent=1, default=str))
    print("PASS written", OUT, flush=True)


def cmd_finish(a, R):
    OUT = R / ("reco_residual_scan_" + a.tag)
    for f in ("gun_events.csv", "run/events.csv", "run/waveforms.f32"):
        if not (OUT / f).exists():
            raise SystemExit(f"missing {OUT / f}: nothing to finish")
    _, rep = self_test(R, verbose=False)
    ev = pd.read_csv(OUT / "gun_events.csv")
    finish(OUT, ev, dict(generated=len(ev), self_test=rep, note="finished from existing gun_events.csv and central33 waveforms"))


# ------------------------------------------------------------------------------------------------ extract-tilt
def cmd_extract(a, R):
    IN = R / "strip_consistency_poisson_v2"
    OUT = R / ("tilt_residual_extract_" + a.tag)
    if OUT.exists():
        raise SystemExit(f"refusing to overwrite {OUT}")
    ev = pd.read_csv(IN / "gun_events.csv")
    ev = ev[ev.set == "theta_w"]
    W = Waves(IN / "run")
    OUT.mkdir()
    t0 = time.time()
    per = []
    for i, r in enumerate(ev.itertuples(index=False)):
        if not W.usable(r.id):
            continue
        f = IN / "moments" / f"{r.id}.moments.csv"
        if not f.exists():
            continue
        m = pd.read_csv(f)
        d = dict(id=r.id, theta_w=float(r.theta_w), umid=float(r.umid), center_mm=float(r.center_mm),
                 trackU=float(r.trackU), trackV=float(r.trackV), fU=float(r.trackU) % 1.0, fV=float(r.trackV) % 1.0,
                 electrons=int(r.electrons), clusters=int(r.clusters), Q_fC=float(r.Q_ion_fC))
        d.update(per_wire(m, float(r.center_mm), float(r.umid)))
        cur, lab = W.get(r.id)
        d.update(centroids(cur, lab, {"U": float(r.trackU), "V": float(r.trackV)}))
        per.append(d)
        if (i + 1) % 2000 == 0:
            print("extract", i + 1, round(time.time() - t0), "s", flush=True)
    P = pd.DataFrame(per)
    chk = None
    old = IN / "per_event.csv"
    if old.exists():
        o = pd.read_csv(old)
        o = o[o.plane == "U"][["id", "miss100"]].merge(P[["id", "dU100"]], on="id")
        chk = float((o.miss100 - o.dU100).abs().max())
    nparts = save_parts(P, OUT, "tilt_events")
    meta = dict(script="reco_residual_study.py extract-tilt", git_rev=git_rev(), source=str(IN), kernel_id=S.KID,
                events=len(P), parts=nparts, check_dU100_vs_per_event_maxdiff=chk, seconds=round(time.time() - t0),
                note="existing waveforms only; no new simulation")
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps(meta, indent=1))
    print("PASS written", OUT, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("check", "extract-tilt", "run", "finish"))
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--pairs", type=int, default=4000)
    ap.add_argument("--grid-per-point", type=int, default=1000)
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    a = ap.parse_args()
    R = a.root.resolve()
    if a.mode == "check":
        _, rep = self_test(R)
        pl = plan(a)
        print("plan", json.dumps(pl), f"free {shutil.disk_usage(R).free / 1e9:.1f} GB")
        print("CHECK OK" if rep["generator_copy_identical"] and rep["rotated_primaries_exact"] else "CHECK FAILED")
    elif a.mode == "extract-tilt":
        cmd_extract(a, R)
    elif a.mode == "finish":
        cmd_finish(a, R)
    else:
        cmd_run(a, R)


if __name__ == "__main__":
    main()
