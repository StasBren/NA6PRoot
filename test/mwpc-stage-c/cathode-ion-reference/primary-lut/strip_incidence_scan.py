#!/usr/bin/env python3
"""Larger-sample strip charge versus incidence (PI question, 2026-12-07), with the validated fast chain:
direct Heed (traced reference executable) -> frozen LUT2 (one draw per crossing; full-crossing test PASS 2026-12-07)
-> moments -> frozen central33 K2A full 0-7 us strip waveforms -> pi_questions.py strips analysis.

Two samples, each in its own sub-directory:
  native  every eligible muon crossing (|pdg| = 13, both signs, signal and background muons) of the 147-collision
          native bank (mixed_crossings_100000_v1): realistic angle, position and momentum mix.
  scan    controlled synthetic 10 GeV/c muons: |theta_w| in {0,5,10,15,20,30,45} deg x theta_u in {0,+-5,+-10,+-20,
          +-30} deg, N tracks per point with the mid-gap distance to the anode uniform in the wire cell and the
          position along the strip uniform. Station MS1 geometry (no wire phase), v from -3 to +3 mm.

  python3 strip_incidence_scan.py prepare  [--tag v1] [--per-point 150]
  python3 strip_incidence_scan.py heed     [--tag v1] --heed-bin MB/mwpc_heed_native_reference_trace_v1
  python3 strip_incidence_scan.py moments  [--tag v1]
  python3 strip_incidence_scan.py waveforms [--tag v1] --wave-bin BUILD/k2a_waveforms_central33
then pi_questions.py strips --run OUT/<sample>/run --extract OUT/<sample>/extract --out NEW [binning options].
Every stage writes new files only and refuses to overwrite. No microscopic avalanche; LUT2/K2A/kernels unchanged.
"""
import argparse
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import primary_lut as PL  # noqa: E402
import fast10k_prepare as F  # noqa: E402

KID = "44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97"
HCOLS = ["id", "pdg", "p_GeV", "u0", "v0", "w0", "u1", "v1", "w1", "seed"]
PCOLS = ["primary", "cluster", "k0", "du0_mm", "v0_mm", "w0_mm", "t0_ns"]
SALT = "strip-incidence-20261207"
TW = [0, 5, 10, 15, 20, 30, 45]
TU = [-30, -20, -10, -5, 0, 5, 10, 20, 30]
V_GAS = 2.99987792969          # Geant4 gas-plane coordinate used by the native exports


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def seed_of(ident):
    return 1 + int(hashlib.sha256((SALT + "|heed|" + ident).encode()).hexdigest()[:12], 16) % 2_000_000_000


def heed_guard(p0, p1):
    L = float(np.linalg.norm(p1 - p0))
    delta = (p1 - p0) / L
    return max(abs(p0[1]), abs(p1[1])) <= 3.00001 and abs(.1 * p0[1] + min(1e-4, .01 * L) * delta[1]) < .3


def add(rows, ev, ident, row, pdg, p):
    p0, p1, frame, _ = F.geometry(dict(row, pdg=13, momentum_GeV=p))
    need(heed_guard(p0, p1), "Heed guard")
    rows.append(dict(zip(HCOLS, (ident, int(pdg), float(p), *p0, *p1, seed_of(ident)))))
    ev[ident] = (dict(station=int(row["station"]), momentum_GeV=float(p), path_length_mm=float(row["path_length_mm"]),
                      theta_u_deg=float(row["theta_u_in_deg"]), theta_w_deg=float(row["theta_w_in_deg"]),
                      u_in_mm=float(row["u_in_mm"]), u_out_mm=float(row["u_out_mm"]), v_in_mm=float(row["v_in_mm"]),
                      v_out_mm=float(row["v_out_mm"]), w_in_mm=float(row["w_in_mm"]), w_out_mm=float(row["w_out_mm"]),
                      edep_eV=float(row["edep_eV"]), pdg=int(pdg), patch_shift_cm=frame["patch_shift_cm"]), frame)


def cmd_prepare(a, out):
    R = a.root.resolve()
    ld = R / "lut_20261130T190842Z"
    seal = json.loads((R / "fast10k_pilot100_v1/manifest.json").read_text())
    for k, n in (("lut_json_sha256", "lut.json"), ("lut_npz_sha256", "lut.npz")):
        need(PL.sha256(ld / n) == seal[k], "LUT hash")
    native = R / "mixed_crossings_100000_v1/crossings.csv"
    need(PL.sha256(native) == "0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292", "native bank hash")
    summary = {}
    # ---- native muons
    n = pd.read_csv(native, float_precision="round_trip")
    rows, ev, rej = [], {}, {}
    for i, z in n[n.pdg.abs() == 13].iterrows():
        p = float(np.linalg.norm(z[["pu_in_GeV", "pv_in_GeV", "pw_in_GeV"]].to_numpy(float)))
        try:
            add(rows, ev, f"native_{i:08d}", z.to_dict(), z.pdg, p)
        except Exception as e:
            k = str(e)[:60]
            rej[k] = rej.get(k, 0) + 1
    native_rows, native_ev = rows, ev
    summary["native"] = dict(crossings=len(rows), rejected=rej)
    # ---- controlled scan
    rng = PL.rng_for(SALT, "scan")
    rows, ev = [], {}
    for tw in TW:
        for tu in TU:
            for k in range(a.per_point):
                d = rng.uniform(-1.5, 1.5)                      # mid-gap distance to the anode (cell centre = wire 0)
                wmid = 100.0 + rng.uniform(0.0, 1.7)           # uniform position along the strip pitch
                wire = 3.0 * int(rng.integers(20, 40))        # move the patch so frames are not identical
                umid = wire + d
                du, dw = V_GAS * math.tan(math.radians(tu)), V_GAS * math.tan(math.radians(tw))
                row = dict(station=1, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-V_GAS, v_out_mm=V_GAS,
                           w_in_mm=wmid - dw, w_out_mm=wmid + dw, theta_u_in_deg=float(tu), theta_w_in_deg=float(tw),
                           path_length_mm=math.sqrt((2 * du) ** 2 + (2 * V_GAS) ** 2 + (2 * dw) ** 2), edep_eV=0.0)
                pdg = 13 if k % 2 == 0 else -13
                try:
                    add(rows, ev, f"scan_tw{tw:02d}_tu{tu:+03d}_{k:04d}", row, pdg, 10.0)
                except Exception as e:
                    need("exact two-wire boundary" in str(e), f"unexpected scan geometry failure: {e}")
    # everything validated before anything is written
    nj, sj = unique_seeds(native_rows), unique_seeds(rows)
    out.mkdir()
    write_sample(out / "native", nj, native_ev)
    write_sample(out / "scan", sj, ev)
    summary["seed_collisions_resolved"] = dict(native=int((nj.seed != pd.DataFrame(native_rows).seed).sum()),
                                               scan=int((sj.seed != pd.DataFrame(rows).seed).sum()))
    summary["scan"] = dict(crossings=len(rows), theta_w=TW, theta_u=TU, per_point=a.per_point, momentum_GeV=10.0)
    PL.jwrite(out / "plan.json", dict(status="PREPARED", samples=summary, lut=str(ld), native_bank=str(native),
                                      scope="Fast chain with validated LUT2 and frozen central33; one LUT2 draw per "
                                            "crossing; no electronics, noise or threshold."))
    print(json.dumps(summary, indent=1))


def unique_seeds(rows):
    """Heed seeds from a 2e9-wide hash collide by chance in samples of 10^4 (birthday problem): resolve them
    deterministically in row order by stepping to the next free value."""
    j = pd.DataFrame(rows, columns=HCOLS)
    need(j.id.is_unique, "duplicate ids")
    used, seeds = set(), []
    for s in j.seed.astype(int):
        while s in used:
            s = s % 2_000_000_000 + 1
        used.add(s)
        seeds.append(s)
    j["seed"] = seeds
    need(j.seed.is_unique, "seeds")
    return j


def write_sample(d, j, ev):
    d.mkdir()
    (d / "extract").mkdir()
    j.to_csv(d / "heed_jobs.csv", index=False, float_format="%.17g")
    for ident, (e, fr) in ev.items():
        PL.jwrite(d / "extract" / f"{ident}.event.json", e)
        PL.jwrite(d / "extract" / f"{ident}.frame.json", fr)


def samples(out):
    return [d for d in (out / "native", out / "scan") if d.is_dir()]


def cmd_heed(a, out):
    need(a.heed_bin and a.heed_bin.is_file(), "--heed-bin required")
    for d in samples(out):
        h = d / "heed"
        need(not h.exists(), "refusing overwrite " + str(h))
        need((d / "heed_jobs.csv").is_file(), "missing " + str(d / "heed_jobs.csv"))
        h.mkdir()
        t = time.perf_counter()
        with (h / "heed.log").open("w") as log:
            subprocess.run([str(a.heed_bin.resolve()), str(d / "heed_jobs.csv"), str(h / "primaries.csv"),
                            str(h / "status.csv"), str(h / "clusters.csv")], stdout=log, stderr=subprocess.STDOUT, check=True)
        PL.jwrite(h / "run.json", dict(seconds=time.perf_counter() - t, binary_sha256=PL.sha256(a.heed_bin)))
        print(d.name, "Heed", f"{time.perf_counter() - t:.0f} s")


def cmd_moments(a, out):
    R = a.root.resolve()
    lut = PL.LUT(R / "lut_20261130T190842Z", "cell")
    for d in samples(out):
        m_dir = d / "moments"
        need(not m_dir.exists(), "refusing overwrite " + str(m_dir))
        need((d / "heed" / "run.json").is_file(), "Heed stage not complete for " + d.name)
        m_dir.mkdir()
        st = pd.read_csv(d / "heed" / "status.csv").set_index("id")
        prim = pd.read_csv(d / "heed" / "primaries.csv", float_precision="round_trip")
        groups = dict(tuple(prim.groupby("id")))
        jobs, census = [], {}
        t = time.perf_counter()
        for ident in pd.read_csv(d / "heed_jobs.csv").id:
            s = st.loc[ident, "status"] if ident in st.index else "MISSING"
            if s != "HEED_COMPLETE":
                census[s] = census.get(s, 0) + 1
                continue
            P = groups.get(ident)
            if P is None or not len(P):
                census["NO_PRIMARY_ELECTRONS"] = census.get("NO_PRIMARY_ELECTRONS", 0) + 1
                continue
            fr = json.loads((d / "extract" / f"{ident}.frame.json").read_text())
            ev = json.loads((d / "extract" / f"{ident}.event.json").read_text())
            rng = PL.rng_for(SALT, "lut", ident)
            m = PL.moments_rows(P.sort_values("primary")[PCOLS], fr, lambda x: lut.draw(x.du0_mm, x.v0_mm, rng))
            if not len(m):
                census["NO_AVALANCHE_CLOUDS"] = census.get("NO_AVALANCHE_CLOUDS", 0) + 1
                continue
            mp = m_dir / f"{ident}.moments.csv"
            PL.write_moments(m, mp)
            jobs.append(dict(zip(F.COLS, (ident, str(mp), ev["edep_eV"], len(P), d.name, ev["station"]))))
            census["MOMENTS"] = census.get("MOMENTS", 0) + 1
        pd.DataFrame(jobs, columns=F.COLS).to_csv(d / "k2a_jobs.csv", index=False)
        PL.jwrite(d / "moments_census.json", dict(census=census, seconds=time.perf_counter() - t))
        print(d.name, census, f"{time.perf_counter() - t:.0f} s")


def cmd_waveforms(a, out):
    R = a.root.resolve()
    need(a.wave_bin and a.wave_bin.is_file(), "--wave-bin required")
    kd = R / "k2a_central33_v2/kernel"
    for d in samples(out):
        need(not (d / "run").exists(), "refusing overwrite " + str(d / "run"))
        need((d / "moments_census.json").is_file(), "moments stage not complete for " + d.name)
        t = time.perf_counter()
        with (d / "waveforms.log").open("w") as log:
            subprocess.run([str(a.wave_bin.resolve()), "--kernel", str(kd), "--kernel-id", KID, "--manifest",
                            str(d / "k2a_jobs.csv"), "--out", str(d / "run")], stdout=log, stderr=subprocess.STDOUT, check=True)
        print(d.name, "waveforms", f"{time.perf_counter() - t:.0f} s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("prepare", "heed", "moments", "waveforms"))
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--per-point", type=int, default=150)
    ap.add_argument("--heed-bin", type=Path)
    ap.add_argument("--wave-bin", type=Path)
    a = ap.parse_args()
    out = a.root.resolve() / ("strip_incidence_" + a.tag)
    if a.mode == "prepare":
        need(not out.exists(), "refusing overwrite " + str(out))
        cmd_prepare(a, out)
    else:
        need(out.is_dir(), "run prepare first")
        dict(heed=cmd_heed, moments=cmd_moments, waveforms=cmd_waveforms)[a.mode](a, out)


if __name__ == "__main__":
    main()
