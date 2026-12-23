#!/usr/bin/env python3
"""Study 2 input: vertical 10 GeV/c muons at fixed positions across one cathode strip pitch (2026-12-23 plan).

Writes ONLY the 'prepare' stage, in exactly the layout of strip_incidence_scan.py, as the single sample 'scan' of
$ROOT/strip_incidence_<tag>; the unchanged stages of strip_incidence_scan.py then run on it:
  python3 strip_pitch_scan.py prepare --tag pitchscan_v1 [--per-point 2000]
  python3 strip_incidence_scan.py heed      --tag pitchscan_v1 --heed-bin MB/mwpc_heed_native_reference_trace_v1
  python3 strip_incidence_scan.py moments   --tag pitchscan_v1
  python3 strip_incidence_scan.py waveforms --tag pitchscan_v1 --wave-bin BUILD/k2a_waveforms_central33
Same Heed source, same frozen LUT2 (one draw per crossing), same frozen central33 K2A, 0-7 us at 10 ns.

Geometry (MS1 frame as the strip_incidence scan; theta_u = theta_w = 0; v from -3 to +3 mm):
  u = 102 mm + d, d = distance to anode 34 at mid-gap. At d = 0, 0.1 u / 1.7 mm = 6 exactly, so the U and V strip
  centres both sit at w = 1.7 n mm and the strip numbering is the same for every w of the scan.
  w = 100.3 mm + delta (100.3 = 59 x 1.7), delta = -0.85 ... +0.85 mm in 0.05 mm steps (35 positions; the two ends are
  the same strip boundary seen from both sides).
  d = 0: all 35 positions. d = 0.75 and 1.25 mm: delta in {-0.85, -0.40, 0, +0.40, +0.85} (stereo/cell test).
Ids: pitch_d{d um:04d}_w{delta um:+05d}_{k:05d}; muon sign alternates.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import strip_incidence_scan as SI  # noqa: E402
import primary_lut as PL  # noqa: E402

U0, W0, VG = 102.0, 100.3, SI.V_GAS
MAIN = [round(-0.85 + 0.05 * i, 2) for i in range(35)]
SIDE = [-0.85, -0.40, 0.0, 0.40, 0.85]
D_SIDE = [0.75, 1.25]


def points():
    for dl in MAIN:
        yield 0.0, dl
    for d in D_SIDE:
        for dl in SIDE:
            yield d, dl


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("prepare",))
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="pitchscan_v1")
    ap.add_argument("--per-point", type=int, default=2000)
    a = ap.parse_args()
    out = a.root.resolve() / ("strip_incidence_" + a.tag)
    SI.need(not out.exists(), "refusing overwrite " + str(out))
    R = a.root.resolve()
    ld = R / "lut_20261130T190842Z"
    seal = json.loads((R / "fast10k_pilot100_v1/manifest.json").read_text())
    for k, n in (("lut_json_sha256", "lut.json"), ("lut_npz_sha256", "lut.npz")):
        SI.need(PL.sha256(ld / n) == seal[k], "LUT hash")
    rows, ev = [], {}
    for d, dl in points():
        for k in range(a.per_point):
            u, w = U0 + d, W0 + dl
            row = dict(station=1, u_in_mm=u, u_out_mm=u, v_in_mm=-VG, v_out_mm=VG, w_in_mm=w, w_out_mm=w,
                       theta_u_in_deg=0.0, theta_w_in_deg=0.0, path_length_mm=2 * VG, edep_eV=0.0)
            ident = f"pitch_d{round(d * 1000):04d}_w{round(dl * 1000):+05d}_{k:05d}"
            SI.add(rows, ev, ident, row, 13 if k % 2 == 0 else -13, 10.0)
    j = SI.unique_seeds(rows)
    out.mkdir()
    SI.write_sample(out / "scan", j, ev)
    PL.jwrite(out / "plan.json", dict(status="PREPARED", study="2: scan across one strip pitch", u0_mm=U0, w0_mm=W0,
                                      main_d_mm=0.0, main_delta_mm=MAIN, side_d_mm=D_SIDE, side_delta_mm=SIDE,
                                      per_point=a.per_point, crossings=len(j), momentum_GeV=10.0,
                                      seed_collisions_resolved=int((j.seed != pd.DataFrame(rows).seed).sum()),
                                      lut=str(ld), scope="Fast chain with validated LUT2 and frozen central33; one LUT2 "
                                      "draw per crossing; no electronics, noise or threshold."))
    print(f"prepared {len(j)} crossings in {out}/scan")


if __name__ == "__main__":
    main()
