#!/usr/bin/env python3
"""Near-wire, two-wire test sample: is the mean w shift of two-anode crossings at |d| ~ 0.6 mm (Geant4 native sample,
study9, about 60 crossings per bin) a small-sample fluctuation, or real?

In the native sample, two-anode crossings 0.5-0.75 mm from the wire are rare (59 and 58 per bin) and mostly tilted
across the wires (median |theta_u| 20 deg). This sample generates that population directly, with enough statistics to
measure the mean, median and tail of dw = w_reco - w_true per bin, split by the number of anodes.

Writes ONLY the 'prepare' stage, in exactly the layout of strip_incidence_scan.py, as the single sample 'scan' of
$ROOT/strip_incidence_<tag>; the unchanged stages of strip_incidence_scan.py then run on it:
  python3 nearwire_scan.py prepare --tag nearwire_v1 [--per-point 1500]
  python3 strip_incidence_scan.py heed      --tag nearwire_v1 --heed-bin R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1
  python3 strip_incidence_scan.py moments   --tag nearwire_v1
  python3 strip_incidence_scan.py waveforms --tag nearwire_v1 --wave-bin R/pi_c33_build_v1/k2a_waveforms_central33
Same Heed source, same frozen LUT2 (one draw per crossing), same frozen central33 K2A, 0-7 us at 10 ns.

Geometry (MS1 frame, as the controlled scan of strip_incidence_scan.py; 10 GeV/c muons, sign alternating):
  theta_w in {-5, 0, +5} deg (the native selection is |theta_w| < 10 deg);
  theta_u in {-30, -25, -20, -15, 0, +15, +20, +25, +30} deg (0 = one-anode control at the same distances);
  d, the mid-gap distance to the anode, uniform in 0.45-0.80 mm with a random sign (covers the -0.75..-0.5 and
  0.5..0.75 mm bins of study9 and their edges);
  the wire index is random (anodes 20-39) and the mid-gap w uniform over one strip pitch, so U and V strip phases
  are sampled uniformly.
Ids: nw_tw{theta_w:+03d}_tu{theta_u:+03d}_{k:05d}.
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

VG = SI.V_GAS
TW = [-5, 0, 5]
TU = [-30, -25, -20, -15, 0, 15, 20, 25, 30]
D_LO, D_HI = 0.45, 0.80
SALT = "nearwire-scan-20261225"


def tracks(per_point, rng):
    """(id, row dict) for every crossing; geometry only, no files."""
    for tw in TW:
        for tu in TU:
            for k in range(per_point):
                d = rng.uniform(D_LO, D_HI) * (1 if rng.uniform() < 0.5 else -1)
                wmid = 100.0 + rng.uniform(0.0, 1.7)
                wire = 3.0 * int(rng.integers(20, 40))
                umid = wire + d
                du, dw = VG * math.tan(math.radians(tu)), VG * math.tan(math.radians(tw))
                row = dict(station=1, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-VG, v_out_mm=VG,
                           w_in_mm=wmid - dw, w_out_mm=wmid + dw, theta_u_in_deg=float(tu), theta_w_in_deg=float(tw),
                           path_length_mm=math.sqrt((2 * du) ** 2 + (2 * VG) ** 2 + (2 * dw) ** 2), edep_eV=0.0)
                yield f"nw_tw{tw:+03d}_tu{tu:+03d}_{k:05d}", row, (13 if k % 2 == 0 else -13)


def build(per_point):
    rows, ev, skipped = [], {}, 0
    for ident, row, pdg in tracks(per_point, PL.rng_for(SALT, "geometry")):
        try:
            SI.add(rows, ev, ident, row, pdg, 10.0)
        except Exception as e:
            SI.need("exact two-wire boundary" in str(e), f"unexpected geometry failure for {ident}: {e}")
            skipped += 1
    return rows, ev, skipped


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("prepare",))
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="nearwire_v1")
    ap.add_argument("--per-point", type=int, default=1500)
    a = ap.parse_args()
    out = a.root.resolve() / ("strip_incidence_" + a.tag)
    SI.need(not out.exists(), "refusing overwrite " + str(out))
    R = a.root.resolve()
    ld = R / "lut_20261130T190842Z"
    seal = json.loads((R / "fast10k_pilot100_v1/manifest.json").read_text())
    for k, n in (("lut_json_sha256", "lut.json"), ("lut_npz_sha256", "lut.npz")):
        SI.need(PL.sha256(ld / n) == seal[k], "LUT hash")
    rows, ev, skipped = build(a.per_point)
    j = SI.unique_seeds(rows)
    out.mkdir()
    SI.write_sample(out / "scan", j, ev)
    PL.jwrite(out / "plan.json", dict(status="PREPARED", study="near-wire two-anode test (study9 d split by anode count)",
                                      theta_w_deg=TW, theta_u_deg=TU, d_abs_mm=[D_LO, D_HI], per_point=a.per_point,
                                      crossings=len(j), skipped_exact_boundary=skipped, momentum_GeV=10.0,
                                      seed_collisions_resolved=int((j.seed != pd.DataFrame(rows).seed).sum()),
                                      lut=str(ld), scope="Fast chain with validated LUT2 and frozen central33; one LUT2 "
                                      "draw per crossing; no electronics, noise or threshold."))
    print(f"prepared {len(j)} crossings in {out}/scan ({skipped} skipped on an exact two-wire boundary)")


if __name__ == "__main__":
    main()
