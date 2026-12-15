#!/usr/bin/env python3
"""Position reconstruction versus the tilt ACROSS the wires (theta_u), fast chain (Claude, 2026-12-15).

10 GeV/c gun muons, Poisson ionisation from LUT2 + LUT2 avalanches + frozen central33 K2A, 2000 per angle at
theta_u = 0, 10, 20, 30, 45 deg (theta_w = 0). Track position at mid-gap uniform across one cell (u = 51 mm +- 1.5 mm)
and uniform in strip phase along the wires. Per muon and plane the charge centroid over all strips at 100 and 500 ns;
  w_rec - w = 0.85 (dU + dV) mm,  u_rec - u = 8.5 (dV - dU) mm,  dU = centroid_U - track_U (strips)
compared with the wire-only estimate of u (anode with the largest charge) and the anode-charge-weighted mean wire.

  python3 theta_u_reco_scan.py run [--tag v1] [--per-angle 2000]
Output $R/theta_u_reco_scan_<tag>/ : gun_events.csv, per_event.csv, summary.csv, summary.md (never overwritten).
"""
import argparse
import csv
import json
import math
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
SALT = "theta-u-reco-scan-20261215"
ANGLES = (0, 10, 20, 30, 45)
NB, DT = 700, 10.0
TIMES = (100, 500)
LIMITATIONS = [
    "Fast chain: Poisson ionisation from LUT2 (not Heed), LUT2 avalanches, central33 K2A; ion and approximate prompt "
    "electron current; central33 agrees with S0 to a few micrometres (c33_s0_crossings).",
    "Synthetic 10 GeV/c muons, straight tracks, tilt across the wires only (theta_w = 0), interior wires.",
    "No electronics: charge integrated from 0 to 100 and 500 ns stands in for a shaper; no noise or threshold.",
    "Centroid over all strips of a plane; no clustering, no track fit; the wire-only estimate assumes the anode "
    "with the largest charge is known.",
    "Static field, no space charge; 2100 V, Ar/CO2 70:30, 3 mm wire pitch, 1.7 mm strips, stereo 0.1.",
]


def s68(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return float("nan")
    q = np.percentile(x, [16, 84])
    return float((q[1] - q[0]) / 2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("run",))
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--per-angle", type=int, default=2000)
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    a = ap.parse_args()
    R = a.root.resolve()
    OUT = R / ("theta_u_reco_scan_" + a.tag)
    if OUT.exists():
        raise SystemExit(f"refusing to overwrite {OUT}")
    OUT.mkdir()
    (OUT / "moments").mkdir()
    VG = S.V_GAS
    lut = PL.LUT(R / "lut_20261130T190842Z", "cell")
    assert lut.ion is not None, "LUT2 has no Poisson ionisation model"
    rng0 = np.random.default_rng(20261215)
    rows, jobs, fails, wires = [], [], [], {}
    t0 = time.time()
    for tu in ANGLES:
        du = VG * math.tan(math.radians(tu))
        k = 0
        while k < a.per_angle:
            D = float(rng0.uniform(-1.5, 1.5))
            phi = float(rng0.uniform(-0.85, 0.85))
            n = int(rng0.integers(40, 80))
            umid, wmid = 51.0 + D, 1.7 * n + 5.1 + phi
            ident = f"tu{tu:02d}_{k:05d}"
            row = dict(station=1, pdg=13, momentum_GeV=10.0, u_in_mm=umid - du, u_out_mm=umid + du, v_in_mm=-VG,
                       v_out_mm=VG, w_in_mm=wmid, w_out_mm=wmid, theta_u_in_deg=float(tu), theta_w_in_deg=0.0,
                       path_length_mm=math.hypot(2 * VG, 2 * du), edep_eV=0.0)
            try:
                p0, p1, frame, mom = F.geometry(row)
                rng = PL.rng_for(SALT, ident)
                prim, info = lut.ion.generate(p0, p1, mom / PL.ION.MU_MASS_GEV, rng, spread="empirical")
                m = PL.moments_rows(prim, frame, lambda x: lut.draw(x.du0_mm, x.v0_mm, rng))
            except Exception as e:  # noqa: BLE001
                if "two-wire boundary" in str(e):
                    continue
                fails.append(ident)
                with open(OUT / "failures.txt", "a") as fh:
                    fh.write(f"=== {ident}\n{traceback.format_exc()}\n")
                if len(fails) > 50:
                    raise RuntimeError("more than 50 failed muons, see failures.txt")
                k += 1
                continue
            rec = dict(id=ident, theta_u=tu, D_mm=D, phi_mm=phi, umid=umid, wmid=wmid,
                       trackU=n + phi / 1.7 - 0.1 * D / 1.7, trackV=n + 6 + phi / 1.7 + 0.1 * D / 1.7,
                       center_mm=10 * frame["patch_shift_cm"], electrons=int(len(prim)), clouds=int(len(m)),
                       Q_fC=float(m.N_fC.sum()) if len(m) else 0.0)
            if len(m):
                f = OUT / "moments" / f"{ident}.moments.csv"
                PL.write_moments(m, f)
                jobs.append((ident, str(f), 0.0, len(prim), "poisson", 1))
                q = m.groupby("wire").N_fC.sum()
                wires[ident] = q
                rec.update(n_wires=int(len(q)), second_wire_frac=float(q.sort_values().iloc[-2] / q.sum()) if len(q) > 1 else 0.0,
                           u_wire_lead=float(rec["center_mm"] + 3 * q.idxmax()),
                           u_wire_mean=float(rec["center_mm"] + 3 * (q.index.to_numpy() * q.to_numpy()).sum() / q.sum()))
            rows.append(rec)
            k += 1
        print(f"theta_u {tu}: {a.per_angle} muons generated, {round(time.time() - t0)} s", flush=True)
    ev = pd.DataFrame(rows)
    ev.to_csv(OUT / "gun_events.csv", index=False)
    with open(OUT / "k2a_jobs.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(F.COLS)
        w.writerows(jobs)
    subprocess.run([str(R / "pi_c33_build_v1/k2a_waveforms_central33"), "--kernel", str(R / "k2a_central33_v2/kernel"),
                    "--kernel-id", S.KID, "--manifest", str(OUT / "k2a_jobs.csv"), "--out", str(OUT / "run")],
                   check=True, stdout=open(OUT / "waveforms.log", "w"), stderr=subprocess.STDOUT)
    print("central33 done", round(time.time() - t0), "s", flush=True)
    evs = pd.read_csv(OUT / "run/events.csv").set_index("id")
    raw = np.memmap(OUT / "run/waveforms.f32", dtype=np.uint8, mode="r")
    per = []
    for r in ev.itertuples(index=False):
        if r.id not in evs.index or str(evs.loc[r.id, "k2a_usable"]).lower() != "true":
            continue
        e = evs.loc[r.id]
        o, nU, nV = int(e.wf_offset), int(e.nU), int(e.nV)
        lab = {"U": np.array([int(x) for x in str(e.U_strips).split()]), "V": np.array([int(x) for x in str(e.V_strips).split()])}
        ion = np.frombuffer(raw[o:o + 4 * NB * (nU + nV)].tobytes(), dtype="<f4").astype(float).reshape(nU + nV, NB)
        o2, ne = o + 4 * NB * (nU + nV), int(e.neU) + int(e.neV)
        tr = np.frombuffer(raw[o2:o2 + 12 * ne].tobytes(), dtype=np.dtype([("s", "<i4"), ("b", "<i4"), ("v", "<f4")]))
        cur = {"U": ion[:nU].copy(), "V": ion[nU:].copy()}
        for i, t in enumerate(tr):
            cur["U" if i < int(e.neU) else "V"][t["s"], t["b"]] += t["v"]
        d = dict(id=r.id, theta_u=r.theta_u, D_mm=r.D_mm, n_wires=r.n_wires, second_wire_frac=r.second_wire_frac,
                 du_wire_lead=r.u_wire_lead - r.umid, du_wire_mean=r.u_wire_mean - r.umid)
        for T in TIMES:
            c = {}
            for p in "UV":
                qq = cur[p][:, :T // 10].sum(1) * DT
                c[p] = float((lab[p] * qq).sum() / qq.sum()) if qq.sum() > 0 else float("nan")
            dU, dV = c["U"] - r.trackU, c["V"] - r.trackV
            d[f"dU{T}"], d[f"dV{T}"] = dU, dV
            d[f"dw{T}"], d[f"du{T}"] = 0.85 * (dU + dV), 8.5 * (dV - dU)
        per.append(d)
    P = pd.DataFrame(per)
    P.to_csv(OUT / "per_event.csv", index=False, float_format="%.6g")
    summ = []
    for tu, g in P.groupby("theta_u"):
        s = dict(theta_u=tu, muons=len(g), multi_wire_frac=float((g.second_wire_frac > 0.05).mean()),
                 wire_lead_s68=s68(g.du_wire_lead), wire_lead_rms=float(g.du_wire_lead.std()),
                 wire_mean_s68=s68(g.du_wire_mean))
        for T in TIMES:
            for c in ("dw", "du"):
                x = g[f"{c}{T}"]
                s[f"{c}{T}_bias"], s[f"{c}{T}_s68"], s[f"{c}{T}_rms"] = float(x.mean()), s68(x), float(x.std())
        summ.append(s)
    Sm = pd.DataFrame(summ)
    Sm.to_csv(OUT / "summary.csv", index=False, float_format="%.5g")
    L = [f"# Reconstruction versus tilt across the wires (theta_u), {a.tag}", "",
         "| θu (°) | muons | >5% on a 2nd anode | w σ68 100 / 500 ns (mm) | u bias 100 / 500 ns (mm) | u σ68 100 / 500 ns (mm) | "
         "u RMS 100 / 500 ns (mm) | u σ68 wire only: largest anode / charge-weighted (mm) |", "|---:|---:|---:|---|---|---|---|---|"]
    for s in summ:
        L.append(f"| {s['theta_u']} | {s['muons']} | {100 * s['multi_wire_frac']:.0f}% | {s['dw100_s68']:.3f} / {s['dw500_s68']:.3f} | "
                 f"{s['du100_bias']:+.3f} / {s['du500_bias']:+.3f} | {s['du100_s68']:.3f} / {s['du500_s68']:.3f} | "
                 f"{s['du100_rms']:.3f} / {s['du500_rms']:.3f} | {s['wire_lead_s68']:.3f} / {s['wire_mean_s68']:.3f} |")
    L += ["", f"Generated {len(ev)}, failed {len(fails)}, central33 usable {len(P)}; {round(time.time() - t0)} s.", "",
          "## Limitations", ""] + ["- " + x for x in LIMITATIONS]
    (OUT / "summary.md").write_text("\n".join(L) + "\n")
    (OUT / "stats.json").write_text(json.dumps(dict(generated=len(ev), failed=len(fails), usable=len(P),
                                                    seconds=round(time.time() - t0)), indent=1) + "\n")
    print((OUT / "summary.md").read_text())


if __name__ == "__main__":
    main()
