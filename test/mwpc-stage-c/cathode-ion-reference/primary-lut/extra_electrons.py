#!/usr/bin/env python3
"""Extra single-electron Garfield++ runs for the 2100 V primary LUT: the placement plan.

  python3 extra_electrons.py plan LUT OUT [--target 1000] [--chunk 1000] [--seed 20261129]

LUT   a FOLDED primary LUT (lut.json grid fold = true); its coverage.csv gives the archive records per folded cell
OUT   new directory (refused if it exists)

For every folded cell (0.1 mm in |du0| x 0.2 mm in |v0|, around the start wire) with fewer than --target own archive
records, max(0, target - own) electrons are placed UNIFORMLY inside the cell and mirrored at random into one of the four
quadrants (su, sv = +-1 with equal probability), so every quadrant is sampled and the folding can be tested. All
electrons start at w = 0, t = 0 around wire 0 of the frozen 9-wire patch; the generator gives each 0.1 eV with an
isotropic direction (frozen code). The seeds are shuffled and cut into chunks of --chunk electrons; each chunk is one
seeded-generator job with its own synthetic crossing (input.csv: NOT a muon; it only fixes the patch frame, phase 0
at wire 0, and the Garfield seed namespace heed_seed = 1e9 + 50000 * chunk; per-electron Garfield seeds follow the
frozen rule 1 + (heed_seed + 104729 (i + 1)) mod 2e9 and cannot repeat between chunks).

Writes OUT/plan.json (inputs, counts per cell, chunk list with sha256 of every seed file), OUT/cells.csv, and per chunk
OUT/chunks/cNNNN/{seeds.csv, input.csv, placement.csv}. Writes nothing else; reads only LUT/lut.json, LUT/coverage.csv.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "extra-electrons plan v1"
CROSSING_HEADER = ("source,chunk,event,hit_index,track_id,station,det_id,pdg,u_in_mm,v_in_mm,w_in_mm,u_out_mm,v_out_mm,"
                   "w_out_mm,theta_u_in_deg,theta_w_in_deg,path_length_mm,edep_eV,pu_in_GeV,pv_in_GeV,pw_in_GeV,"
                   "momentum_GeV,heed_seed")
SEED_HEADER = "seed_index,cluster_index,u_rel_cm,v_abs_cm,w_rel_cm,t_ns"
PITCH_MM, GAP_HALF_MM = 3.0, 3.0


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def heed_seed(chunk):
    return 1_000_000_000 + 50_000 * chunk


def crossing_row(chunk):
    # station 1 (171 anodes at 3 mm: odd -> wires on multiples of the pitch), entrance u = 0 -> patch phase 0, wire 0
    return (f"extra-seeded-NOT-muon,{chunk},0,0,0,1,0,13,0,3,0,0,-3,0,0,0,6,0,0,-10,0,10,{heed_seed(chunk)}")


def cmd_plan(a):
    lut = Path(a.lut)
    meta = json.loads((lut / "lut.json").read_text())
    g = meta["grid"]
    if not g.get("fold", False):
        sys.exit("plan needs a FOLDED LUT (the extra electrons fill the folded cells)")
    cov = pd.read_csv(lut / "coverage.csv")
    du_bin, v_bin = float(g["du_bin_mm"]), float(g["v_bin_mm"])
    out = Path(a.out)
    if out.exists():
        sys.exit(f"{out} exists")
    if a.target < 1 or a.chunk < 1 or a.chunk > 50_000:
        sys.exit("--target >= 1 and 1 <= --chunk <= 50000")
    rng = np.random.default_rng(a.seed)
    rows = []
    for c in cov.sort_values(["iu", "iv"]).itertuples():
        n = max(0, a.target - int(c.own_records))
        if n == 0:
            continue
        du = c.du_lo_mm + du_bin * rng.random(n)
        v = c.v_lo_mm + v_bin * rng.random(n)
        su = rng.choice([-1, 1], n); sv = rng.choice([-1, 1], n)
        rows.append(pd.DataFrame({"iu": c.iu, "iv": c.iv, "su": su, "sv": sv, "u_mm": su * du, "v_mm": sv * v}))
    seeds = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["iu", "iv", "su", "sv", "u_mm", "v_mm"])
    if not len(seeds):
        sys.exit("every cell already has >= target records: nothing to plan")
    if (seeds.u_mm.abs() >= PITCH_MM / 2).any() or (seeds.v_mm.abs() >= GAP_HALF_MM).any():
        sys.exit("internal: a seed outside (|u| < 1.5 mm, |v| < 3 mm)")
    seeds = seeds.iloc[rng.permutation(len(seeds))].reset_index(drop=True)      # mix cells in every chunk
    out.mkdir(parents=True)
    chunks = []
    for k, start in enumerate(range(0, len(seeds), a.chunk)):
        part = seeds.iloc[start:start + a.chunk].reset_index(drop=True)
        d = out / "chunks" / f"c{k:04d}"
        d.mkdir(parents=True)
        with (d / "seeds.csv").open("w") as f:
            f.write(SEED_HEADER + "\n")
            for i, r in enumerate(part.itertuples()):
                f.write(f"{i},{i},{r.u_mm / 10.0!r},{r.v_mm / 10.0!r},0,0\n")      # cm; each electron its own cluster
        (d / "input.csv").write_text(CROSSING_HEADER + "\n" + crossing_row(k) + "\n")
        part.assign(seed_index=np.arange(len(part))).to_csv(d / "placement.csv", index=False)
        chunks.append({"chunk": k, "dir": f"chunks/c{k:04d}", "electrons": int(len(part)), "heed_seed": heed_seed(k),
                       "extract_id": f"extra_{100000 + k}", "seeds_sha256": sha256(d / "seeds.csv"),
                       "input_sha256": sha256(d / "input.csv")})
    per_cell = seeds.groupby(["iu", "iv"]).size().rename("extra").reset_index()
    cells = cov.merge(per_cell, on=["iu", "iv"], how="left").fillna({"extra": 0})
    cells["extra"] = cells.extra.astype(int)
    cells["total"] = cells.own_records + cells.extra
    cells.to_csv(out / "cells.csv", index=False)
    plan = {"version": VERSION, "lut": str(lut.resolve()), "lut_json_sha256": sha256(lut / "lut.json"),
            "coverage_sha256": sha256(lut / "coverage.csv"), "grid": g, "target_per_folded_cell": a.target,
            "chunk_size": a.chunk, "rng_seed": a.seed, "electrons": int(len(seeds)), "chunks": chunks,
            "cells_with_extra": int((cells.extra > 0).sum()), "cells": int(len(cells)),
            "min_total_per_cell": int(cells.total.min()),
            "quadrants": {f"su{su:+d}_sv{sv:+d}": int(((seeds.su == su) & (seeds.sv == sv)).sum())
                          for su in (-1, 1) for sv in (-1, 1)},
            "physics": "frozen 2100 V generator code via the seeded copy: Ar/CO2 70:30 293.15 K 760 Torr, Penning 0.57, "
                       "analytic 9-wire p3_noFW field, 0.1 eV isotropic start, no avalanche-size limit, K256 weighted archive",
            "start": "uniform in the folded cell, random quadrant, w = 0, t = 0, wire 0"}
    (out / "plan.json").write_text(json.dumps(plan, indent=1) + "\n")
    print(f"PASS plan: {plan['electrons']} electrons in {len(chunks)} chunks of <= {a.chunk}; {plan['cells_with_extra']}/"
          f"{plan['cells']} folded cells topped up to >= {a.target} (min total {plan['min_total_per_cell']}); quadrants "
          f"{plan['quadrants']}")
    print(f"PLAN={out.resolve()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("plan")
    p.add_argument("lut"); p.add_argument("out")
    p.add_argument("--target", type=int, default=1000); p.add_argument("--chunk", type=int, default=1000)
    p.add_argument("--seed", type=int, default=20261129)
    a = ap.parse_args()
    {"plan": cmd_plan}[a.cmd](a)


if __name__ == "__main__":
    main()
