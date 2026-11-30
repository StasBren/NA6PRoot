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

  python3 extra_electrons.py repair PLAN [--dry-run]
      chunks with an unsuccessful primary (Garfield refused a start inside the 30 um anode; the frozen archive reader
      refuses such an archive) are re-planned without those electrons: old output kept aside, DONE removed, plan.json
      updated, repairs.json written; then 'run PLAN JOBS' re-runs only those chunks. Refused for failures elsewhere.

  python3 extra_electrons.py check PLAN EXTRA_EXTRACT REPORT.json
      integrity gate of the extracted extra records: every planned chunk DONE with an intact output (SHA256SUMS), seed
      files unchanged since planning, every chunk extracted OK, and record by record: one record per planned electron,
      start (u0, v0) = placement within 1e-9 mm, w0 = t0 = 0, start wire 0. Writes REPORT.json {"pass": ...}.

  python3 extra_electrons.py compare PLAN EXTRA_EXTRACT ARCHIVE_EXTRACT OUT
      extra records vs the archive TRAINING records of the plan's LUT, per folded cell (held-out events are not read):
      survival, multi-wire fraction and the main-cloud quantities (charge, delay, dw, r_eff, folded C1, S1, A); global
      means with the extras reweighted to the archive's cell occupancy; per-cell KS / two-proportion tests; and the
      folding test inside the extras (the four start quadrants of each folded cell). Writes OUT/compare.json,
      OUT/compare.md, OUT/cells.csv. Archive uncertainties from a bootstrap over whole generator events; extras also
      position-matched (reweighted to the archive's 2 x 2 sub-cell occupancy inside each cell). A review aid, not a gate:
      the verdict thresholds are written into the report.

  python3 extra_electrons.py recount PLAN
      after a repair by an earlier version: recount cells.csv and the plan's coverage from the current placement files,
      and write the old -> new index / Garfield-seed mapping of each repair. Changes no seed list and no output.
"""
import argparse
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "extra-electrons v2"
CROSSING_HEADER = ("source,chunk,event,hit_index,track_id,station,det_id,pdg,u_in_mm,v_in_mm,w_in_mm,u_out_mm,v_out_mm,"
                   "w_out_mm,theta_u_in_deg,theta_w_in_deg,path_length_mm,edep_eV,pu_in_GeV,pv_in_GeV,pw_in_GeV,"
                   "momentum_GeV,heed_seed")
SEED_HEADER = "seed_index,cluster_index,u_rel_cm,v_abs_cm,w_rel_cm,t_ns"
PITCH_MM, GAP_HALF_MM = 3.0, 3.0
WIRE_RADIUS_MM, WIRE_MARGIN_MM = 0.015, 0.0005      # 30 um anode; starts closer than radius + margin are re-drawn


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_json_atomic(path, obj):
    tmp = Path(str(path) + f".tmp_{os.getpid()}")
    tmp.write_text(json.dumps(obj, indent=1) + "\n")
    os.replace(tmp, path)


def garfield_seed(heed, i):
    """frozen per-electron rule of the generator: 1 + (heed_seed + 104729 (i + 1)) mod 2e9"""
    return 1 + (heed + 104729 * (i + 1)) % 2_000_000_000


def recount(plan_dir, p, stamp):
    """cells.csv and the plan's coverage numbers from the CURRENT placement files (after repairs); old cells.csv kept."""
    lut = Path(p["lut"])
    cov = pd.read_csv(lut / "coverage.csv")
    q = pd.concat([pd.read_csv(plan_dir / c["dir"] / "placement.csv") for c in p["chunks"]], ignore_index=True)
    per = q.groupby(["iu", "iv"]).size().rename("extra").reset_index()
    cells = cov.merge(per, on=["iu", "iv"], how="left").fillna({"extra": 0})
    cells["extra"] = cells.extra.astype(int)
    cells["total"] = cells.own_records + cells.extra
    old = plan_dir / "cells.csv"
    if old.exists():
        prev = pd.read_csv(old)
        if not (len(prev) == len(cells) and (prev.extra.to_numpy() == cells.extra.to_numpy()).all()):
            old.rename(plan_dir / f"cells.orig_{stamp}.csv")
            cells.to_csv(old, index=False)
    else:
        cells.to_csv(old, index=False)
    p["electrons"] = int(len(q))
    p["cells_with_extra"] = int((cells.extra > 0).sum())
    p["min_total_per_cell"] = int(cells.total.min())
    p["quadrants"] = {f"su{su:+d}_sv{sv:+d}": int(((q.su == su) & (q.sv == sv)).sum()) for su in (-1, 1) for sv in (-1, 1)}
    short = cells[cells.total < p["target_per_folded_cell"]]
    p["cells_below_target"] = [{"iu": int(r.iu), "iv": int(r.iv), "total": int(r.total), "extra": int(r.extra)}
                               for r in short.itertuples()]
    return p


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
        bad = np.hypot(du, v) < WIRE_RADIUS_MM + WIRE_MARGIN_MM          # inside the anode: not a gas start
        while bad.any():
            du[bad] = c.du_lo_mm + du_bin * rng.random(int(bad.sum()))
            v[bad] = c.v_lo_mm + v_bin * rng.random(int(bad.sum()))
            bad = np.hypot(du, v) < WIRE_RADIUS_MM + WIRE_MARGIN_MM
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


# ------------------------------------------------------------------------------------------------------- repair
def cmd_repair(a):
    """Chunks whose generator output contains an unsuccessful primary (Garfield refused the start) cannot be read by the
    frozen archive reader. Such a chunk is re-planned WITHOUT those electrons and re-run: its output is kept aside
    (out_failed_<stamp>), DONE renamed, the original seed files kept (*.orig_<stamp>.csv), plan.json updated after each
    chunk (atomic write), old -> new index and Garfield-seed mapping written (repair_mapping_<stamp>.csv), cells.csv
    recounted, every step logged in repairs.json. A journal (repair.pending.json) exists while a repair is in progress;
    run and extract refuse while it exists. Refused if a failed start is NOT inside the anode (unknown failure)."""
    plan_dir = Path(a.plan).resolve()
    if (plan_dir / "repair.pending.json").exists():
        sys.exit(f"an interrupted repair left {plan_dir}/repair.pending.json: inspect it (README 'Repair') before continuing")
    p = json.loads((plan_dir / "plan.json").read_text())
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    found, other = [], []
    for c in p["chunks"]:
        d = plan_dir / c["dir"]
        if not (d / "DONE").exists():
            continue
        sd = pd.read_csv(d / "out" / "m_seed.csv")
        ok = sd.groupby("primary_index").successful.min()
        bad = sorted(int(i) for i in ok.index[ok != 1])
        if not bad:
            continue
        q = pd.read_csv(d / "placement.csv").set_index("seed_index")
        r = np.hypot(q.loc[bad, "u_mm"].to_numpy(), q.loc[bad, "v_mm"].to_numpy())
        for i, rr in zip(bad, r):
            (found if rr < WIRE_RADIUS_MM else other).append({"chunk": c["dir"], "seed_index": i, "r_mm": float(rr)})
    print(f"failed primaries: {len(found)} with the start inside the anode (r < {WIRE_RADIUS_MM} mm), {len(other)} elsewhere; "
          f"chunks affected: {len({x['chunk'] for x in found + other})}")
    for x in other[:20]:
        print("  NOT INSIDE THE ANODE:", x)
    if other and not a.allow_other:
        sys.exit("REFUSED: failed starts outside the anode need inspection first (physics.log of those chunks)")
    if a.dry_run or not (found or other):
        print("nothing changed" + (" (dry run)" if a.dry_run else ""))
        return
    by_chunk = {}
    for x in found + other:
        by_chunk.setdefault(x["chunk"], []).append(x["seed_index"])
    journal = plan_dir / "repair.pending.json"
    write_json_atomic(journal, {"stamp": stamp, "chunks": sorted(by_chunk), "done": []})
    log = {"stamp": stamp, "reason": "Garfield refused the start (AvalancheElectron false); starts inside the 30 um anode",
           "plan_json_sha256_before": sha256(plan_dir / "plan.json"), "removed": found + other, "chunks": [],
           "note": "repaired chunks are a NEW stochastic realisation: Garfield seeds follow the new electron index"}
    maps = []
    for c in p["chunks"]:
        if c["dir"] not in by_chunk:
            continue
        d, drop = plan_dir / c["dir"], set(by_chunk[c["dir"]])
        seeds = pd.read_csv(d / "seeds.csv", float_precision="round_trip")
        place = pd.read_csv(d / "placement.csv", float_precision="round_trip")
        keep = ~seeds.seed_index.isin(drop)
        old_idx = seeds.seed_index.to_numpy()
        new_of = {int(o): k for k, o in enumerate(old_idx[keep.to_numpy()])}
        for o in old_idx:
            n = new_of.get(int(o), -1)
            maps.append({"chunk": c["dir"], "old_seed_index": int(o), "new_seed_index": n,
                         "old_garfield_seed": garfield_seed(c["heed_seed"], int(o)),
                         "new_garfield_seed": garfield_seed(c["heed_seed"], n) if n >= 0 else -1})
        seeds = seeds[keep].reset_index(drop=True)
        seeds["seed_index"] = np.arange(len(seeds)); seeds["cluster_index"] = np.arange(len(seeds))
        place = place[~place.seed_index.isin(drop)].reset_index(drop=True)
        place["seed_index"] = np.arange(len(place))
        # new files first (*.new), then the renames, then the plan entry: an interruption leaves the journal and at most
        # one chunk in between; its originals are never deleted
        with (d / "seeds.csv.new").open("w") as f:
            f.write(SEED_HEADER + "\n")
            for r in seeds.itertuples(index=False):
                f.write(f"{int(r.seed_index)},{int(r.cluster_index)},{float(r.u_rel_cm)!r},{float(r.v_abs_cm)!r},"
                        f"{float(r.w_rel_cm)!r},{float(r.t_ns)!r}\n")
        place.to_csv(d / "placement.csv.new", index=False)
        (d / "out").rename(d / f"out_failed_{stamp}")
        (d / "DONE").rename(d / f"DONE.before_repair_{stamp}")
        for f in ("seeds.csv", "placement.csv"):
            (d / f).rename(d / f"{f[:-4]}.orig_{stamp}.csv")
            (d / f"{f}.new").rename(d / f)
        log["chunks"].append({"dir": c["dir"], "removed_seed_indices": sorted(drop), "electrons_before": c["electrons"],
                              "electrons_after": int(len(seeds)), "seeds_sha256_before": c["seeds_sha256"]})
        c["electrons"] = int(len(seeds)); c["seeds_sha256"] = sha256(d / "seeds.csv")
        p["electrons"] = int(sum(x["electrons"] for x in p["chunks"]))
        write_json_atomic(plan_dir / "plan.json", p)
        jj = json.loads(journal.read_text()); jj["done"].append(c["dir"]); write_json_atomic(journal, jj)
    pd.DataFrame(maps).to_csv(plan_dir / f"repair_mapping_{stamp}.csv", index=False)
    p = recount(plan_dir, p, stamp)
    p.setdefault("repairs", []).append(stamp)
    write_json_atomic(plan_dir / "plan.json", p)
    log["plan_json_sha256_after"] = sha256(plan_dir / "plan.json")
    log["mapping"] = f"repair_mapping_{stamp}.csv"
    rp = plan_dir / "repairs.json"
    hist = json.loads(rp.read_text()) if rp.exists() else []
    write_json_atomic(rp, hist + [log])
    journal.unlink()
    print(f"PASS repair: {len(log['chunks'])} chunks re-planned without {len(found) + len(other)} electrons "
          f"(old outputs kept as out_failed_{stamp}); cells below target: {len(p['cells_below_target'])}; now run: run PLAN JOBS")


def cmd_recount(a):
    """For a plan repaired by an earlier version: recount cells.csv / plan coverage from the current placement files and
    write the old -> new index and Garfield-seed mapping of every earlier repair (from its *.orig_<stamp>.csv files).
    Changes no seed list and no chunk output."""
    plan_dir = Path(a.plan).resolve()
    p = json.loads((plan_dir / "plan.json").read_text())
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    for c in p["chunks"]:
        if sha256(plan_dir / c["dir"] / "seeds.csv") != c["seeds_sha256"]:
            sys.exit(f"{c['dir']}: seeds.csv does not match plan.json: inconsistent plan, nothing changed")
    rp = plan_dir / "repairs.json"
    hist = json.loads(rp.read_text()) if rp.exists() else []
    for h in hist:
        mp = plan_dir / f"repair_mapping_{h['stamp']}.csv"
        if mp.exists():
            continue
        maps = []
        for ch in h["chunks"]:
            c = next(x for x in p["chunks"] if x["dir"] == ch["dir"])
            orig = pd.read_csv(plan_dir / ch["dir"] / f"seeds.orig_{h['stamp']}.csv")
            drop = set(ch["removed_seed_indices"]); k = 0
            for o in orig.seed_index:
                n = -1 if int(o) in drop else k
                k += n >= 0
                maps.append({"chunk": ch["dir"], "old_seed_index": int(o), "new_seed_index": n,
                             "old_garfield_seed": garfield_seed(c["heed_seed"], int(o)),
                             "new_garfield_seed": garfield_seed(c["heed_seed"], n) if n >= 0 else -1})
        pd.DataFrame(maps).to_csv(mp, index=False)
        h["mapping"] = mp.name
        h.setdefault("note", "repaired chunks are a NEW stochastic realisation: Garfield seeds follow the new electron index")
    if hist:
        write_json_atomic(rp, hist)
    before = p.get("min_total_per_cell")
    p = recount(plan_dir, p, stamp)
    p.setdefault("recounts", []).append(stamp)
    write_json_atomic(plan_dir / "plan.json", p)
    print(f"PASS recount: {p['electrons']} electrons; min total per folded cell {before} -> {p['min_total_per_cell']}; "
          f"cells below the target {p['target_per_folded_cell']}: {p['cells_below_target']}")


# ------------------------------------------------------------------------------------------------- check (gate)
def cmd_check(a):
    plan_dir, ex = Path(a.plan).resolve(), Path(a.extract).resolve()
    p = json.loads((plan_dir / "plan.json").read_text())
    problems, n_rec, zero, multi = [], 0, 0, 0
    if (plan_dir / "repair.pending.json").exists():
        problems.append("an interrupted repair (repair.pending.json) is not resolved")
    batch = {e["id"]: e for e in json.loads((ex / "batch.json").read_text())["events"]}
    for c in p["chunks"]:
        d, cid = plan_dir / c["dir"], c["extract_id"]
        if not (d / "DONE").exists():
            problems.append(f"{c['dir']}: not DONE"); continue
        if sha256(d / "seeds.csv") != c["seeds_sha256"] or sha256(d / "input.csv") != c["input_sha256"]:
            problems.append(f"{c['dir']}: seeds.csv / input.csv changed since planning")
        sums = d / "out" / "SHA256SUMS"
        if not sums.exists():
            problems.append(f"{c['dir']}: no out/SHA256SUMS"); continue
        for line in sums.read_text().splitlines():
            h, f = line.split(maxsplit=1)
            if f.strip() != "SHA256SUMS" and (not (d / "out" / f.strip()).exists() or sha256(d / "out" / f.strip()) != h):
                problems.append(f"{c['dir']}: out/{f.strip()} missing or changed")
        b = batch.get(cid)
        if b is None or b.get("status") != "OK":
            problems.append(f"{cid}: not extracted OK"); continue
        if os.path.realpath(b["archive"]) != os.path.realpath(d / "out" / "ion_births.root"):
            problems.append(f"{cid}: extracted from {b['archive']}, not this chunk")
        r = pd.read_csv(ex / f"{cid}.primaries.csv")
        prim = r.sort_values(["primary", "cloud_rank"]).drop_duplicates("primary").reset_index(drop=True)
        q = pd.read_csv(d / "placement.csv").sort_values("seed_index").reset_index(drop=True)
        if len(prim) != len(q) or len(q) != c["electrons"]:
            problems.append(f"{cid}: {len(prim)} records for {c['electrons']} planned electrons"); continue
        if not ((prim.k0 == 0).all() and np.allclose(prim.u0_mm, q.u_mm, atol=1e-9, rtol=0)
                and np.allclose(prim.v0_mm, q.v_mm, atol=1e-9, rtol=0)
                and np.allclose(prim.w0_mm, 0, atol=1e-9) and np.allclose(prim.t0_ns, 0, atol=1e-9)):
            problems.append(f"{cid}: record starts differ from the placement (u0, v0, w0 = 0, t0 = 0, wire 0)")
        n_rec += len(prim); zero += int((prim.n_clouds == 0).sum()); multi += int((prim.n_clouds > 1).sum())
    if n_rec != p["electrons"] and not problems:
        problems.append(f"{n_rec} records for {p['electrons']} planned electrons")
    extra_ids = sorted(x[: -len(".primaries.csv")] for x in os.listdir(ex) if x.endswith(".primaries.csv"))
    planned = sorted(c["extract_id"] for c in p["chunks"])
    if extra_ids != planned:
        problems.append(f"extraction holds {len(extra_ids)} events, plan has {len(planned)} chunks (or other ids)")
    rep = {"tool": VERSION + " check", "pass": not problems, "plan": str(plan_dir), "extract": str(ex),
           "plan_json_sha256": sha256(plan_dir / "plan.json"), "lut": p["lut"], "lut_json_sha256": p["lut_json_sha256"],
           "chunks": len(p["chunks"]), "records": n_rec, "zero_ion_records": zero, "multi_cloud_records": multi,
           "problems": problems[:200], "n_problems": len(problems)}
    Path(a.report).write_text(json.dumps(rep, indent=1) + "\n")
    for x in problems[:20]:
        print("  PROBLEM:", x)
    if problems:
        sys.exit(f"FAIL check: {len(problems)} problems (see {a.report})")
    print(f"PASS check: {n_rec} extra records = planned electrons, all {len(p['chunks'])} chunks intact and extracted, starts "
          f"match the placement; {zero} without ions ({zero / max(n_rec, 1):.1%}), {multi} multi-wire")


# --------------------------------------------------------------------------------------------------------- compare
FEAT_CONT = ["N_tot_fC", "delay_ns", "dw_mm", "r_eff_um", "C1_f", "S1_f", "A_f"]
FEAT_KS = ["N_tot_fC", "delay_ns", "dw_mm", "r_eff_um", "S1_f"]


def ks_p(a, b):
    """Two-sample Kolmogorov-Smirnov statistic and asymptotic p-value (no scipy)."""
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    n, m = len(a), len(b)
    if n < 2 or m < 2:
        return None, None
    x = np.r_[a, b]
    d = float(np.max(np.abs(np.searchsorted(a, x, "right") / n - np.searchsorted(b, x, "right") / m)))
    ne = n * m / (n + m)
    lam = (np.sqrt(ne) + 0.12 + 0.11 / np.sqrt(ne)) * d
    j = np.arange(1, 101)
    pv = float(np.clip(2 * np.sum((-1) ** (j - 1) * np.exp(-2 * j ** 2 * lam ** 2)), 0, 1)) if lam > 0 else 1.0
    return d, pv


def prop_p(k1, n1, k2, n2):
    if min(n1, n2) == 0:
        return None
    p = (k1 + k2) / (n1 + n2)
    se = np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    if se == 0:
        return 1.0
    z = abs(k1 / n1 - k2 / n2) / se
    return float(math.erfc(z / np.sqrt(2)))


def records(extract, ids, grid):
    """One row per primary: start cell (folded), survival, number of clouds, total charge and main-cloud quantities
    mapped to the folded frame (C1 * su, S1 * sv, A * sv; dk * su)."""
    out = []
    for e in ids:
        r = pd.read_csv(Path(extract) / f"{e}.primaries.csv")
        if not len(r):
            continue
        tot = r[r.n_clouds > 0].groupby("primary").N_fC.sum()
        m = r.sort_values(["primary", "cloud_rank"]).drop_duplicates("primary").copy()
        m = m[np.abs(m.k0) <= grid["max_start_wire"]]
        su = np.where(m.du0_mm < 0, -1, 1) if grid["fold"] else np.ones(len(m), int)
        sv = np.where(m.v0_mm < 0, -1, 1) if grid["fold"] else np.ones(len(m), int)
        duf, vf = su * m.du0_mm.to_numpy(), sv * m.v0_mm.to_numpy()
        iu = np.clip(np.floor((duf - grid["du_lo_mm"]) / grid["du_bin_mm"]).astype(int), 0, grid["n_du"] - 1)
        iv = np.clip(np.floor((vf - grid["v_lo_mm"]) / grid["v_bin_mm"]).astype(int), 0, grid["n_v"] - 1)
        alive = (m.n_clouds > 0).to_numpy()
        f = lambda x: np.where(alive, x, np.nan)
        jsu = np.clip(np.floor((duf - grid["du_lo_mm"]) / grid["du_bin_mm"] * 2).astype(int) - 2 * iu, 0, 1)
        jsv = np.clip(np.floor((vf - grid["v_lo_mm"]) / grid["v_bin_mm"] * 2).astype(int) - 2 * iv, 0, 1)
        out.append(pd.DataFrame({
            "event": e, "primary": m.primary.to_numpy(), "cluster": m.cluster.to_numpy(), "du_f": duf, "v_f": vf,
            "cell": iu * grid["n_v"] + iv, "sub": jsu * 2 + jsv, "su": su, "sv": sv,
            "zero": ~alive, "multi": (m.n_clouds > 1).to_numpy(), "n_clouds": m.n_clouds.to_numpy(),
            "N_tot_fC": np.where(alive, tot.reindex(m.primary).fillna(0).to_numpy(), 0.0),
            "delay_ns": f(m.delay_ns.to_numpy()), "dw_mm": f(m.dw_mm.to_numpy()), "r_eff_um": f(m.r_eff_um.to_numpy()),
            "dk_f": f(m.dk.to_numpy() * su), "C1_f": f(m.C1.to_numpy() * su), "S1_f": f(m.S1.to_numpy() * sv),
            "A_f": f(m.A.to_numpy() * sv)}))
    return pd.concat(out, ignore_index=True)


def wmean_se(x, w):
    ok = np.isfinite(x)
    x, w = x[ok], w[ok]
    if len(x) < 2 or w.sum() <= 0:
        return None, None, 0
    mu = float(np.sum(w * x) / np.sum(w))
    neff = float(w.sum() ** 2 / np.sum(w ** 2))
    var = float(np.sum(w * (x - mu) ** 2) / np.sum(w))
    return mu, float(np.sqrt(var / neff)), neff


def cmd_compare(a):
    plan_dir = Path(a.plan).resolve()
    p = json.loads((plan_dir / "plan.json").read_text())
    lut = Path(p["lut"])
    if sha256(lut / "lut.json") != p["lut_json_sha256"]:
        sys.exit(f"{lut}/lut.json changed since the plan was made")
    out = Path(a.out)
    if out.exists():
        sys.exit(f"{out} exists")
    meta = json.loads((lut / "lut.json").read_text())
    grid = dict(meta["grid"]); grid["max_start_wire"] = meta.get("max_start_wire", 1)
    train = (lut / "train_events.txt").read_text().split()
    ex_ids = [c["extract_id"] for c in p["chunks"]]
    A = records(a.archive_extract, train, grid)
    E = records(a.extract, ex_ids, grid)
    n_arch_all = len(A)
    A = A[A.cell.isin(set(E.cell))].reset_index(drop=True)      # compare where both exist (cells without extras: none planned)
    out.mkdir(parents=True)
    na, ne = A.groupby("cell").size(), E.groupby("cell").size()
    cells = sorted(set(na.index) | set(ne.index))
    wcell = (na / na.sum()).reindex(cells).fillna(0) / (ne / ne.sum()).reindex(cells).replace(0, np.nan)
    E["w"] = E.cell.map(wcell).fillna(0).to_numpy()
    A["w"] = 1.0
    # position-matched weights: inside each cell, extras reweighted to the archive's occupancy of its 2 x 2 sub-cells
    # (extras are uniform in the cell, archive starts follow the tracks)
    def sub_share(T):
        ns = T.groupby(["cell", "sub"]).size()
        return ns / ns.index.get_level_values(0).map(T.groupby("cell").size()).to_numpy()
    sa_, se_ = sub_share(A), sub_share(E)
    ratio = (sa_.reindex(se_.index).fillna(0) / se_).to_dict()
    E["wp"] = E.w * np.array([ratio.get((c, b), 0.0) for c, b in zip(E.cell, E["sub"])])
    # archive uncertainty from a bootstrap over whole GENERATOR EVENTS (electrons of one muon / Heed cluster are correlated)
    rng = np.random.default_rng(a.seed)
    evs = A.event.to_numpy(); ue, inv = np.unique(evs, return_inverse=True)
    glob_rows = []
    for k in ["zero", "multi"] + FEAT_CONT:
        xa, xe = A[k].to_numpy(float), E[k].to_numpy(float)
        ma, sa, nea = wmean_se(xa, A.w.to_numpy())
        okk = np.isfinite(xa)
        s_e = np.bincount(inv[okk], weights=xa[okk], minlength=len(ue)); n_e = np.bincount(inv[okk], minlength=len(ue))
        bs = []
        for _ in range(a.bootstrap):
            pick = np.bincount(rng.integers(0, len(ue), len(ue)), minlength=len(ue))
            bs.append((pick * s_e).sum() / max((pick * n_e).sum(), 1))
        sa_b = float(np.std(bs)) if bs else None
        me, se_e, nee = wmean_se(xe, E.w.to_numpy())
        mp, sp_, nep = wmean_se(xe, E.wp.to_numpy())
        sab = sa_b if sa_b is not None else sa
        pull = (me - ma) / np.hypot(sab, se_e) if None not in (ma, me) and np.hypot(sab, se_e) > 0 else None
        pull_p = (mp - ma) / np.hypot(sab, sp_) if None not in (ma, mp) and np.hypot(sab, sp_) > 0 else None
        rel = lambda m: None if None in (m, ma) or ma == 0 else (m - ma) / abs(ma)
        glob_rows.append({"quantity": k, "archive_mean": ma, "archive_se_independent": sa, "archive_se_event_bootstrap": sa_b,
                          "extra_mean_reweighted": me, "extra_se": se_e, "extra_neff": nee,
                          "diff": None if None in (ma, me) else me - ma, "rel_diff": rel(me), "pull": pull,
                          "extra_mean_position_matched": mp, "extra_se_position_matched": sp_,
                          "rel_diff_position_matched": rel(mp), "pull_position_matched": pull_p})
    # per-cell tests (archive vs extras) and folding tests inside the extras
    crow, rej = [], {}
    for c in cells:
        ga, ge = A[A.cell == c], E[E.cell == c]
        r = {"cell": int(c), "iu": int(c // grid["n_v"]), "iv": int(c % grid["n_v"]), "archive": len(ga), "extra": len(ge)}
        r["p_zero"] = prop_p(int(ga.zero.sum()), len(ga), int(ge.zero.sum()), len(ge))
        r["p_multi"] = prop_p(int(ga.multi.sum()), len(ga), int(ge.multi.sum()), len(ge))
        for k in FEAT_KS:
            xa, xe = ga[k].dropna().to_numpy(), ge[k].dropna().to_numpy()
            r[f"p_{k}"] = ks_p(xa, xe)[1] if min(len(xa), len(xe)) >= a.min_per_cell else None
        for side, col in (("u", "su"), ("v", "sv")):
            g1, g2 = ge[ge[col] > 0], ge[ge[col] < 0]
            r[f"fold_{side}_p_zero"] = prop_p(int(g1.zero.sum()), len(g1), int(g2.zero.sum()), len(g2))
            for k in ("N_tot_fC", "delay_ns", "S1_f"):
                x1, x2 = g1[k].dropna().to_numpy(), g2[k].dropna().to_numpy()
                r[f"fold_{side}_p_{k}"] = ks_p(x1, x2)[1] if min(len(x1), len(x2)) >= a.min_per_cell else None
        crow.append(r)
    C = pd.DataFrame(crow)
    # why per-cell tests reject: (1) archive electrons of one Heed cluster start at nearly the same point (not independent:
    # keep one electron per cluster); (2) position inside the cell (test inside 2 x 2 sub-cells); (3) the delay gradient
    # inside a cell, measured on the extras
    A1 = A.drop_duplicates(["event", "cluster"]) if "cluster" in A else A
    diag = {"archive_records": int(len(A)), "archive_one_per_cluster": int(len(A1))}
    for k in ("delay_ns", "N_tot_fC"):
        p_dc, p_sub = [], []
        for c in cells:
            xa, xe = A1[A1.cell == c][k].dropna().to_numpy(), E[E.cell == c][k].dropna().to_numpy()
            if min(len(xa), len(xe)) >= a.min_per_cell:
                p_dc.append(ks_p(xa, xe)[1])
            for b_ in range(4):
                ya = A[(A.cell == c) & (A["sub"] == b_)][k].dropna().to_numpy()
                ye = E[(E.cell == c) & (E["sub"] == b_)][k].dropna().to_numpy()
                if min(len(ya), len(ye)) >= 15:
                    p_sub.append(ks_p(ya, ye)[1])
        diag[k] = {"one_per_cluster_cells": len(p_dc), "one_per_cluster_fraction_p_below_0.01": float(np.mean(np.array(p_dc) < 0.01)) if p_dc else None,
                   "subcell_tests": len(p_sub), "subcell_fraction_p_below_0.01": float(np.mean(np.array(p_sub) < 0.01)) if p_sub else None}
    rng_d, rms_d, slope = [], [], []
    for c in cells:
        ge = E[(E.cell == c) & E.delay_ns.notna()]
        if len(ge) < 100:
            continue
        mu = ge.groupby("sub").delay_ns.mean()
        rng_d.append(float(mu.max() - mu.min())); rms_d.append(float(ge.delay_ns.std()))
        if ge.v_f.std() > 0:
            slope.append(float(np.polyfit(ge.v_f, ge.delay_ns, 1)[0]))
    diag["delay_inside_cell_extras"] = {"median_range_of_subcell_means_ns": float(np.median(rng_d)) if rng_d else None,
                                        "median_delay_rms_in_cell_ns": float(np.median(rms_d)) if rms_d else None,
                                        "median_slope_ns_per_mm_vs_v": float(np.median(slope)) if slope else None}
    C.to_csv(out / "cells.csv", index=False)
    tests = []
    for col in [c for c in C.columns if c.startswith(("p_", "fold_"))]:
        v = C[col].dropna().to_numpy(float)
        if len(v):
            tests.append({"test": col, "cells_tested": int(len(v)), "fraction_p_below_0.01": float(np.mean(v < 0.01)),
                          "expected_if_identical": 0.01, "median_p": float(np.median(v))})
    thr = {"max_abs_pull": a.max_pull, "max_fraction_p_below_0.01": a.max_reject}
    bad_g = [g["quantity"] for g in glob_rows if g["pull_position_matched"] is not None and abs(g["pull_position_matched"]) > a.max_pull]
    bad_t = [t["test"] for t in tests if t["fraction_p_below_0.01"] > a.max_reject]
    verdict = "CONSISTENT" if not bad_g and not bad_t else "DIFFERENT"
    rep = {"tool": VERSION + " compare", "verdict": verdict, "thresholds": thr, "global_outside": bad_g, "tests_outside": bad_t,
           "plan": str(plan_dir), "extra_extract": str(Path(a.extract).resolve()),
           "archive_extract": str(Path(a.archive_extract).resolve()), "lut": str(lut),
           "archive_records": int(len(A)), "archive_records_in_cells_without_extras": int(n_arch_all - len(A)),
           "extra_records": int(len(E)), "cells": len(cells), "bootstrap_events": a.bootstrap,
           "global": glob_rows, "per_cell_tests": tests, "rejection_diagnostics": diag,
           "notes": ["archive = training events of the plan's LUT only (held-out events not read)",
                     "extra means reweighted to the archive's occupancy of the folded cells",
                     "KS p-values asymptotic; A is nearly discrete (+-1) and is compared by its mean only",
                     "per-cell p < 0.01 happens in 1 % of cells for identical distributions",
                     "the verdict uses the position-matched pulls with the event-bootstrap archive uncertainty; it is a "
                     "diagnostic, not a gate and not a proof of equivalence",
                     "per-cell KS tests compare extras (uniform in the cell) with archive starts as they come: a "
                     "position dependence inside a cell can reject them even if both follow the same physics"]}
    (out / "compare.json").write_text(json.dumps(rep, indent=1, allow_nan=False, default=lambda x: None) + "\n")
    L = [f"# Extra electrons vs archive records: {verdict}", "",
         f"archive (training events of {lut.name}): {len(A)} records; extras: {len(E)} records; {len(cells)} folded cells", "",
         "| quantity | archive (± event bootstrap) | extras, cell-reweighted | rel. diff | pull | extras, position-matched | rel. diff | pull |",
         "|---|---|---|---|---|---|---|---|"]
    fm = lambda x, f=".4g": "n/a" if x is None else format(x, f)
    for g in glob_rows:
        L.append(f"| {g['quantity']} | {fm(g['archive_mean'])} ± {fm(g['archive_se_event_bootstrap'], '.2g')} | "
                 f"{fm(g['extra_mean_reweighted'])} | {fm(g['rel_diff'], '+.2%')} | {fm(g['pull'], '.2f')} | "
                 f"{fm(g['extra_mean_position_matched'])} | {fm(g['rel_diff_position_matched'], '+.2%')} | {fm(g['pull_position_matched'], '.2f')} |")
    L += ["", "| per-cell test | cells | fraction p < 0.01 (1 % if identical) | median p |", "|---|---|---|---|"]
    for t in tests:
        L.append(f"| {t['test']} | {t['cells_tested']} | {t['fraction_p_below_0.01']:.3f} | {t['median_p']:.2f} |")
    L += ["", "Why per-cell tests reject (archive vs extras):", "", "| quantity | all archive electrons | one electron per Heed cluster | inside 2 x 2 sub-cells |", "|---|---|---|---|"]
    for k in ("delay_ns", "N_tot_fC"):
        t0 = next((t for t in tests if t["test"] == f"p_{k}"), None)
        L.append(f"| {k} | {fm(t0['fraction_p_below_0.01'] if t0 else None, '.3f')} | {fm(diag[k]['one_per_cluster_fraction_p_below_0.01'], '.3f')} "
                 f"({diag[k]['one_per_cluster_cells']} cells) | {fm(diag[k]['subcell_fraction_p_below_0.01'], '.3f')} ({diag[k]['subcell_tests']} sub-cells) |")
    di = diag["delay_inside_cell_extras"]
    L += ["", f"delay inside a cell (extras): median range of the 4 sub-cell means {fm(di['median_range_of_subcell_means_ns'], '.3g')} ns, "
          f"median delay rms in a cell {fm(di['median_delay_rms_in_cell_ns'], '.3g')} ns, median slope vs v {fm(di['median_slope_ns_per_mm_vs_v'], '.3g')} ns/mm; "
          f"archive {diag['archive_records']} electrons, {diag['archive_one_per_cluster']} after one per cluster"]
    L += ["", f"Thresholds (review aid, not a gate): position-matched |pull| <= {a.max_pull}, fraction p < 0.01 <= {a.max_reject}. "
          f"Outside: {bad_g + bad_t if bad_g + bad_t else 'none'}."]
    (out / "compare.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    print(f"COMPARE={out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("plan")
    p.add_argument("lut"); p.add_argument("out")
    p.add_argument("--target", type=int, default=1000); p.add_argument("--chunk", type=int, default=1000)
    p.add_argument("--seed", type=int, default=20261129)
    r = sp.add_parser("repair")
    r.add_argument("plan"); r.add_argument("--dry-run", action="store_true"); r.add_argument("--allow-other", action="store_true")
    rc = sp.add_parser("recount")
    rc.add_argument("plan")
    c = sp.add_parser("check")
    c.add_argument("plan"); c.add_argument("extract"); c.add_argument("report")
    m = sp.add_parser("compare")
    m.add_argument("plan"); m.add_argument("extract"); m.add_argument("archive_extract"); m.add_argument("out")
    m.add_argument("--min-per-cell", type=int, default=20); m.add_argument("--max-pull", type=float, default=4.0)
    m.add_argument("--max-reject", type=float, default=0.03); m.add_argument("--bootstrap", type=int, default=200)
    m.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    {"plan": cmd_plan, "repair": cmd_repair, "recount": cmd_recount, "check": cmd_check, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    main()
