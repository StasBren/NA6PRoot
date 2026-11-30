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

  python3 extra_electrons.py check PLAN EXTRA_EXTRACT REPORT.json
      integrity gate of the extracted extra records: every planned chunk DONE with an intact output (SHA256SUMS), seed
      files unchanged since planning, every chunk extracted OK, and record by record: one record per planned electron,
      start (u0, v0) = placement within 1e-9 mm, w0 = t0 = 0, start wire 0. Writes REPORT.json {"pass": ...}.

  python3 extra_electrons.py compare PLAN EXTRA_EXTRACT ARCHIVE_EXTRACT OUT
      extra records vs the archive TRAINING records of the plan's LUT, per folded cell (held-out events are not read):
      survival, multi-wire fraction and the main-cloud quantities (charge, delay, dw, r_eff, folded C1, S1, A); global
      means with the extras reweighted to the archive's cell occupancy; per-cell KS / two-proportion tests; and the
      folding test inside the extras (the four start quadrants of each folded cell). Writes OUT/compare.json,
      OUT/compare.md, OUT/cells.csv. A review aid: the verdict thresholds are written into the report.
"""
import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "extra-electrons v2"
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


# ------------------------------------------------------------------------------------------------- check (gate)
def cmd_check(a):
    plan_dir, ex = Path(a.plan).resolve(), Path(a.extract).resolve()
    p = json.loads((plan_dir / "plan.json").read_text())
    problems, n_rec, zero, multi = [], 0, 0, 0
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
        out.append(pd.DataFrame({
            "event": e, "primary": m.primary.to_numpy(), "cell": iu * grid["n_v"] + iv, "su": su, "sv": sv,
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
    out.mkdir(parents=True)
    na, ne = A.groupby("cell").size(), E.groupby("cell").size()
    cells = sorted(set(na.index) | set(ne.index))
    wcell = (na / na.sum()).reindex(cells).fillna(0) / (ne / ne.sum()).reindex(cells).replace(0, np.nan)
    E["w"] = E.cell.map(wcell).fillna(0).to_numpy()
    A["w"] = 1.0
    glob_rows = []
    for k in ["zero", "multi"] + FEAT_CONT:
        xa, xe = A[k].to_numpy(float), E[k].to_numpy(float)
        ma, sa, nea = wmean_se(xa, A.w.to_numpy())
        me, se_, nee = wmean_se(xe, E.w.to_numpy())
        pull = (me - ma) / np.hypot(sa, se_) if None not in (ma, me) and np.hypot(sa, se_) > 0 else None
        glob_rows.append({"quantity": k, "archive_mean": ma, "archive_se": sa, "extra_mean_reweighted": me, "extra_se": se_,
                          "extra_neff": nee, "diff": None if None in (ma, me) else me - ma, "pull": pull})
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
    C.to_csv(out / "cells.csv", index=False)
    tests = []
    for col in [c for c in C.columns if c.startswith(("p_", "fold_"))]:
        v = C[col].dropna().to_numpy(float)
        if len(v):
            tests.append({"test": col, "cells_tested": int(len(v)), "fraction_p_below_0.01": float(np.mean(v < 0.01)),
                          "expected_if_identical": 0.01, "median_p": float(np.median(v))})
    thr = {"max_abs_pull": a.max_pull, "max_fraction_p_below_0.01": a.max_reject}
    bad_g = [g["quantity"] for g in glob_rows if g["pull"] is not None and abs(g["pull"]) > a.max_pull]
    bad_t = [t["test"] for t in tests if t["fraction_p_below_0.01"] > a.max_reject]
    verdict = "CONSISTENT" if not bad_g and not bad_t else "DIFFERENT"
    rep = {"tool": VERSION + " compare", "verdict": verdict, "thresholds": thr, "global_outside": bad_g, "tests_outside": bad_t,
           "plan": str(plan_dir), "extra_extract": str(Path(a.extract).resolve()),
           "archive_extract": str(Path(a.archive_extract).resolve()), "lut": str(lut),
           "archive_records": int(len(A)), "extra_records": int(len(E)), "cells": len(cells),
           "global": glob_rows, "per_cell_tests": tests,
           "notes": ["archive = training events of the plan's LUT only (held-out events not read)",
                     "extra means reweighted to the archive's occupancy of the folded cells",
                     "KS p-values asymptotic; A is nearly discrete (+-1) and is compared by its mean only",
                     "per-cell p < 0.01 happens in 1 % of cells for identical distributions"]}
    (out / "compare.json").write_text(json.dumps(rep, indent=1, allow_nan=False, default=lambda x: None) + "\n")
    L = [f"# Extra electrons vs archive records: {verdict}", "",
         f"archive (training events of {lut.name}): {len(A)} records; extras: {len(E)} records; {len(cells)} folded cells", "",
         "| quantity | archive | extras (reweighted) | difference | pull |", "|---|---|---|---|---|"]
    fm = lambda x, f=".4g": "n/a" if x is None else format(x, f)
    for g in glob_rows:
        L.append(f"| {g['quantity']} | {fm(g['archive_mean'])} ± {fm(g['archive_se'], '.2g')} | {fm(g['extra_mean_reweighted'])} ± "
                 f"{fm(g['extra_se'], '.2g')} | {fm(g['diff'])} | {fm(g['pull'], '.2f')} |")
    L += ["", "| per-cell test | cells | fraction p < 0.01 (1 % if identical) | median p |", "|---|---|---|---|"]
    for t in tests:
        L.append(f"| {t['test']} | {t['cells_tested']} | {t['fraction_p_below_0.01']:.3f} | {t['median_p']:.2f} |")
    L += ["", f"Thresholds (review aid): |pull| <= {a.max_pull}, fraction p < 0.01 <= {a.max_reject}. "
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
    c = sp.add_parser("check")
    c.add_argument("plan"); c.add_argument("extract"); c.add_argument("report")
    m = sp.add_parser("compare")
    m.add_argument("plan"); m.add_argument("extract"); m.add_argument("archive_extract"); m.add_argument("out")
    m.add_argument("--min-per-cell", type=int, default=20); m.add_argument("--max-pull", type=float, default=4.0)
    m.add_argument("--max-reject", type=float, default=0.03)
    a = ap.parse_args()
    {"plan": cmd_plan, "check": cmd_check, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    main()
