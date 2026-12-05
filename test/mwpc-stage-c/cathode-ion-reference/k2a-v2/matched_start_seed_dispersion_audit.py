#!/usr/bin/env python3
"""Read-only seed, dispersion and configuration audit of the matched-start microscopic pilot (192 avalanches) and its
continuation (576 avalanches) on the same 48 start positions. No simulation, no LUT change, no model fitting.

Questions answered with existing files only:
  1. configuration identity  - executable / Garfield library hashes and modification times against the run outputs,
                               identical Magboltz/Penning log headers, identical starts;
  2. sample independence     - every Garfield seed recomputed from its documented rule, uniqueness, disjointness of the
                               two streams and of the later historical controls;
  3. zero-ion outcomes       - 'instant' terminations (<= 1 electron, < 1 ms) vs drift/attachment zeros;
  4. exchangeability         - exact conditional test that pilot and continuation share the per-start zero
                               probabilities (sum of hypergeometrics given per-start totals), with cathode-surface starts
                               (|v0| >= 3 - 1e-3 mm) separated;
  5. agreement with LUT2     - exact Poisson-binomial predictive counts from the frozen pool zero probabilities
                               (taken from the existing survival audit, hash-checked), chi-square dispersion, and the
                               pilot/continuation per-start correlation;
  6. positive-charge shape   - pilot vs continuation two-sample KS and means of Q | Q > 0;
  7. cathode-surface census  - fraction of direct-Heed conduction electrons within 1/10/100 um of a cathode plane, and
                               LUT2 pool zero fraction versus distance to the cathode (frozen lut.npz, read only).

  python3 matched_start_seed_dispersion_audit.py [--root R] [--tag v1] [--build MB] [--garfield-lib DIR]
Output: R/mixed_microscopic_panel_v1/matched_start_v1/seed_dispersion_audit_<tag>/{summary.json,per_start.csv,
        zero_runs.csv,heed_surface.csv,lut_surface.csv}; refuses to overwrite.
"""
import argparse
import hashlib
import json
import os
import re
import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "primary-lut"))
import primary_lut as PL  # noqa: E402

EF = 1.602176634e-4
HALF_GAP_MM = 3.0
SURFACE_MM = 1e-3          # cathode-surface start: within 1 um of a cathode plane (predeclared)
PILOT_RULE = "matched-start-202612040|"
CONT_RULE = "matched-start-survival-202612041|"


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def seed_of(prefix, ident):
    return 1 + int(hashlib.sha256((prefix + ident).encode()).hexdigest()[:12], 16) % 2000000000


def mtime(p):
    return os.stat(p).st_mtime


def hypergeom_sum(totals, n_each, n_pilot):
    """Exact distribution of the pilot zero count given per-start totals (exchangeable repeats).
    n_each may be a scalar or one total repeat count per start."""
    d = np.array([1.0])
    n_each = np.broadcast_to(np.asarray(n_each), (len(totals),))
    for z, n in zip(totals, n_each):
        z, n = int(z), int(n)
        pmf = np.array([comb(z, k) * comb(n - z, n_pilot - k) / comb(n, n_pilot)
                        for k in range(0, min(n_pilot, z) + 1)])
        d = np.convolve(d, pmf)
    return d


def table_states(log):
    """Magboltz table state of every avalanche from the executable log. The tables start at SetMaxElectronEnergy(200)
    and are rebuilt in the running process when an electron exceeds the range ('Increasing energy range to X eV');
    every later avalanche of that process uses the rebuilt table."""
    state, states, events, last = "INITIAL_200eV", {}, [], None
    for line in Path(log).read_text().splitlines():
        if line.startswith("sample "):
            f = line.split()
            states[f[2]] = state
            last = f[2]
        elif "Increasing energy range to" in line:
            state = "REBUILT_" + line.split("to")[-1].strip().rstrip(".").replace(" ", "")
            events.append(dict(after_id=last, new_state=state, line=line.strip()))
    return states, events


def poisson_binomial(ps):
    d = np.array([1.0])
    for q in ps:
        d = np.convolve(d, [1 - q, q])
    return d


def tail(d, k):
    c = np.cumsum(d)
    return dict(observed=int(k), expected=float(np.dot(np.arange(len(d)), d)),
                central95=[int(np.searchsorted(c, .025)), int(np.searchsorted(c, .975))],
                p_ge=float(d[k:].sum()), p_le=float(d[:k + 1].sum()))


def ks_two_sample(a, b):
    a, b = np.sort(a), np.sort(b)
    x = np.concatenate([a, b])
    fa = np.searchsorted(a, x, side="right") / len(a)
    fb = np.searchsorted(b, x, side="right") / len(b)
    dmax = float(np.abs(fa - fb).max())
    ne = len(a) * len(b) / (len(a) + len(b))
    lam = (np.sqrt(ne) + .12 + .11 / np.sqrt(ne)) * dmax
    p = 2 * sum((-1) ** (j - 1) * np.exp(-2 * j * j * lam * lam) for j in range(1, 101))
    return dict(D=dmax, p_asymptotic=float(min(max(p, 0.), 1.)), n=[len(a), len(b)])


def read_run(folder, jobs):
    st = pd.read_csv(folder / "status.csv")
    need(st.id.is_unique and set(st.id) == set(jobs.id), f"job census {folder}")
    need((st.ok == 1).all(), f"failed avalanche in {folder}")
    need(list(st.id) == list(jobs.id), f"status order differs from job order in {folder}")
    st["start_id"] = st.id.str.split("_r").str[0]
    st["zero"] = st.callback_births == 0
    st["instant"] = st.zero & (st["ne"] <= 1) & (st.compute_ms < 1.0)
    st["Q_fC"] = st.callback_births * EF
    return st


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--build", type=Path, default=None, help="build dir of the matched-start executable "
                    "(default ROOT/mixed_heed_build_v1)")
    ap.add_argument("--garfield-lib", type=Path, default=Path.home() / "na6p/install/garfieldpp/lib")
    ap.add_argument("--heed-chunk", type=int, default=2_000_000)
    a = ap.parse_args()
    R = a.root.resolve()
    M = R / "mixed_microscopic_panel_v1/matched_start_v1"
    S = M / "survival_audit_v1"
    out = M / ("seed_dispersion_audit_" + a.tag)
    need(not out.exists(), "refusing overwrite: " + str(out))
    build = (a.build or R / "mixed_heed_build_v1").resolve()
    exe = build / "mwpc_matched_start_avalanche_v1"
    lutdir = R / "lut_20261130T190842Z"

    # ---- frozen inputs unchanged since the runs (the existing plans carry their hashes)
    for plan in (M / "plan.json", S / "plan.json"):
        for f, h in json.loads(plan.read_text())["sha256"].items():
            need(PL.sha256(f) == h, "input changed since its plan: " + f)
    starts = pd.read_csv(M / "starts.csv", float_precision="round_trip")
    jp = pd.read_csv(M / "jobs.csv", float_precision="round_trip")
    jc = pd.read_csv(S / "jobs.csv", float_precision="round_trip")
    need(len(starts) == 48 and len(jp) == 192 and len(jc) == 576, "pilot/continuation census")
    pil = read_run(M / "microscopic", jp)
    con = read_run(S / "microscopic", jc)
    need(int(pil.zero.sum()) == 51 and int(con.zero.sum()) == 91, "zero counts differ from the recorded results")

    # ---- 1. configuration identity
    cfg = {}
    need(exe.is_file(), "missing executable " + str(exe))
    first_out = min(mtime(M / "microscopic/status.csv"), mtime(M / "microscopic/clouds.csv"))
    libs = [a.garfield_lib.resolve() / n for n in ("libGarfield.so.0.3", "libGarfieldRandom.so")]
    cfg["executable"] = dict(path=str(exe), sha256=PL.sha256(exe), mtime=mtime(exe))
    need(all(p.is_file() for p in libs), "missing Garfield library in " + str(a.garfield_lib))
    cfg["libraries"] = {str(p): dict(sha256=PL.sha256(p), mtime=mtime(p)) for p in libs}
    cfg["pilot_output_mtime"] = first_out
    cfg["continuation_output_mtime"] = mtime(S / "microscopic/status.csv")
    cfg["executable_older_than_pilot_output"] = cfg["executable"]["mtime"] < first_out
    cfg["libraries_older_than_pilot_output"] = all(v["mtime"] < first_out for v in cfg["libraries"].values())
    heads = []
    for log in (M / "microscopic.log", S / "microscopic.log"):
        lines = log.read_text().splitlines()
        first = next((i for i, x in enumerate(lines) if x.startswith("sample ")), len(lines))
        heads.append(lines[:first])
    cfg["log_headers_identical"] = heads[0] == heads[1]
    cfg["log_header"] = heads[0]
    src = Path(__file__).resolve().parents[3] / "mwpc-avalanche/phaseB_matched_start_avalanche_v1.cxx"
    cfg["source_in_checkout"] = dict(path=str(src), sha256=PL.sha256(src)) if src.is_file() else None
    sp = jp.assign(start_id=jp.id.str.split("_r").str[0]).groupby("start_id")[["du0_mm", "v0_mm"]].first()
    sc = jc.assign(start_id=jc.id.str.split("_r").str[0])
    same = sc.join(sp, on="start_id", rsuffix="_p")
    cfg["identical_starts"] = bool(((same.du0_mm == same.du0_mm_p) & (same.v0_mm == same.v0_mm_p)).all())
    cfg["identical_starts_to_starts_csv"] = bool(np.allclose(
        sp.loc[starts.start_id].to_numpy(), starts[["du0_mm", "v0_mm"]].to_numpy(), rtol=0, atol=0))
    cfg["note"] = ("Same executable file for both runs if its mtime precedes the pilot output and no rebuild happened "
                   "in between (the file is single and was not replaced: its mtime would be later). Magboltz tables "
                   "are computed on the fly (Initialise(false), 200 eV), no gas file. Geometry arithmetic: literal "
                   "0.3 cm pitch (NOT the historical 0.1*3.0 of the LUT2 generators).")

    # ---- 2. seeds
    sd = {}
    rp = jp.id.map(lambda i: seed_of(PILOT_RULE, i))
    rc = jc.id.map(lambda i: seed_of(CONT_RULE, i))
    sd["pilot_rule_reproduces_all"] = bool((rp == jp.seed).all())
    sd["continuation_rule_reproduces_all"] = bool((rc == jc.seed).all())
    sd["unique_within_pilot"] = bool(jp.seed.is_unique)
    sd["unique_within_continuation"] = bool(jc.seed.is_unique)
    sd["pilot_continuation_overlap"] = int(len(set(jp.seed) & set(jc.seed)))
    # The historical/arithmetic controls are deliberate same-seed replays of selected pilot avalanches (directories
    # named <pilot id>_<variant>); they are reproducibility checks, not independent samples, and are listed as such.
    other = {}
    for d in sorted(M.glob("*_control_*")):
        ids = sorted({m.group(0) for p in d.iterdir() if p.is_dir()
                      for m in [re.match(r"s\d{3}_r\d{2}", p.name)] if m})
        other[d.name] = dict(replayed_pilot_ids=ids, all_ids_in_pilot=bool(set(ids) <= set(jp.id)),
                             any_ids_in_continuation=bool(set(ids) & set(jc.id)))
    sd["same_seed_control_replays"] = other
    sd["seed_range"] = [int(min(jp.seed.min(), jc.seed.min())), int(max(jp.seed.max(), jc.seed.max()))]

    # ---- 3. zero classes
    zr = []
    for name, d in (("PILOT", pil), ("CONTINUATION", con)):
        z = d[d.zero]
        zr.append(z.assign(run=name)[["run", "id", "start_id", "ne", "ni", "collected", "other_endpoints",
                                       "compute_ms", "instant"]])
    zero_runs = pd.concat(zr, ignore_index=True)
    zc = {name: dict(runs=int(len(d)), zero=int(d.zero.sum()), instant=int(d.instant.sum()),
                     drift_or_attachment=int((d.zero & ~d.instant).sum()),
                     multi_wire_avalanches=int((d.n_clouds > 1).sum()),
                     attached_noncollected_total=(int(d.attached_noncollected.sum())
                                                  if "attached_noncollected" in d else "NOT_RECORDED_BY_V1_EXECUTABLE"))
          for name, d in (("PILOT", pil), ("CONTINUATION", con))}
    # LUT2 has 0 multi-wire records (lut.json); a nonzero microscopic count is a format/physics difference to report.

    # ---- 4/5. per-start tables, exchangeability, LUT agreement
    pool = pd.read_csv(S / "combined/per_start.csv", float_precision="round_trip").set_index("start_id")
    need(len(pool) == 48, "combined per-start census")
    ps = starts.set_index("start_id")[["panel_id", "pdg", "du0_mm", "v0_mm", "u_bin", "v_bin"]].copy()
    ps["p_zero_pool"] = pool.p_zero_pool
    ps["mean_Q_pool_fC"] = pool.mean_Q_pool_fC
    ps["pilot_zero"] = pil.groupby("start_id").zero.sum()
    ps["cont_zero"] = con.groupby("start_id").zero.sum()
    ps["pilot_instant"] = pil.groupby("start_id").instant.sum()
    ps["cont_instant"] = con.groupby("start_id").instant.sum()
    ps["surface"] = (HALF_GAP_MM - ps.v0_mm.abs()) <= SURFACE_MM
    ps["cathode_distance_um"] = 1e3 * (HALF_GAP_MM - ps.v0_mm.abs())
    tests = {}
    for label, mask in (("ALL", np.ones(len(ps), bool)), ("NON_SURFACE", ~ps.surface.to_numpy()),
                        ("SURFACE", ps.surface.to_numpy())):
        x = ps[mask]
        if not len(x):
            continue
        tot = (x.pilot_zero + x.cont_zero).to_numpy()
        t = dict(starts=int(len(x)))
        t["exchangeability_pilot_given_totals"] = tail(hypergeom_sum(tot, 16, 4), int(x.pilot_zero.sum()))
        for nm, cnt, rep in (("pilot_vs_LUT", x.pilot_zero, 4), ("continuation_vs_LUT", x.cont_zero, 12),
                             ("combined_vs_LUT", x.pilot_zero + x.cont_zero, 16)):
            t[nm] = tail(poisson_binomial(np.repeat(x.p_zero_pool.to_numpy(), rep)), int(cnt.sum()))
        p = x.p_zero_pool.to_numpy()
        t["pilot_chi2_vs_LUT"] = float(((x.pilot_zero - 4 * p) ** 2 / (4 * p * (1 - p))).sum())
        t["continuation_chi2_vs_LUT"] = float(((x.cont_zero - 12 * p) ** 2 / (12 * p * (1 - p))).sum())
        t["chi2_df"] = int(len(x))
        if len(x) > 2:
            t["corr_pilot_continuation_zero_fraction"] = float(np.corrcoef(x.pilot_zero / 4, x.cont_zero / 12)[0, 1])
        tests[label] = t

    # ---- 5b. Magboltz table state (runtime 200 -> 400 eV rebuild) and a state-matched exchangeability test
    sp_state, ev_p = table_states(M / "microscopic.log")
    sc_state, ev_c = table_states(S / "microscopic.log")
    need(set(sp_state) == set(pil.id) and set(sc_state) == set(con.id), "log/status census")
    pil["table"] = pil.id.map(sp_state)
    con["table"] = con.id.map(sc_state)
    state = dict(pilot_events=ev_p, continuation_events=ev_c,
                 zero_fraction_by_state={f"{n}|{k}": dict(n=int(len(g)), zero=int(g.zero.sum()))
                                         for n, d in (("PILOT", pil), ("CONTINUATION", con)) for k, g in d.groupby("table")})
    ci = con[con.table == "INITIAL_200eV"]
    if (pil.table == "INITIAL_200eV").all() and len(ci):
        m_c = ci.groupby("start_id").size().reindex(ps.index, fill_value=0)
        z_c = ci.groupby("start_id").zero.sum().reindex(ps.index, fill_value=0)
        tot = (ps.pilot_zero + z_c).to_numpy()
        state["state_matched_exchangeability"] = dict(
            continuation_rows=int(len(ci)), starts_with_continuation=int((m_c > 0).sum()),
            **tail(hypergeom_sum(tot, (4 + m_c).to_numpy(), 4), int(ps.pilot_zero.sum())),
            note="pilot (all initial-table) vs continuation avalanches before any table rebuild, all 48 starts; "
                 "starts without initial-table continuation rows contribute a degenerate term")
        ns = ~ps.surface.to_numpy()
        state["state_matched_exchangeability_non_surface"] = tail(
            hypergeom_sum(tot[ns], (4 + m_c).to_numpy()[ns], 4), int(ps.pilot_zero.to_numpy()[ns].sum()))

    # ---- 6. positive charge
    qp = pil.loc[~pil.zero, "Q_fC"].to_numpy()
    qc = con.loc[~con.zero, "Q_fC"].to_numpy()
    pos = dict(pilot_mean_fC=float(qp.mean()), continuation_mean_fC=float(qc.mean()),
               pilot_rms_fC=float(qp.std()), continuation_rms_fC=float(qc.std()), ks=ks_two_sample(qp, qc))

    # ---- 7a. Heed cathode-surface census (direct Heed reference starts)
    heed = []
    for name, f in (("mixed_microscopic_panel_v1", R / "mixed_microscopic_panel_v1/heed_reference/primaries.csv"),
                    ("hadron_native_holdout", R / "muon_ionization_calibration_hadron_native_v1/heed/primaries.csv"),
                    ("muon_joint_holdout", R / "muon_ionization_calibration_joint_v1/heed/primaries.csv")):
        if not f.is_file():
            heed.append(dict(source=name, file=str(f), status="MISSING"))
            continue
        n = 0
        cnt = {1: 0, 10: 0, 100: 0}
        for ch in pd.read_csv(f, usecols=["v0_mm"], chunksize=a.heed_chunk):
            dist = HALF_GAP_MM - ch.v0_mm.abs().to_numpy()
            n += len(dist)
            for um in cnt:
                cnt[um] += int((dist <= um * 1e-3).sum())
        heed.append(dict(source=name, file=str(f), status="OK", electrons=n,
                         **{f"within_{um}um": v for um, v in cnt.items()},
                         **{f"fraction_within_{um}um": (v / n if n else None) for um, v in cnt.items()}))

    # ---- 7b. LUT2 zero fraction vs distance to the cathode (pool records, folded frame)
    lut = PL.LUT(lutdir, "cell")
    z = lut.z
    qrec = np.zeros(len(z["rec_n"]))
    idx = np.repeat(np.arange(len(qrec)), z["rec_n"].astype(int))
    np.add.at(qrec, idx, z["cl_N_fC"])
    dist = HALF_GAP_MM - np.abs(z["rec_v"])
    edges_um = [0, 1, 10, 100, 200, 400, 1000, 3000.0001]
    rows = []
    for lo, hi in zip(edges_um[:-1], edges_um[1:]):
        m = (dist * 1e3 >= lo) & (dist * 1e3 < hi)
        rows.append(dict(cathode_distance_um_lo=lo, cathode_distance_um_hi=hi, records=int(m.sum()),
                         zero_fraction=float((qrec[m] == 0).mean()) if m.any() else None,
                         mean_Q_fC=float(qrec[m].mean()) if m.any() else None))
    lut_surface = pd.DataFrame(rows)

    out.mkdir()
    ps.reset_index().to_csv(out / "per_start.csv", index=False)
    zero_runs.to_csv(out / "zero_runs.csv", index=False)
    pd.DataFrame(heed).to_csv(out / "heed_surface.csv", index=False)
    lut_surface.to_csv(out / "lut_surface.csv", index=False)
    summary = dict(status="READ_ONLY_AUDIT", configuration=cfg, seeds=sd, zero_classes=zc, tests=tests, table_state=state,
                   positive_charge=pos, heed_surface=heed, lut_surface=rows,
                   surface_definition_mm=SURFACE_MM,
                   scope="Existing outputs only. Exact tests assume independent avalanches given the start; "
                         "exchangeability conditions on per-start totals. Not a LUT2 validation.",
                   sha256={str(f): PL.sha256(f) for f in (M / "jobs.csv", S / "jobs.csv", M / "microscopic/status.csv",
                                                          S / "microscopic/status.csv", S / "combined/per_start.csv",
                                                          lutdir / "lut.npz", Path(__file__).resolve())})
    PL.jwrite(out / "summary.json", summary)
    print(json.dumps(PL.jsafe(dict(configuration={k: v for k, v in cfg.items() if k != "log_header"}, seeds=sd,
                                   zero_classes=zc, tests=tests, table_state=state, positive_charge=pos)), indent=1))
    print(pd.DataFrame(heed).to_string(index=False))
    print(lut_surface.to_string(index=False))
    print("REPORT", out / "summary.json")


if __name__ == "__main__":
    main()
