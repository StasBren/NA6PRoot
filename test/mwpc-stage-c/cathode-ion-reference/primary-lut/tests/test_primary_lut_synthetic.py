#!/usr/bin/env python3
"""SYNTHETIC test of primary_lut.py (made-up records, NOT physics).

  python3 test_primary_lut_synthetic.py WORKDIR        (WORKDIR must not exist)

A toy world with a known start -> cloud rule (cloud direction = direction of the start point seen from the wire,
von Mises width, exponential gain, delay growing with start distance, 3 % ion-less primaries, 1 % two-wire primaries).
Checks: (1) build bookkeeping and refusals, (2) ORACLE generation reproduces every true moments file (frame and
unfolding exact to 1e-9), (3) folding signs: a start on the left/bottom yields clouds pointing left/down, (4) held-out
generated vs true distributions agree, (5) --no-fold gives the same physics, (6) outputs are never overwritten.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TOOL = HERE.parent / "primary_lut.py"
sys.path.insert(0, str(HERE.parent))
import primary_lut as PL  # noqa: E402

FAIL = []


def check(ok, what):
    print(("PASS " if ok else "FAIL ") + what)
    if not ok:
        FAIL.append(what)


def run(*args, ok=True):
    r = subprocess.run([sys.executable, str(TOOL), *map(str, args)], capture_output=True, text=True)
    if ok and r.returncode != 0:
        print(r.stdout, r.stderr)
    return r


def vm_moments(phi, kappa, rng, n=200):
    th = rng.vonmises(phi, kappa, n)
    s = np.sign(np.sin(th))
    return np.mean(np.cos(th)), np.mean(np.sin(th)), np.mean(np.cos(2 * th)), np.mean(np.sin(2 * th)), np.mean(s)


def make_world(d, n_events=80, seed=3):
    rng = np.random.default_rng(seed)
    d.mkdir(parents=True)
    for e in range(n_events):
        eid = f"muon_{e:04d}"
        frame = {"patch_shift_cm": 16.2 + 0.3 * e, "u_in_mm": 160 + e, "w_in_mm": -330 + 2 * e, "base_U": 0, "base_V": 0,
                 "stereo_tan": 0.1, "strip_pitch_mm": 1.7}
        frame["base_U"] = int(round((0.1 * frame["w_in_mm"] - 0.1 * 0.1 * frame["u_in_mm"]) / 0.17))
        frame["base_V"] = int(round((0.1 * frame["w_in_mm"] + 0.1 * 0.1 * frame["u_in_mm"]) / 0.17))
        npr = rng.integers(20, 60)
        rows, mom = [], []
        for p in range(npr):
            k0 = rng.integers(-1, 2)
            du0, v0 = rng.uniform(-1.5, 1.5), rng.uniform(-3, 3)
            u0, w0, t0 = 3 * k0 + du0, rng.uniform(-2, 2), rng.uniform(0, 5)
            base = dict(primary=p, cluster=p // 3, k0=k0, u0_mm=u0, du0_mm=du0, v0_mm=v0, w0_mm=w0, t0_ns=t0)
            if rng.random() < 0.03:
                rows.append({**base, "n_clouds": 0, "cloud_rank": -1, "n_exact": 0, "collected": 0, "wire": 0, "dk": 0,
                             **{k: np.nan for k in ("dw_mm", "delay_ns", "t_ns", "r_eff_um", "D_U_mm", "D_V_mm", "C1", "S1",
                                                    "C2", "S2", "A", "min_clearance_um", "t_rms_ns", "t_raw_rms_ns")},
                             "N_fC": 0.0, "rows": 0})
                continue
            phi = np.arctan2(v0, du0)
            kappa = 17 * (1 + 0.2 * rng.standard_normal() ** 2)
            delay = 10 + 15 * np.hypot(du0, v0) + rng.normal(0, 2)
            two = rng.random() < 0.01
            clouds = [(0, rng.exponential(5.0))] + ([(1 if du0 > 0 else -1, rng.exponential(0.2))] if two else [])
            for rank, (dk, N) in enumerate(sorted(clouds, key=lambda c: -c[1])):
                C1, S1, C2, S2, A = vm_moments(phi, kappa, rng)
                dw = rng.normal(0, 0.03)
                w_cm = 0.1 * (w0 + dw)
                D_U = 10.0 * (w_cm + 0.1 * frame["w_in_mm"] - 0.1 * frame["patch_shift_cm"] - 0.17 * frame["base_U"])
                D_V = 10.0 * (w_cm + 0.1 * frame["w_in_mm"] + 0.1 * frame["patch_shift_cm"] - 0.17 * frame["base_V"])
                c = dict(wire=int(k0 + dk), dk=int(dk), dw_mm=dw, delay_ns=delay, t_ns=t0 + delay, N_fC=N, r_eff_um=17.5,
                         D_U_mm=D_U, D_V_mm=D_V, C1=C1, S1=S1, C2=C2, S2=S2, A=A, min_clearance_um=1.0, t_rms_ns=0.0,
                         t_raw_rms_ns=0.05, rows=256)
                rows.append({**base, "n_clouds": len(clouds), "cloud_rank": rank, "n_exact": 1000, "collected": 1000, **c})
                mom.append({"primary": p, **{k: c[k] for k in PL.MOM_COLS if k in c}, "base_U": frame["base_U"],
                            "base_V": frame["base_V"]})
        cols = ["primary", "cluster", "n_clouds", "cloud_rank", "k0", "u0_mm", "du0_mm", "v0_mm", "w0_mm", "t0_ns", "n_exact",
                "collected", "wire", "dk", "dw_mm", "delay_ns", "t_ns", "N_fC", "r_eff_um", "D_U_mm", "D_V_mm", "C1", "S1", "C2",
                "S2", "A", "min_clearance_um", "t_rms_ns", "t_raw_rms_ns", "rows"]
        pd.DataFrame(rows)[cols].to_csv(d / f"{eid}.primaries.csv", index=False)
        m = pd.DataFrame(mom)[PL.MOM_COLS].sort_values(["primary", "wire"])
        m.to_csv(d / f"{eid}.moments.csv", index=False)
        (d / f"{eid}.frame.json").write_text(json.dumps(frame))


def main():
    if len(sys.argv) != 2 or Path(sys.argv[1]).exists():
        sys.exit("usage: test_primary_lut_synthetic.py NEW_WORKDIR")
    W = Path(sys.argv[1])
    ex = W / "extract"
    make_world(ex)
    # (1) build
    r = run("build", ex, W / "lut")
    check(r.returncode == 0, "build runs")
    meta = json.loads((W / "lut" / "lut.json").read_text())
    hold = (W / "lut" / "holdout_events.txt").read_text().split()
    train = (W / "lut" / "train_events.txt").read_text().split()
    check(len(hold) + len(train) == 80 and not set(hold) & set(train) and len(hold) >= 8, f"train/holdout split disjoint ({len(train)}/{len(hold)})")
    check(meta["zero_ion_records"] > 0 and meta["multi_cloud_records"] > 0, "ion-less and two-wire records kept")
    check(meta["grid"]["n_du"] == 15 and meta["grid"]["n_v"] == 15, "folded grid 15 x 15 (0.1 x 0.2 mm, one quadrant)")
    check(run("build", ex, W / "lut", ok=False).returncode != 0, "existing LUT directory refused")
    # (2) oracle identity on every event
    r = run("generate", W / "lut", ex, W / "oracle", "--events", "all", "--oracle")
    check(r.returncode == 0, "oracle generation runs")
    worst = 0.0
    for eid in train + hold:
        t = pd.read_csv(ex / f"{eid}.moments.csv")
        g = pd.read_csv(W / "oracle" / f"{eid}.moments.csv")
        same_shape = list(t.columns) == list(g.columns) and len(t) == len(g)
        if not same_shape:
            worst = np.inf
            break
        worst = max(worst, float(np.max(np.abs(t.to_numpy(float) - g.to_numpy(float)))))
    check(worst < 1e-9, f"oracle reproduces all true moments files (max |diff| {worst:.2e})")
    # (3) folding signs through the LUT
    lut = PL.LUT(W / "lut")
    rng = np.random.default_rng(1)
    for du, v, what in ((-0.6, 1.0, "left start -> C1 < 0, S1 > 0"), (0.6, -1.0, "lower start -> C1 > 0, S1 < 0, A < 0"),
                        (-0.6, -1.0, "left-lower start -> C1 < 0, S1 < 0")):
        cs = [c for _ in range(300) for c in lut.draw(du, v, rng)[:1]]
        C1, S1, A = (np.mean([c[k] for c in cs]) for k in ("C1", "S1", "A"))
        ok = np.sign(C1) == np.sign(du) and np.sign(S1) == np.sign(v) and (v > 0 or A < 0)
        check(ok, f"folding: {what} (C1 {C1:+.2f}, S1 {S1:+.2f}, A {A:+.2f})")
    check(all(PL.apply_signs(PL.apply_signs({k: 0.3 for k in PL.CLOUD_FIELDS}, s1, s2), s1, s2)["S2"] == 0.3
              for s1 in (-1, 1) for s2 in (-1, 1)), "apply_signs is an involution")
    # refusals
    check(run("generate", W / "lut", ex, W / "g_train", "--events", "all", ok=False).returncode != 0,
          "random generation for training events refused without --allow-train")
    # (4) held-out comparison, 5 replicas
    r = run("generate", W / "lut", ex, W / "gen", "--replicas", "5", "--seed", "7")
    check(r.returncode == 0, "held-out generation with replicas")
    r = run("validate", W / "lut", ex, W / "gen", W / "report")
    check(r.returncode == 0, "validate runs")
    rep = pd.read_csv(W / "report" / "comparison.csv").set_index("quantity")
    for q, tol in (("N_fC", 0.15), ("charge_fC", 0.15), ("clouds", 0.05)):
        rel = abs(rep.loc[q, "mean_gen"] / rep.loc[q, "mean_true"] - 1)
        check(rel < tol, f"held-out mean {q}: generated/true - 1 = {rel:+.3f} (< {tol})")
    for q in ("S1", "A", "C1"):
        d = abs(rep.loc[q, "mean_gen"] - rep.loc[q, "mean_true"])
        check(d < 0.08, f"held-out mean {q} agrees ({rep.loc[q, 'mean_true']:+.3f} vs {rep.loc[q, 'mean_gen']:+.3f})")
    check(rep.loc["A", "ks"] < 2 * rep.loc["A", "ks_crit_95"], f"A distribution: KS {rep.loc['A', 'ks']:.3f}")
    # (5) unfolded LUT gives the same physics
    r = run("build", ex, W / "lut_nf", "--no-fold")
    check(r.returncode == 0 and json.loads((W / "lut_nf" / "lut.json").read_text())["grid"]["n_du"] == 30, "unfolded 30 x 30 grid builds")
    run("generate", W / "lut_nf", ex, W / "gen_nf", "--replicas", "5", "--seed", "7")
    run("validate", W / "lut_nf", ex, W / "gen_nf", W / "report_nf")
    rn = pd.read_csv(W / "report_nf" / "comparison.csv").set_index("quantity")
    check(abs(rn.loc["S1", "mean_gen"] - rep.loc["S1", "mean_gen"]) < 0.08, "folded and unfolded LUTs agree on mean S1")
    print(("FAIL" if FAIL else "PASS") + f" primary-LUT synthetic test ({len(FAIL)} failures), work dir {W}")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
