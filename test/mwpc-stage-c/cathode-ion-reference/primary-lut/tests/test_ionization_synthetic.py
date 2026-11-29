#!/usr/bin/env python3
"""SYNTHETIC test of ionization.py and of strict JSON output (made-up Heed-like records, NOT physics).

  python3 test_ionization_synthetic.py

Truth: lambda = 3.0/mm for beta*gamma < 12 and 3.6/mm above (a step 'relativistic rise'); cluster sizes 1 + K with a
heavy tail (K = 0 with 80 %, else 1 + Pareto); electron displacements ~ 0.02 mm Gaussian, with 5 % of clusters having a
2 mm 'delta-ray' displacement for their extra electrons; chords crossing the full 6 mm gap so that clusters near the
cathodes lose electrons to the |v| < 3 mm cut. Checks: fit recovers lambda per bin, K pmf, E[n^2]/E[n]; regeneration
reproduces cluster rate, size distribution, kept fraction; template fallbacks are counted; ionization_stats and the
historical comparison are finite; jsafe turns NaN/Infinity into null and json.dumps(allow_nan=False) succeeds.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import ionization as ION  # noqa: E402
import primary_lut as PL  # noqa: E402

FAIL = []


def check(ok, what):
    print(("PASS " if ok else "FAIL ") + what)
    if not ok:
        FAIL.append(what)


def sizes_draw(rng, n):
    k = np.where(rng.random(n) < 0.8, 0, 1 + np.floor(rng.pareto(1.6, n)).astype(int))
    return 1 + np.minimum(k, 2000)


def event(rng, bg, lam):
    p0, p1 = np.array([rng.uniform(-1, 1), -3.0, 0.0]), np.array([rng.uniform(-1, 1), 3.0, rng.uniform(-0.5, 0.5)])
    L = float(np.linalg.norm(p1 - p0))
    n = rng.poisson(lam * L)
    s = sizes_draw(rng, n)
    pts = p0 + rng.random(n)[:, None] * (p1 - p0)
    offs, cid, kept = [], [], []
    for j in range(n):
        o = rng.normal(0, 0.02, (s[j], 3))
        if rng.random() < 0.05 and s[j] > 1:
            o[1:] += rng.normal(0, 2.0, 3)
        x = pts[j] + o
        k = np.abs(x[:, 1]) < 3.0
        offs.append(o[k]); cid.append(np.full(k.sum(), j)); kept.append(int(k.sum()))
    off = np.concatenate(offs) if offs else np.zeros((0, 3))
    c = np.concatenate(cid) if cid else np.zeros(0, int)
    kept = np.array(kept, int)
    tpl = [off[c == j] for j in np.flatnonzero((kept == s) & (s > 0))]
    return {"L": L, "bg": bg, "n_clusters": n, "sizes": s, "kept": kept, "offsets": off, "offset_cluster": c, "templates": tpl,
            "p0": p0, "p1": p1}


def main():
    rng = np.random.default_rng(5)
    recs = [event(rng, bg, 3.0 if bg < 12 else 3.6) for bg in np.r_[rng.uniform(4, 11, 1500), rng.uniform(30, 150, 1500)]]
    model = ION.IonizationModel.fit(recs)
    lo, hi = model.lam_for(8.0), model.lam_for(80.0)
    check(abs(lo / 3.0 - 1) < 0.02 and abs(hi / 3.6 - 1) < 0.02, f"lambda per beta*gamma bin recovered ({lo:.3f}, {hi:.3f})")
    st = ION.ionization_stats(recs)
    s_all = np.concatenate([r["sizes"] for r in recs])
    check(abs(st["K_pmf_0"] - 0.8) < 0.01, f"K pmf(0) = {st['K_pmf_0']:.3f} (truth 0.8)")
    check(abs(st["electron_var_over_mean_compound_poisson"] / (np.mean(s_all ** 2) / np.mean(s_all)) - 1) < 1e-12,
          "E[n^2]/E[n] definition")
    check(abs(st["cluster_dispersion_var_over_mean"] - 1) < 0.1, f"cluster count Poisson dispersion {st['cluster_dispersion_var_over_mean']:.3f}")
    check(st["kept_fraction"] < 1 and st["clusters_with_no_kept_electron_fraction"] >= 0, f"gas-boundary losses present "
          f"(kept fraction {st['kept_fraction']:.4f})")
    # regenerate with the fitted model on the same chords and compare
    g = np.random.default_rng(9)
    ncl, L, so, sk, eo, ek, drop, sub = 0, 0.0, [], [], 0, 0, 0, 0
    for r in recs[1500:]:
        df, s = model.generate(r["p0"], r["p1"], r["bg"], g, "empirical")
        ncl += s["clusters"]; L += s["chord_mm"]; so.append(s["cluster_sizes_original"]); sk.append(s["cluster_sizes_kept"])
        eo += s["electrons_original"]; ek += s["electrons_kept"]; drop += s["electrons_dropped_outside_gas"]
        sub += s["template_subset"] + s["template_resampled_larger_than_any"]
        assert (np.abs(df.v0_mm) < 3.0).all() and len(df) == s["electrons_kept"]
    so = np.concatenate(so)
    check(abs(ncl / L / 3.6 - 1) < 0.02, f"regenerated cluster rate {ncl / L:.3f}/mm (truth 3.6)")
    check(abs(np.mean(so - 1 == 0) - 0.8) < 0.01, f"regenerated K pmf(0) {np.mean(so - 1 == 0):.3f}")
    true_kf = sum(r["kept"].sum() for r in recs[1500:]) / sum(r["sizes"].sum() for r in recs[1500:])
    check(abs(ek / eo - true_kf) < 0.02, f"kept fraction regenerated {ek / eo:.4f} vs truth {true_kf:.4f} (|v| < 3 mm cut)")
    check(sub >= 0 and drop == eo - ek, f"dropped electrons counted ({drop}); template fallbacks counted ({sub})")
    dfp, sp = model.generate(recs[0]["p0"], recs[0]["p1"], recs[0]["bg"], np.random.default_rng(1), "point")
    same = dfp.groupby("cluster")[["du0_mm", "v0_mm", "w0_mm"]].nunique().max().max() <= 1 if len(dfp) else True
    check(same, "point mode: all electrons of a cluster at one position")
    d = ION.displacement_stats(recs)
    check(d["frac_offset_gt_1mm"] is not None and 0 < d["frac_offset_gt_1mm"] < 0.2, f"displacement tail seen ({d['frac_offset_gt_1mm']:.4f} > 1 mm)")
    hist = json.loads((Path(__file__).resolve().parent.parent / "historical_heed_reference.json").read_text())
    b, e = ION.bootstrap(recs[:300], B=50)
    rows = ION.compare_to_historical(b, e, hist)
    check(len(rows) == 13 and all(np.isfinite(r["archive"]) for r in rows), "historical comparison rows finite")
    obj = {"a": float("nan"), "b": [np.float64("inf"), np.int64(3)], "c": {"d": np.array([1.0, np.nan])}, "e": np.bool_(True)}
    txt = json.dumps(PL.jsafe(obj), allow_nan=False)
    check(json.loads(txt) == {"a": None, "b": [None, 3], "c": {"d": [1.0, None]}, "e": True}, "strict JSON: NaN/Infinity -> null")
    print(("FAIL" if FAIL else "PASS") + f" ionization synthetic test ({len(FAIL)} failures)")
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
