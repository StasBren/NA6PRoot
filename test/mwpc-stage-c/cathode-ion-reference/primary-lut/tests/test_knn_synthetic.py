#!/usr/bin/env python3
"""kNN draw: exact k nearest records (vs brute force) at interior points, edges, corners, outside the records' box,
in sparse and dense regions and around an empty anode disc; k larger than the record count; the cell draw is unchanged
(same records and the same random numbers as before v2.2)."""
import importlib.util
import sys
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("pl", Path(__file__).resolve().parent.parent / "primary_lut.py")
pl = importlib.util.module_from_spec(spec); spec.loader.exec_module(pl)
FAIL = []


def check(ok, what):
    print(("PASS " if ok else "FAIL ") + what)
    if not ok:
        FAIL.append(what)


rng = np.random.default_rng(5)
for n, k in [(20000, 50), (3000, 100), (40, 60), (500, 1), (3, 3)]:
    x = np.r_[rng.random(n) * 1.5, rng.random(n // 10) * 0.05]          # a dense corner on top of a uniform field
    y = np.r_[rng.random(n) * 3.0, rng.random(n // 10) * 0.05]
    m = np.hypot(x, y) > 0.015                                           # no records inside the anode
    x, y = x[m], y[m]
    K = pl.KNN(x, y, k)
    q = np.r_[np.c_[rng.random(200) * 1.7 - 0.1, rng.random(200) * 3.2 - 0.1], [[0, 0], [1.5, 3], [0.005, 0.005], [-1, -1], [5, 5]]]
    bad = 0
    for qx, qy in q:
        ids, dk = K.query(qx, qy)
        d = np.hypot(x - qx, y - qy); ref = np.sort(d)[: min(k, len(x))]
        bad += not (len(ids) == len(ref) == len(set(ids.tolist())) and np.array_equal(np.sort(d[ids]), ref)
                    and abs(dk - ref[-1]) <= 1e-12 * (1 + ref[-1]) and np.all(np.diff(d[ids]) >= -1e-15))
    check(bad == 0, f"kNN exact vs brute force: {len(x)} records, k = {k}, {len(q)} queries ({bad} wrong)")


class FakeLUT(pl.LUT):
    def __init__(self, z, fold, draw="cell", k=None):
        self.meta, self.grid, self.z, self.ion, self.dir = {}, pl.Grid(fold, 0.1, 0.2), z, None, Path(".")
        self.draw_mode, self.k = draw, (k if draw == "knn" else None)
        self.knn = pl.KNN(z["rec_du"], z["rec_v"], k) if draw == "knn" else None
        self.kth_mm = []


g = pl.Grid(True, 0.1, 0.2)
du, v = rng.random(4000) * 1.5, rng.random(4000) * 3.0
cell = g.cell(du, v)
order = np.argsort(cell, kind="stable")
ps = np.r_[0, np.cumsum(np.bincount(cell, minlength=g.nu * g.nv))]
z = {"rec_du": du, "rec_v": v, "pool_start": ps, "pool_idx": order}
L = FakeLUT(z, True)
r1, r2 = np.random.default_rng(9), np.random.default_rng(9)
same = True
for qd, qv in np.c_[rng.random(300) * 3 - 1.5, rng.random(300) * 6 - 3]:
    a = L.draw_rec(qd, qv, r1)
    su, sv = (-1 if qd < 0 else 1), (-1 if qv < 0 else 1)
    c = int(g.cell(np.array([su * qd]), np.array([sv * qv]))[0])
    b = (int(order[ps[c] + r2.integers(ps[c + 1] - ps[c])]), su, sv)            # the pre-v2.2 draw, written out
    same &= a == b
check(same, "cell draw unchanged: same record, same signs and the same random-number use as before")
Lk = FakeLUT(z, True, "knn", 7)
ok = True
for qd, qv in np.c_[rng.random(200) * 3 - 1.5, rng.random(200) * 6 - 3]:
    rec, su, sv = Lk.draw_rec(qd, qv, rng)
    d = np.hypot(du - abs(qd), v - abs(qv))
    ok &= d[rec] <= np.sort(d)[6] and su == (-1 if qd < 0 else 1) and sv == (-1 if qv < 0 else 1)
check(ok, "kNN draw: the record is one of the 7 nearest to the FOLDED start; fold signs as the cell draw")
info = Lk.draw_info()
check(info["draw"] == "knn" and info["k"] == 7 and info["knn_queries"] == 200 and info["kth_distance_um"]["q50"] > 0, "draw_info")
import tempfile
import pandas as pd
with tempfile.TemporaryDirectory() as td:                 # large file: pandas reads it in chunks
    n = 300000
    rows = [("true", -1, f"muon_{i % 200:04d}", 1, 1, 2, 0.1, 0.1, 0.5, True, None) for i in range(n)] + \
           [("lut_real_heed", 0, f"muon_{i % 200:04d}", 1, 1, 2, 0.1, 0.1, 0.5, i % 3 == 0, i % 7 == 0) for i in range(n)]
    f = Path(td) / "pairs.csv.gz"
    pd.DataFrame(rows, columns=pl.PAIR_COLS).to_csv(f, index=False)
    P = pl.read_pairs(f)
    check(set(P.variant) == {"true", "lut_real_heed"} and (P.variant == "true").sum() == n
          and P[P.variant == "true"].same_record.isna().all() and P[P.variant != "true"].same_record.notna().all()
          and abs(P[P.variant != "true"].same_record.astype(float).mean() - 1 / 7) < 1e-3
          and abs(P[P.variant != "true"].same_wire.astype(float).mean() - 1 / 3) < 1e-3,
          "read_pairs: a large pairs.csv.gz keeps variant 'true' as text and same_wire / same_record as booleans")
print(("FAIL" if FAIL else "PASS") + f" kNN synthetic test ({len(FAIL)} failures)")
sys.exit(1 if FAIL else 0)
