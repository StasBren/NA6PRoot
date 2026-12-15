"""Synthetic tests of c33_s0_crossings.py (no Garfield, no kernel, no real data).

python3 -m pytest tests/test_c33_s0_crossings.py   or   python3 tests/test_c33_s0_crossings.py
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import c33_s0_crossings as M  # noqa: E402


class FakeLUT:
    """Smooth stand-in: depends on the strip phase D - 0.1 u and on v, like the real table."""
    def upper(self, pts, D):
        pts = np.asarray(pts, float); D = np.asarray(D, float)
        ph = D - 0.1 * pts[:, 0]
        return np.exp(-ph ** 2 / 6.0) * (pts[:, 1] + 3.0) / 6.0


def fake_source(root, rng):
    D = root / M.SOURCE
    (D / "micro/main_s00").mkdir(parents=True)
    el, res, cl, sel = [], [], [], []
    eid = 0
    for ci, (src, k0s) in enumerate((("hadron", [0, 0, 1]), ("muon", [-2, -1, 0, 1, 2]))):
        pid = f"crossing_{ci:08d}"
        sel.append(dict(source=src, panel_id=pid, pdg=2212 if src == "hadron" else 13, edep_eV=1000.0, station=1,
                        patch_shift_cm=0.03 * ci, u_in_mm=0.2, w_in_mm=1.3 + ci, base_U=10 + ci, base_V=-4,
                        stereo_tan=0.1, strip_pitch_mm=1.7))
        for pr, k0 in enumerate(k0s):
            el.append(dict(id=eid, source=src, panel_id=pid, primary=pr, k0=k0, du0_mm=0.1, v0_mm=1.0,
                           w0_mm=rng.uniform(-3, 3), t0_ns=rng.uniform(0, 80)))
            for dk in ([0] if pr % 2 else [0, 1]):
                n = int(rng.integers(5, 64))
                th = rng.uniform(-math.pi, math.pi, n); r = rng.uniform(0.02, 0.08, n)
                bw = rng.uniform(50, 150, n)
                for j in range(n):
                    res.append(dict(id=eid, dk=dk, u_mm=3 * dk + r[j] * math.cos(th[j]), v_mm=r[j] * math.sin(th[j]),
                                    w_mm=rng.normal(0, 0.05), t_ns=rng.uniform(0, 5), birth_weight=bw[j]))
                cl.append(dict(id=eid, dk=dk, dw_mm=0.0, delay_ns=2.5, N_fC=M.EFC * bw.sum(), r_eff_um=50.0, C1=0.0,
                               S1=0.0, C2=0.0, S2=0.0, A=0.0, r_min_um=20.0, t_rms_ns=1.0))
            eid += 1
    pd.DataFrame(el).to_csv(D / "electrons.csv", index=False)
    pd.DataFrame(sel).to_csv(D / "selection.csv", index=False)
    pd.DataFrame(res).to_csv(D / "micro/main_s00/reservoir.csv", index=False)
    pd.DataFrame(cl).to_csv(D / "micro/main_s00/clouds.csv", index=False)


def fake_paths(export, d, rng):
    """Straight ion paths to a cathode, written in the frozen transport layout."""
    export.mkdir()
    n = len(d["u"]); rows, verts, off = [], [], 0
    for i in range(n):
        k = int(rng.integers(20, 60))
        end_v = 3.0 if d["v"][i] >= 0 else -3.0
        t = np.linspace(0, rng.uniform(800, 3000), k)
        u = np.linspace(d["u"][i], d["u"][i] + rng.normal(0, 0.3), k)
        v = np.linspace(d["v"][i], end_v, k)
        verts.append(np.column_stack((t, u, v, np.zeros(k), np.zeros(k))))
        rows.append(dict(row=i, primary=i, first_vertex=off, vertices=k, weight=1.0)); off += k
    np.concatenate(verts).astype("<f8").tofile(export / "vertices.f64")
    pd.DataFrame(rows).to_csv(export / "ions.csv", index=False)
    (export / "complete.txt").write_text(f"rows={n}\nexact_ions={n}\nweight_sum={n}\nvertices={off}\n")


def brute_force(d, V, first, count, lut):
    nl = len(d["labU"]) + len(d["labV"])
    cum = np.zeros((2, M.NB + 1, nl))
    for i in range(len(d["u"])):
        p = np.asarray(V[first[i]:first[i] + count[i]])
        for sgn, Dj, cols in ((1.0, d["DU"][i], d["cU"][i]), (-1.0, d["DV"][i], d["cV"][i])):
            for s, (Dv, col) in enumerate(zip(Dj, cols)):
                phi0 = lut.upper([[sgn * p[0, 1], sgn * p[0, 2]]], [Dv])[0]
                for k, tb in enumerate((d["t_cloud"][i], d["t_raw"][i])):
                    for e, edge in enumerate(M.EDGES):
                        el = edge - tb
                        if el < 0:
                            continue
                        x, y = np.interp(el, p[:, 0], p[:, 1]), np.interp(el, p[:, 0], p[:, 2])
                        cum[k, e, col] += d["q"][i] * (lut.upper([[sgn * x, sgn * y]], [Dv])[0] - phi0)
    return cum


def test_pipeline():
    rng = np.random.default_rng(7)
    with tempfile.TemporaryDirectory() as tmp:
        R = Path(tmp)
        fake_source(R, rng)
        src = M.load_source(R)
        cs = M.crossings(src)
        assert len(cs) == 2 and sum(c["n_ions"] for c in cs) == len(src["res"])
        for c in cs:
            m = c["m_res"]
            # reservoir moments reproduce the cloud charge and the central33 window rule
            assert np.isclose(m.N_fC.sum(), M.EFC * c["ions"].birth_weight.sum(), rtol=1e-12)
            d = M.s0_inputs(c)
            for p, g in m.groupby("primary"):
                Ns = g.N_fC.sum()
                mu = math.floor((g.N_fC * g.D_U_mm).sum() / Ns / 1.7 + 0.5)
                rows = c["ions"].primary.to_numpy() == p
                assert set(np.unique(c["frame"]["base_U"] + mu + M.OFF)) <= set(d["labU"])
                # strip phase of the window centre strip: the ion's own D_U, minus 1.7 mm * m, minus 0.3 mm per wire
                io, fr = c["ions"][rows], c["frame"]
                DUion = io.w0_mm + io.w_mm + fr["w_in_mm"] - 10 * fr["stereo_tan"] * fr["patch_shift_cm"] - 1.7 * fr["base_U"]
                assert np.allclose(d["DU"][rows][:, M.HS], DUion - 1.7 * mu - 0.3 * (io.k0 + io.dk), atol=1e-9)
            # S0 accumulation equals a brute-force per-ion, per-strip, per-edge evaluation
            export = R / ("paths_" + c["tag"])
            fake_paths(export, d, rng)
            V, first, count = M.read_paths(export, d)
            cum, ph = M.s0_accumulate(d, V, first, count, FakeLUT())
            ref = brute_force(d, V, first, count, FakeLUT())
            assert cum is not None and np.allclose(cum, ref, rtol=1e-12, atol=1e-15), np.abs(cum - ref).max()
            # metrics: identical responses give zero differences and PASS
            cur = np.diff(cum, axis=1) / M.DT
            nU = len(d["labU"])
            resp = {k: dict(labU=d["labU"], labV=d["labV"], U=cur[j][:, :nU], V=cur[j][:, nU:])
                    for j, k in enumerate(("S0_cloud", "C33_res"))}
            z = M.compare(resp, "C33_res", "S0_cloud")
            if all(z[pl][str(T)]["charge_rel"] is not None for pl in "UV" for T in M.TIMES):
                assert M.gate(z) == ("PASS", []), M.gate(z)
                assert abs(z["100"]["dw_mm"]) < 1e-12 and abs(z["500"]["du_mm"]) < 1e-12
            # a candidate shifted by one strip moves the centroid by one strip and fails the gate
            sh = dict(resp["C33_res"]); sh["labU"] = d["labU"] + 1
            z2 = M.compare(dict(S0_cloud=resp["S0_cloud"], C33_res=sh), "C33_res", "S0_cloud")
            if z2["U"]["500"]["centroid_delta"] is not None:
                assert abs(z2["U"]["500"]["centroid_delta"] - 1.0) < 1e-9 and M.gate(z2)[0] == "FAIL"


def test_phase_domain_refuses():
    rng = np.random.default_rng(3)
    with tempfile.TemporaryDirectory() as tmp:
        R = Path(tmp); fake_source(R, rng)
        c = M.crossings(M.load_source(R))[0]
        d = M.s0_inputs(c); d["DU"] = d["DU"] + 20.0
        export = R / "p"; fake_paths(export, d, rng)
        V, first, count = M.read_paths(export, d)
        cum, ph = M.s0_accumulate(d, V, first, count, FakeLUT())
        assert cum is None and ph > 12


if __name__ == "__main__":
    test_pipeline(); test_phase_domain_refuses(); print("all tests passed")
