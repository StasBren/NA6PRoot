#!/usr/bin/env python3
"""Independent full-crossing microscopic avalanche versus frozen LUT2 (review INDEPENDENT_HADRON_DOWNSTREAM_REVIEW §4).
Criteria: FULL_CROSSING_LUT2_CRITERIA_20261205.md (hash recorded in plan.json before any microscopic output exists).

Starts: the existing direct-Heed replicate r000 of crossings from the hadron native holdout and the muon joint holdout
(independent of LUT2 training: LUT2 = historical J/psi-campaign muon archive + uniform synthetic extras). Selection uses
only native metadata (length class) and a fixed hash order; never any response.

  prepare  select crossings, write microscopic jobs (fresh seeds in (2e9, 4e9], disjoint by construction from every
           rule-based historical / LUT2 / pilot seed, which all lie in [1, 2e9]), compute the exact LUT2 per-electron
           predictive pools, 2000 Monte-Carlo crossing birth sums, 200 LUT2 draws per crossing through frozen central33
           K2A, and the null calibration (LUT2 pseudo-microscopic) of every gate. No microscopic avalanche is run.
  run      run the prepared shards with the historical-arithmetic control executable (mode 'both' = LUT2 generator
           conventions; side arm mode 'baseline' on 1000 paired electrons). Completed shards are skipped, an incomplete
           shard directory is refused (preserved for inspection), nothing is overwritten.
  report   microscopic vs LUT2 at electron, crossing-birth and crossing-UV-Q100 level, predeclared gates, strata.

  python3 full_crossing_lut2_validation.py prepare --central-bin OPT/k2a_batch_central33_100ns [--tag v1]
  python3 full_crossing_lut2_validation.py run [--tag v1] [--parallel 4] [--arm main|side|all]
  python3 full_crossing_lut2_validation.py report --central-bin OPT/k2a_batch_central33_100ns [--tag v1] [--rtag v1]
"""
import argparse
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "primary-lut"))
import primary_lut as PL  # noqa: E402
import fast10k_prepare as F  # noqa: E402

EFC = 1.602176634e-4
KID = "44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97"
CRITERIA = HERE / "FULL_CROSSING_LUT2_CRITERIA_20261205.md"
SALT = "full-crossing-lut2-20261205"
SURFACE_MM = 1e-3
WIRE_R_MM = 0.015
PCOLS = ["primary", "cluster", "k0", "du0_mm", "v0_mm", "w0_mm", "t0_ns"]
QCOLS = ["Q_U_ion_100ns_fC", "Q_V_ion_100ns_fC", "Q_UV_ion_100ns_fC"]
SOURCES = {  # name: (directory, Heed id prefix, quotas by length class)
    "hadron": ("muon_ionization_calibration_hadron_native_v1", "hadron_",
               {"ORDINARY_LENGTH": 40, "SHORT": 20, "LONG": 20}),
    "muon": ("muon_ionization_calibration_joint_v1", "joint_",
             {"ORDINARY_LENGTH": 28, "SHORT": 6, "LONG": 6}),
}
V_EDGES = [0.0, 1.0, 2.0, 2.6, 3.0 - SURFACE_MM]
DU_EDGES = [0.0, 0.5, 1.0, 1.5000001]
# ---- predeclared tolerances (copied verbatim into the criteria document)
TOL = dict(survival_abs=0.03, survival_min_n=500, mean_rel=0.05, offwire_abs=0.01, reff_rel=0.02, A_abs=0.05,
           birth_rel=0.05, uv_rel=0.05, zmean_abs=0.2, zvar_lo=0.8, zvar_hi=1.25, ks_alpha=0.01,
           null_power=0.95, joint_specificity=0.90, micro_fail_max=0.005, lut_draw_usable_min=190)


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def hrank(*parts):
    return int(hashlib.sha256("|".join(map(str, parts)).encode()).hexdigest()[:16], 16)


def new_seed(eid):
    return 2_000_000_001 + int(hashlib.sha256((SALT + "|" + eid).encode()).hexdigest()[:12], 16) % 2_000_000_000


def exe_domain(du0_mm, v0_mm):
    """Exactly the start check of phaseB_matched_start_arithmetic_control_v1.cxx (same double arithmetic):
    |u| <= .15 cm, |v| < .3 cm, outside the 15 um anode. A start failing it would abort the whole shard."""
    u, v = .1 * float(du0_mm), .1 * float(v0_mm)
    return math.isfinite(u) and math.isfinite(v) and abs(u) <= .15 and abs(v) < .3 and math.hypot(u, v) > .0015


def ks_uniform(x):
    x = np.sort(np.asarray(x, float))
    n = len(x)
    if n == 0:
        return dict(n=0, D=None, p=None)
    i = np.arange(1, n + 1)
    d = float(max((i / n - x).max(), (x - (i - 1) / n).max()))
    lam = (math.sqrt(n) + .12 + .11 / math.sqrt(n)) * d
    p = 2 * sum((-1) ** (j - 1) * math.exp(-2 * j * j * lam * lam) for j in range(1, 101)) if lam > 0 else 1.0
    return dict(n=n, D=d, p=float(min(max(p, 0.0), 1.0)))


def rank_pit(x, draws, u):
    """Randomized PIT of x against an exchangeable empirical predictive sample (uniform under H0)."""
    draws = np.asarray(draws, float)
    r = int((draws < x).sum())
    t = int((draws == x).sum())
    return (r + u * (t + 1)) / (len(draws) + 1)


def poisson_binomial_tail(counts_p, k):
    """counts_p: list of (n, p). Exact distribution of the sum of binomials; returns two-sided p and expectation."""
    d = np.array([1.0])
    for n, p in counts_p:
        n = int(n)
        if n == 0:
            continue
        if p <= 0 or p >= 1:
            b = np.zeros(n + 1)
            b[n if p >= 1 else 0] = 1.0
        else:
            j = np.arange(n + 1)
            lg = np.array([math.lgamma(n + 1) - math.lgamma(x + 1) - math.lgamma(n - x + 1) for x in j])
            b = np.exp(lg + j * math.log(p) + (n - j) * math.log1p(-p))
        d = np.convolve(d, b)
    c = np.cumsum(d)
    return dict(observed=int(k), expected=float(np.dot(np.arange(len(d)), d)),
                p_two_sided=float(min(1.0, 2 * min(c[k], 1 - (c[k - 1] if k > 0 else 0.0)))))


# ----------------------------------------------------------------------------------------------------- LUT2 pools
class Pools:
    """Per-cell LUT2 predictive arrays (the cell pool IS the LUT2 predictive for a start in that cell)."""

    def __init__(self, lut):
        z = lut.z
        nrec = len(z["rec_n"])
        idx = np.repeat(np.arange(nrec), z["rec_n"].astype(int))
        need(len(idx) == len(z["cl_N_fC"]), "LUT cloud census")
        q = z["cl_N_fC"].astype(float)

        def per_rec(v):
            a = np.zeros(nrec)
            np.add.at(a, idx, v)
            return a
        self.q = per_rec(q)
        self.q_off = per_rec(q * (z["cl_dk"] != 0))
        self.q_r = per_rec(q * z["cl_r_eff_um"])          # stored clouds are in the folded frame
        self.q_A = per_rec(q * z["cl_A"])
        self.q_C1 = per_rec(q * z["cl_C1"])
        self.q_d = per_rec(q * z["cl_delay_ns"])
        need(np.array_equal(self.q == 0, z["rec_n"] == 0), "zero-charge record ambiguity")
        self.ps, self.pi = z["pool_start"], z["pool_idx"]
        self.ncell = len(self.ps) - 1
        self.sorted_q = {}

    def recs(self, c):
        return self.pi[self.ps[c]:self.ps[c + 1]]

    def cell_stats(self, c):
        r = self.recs(c)
        q = self.q[r]
        return dict(pool_records=len(r), p_zero=float((q == 0).mean()), mean_q=float(q.mean()),
                    var_q=float(q.var()), e_off=float(self.q_off[r].mean()), e_r=float(self.q_r[r].mean()),
                    e_A=float(self.q_A[r].mean()), e_C1=float(self.q_C1[r].mean()), e_d=float(self.q_d[r].mean()))

    def sq(self, c):
        if c not in self.sorted_q:
            self.sorted_q[c] = np.sort(self.q[self.recs(c)])
        return self.sorted_q[c]

    def pit_many(self, cells, x, u):
        """Randomized PIT F(Q-) + U (F(Q) - F(Q-)) against each electron's exact cell pool."""
        cells, x, u = np.asarray(cells), np.asarray(x, float), np.asarray(u, float)
        out = np.empty(len(x))
        for c in np.unique(cells):
            m = cells == c
            s = self.sq(int(c))
            lo = np.searchsorted(s, x[m], side="left") / len(s)
            hi = np.searchsorted(s, x[m], side="right") / len(s)
            out[m] = lo + u[m] * (hi - lo)
        return out


def lut_paths(R):
    ld = R / "lut_20261130T190842Z"
    seal = json.loads((R / "fast10k_pilot100_v1/manifest.json").read_text())
    for key, n in (("lut_json_sha256", "lut.json"), ("lut_npz_sha256", "lut.npz")):
        need(PL.sha256(ld / n) == seal[key], "LUT hash mismatch " + n)
    kd = R / "k2a_central33_v2/kernel"
    ext = json.loads((kd.parent / "summary.json").read_text())
    need(ext["old_nodes_bitwise_equal"] is True, "kernel extension gate")
    for n in ("K.npy", "KPHI0.npy", "kernel.json"):
        need(PL.sha256(kd / n) == ext["sha256"][str(kd / n)], "kernel hash mismatch")
    return ld, kd


def run_k2a(central, kd, jobs_csv, out_csv, log):
    with open(log, "w") as f:
        subprocess.run([str(central), "--kernel", str(kd), "--kernel-id", KID, "--manifest", str(jobs_csv),
                        "--out", str(out_csv)], stdout=f, stderr=subprocess.STDOUT, check=True)
    return pd.read_csv(out_csv).set_index("id")


def k2a_row(x, n_primaries, n_clouds, birth):
    need(int(x.n_primaries) == n_primaries and int(x.n_clouds) == n_clouds
         and np.isclose(x.Q_avalanche_fC, birth, rtol=1e-9, atol=1e-8), "K2A birth census")
    usable = str(x.k2a_usable).lower() == "true"
    om = float(x.omitted_fC)
    need(om >= 0, "negative omission")
    if om:
        need(usable and om <= .001 and om / birth <= 1e-6, "omission policy")
    d = dict(k2a_status=x.k2a_status, usable=usable, omitted_fC=om)
    d.update({k: (float(x[k]) if usable else np.nan) for k in QCOLS})
    return d


def frame_of(z):
    f = {k: z[k] for k in ("patch_shift_cm", "u_in_mm", "w_in_mm", "base_U", "base_V", "stereo_tan", "strip_pitch_mm")}
    f["base_U"], f["base_V"] = int(f["base_U"]), int(f["base_V"])
    return f


# ------------------------------------------------------------------------------------------------------- gates
def strata_of(e):
    av, adu = e.v0_mm.abs(), e.du0_mm.abs()
    surf = (3.0 - av) <= SURFACE_MM
    vb = np.where(surf, len(V_EDGES) - 1, np.clip(np.searchsorted(V_EDGES, av, side="right") - 1, 0, len(V_EDGES) - 2))
    db = np.clip(np.searchsorted(DU_EDGES, adu, side="right") - 1, 0, len(DU_EDGES) - 2)
    return surf, vb, db


def electron_stats(e, Q, Qoff, Qr, QA, QC1, Qd, pit):
    """e: electron table (included electrons, with pool expectations); arrays: one realization per electron."""
    p0 = e.p_zero.to_numpy()
    zero = Q == 0
    out = {}
    groups = {"ALL": np.ones(len(e), bool), "NON_SURFACE": ~e.surface.to_numpy(), "SURFACE": e.surface.to_numpy()}
    for i in range(len(V_EDGES)):
        groups[f"VBIN_{i}"] = e.v_bin.to_numpy() == i
    for i in range(len(DU_EDGES) - 1):
        groups[f"DUBIN_{i}"] = e.du_bin.to_numpy() == i
    for s in ("hadron", "muon"):
        groups["SOURCE_" + s] = e.source.to_numpy() == s
    for g, m in groups.items():
        n = int(m.sum())
        if not n:
            continue
        eq = e.mean_q.to_numpy()[m].sum()
        epos = (1 - p0[m]).sum()
        x = dict(n=n, survival_micro=float(1 - zero[m].mean()), survival_lut=float(1 - p0[m].mean()),
                 delta_survival=float(p0[m].mean() - zero[m].mean()),
                 mean_ratio=float(Q[m].sum() / eq) if eq > 0 else None,
                 posmean_ratio=float((Q[m].sum() / max((~zero[m]).sum(), 1)) / (eq / epos)) if eq > 0 and epos > 0 else None,
                 pit_ks=ks_uniform(pit[m]))
        qs, es = Q[m].sum(), eq
        if qs > 0 and es > 0:
            x.update(offwire_micro=float(Qoff[m].sum() / qs), offwire_lut=float(e.e_off.to_numpy()[m].sum() / es),
                     reff_micro=float(Qr[m].sum() / qs), reff_lut=float(e.e_r.to_numpy()[m].sum() / es),
                     A_micro=float(QA[m].sum() / qs), A_lut=float(e.e_A.to_numpy()[m].sum() / es),
                     C1_micro=float(QC1[m].sum() / qs), C1_lut=float(e.e_C1.to_numpy()[m].sum() / es),
                     delay_micro=float(Qd[m].sum() / qs), delay_lut=float(e.e_d.to_numpy()[m].sum() / es))
        out[g] = x
    return out


def crossing_stats(B, E, V, pit):
    sd = np.sqrt(V)
    ok = sd > 0
    z = (B[ok] - E[ok]) / sd[ok]
    return dict(n=int(len(B)), n_z=int(ok.sum()), ratio=float(B.sum() / E.sum()) if E.sum() > 0 else None,
                z_mean=float(z.mean()) if len(z) else None, z_var=float(z.var(ddof=1)) if len(z) > 1 else None,
                pit_ks=ks_uniform(pit))


def gate_table(es, cb, cu):
    """Predeclared gates -> {name: bool or None}."""
    g = {}
    a = es["ALL"]
    g["E_survival_all"] = abs(a["delta_survival"]) <= TOL["survival_abs"]
    for k, v in es.items():
        if (k.startswith("VBIN_") or k.startswith("DUBIN_") or k.startswith("SOURCE_") or k == "SURFACE") \
                and v["n"] >= TOL["survival_min_n"]:
            g["E_survival_" + k] = abs(v["delta_survival"]) <= TOL["survival_abs"]
    g["E_mean_charge"] = a["mean_ratio"] is not None and abs(a["mean_ratio"] - 1) <= TOL["mean_rel"]
    g["E_posmean_charge"] = a["posmean_ratio"] is not None and abs(a["posmean_ratio"] - 1) <= TOL["mean_rel"]
    g["E_pit_ks"] = a["pit_ks"]["p"] is not None and a["pit_ks"]["p"] > TOL["ks_alpha"]
    if "offwire_micro" in a:
        g["E_offwire"] = abs(a["offwire_micro"] - a["offwire_lut"]) <= TOL["offwire_abs"]
        g["E_reff"] = abs(a["reff_micro"] / a["reff_lut"] - 1) <= TOL["reff_rel"]
        g["E_A"] = abs(a["A_micro"] - a["A_lut"]) <= TOL["A_abs"]
    for tag, c, rel in (("B", cb, TOL["birth_rel"]), ("U", cu, TOL["uv_rel"])):
        if c is None:
            continue
        g[f"{tag}_ratio"] = c["ratio"] is not None and abs(c["ratio"] - 1) <= rel
        g[f"{tag}_zmean"] = c["z_mean"] is not None and abs(c["z_mean"]) <= TOL["zmean_abs"]
        g[f"{tag}_zvar"] = c["z_var"] is not None and TOL["zvar_lo"] <= c["z_var"] <= TOL["zvar_hi"]
        g[f"{tag}_pit_ks"] = c["pit_ks"]["p"] is not None and c["pit_ks"]["p"] > TOL["ks_alpha"]
    return g


# ------------------------------------------------------------------------------------------------------ prepare
def load_source(R, name):
    d, prefix, quota = SOURCES[name]
    ref = R / d
    plan = json.loads((ref / "plan.json").read_text())
    need(PL.sha256(ref / "panel.csv") == plan["panel_sha256"], name + " panel hash")
    run = json.loads((ref / "heed/run.json").read_text())
    for f in ("primaries.csv", "status.csv"):
        need(PL.sha256(ref / "heed" / f) == run["sha256"][f], name + " Heed output changed: " + f)
    panel = pd.read_csv(ref / "panel.csv", float_precision="round_trip")
    st = pd.read_csv(ref / "heed/status.csv").set_index("id")
    return ref, prefix, quota, plan, run, panel, st


def cmd_prepare(a, R, out):
    t0 = time.perf_counter()
    need(CRITERIA.is_file(), "criteria document missing: " + str(CRITERIA))
    need(a.central_bin.is_file(), "missing central33 executable")
    micro = (a.micro_bin or R / "mixed_heed_build_v1/mwpc_matched_start_arithmetic_control_v1").resolve()
    need(micro.is_file(), "missing microscopic executable " + str(micro))
    ld, kd = lut_paths(R)
    lut = PL.LUT(ld, "cell")
    pools = Pools(lut)
    sel, elec, crossings = [], [], {}
    binary = None
    for name in SOURCES:
        ref, prefix, quota, plan, run, panel, st = load_source(R, name)
        binary = binary or run["binary_sha256"]
        need(run["binary_sha256"] == binary, "Heed reference binaries differ between sources")
        panel = panel.assign(rank=[hrank(SALT, "select", name, p) for p in panel.panel_id])
        for cls, k in quota.items():
            g = panel[panel.length_class == cls].sort_values("rank")
            need(len(g) >= k, f"{name} {cls}: only {len(g)} crossings for quota {k}")
            for z in g.head(k).itertuples(index=False):
                hid = f"{prefix}{z.panel_id}_r000"
                need(hid in st.index and st.loc[hid, "status"] == "HEED_COMPLETE", "Heed status " + hid)
                sel.append(dict(source=name, panel_id=z.panel_id, heed_id=hid, pdg=int(z.pdg), bg=float(z.bg),
                                length_class=cls, path_mm=float(z.path_mm), station=int(z.station),
                                edep_eV=float(z.edep_eV), kept_electrons=int(st.loc[hid, "kept_electrons"]),
                                **frame_of(z._asdict())))
        ids = {s["heed_id"] for s in sel if s["source"] == name}
        prim = pd.concat([c[c.id.isin(ids)] for c in pd.read_csv(ref / "heed/primaries.csv", chunksize=1_000_000,
                                                                  float_precision="round_trip")])
        need(not prim.duplicated(["id", "primary"]).any(), "duplicate Heed primaries")
        for s in sel:
            if s["source"] != name:
                continue
            P = prim[prim.id == s["heed_id"]].sort_values("primary")
            need(len(P) == s["kept_electrons"], "retained electron census " + s["heed_id"])
            crossings[(name, s["panel_id"])] = P[PCOLS].reset_index(drop=True)
            for p in P.itertuples(index=False):
                eid = f"{name}_{s['panel_id']}_p{int(p.primary):05d}"
                dom = exe_domain(p.du0_mm, p.v0_mm)
                su, sv = PL.fold_signs(np.array([p.du0_mm]), np.array([p.v0_mm]), lut.grid.fold)
                cell = int(lut.grid.cell(su * np.array([p.du0_mm]), sv * np.array([p.v0_mm]))[0])
                elec.append(dict(id=eid, source=name, panel_id=s["panel_id"], primary=int(p.primary), k0=int(p.k0),
                                 du0_mm=p.du0_mm, v0_mm=p.v0_mm, w0_mm=p.w0_mm, t0_ns=p.t0_ns, su=int(su[0]),
                                 sv=int(sv[0]), cell=cell, included=bool(dom), seed=new_seed(eid),
                                 length_class=s["length_class"], **pools.cell_stats(cell)))
    sel = pd.DataFrame(sel)
    need(sel.panel_id.is_unique, "a crossing selected from both sources")
    e = pd.DataFrame(elec)
    need(e.id.is_unique and e.seed.is_unique, "electron id/seed uniqueness")
    need(((e.seed > 2_000_000_000) & (e.seed <= 4_000_000_000)).all(), "seed range")
    surf, vb, db = strata_of(e)
    e["surface"], e["v_bin"], e["du_bin"] = surf, vb, db
    e["order"] = [hrank(SALT, "order", i) for i in e.id]
    inc = e[e.included].sort_values("order")
    side_ids = set(inc.id.head(a.side_arm))
    e["side_arm"] = e.id.isin(side_ids)

    out.mkdir()
    (out / "jobs").mkdir()
    shards = {}
    for arm, rows, ns in (("main", inc, a.shards), ("side", inc[inc.id.isin(side_ids)], max(1, a.shards // 8))):
        parts = np.array_split(np.arange(len(rows)), ns)
        for i, ix in enumerate(parts):
            f = out / "jobs" / f"{arm}_s{i:02d}.csv"
            rows.iloc[ix][["id", "du0_mm", "v0_mm", "seed"]].to_csv(f, index=False, float_format="%.17g")
            shards[f"{arm}_s{i:02d}"] = dict(arm=arm, jobs=len(ix), file=str(f), mode="both" if arm == "main" else "baseline")
    sel.to_csv(out / "selection.csv", index=False, float_format="%.17g")
    e.to_csv(out / "electrons.csv", index=False, float_format="%.17g")

    # ---- LUT2 arm: crossing birth Monte Carlo and 200 draws through central33
    (out / "lut").mkdir()
    (out / "lut/moments").mkdir()
    mc, jobs, draws = {}, [], []
    E = e[e.included].copy()
    by = {k: g for k, g in E.groupby(["source", "panel_id"])}
    for s in sel.itertuples(index=False):
        key = (s.source, s.panel_id)
        g = by.get(key, E.iloc[:0])
        rng = PL.rng_for(SALT, "birth-mc", *key)
        tot = np.zeros(a.mc)
        for c, gg in g.groupby("cell"):
            r = pools.recs(c)
            tot += pools.q[r[rng.integers(len(r), size=(a.mc, len(gg)))]].sum(axis=1)
        mc["|".join(key)] = tot
        P = crossings[key]
        P = P[P.primary.isin(g.primary)]
        fr = frame_of(s._asdict())
        for d in range(a.lut_draws):
            rng = PL.rng_for(SALT, "lut-draw", s.source, s.panel_id, d)
            m = PL.moments_rows(P, fr, lambda x: lut.draw(x.du0_mm, x.v0_mm, rng))
            tag = f"{s.source}_{s.panel_id}_d{d:03d}"
            row = dict(id=tag, source=s.source, panel_id=s.panel_id, draw=d, n_primaries=len(P), n_clouds=len(m),
                       birth_fC=float(m.N_fC.sum()) if len(m) else 0.0)
            if len(m):
                mp = out / "lut/moments" / (tag + ".csv")
                PL.write_moments(m, mp)
                jobs.append(dict(zip(F.COLS, (tag, str(mp), s.edep_eV, len(P), "LUT2", s.station))))
            else:
                row.update(k2a_status="NO_CLOUDS", usable=True, omitted_fC=0.0, **{k: 0.0 for k in QCOLS})
            draws.append(row)
    np.savez_compressed(out / "lut/birth_mc.npz", **mc)
    pd.DataFrame(jobs, columns=F.COLS).to_csv(out / "lut/jobs.csv", index=False)
    batch = run_k2a(a.central_bin.resolve(), kd, out / "lut/jobs.csv", out / "lut/batch.csv", out / "lut/batch.log")
    need(set(batch.index) == {j["id"] for j in jobs}, "LUT K2A census")
    for row in draws:
        if row["id"] in batch.index:
            row.update(k2a_row(batch.loc[row["id"]], row["n_primaries"], row["n_clouds"], row["birth_fC"]))
    draws = pd.DataFrame(draws)
    draws.to_csv(out / "lut/draws.csv", index=False, float_format="%.17g")

    # ---- null calibration: LUT2 pseudo-microscopic (electron and birth level), leave-one-out draws (UV level)
    null = null_calibration(e[e.included].reset_index(drop=True), sel, pools, mc, draws, a.null_reps)
    PL.jwrite(out / "null_calibration.json", null)

    plan = dict(status="PREPARED_NO_MICROSCOPIC_OUTPUT", tolerances=TOL, salt=SALT,
                crossings=len(sel), crossings_by_source=sel.source.value_counts().to_dict(),
                crossings_by_length=sel.groupby(["source", "length_class"]).size().rename("n").reset_index().to_dict("records"),
                electrons=len(e), included=int(e.included.sum()), excluded_domain=int((~e.included).sum()),
                surface_electrons=int(e.surface.sum()), side_arm=len(side_ids), shards=shards,
                lut_draws=a.lut_draws, birth_mc=a.mc, null_reps=a.null_reps,
                lut_draw_census=draws.k2a_status.value_counts().to_dict(),
                estimated_cpu_hours_at_1p5s=round(1.5 * (int(e.included.sum()) + len(side_ids)) / 3600, 2),
                heed_reference_binary_sha256=binary, micro_bin=str(micro), micro_bin_sha256=PL.sha256(micro),
                central_bin=str(a.central_bin.resolve()), central_bin_sha256=PL.sha256(a.central_bin),
                criteria=str(CRITERIA), criteria_sha256=PL.sha256(CRITERIA), script_sha256=PL.sha256(Path(__file__)),
                prepare_seconds=time.perf_counter() - t0,
                sha256={str(f): PL.sha256(f) for f in [out / "selection.csv", out / "electrons.csv", out / "lut/draws.csv",
                                                       out / "lut/birth_mc.npz", out / "null_calibration.json",
                                                       ld / "lut.json", ld / "lut.npz"] + [Path(v["file"]) for v in shards.values()]},
                scope="Microscopic reference uses the LUT2 generator conventions (0.1 eV isotropic thermalized start at "
                      "w=t=0, Penning .57, historical geometry arithmetic): it tests LUT2 tabulation, cell pooling, folding "
                      "and reservoir moments against fresh independent avalanches at true Heed start positions; it does not "
                      "test the thermalization convention, space charge, or Heed itself.")
    PL.jwrite(out / "plan.json", plan)
    print(json.dumps(PL.jsafe({k: v for k, v in plan.items() if k not in ("sha256", "shards")}), indent=1))
    print("NULL CALIBRATION", json.dumps(PL.jsafe(null["summary"]), indent=1))


def null_calibration(E, sel, pools, mc, draws, B):
    rng = PL.rng_for(SALT, "null")
    N = len(E)
    idx = np.zeros((B, N), int)
    for c, rows in E.groupby("cell").groups.items():
        r = pools.recs(c)
        idx[:, list(rows)] = r[rng.integers(len(r), size=(B, len(rows)))]
    U = rng.random((B, N))
    key = (E.source + "|" + E.panel_id).to_numpy()
    keys = [f"{s.source}|{s.panel_id}" for s in sel.itertuples(index=False)]
    Ec = E.groupby(key).mean_q.sum().reindex(keys, fill_value=0.0).to_numpy()
    Vc = E.groupby(key).var_q.sum().reindex(keys, fill_value=0.0).to_numpy()
    pos = pd.Series(np.arange(len(keys)), index=keys)[key].to_numpy()
    uv = uv_table(draws, sel)
    passes = []
    for b in range(B):
        Q = pools.q[idx[b]]
        pit = pools.pit_many(E.cell.to_numpy(), Q, U[b])
        es = electron_stats(E, Q, pools.q_off[idx[b]], pools.q_r[idx[b]], pools.q_A[idx[b]], pools.q_C1[idx[b]],
                            pools.q_d[idx[b]], pit)
        Bc = np.bincount(pos, weights=Q, minlength=len(keys))
        ub = np.random.default_rng(hrank(SALT, "null-birth-u", b)).random(len(keys))
        pitc = np.array([rank_pit(x, mc[k], u) for x, k, u in zip(Bc, keys, ub)])
        cb = crossing_stats(Bc, Ec, Vc, pitc)
        cu = uv_loo(uv, b % uv.shape[1], hrank(SALT, "null-uv-u", b)) if uv.shape[1] else None
        passes.append(gate_table(es, cb, cu))
    names = sorted({k for p in passes for k in p})
    rate = {k: float(np.mean([p.get(k, False) for p in passes])) for k in names}
    powered = [k for k in names if rate[k] >= TOL["null_power"]]
    joint = float(np.mean([all(p.get(k, False) for k in powered) for p in passes]))
    return dict(replicates=B, pass_rate=rate, powered_gates=powered,
                underpowered_gates=[k for k in names if k not in powered], joint_pass_rate_powered=joint,
                summary=dict(powered=len(powered), underpowered=[k for k in names if k not in powered],
                             joint_pass_rate_powered=joint, min_powered_rate=min(rate[k] for k in powered) if powered else None),
                note="Electron and birth gates: pseudo-microscopic = independent LUT2 pool draws of the same electrons. "
                     "UV gates: leave-one-out LUT2 draw (not paired with the electron pseudo-draw). A gate with null "
                     "pass rate < null_power is UNDERPOWERED and reported, not used for the verdict.")


def uv_table(draws, sel):
    keys = [f"{s.source}|{s.panel_id}" for s in sel.itertuples(index=False)]
    d = draws.assign(key=draws.source + "|" + draws.panel_id)
    d = d[d.usable == True]  # noqa: E712
    return d.pivot(index="key", columns="draw", values="Q_UV_ion_100ns_fC").reindex(keys)


def uv_loo(uv, j, useed):
    """Pseudo-microscopic = draw j; predictive = remaining usable draws."""
    u = np.random.default_rng(useed).random(len(uv))
    x, mean, var, pit = [], [], [], []
    for i, (k, row) in enumerate(uv.iterrows()):
        v = row.to_numpy(float)
        if not np.isfinite(v[j]):
            continue
        rest = np.delete(v, j)
        rest = rest[np.isfinite(rest)]
        if len(rest) < TOL["lut_draw_usable_min"] - 1:
            continue
        x.append(v[j]); mean.append(rest.mean()); var.append(rest.var(ddof=1)); pit.append(rank_pit(v[j], rest, u[i]))
    return crossing_stats(np.array(x), np.array(mean), np.array(var), np.array(pit))


# ------------------------------------------------------------------------------------------------------------ run
def cmd_run(a, R, out):
    plan = json.loads((out / "plan.json").read_text())
    for f, h in plan["sha256"].items():
        need(PL.sha256(f) == h, "prepared file changed: " + f)
    micro = Path(plan["micro_bin"])
    need(PL.sha256(micro) == plan["micro_bin_sha256"], "microscopic executable changed since prepare")
    (out / "micro").mkdir(exist_ok=True)
    todo = []
    for name, s in sorted(plan["shards"].items()):
        if a.arm != "all" and s["arm"] != a.arm:
            continue
        d = out / "micro" / name
        if (d / "summary.txt").is_file():
            continue
        need(not d.exists(), f"incomplete shard directory {d}: preserved; inspect {d}.log, then move it aside")
        todo.append((name, s))
    print(f"shards to run: {len(todo)}, parallel {a.parallel}")
    running = []
    while todo or running:
        while todo and len(running) < a.parallel:
            name, s = todo.pop(0)
            log = open(out / "micro" / (name + ".log"), "w")
            p = subprocess.Popen([str(micro), s["file"], str(out / "micro" / name), s["mode"]], stdout=log,
                                 stderr=subprocess.STDOUT)
            running.append((name, p, log, time.time()))
            print("started", name, s["jobs"], "jobs", s["mode"], flush=True)
        time.sleep(5)
        for x in list(running):
            if x[1].poll() is not None:
                x[2].close()
                running.remove(x)
                print("finished", x[0], "exit", x[1].returncode, f"{time.time() - x[3]:.0f}s", flush=True)
                need(x[1].returncode == 0, f"shard {x[0]} failed; see {out / 'micro' / (x[0] + '.log')}")
    print("RUN COMPLETE", out / "micro")


# --------------------------------------------------------------------------------------------------------- report
def read_micro(out, plan, arm):
    st, cl = [], []
    for name, s in sorted(plan["shards"].items()):
        if s["arm"] != arm:
            continue
        d = out / "micro" / name
        need((d / "summary.txt").is_file(), "shard not complete: " + name)
        st.append(pd.read_csv(d / "status.csv"))
        cl.append(pd.read_csv(d / "clouds.csv", float_precision="round_trip"))
    return pd.concat(st, ignore_index=True), pd.concat(cl, ignore_index=True)


def micro_table(e, st, cl):
    st = st.set_index("id")
    need(st.index.is_unique and set(st.index) == set(e.id), "microscopic job census")
    cl = cl.merge(e[["id", "su", "sv"]], on="id", validate="many_to_one")
    q = cl.N_fC
    agg = pd.DataFrame(dict(id=cl.id, Q=q, Qoff=q * (cl.dk != 0), Qr=q * cl.r_eff_um, QA=q * cl.A * cl.sv,
                            QC1=q * cl.C1 * cl.su, Qd=q * cl.delay_ns)).groupby("id").sum()
    t = e.set_index("id").join(st[["ok", "ne", "callback_births", "n_clouds", "compute_ms"]]).join(agg).fillna(
        {k: 0.0 for k in ("Q", "Qoff", "Qr", "QA", "QC1", "Qd")})
    need(np.allclose(t.Q, t.callback_births * EFC, rtol=1e-9, atol=1e-12), "cloud charge vs callback births")
    return t.reset_index()


def table_states(log):
    """Magboltz table state per avalanche from the executable log (tables start at 200 eV and are rebuilt inside the
    running process when an electron exceeds the range; later avalanches of that shard use the rebuilt table)."""
    state, states = "INITIAL_200eV", {}
    for line in Path(log).read_text().splitlines():
        if line.startswith("sample "):
            states[line.split()[2]] = state
        elif "Increasing energy range to" in line:
            state = "REBUILT_" + line.split("to")[-1].strip().rstrip(".").replace(" ", "")
    return states


def micro_clouds_source(cl):
    """Microscopic full-callback clouds -> LUT2 cloud schema; T1: every cloud of a primary at its charge-weighted mean."""
    out = {}
    for i, g in cl.groupby("id"):
        t1 = float((g.N_fC * g.delay_ns).sum() / g.N_fC.sum())
        out[i] = [dict(dk=int(c.dk), dw_mm=c.dw_mm, delay_ns=t1, N_fC=c.N_fC, r_eff_um=c.r_eff_um, C1=c.C1, S1=c.S1,
                       C2=c.C2, S2=c.S2, A=c.A, min_clearance_um=c.r_min_um - 1e3 * WIRE_R_MM, t_rms_ns=0.0,
                       t_raw_rms_ns=c.t_rms_ns, rows=int(min(64, round(c.N_fC / EFC))))
                  for c in g.itertuples(index=False)]
    return out


def cmd_report(a, R, out):
    plan = json.loads((out / "plan.json").read_text())
    for f, h in plan["sha256"].items():
        need(PL.sha256(f) == h, "prepared file changed: " + f)
    need(PL.sha256(Path(plan["criteria"])) == plan["criteria_sha256"], "criteria document changed after prepare")
    need(PL.sha256(Path(plan["micro_bin"])) == plan["micro_bin_sha256"], "microscopic executable changed")
    need(PL.sha256(a.central_bin) == plan["central_bin_sha256"], "central33 executable differs from prepare")
    dest = out / ("report_" + a.rtag)
    need(not dest.exists(), "refusing overwrite: " + str(dest))
    ld, kd = lut_paths(R)
    lut = PL.LUT(ld, "cell")
    pools = Pools(lut)
    sel = pd.read_csv(out / "selection.csv", float_precision="round_trip")
    e = pd.read_csv(out / "electrons.csv", float_precision="round_trip")
    inc = e[e.included].reset_index(drop=True)
    null = json.loads((out / "null_calibration.json").read_text())
    st, cl = read_micro(out, plan, "main")
    t = micro_table(inc, st, cl)
    failed = t[t.ok != 1]
    need(len(failed) <= TOL["micro_fail_max"] * len(t), f"{len(failed)} failed avalanches exceed the predeclared limit")
    t = t[t.ok == 1].reset_index(drop=True)
    states = {}
    for name, s in plan["shards"].items():
        if s["arm"] == "main":
            states.update(table_states(out / "micro" / (name + ".log")))
    t["table"] = t.id.map(states).fillna("UNKNOWN")
    table = {k: dict(n=int(len(g)), survival_micro=float((g.Q > 0).mean()), survival_lut=float(1 - g.p_zero.mean()),
                     mean_ratio=float(g.Q.sum() / g.mean_q.sum()) if g.mean_q.sum() > 0 else None)
             for k, g in t.groupby("table")}
    rng = PL.rng_for(SALT, "report-pit")
    u = rng.random(len(t))
    pit = pools.pit_many(t.cell.to_numpy(), t.Q.to_numpy(), u)
    es = electron_stats(t, t.Q.to_numpy(), t.Qoff.to_numpy(), t.Qr.to_numpy(), t.QA.to_numpy(), t.QC1.to_numpy(),
                        t.Qd.to_numpy(), pit)
    zero_tests = {}
    for g, m in (("ALL", np.ones(len(t), bool)), ("NON_SURFACE", ~t.surface.to_numpy()), ("SURFACE", t.surface.to_numpy())):
        x = t[m]
        if len(x):
            cp = x.groupby("cell").agg(n=("id", "size"), p=("p_zero", "first"))
            zero_tests[g] = poisson_binomial_tail(list(zip(cp.n, cp.p)), int((x.Q == 0).sum()))

    # ---- crossing birth
    mc = dict(np.load(out / "lut/birth_mc.npz"))
    keys = [f"{s.source}|{s.panel_id}" for s in sel.itertuples(index=False)]
    tk = (t.source + "|" + t.panel_id)
    Bc = t.groupby(tk).Q.sum().reindex(keys, fill_value=0.0).to_numpy()
    Ec = t.groupby(tk).mean_q.sum().reindex(keys, fill_value=0.0).to_numpy()
    Vc = t.groupby(tk).var_q.sum().reindex(keys, fill_value=0.0).to_numpy()
    ub = PL.rng_for(SALT, "report-birth-u").random(len(keys))
    pitc = np.array([rank_pit(x, mc[k], uu) for x, k, uu in zip(Bc, keys, ub)])
    cb = crossing_stats(Bc, Ec, Vc, pitc)

    # ---- crossing UV through central33 with microscopic moments
    dest.mkdir()
    (dest / "moments").mkdir()
    src = micro_clouds_source(cl[cl.id.isin(t.id)])
    jobs, rows = [], []
    for s in sel.itertuples(index=False):
        g = t[(t.source == s.source) & (t.panel_id == s.panel_id)]
        P = g.rename(columns={})[["primary", "k0", "du0_mm", "v0_mm", "w0_mm", "t0_ns"]].assign(cluster=-1)
        idmap = dict(zip(g.primary, g.id))
        m = PL.moments_rows(P, frame_of(s._asdict()), lambda x: src.get(idmap[int(x.primary)], []))
        tag = f"{s.source}_{s.panel_id}_micro"
        row = dict(id=tag, key=f"{s.source}|{s.panel_id}", n_primaries=len(P), n_clouds=len(m),
                   birth_fC=float(m.N_fC.sum()) if len(m) else 0.0)
        if len(m):
            mp = dest / "moments" / (tag + ".csv")
            PL.write_moments(m, mp)
            jobs.append(dict(zip(F.COLS, (tag, str(mp), s.edep_eV, len(P), "MICRO", s.station))))
        else:
            row.update(k2a_status="NO_CLOUDS", usable=True, omitted_fC=0.0, **{k: 0.0 for k in QCOLS})
        rows.append(row)
    pd.DataFrame(jobs, columns=F.COLS).to_csv(dest / "jobs.csv", index=False)
    batch = run_k2a(a.central_bin.resolve(), kd, dest / "jobs.csv", dest / "batch.csv", dest / "batch.log")
    for row in rows:
        if row["id"] in batch.index:
            row.update(k2a_row(batch.loc[row["id"]], row["n_primaries"], row["n_clouds"], row["birth_fC"]))
    mic = pd.DataFrame(rows).set_index("key")
    need(np.allclose(mic.birth_fC.reindex(keys).to_numpy(), Bc, rtol=1e-9, atol=1e-9), "micro birth census")
    draws = pd.read_csv(out / "lut/draws.csv", float_precision="round_trip")
    uv = uv_table(draws, sel)
    uu = PL.rng_for(SALT, "report-uv-u").random(len(keys))
    x, mean, var, pitu, cross = [], [], [], [], []
    for i, k in enumerate(keys):
        v = uv.loc[k].to_numpy(float)
        v = v[np.isfinite(v)]
        ok = bool(mic.loc[k, "usable"]) and len(v) >= TOL["lut_draw_usable_min"]
        xm = float(mic.loc[k, "Q_UV_ion_100ns_fC"]) if bool(mic.loc[k, "usable"]) else np.nan
        cross.append(dict(key=k, micro_birth_fC=Bc[i], lut_birth_mean_fC=Ec[i], lut_birth_sd_fC=math.sqrt(Vc[i]),
                          birth_pit=pitc[i], micro_UV_fC=xm, lut_UV_mean_fC=v.mean() if len(v) else np.nan,
                          lut_UV_sd_fC=v.std(ddof=1) if len(v) > 1 else np.nan, lut_usable_draws=len(v),
                          micro_k2a_status=mic.loc[k, "k2a_status"], uv_included=ok))
        if ok:
            x.append(xm); mean.append(v.mean()); var.append(v.var(ddof=1)); pitu.append(rank_pit(xm, v, uu[i]))
            cross[-1]["uv_pit"] = pitu[-1]
    cu = crossing_stats(np.array(x), np.array(mean), np.array(var), np.array(pitu))
    gates = gate_table(es, cb, cu)
    powered = set(null["powered_gates"])
    verdict_gates = {k: v for k, v in gates.items() if k in powered}
    verdict = "PASS" if all(verdict_gates.values()) else "FAIL"
    if null["joint_pass_rate_powered"] < TOL["joint_specificity"]:
        verdict += "_LOW_SPECIFICITY"

    # ---- arithmetic side arm (diagnostic, paired seeds)
    side = None
    if all((out / "micro" / n / "summary.txt").is_file() for n, s in plan["shards"].items() if s["arm"] == "side"):
        ss, sc = read_micro(out, plan, "side")
        sids = set(ss.id)
        ts = micro_table(inc[inc.id.isin(sids)], ss, sc).set_index("id")
        tm = t.set_index("id").loc[sorted(sids & set(t.id))]
        ts = ts.loc[tm.index]
        b01 = int(((tm.Q > 0) & (ts.Q == 0)).sum())
        b10 = int(((tm.Q == 0) & (ts.Q > 0)).sum())
        side = dict(paired=len(tm), survival_both=float((tm.Q > 0).mean()), survival_baseline=float((ts.Q > 0).mean()),
                    mean_ratio_baseline_over_both=float(ts.Q.sum() / tm.Q.sum()) if tm.Q.sum() > 0 else None,
                    discordant=[b01, b10], identical_charge_fraction=float((ts.Q == tm.Q).mean()),
                    note="Diagnostic only; literal 0.3 cm pitch + explicit pre-init seed vs historical arithmetic.")
    t.assign(pit=pit).to_csv(dest / "electrons.csv", index=False, float_format="%.17g")
    pd.DataFrame(cross).to_csv(dest / "crossings.csv", index=False, float_format="%.17g")
    rep = dict(status="FULL_CROSSING_LUT2_" + verdict, verdict=verdict, gates=gates, powered_gates=sorted(powered),
               failed_powered_gates=sorted(k for k, v in verdict_gates.items() if not v),
               underpowered_gate_results={k: v for k, v in gates.items() if k not in powered},
               electron=es, zero_count_tests=zero_tests, crossing_birth=cb, crossing_uv=cu,
               uv_excluded=int(sum(not c["uv_included"] for c in cross)), micro_failed=len(failed),
               micro_multi_wire=int((t.n_clouds > 1).sum()), side_arm=side, null_summary=null["summary"],
               magboltz_table_state=table,
               plan_sha256=PL.sha256(out / "plan.json"), criteria_sha256=plan["criteria_sha256"],
               scope=plan["scope"])
    PL.jwrite(dest / "summary.json", rep)
    print(json.dumps(PL.jsafe({k: rep[k] for k in ("status", "gates", "failed_powered_gates", "crossing_birth",
                                                    "crossing_uv", "side_arm", "magboltz_table_state")}), indent=1))
    print(json.dumps(PL.jsafe({g: {k: v for k, v in x.items() if k != "pit_ks"} for g, x in es.items()}), indent=1))
    print("REPORT", dest / "summary.json")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("prepare", "run", "report"))
    ap.add_argument("--root", type=Path, default=Path.home() / "na6p/primary_lut_2100_runs")
    ap.add_argument("--tag", default="v1")
    ap.add_argument("--rtag", default="v1")
    ap.add_argument("--central-bin", type=Path)
    ap.add_argument("--micro-bin", type=Path)
    ap.add_argument("--lut-draws", type=int, default=200)
    ap.add_argument("--mc", type=int, default=2000)
    ap.add_argument("--null-reps", type=int, default=200)
    ap.add_argument("--side-arm", type=int, default=1000)
    ap.add_argument("--shards", type=int, default=16)
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument("--arm", choices=("main", "side", "all"), default="all")
    a = ap.parse_args()
    R = a.root.resolve()
    out = R / ("full_crossing_lut2_validation_" + a.tag)
    if a.mode == "prepare":
        need(a.central_bin is not None, "--central-bin required")
        need(not out.exists(), "refusing overwrite: " + str(out))
        need(a.lut_draws >= TOL["lut_draw_usable_min"] and a.mc >= 1000 and 1 <= a.shards <= 64, "settings")
        cmd_prepare(a, R, out)
    elif a.mode == "run":
        need(a.parallel >= 1, "parallel >= 1")
        cmd_run(a, R, out)
    else:
        need(a.central_bin is not None, "--central-bin required")
        cmd_report(a, R, out)


if __name__ == "__main__":
    main()
