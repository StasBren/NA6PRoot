#!/usr/bin/env python3
"""2100 V primary LUT: per-start-cell avalanche records -> K2A cloud moments (no Garfield++ at run time).

Each archived Heed primary is one joint sample of (electron transport + avalanche) given its start point. The LUT keeps
those samples per start cell; for a new primary one sample is drawn and turned into the cloud's ten K2A numbers in the
event's strip frame. K2A itself is unchanged: the output is a moments CSV that k2a_strip_eval reads like any other.

  build     EXTRACT_DIR LUT_DIR      [--holdout-fraction 0.2 | --holdout-list FILE] [--no-fold] [--du-bin 0.1]
                                     [--v-bin 0.2] [--min-records 20] [--max-start-wire 1]
  generate  LUT_DIR EXTRACT_DIR OUT_DIR [--events holdout|all|FILE] [--seed 1] [--replicas 1] [--oracle]
  validate  LUT_DIR EXTRACT_DIR GEN_DIR REPORT_DIR      generated vs true moments of the held-out events
  strips    TRUE_EVAL_DIR GEN_EVAL_DIR REPORT.json       strip observables from k2a_strip_eval outputs (see README)
  bench     LUT_DIR EXTRACT_DIR OUT_DIR --k2a-bin BIN --kernel KDIR [--events 40]
            speed per muon: Garfield++ chain (campaign timing files) vs fast chain (Poisson clusters along the Geant4
            segment + primary LUT + unchanged K2A), on held-out events; bench_events.csv, bench.json, bench.png

EXTRACT_DIR is the output of primary_lut_extract (EVENT.primaries.csv, EVENT.moments.csv, EVENT.frame.json). Every
output directory must not exist. Conventions (PrimaryRecords.hh): k0 = rint(u0/3); du0 = u0 - 3 k0; dk = wire - k0;
dw = cloud mean w - w0 [mm]; delay = T1 - t0 [ns]; D_U = 10 (w_cm + w_in_cm - tan*patch_shift_cm - pitch_cm*base_U).

Folding (default on): the cell field is mirror-symmetric in u about the start wire and in v about the wire plane
(interior wires, B = 0), so a record is stored in the quadrant du0 >= 0, v0 >= 0. Mirror in u (du0 -> -du0):
theta -> pi - theta, so C1 -> -C1, S2 -> -S2, dk -> -dk. Mirror in v: theta -> -theta, so S1 -> -S1, S2 -> -S2, A -> -A.
dw, delay, N, r_eff are unchanged. --no-fold keeps the full 30 x 30 LUT500-like grid instead (tests the assumption).
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "primary-lut v1"
PITCH_WIRE_MM = 3.0
MOM_COLS = ["primary", "wire", "t_ns", "t_rms_ns", "N_fC", "r_eff_um", "D_U_mm", "D_V_mm", "C1", "S1", "C2", "S2", "A",
            "min_clearance_um", "base_U", "base_V", "t_raw_rms_ns", "rows"]
CLOUD_FIELDS = ["dk", "dw_mm", "delay_ns", "N_fC", "r_eff_um", "C1", "S1", "C2", "S2", "A", "min_clearance_um",
                "t_rms_ns", "t_raw_rms_ns", "rows"]


def die(msg):
    sys.exit(f"primary_lut: {msg}")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def new_dir(p):
    p = Path(p)
    if p.exists():
        die(f"{p} exists (outputs are never overwritten)")
    p.mkdir(parents=True)
    return p


def event_ids(extract_dir):
    ids = sorted(p.name[: -len(".primaries.csv")] for p in Path(extract_dir).glob("*.primaries.csv"))
    if not ids:
        die(f"no *.primaries.csv in {extract_dir}")
    return ids


def is_holdout(eid, fraction):
    return int(hashlib.sha256(eid.encode()).hexdigest()[:8], 16) % 10000 < round(10000 * fraction)


def read_primaries(extract_dir, eid):
    d = pd.read_csv(Path(extract_dir) / f"{eid}.primaries.csv")
    d["event"] = eid
    return d


def read_frame(extract_dir, eid):
    return json.loads((Path(extract_dir) / f"{eid}.frame.json").read_text())


# ------------------------------------------------------------------------------------------------------------ folding
def fold_signs(du0, v0, fold):
    su = np.where(du0 < 0, -1, 1) if fold else np.ones_like(du0, dtype=int)
    sv = np.where(v0 < 0, -1, 1) if fold else np.ones_like(v0, dtype=int)
    return su.astype(int), sv.astype(int)


def apply_signs(c, su, sv):
    """Map cloud fields between the physical frame and the folded frame (an involution: the same call undoes it)."""
    out = dict(c)
    out["dk"] = c["dk"] * su
    out["C1"] = c["C1"] * su
    out["S1"] = c["S1"] * sv
    out["S2"] = c["S2"] * su * sv
    out["A"] = c["A"] * sv
    return out


class Grid:
    def __init__(self, fold, du_bin, v_bin):
        self.fold, self.du_bin, self.v_bin = fold, du_bin, v_bin
        self.du_lo, self.v_lo = (0.0, 0.0) if fold else (-PITCH_WIRE_MM / 2, -3.0)
        self.nu = int(round((PITCH_WIRE_MM / 2 - self.du_lo) / du_bin))
        self.nv = int(round((3.0 - self.v_lo) / v_bin))

    def cell(self, du, v):
        iu = np.clip(np.floor((du - self.du_lo) / self.du_bin).astype(int), 0, self.nu - 1)
        iv = np.clip(np.floor((v - self.v_lo) / self.v_bin).astype(int), 0, self.nv - 1)
        return iu * self.nv + iv

    def to_json(self):
        return {"fold": self.fold, "du_bin_mm": self.du_bin, "v_bin_mm": self.v_bin, "du_lo_mm": self.du_lo,
                "v_lo_mm": self.v_lo, "n_du": self.nu, "n_v": self.nv}

    @staticmethod
    def from_json(j):
        return Grid(j["fold"], j["du_bin_mm"], j["v_bin_mm"])


# ------------------------------------------------------------------------------------------ fast primaries (no Heed)
def read_event(extract_dir, eid):
    p = Path(extract_dir) / f"{eid}.event.json"
    return json.loads(p.read_text()) if p.exists() else None


def segment(ev):
    """Geant4 gas segment in the archive's patch frame [mm]: u - 10 patch_shift_cm, v, w - w_in (as the ion records)."""
    ps = 10.0 * ev["patch_shift_cm"]
    p0 = np.array([ev["u_in_mm"] - ps, ev["v_in_mm"], 0.0])
    p1 = np.array([ev["u_out_mm"] - ps, ev["v_out_mm"], ev["w_out_mm"] - ev["w_in_mm"]])
    return p0, p1


def has_segment(ev):
    return ev is not None and all(isinstance(ev.get(k), (int, float)) for k in
                                  ("u_in_mm", "v_in_mm", "w_in_mm", "u_out_mm", "v_out_mm", "w_out_mm", "patch_shift_cm"))


def cluster_model(extract_dir, events):
    """Poisson clusters along the Geant4 segment + empirical electrons per cluster, from the REAL Heed primaries of the
    training events: lambda = (clusters with >= 1 primary) / (summed segment length); sizes = primaries per cluster."""
    n_cl, length, sizes, used = 0, 0.0, [], 0
    for e in events:
        ev = read_event(extract_dir, e)
        if not has_segment(ev):
            continue
        p0, p1 = segment(ev)
        L = float(np.linalg.norm(p1 - p0))
        d = read_primaries(extract_dir, e).drop_duplicates("primary")
        if L <= 0 or "cluster" not in d or (d.cluster < 0).any():
            continue
        s = d.groupby("cluster").size().to_numpy()
        n_cl += len(s); length += L; sizes.append(s); used += 1
    if not used or length <= 0:
        return None, None
    marks = np.concatenate(sizes).astype(np.int32)
    return {"lambda_per_mm": n_cl / length, "mean_electrons_per_cluster": float(marks.mean()), "clusters": int(n_cl),
            "segment_length_mm": length, "events": used,
            "size_pmf_1_to_10": [float(np.mean(marks == k)) for k in range(1, 11)]}, marks


def fast_primaries(ev, lam, marks, rng):
    """Heed surrogate: N_cl ~ Poisson(lam L), clusters uniform along the segment, sizes drawn from the empirical table;
    every electron of a cluster starts at the cluster point, t0 = 0 (track time of flight < 0.1 ns is neglected)."""
    p0, p1 = segment(ev)
    n = rng.poisson(lam * float(np.linalg.norm(p1 - p0)))
    sz = marks[rng.integers(len(marks), size=n)]
    pos = np.repeat(p0 + rng.random(n)[:, None] * (p1 - p0), sz, axis=0)
    k0 = np.rint(pos[:, 0] / PITCH_WIRE_MM).astype(int)
    return pd.DataFrame({"primary": np.arange(len(pos)), "k0": k0, "du0_mm": pos[:, 0] - PITCH_WIRE_MM * k0,
                         "v0_mm": pos[:, 1], "w0_mm": pos[:, 2], "t0_ns": np.zeros(len(pos))})


# -------------------------------------------------------------------------------------------------------------- build
def cmd_build(a):
    ids = event_ids(a.extract)
    if a.holdout_list:
        hold = set(Path(a.holdout_list).read_text().split())
        unknown = hold - set(ids)
        if unknown:
            die(f"holdout list names events not in the extraction: {sorted(unknown)[:5]}")
    else:
        hold = {e for e in ids if is_holdout(e, a.holdout_fraction)}
    train = [e for e in ids if e not in hold]
    if not train or not hold:
        die("empty training or holdout set")
    out = new_dir(a.lut)
    grid = Grid(not a.no_fold, a.du_bin, a.v_bin)
    rows = pd.concat([read_primaries(a.extract, e) for e in train], ignore_index=True)
    prim = rows.drop_duplicates(["event", "primary"])
    sel_prim = prim[np.abs(prim.k0) <= a.max_start_wire]
    n_excl = len(prim) - len(sel_prim)
    keys = set(zip(sel_prim.event, sel_prim.primary))
    rows = rows[[k in keys for k in zip(rows.event, rows.primary)]].copy()
    # records: one per primary, clouds in a flat table
    rows = rows.sort_values(["event", "primary", "cloud_rank"]).reset_index(drop=True)
    recs = rows.drop_duplicates(["event", "primary"]).reset_index(drop=True)
    su, sv = fold_signs(recs.du0_mm.to_numpy(), recs.v0_mm.to_numpy(), grid.fold)
    recs["su"], recs["sv"] = su, sv
    recs["du_f"], recs["v_f"] = su * recs.du0_mm, sv * recs.v0_mm
    recs["cell"] = grid.cell(recs.du_f.to_numpy(), recs.v_f.to_numpy())
    rid = {k: i for i, k in enumerate(zip(recs.event, recs.primary))}
    cl = rows[rows.n_clouds > 0].copy()
    cl["rec"] = [rid[k] for k in zip(cl.event, cl.primary)]
    s = recs.set_index(["event", "primary"])
    cl_su = s.loc[list(zip(cl.event, cl.primary)), "su"].to_numpy()
    cl_sv = s.loc[list(zip(cl.event, cl.primary)), "sv"].to_numpy()
    f = apply_signs({k: cl[k].to_numpy() for k in CLOUD_FIELDS}, cl_su, cl_sv)
    order = np.argsort(cl.rec.to_numpy(), kind="stable")
    clouds = {k: np.asarray(f[k])[order] for k in CLOUD_FIELDS}
    crec = cl.rec.to_numpy()[order]
    n_cl = np.bincount(crec, minlength=len(recs))
    first = np.r_[0, np.cumsum(n_cl)[:-1]]
    # cell -> records, pooled over neighbours until at least min_records
    ncell = grid.nu * grid.nv
    by_cell = [[] for _ in range(ncell)]
    for i, c in enumerate(recs.cell.to_numpy()):
        by_cell[c].append(i)
    pool_start, pool_idx, radius, own = [0], [], np.zeros(ncell, int), np.zeros(ncell, int)
    for c in range(ncell):
        iu, iv = divmod(c, grid.nv)
        own[c] = len(by_cell[c])
        r, members = 0, list(by_cell[c])
        while len(members) < a.min_records and r < max(grid.nu, grid.nv):
            r += 1
            members = [i for ju in range(max(0, iu - r), min(grid.nu, iu + r + 1))
                       for jv in range(max(0, iv - r), min(grid.nv, iv + r + 1)) for i in by_cell[ju * grid.nv + jv]]
        radius[c] = r
        pool_idx += sorted(members)
        pool_start.append(len(pool_idx))
    np.savez_compressed(
        out / "lut.npz", rec_first=first, rec_n=n_cl, rec_cell=recs.cell.to_numpy(), rec_du=recs.du_f.to_numpy(),
        rec_v=recs.v_f.to_numpy(), rec_n_exact=recs.n_exact.to_numpy(), pool_start=np.array(pool_start),
        pool_idx=np.array(pool_idx, dtype=np.int64), cell_radius=radius, cell_own=own,
        **{"cl_" + k: v for k, v in clouds.items()})
    (out / "train_events.txt").write_text("\n".join(train) + "\n")
    (out / "holdout_events.txt").write_text("\n".join(sorted(hold)) + "\n")
    cov = pd.DataFrame({"cell": np.arange(ncell), "iu": np.arange(ncell) // grid.nv, "iv": np.arange(ncell) % grid.nv,
                        "own_records": own, "pool_radius": radius, "pool_records": np.diff(pool_start)})
    cov["du_lo_mm"] = grid.du_lo + cov.iu * grid.du_bin
    cov["v_lo_mm"] = grid.v_lo + cov.iv * grid.v_bin
    zero = np.bincount(recs.cell, weights=(n_cl == 0), minlength=ncell)
    cov["zero_ion_fraction_own"] = np.where(own > 0, zero / np.maximum(own, 1), np.nan)
    cov.to_csv(out / "coverage.csv", index=False)
    cmodel, marks = cluster_model(a.extract, train)
    if marks is not None:
        np.save(out / "heed_cluster_sizes.npy", marks)
    meta = {"version": VERSION, "grid": grid.to_json(), "min_records": a.min_records, "max_start_wire": a.max_start_wire,
            "holdout": {"mode": "list" if a.holdout_list else "hash", "fraction": a.holdout_fraction,
                        "list": a.holdout_list, "n_train": len(train), "n_holdout": len(hold)},
            "records": int(len(recs)), "clouds": int(len(crec)), "zero_ion_records": int((n_cl == 0).sum()),
            "multi_cloud_records": int((n_cl > 1).sum()), "primaries_excluded_start_wire": int(n_excl),
            "cells": ncell, "cells_empty_own": int((own == 0).sum()), "cells_pooled": int((radius > 0).sum()),
            "max_pool_radius": int(radius.max()), "own_records_median": float(np.median(own)), "cluster_model": cmodel,
            "inputs_sha256": {e: sha256(Path(a.extract) / f"{e}.primaries.csv") for e in train}}
    (out / "lut.json").write_text(json.dumps(meta, indent=1))
    print(f"PASS build: {len(recs)} records ({meta['zero_ion_records']} without ions, {meta['multi_cloud_records']} "
          f"multi-wire), {len(crec)} clouds from {len(train)} training events; {len(hold)} held out; "
          f"{ncell} cells, median {meta['own_records_median']:.0f} own records, {meta['cells_pooled']} pooled "
          f"(max radius {meta['max_pool_radius']})")


class LUT:
    def __init__(self, d):
        d = Path(d)
        self.meta = json.loads((d / "lut.json").read_text())
        self.grid = Grid.from_json(self.meta["grid"])
        z = np.load(d / "lut.npz")
        self.z = {k: z[k] for k in z.files}
        self.dir = d

    def draw(self, du0, v0, rng):
        su, sv = fold_signs(np.array([du0]), np.array([v0]), self.grid.fold)
        su, sv = int(su[0]), int(sv[0])
        c = int(self.grid.cell(np.array([su * du0]), np.array([sv * v0]))[0])
        ps, pi = self.z["pool_start"], self.z["pool_idx"]
        rec = int(pi[ps[c] + rng.integers(ps[c + 1] - ps[c])])
        return self.clouds_of(rec, su, sv)

    def clouds_of(self, rec, su, sv):
        f, n = int(self.z["rec_first"][rec]), int(self.z["rec_n"][rec])
        return [apply_signs({k: self.z["cl_" + k][f + j] for k in CLOUD_FIELDS}, su, sv) for j in range(n)]


# ----------------------------------------------------------------------------------------------------------- generate
def moments_rows(prim_rows, frame, cloud_source):
    """prim_rows: one row per primary (start); cloud_source(primary_row) -> list of physical-frame cloud dicts."""
    tan, pitch_cm = frame["stereo_tan"], 0.1 * frame["strip_pitch_mm"]
    w_in_cm, ps = 0.1 * frame["w_in_mm"], frame["patch_shift_cm"]
    bu, bv = int(frame["base_U"]), int(frame["base_V"])
    out = []
    for p in prim_rows.itertuples(index=False):
        for c in cloud_source(p):
            w_cm = 0.1 * p.w0_mm + 0.1 * c["dw_mm"]
            out.append({"primary": int(p.primary), "wire": int(p.k0 + c["dk"]), "t_ns": p.t0_ns + c["delay_ns"],
                        "t_rms_ns": c["t_rms_ns"], "N_fC": c["N_fC"], "r_eff_um": c["r_eff_um"],
                        "D_U_mm": 10.0 * (w_cm + w_in_cm - tan * ps - pitch_cm * bu),
                        "D_V_mm": 10.0 * (w_cm + w_in_cm + tan * ps - pitch_cm * bv),
                        "C1": c["C1"], "S1": c["S1"], "C2": c["C2"], "S2": c["S2"], "A": c["A"],
                        "min_clearance_um": c["min_clearance_um"], "base_U": bu, "base_V": bv,
                        "t_raw_rms_ns": c["t_raw_rms_ns"], "rows": int(c["rows"])})
    m = pd.DataFrame(out, columns=MOM_COLS)
    return m.sort_values(["primary", "wire"], kind="stable").reset_index(drop=True)


def write_moments(m, path):
    with open(path, "w") as f:
        f.write(",".join(MOM_COLS) + "\n")
        for r in m.itertuples(index=False):
            f.write(",".join(str(int(x)) if k in ("primary", "wire", "base_U", "base_V", "rows") else repr(float(x))
                             for k, x in zip(MOM_COLS, r)) + "\n")


def cmd_generate(a):
    lut = LUT(a.lut)
    if a.events == "holdout":
        ids = (lut.dir / "holdout_events.txt").read_text().split()
    elif a.events == "all":
        ids = event_ids(a.extract)
    else:
        ids = Path(a.events).read_text().split()
    train = set((lut.dir / "train_events.txt").read_text().split())
    if not a.oracle and (set(ids) & train) and not a.allow_train:
        die("refusing to generate for training events (they would reuse their own records); use --allow-train to force")
    out = new_dir(a.out)
    summary = {"version": VERSION, "lut": str(lut.dir), "lut_json_sha256": sha256(lut.dir / "lut.json"),
               "seed": a.seed, "replicas": a.replicas, "oracle": a.oracle, "events": {}}
    for eid in ids:
        rows = read_primaries(a.extract, eid)
        frame = read_frame(a.extract, eid)
        prims = rows.drop_duplicates("primary").sort_values("primary")
        if a.oracle:
            by_p = {p: g for p, g in rows[rows.n_clouds > 0].groupby("primary")}

            def src(p):
                g = by_p.get(p.primary)
                return [] if g is None else [{k: getattr(r, k) for k in CLOUD_FIELDS} for r in g.itertuples(index=False)]
            m = moments_rows(prims, frame, src)
            write_moments(m, out / f"{eid}.moments.csv")
            (out / f"{eid}.frame.json").write_text(json.dumps(frame))
            summary["events"][eid] = {"primaries": int(len(prims)), "clouds": int(len(m))}
            continue
        for rep in range(a.replicas):
            h = int(hashlib.sha256(f"{a.seed}|{eid}|{rep}".encode()).hexdigest()[:16], 16)
            rng = np.random.Generator(np.random.PCG64(h))
            m = moments_rows(prims, frame, lambda p: lut.draw(p.du0_mm, p.v0_mm, rng))
            name = f"{eid}.moments.csv" if a.replicas == 1 else f"{eid}.r{rep:03d}.moments.csv"
            write_moments(m, out / name)
            summary["events"].setdefault(eid, {"primaries": int(len(prims)), "clouds": []})["clouds"].append(int(len(m)))
        (out / f"{eid}.frame.json").write_text(json.dumps(frame))
    (out / "generate.json").write_text(json.dumps(summary, indent=1))
    print(f"PASS generate: {len(ids)} events{' (ORACLE: true records)' if a.oracle else ''} -> {out}")


# ----------------------------------------------------------------------------------------------------------- validate
def event_summary(m):
    """Per-event aggregates of a moments table (K2A inputs)."""
    q = m.N_fC.to_numpy()
    tot = q.sum()
    if tot <= 0:
        return None
    wq = m.groupby("wire").N_fC.sum()
    t = m.t_ns.to_numpy()
    tm = np.sum(q * t) / tot
    return {"charge_fC": tot, "clouds": len(m), "wires_hit": int((wq > 0).sum()),
            "frac_off_main_wire": 1.0 - wq.max() / tot, "A_event": np.sum(q * m.A) / tot,
            "S1_event": np.sum(q * m.S1) / tot, "t_spread_ns": float(np.sqrt(np.sum(q * (t - tm) ** 2) / tot)),
            "D_U_rms_mm": float(np.sqrt(np.sum(q * (m.D_U_mm - np.sum(q * m.D_U_mm) / tot) ** 2) / tot)),
            "max_cloud_frac": q.max() / tot}


def ks(a, b):
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    x = np.r_[a, b]
    return float(np.max(np.abs(np.searchsorted(a, x, "right") / len(a) - np.searchsorted(b, x, "right") / len(b))))


def compare(true, gen, name):
    t, g = np.asarray(true, float), np.asarray(gen, float)
    t, g = t[np.isfinite(t)], g[np.isfinite(g)]
    qs = [5, 25, 50, 75, 95]
    return {"quantity": name, "n_true": len(t), "n_gen": len(g), "mean_true": float(np.mean(t)), "mean_gen": float(np.mean(g)),
            "rms_true": float(np.std(t)), "rms_gen": float(np.std(g)),
            **{f"q{q}_true": float(np.percentile(t, q)) for q in qs}, **{f"q{q}_gen": float(np.percentile(g, q)) for q in qs},
            "ks": ks(t, g), "ks_crit_95": float(1.36 * np.sqrt((len(t) + len(g)) / (len(t) * len(g))))}


def cmd_validate(a):
    lut = LUT(a.lut)
    hold = (lut.dir / "holdout_events.txt").read_text().split()
    gdir = Path(a.gen)
    out = new_dir(a.report)
    tc, gc, te, ge, missing = [], [], [], [], []
    for eid in hold:
        tm = Path(a.extract) / f"{eid}.moments.csv"
        gens = sorted(gdir.glob(f"{eid}*.moments.csv"))
        if not tm.exists() or not gens:
            missing.append(eid)
            continue
        t = pd.read_csv(tm)
        tc.append(t.assign(event=eid))
        s = event_summary(t)
        if s:
            te.append({"event": eid, **s})
        for gpath in gens:
            g = pd.read_csv(gpath)
            gc.append(g.assign(event=eid))
            s = event_summary(g)
            if s:
                ge.append({"event": eid, **s})
    if not tc:
        die("no held-out event with both true and generated moments")
    T, G = pd.concat(tc), pd.concat(gc)
    TE, GE = pd.DataFrame(te), pd.DataFrame(ge)
    res = []
    for k in ["N_fC", "t_ns", "r_eff_um", "C1", "S1", "C2", "S2", "A", "min_clearance_um"]:
        res.append({"level": "cloud", **compare(T[k], G[k], k)})
    for k in ["charge_fC", "clouds", "wires_hit", "frac_off_main_wire", "A_event", "S1_event", "t_spread_ns", "D_U_rms_mm", "max_cloud_frac"]:
        res.append({"level": "event", **compare(TE[k], GE[k], k)})
    rep = pd.DataFrame(res)
    rep.to_csv(out / "comparison.csv", index=False)
    TE.to_csv(out / "events_true.csv", index=False)
    GE.to_csv(out / "events_generated.csv", index=False)
    flagged = rep[rep.ks > rep.ks_crit_95].quantity.tolist()
    summ = {"version": VERSION, "lut": str(lut.dir), "gen": str(gdir), "holdout_events": len(hold), "used": len(tc),
            "missing": missing, "clouds_true": int(len(T)), "clouds_generated": int(len(G)),
            "ks_above_95pct_critical": flagged,
            "note": "KS critical values assume independent entries; replicas of the same events are correlated, so treat "
                    "them as a screening flag, not a test. Compare means/RMS/quantiles in comparison.csv."}
    (out / "validate.json").write_text(json.dumps(summ, indent=1))
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(rep[["level", "quantity", "mean_true", "mean_gen", "rms_true", "rms_gen", "q50_true", "q50_gen", "ks", "ks_crit_95"]]
              .to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print(f"{'PASS' if not missing else 'DONE'} validate: {len(tc)} held-out events, {len(T)} true / {len(G)} generated clouds; "
          f"KS screening flags: {flagged or 'none'}")


# ------------------------------------------------------------------------------------------------------------- strips
def plane_observables(eval_dir):
    """Integrated strip charges at the end of the window from k2a_strip_eval (replay + prompt), per plane."""
    d = Path(eval_dir)
    if not (d / "replay" / "waveforms.csv").exists() or not (d / "prompt" / "prompt_waveforms.csv").exists():
        return None                                     # blocked by a K2A domain/status flag: no waveforms
    w = pd.read_csv(d / "replay" / "waveforms.csv")
    p = pd.read_csv(d / "prompt" / "prompt_waveforms.csv")
    tcol = [c for c in w.columns if c.lower().startswith("t")][0]
    dt = float(np.median(np.diff(w[tcol].to_numpy())))
    out = {}
    for plane in ("U", "V"):
        cols = [c for c in w.columns if c.startswith(plane)]
        if not cols:
            return None
        q = np.array([(w[c].sum() + (p[c].sum() if c in p else 0.0)) * dt for c in cols])
        idx = np.array([int("".join(ch for ch in c[1:] if ch in "-0123456789")) for c in cols])
        tot = q.sum()
        lead = q.max()
        out[plane] = {"charge_fC": tot, "lead_frac": lead / tot if tot else np.nan,
                      "centroid_strip": float(np.sum(q * idx) / tot) if tot else np.nan,
                      "n_strips_5pct": int((q > 0.05 * lead).sum())}
    out["UV_ratio"] = out["U"]["charge_fC"] / out["V"]["charge_fC"] if out["V"]["charge_fC"] else np.nan
    return out


def cmd_strips(a):
    tdirs = {p.name: p for p in Path(a.true).iterdir() if p.is_dir()}
    gdirs = {}
    for p in Path(a.gen).iterdir():
        if p.is_dir():
            gdirs.setdefault(p.name.split(".r")[0], []).append(p)
    rows, blocked = [], {"true": 0, "gen": 0}
    for eid, td in sorted(tdirs.items()):
        to = plane_observables(td)
        for gd in gdirs.get(eid, []):
            go = plane_observables(gd)
            blocked["true"] += to is None
            blocked["gen"] += go is None
            if to and go:
                rows.append({"event": eid, "kind": "pair", **{f"true_{pl}_{k}": to[pl][k] for pl in "UV" for k in to[pl]},
                             "true_UV_ratio": to["UV_ratio"], **{f"gen_{pl}_{k}": go[pl][k] for pl in "UV" for k in go[pl]},
                             "gen_UV_ratio": go["UV_ratio"]})
    if not rows:
        die("no matching evaluated events")
    df = pd.DataFrame(rows)
    res = [compare(df[f"true_{k}"], df[f"gen_{k}"], k) for k in
           [f"{pl}_{q}" for pl in "UV" for q in ("charge_fC", "lead_frac", "n_strips_5pct")] + ["UV_ratio"]]
    Path(a.report).write_text(json.dumps({"version": VERSION, "pairs": len(df), "blocked_pairs": blocked, "comparison": res}, indent=1))
    print(pd.DataFrame(res)[["quantity", "mean_true", "mean_gen", "rms_true", "rms_gen", "ks", "ks_crit_95"]]
          .to_string(index=False, float_format=lambda x: f"{x:.4g}"))


# -------------------------------------------------------------------------------------------------------------- bench
def run_k2a(binary, kernel, moments, out, repeat):
    import subprocess
    r = subprocess.run([binary, "--kernel", str(kernel), "--no-verify", "--moments", str(moments), "--out", str(out),
                        "--repeat", str(repeat)], capture_output=True, text=True)
    res = Path(out) / "result.json"
    if not res.exists():
        return {"status": f"error {r.returncode}", "evaluate_s": np.nan, "usable": False}
    j = json.loads(res.read_text())
    t = j.get("timing", {})
    ev = t.get("evaluate_warm_median_s") or t.get("evaluate_cold_s")
    return {"status": j.get("status_names"), "usable": bool(j.get("usable")), "evaluate_s": float(ev) if ev is not None else np.nan,
            "U_fC": j.get("window_ion_charge_U_fC"), "V_fC": j.get("window_ion_charge_V_fC")}


def muon_timing(archive_root_file, crossing_id):
    d = Path(archive_root_file).parent
    for f in sorted(d.glob("*_muon_timing.csv")):
        t = pd.read_csv(f)
        row = t[t.crossing_id == crossing_id]
        if len(row) == 1:
            r = row.iloc[0]
            return float(r.heed_wall_seconds), float(r.garfield_and_output_wall_seconds), int(r.n_Heed_primaries)
    return np.nan, np.nan, -1


def cmd_bench(a):
    import time
    lut = LUT(a.lut)
    cm = lut.meta.get("cluster_model")
    if not cm:
        die("LUT has no cluster model (extraction without Geant4 segment endpoints?)")
    marks = np.load(lut.dir / "heed_cluster_sizes.npy")
    batch = json.loads((Path(a.extract) / "batch.json").read_text())
    arch = {e["id"]: e for e in batch["events"] if e.get("status") == "OK"}
    ids = (lut.dir / "holdout_events.txt").read_text().split()[: a.events]
    out = new_dir(a.out)
    rows = []
    for eid in ids:
        ev, frame = read_event(a.extract, eid), read_frame(a.extract, eid)
        if not has_segment(ev) or eid not in arch:
            continue
        h = int(hashlib.sha256(f"{a.seed}|{eid}|bench".encode()).hexdigest()[:16], 16)
        rng = np.random.Generator(np.random.PCG64(h))
        tp, tl = [], []
        for _ in range(a.repeat):                       # time the two fast stages separately, keep the median
            t0 = time.perf_counter(); prims = fast_primaries(ev, cm["lambda_per_mm"], marks, rng); t1 = time.perf_counter()
            m = moments_rows(prims, frame, lambda p: lut.draw(p.du0_mm, p.v0_mm, rng)); t2 = time.perf_counter()
            tp.append(t1 - t0); tl.append(t2 - t1)
        write_moments(m, out / f"{eid}.fast.moments.csv")
        kf = run_k2a(a.k2a_bin, a.kernel, out / f"{eid}.fast.moments.csv", out / "k2a_fast" / eid, a.k2a_repeat)
        kt = run_k2a(a.k2a_bin, a.kernel, Path(a.extract) / f"{eid}.moments.csv", out / "k2a_true" / eid, a.k2a_repeat)
        heed_s, aval_s, n_heed = muon_timing(arch[eid]["archive"], ev["crossing_id"])
        # frame check: the archived Heed primaries must lie on the Geant4 segment in this frame
        true_p = read_primaries(a.extract, eid).drop_duplicates("primary")
        p0, p1 = segment(ev)
        X = np.c_[true_p.u0_mm, true_p.v0_mm, true_p.w0_mm]
        dvec = p1 - p0; L = float(np.linalg.norm(dvec))
        s = np.clip((X - p0) @ dvec / L ** 2, 0, 1)
        dist = np.linalg.norm(X - (p0 + s[:, None] * dvec), axis=1)
        rows.append({"event": eid, "segment_mm": L, "path_length_mm": ev.get("path_length_mm"),
                     "primaries_true": len(true_p), "primaries_fast": len(prims),
                     "heed_primary_to_segment_median_mm": float(np.median(dist)) if len(dist) else np.nan,
                     "garfield_heed_s": heed_s, "garfield_avalanche_s": aval_s,
                     "ions_to_moments_s": float(arch[eid].get("read_validate_s", np.nan)) + float(arch[eid].get("build_s", np.nan)),
                     "k2a_true_s": kt["evaluate_s"], "k2a_true_status": kt["status"],
                     "fast_primaries_s": float(np.median(tp)), "fast_lut_moments_s": float(np.median(tl)),
                     "k2a_fast_s": kf["evaluate_s"], "k2a_fast_status": kf["status"],
                     "U_fC_true": kt.get("U_fC"), "U_fC_fast": kf.get("U_fC"), "V_fC_true": kt.get("V_fC"), "V_fC_fast": kf.get("V_fC")})
        print(f"{eid}: Garfield++ {heed_s + aval_s:9.2f} s | fast {1e3 * (np.median(tp) + np.median(tl)):7.2f} ms + K2A "
              f"{1e3 * kf['evaluate_s']:6.2f} ms ({kf['status']}) | primaries {len(true_p)} real / {len(prims)} fast", flush=True)
    if not rows:
        die("no held-out event with segment, archive path and timing")
    df = pd.DataFrame(rows)
    df.to_csv(out / "bench_events.csv", index=False)
    ok = df[(df.k2a_fast_status == "OK") & (df.k2a_true_status == "OK") & np.isfinite(df.garfield_avalanche_s)]
    med = lambda c: float(np.median(ok[c])) if len(ok) else float("nan")
    garf = ok.garfield_heed_s + ok.garfield_avalanche_s + ok.ions_to_moments_s + ok.k2a_true_s
    fast = ok.fast_primaries_s + ok.fast_lut_moments_s + ok.k2a_fast_s
    summ = {"version": VERSION, "lut": str(lut.dir), "kernel": str(a.kernel), "events_timed": len(df), "events_both_usable": len(ok),
            "note": "Geant4 is identical in both chains and not included. Fast stages: Python prototype (numpy), single "
                    "thread; K2A: compiled k2a_strip_eval, warm median of --repeat; Garfield++: the campaign's own "
                    "microscopic_muon_timing.csv (Heed and avalanche + archive output, wall seconds).",
            "median_s": {"garfield_heed": med("garfield_heed_s"), "garfield_avalanche": med("garfield_avalanche_s"),
                         "ions_to_moments": med("ions_to_moments_s"), "k2a_on_garfield": med("k2a_true_s"),
                         "fast_primaries": med("fast_primaries_s"), "fast_lut_to_moments": med("fast_lut_moments_s"),
                         "k2a_on_fast": med("k2a_fast_s"),
                         "chain_garfield_total": float(np.median(garf)) if len(ok) else None,
                         "chain_fast_total": float(np.median(fast)) if len(ok) else None},
            "speedup_median_of_ratios": float(np.median(garf / fast)) if len(ok) else None,
            "primaries_per_event_mean": {"real_heed": float(df.primaries_true.mean()), "fast": float(df.primaries_fast.mean())},
            "heed_primary_to_segment_median_mm": float(np.nanmedian(df.heed_primary_to_segment_median_mm)),
            "cluster_model": cm}
    (out / "bench.json").write_text(json.dumps(summ, indent=1))
    m_ = summ["median_s"]
    print(f"\nmedian per muon over {len(ok)} held-out events (both chains usable):")
    print(f"  Garfield++ chain : Heed {m_['garfield_heed']:.3g} s + avalanche {m_['garfield_avalanche']:.4g} s + ions->10 numbers "
          f"{1e3 * m_['ions_to_moments']:.3g} ms + K2A {1e3 * m_['k2a_on_garfield']:.3g} ms = {m_['chain_garfield_total']:.4g} s")
    print(f"  fast chain       : Poisson clusters {1e3 * m_['fast_primaries']:.3g} ms + LUT {1e3 * m_['fast_lut_to_moments']:.3g} ms "
          f"+ K2A {1e3 * m_['k2a_on_fast']:.3g} ms = {1e3 * m_['chain_fast_total']:.3g} ms")
    print(f"  speedup (median of per-event ratios): {summ['speedup_median_of_ratios']:.3g}x;  primaries/event real "
          f"{summ['primaries_per_event_mean']['real_heed']:.1f} vs fast {summ['primaries_per_event_mean']['fast']:.1f};  "
          f"Heed primary to Geant4 segment median {summ['heed_primary_to_segment_median_mm']:.3f} mm (frame check)")
    try:
        bench_plot(summ, out / "bench.png")
    except Exception as e:                                   # plotting is optional
        print(f"(no plot: {e})")


def bench_plot(s, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    m = s["median_s"]
    items = [("Garfield++: Heed primaries", m["garfield_heed"], "#4A525C"),
             ("Garfield++: microscopic avalanche", m["garfield_avalanche"], "#15191F"),
             ("ions → ten numbers", m["ions_to_moments"], "#8A9099"),
             ("K2A signal", m["k2a_on_garfield"], "#8A9099"),
             ("Poisson clusters (Heed surrogate)", m["fast_primaries"], "#E57A8A"),
             ("primary LUT → ten numbers", m["fast_lut_to_moments"], "#C8102E"),
             ("K2A signal", m["k2a_on_fast"], "#C8102E")]
    fig, ax = plt.subplots(figsize=(9.5, 4.6))
    y = np.array([8.0, 7.0, 6.0, 5.0, 3.0, 2.0, 1.0])            # Garfield++ chain above, fast chain below
    ax.barh(y, [v for _, v, _ in items], color=[c for *_, c in items], height=0.6)
    for yy, (lab, v, _) in zip(y, items):
        ax.text(v * 1.3, yy, f"{v:.3g} s" if v >= 1 else f"{1e3 * v:.3g} ms", va="center", fontsize=9)
    ax.set_yticks(y); ax.set_yticklabels([l for l, *_ in items], fontsize=9.5)
    vals = [v for _, v, _ in items if v and v > 0]
    ax.set_xscale("log"); ax.set_xlim(min(vals) / 3, max(vals) * 40)
    ax.set_xlabel("time per muon (median, s)", loc="right")
    ax.text(min(vals) / 2.6, 8.6, "today: Geant4 + Heed + Garfield++ avalanche + K2A", fontsize=9, color="#15191F", weight="bold")
    ax.text(min(vals) / 2.6, 3.6, "fast: Geant4 + Poisson clusters + primary LUT + K2A", fontsize=9, color="#C8102E", weight="bold")
    ax.set_ylim(0.4, 9.1)
    ax.tick_params(direction="in", which="both", top=True, right=True)
    gt, ft = m["chain_garfield_total"], m["chain_fast_total"]
    ax.set_title(f"Garfield++ chain {gt:.3g} s  vs  fast chain {1e3 * ft:.3g} ms per muon  "
                 f"(×{s['speedup_median_of_ratios']:.3g}, Geant4 excluded)", fontsize=10, loc="left")
    ax.text(0.99, 0.02, f"NA60+ Simulation, 2100 V, {s['events_both_usable']} held-out muons", transform=ax.transAxes,
            ha="right", fontsize=8.5, style="italic")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("extract"); b.add_argument("lut")
    b.add_argument("--holdout-fraction", type=float, default=0.2); b.add_argument("--holdout-list")
    b.add_argument("--no-fold", action="store_true"); b.add_argument("--du-bin", type=float, default=0.1)
    b.add_argument("--v-bin", type=float, default=0.2); b.add_argument("--min-records", type=int, default=20)
    b.add_argument("--max-start-wire", type=int, default=1)
    g = sp.add_parser("generate")
    g.add_argument("lut"); g.add_argument("extract"); g.add_argument("out")
    g.add_argument("--events", default="holdout"); g.add_argument("--seed", type=int, default=1)
    g.add_argument("--replicas", type=int, default=1); g.add_argument("--oracle", action="store_true")
    g.add_argument("--allow-train", action="store_true")
    v = sp.add_parser("validate")
    v.add_argument("lut"); v.add_argument("extract"); v.add_argument("gen"); v.add_argument("report")
    bn = sp.add_parser("bench")
    bn.add_argument("lut"); bn.add_argument("extract"); bn.add_argument("out")
    bn.add_argument("--k2a-bin", required=True); bn.add_argument("--kernel", required=True)
    bn.add_argument("--events", type=int, default=40); bn.add_argument("--repeat", type=int, default=5)
    bn.add_argument("--k2a-repeat", type=int, default=5); bn.add_argument("--seed", type=int, default=1)
    s = sp.add_parser("strips")
    s.add_argument("true"); s.add_argument("gen"); s.add_argument("report")
    a = ap.parse_args()
    {"build": cmd_build, "generate": cmd_generate, "validate": cmd_validate, "strips": cmd_strips, "bench": cmd_bench}[a.cmd](a)


if __name__ == "__main__":
    main()
