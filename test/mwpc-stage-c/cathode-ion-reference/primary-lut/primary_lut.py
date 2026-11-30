#!/usr/bin/env python3
"""2100 V primary LUT: per-start-cell avalanche records -> K2A cloud moments (no Garfield++ at run time).

Each archived Heed primary is one joint sample of (electron transport + avalanche) given its start point. The LUT keeps
those samples per start cell; for a new primary one sample is drawn and turned into the cloud's ten K2A numbers in the
event's strip frame. K2A itself is unchanged: the output is a moments CSV that k2a_strip_eval reads like any other.
The fast chain adds a primary-ionisation model (ionization.py): Poisson clusters along the Geant4 gas segment with the
archives' own Heed cluster rate (per beta*gamma bin), cluster sizes and electron displacements.

  build          EXTRACT LUT [--holdout-fraction 0.2 | --holdout-list FILE] [--no-fold] [--du-bin 0.1] [--v-bin 0.2]
                 [--min-records 20] [--max-start-wire 1] [--extra EXTRA_EXTRACT]   split by GENERATOR EVENT
                 --extra: records of the dedicated single-electron runs (extra_electrons.py) join the TRAINING pool;
                 the split, the held-out events and the ionisation model use the archive events only
  generate       LUT EXTRACT OUT [--events holdout|all|FILE] [--seed 1] [--replicas 1] [--oracle]
                 LUT draws for the REAL archived Heed primaries (tests the avalanche LUT alone)
  validate       LUT EXTRACT GEN REPORT                 generated vs true moments of the held-out events
  strips         TRUE_EVAL GEN_EVAL REPORT.json          strip observables from k2a_strip_eval outputs
  ionization     LUT EXTRACT REPORT [--historical-json F] [--historical-dir D] [--bootstrap 1000]
                 archive Heed ionisation (train / holdout / momentum bins) vs the historical calibration; electron
                 displacements; clusters spanning cells or wires
  validate-fast  LUT EXTRACT OUT --k2a-bin BIN --kernel KDIR [--replicas 3] [--events N] [--spread empirical,point]
                 COMPLETE fast chain (Geant4 segment -> Poisson clusters -> LUT -> unchanged K2A) vs held-out archives
  bench          LUT EXTRACT OUT --k2a-bin BIN --kernel KDIR [--events 40] [--s0-outcomes DIR ...]
                 speed per muon, three chains (Geant4 excluded): (1) Heed + Garfield++ avalanche + S0, (2) Heed +
                 Garfield++ avalanche + K2A, (3) Poisson clusters + primary LUT + K2A; measured times only

EXTRACT is the output of primary_lut_extract. Every output directory must not exist. Conventions (PrimaryRecords.hh):
k0 = rint(u0/3); du0 = u0 - 3 k0; dk = wire - k0; dw = cloud mean w - w0 [mm]; delay = T1 - t0 [ns];
D_U = 10 (w_cm + w_in_cm - tan*patch_shift_cm - pitch_cm*base_U).
Folding (default on): mirror in u: C1 -> -C1, S2 -> -S2, dk -> -dk; mirror in v: S1 -> -S1, S2 -> -S2, A -> -A.
All JSON outputs are strict (no NaN/Infinity; missing values are null).
"""
import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ionization as ION  # noqa: E402

VERSION = "primary-lut v2.1"
PITCH_WIRE_MM = 3.0
MOM_COLS = ["primary", "wire", "t_ns", "t_rms_ns", "N_fC", "r_eff_um", "D_U_mm", "D_V_mm", "C1", "S1", "C2", "S2", "A",
            "min_clearance_um", "base_U", "base_V", "t_raw_rms_ns", "rows"]
CLOUD_FIELDS = ["dk", "dw_mm", "delay_ns", "N_fC", "r_eff_um", "C1", "S1", "C2", "S2", "A", "min_clearance_um",
                "t_rms_ns", "t_raw_rms_ns", "rows"]
STATUS_GROUPS = {"r_eff_outside_radial_grid": ("R_EFF_BELOW_GRID", "R_EFF_ABOVE_GRID"),
                 "unsupported_anode": ("WIRE_NOT_IN_KERNEL",),
                 "strip_offset_outside_table": ("D_U_OUTSIDE_TABLE", "D_V_OUTSIDE_TABLE"),
                 "time_outside_window": ("T_NEGATIVE", "T_AFTER_WINDOW"),
                 "other_blocking": ("INPUT_BLOCKED", "NONFINITE_MOMENT", "NONPOSITIVE_CHARGE", "ENGINE_INDEX_ERROR",
                                    "SHIFT_UNDEFINED"),
                 "informational_near_tie": ("SHIFT_NEAR_TIE",)}
TP_NS = 100.0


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


def jsafe(x):
    """Strict JSON: NaN/Infinity -> null; numpy scalars/arrays -> python."""
    if isinstance(x, dict):
        return {str(k): jsafe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsafe(v) for v in x]
    if isinstance(x, np.ndarray):
        return [jsafe(v) for v in x.tolist()]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return float(x) if np.isfinite(x) else None
    return x


def jwrite(path, obj):
    Path(path).write_text(json.dumps(jsafe(obj), indent=1, allow_nan=False))


def finite(x):
    return isinstance(x, (int, float, np.integer, np.floating)) and np.isfinite(x)


def event_ids(extract_dir):
    ids = sorted(p.name[: -len(".primaries.csv")] for p in Path(extract_dir).glob("*.primaries.csv"))
    if not ids:
        die(f"no *.primaries.csv in {extract_dir}")
    return ids


def read_primaries(extract_dir, eid):
    d = pd.read_csv(Path(extract_dir) / f"{eid}.primaries.csv")
    d["event"] = eid
    return d


def read_frame(extract_dir, eid):
    return json.loads((Path(extract_dir) / f"{eid}.frame.json").read_text())


def read_event(extract_dir, eid):
    p = Path(extract_dir) / f"{eid}.event.json"
    return json.loads(p.read_text()) if p.exists() else None


def load_batch(extract_dir):
    p = Path(extract_dir) / "batch.json"
    if not p.exists():
        return {}
    return {e["id"]: e for e in json.loads(p.read_text())["events"] if e.get("status") == "OK"}


def segment(ev):
    """Geant4 gas segment in the archive's patch frame [mm]: u - 10 patch_shift_cm, v, w - w_in (as the ion records)."""
    ps = 10.0 * ev["patch_shift_cm"]
    p0 = np.array([ev["u_in_mm"] - ps, ev["v_in_mm"], 0.0])
    p1 = np.array([ev["u_out_mm"] - ps, ev["v_out_mm"], ev["w_out_mm"] - ev["w_in_mm"]])
    return p0, p1


def has_segment(ev):
    return ev is not None and all(finite(ev.get(k)) for k in
                                  ("u_in_mm", "v_in_mm", "w_in_mm", "u_out_mm", "v_out_mm", "w_out_mm", "patch_shift_cm"))


# --------------------------------------------------------------------------------------------------------- split
def group_key(ev, eid):
    """Generator event of a crossing (source|chunk|event): crossings of one generated event are kept together."""
    cid = (ev or {}).get("crossing_id")
    if isinstance(cid, str) and cid.count("|") >= 2:
        return "|".join(cid.split("|")[:3]), True
    return eid, False


def is_holdout(key, fraction):
    return int(hashlib.sha256(key.encode()).hexdigest()[:8], 16) % 10000 < round(10000 * fraction)


def make_split(extract_dir, ids, fraction, holdout_list=None):
    groups, have = {}, 0
    for e in ids:
        g, ok = group_key(read_event(extract_dir, e), e)
        groups[e] = g; have += ok
    if holdout_list:
        hold = set(Path(holdout_list).read_text().split())
        unknown = hold - set(ids)
        if unknown:
            die(f"holdout list names events not in the extraction: {sorted(unknown)[:5]}")
        straddle = {groups[e] for e in hold} & {groups[e] for e in ids if e not in hold}
        if straddle:
            die(f"holdout list splits generator events between training and holdout (leakage): {sorted(straddle)[:5]}")
    else:
        hold = {e for e in ids if is_holdout(groups[e], fraction)}
    train = [e for e in ids if e not in hold]
    info = {"unit": "generator event (source|chunk|event of crossing_id)" if have == len(ids) else
            f"generator event where a crossing_id exists ({have}/{len(ids)}), otherwise the event id",
            "mode": "list" if holdout_list else "hash", "fraction": fraction, "list": holdout_list,
            "n_train": len(train), "n_holdout": len(hold), "groups_total": len(set(groups.values())),
            "groups_holdout": len({groups[e] for e in hold})}
    return train, sorted(hold), info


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


# --------------------------------------------------------------------------------------------------- ionisation data
def heed_records(extract_dir, ids, batch, strict=True):
    """Ionisation records of events from their archives' Heed CSVs. Missing files are counted, inconsistencies fatal."""
    recs, missing = [], {}
    for e in ids:
        ev = read_event(extract_dir, e)
        if ev is None or e not in batch or not finite(ev.get("path_length_mm")):
            missing[e] = "no event.json / archive path / path length"; continue
        try:
            cl, pr = ION.read_event_heed(batch[e]["archive"], ev["crossing_id"], read_primaries(extract_dir, e))
        except ION.DataError as x:
            if str(x).startswith(("no unique", "truncated")) or "not in" in str(x) or not strict:
                missing[e] = str(x); continue
            die(f"{e}: {x}")
        r = ION.event_record(ev, cl, pr)
        r["event"] = e
        recs.append(r)
    return recs, missing


# -------------------------------------------------------------------------------------------------------------- build
def cmd_build(a):
    ids = event_ids(a.extract)
    train, hold, split = make_split(a.extract, ids, a.holdout_fraction, a.holdout_list)
    if not train or not hold:
        die("empty training or holdout set")
    out = new_dir(a.lut)
    grid = Grid(not a.no_fold, a.du_bin, a.v_bin)
    extra = []
    if a.extra:
        if Path(a.extra).resolve() == Path(a.extract).resolve():
            die("--extra must be a separate extraction")
        extra = event_ids(a.extra)
        if not all(e.startswith("extra_") for e in extra) or set(extra) & set(ids):
            die("--extra holds events that are not extra_* records or that are also archive events")
    rows = pd.concat([read_primaries(a.extract, e) for e in train] + [read_primaries(a.extra, e) for e in extra],
                     ignore_index=True)
    prim = rows.drop_duplicates(["event", "primary"])
    sel_prim = prim[np.abs(prim.k0) <= a.max_start_wire]
    n_excl = len(prim) - len(sel_prim)
    keys = set(zip(sel_prim.event, sel_prim.primary))
    rows = rows[[k in keys for k in zip(rows.event, rows.primary)]].copy()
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
    (out / "holdout_events.txt").write_text("\n".join(hold) + "\n")
    cov = pd.DataFrame({"cell": np.arange(ncell), "iu": np.arange(ncell) // grid.nv, "iv": np.arange(ncell) % grid.nv,
                        "own_records": own, "pool_radius": radius, "pool_records": np.diff(pool_start)})
    cov["du_lo_mm"] = grid.du_lo + cov.iu * grid.du_bin
    cov["v_lo_mm"] = grid.v_lo + cov.iv * grid.v_bin
    zero = np.bincount(recs.cell, weights=(n_cl == 0), minlength=ncell)
    cov["zero_ion_fraction_own"] = np.where(own > 0, zero / np.maximum(own, 1), np.nan)
    is_x = recs.event.str.startswith("extra_").to_numpy()
    cov["own_records_archive"] = np.bincount(recs.cell[~is_x], minlength=ncell)
    cov["own_records_extra"] = np.bincount(recs.cell[is_x], minlength=ncell)
    cov.to_csv(out / "coverage.csv", index=False)
    # primary-ionisation model of the fast chain, from the TRAINING events' own Heed records
    ion_meta = None
    batch = load_batch(a.extract)
    irecs, imiss = heed_records(a.extract, train, batch)
    if irecs:
        model = ION.IonizationModel.fit(irecs)
        model.save(out)
        ion_meta = {**model.meta, "lambda_bins_beta_gamma": model.lam_edges, "lambda_per_mm": model.lam,
                    "lambda_bin_clusters": model.lam_clusters, "lambda_bin_chord_mm": model.lam_length,
                    "training_events_without_heed_records": len(imiss)}
    meta = {"version": VERSION, "grid": grid.to_json(), "min_records": a.min_records, "max_start_wire": a.max_start_wire,
            "split": split, "records": int(len(recs)), "clouds": int(len(crec)), "zero_ion_records": int((n_cl == 0).sum()),
            "multi_cloud_records": int((n_cl > 1).sum()), "primaries_excluded_start_wire": int(n_excl),
            "cells": ncell, "cells_empty_own": int((own == 0).sum()), "cells_pooled": int((radius > 0).sum()),
            "max_pool_radius": int(radius.max()), "own_records_median": float(np.median(own)), "ionization": ion_meta,
            "records_archive": int((~is_x).sum()), "records_extra": int(is_x.sum()),
            "extra": None if not a.extra else {"extract": str(Path(a.extra).resolve()), "events": len(extra),
                                                "inputs_sha256": {e: sha256(Path(a.extra) / f"{e}.primaries.csv") for e in extra}},
            "inputs_sha256": {e: sha256(Path(a.extract) / f"{e}.primaries.csv") for e in train}}
    jwrite(out / "lut.json", meta)
    if a.extra:
        (out / "extra_events.txt").write_text("\n".join(extra) + "\n")
    print(f"PASS build: {len(recs)} records [{meta['records_archive']} archive + {meta['records_extra']} extra] "
          f"({meta['zero_ion_records']} without ions, {meta['multi_cloud_records']} "
          f"multi-wire), {len(crec)} clouds from {len(train)} training events; {len(hold)} held out "
          f"({split['groups_holdout']} of {split['groups_total']} generator events); {ncell} cells, median "
          f"{meta['own_records_median']:.0f} own records, {meta['cells_pooled']} pooled (max radius {meta['max_pool_radius']}); "
          + (f"ionisation model from {ion_meta['events']} events, lambda {ion_meta['lambda_global_per_mm']:.4g}/mm"
             if ion_meta else "NO ionisation model (no Heed cluster records next to the archives): fast chain unavailable"))


class LUT:
    def __init__(self, d):
        d = Path(d)
        self.meta = json.loads((d / "lut.json").read_text())
        self.grid = Grid.from_json(self.meta["grid"])
        z = np.load(d / "lut.npz")
        self.z = {k: z[k] for k in z.files}
        self.dir = d
        self.ion = ION.IonizationModel.load(d, self.meta["ionization"]) if self.meta.get("ionization") else None

    def holdout(self):
        return (self.dir / "holdout_events.txt").read_text().split()

    def train(self):
        return (self.dir / "train_events.txt").read_text().split()

    def draw_rec(self, du0, v0, rng):
        su, sv = fold_signs(np.array([du0]), np.array([v0]), self.grid.fold)
        su, sv = int(su[0]), int(sv[0])
        c = int(self.grid.cell(np.array([su * du0]), np.array([sv * v0]))[0])
        ps, pi = self.z["pool_start"], self.z["pool_idx"]
        return int(pi[ps[c] + rng.integers(ps[c + 1] - ps[c])]), su, sv

    def draw(self, du0, v0, rng):
        return self.clouds_of(*self.draw_rec(du0, v0, rng))

    def clouds_of(self, rec, su, sv):
        f, n = int(self.z["rec_first"][rec]), int(self.z["rec_n"][rec])
        return [apply_signs({k: self.z["cl_" + k][f + j] for k in CLOUD_FIELDS}, su, sv) for j in range(n)]


# ----------------------------------------------------------------------------------------------------------- generate
def moments_rows(prim_rows, frame, cloud_source, per_primary=None):
    """prim_rows: one row per primary (start); cloud_source(primary_row) -> list of physical-frame cloud dicts.
    per_primary (optional dict) receives primary -> list of (wire, delay_ns, N_fC) of its clouds."""
    tan, pitch_cm = frame["stereo_tan"], 0.1 * frame["strip_pitch_mm"]
    w_in_cm, ps = 0.1 * frame["w_in_mm"], frame["patch_shift_cm"]
    bu, bv = int(frame["base_U"]), int(frame["base_V"])
    out = []
    for p in prim_rows.itertuples(index=False):
        cs = cloud_source(p)
        if per_primary is not None:
            per_primary[int(p.primary)] = [(int(p.k0 + c["dk"]), float(c["delay_ns"]), float(c["N_fC"])) for c in cs]
        for c in cs:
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


def rng_for(*parts):
    return np.random.Generator(np.random.PCG64(int(hashlib.sha256("|".join(map(str, parts)).encode()).hexdigest()[:16], 16)))


def cmd_generate(a):
    lut = LUT(a.lut)
    if a.events == "holdout":
        ids = lut.holdout()
    elif a.events == "all":
        ids = event_ids(a.extract)
    else:
        ids = Path(a.events).read_text().split()
    if not a.oracle and (set(ids) & set(lut.train())) and not a.allow_train:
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
            jwrite(out / f"{eid}.frame.json", frame)
            summary["events"][eid] = {"primaries": int(len(prims)), "clouds": int(len(m))}
            continue
        for rep in range(a.replicas):
            rng = rng_for(a.seed, eid, rep)
            m = moments_rows(prims, frame, lambda p: lut.draw(p.du0_mm, p.v0_mm, rng))
            name = f"{eid}.moments.csv" if a.replicas == 1 else f"{eid}.r{rep:03d}.moments.csv"
            write_moments(m, out / name)
            summary["events"].setdefault(eid, {"primaries": int(len(prims)), "clouds": []})["clouds"].append(int(len(m)))
        jwrite(out / f"{eid}.frame.json", frame)
    jwrite(out / "generate.json", summary)
    print(f"PASS generate: {len(ids)} events{' (ORACLE: true records)' if a.oracle else ''} -> {out}")


# ----------------------------------------------------------------------------------------------------- comparisons
def event_summary(m):
    """Per-event aggregates of a moments table (K2A inputs); None for an event without charge."""
    q = m.N_fC.to_numpy()
    tot = q.sum()
    if not len(m) or tot <= 0:
        return None
    wq = m.groupby("wire").N_fC.sum().sort_values(ascending=False)
    t = m.t_ns.to_numpy()
    tm = np.sum(q * t) / tot
    return {"charge_fC": tot, "clouds": len(m), "wires_hit": int((wq > 0).sum()),
            "main_wire_frac": wq.iloc[0] / tot, "second_wire_frac": (wq.iloc[1] / tot) if len(wq) > 1 else 0.0,
            "frac_off_main_wire": 1.0 - wq.iloc[0] / tot, "A_event": np.sum(q * m.A) / tot,
            "S1_event": np.sum(q * m.S1) / tot, "t_spread_ns": float(np.sqrt(np.sum(q * (t - tm) ** 2) / tot)),
            "D_U_rms_mm": float(np.sqrt(np.sum(q * (m.D_U_mm - np.sum(q * m.D_U_mm) / tot) ** 2) / tot)),
            "max_cloud_frac": q.max() / tot}


def ks(a, b):
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    if len(a) == 0 or len(b) == 0:
        return None
    x = np.r_[a, b]
    return float(np.max(np.abs(np.searchsorted(a, x, "right") / len(a) - np.searchsorted(b, x, "right") / len(b))))


def compare(true, gen, name):
    t, g = np.asarray(true, float), np.asarray(gen, float)
    t, g = t[np.isfinite(t)], g[np.isfinite(g)]
    qs = [5, 25, 50, 75, 95]
    pct = lambda x, q: float(np.percentile(x, q)) if len(x) else None
    return {"quantity": name, "n_true": len(t), "n_gen": len(g),
            "mean_true": float(np.mean(t)) if len(t) else None, "mean_gen": float(np.mean(g)) if len(g) else None,
            "rms_true": float(np.std(t)) if len(t) else None, "rms_gen": float(np.std(g)) if len(g) else None,
            **{f"q{q}_true": pct(t, q) for q in qs}, **{f"q{q}_gen": pct(g, q) for q in qs},
            "ks": ks(t, g), "ks_crit_95": float(1.36 * np.sqrt((len(t) + len(g)) / (len(t) * len(g)))) if len(t) and len(g) else None}


def cmd_validate(a):
    lut = LUT(a.lut)
    hold = lut.holdout()
    gdir = Path(a.gen)
    out = new_dir(a.report)
    tc, gc, te, ge, missing, empty = [], [], [], [], [], {"true": 0, "gen": 0}
    for eid in hold:
        tm = Path(a.extract) / f"{eid}.moments.csv"
        gens = sorted(gdir.glob(f"{eid}.moments.csv")) + sorted(gdir.glob(f"{eid}.r*.moments.csv"))
        if not tm.exists() or not gens:
            missing.append(eid)
            continue
        t = pd.read_csv(tm)
        tc.append(t.assign(event=eid))
        s = event_summary(t)
        if s:
            te.append({"event": eid, **s})
        else:
            empty["true"] += 1
        for gpath in gens:
            g = pd.read_csv(gpath)
            gc.append(g.assign(event=eid))
            s = event_summary(g)
            if s:
                ge.append({"event": eid, **s})
            else:
                empty["gen"] += 1
    if not tc or not te or not ge:
        die("no held-out event with both true and generated charge")
    T, G = pd.concat(tc), pd.concat(gc)
    TE, GE = pd.DataFrame(te), pd.DataFrame(ge)
    res = []
    for k in ["N_fC", "t_ns", "r_eff_um", "C1", "S1", "C2", "S2", "A", "min_clearance_um"]:
        res.append({"level": "cloud", **compare(T[k], G[k], k)})
    for k in ["charge_fC", "clouds", "wires_hit", "main_wire_frac", "second_wire_frac", "A_event", "S1_event", "t_spread_ns",
              "D_U_rms_mm", "max_cloud_frac"]:
        res.append({"level": "event", **compare(TE[k], GE[k], k)})
    rep = pd.DataFrame(res)
    rep.to_csv(out / "comparison.csv", index=False)
    TE.to_csv(out / "events_true.csv", index=False)
    GE.to_csv(out / "events_generated.csv", index=False)
    flagged = rep[(rep.ks.astype(float) > rep.ks_crit_95.astype(float))].quantity.tolist()
    summ = {"version": VERSION, "scope": "avalanche LUT alone: REAL archived Heed primaries, LUT draws (not the fast chain)",
            "lut": str(lut.dir), "gen": str(gdir), "holdout_events": len(hold), "used": len(tc), "missing": missing,
            "events_without_charge": empty, "clouds_true": int(len(T)), "clouds_generated": int(len(G)),
            "ks_above_95pct_critical": flagged,
            "note": "KS critical values assume independent entries; replicas of the same events are correlated, so treat "
                    "them as a screening flag, not a test. Compare means/RMS/quantiles in comparison.csv."}
    jwrite(out / "validate.json", summ)
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(rep[["level", "quantity", "mean_true", "mean_gen", "rms_true", "rms_gen", "q50_true", "q50_gen", "ks", "ks_crit_95"]]
              .to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print(f"{'PASS' if not missing else 'DONE'} validate: {len(tc)} held-out events, {len(T)} true / {len(G)} generated clouds; "
          f"KS screening flags: {flagged or 'none'}")


# ------------------------------------------------------------------------------------------------ K2A and observables
def run_k2a(binary, kernel, moments, out, repeat):
    """The unchanged compiled evaluator. Timing split: kernel load (+verify, skipped), cold and warm evaluation, process wall."""
    t0 = time.perf_counter()
    r = subprocess.run([str(binary), "--kernel", str(kernel), "--no-verify", "--moments", str(moments), "--out", str(out),
                        "--repeat", str(repeat)], capture_output=True, text=True)
    wall = time.perf_counter() - t0
    res = Path(out) / "result.json"
    if not res.exists():
        return {"ran": False, "exit": r.returncode, "status": f"NO_RESULT(exit {r.returncode})", "usable": False,
                "process_wall_s": wall}
    j = json.loads(res.read_text())
    t = j.get("timing", {})
    cold, warm = t.get("evaluate_cold_s"), t.get("evaluate_warm_median_s")
    load, ver = t.get("kernel_load_s") or 0.0, t.get("kernel_verify_s") or 0.0
    evals = (cold or 0.0) + max(0, (t.get("repeat") or 1) - 1) * (warm or cold or 0.0)
    return {"ran": True, "exit": r.returncode, "status": j.get("status_names"), "usable": bool(j.get("usable")),
            "kernel_load_s": load, "kernel_verify_s": ver, "evaluate_cold_s": cold,
            "evaluate_warm_s": warm if warm is not None else cold, "process_wall_s": wall,
            "process_other_s_approx": wall - load - ver - evals,
            "cloud_charge_fC": j.get("cloud_charge_fC"), "blocked_charge_fC": j.get("blocked_charge_fC"),
            "U_fC": j.get("window_ion_charge_U_fC"), "V_fC": j.get("window_ion_charge_V_fC"), "dir": str(out)}


def domain_charge(eval_dir):
    """Charge per K2A status group from the evaluator's own clouds.csv (no re-implementation of the checks)."""
    p = Path(eval_dir) / "clouds.csv"
    if not p.exists():
        return None
    c = pd.read_csv(p)
    tot = float(c.N_fC.sum())
    out = {"total_fC": tot}
    names = c.status_names.fillna("").astype(str)
    for g, flags in STATUS_GROUPS.items():
        m = names.apply(lambda s: any(f in s.split("|") for f in flags))
        out[g + "_fC"] = float(c.N_fC[m].sum())
    blocking = ~names.isin(["OK", "SHIFT_NEAR_TIE"])
    out["blocked_fC"] = float(c.N_fC[blocking].sum())
    return out


def shaper(dt):
    tau = TP_NS / 3.0
    t = np.arange(0, 12 * TP_NS, dt)
    h = (t / tau) ** 3 * np.exp(-t / tau)
    return h / h.max()


def strip_observables(eval_dir):
    """Integrated charge per strip, U/V totals and ratio, charge centroid; CR-RC^3 Tp 100 ns stand-in shaping of
    (ion + electron) current: lead amplitude, strips >= 5 %/10 % of the lead peak, lead strip, t at 10 % of lead."""
    d = Path(eval_dir)
    if not (d / "replay" / "waveforms.csv").exists() or not (d / "prompt" / "prompt_waveforms.csv").exists():
        return None
    w = pd.read_csv(d / "replay" / "waveforms.csv")
    p = pd.read_csv(d / "prompt" / "prompt_waveforms.csv")
    t = w["time_center_ns"].to_numpy()
    dt = float(np.median(np.diff(t)))
    h = shaper(dt)
    out = {}
    for plane in ("U", "V"):
        cols = [c for c in w.columns if c.startswith(plane + "_")]
        if not cols:
            return None
        idx = np.array([int(c.split("_", 1)[1]) for c in cols])
        cur = np.array([w[c].to_numpy() + (p[c].to_numpy() if c in p else 0.0) for c in cols])
        q = cur.sum(1) * dt
        sh = np.array([np.convolve(x, h)[: len(x)] * dt for x in cur])
        peak = sh.max(1)
        lead = int(np.argmax(peak))
        lp = peak[lead]
        tot = q.sum()
        y = sh[lead]
        k = int(np.argmax(y >= 0.1 * lp)) if lp > 0 else 0
        t10 = float(t[k - 1] + (0.1 * lp - y[k - 1]) / (y[k] - y[k - 1]) * dt) if k > 0 and y[k] != y[k - 1] else float(t[k])
        out[plane] = {"charge_fC": float(tot), "centroid_strip": float(np.sum(q * idx) / tot) if tot else None,
                      "lead_strip": int(idx[lead]), "lead_peak": float(lp), "lead_frac": float(q.max() / tot) if tot else None,
                      "n_strips_ge_10pct": int((peak >= 0.1 * lp).sum()), "n_strips_ge_5pct": int((peak >= 0.05 * lp).sum()),
                      "t_lead_10pct_ns": t10}
    out["UV_ratio"] = out["U"]["charge_fC"] / out["V"]["charge_fC"] if out["V"]["charge_fC"] else None
    return out


def flat_obs(prefix, so):
    if not so:
        return {}
    r = {f"{prefix}UV_ratio": so["UV_ratio"]}
    for pl in "UV":
        for k, v in so[pl].items():
            r[f"{prefix}{pl}_{k}"] = v
    return r


def same_cluster_pairs(per_primary, cluster_of):
    """P(two electrons of one cluster are collected on the same wire) and RMS of their delay differences."""
    same, tot, dts = 0, 0, []
    groups = {}
    for p, c in cluster_of.items():
        if c >= 0 and per_primary.get(p):
            groups.setdefault(c, []).append(per_primary[p][0])          # dominant cloud of each primary
    for c, lst in groups.items():
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                tot += 1; same += lst[i][0] == lst[j][0]; dts.append(lst[i][1] - lst[j][1])
    return {"same_cluster_pairs": tot, "same_cluster_same_wire_frac": same / tot if tot else None,
            "same_cluster_delay_diff_rms_ns": float(np.sqrt(np.mean(np.square(dts)))) if dts else None}


def true_per_primary(rows):
    pp, cof = {}, {}
    for p, g in rows.groupby("primary"):
        g = g.sort_values("cloud_rank")
        cof[int(p)] = int(g.cluster.iloc[0])
        pp[int(p)] = [(int(r.wire), float(r.delay_ns), float(r.N_fC)) for r in g.itertuples() if r.n_clouds > 0]
    return pp, cof


def ion_obs_true(cl, ev):
    s, k = cl.n_original.to_numpy(), cl.n_accepted.to_numpy()
    L = float(ev["path_length_mm"])
    return {"n_clusters": len(cl), "clusters_per_mm": len(cl) / L, "electrons_original": int(s.sum()), "electrons_kept": int(k.sum()),
            "electrons_kept_per_mm": k.sum() / L, "max_cluster_original": int(s.max()) if len(s) else 0,
            "clusters_ge10_original": int((s >= 10).sum()), "mean_kept_per_cluster_nonzero": float(k[k > 0].mean()) if (k > 0).any() else None}


def ion_obs_fast(st, L):
    s, so = st["cluster_sizes_kept"], st["cluster_sizes_original"]
    return {"n_clusters": st["clusters"], "clusters_per_mm": st["clusters"] / L, "electrons_original": st["electrons_original"],
            "electrons_kept": st["electrons_kept"], "electrons_kept_per_mm": st["electrons_kept"] / L,
            "max_cluster_original": int(so.max()) if len(so) else 0, "clusters_ge10_original": int((so >= 10).sum()),
            "mean_kept_per_cluster_nonzero": float(s[s > 0].mean()) if (s > 0).any() else None}


def avalanche_obs(per_primary, n_primaries, m):
    zero = sum(1 for v in per_primary.values() if not v)
    e = event_summary(m) or {}
    return {"primaries": n_primaries, "zero_ion_fraction": zero / n_primaries if n_primaries else None,
            **{f"m_{k}": v for k, v in e.items()}}


# --------------------------------------------------------------------------------------------------------- ionization
def cmd_ionization(a):
    lut = LUT(a.lut)
    out = new_dir(a.report)
    batch = load_batch(a.extract)
    hist = json.loads(Path(a.historical_json).read_text())
    sets = {}
    for name, ids in (("train", lut.train()), ("holdout", lut.holdout())):
        recs, miss = heed_records(a.extract, ids, batch)
        sets[name] = (recs, miss)
    allr = sets["train"][0] + sets["holdout"][0]
    if not allr:
        die("no Heed cluster records found next to the archives (microscopic_heed_clusters.csv)")
    rep = {"version": VERSION, "historical_reference": a.historical_json,
           "definitions": {
               "lambda_per_mm": "counted clusters / Geant4 chord length; counted = clusters on the chord (generator rule), "
                                "including clusters whose electrons all left the gas (n_accepted = 0)",
               "K": "n_original - 1 (all conduction electrons of the cluster, before the |v| < 3 mm gas cut)",
               "electron_var_over_mean_compound_poisson": "E[n^2]/E[n] of the cluster sizes = per-track electron variance/mean "
                                                          "for Poisson clusters, independent of the path length",
               "cluster_dispersion_var_over_mean": "sum (N - mu)^2 / sum mu over events, mu = lambda(beta*gamma bin) L "
                                                   "(1 for Poisson; a single global lambda would inflate it for mixed momenta)",
               "errors": f"bootstrap over events, {a.bootstrap} resamples (archive side only)"}}
    for name, recs in (("all", allr), ("train", sets["train"][0]), ("holdout", sets["holdout"][0])):
        if recs:
            b, e = ION.bootstrap(recs, B=a.bootstrap)
            rep[f"archive_{name}"] = {"value": b, "bootstrap_sigma": e}
    rep["missing_heed_records"] = {k: v[1] for k, v in sets.items()}
    b, e = rep["archive_all"]["value"], rep["archive_all"]["bootstrap_sigma"]
    rep["compare_all_vs_historical_20k"] = ION.compare_to_historical(b, e, hist)
    bg = np.array([r["bg"] for r in allr])
    hi = [r for r in allr if r["bg"] >= 50]
    if len(hi) >= 20:
        bh, eh = ION.bootstrap(hi, B=a.bootstrap)
        rep["archive_beta_gamma_ge_50"] = {"value": bh, "bootstrap_sigma": eh, "events": len(hi)}
        rep["compare_beta_gamma_ge_50_vs_historical_20k"] = ION.compare_to_historical(bh, eh, hist)
    rows = []
    for lo, hi_ in zip(ION.BG_EDGES[:-1], ION.BG_EDGES[1:]):
        rr = [r for r in allr if lo <= r["bg"] < hi_]
        if rr:
            n = sum(r["n_clusters"] for r in rr); L = sum(r["L"] for r in rr)
            rows.append({"beta_gamma_lo": lo, "beta_gamma_hi": hi_, "events": len(rr), "clusters": n, "chord_mm": L,
                         "lambda_per_mm": n / L, "lambda_poisson_sigma": np.sqrt(n) / L,
                         "electrons_original_per_mm": sum(r["sizes"].sum() for r in rr) / L})
    rep["lambda_vs_beta_gamma"] = rows
    if a.historical_dir:
        hd = Path(a.historical_dir)
        hrecs = ION.historical_from_csv(hd / "heed_2p4_clusters.csv", hd / "heed_2p4_tracks.csv", 5.9)
        hb, he = ION.bootstrap(hrecs, B=min(a.bootstrap, 200))
        rep["historical_recomputed_from_csv"] = {"value": hb, "bootstrap_sigma": he, "dir": str(hd)}
    rep["displacement_from_cluster_point"] = ION.displacement_stats(allr)
    ex = pd.concat([read_primaries(a.extract, r["event"]) for r in allr], ignore_index=True)
    rep["clusters_spanning_cells_or_wires"] = ION.cluster_cell_spread(ex)
    rep["notes"] = [
        "historical 20k library: 10 GeV/c mu- at normal incidence, sampled path 5.9 mm (not 6.0 mm), every GetCluster counted; "
        "archive: Geant4 muon momenta and chords, clusters clipped to the chord; same gas (Ar/CO2 70:30, 293.15 K, 760 Torr) "
        "and Heed options (EnableDeltaElectronTransport); lambda depends on beta*gamma (relativistic rise), so compare "
        "archive_beta_gamma_ge_50 (closest to beta*gamma 95) as well as the full sample",
        "z values use the archive bootstrap only; the historical statistical error on lambda is ~0.15 % (438,898 clusters)",
        f"beta*gamma of the archive sample: median {float(np.median(bg)):.0f}, 5-95 % {float(np.percentile(bg, 5)):.0f}-"
        f"{float(np.percentile(bg, 95)):.0f}"]
    jwrite(out / "ionization_report.json", rep)
    lines = ["# Primary ionisation: 2100 V archives vs historical Heed calibration", "",
             "| quantity | archive (all) | ± boot | historical 20k | rel. diff | z |", "|---|---|---|---|---|---|"]
    fm = lambda x, n=4: "–" if x is None else (f"{x:.{n}g}" if isinstance(x, float) else str(x))
    for r in rep["compare_all_vs_historical_20k"]:
        lines.append(f"| {r['quantity']} | {fm(r['archive'])} | {fm(r['archive_err'], 2)} | {fm(r['historical'])} | "
                     f"{fm(r['rel_diff'], 3)} | {fm(r['z_archive_err_only'], 3)} |")
    if "compare_beta_gamma_ge_50_vs_historical_20k" in rep:
        lines += ["", f"Momentum-matched subset (beta*gamma >= 50, {rep['archive_beta_gamma_ge_50']['events']} events):", "",
                  "| quantity | archive | ± boot | historical | rel. diff | z |", "|---|---|---|---|---|---|"]
        for r in rep["compare_beta_gamma_ge_50_vs_historical_20k"]:
            lines.append(f"| {r['quantity']} | {fm(r['archive'])} | {fm(r['archive_err'], 2)} | {fm(r['historical'])} | "
                         f"{fm(r['rel_diff'], 3)} | {fm(r['z_archive_err_only'], 3)} |")
    lines += ["", "lambda vs beta*gamma:", "", "| beta*gamma | events | clusters | lambda/mm | ± |", "|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['beta_gamma_lo']:g}-{r['beta_gamma_hi']:g} | {r['events']} | {r['clusters']} | "
                     f"{r['lambda_per_mm']:.4f} | {r['lambda_poisson_sigma']:.4f} |")
    lines += ["", "Displacement of Heed electrons from their cluster point: " + json.dumps(jsafe(rep["displacement_from_cluster_point"])),
              "", "Clusters spanning start cells / wires: " + json.dumps(jsafe(rep["clusters_spanning_cells_or_wires"]))]
    (out / "ionization_report.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


# ------------------------------------------------------------------------------------------------------ validate-fast
NO_K2A = {"usable": None, "status": "not_run (--no-k2a)", "dir": ""}


def cmd_validate_fast(a):
    """Complete fast chain vs held-out archives. With --no-k2a: ion-cloud level only (no kernel, no evaluator)."""
    if not a.no_k2a and not (a.k2a_bin and a.kernel):
        die("validate-fast needs --k2a-bin and --kernel, or --no-k2a for the ion-cloud-level comparison only")
    lut = LUT(a.lut)
    if lut.ion is None:
        die("LUT has no ionisation model (no Heed cluster records were found at build time)")
    batch = load_batch(a.extract)
    ids = lut.holdout()[: a.events] if a.events else lut.holdout()
    spreads = [s for s in a.spread.split(",") if s]
    for s in spreads:
        if s not in ("empirical", "point"):
            die(f"unknown --spread {s}")
    out = new_dir(a.out)
    rows, skipped, frame_failed = [], {}, []
    for eid in ids:
        ev, frame = read_event(a.extract, eid), read_frame(a.extract, eid)
        if not has_segment(ev) or eid not in batch or not finite(ev.get("momentum_GeV")):
            skipped[eid] = "no Geant4 segment / archive / momentum"; continue
        try:
            cl, pr = ION.read_event_heed(batch[eid]["archive"], ev["crossing_id"], read_primaries(a.extract, eid))
        except ION.DataError as x:
            skipped[eid] = str(x); continue
        p0, p1 = segment(ev)
        L = float(np.linalg.norm(p1 - p0))
        bg = ION.beta_gamma(ev)
        trows = read_primaries(a.extract, eid)
        fc = frame_check(trows, ev)
        if fc is None or fc > a.frame_tol_mm:
            frame_failed.append((eid, fc))
        tprims = trows.drop_duplicates("primary")
        tpp, tcof = true_per_primary(trows)
        tm = pd.read_csv(Path(a.extract) / f"{eid}.moments.csv")
        kt = NO_K2A if a.no_k2a else run_k2a(a.k2a_bin, a.kernel, Path(a.extract) / f"{eid}.moments.csv",
                                             out / "k2a" / "true" / eid, 1)
        base = {"event": eid, "beta_gamma": bg, "chord_mm": L, "frame_check_median_mm": fc}
        rows.append({**base, "variant": "true", "replica": -1, **ion_obs_true(cl, ev), **avalanche_obs(tpp, len(tprims), tm),
                     **same_cluster_pairs(tpp, tcof), "k2a_usable": kt["usable"], "k2a_status": kt["status"],
                     **{f"dom_{k}": v for k, v in (domain_charge(kt.get("dir", "")) or {}).items()},
                     **flat_obs("", strip_observables(kt["dir"]) if kt["usable"] else None)})
        variants = [("fast_" + s, s) for s in spreads] + [("lut_real_heed", None)]
        for vname, spread in variants:
            for rep in range(a.replicas):
                rng = rng_for(a.seed, eid, vname, rep)
                pp = {}
                if spread is None:                                    # real Heed primaries + LUT (avalanche LUT alone)
                    prims = tprims.sort_values("primary")
                    cof = {int(r.primary): int(r.cluster) for r in prims.itertuples()}
                    ion = ion_obs_true(cl, ev)
                else:
                    prims, st = lut.ion.generate(p0, p1, bg, rng, spread)
                    cof = {int(r.primary): int(r.cluster) for r in prims.itertuples()}
                    ion = ion_obs_fast(st, L)
                m = moments_rows(prims, frame, lambda p: lut.draw(p.du0_mm, p.v0_mm, rng), pp)
                mp = out / "moments" / vname / f"{eid}.r{rep:03d}.moments.csv"
                mp.parent.mkdir(parents=True, exist_ok=True)
                write_moments(m, mp)
                kg = NO_K2A if a.no_k2a else run_k2a(a.k2a_bin, a.kernel, mp, out / "k2a" / vname / f"{eid}.r{rep:03d}", 1)
                rows.append({**base, "variant": vname, "replica": rep, **ion, **avalanche_obs(pp, len(prims), m),
                             **same_cluster_pairs(pp, cof), "k2a_usable": kg["usable"], "k2a_status": kg["status"],
                             **{f"dom_{k}": v for k, v in (domain_charge(kg.get("dir", "")) or {}).items()},
                             **flat_obs("", strip_observables(kg["dir"]) if kg["usable"] else None)})
        print(f"{eid}: done ({len(variants)} variants x {a.replicas} replicas)", flush=True)
    if not rows:
        die("no held-out event could be processed: " + json.dumps(skipped)[:500])
    df = pd.DataFrame(rows)
    df.to_csv(out / "fast_chain_events.csv", index=False)
    rep = summarize_fast(df, a.bootstrap)
    rep.update({"version": VERSION, "lut": str(lut.dir), "kernel": None if a.no_k2a else str(a.kernel),
                "level": "ion clouds only (--no-k2a): no strip observables, no K2A domain" if a.no_k2a else
                         "ion clouds + unchanged K2A strip response", "events_attempted": len(ids),
                "events_used": int(df[df.variant == "true"].event.nunique()), "skipped": skipped, "replicas": a.replicas,
                "spreads": spreads, "scope": "COMPLETE fast chain (Geant4 segment -> Poisson clusters -> primary LUT -> K2A) "
                                             "vs held-out real Heed + Garfield++ archives; lut_real_heed isolates the LUT"})
    rep["frame_check"] = {"tolerance_mm": a.frame_tol_mm, "failed_events": frame_failed}
    jwrite(out / "validate_fast.json", rep)
    print_fast(rep)
    if frame_failed:
        die(f"FRAME CHECK FAILED for {len(frame_failed)} events: {frame_failed[:5]} (results written but not valid)")


FAST_QUANTITIES = ["n_clusters", "clusters_per_mm", "electrons_kept", "electrons_kept_per_mm", "mean_kept_per_cluster_nonzero",
                   "zero_ion_fraction", "m_clouds", "m_charge_fC", "m_wires_hit", "m_main_wire_frac", "m_second_wire_frac",
                   "m_t_spread_ns", "m_A_event", "same_cluster_same_wire_frac", "same_cluster_delay_diff_rms_ns",
                   "U_charge_fC", "V_charge_fC", "UV_ratio", "U_lead_peak", "V_lead_peak", "U_n_strips_ge_10pct",
                   "V_n_strips_ge_10pct", "U_n_strips_ge_5pct", "V_n_strips_ge_5pct", "U_lead_frac", "V_lead_frac",
                   "U_t_lead_10pct_ns", "V_t_lead_10pct_ns"]


def summarize_fast(df, B):
    """Per variant vs true: distributions, event-paired mean difference with bootstrap sigma, and a true-vs-true baseline
    (two random halves of the held-out events) for the natural sample-to-sample spread."""
    rng = np.random.default_rng(11)
    tru = df[df.variant == "true"].set_index("event")
    ev = tru.index.to_numpy()
    out = {"comparisons": {}, "domain": {}, "k2a_usable_fraction": {}}
    half = rng.permutation(len(ev))[: len(ev) // 2]
    hA, hB = set(ev[half]), set(ev) - set(ev[half])
    for v, g in df.groupby("variant"):
        if g.k2a_usable.isna().all():                              # --no-k2a: nothing evaluated, nothing to report
            out["domain"][v] = {"events": int(g.event.nunique()), "evaluations": 0, "k2a": "not run"}
            out["k2a_usable_fraction"][v] = None
        else:
            tot = g.get("dom_total_fC", pd.Series(dtype=float)).sum()
            out["domain"][v] = {"events": int(g.event.nunique()), "evaluations": int(len(g)),
                                "evaluations_blocked_fraction": float(1 - g.k2a_usable.astype(float).mean()),
                                **{k[4:-3] + "_charge_fraction": (float(g[k].sum() / tot) if tot else None)
                                   for k in g.columns if k.startswith("dom_") and k.endswith("_fC") and k != "dom_total_fC"}}
            out["k2a_usable_fraction"][v] = float(g.k2a_usable.astype(float).mean())
        if v == "true":
            continue
        rows = []
        gm = g.groupby("event").mean(numeric_only=True)
        for q in FAST_QUANTITIES:
            if q not in g or q not in tru:
                continue
            c = compare(tru[q], g[q], q)
            common = gm.index.intersection(tru.index)
            d = (gm.loc[common, q] - tru.loc[common, q]).astype(float).to_numpy()
            d = d[np.isfinite(d)]
            if len(d) >= 2:
                bs = [np.mean(d[rng.integers(len(d), size=len(d))]) for _ in range(B)]
                c["paired_mean_diff"] = float(np.mean(d)); c["paired_mean_diff_sigma"] = float(np.std(bs))
                c["z"] = c["paired_mean_diff"] / c["paired_mean_diff_sigma"] if c["paired_mean_diff_sigma"] > 0 else None
            ta, tb = tru.loc[[e for e in ev if e in hA], q].astype(float), tru.loc[[e for e in ev if e in hB], q].astype(float)
            c["baseline_true_half_A_minus_B_mean"] = float(np.nanmean(ta) - np.nanmean(tb)) if len(ta) and len(tb) else None
            c["baseline_ks_true_half_A_vs_B"] = ks(ta[np.isfinite(ta)], tb[np.isfinite(tb)])
            rows.append(c)
        out["comparisons"][v] = rows
    return out


def print_fast(rep):
    for v, rows in rep["comparisons"].items():
        uf = lambda x: "not run" if x is None else f"{x:.3f}"
        print(f"\n== {v} vs held-out archives (usable K2A fraction {uf(rep['k2a_usable_fraction'][v])}; "
              f"true {uf(rep['k2a_usable_fraction'].get('true'))})")
        for r in rows:
            f = lambda x: "–" if x is None else f"{x:.4g}"
            print(f"  {r['quantity']:<32s} true {f(r['mean_true']):>9s}  gen {f(r['mean_gen']):>9s}  z {f(r.get('z')):>7s}  "
                  f"KS {f(r['ks']):>6s} (true-vs-true baseline KS {f(r.get('baseline_ks_true_half_A_vs_B'))})")
    print("\nK2A domain (charge fractions by evaluator status):")
    for v, d in rep["domain"].items():
        print(f"  {v}: " + ", ".join(f"{k}={'–' if x is None else (f'{x:.3g}' if isinstance(x, (int, float)) else x)}"
                                     for k, x in d.items()))


# -------------------------------------------------------------------------------------------------------------- bench
def muon_timing(archive_root_file, crossing_id):
    f = ION.archive_files(archive_root_file)["timing"]
    if f is None:
        return None
    t = pd.read_csv(f)
    row = t[t.crossing_id == crossing_id]
    if len(row) != 1:
        return None
    r = row.iloc[0]
    return {"heed_s": float(r.heed_wall_seconds), "avalanche_s": float(r.garfield_and_output_wall_seconds),
            "muon_total_s": float(r.muon_total_wall_seconds), "heed_primaries": int(r.n_Heed_primaries)}


def s0_outcomes(dirs):
    """Measured S0 and K2A timings per slot from k2a validation outputs (muons/muon_NNNN/outcome.json)."""
    out = {}
    for d in dirs or []:
        for f in sorted(Path(d).glob("muons/muon_*/outcome.json")):
            try:
                j = json.loads(f.read_text())
            except ValueError:
                continue
            rt = j.get("runtime") or {}
            S, K = rt.get("S0") or {}, rt.get("K2A") or {}
            slot = f.parent.name
            if finite(S.get("total_T1_single_pass")):
                out[slot] = {"s0_T1_s": S["total_T1_single_pass"], "s0_T0_s": S.get("total_T0_single_pass"),
                             "k2a_moments_s": K.get("moments_construction_min"), "k2a_archive_io_s": K.get("archive_io_read_validate_min"),
                             "k2a_eval_warm_s": K.get("response_eval_warm_median"), "source": str(f)}
    return out


def frame_check(trows, ev):
    """Median over Heed clusters of the median distance of its electrons from the Geant4 chord (patch frame)."""
    p0, p1 = segment(ev)
    tp = trows.drop_duplicates("primary")
    if not len(tp):
        return None
    X = np.c_[tp.u0_mm, tp.v0_mm, tp.w0_mm]
    dv = p1 - p0
    s = np.clip((X - p0) @ dv / max(dv @ dv, 1e-300), 0, 1)
    dist = np.linalg.norm(X - (p0 + s[:, None] * dv), axis=1)
    per = pd.Series(dist).groupby(tp.cluster.to_numpy()).median()
    return float(per.median())


def cmd_bench(a):
    lut = LUT(a.lut)
    if lut.ion is None:
        die("LUT has no ionisation model (no Heed cluster records were found at build time)")
    batch = load_batch(a.extract)
    if not batch:
        die("extraction has no batch.json with archive paths")
    s0 = s0_outcomes(a.s0_outcomes)
    hold = lut.holdout()
    sel = hold[: a.events]
    extra = [e for e in sorted(s0) if e not in sel and e in batch]
    ids = sel + extra
    out = new_dir(a.out)
    rows = []
    for eid in ids:
        ev, frame = read_event(a.extract, eid), read_frame(a.extract, eid)
        r = {"event": eid, "selection": "holdout" if eid in sel else "s0_measured", "in_training": eid in set(lut.train())}
        if not has_segment(ev) or eid not in batch or not finite(ev.get("momentum_GeV")):
            r["problem"] = "no Geant4 segment / archive / momentum"; rows.append(r); continue
        trows = read_primaries(a.extract, eid)
        fc = frame_check(trows, ev)
        p0, p1 = segment(ev)
        r.update({"chord_mm": float(np.linalg.norm(p1 - p0)), "path_length_mm": ev.get("path_length_mm"),
                  "frame_check_median_mm": fc, "primaries_true": int(trows.primary.nunique())})
        mt = muon_timing(batch[eid]["archive"], ev["crossing_id"])
        r.update({"garfield_heed_s": mt["heed_s"], "garfield_avalanche_s": mt["avalanche_s"]} if mt else {"garfield_timing_missing": True})
        r["ions_to_moments_extractor_s"] = (batch[eid].get("read_validate_s") or 0.0) + (batch[eid].get("build_s") or 0.0)
        if eid in s0:
            r.update({k: v for k, v in s0[eid].items() if k != "source"})
        rng = rng_for(a.seed, eid, "bench")
        tp, tl, tw = [], [], []
        for _ in range(a.repeat):
            t0 = time.perf_counter(); prims, st = lut.ion.generate(p0, p1, ION.beta_gamma(ev), rng, a.spread); t1 = time.perf_counter()
            m = moments_rows(prims, frame, lambda p: lut.draw(p.du0_mm, p.v0_mm, rng)); t2 = time.perf_counter()
            mp = out / "moments" / f"{eid}.fast.moments.csv"
            mp.parent.mkdir(parents=True, exist_ok=True)
            write_moments(m, mp); t3 = time.perf_counter()
            tp.append(t1 - t0); tl.append(t2 - t1); tw.append(t3 - t2)
        r.update({"fast_primaries_s": float(np.median(tp)), "fast_lut_moments_s": float(np.median(tl)),
                  "fast_moments_write_s": float(np.median(tw)), "primaries_fast": int(len(prims)), "clouds_fast": int(len(m))})
        kf = run_k2a(a.k2a_bin, a.kernel, mp, out / "k2a_fast" / eid, a.k2a_repeat)
        kt = run_k2a(a.k2a_bin, a.kernel, Path(a.extract) / f"{eid}.moments.csv", out / "k2a_true" / eid, a.k2a_repeat)
        for p, k in (("k2a_fast_", kf), ("k2a_true_", kt)):
            for key in ("status", "usable", "kernel_load_s", "evaluate_cold_s", "evaluate_warm_s", "process_wall_s",
                        "process_other_s_approx"):
                r[p + key] = k.get(key)
            dc = domain_charge(k.get("dir", "")) if k.get("ran") else None
            r[p + "blocked_charge_fraction"] = (dc["blocked_fC"] / dc["total_fC"]) if dc and dc["total_fC"] else None
        rows.append(r)
        print(f"{eid}: frame {fc if fc is None else round(fc, 4)} mm | Garfield++ "
              f"{'missing' if not mt else round(mt['heed_s'] + mt['avalanche_s'], 3)} s | fast "
              f"{1e3 * (r['fast_primaries_s'] + r['fast_lut_moments_s']):.2f} ms | K2A fast {kf['status']} true {kt['status']}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "bench_events.csv", index=False)
    if "fast_primaries_s" not in df or df.fast_primaries_s.notna().sum() == 0:
        die(f"no usable event: none of {len(df)} attempted events had a Geant4 segment, archive and momentum (see bench_events.csv)")
    for c in ("garfield_heed_s", "garfield_avalanche_s", "s0_T1_s", "k2a_fast_usable", "k2a_true_usable"):
        if c not in df:
            df[c] = np.nan
    df = df[df.fast_primaries_s.notna()].copy()
    summ = bench_summary(df, a)
    summ["counts"]["attempted_including_unusable_inputs"] = len(rows)
    jwrite(out / "bench.json", summ)
    print_bench(summ)
    if summ["frame_check"]["failed_events"]:
        die(f"FRAME CHECK FAILED for {len(summ['frame_check']['failed_events'])} events (median Heed-cluster distance from the "
            f"Geant4 chord > {a.frame_tol_mm} mm): {summ['frame_check']['failed_events'][:5]}; timings are not reported as valid")
    try:
        bench_plot(summ, out / "bench.png")
    except Exception as e:                                   # plotting is optional
        print(f"(no plot: {e})")


def bench_summary(df, a):
    n_att = len(df)
    fc = df.get("frame_check_median_mm")
    failed = df[(fc.astype(float) > a.frame_tol_mm) | fc.isna()].event.tolist() if fc is not None else df.event.tolist()
    has_g = df.garfield_avalanche_s.notna()
    fast_gen = df.fast_primaries_s + df.fast_lut_moments_s
    both = has_g & (df.k2a_fast_usable == True) & (df.k2a_true_usable == True)   # noqa: E712
    has_s0 = df.s0_T1_s.notna() & has_g & (df.k2a_fast_usable == True)  # noqa: E712
    med = lambda x: float(np.median(x)) if len(x) else None
    ch1 = df.garfield_heed_s + df.garfield_avalanche_s + df.s0_T1_s
    ch2_amort = df.garfield_heed_s + df.garfield_avalanche_s + df.ions_to_moments_extractor_s + df.k2a_true_evaluate_warm_s
    ch3_amort = fast_gen + df.k2a_fast_evaluate_warm_s
    ch3_cold = fast_gen + df.fast_moments_write_s + df.k2a_fast_process_wall_s
    ratio = lambda num, den, m: {"events": int(m.sum()), "median_of_paired_ratios": med((num / den)[m]),
                                 "p10": float(np.percentile((num / den)[m], 10)) if m.sum() else None,
                                 "p90": float(np.percentile((num / den)[m], 90)) if m.sum() else None}
    hold = df.selection == "holdout"
    s = {"version": VERSION, "scope": "per muon; Geant4 EXCLUDED (identical input to all chains)",
         "chains": {"1": "Heed + Garfield++ microscopic avalanche + detailed S0 cathode response (S0_T1 single pass)",
                    "2": "Heed + Garfield++ microscopic avalanche + ions->moments + unchanged K2A",
                    "3": f"Poisson clusters ({a.spread} displacements) + primary LUT + unchanged K2A"},
         "timing_sources": {"heed_and_avalanche": "measured wall time, campaign's *_muon_timing.csv (campaign machine)",
                            "s0": "measured wall time, k2a validation outcome.json runtime.S0.total_T1_single_pass",
                            "ions_to_moments": "measured: primary_lut_extract read+validate+records+moments (upper bound of p3_birth_moments)",
                            "fast_stages": "measured wall time of this Python prototype (median of --repeat), this machine",
                            "k2a": "measured, the same unchanged compiled k2a_strip_eval for chains 2 and 3: kernel load, cold and "
                                   "warm evaluation from its result.json; process wall incl. start-up and output I/O"},
         "selection": f"the first {int(hold.sum())} held-out events in sorted id order (fixed before timing) plus every event with a "
                      f"measured S0 time (timing only; those may be training events)",
         "counts": {"attempted": n_att, "garfield_timing_missing": int((~has_g).sum()),
                    "k2a_fast_blocked": int((df.k2a_fast_usable != True).sum()),            # noqa: E712
                    "k2a_true_blocked": int((df.k2a_true_usable != True).sum()),            # noqa: E712
                    "both_chains_usable_with_timing": int(both.sum()), "with_s0_measurement": int(has_s0.sum())},
         "k2a_rejected_fraction": {"fast": float((df.k2a_fast_usable != True).mean()),      # noqa: E712
                                   "true": float((df.k2a_true_usable != True).mean())},     # noqa: E712
         "frame_check": {"tolerance_mm": a.frame_tol_mm, "median_mm": med(fc.dropna()) if fc is not None else None,
                         "failed_events": failed},
         "median_s": {"garfield_heed": med(df.garfield_heed_s[has_g]), "garfield_avalanche": med(df.garfield_avalanche_s[has_g]),
                      "ions_to_moments": med(df.ions_to_moments_extractor_s), "k2a_true_warm": med(df.k2a_true_evaluate_warm_s[both]),
                      "s0_T1": med(df.s0_T1_s[has_s0]),
                      "fast_primaries": med(df.fast_primaries_s), "fast_lut_moments": med(df.fast_lut_moments_s),
                      "fast_moments_write": med(df.fast_moments_write_s), "k2a_fast_warm": med(df.k2a_fast_evaluate_warm_s[both]),
                      "k2a_kernel_load": med(df.k2a_fast_kernel_load_s.dropna()), "k2a_fast_cold": med(df.k2a_fast_evaluate_cold_s[both]),
                      "k2a_fast_process_wall": med(df.k2a_fast_process_wall_s[both])},
         "paired_speedups": {
             "avalanche_stage_heed_plus_garfield_over_poisson_plus_lut (all events with Garfield timing; no K2A involved)":
                 ratio(df.garfield_heed_s + df.garfield_avalanche_s, fast_gen, has_g),
             "chain2_over_chain3_amortised (kernel loaded once per job; both K2A usable)": ratio(ch2_amort, ch3_amort, both),
             "chain2_over_chain3_single_event_cold (chain 3 incl. moments write, process start, kernel load)":
                 ratio(ch2_amort, ch3_cold, both),
             "chain1_over_chain3_amortised (events with a measured S0 time)": ratio(ch1, ch3_amort, has_s0)},
         "note": "Garfield++ and S0 times come from the campaign machine, the fast-chain times from the machine running the "
                 "bench; events excluded from a ratio are counted above, never dropped silently."}
    return s


def print_bench(s):
    print(f"\n{s['scope']}; attempted {s['counts']['attempted']}: " + ", ".join(f"{k}={v}" for k, v in s["counts"].items()))
    for k, v in s["paired_speedups"].items():
        f = lambda x: "–" if x is None else f"{x:.4g}"
        print(f"  {k}: median {f(v['median_of_paired_ratios'])} (p10 {f(v['p10'])}, p90 {f(v['p90'])}) over {v['events']} events")
    print(f"  frame check: median {s['frame_check']['median_mm']} mm, failed {len(s['frame_check']['failed_events'])}")


def bench_plot(s, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    m = s["median_s"]
    items = [("1", "Heed", m["garfield_heed"], "#4A525C"), ("1", "Garfield++ microscopic avalanche", m["garfield_avalanche"], "#15191F"),
             ("1", "S0 detailed cathode response", m["s0_T1"], "#8A9099"),
             ("2", "Heed", m["garfield_heed"], "#4A525C"), ("2", "Garfield++ microscopic avalanche", m["garfield_avalanche"], "#15191F"),
             ("2", "ions → ten numbers", m["ions_to_moments"], "#8A9099"), ("2", "K2A (warm)", m["k2a_true_warm"], "#8A9099"),
             ("3", "Poisson clusters", m["fast_primaries"], "#E57A8A"), ("3", "primary LUT → ten numbers", m["fast_lut_moments"], "#C8102E"),
             ("3", "K2A (warm)", m["k2a_fast_warm"], "#C8102E")]
    items = [it for it in items if it[2] is not None and it[2] > 0]
    fig, ax = plt.subplots(figsize=(10, 5.6))
    y, ys, labs, last = 0.0, [], [], None
    for ch, lab, v, c in items:
        if last is not None and ch != last:
            y -= 0.7
        ys.append(y); labs.append(f"chain {ch}: {lab}"); last = ch
        ax.barh(y, v, color=c, height=0.62)
        ax.text(v * 1.25, y, f"{v:.3g} s" if v >= 1 else f"{1e3 * v:.3g} ms", va="center", fontsize=8.5)
        y -= 1
    vals = [it[2] for it in items]
    ax.set_xscale("log"); ax.set_xlim(min(vals) / 3, max(vals) * 40)
    ax.set_yticks(ys); ax.set_yticklabels(labs, fontsize=9)
    ax.set_xlabel("time per muon (median, s); Geant4 excluded", loc="right")
    ax.tick_params(direction="in", which="both", top=True, right=True)
    sp = s["paired_speedups"]
    k2 = [k for k in sp if k.startswith("chain2_over_chain3_amortised")][0]
    k1 = [k for k in sp if k.startswith("chain1_over_chain3")][0]
    f = lambda d: "–" if d["median_of_paired_ratios"] is None else f"×{d['median_of_paired_ratios']:.3g} ({d['events']} muons)"
    ax.set_title(f"paired median speed-up, chain 2/3: {f(sp[k2])};  chain 1/3: {f(sp[k1])}", fontsize=10, loc="left")
    ax.text(0.99, 0.02, f"NA60+ Simulation, 2100 V; {s['counts']['attempted']} muons attempted, "
            f"K2A rejected: fast {s['k2a_rejected_fraction']['fast']:.1%}, true {s['k2a_rejected_fraction']['true']:.1%}",
            transform=ax.transAxes, ha="right", fontsize=8, style="italic")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


# ------------------------------------------------------------------------------------------------------------- strips
def cmd_strips(a):
    tdirs = {p.name: p for p in Path(a.true).iterdir() if p.is_dir()}
    gdirs = {}
    for p in Path(a.gen).iterdir():
        if p.is_dir():
            gdirs.setdefault(p.name.split(".r")[0], []).append(p)
    rows, blocked = [], {"true_events": 0, "gen_evaluations": 0}
    for eid, td in sorted(tdirs.items()):
        to = strip_observables(td)
        blocked["true_events"] += to is None
        for gd in gdirs.get(eid, []):
            go = strip_observables(gd)
            blocked["gen_evaluations"] += go is None
            if to and go:
                rows.append({"event": eid, **flat_obs("true_", to), **flat_obs("gen_", go)})
    if not rows:
        die("no matching evaluated events")
    df = pd.DataFrame(rows)
    keys = [f"{pl}_{q}" for pl in "UV" for q in ("charge_fC", "lead_frac", "n_strips_ge_5pct", "n_strips_ge_10pct",
                                                 "lead_peak", "t_lead_10pct_ns")] + ["UV_ratio"]
    res = [compare(df[f"true_{k}"], df[f"gen_{k}"], k) for k in keys]
    jwrite(a.report, {"version": VERSION, "pairs": len(df), "blocked": blocked, "comparison": res})
    print(pd.DataFrame(res)[["quantity", "mean_true", "mean_gen", "rms_true", "rms_gen", "ks", "ks_crit_95"]]
          .to_string(index=False, float_format=lambda x: f"{x:.4g}"))


def cmd_same_split(a):
    """LUT1 vs LUT2 comparability: identical train / holdout lists and split, identical ionisation model (array content
    and meta), identical grid; reports what differs in the avalanche records (sources, records per cell)."""
    A, B = Path(a.lut1), Path(a.lut2)
    ja, jb = json.loads((A / "lut.json").read_text()), json.loads((B / "lut.json").read_text())
    probs = []
    for f in ("train_events.txt", "holdout_events.txt"):
        if (A / f).read_text() != (B / f).read_text():
            probs.append(f"{f} differs")
    for k in ("split", "grid", "max_start_wire", "inputs_sha256"):
        if ja.get(k) != jb.get(k):
            probs.append(f"lut.json {k} differs")
    ia, ib = ja.get("ionization"), jb.get("ionization")
    if (ia is None) != (ib is None):
        probs.append("ionisation model present in only one LUT")
    elif ia is not None:
        za, zb = np.load(A / "ionization.npz"), np.load(B / "ionization.npz")
        if set(za.files) != set(zb.files) or any(not np.array_equal(za[k], zb[k]) for k in za.files):
            probs.append("ionization.npz content differs")
        if ia != ib:
            probs.append("ionisation meta in lut.json differs")
    ca, cb = pd.read_csv(A / "coverage.csv"), pd.read_csv(B / "coverage.csv")
    rep = {"pass": not probs, "lut1": str(A.resolve()), "lut2": str(B.resolve()), "problems": probs,
           "records": [ja["records"], jb["records"]], "records_extra": [ja.get("records_extra", 0), jb.get("records_extra", 0)],
           "own_records_per_cell_median": [float(ca.own_records.median()), float(cb.own_records.median())],
           "own_records_per_cell_min": [int(ca.own_records.min()), int(cb.own_records.min())],
           "pooled_cells": [int((ca.pool_radius > 0).sum()), int((cb.pool_radius > 0).sum())],
           "note": "LUT2 changes the training POSITION distribution inside cells (extras are uniform in each cell), not only "
                   "the number of records; validate with the same events, seeds, replicas and settings as LUT1"}
    jwrite(Path(a.report), rep)
    for x in probs:
        print("  DIFFERS:", x)
    print(("PASS" if not probs else "FAIL") + f" same-split: records {rep['records'][0]} -> {rep['records'][1]} "
          f"(extra {rep['records_extra'][1]}); own records per cell median {rep['own_records_per_cell_median'][0]:.0f} -> "
          f"{rep['own_records_per_cell_median'][1]:.0f}, min {rep['own_records_per_cell_min'][0]} -> {rep['own_records_per_cell_min'][1]}")
    if probs:
        sys.exit(1)


def main():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("extract"); b.add_argument("lut")
    b.add_argument("--holdout-fraction", type=float, default=0.2); b.add_argument("--holdout-list")
    b.add_argument("--no-fold", action="store_true"); b.add_argument("--du-bin", type=float, default=0.1)
    b.add_argument("--v-bin", type=float, default=0.2); b.add_argument("--min-records", type=int, default=20)
    b.add_argument("--max-start-wire", type=int, default=1); b.add_argument("--extra")
    g = sp.add_parser("generate")
    g.add_argument("lut"); g.add_argument("extract"); g.add_argument("out")
    g.add_argument("--events", default="holdout"); g.add_argument("--seed", type=int, default=1)
    g.add_argument("--replicas", type=int, default=1); g.add_argument("--oracle", action="store_true")
    g.add_argument("--allow-train", action="store_true")
    v = sp.add_parser("validate")
    v.add_argument("lut"); v.add_argument("extract"); v.add_argument("gen"); v.add_argument("report")
    io = sp.add_parser("ionization")
    io.add_argument("lut"); io.add_argument("extract"); io.add_argument("report")
    io.add_argument("--historical-json", default=str(here / "historical_heed_reference.json"))
    io.add_argument("--historical-dir"); io.add_argument("--bootstrap", type=int, default=1000)
    vf = sp.add_parser("validate-fast")
    vf.add_argument("lut"); vf.add_argument("extract"); vf.add_argument("out")
    vf.add_argument("--k2a-bin"); vf.add_argument("--kernel")
    vf.add_argument("--no-k2a", action="store_true", help="ion-cloud level only: no kernel, no evaluator")
    vf.add_argument("--replicas", type=int, default=3); vf.add_argument("--events", type=int, default=0)
    vf.add_argument("--spread", default="empirical,point"); vf.add_argument("--seed", type=int, default=1)
    vf.add_argument("--bootstrap", type=int, default=500); vf.add_argument("--frame-tol-mm", type=float, default=0.25)
    bn = sp.add_parser("bench")
    bn.add_argument("lut"); bn.add_argument("extract"); bn.add_argument("out")
    bn.add_argument("--k2a-bin", required=True); bn.add_argument("--kernel", required=True)
    bn.add_argument("--events", type=int, default=40); bn.add_argument("--repeat", type=int, default=5)
    bn.add_argument("--k2a-repeat", type=int, default=5); bn.add_argument("--seed", type=int, default=1)
    bn.add_argument("--spread", default="empirical", choices=["empirical", "point"])
    bn.add_argument("--s0-outcomes", nargs="*", default=[]); bn.add_argument("--frame-tol-mm", type=float, default=0.25)
    ss = sp.add_parser("same-split")
    ss.add_argument("lut1"); ss.add_argument("lut2"); ss.add_argument("report")
    s = sp.add_parser("strips")
    s.add_argument("true"); s.add_argument("gen"); s.add_argument("report")
    a = ap.parse_args()
    {"build": cmd_build, "generate": cmd_generate, "validate": cmd_validate, "strips": cmd_strips, "same-split": cmd_same_split, "bench": cmd_bench,
     "ionization": cmd_ionization, "validate-fast": cmd_validate_fast}[a.cmd](a)


if __name__ == "__main__":
    main()
