#!/usr/bin/env python3
"""2100 V primary LUT: per-start-cell avalanche records -> K2A cloud moments (no Garfield++ at run time).

Each archived Heed primary is one joint sample of (electron transport + avalanche) given its start point. The LUT keeps
those samples per start cell; for a new primary one sample is drawn and turned into the cloud's ten K2A numbers in the
event's strip frame. K2A itself is unchanged: the output is a moments CSV that k2a_strip_eval reads like any other.
The fast chain adds a primary-ionisation model (ionization.py): Poisson clusters along the Geant4 gas segment with the
archives' own Heed cluster rate (per beta*gamma bin), cluster sizes and electron displacements.

  build          EXTRACT LUT [--holdout-fraction 0.2 | --holdout-list FILE] [--no-fold] [--du-bin 0.1] [--v-bin 0.2]
                 [--min-records 20] [--max-start-wire 1] [--extra EXTRA_EXTRACT] [--exclude-list FILE]
                 split by GENERATOR EVENT; --exclude-list: events used neither for training nor held out (an inner
                 tuning LUT excludes the outer held-out events this way)
                 --extra: records of the dedicated single-electron runs (extra_electrons.py) join the TRAINING pool;
                 the split, the held-out events and the ionisation model use the archive events only
  generate       LUT EXTRACT OUT [--events holdout|all|FILE] [--seed 1] [--replicas 1] [--oracle] [--draw cell|knn --k K]
                 LUT draws for the REAL archived Heed primaries (tests the avalanche LUT alone)
                 --draw cell (default, unchanged): a record drawn uniformly from the start cell's pool;
                 --draw knn --k K: uniformly from the K records nearest to the actual start point (LUT frame, across
                 cell boundaries); every record is a complete joint avalanche outcome either way
  validate       LUT EXTRACT GEN REPORT                 generated vs true moments of the held-out events
  strips         TRUE_EVAL GEN_EVAL REPORT.json          strip observables from k2a_strip_eval outputs
  ionization     LUT EXTRACT REPORT [--historical-json F] [--historical-dir D] [--bootstrap 1000]
                 archive Heed ionisation (train / holdout / momentum bins) vs the historical calibration; electron
                 displacements; clusters spanning cells or wires
  validate-fast  LUT EXTRACT OUT --k2a-bin BIN --kernel KDIR [--replicas 3] [--events N] [--spread empirical,point|none]
                 [--draw cell|knn --k K]
                 COMPLETE fast chain (Geant4 segment -> Poisson clusters -> LUT -> unchanged K2A) vs held-out archives;
                 also writes pairs.csv.gz (every same-cluster electron pair: start separation, delay difference, same
                 wire, same LUT record)
  inner-split    LUT EXTRACT OUT_LIST [--fraction 0.2] [--salt inner-v1]
                 a generator-event-grouped validation subset of the LUT's TRAINING events (for choosing draw settings
                 without the held-out events); build an inner LUT with --holdout-list OUT_LIST --exclude-list
                 LUT/holdout_events.txt and the LUT's own options (build-options LUT prints them)
  diagnose       LUT EXTRACT VFAST REPORT [--k-decomp 20] [--bootstrap 500]
                 decomposition and correlation diagnostics of a validate-fast output (lut_real_heed vs true): delay =
                 mu(start) + residual on the LUT records; paired per-primary delay residuals; pooled same-cluster delay
                 differences vs start separation; A_event numerator/denominator and charge-asymmetry correlation by
                 charge, v, |du|, wire offset, cloud multiplicity; r_eff tail conditional and charge-weighted
  landau         EXTRACT OUT [--bg-min 50]
                 primary ionisation per crossing from the archives' Heed clusters: clusters per crossing (Poisson),
                 electrons per cluster (1/n^2 tail), electrons per crossing with a Landau fit; landau.png/.pdf/.json
  mip-chain      EXTRACT OUT --k2a-bin BIN --kernel KDIR [--events N] [--tp 25,50,100,200] [--example EVENT]
                 per muon: electrons (Landau), gain per electron (Polya), ion charge, unchanged K2A induced current and
                 charge per strip vs time, CR-RC^3 stand-in amplifier, ion fraction vs integration time; figures + JSON
  diag-table     OUT.json DIAG [DIAG ...] [--select]
                 side-by-side table of diagnose reports; --select applies the pre-declared rule for the draw setting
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

VERSION = "primary-lut v2.2"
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
    excluded = []
    if a.exclude_list:
        excl = set(Path(a.exclude_list).read_text().split())
        unknown = excl - set(ids)
        if unknown:
            die(f"exclude list names events not in the extraction: {sorted(unknown)[:5]}")
        if a.holdout_list and excl & set(Path(a.holdout_list).read_text().split()):
            die("an event is both excluded and held out")
        excluded = sorted(excl)
        ids = [e for e in ids if e not in excl]
    train, hold, split = make_split(a.extract, ids, a.holdout_fraction, a.holdout_list)
    if a.exclude_list:
        split.update({"exclude_list": str(Path(a.exclude_list).resolve()), "excluded_events": len(excluded),
                      "exclude_list_sha256": sha256(a.exclude_list)})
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
    is_x = recs.event.str.startswith("extra_").to_numpy()
    np.savez_compressed(
        out / "lut.npz", rec_first=first, rec_n=n_cl, rec_cell=recs.cell.to_numpy(), rec_du=recs.du_f.to_numpy(),
        rec_extra=is_x,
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
            "build_options": {"no_fold": bool(a.no_fold), "du_bin": a.du_bin, "v_bin": a.v_bin, "min_records": a.min_records,
                              "max_start_wire": a.max_start_wire, "extra": str(Path(a.extra).resolve()) if a.extra else None},
            "records_archive": int((~is_x).sum()), "records_extra": int(is_x.sum()),
            "extra": None if not a.extra else {"extract": str(Path(a.extra).resolve()), "events": len(extra),
                                                "inputs_sha256": {e: sha256(Path(a.extra) / f"{e}.primaries.csv") for e in extra}},
            "inputs_sha256": {e: sha256(Path(a.extract) / f"{e}.primaries.csv") for e in train}}
    jwrite(out / "lut.json", meta)
    if a.extra:
        (out / "extra_events.txt").write_text("\n".join(extra) + "\n")
    if excluded:
        (out / "excluded_events.txt").write_text("\n".join(excluded) + "\n")
    print(f"PASS build: {len(recs)} records [{meta['records_archive']} archive + {meta['records_extra']} extra] "
          f"({meta['zero_ion_records']} without ions, {meta['multi_cloud_records']} "
          f"multi-wire), {len(crec)} clouds from {len(train)} training events; {len(hold)} held out "
          f"({split['groups_holdout']} of {split['groups_total']} generator events); {ncell} cells, median "
          f"{meta['own_records_median']:.0f} own records, {meta['cells_pooled']} pooled (max radius {meta['max_pool_radius']}); "
          + (f"ionisation model from {ion_meta['events']} events, lambda {ion_meta['lambda_global_per_mm']:.4g}/mm"
             if ion_meta else "NO ionisation model (no Heed cluster records next to the archives): fast chain unavailable"))


class KNN:
    """Exact k nearest LUT records to a start point in the LUT frame (folded (du, v) by default), Euclidean in mm, on a
    bucket grid (numpy only). Folded frame: du = 0, du = 1.5 mm and v = 0 are mirror planes and the records of both sides
    are already folded onto one side, so a query near a plane sees the folded image of its full physical neighbourhood;
    no mirror copies are needed (a mirror image is never closer than the record itself)."""

    def __init__(self, x, y, k):
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        n = len(self.x)
        if n == 0:
            die("kNN draw: the LUT has no records")
        if int(k) < 1:
            die("kNN draw: k must be >= 1")
        self.k = min(int(k), n)
        self.x0, self.y0 = float(self.x.min()), float(self.y.min())
        area = max((self.x.max() - self.x0) * (self.y.max() - self.y0), 1e-12)
        # bucket ~ half the mean k-th neighbour distance: a query usually needs 2-3 rings
        self.h = float(np.clip(0.5 * np.sqrt(max(self.k, 4) * area / (np.pi * n)), 0.002, 0.25))
        self.nx = int((self.x.max() - self.x0) // self.h) + 1
        self.ny = int((self.y.max() - self.y0) // self.h) + 1
        b = self._bucket(self.x, self.y)
        self.order = np.argsort(b, kind="stable")
        self.px, self.py = self.x[self.order], self.y[self.order]
        self.start = np.searchsorted(b[self.order], np.arange(self.nx * self.ny + 1))

    def _bucket(self, x, y):
        bx = np.clip(((x - self.x0) // self.h).astype(int), 0, self.nx - 1)
        by = np.clip(((y - self.y0) // self.h).astype(int), 0, self.ny - 1)
        return by * self.nx + bx

    def query(self, qx, qy):
        """(record indices of the k nearest, nearest first; k-th distance in mm)."""
        k, h, nx, ny = self.k, self.h, self.nx, self.ny
        bx = int(np.clip((qx - self.x0) // h, 0, nx - 1)); by = int(np.clip((qy - self.y0) // h, 0, ny - 1))
        r = 0
        while True:
            ix0, ix1, iy0, iy1 = max(0, bx - r), min(nx - 1, bx + r), max(0, by - r), min(ny - 1, by + r)
            c = np.concatenate([np.arange(self.start[iy * nx + ix0], self.start[iy * nx + ix1 + 1]) for iy in range(iy0, iy1 + 1)])
            full = ix0 == 0 and iy0 == 0 and ix1 == nx - 1 and iy1 == ny - 1
            if len(c) >= k:
                d2 = (self.px[c] - qx) ** 2 + (self.py[c] - qy) ** 2
                sel = np.argpartition(d2, k - 1)[:k] if len(c) > k else np.arange(len(c))
                sel = sel[np.argsort(d2[sel], kind="stable")]
                dk = float(np.sqrt(d2[sel[-1]]))
                # explored square [x0 + ix0 h, x0 + (ix1 + 1) h] x [...]: every point outside it is farther than 'inner'
                inner = min(qx - (self.x0 + ix0 * h) if ix0 > 0 else np.inf,
                            self.x0 + (ix1 + 1) * h - qx if ix1 < nx - 1 else np.inf,
                            qy - (self.y0 + iy0 * h) if iy0 > 0 else np.inf,
                            self.y0 + (iy1 + 1) * h - qy if iy1 < ny - 1 else np.inf)
                if full or dk <= inner:
                    return self.order[c[sel]], dk
            r += 1


DRAWS = ("cell", "knn")


class LUT:
    def __init__(self, d, draw="cell", k=None):
        d = Path(d)
        self.meta = json.loads((d / "lut.json").read_text())
        self.grid = Grid.from_json(self.meta["grid"])
        z = np.load(d / "lut.npz")
        self.z = {k: z[k] for k in z.files}
        self.dir = d
        self.ion = ION.IonizationModel.load(d, self.meta["ionization"]) if self.meta.get("ionization") else None
        if draw not in DRAWS:
            die(f"unknown draw {draw!r} (one of {DRAWS})")
        if draw == "knn" and not (k and k >= 1):
            die("--draw knn needs --k >= 1")
        if draw == "cell" and k:
            die("--k is only used with --draw knn")
        self.draw_mode, self.k = draw, (int(k) if draw == "knn" else None)
        self.knn = KNN(self.z["rec_du"], self.z["rec_v"], self.k) if draw == "knn" else None
        self.kth_mm = []

    def holdout(self):
        return (self.dir / "holdout_events.txt").read_text().split()

    def train(self):
        return (self.dir / "train_events.txt").read_text().split()

    def draw_info(self):
        """How records were drawn: 'cell' = uniformly from the start cell's pool (default, unchanged); 'knn' = uniformly
        from the k records nearest to the actual start point (LUT frame), across cell boundaries."""
        d = 1e3 * np.asarray(self.kth_mm, float)
        q = lambda p: float(np.percentile(d, p)) if len(d) else None
        return {"draw": self.draw_mode, "k": self.k, "bucket_mm": self.knn.h if self.knn else None,
                "knn_queries": int(len(d)), "kth_distance_um": {f"q{p}": q(p) for p in (5, 50, 95, 99)} if len(d) else None,
                "kth_distance_um_max": float(d.max()) if len(d) else None}

    def draw_rec(self, du0, v0, rng):
        su, sv = fold_signs(np.array([du0]), np.array([v0]), self.grid.fold)
        su, sv = int(su[0]), int(sv[0])
        if self.knn is not None:
            ids, dk = self.knn.query(su * du0, sv * v0)
            self.kth_mm.append(dk)
            return int(ids[rng.integers(len(ids))]), su, sv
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
    lut = LUT(a.lut, a.draw, a.k)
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
    summary["draw"] = lut.draw_info()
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


PAIR_COLS = ["variant", "replica", "event", "cluster", "primary_a", "primary_b", "d_uv_mm", "d_mm", "dt_ns", "same_wire",
             "same_record"]


def read_pairs(path):
    """pairs.csv.gz with fixed types: read in chunks, pandas would turn a chunk of variant 'true' into booleans."""
    P = pd.read_csv(path, dtype={"variant": str, "event": str, "same_wire": str, "same_record": str}, low_memory=False)
    tf = {"True": True, "False": False}
    P["same_wire"] = P.same_wire.map(tf)
    P["same_record"] = P.same_record.map(tf)          # NaN for true pairs
    return P


def read_events_table(path):
    return pd.read_csv(path, dtype={"variant": str, "event": str}, low_memory=False)


def recording_draw(lut, rng, recs):
    """lut.draw as a cloud source that also records the drawn record of each primary (same random numbers as lut.draw)."""
    def src(p):
        rec, su, sv = lut.draw_rec(p.du0_mm, p.v0_mm, rng)
        recs[int(p.primary)] = rec
        return lut.clouds_of(rec, su, sv)
    return src


def pair_table(per_primary, cluster_of, prims, recs=None):
    """Every same-cluster pair of electrons with ions (dominant cloud of each primary, as same_cluster_pairs): start
    separation in (u, v) and in 3D [mm], delay difference, same wire, same LUT record (generated only, else None)."""
    pos = {int(r.primary): (3.0 * r.k0 + r.du0_mm, r.v0_mm, r.w0_mm) for r in prims.itertuples(index=False)}
    groups = {}
    for p, c in cluster_of.items():
        if c >= 0 and per_primary.get(p):
            groups.setdefault(c, []).append(p)
    out = []
    for c, lst in groups.items():
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                a, b = lst[i], lst[j]
                ca, cb = per_primary[a][0], per_primary[b][0]
                d = np.subtract(pos[a], pos[b])
                out.append((int(c), a, b, float(np.hypot(d[0], d[1])), float(np.linalg.norm(d)), ca[1] - cb[1],
                            bool(ca[0] == cb[0]), None if recs is None else bool(recs[a] == recs[b])))
    return out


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
    lut = LUT(a.lut, a.draw, a.k)
    if lut.ion is None:
        die("LUT has no ionisation model (no Heed cluster records were found at build time)")
    batch = load_batch(a.extract)
    ids = lut.holdout()[: a.events] if a.events else lut.holdout()
    spreads = [] if a.spread == "none" else [s for s in a.spread.split(",") if s]
    for s in spreads:
        if s not in ("empirical", "point"):
            die(f"unknown --spread {s}")
    out = new_dir(a.out)
    rows, skipped, frame_failed, pairs = [], {}, [], []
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
        pairs += [("true", -1, eid, *r) for r in pair_table(tpp, tcof, tprims)]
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
                recs = {}
                m = moments_rows(prims, frame, recording_draw(lut, rng, recs), pp)
                pairs += [(vname, rep, eid, *r) for r in pair_table(pp, cof, prims, recs)]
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
    pd.DataFrame(pairs, columns=PAIR_COLS).to_csv(out / "pairs.csv.gz", index=False)
    rep = summarize_fast(df, a.bootstrap)
    rep.update({"version": VERSION, "lut": str(lut.dir), "kernel": None if a.no_k2a else str(a.kernel),
                "level": "ion clouds only (--no-k2a): no strip observables, no K2A domain" if a.no_k2a else
                         "ion clouds + unchanged K2A strip response", "events_attempted": len(ids),
                "events_used": int(df[df.variant == "true"].event.nunique()), "skipped": skipped, "replicas": a.replicas,
                "spreads": spreads, "draw": lut.draw_info(), "seed": a.seed, "scope": "COMPLETE fast chain (Geant4 segment -> Poisson clusters -> primary LUT -> K2A) "
                                             "vs held-out real Heed + Garfield++ archives; lut_real_heed isolates the LUT"})
    rep["frame_check"] = {"tolerance_mm": a.frame_tol_mm, "failed_events": frame_failed}
    jwrite(out / "validate_fast.json", rep)
    print_fast(rep)
    print(f"draw: {json.dumps(jsafe(rep['draw']))}; same-cluster pairs: {len(pairs)} rows in pairs.csv.gz")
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
    lut = LUT(a.lut, a.draw, a.k)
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
    summ["draw"] = lut.draw_info()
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


# ------------------------------------------------------------------------------------------------------- landau
_T = np.linspace(1e-9, 80.0, 40001)
_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")          # numpy 2 renamed trapz


def landau_phi(lam):
    """Standard Landau density phi(lambda) = (1/pi) int_0^inf exp(-t ln t - lambda t) sin(pi t) dt (numerical;
    maximum 0.1805 at lambda = -0.2228)."""
    lam = np.atleast_1d(np.asarray(lam, float))
    out = np.zeros(len(lam))
    lt = _T * np.log(_T)
    s = np.sin(np.pi * _T)
    for i, l in enumerate(lam):
        if l > 60:                                          # asymptotic tail 1/lambda^2
            out[i] = 1.0 / (l * l); continue
        e = -lt - l * _T
        y = np.exp(np.minimum(e, 700.0)) * s
        out[i] = _trapz(y, _T) / np.pi
    return np.maximum(out, 0.0)


def landau_fit(counts, edges):
    """Binned Poisson maximum-likelihood fit of A/xi * phi((x - mu)/xi) to a histogram (grid search + refinement).
    Returns (mpv, xi, chi2/ndf over bins with >= 5 expected)."""
    x = 0.5 * (edges[1:] + edges[:-1]); w = np.diff(edges); n = counts.sum()
    lam_grid = np.linspace(-5, 60, 6501); phi_grid = landau_phi(lam_grid)
    phi = lambda l: np.interp(l, lam_grid, phi_grid, left=0.0, right=0.0) + (l > 60) / np.maximum(l, 1.0) ** 2
    def nll(mpv, xi):
        mu = n * w / xi * phi((x - (mpv + 0.22278 * xi)) / xi)
        mu = np.maximum(mu, 1e-12)
        return float(np.sum(mu - counts * np.log(mu))), mu
    pk = x[np.argmax(counts)]; sd = np.sqrt(np.average((x - pk) ** 2, weights=counts))
    best = (np.inf, pk, sd / 4)
    for mpv in np.linspace(pk - sd, pk + sd, 41):
        for xi in np.geomspace(sd / 40, sd, 41):
            v = nll(mpv, xi)[0]
            if v < best[0]:
                best = (v, mpv, xi)
    _, mpv, xi = best
    for step in (0.2, 0.05, 0.01):
        for _ in range(30):
            cand = [(nll(mpv + dm * step * xi, xi * (1 + dx * step))[0], mpv + dm * step * xi, xi * (1 + dx * step))
                    for dm in (-1, 0, 1) for dx in (-1, 0, 1)]
            c = min(cand)
            if c[1] == mpv and c[2] == xi:
                break
            _, mpv, xi = c
    mu = nll(mpv, xi)[1]
    m = mu >= 5
    chi2 = float(np.sum((counts[m] - mu[m]) ** 2 / mu[m]) / max(m.sum() - 2, 1))
    return float(mpv), float(xi), chi2, mu


def cmd_landau(a):
    """Primary ionisation per muon crossing from the archives' own Heed clusters: clusters per crossing (Poisson),
    electrons per cluster (heavy tail from delta electrons), electrons per crossing (Landau-like), with a Landau fit."""
    ids = event_ids(a.extract)
    batch = load_batch(a.extract)
    out = new_dir(a.out)
    recs, miss = heed_records(a.extract, ids, batch)
    if not recs:
        die("no Heed cluster records next to the archives")
    D = pd.DataFrame({"event": [r["event"] for r in recs], "path_mm": [r["L"] for r in recs], "beta_gamma": [r["bg"] for r in recs],
                      "clusters": [r["n_clusters"] for r in recs], "electrons": [int(r["sizes"].sum()) for r in recs],
                      "largest_cluster": [int(r["sizes"].max()) if len(r["sizes"]) else 0 for r in recs]})
    D.to_csv(out / "crossings.csv", index=False)
    sizes = np.concatenate([r["sizes"] for r in recs])
    rep = {"version": VERSION, "extract": str(Path(a.extract).resolve()), "crossings": len(D), "not_usable": len(miss),
           "electrons_definition": "n_original summed over the crossing's clusters: all conduction electrons Heed produced on "
                                   "the Geant4 chord (before the |v| < 3 mm gas cut); energy loss ~ electrons x W (W ~ 28 eV in Ar/CO2 70:30)",
           "path_mm": {"mean": float(D.path_mm.mean()), "min": float(D.path_mm.min()), "max": float(D.path_mm.max())},
           "clusters_per_crossing": {"mean": float(D.clusters.mean()), "var": float(D.clusters.var()),
                                     "var_over_mean": float(D.clusters.var() / D.clusters.mean())},
           "electrons_per_cluster": {"clusters": int(len(sizes)), "mean": float(sizes.mean()), "median": float(np.median(sizes)),
                                     "max": int(sizes.max()), **{f"P_ge_{k}": float(np.mean(sizes >= k)) for k in (2, 5, 10, 50, 100)}},
           "samples": {}}
    sel = {"all": D}
    if a.bg_min > 0:
        sel[f"beta_gamma >= {a.bg_min:g}"] = D[D.beta_gamma >= a.bg_min]
    for name, S in sel.items():
        x = S.electrons.to_numpy()
        hi = int(np.percentile(x, 99.0)) + 1
        edges = np.arange(-0.5, hi + 1.5, 1.0) if hi <= 150 else np.linspace(-0.5, hi + 0.5, 151)
        c, _ = np.histogram(x, edges)
        mpv, xi, chi2, mu = landau_fit(c, edges)
        rep["samples"][name] = {"crossings": int(len(x)), "mean": float(x.mean()), "median": float(np.median(x)),
                                "most_probable_hist": float(0.5 * (edges[np.argmax(c)] + edges[np.argmax(c) + 1])),
                                "fwhm_over_mpv": None, "landau_mpv": mpv, "landau_xi": xi, "landau_chi2_ndf": chi2,
                                "fit_range": [float(edges[0]), float(edges[-1])], "fraction_above_fit_range": float(np.mean(x > edges[-1])),
                                "fraction_above_2x_mpv": float(np.mean(x > 2 * mpv)), "max": int(x.max())}
        if name == "all":
            fit = (c, edges, mu, mpv, xi)
    jwrite(out / "landau.json", rep)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed: data and fit in landau.json / crossings.csv, no figure")
        print(f"LANDAU={out}"); return
    c, edges, mu, mpv, xi = fit
    xc = 0.5 * (edges[1:] + edges[:-1]); S0 = rep["samples"]["all"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    # (a) clusters per crossing: Poisson
    k = D.clusters.to_numpy(); kk = np.arange(k.min(), k.max() + 1); m = k.mean()
    from math import lgamma
    pois = np.array([np.exp(j * np.log(m) - m - lgamma(j + 1)) for j in kk]) * len(k)
    ax[0].hist(k, bins=np.arange(k.min() - 0.5, k.max() + 1.5), color="#9db4d6", edgecolor="#4a6fa5", label=f"Heed ({len(k)} crossings)")
    ax[0].plot(kk, pois, "o-", color="#c0392b", ms=3, lw=1.2, label=f"Poisson, mean {m:.1f}")
    ax[0].set_xlabel("ionisation clusters per crossing"); ax[0].set_ylabel("crossings")
    ax[0].set_title("(a) number of collisions: Poisson", fontsize=11); ax[0].legend(frameon=False, fontsize=9)
    # (b) electrons per cluster: heavy tail
    be = np.unique(np.r_[np.arange(0.5, 10.5, 1.0), np.geomspace(10.5, sizes.max() + 1.0, 18)])   # 1..10 single, then log bins
    hb, _ = np.histogram(sizes, be); cen = np.sqrt(be[1:] * be[:-1]); cen[:10] = np.arange(1, 11)
    dens = hb / np.diff(be) / len(sizes); ok = hb > 0
    err = np.sqrt(hb) / np.diff(be) / len(sizes)
    ax[1].errorbar(cen[ok], dens[ok], yerr=err[ok], fmt="o", ms=3.5, color="#4a6fa5", elinewidth=0.8, label="Heed clusters")
    nref = np.geomspace(5, max(sizes.max(), 6), 50); i5 = np.searchsorted(be, 5) - 1
    ax[1].loglog(nref, dens[i5] * (5.0 / nref) ** 2, "--", color="#c0392b", lw=1.2, label=r"$\propto 1/n^2$ (delta electrons)")
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel("electrons per cluster"); ax[1].set_ylabel("fraction of clusters per electron")
    ax[1].set_title(f"(b) cluster size: mean {sizes.mean():.2f}, max {sizes.max()}", fontsize=11); ax[1].legend(frameon=False, fontsize=9)
    # (c) electrons per crossing: Landau
    ax[2].bar(xc, c, width=np.diff(edges), color="#9db4d6", edgecolor="#4a6fa5", lw=0.4, label="Heed, per crossing")
    ax[2].set_xlim(0, min(edges[-1], np.percentile(D.electrons, 97.0) * 1.05))
    xf = np.linspace(edges[0], edges[-1], 800)
    yf = len(D) * 1.0 / xi * landau_phi((xf - (mpv + 0.22278 * xi)) / xi) * (edges[1] - edges[0])
    ax[2].plot(xf, yf, color="#c0392b", lw=1.8, label=f"Landau fit: MPV {mpv:.1f}, width {xi:.1f}")
    ax[2].axvline(S0["mean"], color="#2c3e50", ls=":", lw=1.2, label=f"mean {S0['mean']:.1f} (> MPV: tail)")
    ax[2].set_xlabel(f"electrons per crossing (path {rep['path_mm']['mean']:.2f} mm)"); ax[2].set_ylabel("crossings")
    ax[2].set_title("(c) total ionisation: Landau-like", fontsize=11); ax[2].legend(frameon=False, fontsize=9)
    ins = ax[2].inset_axes([0.56, 0.30, 0.42, 0.33])
    ce = np.arange(-0.5, D.electrons.max() + 10.5, 5.0); hc, _ = np.histogram(D.electrons, ce)
    ins.step(0.5 * (ce[1:] + ce[:-1]), np.maximum(hc, 0.5), where="mid", color="#4a6fa5", lw=0.8)
    xt = np.linspace(0, D.electrons.max() + 10, 800)
    ins.plot(xt, len(D) * 5.0 / xi * landau_phi((xt - (mpv + 0.22278 * xi)) / xi), color="#c0392b", lw=1)
    ins.set_yscale("log"); ins.set_ylim(0.5, None); ins.tick_params(labelsize=7); ins.set_title("full range, log", fontsize=8)
    fig.suptitle("Primary ionisation of muons in the 2100 V MWPC gap (Ar/CO$_2$ 70:30): Garfield++/Heed archive", fontsize=12)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"landau.{ext}", dpi=200)
    print(f"crossings {len(D)} (not usable {len(miss)}); clusters/crossing mean {m:.2f} var/mean {rep['clusters_per_crossing']['var_over_mean']:.2f}; "
          f"electrons/cluster mean {sizes.mean():.2f} max {sizes.max()}; electrons/crossing mean {S0['mean']:.1f} median {S0['median']:.0f}; "
          f"Landau MPV {mpv:.1f} xi {xi:.1f} chi2/ndf {S0['landau_chi2_ndf']:.2f}")
    print(f"LANDAU={out}  (landau.png, landau.pdf, landau.json, crossings.csv)")



# ----------------------------------------------------------------------------------------------------- mip chain
E_FC = 1.602176634e-4                                     # elementary charge in fC
MIP_CHECK_NS = [25, 50, 100, 200, 500, 1000, 2000, 5000, 7000]


def crrc_step(t, tp):
    """Step response of the CR-RC^3 stand-in (impulse (t/tau)^3 exp(-t/tau), tau = Tp/3, normalised to unit PEAK so a
    delta charge q gives a peak of q): S(t) = int_0^t h = tau [6 - e^-x (x^3 + 3x^2 + 6x + 6)] / h_max, x = t/tau."""
    tau = tp / 3.0
    x = np.maximum(t, 0.0) / tau
    hmax = 27.0 * np.exp(-3.0)
    return tau * (6.0 - np.exp(-x) * (x ** 3 + 3 * x ** 2 + 6 * x + 6.0)) / hmax


def shape_binned(cur, dt, tp, fine=1.0):
    """CR-RC^3 output of bin-averaged currents cur[strip, bin] (fC/ns over bins of dt ns), exactly for piecewise-
    constant current: y(t) = sum_b I_b [S(t - t_b) - S(t - t_b - dt)], sampled every 'fine' ns; FFT convolution of the
    upsampled current with the impulse response gives the same to O(fine); here the exact box form is used via the
    response to one box, convolved on the fine grid."""
    nb = cur.shape[1]
    up = int(round(dt / fine))
    T = nb * up
    t = np.arange(T) * fine
    box = crrc_step(t + fine, tp) - crrc_step(t + fine - dt, tp)          # response at the END of each fine step
    x = np.zeros((cur.shape[0], T)); x[:, ::up] = cur                     # one impulse per bin start, weight I_b
    n = 1 << int(np.ceil(np.log2(2 * T)))
    y = np.fft.irfft(np.fft.rfft(x, n) * np.fft.rfft(box, n), n)[:, :T]
    return t + fine, y


def read_wave(d, sub, name):
    w = pd.read_csv(Path(d) / sub / name)
    t = w["time_center_ns"].to_numpy()
    planes = {}
    for pl in "UV":
        cols = [c for c in w.columns if c.startswith(pl + "_")]
        planes[pl] = (np.array([int(c.split("_", 1)[1]) for c in cols]), w[cols].to_numpy().T if cols else np.zeros((0, len(t))))
    return t, planes


def mip_event(eval_dir, tps):
    """Per plane: ion and electron induced charge vs time (summed over strips), CR-RC^3 peaks (lead strip, plane sum)."""
    t, ion = read_wave(eval_dir, "replay", "waveforms.csv")
    _, ele = read_wave(eval_dir, "prompt", "prompt_waveforms.csv")
    dt = float(np.median(np.diff(t)))
    edges_hi = t + dt / 2
    out = {}
    for pl in "UV":
        idx, I = ion[pl]
        idx_e, Ie = ele[pl]
        if len(idx) == 0:
            return None
        Ie = Ie if len(idx_e) else np.zeros_like(I)
        qi = np.cumsum(I.sum(0)) * dt; qe = np.cumsum(Ie.sum(0)) * dt
        r = {"strips": len(idx), "ion_total_fC": float(qi[-1]), "electron_total_fC": float(qe[-1])}
        for c in MIP_CHECK_NS:
            k = np.searchsorted(edges_hi, c, side="right") - 1
            r[f"ion_fC_t{c}"] = float(qi[k]) if k >= 0 else 0.0
            r[f"electron_fC_t{c}"] = float(qe[k]) if k >= 0 else 0.0
        tot = I + Ie
        r["lead_strip"] = int(idx[np.argmax(tot.sum(1))])
        for tp in tps:
            ts, y = shape_binned(tot, dt, tp)
            ys = y.sum(0)
            pk = y.max(1); L = int(np.argmax(pk))
            r[f"tp{tp:g}_lead_peak_fC"] = float(pk[L]); r[f"tp{tp:g}_lead_peak_t_ns"] = float(ts[np.argmax(y[L])])
            r[f"tp{tp:g}_sum_peak_fC"] = float(ys.max()); r[f"tp{tp:g}_sum_peak_t_ns"] = float(ts[np.argmax(ys)])
        out[pl] = r
    return out


def cmd_mip_chain(a):
    """The chain per minimum-ionising muon from the archive (Garfield++ ion clouds) through the unchanged K2A strip
    evaluator: electrons per muon, gain per electron, ion charge per muon, induced current and charge on the strips vs
    time, CR-RC^3 stand-in amplifier output, ion fraction vs integration time."""
    tps = [float(x) for x in a.tp.split(",")]
    ids = event_ids(a.extract)
    if a.events:
        ids = ids[: a.events]
    out = new_dir(a.out)
    (out / "k2a").mkdir()
    rows, prim_q, skipped = [], [], {}
    for i, eid in enumerate(ids):
        mom = Path(a.extract) / f"{eid}.moments.csv"
        pr = read_primaries(a.extract, eid)
        if not mom.exists():
            skipped[eid] = "no moments"; continue
        m = pd.read_csv(mom)
        q_by_p = m.groupby("primary").N_fC.sum()
        pp = pr.drop_duplicates("primary")
        prim_q.append(q_by_p.reindex(pp.primary.to_numpy(), fill_value=0.0).to_numpy())
        k = run_k2a(a.k2a_bin, a.kernel, mom, out / "k2a" / eid, 1)
        base = {"event": eid, "electrons": int(len(pp)), "clusters": int((pp.cluster >= 0).sum() and pp.cluster[pp.cluster >= 0].nunique()),
                "ion_charge_fC": float(m.N_fC.sum()), "zero_ion_electrons": int((q_by_p.reindex(pp.primary.to_numpy(), fill_value=0.0) == 0).sum()),
                "k2a_usable": k["usable"], "k2a_status": k["status"]}
        if not k["usable"]:
            skipped[eid] = f"K2A {k['status']}"; rows.append(base); continue
        ev = mip_event(out / "k2a" / eid, tps)
        if ev is None:
            skipped[eid] = "no strips"; rows.append(base); continue
        for pl in "UV":
            base.update({f"{pl}_{kk}": v for kk, v in ev[pl].items()})
        rows.append(base)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1}/{len(ids)} muons", flush=True)
    D = pd.DataFrame(rows)
    D.to_csv(out / "mip_events.csv", index=False)
    P = np.concatenate(prim_q) if prim_q else np.zeros(0)
    pd.DataFrame({"ion_charge_fC": P, "ions": P / E_FC}).to_csv(out / "electron_gain.csv", index=False)
    U = D[D.k2a_usable == True].copy()
    if not len(U):
        die("no usable K2A evaluation")
    rep = {"version": VERSION, "extract": str(Path(a.extract).resolve()), "kernel": str(Path(a.kernel).resolve()),
           "k2a_bin": str(Path(a.k2a_bin).resolve()), "muons": len(D), "usable": len(U), "skipped": skipped,
           "scope": "archive ion clouds (Garfield++ avalanches of the real Heed electrons) -> unchanged K2A kernel (ion current "
                    "per strip, 10 ns bins, 7 us window, + the K2A prompt electron term) -> CR-RC^3 stand-in shaper "
                    "(impulse (t/tau)^3 e^(-t/tau), tau = Tp/3, unit peak: output in fC-equivalent of a delta charge). Not the "
                    "VMM transfer function, gain, threshold or strip load. Tp 25 ns is below what 10 ns bins resolve.",
           "electrons_per_muon": {"mean": float(U.electrons.mean()), "median": float(U.electrons.median())},
           "gain_per_electron": {"electrons": int(len(P)), "zero_fraction": float(np.mean(P == 0)),
                                 "mean_ions": float(np.mean(P) / E_FC), "mean_ions_nonzero": float(np.mean(P[P > 0]) / E_FC) if (P > 0).any() else None,
                                 "polya_theta_moments_nonzero": float(np.mean(P[P > 0]) ** 2 / np.var(P[P > 0]) - 1.0) if (P > 0).sum() > 2 else None},
           "ion_charge_per_muon_fC": {"mean": float(U.ion_charge_fC.mean()), "median": float(U.ion_charge_fC.median())},
           "fractions": {}, "landau": {}}
    for c in MIP_CHECK_NS:
        f = {}
        for pl in "UV":
            f[f"{pl}_ion"] = float((U[f"{pl}_ion_fC_t{c}"] / U.ion_charge_fC).mean())
            f[f"{pl}_electron"] = float((U[f"{pl}_electron_fC_t{c}"] / U.ion_charge_fC).mean())
        f["UV_ion"] = f["U_ion"] + f["V_ion"]
        f["UV_ion_rms"] = float(((U[f"U_ion_fC_t{c}"] + U[f"V_ion_fC_t{c}"]) / U.ion_charge_fC).std())
        f["electron_share_of_UV_signal"] = float(((U[f"U_electron_fC_t{c}"] + U[f"V_electron_fC_t{c}"]) /
                                                  (U[f"U_ion_fC_t{c}"] + U[f"V_ion_fC_t{c}"] + U[f"U_electron_fC_t{c}"] + U[f"V_electron_fC_t{c}"])).mean())
        rep["fractions"][f"t{c}ns"] = f
    for tp in tps:
        rep["fractions"][f"shaped_tp{tp:g}"] = {pl: {"sum_peak_over_ion_charge": float((U[f"{pl}_tp{tp:g}_sum_peak_fC"] / U.ion_charge_fC).mean()),
                                                     "lead_peak_over_ion_charge": float((U[f"{pl}_tp{tp:g}_lead_peak_fC"] / U.ion_charge_fC).mean()),
                                                     "lead_share_of_sum_peak": float((U[f"{pl}_tp{tp:g}_lead_peak_fC"] / U[f"{pl}_tp{tp:g}_sum_peak_fC"]).mean())}
                                                for pl in "UV"}

    def fit(x, nb=80):
        x = np.asarray(x, float); x = x[np.isfinite(x)]
        hi = np.percentile(x, 99.0)
        edges = np.linspace(0, hi, nb + 1) if hi > 50 or not np.allclose(x, np.rint(x)) else np.arange(-0.5, hi + 1.5)
        c, _ = np.histogram(x, edges)
        mpv, xi, chi2, _ = landau_fit(c, edges)
        return {"mpv": mpv, "xi": xi, "chi2_ndf": chi2, "mean": float(x.mean()), "median": float(np.median(x)),
                "mean_over_mpv": float(x.mean() / mpv) if mpv > 0 else None}, (c, edges)
    tpm = 100.0 if 100.0 in tps else tps[0]
    hist = {}
    for name, x in (("electrons", U.electrons), ("ion_charge_fC", U.ion_charge_fC),
                    ("U_sum_peak_fC", U[f"U_tp{tpm:g}_sum_peak_fC"]), ("V_sum_peak_fC", U[f"V_tp{tpm:g}_sum_peak_fC"])):
        rep["landau"][name], hist[name] = fit(x)
    rep["landau"]["amplifier_tp_ns"] = tpm
    ex = a.example or U.iloc[int(np.argmin(np.abs(U.ion_charge_fC - U.ion_charge_fC.median())))].event
    rep["example_event"] = ex
    jwrite(out / "mip_chain.json", rep)
    for c in (100, 200, 1000, 7000):
        f = rep["fractions"][f"t{c}ns"]
        print(f"t <= {c:5d} ns: ion charge induced on U {100 * f['U_ion']:.1f}%, V {100 * f['V_ion']:.1f}%, U+V {100 * f['UV_ion']:.1f}% "
              f"of the ion charge; electron share of the U+V signal {100 * f['electron_share_of_UV_signal']:.1f}%")
    for tp in tps:
        s = rep["fractions"][f"shaped_tp{tp:g}"]
        print(f"CR-RC^3 Tp {tp:g} ns: plane-sum peak / ion charge U {s['U']['sum_peak_over_ion_charge']:.3f} V "
              f"{s['V']['sum_peak_over_ion_charge']:.3f}; lead strip share U {s['U']['lead_share_of_sum_peak']:.2f} V {s['V']['lead_share_of_sum_peak']:.2f}")
    for k, v in rep["landau"].items():
        if isinstance(v, dict):
            print(f"Landau fit {k}: MPV {v['mpv']:.4g}, width {v['xi']:.3g}, mean/MPV {v['mean_over_mpv']:.2f}, chi2/ndf {v['chi2_ndf']:.2f}")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed: numbers in mip_chain.json / mip_events.csv, no figures")
        print(f"MIPCHAIN={out}"); return
    mip_figures(out, U, P, rep, hist, tps, tpm, ex, plt)
    print(f"MIPCHAIN={out}  (mip_chain_distributions, mip_example_{ex}, mip_ion_fraction .png/.pdf; mip_chain.json, mip_events.csv)")


def mip_figures(out, U, P, rep, hist, tps, tpm, ex, plt):
    blue, edge, red, dark = "#9db4d6", "#4a6fa5", "#c0392b", "#2c3e50"

    def landau_panel(ax, name, xlabel, title):
        c, edges = hist[name]; f = rep["landau"][name]
        xc = 0.5 * (edges[1:] + edges[:-1]); w = edges[1] - edges[0]
        ax.bar(xc, c, width=np.diff(edges), color=blue, edgecolor=edge, lw=0.3, label=f"{len(U)} muons")
        xf = np.linspace(edges[0], edges[-1], 600)
        ax.plot(xf, c.sum() * w / f["xi"] * landau_phi((xf - (f["mpv"] + 0.22278 * f["xi"])) / f["xi"]), color=red, lw=1.6,
                label=f"Landau: MPV {f['mpv']:.3g}, width {f['xi']:.2g}")
        ax.axvline(f["mean"], color=dark, ls=":", lw=1.1, label=f"mean {f['mean']:.3g}")
        ax.set_xlabel(xlabel); ax.set_ylabel("muons"); ax.set_title(title, fontsize=10.5); ax.legend(frameon=False, fontsize=8)

    fig, ax = plt.subplots(2, 3, figsize=(15, 8.4))
    landau_panel(ax[0, 0], "electrons", "primary electrons per muon (Heed, in gas)", "(1) ionisation: Landau")
    q = P[P > 0] / E_FC
    be = np.geomspace(max(q.min(), 1), q.max() * 1.01, 60)
    hq, _ = np.histogram(q, be)
    ax[0, 1].stairs(hq / np.diff(be) / len(P), be, color=edge, lw=1.2, label="Garfield++ avalanches")
    th = rep["gain_per_electron"]["polya_theta_moments_nonzero"]; mg = q.mean()
    if th is not None and th > -1:
        from math import lgamma
        k = th + 1; xg = np.geomspace(be[0], be[-1], 300)
        pdf = np.exp(k * np.log(k / mg) + (k - 1) * np.log(xg) - k * xg / mg - lgamma(k)) * (len(q) / len(P))
        ax[0, 1].plot(xg, pdf, color=red, lw=1.4, label=f"Polya (moments): theta {th:.2f}")
    ax[0, 1].set_xscale("log"); ax[0, 1].set_yscale("log")
    ax[0, 1].set_xlabel("ions per primary electron (gain)"); ax[0, 1].set_ylabel("probability density")
    ax[0, 1].set_title(f"(2) gain per electron: mean {rep['gain_per_electron']['mean_ions_nonzero']:.3g}, "
                       f"{100 * rep['gain_per_electron']['zero_fraction']:.0f}% zero", fontsize=10.5)
    ax[0, 1].legend(frameon=False, fontsize=8)
    landau_panel(ax[0, 2], "ion_charge_fC", "total ion charge per muon [fC]", "(3) electrons x gain: Landau")
    landau_panel(ax[1, 0], "U_sum_peak_fC", f"U plane: amplifier peak, sum of strips [fC-equiv.]", f"(4) after the amplifier (CR-RC$^3$, Tp {tpm:g} ns)")
    landau_panel(ax[1, 1], "V_sum_peak_fC", f"V plane: amplifier peak, sum of strips [fC-equiv.]", f"(4) after the amplifier (CR-RC$^3$, Tp {tpm:g} ns)")
    a5 = ax[1, 2]
    a5.scatter(U.electrons, U[f"U_tp{tpm:g}_sum_peak_fC"], s=5, alpha=0.5, color=edge, label="U plane")
    a5.scatter(U.electrons, U[f"V_tp{tpm:g}_sum_peak_fC"], s=5, alpha=0.5, color=red, label="V plane")
    a5.set_xscale("log"); a5.set_yscale("log"); a5.set_xlabel("primary electrons per muon"); a5.set_ylabel("amplifier peak [fC-equiv.]")
    from matplotlib.ticker import NullFormatter, ScalarFormatter
    for axis in (a5.xaxis, a5.yaxis):
        axis.set_major_formatter(ScalarFormatter()); axis.set_minor_formatter(NullFormatter())
    a5.set_title("the Landau propagates: amplitude vs ionisation", fontsize=10.5); a5.legend(frameon=False, fontsize=8)
    fig.suptitle("One muon (MIP) through the 2100 V MWPC: Heed ionisation -> Garfield++ avalanche -> K2A induced strip "
                 "signal -> CR-RC$^3$ stand-in amplifier", fontsize=11.5)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"mip_chain_distributions.{ext}", dpi=200)
    plt.close(fig)

    # one muon: current, charge, amplifier output
    d = out / "k2a" / ex
    t, ion = read_wave(d, "replay", "waveforms.csv")
    _, ele = read_wave(d, "prompt", "prompt_waveforms.csv")
    dt = float(np.median(np.diff(t)))
    qion = float(U.set_index("event").loc[ex, "ion_charge_fC"])
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.2))
    for r, pl in enumerate("UV"):
        idx, I = ion[pl]; ide, Ie = ele[pl]
        Ie = Ie if len(ide) else np.zeros_like(I)
        tot = I + Ie
        L = int(np.argmax(tot.sum(1)))
        show = [s for s in range(L - 2, L + 3) if 0 <= s < len(idx)]
        cols = plt.cm.viridis(np.linspace(0.05, 0.85, len(show)))
        a0, a1, a2 = ax[r]
        for s, cc in zip(show, cols):
            a0.step(t, tot[s], where="mid", color=cc, lw=1.0, label=f"strip {idx[s]}" + (" (lead)" if s == L else ""))
        a0.step(t, tot.sum(0), where="mid", color="k", lw=1.4, label="sum of strips")
        a0.step(t, Ie.sum(0), where="mid", color=red, lw=1.0, ls="--", label="electron part (sum)")
        a0.set_xscale("log"); a0.set_xlim(5, t[-1]); a0.set_xlabel("time [ns]"); a0.set_ylabel("induced current [fC/ns]")
        a0.set_title(f"(2) {pl} plane: induced current, muon {ex}", fontsize=10.5); a0.legend(frameon=False, fontsize=7)
        for s, cc in zip(show, cols):
            a1.plot(t + dt / 2, np.cumsum(tot[s]) * dt, color=cc, lw=1.0)
        cs = np.cumsum(tot.sum(0)) * dt
        a1.plot(t + dt / 2, cs, color="k", lw=1.4, label="sum of strips")
        a1.plot(t + dt / 2, np.cumsum(Ie.sum(0)) * dt, color=red, lw=1.0, ls="--", label="electron part")
        a1.set_xscale("log"); a1.set_xlim(5, t[-1]); a1.set_xlabel("time [ns]"); a1.set_ylabel("induced charge [fC]")
        sec = a1.secondary_yaxis("right", functions=(lambda y: 100 * y / qion, lambda p: p * qion / 100))
        sec.set_ylabel("% of the muon's ion charge")
        a1.set_title(f"(3) {pl} plane: induced charge (ion charge {qion:.3g} fC)", fontsize=10.5); a1.legend(frameon=False, fontsize=7)
        for tp, cc in zip(tps, plt.cm.plasma(np.linspace(0.1, 0.8, len(tps)))):
            ts, y = shape_binned(tot, dt, tp)
            a2.plot(ts, y.sum(0), color=cc, lw=1.3, label=f"Tp {tp:g} ns: peak {y.sum(0).max():.3g} fC-eq.")
        a2.set_xlim(0, max(6 * max(tps), 1000)); a2.set_xlabel("time [ns]"); a2.set_ylabel("amplifier output, sum of strips [fC-equiv.]")
        a2.set_title(f"(4) {pl} plane: CR-RC$^3$ stand-in amplifier", fontsize=10.5); a2.legend(frameon=False, fontsize=7)
    fig.suptitle(f"One muon ({ex}, median ion charge): induced signal on the cathode strips (K2A, 10 ns bins) and amplifier "
                 f"output (stand-in, not the VMM)", fontsize=11.5)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"mip_example_{ex}.{ext}", dpi=200)
    plt.close(fig)

    # ion fraction vs integration time
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    tt = np.array(MIP_CHECK_NS, float)
    for pl, cc in (("U", edge), ("V", red)):
        fr = np.array([(U[f"{pl}_ion_fC_t{c}"] / U.ion_charge_fC).to_numpy() for c in MIP_CHECK_NS])
        ax[0].plot(tt, 100 * fr.mean(1), "o-", color=cc, label=f"{pl} plane, ions")
        ax[0].fill_between(tt, 100 * np.percentile(fr, 16, 1), 100 * np.percentile(fr, 84, 1), color=cc, alpha=0.15)
    fr = np.array([((U[f"U_ion_fC_t{c}"] + U[f"V_ion_fC_t{c}"]) / U.ion_charge_fC).to_numpy() for c in MIP_CHECK_NS])
    ax[0].plot(tt, 100 * fr.mean(1), "s-", color=dark, label="U + V, ions")
    fe = np.array([((U[f"U_electron_fC_t{c}"] + U[f"V_electron_fC_t{c}"]) / U.ion_charge_fC).to_numpy() for c in MIP_CHECK_NS])
    ax[0].plot(tt, 100 * fe.mean(1), "^--", color="#7f8c8d", label="U + V, electrons")
    ax[0].axhspan(30, 40, color="#f1c40f", alpha=0.18, label="30-40 % (expectation to check)")
    ax[0].set_xscale("log"); ax[0].set_xlabel("integration time [ns]"); ax[0].set_ylabel("induced charge / muon's ion charge [%]")
    ax[0].set_title("(5) charge induced on the strips up to time t (band: 16-84 % of muons)", fontsize=10.5); ax[0].legend(frameon=False, fontsize=8)
    for pl, cc in (("U", edge), ("V", red)):
        ax[1].plot(tps, [100 * rep["fractions"][f"shaped_tp{tp:g}"][pl]["sum_peak_over_ion_charge"] for tp in tps], "o-", color=cc,
                   label=f"{pl}: sum of strips")
        ax[1].plot(tps, [100 * rep["fractions"][f"shaped_tp{tp:g}"][pl]["lead_peak_over_ion_charge"] for tp in tps], "o--", color=cc,
                   alpha=0.6, label=f"{pl}: lead strip")
    ax[1].axhspan(30, 40, color="#f1c40f", alpha=0.18)
    ax[1].set_xlabel("amplifier peaking time Tp [ns]"); ax[1].set_ylabel("amplifier peak / muon's ion charge [%]")
    ax[1].set_title("(5) after the CR-RC$^3$ stand-in: peak per unit ion charge", fontsize=10.5); ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"mip_ion_fraction.{ext}", dpi=200)
    plt.close(fig)



# --------------------------------------------------------------------------------------------------- inner split
def cmd_inner_split(a):
    """Validation subset of the LUT's TRAINING events, grouped by generator event (salted hash, independent of the
    outer split). The outer held-out events are never in it."""
    lut = LUT(a.lut)
    out = Path(a.out_list)
    if out.exists():
        die(f"{out} exists")
    train, hold = lut.train(), set(lut.holdout())
    groups = {e: group_key(read_event(a.extract, e), e)[0] for e in train}
    val = sorted(e for e in train if is_holdout(f"{a.salt}|{groups[e]}", a.fraction))
    if not val or len(val) == len(train):
        die(f"inner split gives an empty side ({len(val)} of {len(train)}); change --fraction or --salt")
    assert not set(val) & hold
    gv = {groups[e] for e in val}
    straddle = gv & {groups[e] for e in train if e not in set(val)}
    assert not straddle, straddle
    out.write_text("\n".join(val) + "\n")
    info = {"lut": str(lut.dir.resolve()), "salt": a.salt, "fraction": a.fraction, "train_events": len(train),
            "inner_validation_events": len(val), "generator_events": len(set(groups.values())),
            "inner_validation_generator_events": len(gv), "outer_holdout_events_excluded": len(hold),
            "list_sha256": sha256(out)}
    jwrite(Path(str(out) + ".json"), info)
    print(f"PASS inner-split: {len(val)} of {len(train)} training events ({len(gv)} of {len(set(groups.values()))} generator "
          f"events; salt {a.salt}); the {len(hold)} outer held-out events stay out -> {out}")


def cmd_build_options(a):
    """The build options a LUT was made with (one per line), for an inner LUT built the same way."""
    j = json.loads((Path(a.lut) / "lut.json").read_text()); g = j["grid"]
    o = [] if g["fold"] else ["--no-fold"]
    o += ["--du-bin", repr(float(g["du_bin_mm"])), "--v-bin", repr(float(g["v_bin_mm"])), "--min-records", str(j["min_records"]),
          "--max-start-wire", str(j["max_start_wire"])]
    if j.get("extra"):
        o += ["--extra", j["extra"]["extract"]]
    print("\n".join(o))


# ------------------------------------------------------------------------------------------------------ diagnose
R_BINS_MM = [0.0, 0.1, 0.3, 0.7, 1.5, 4.0]                 # start distance to the nearest wire
SEP_BINS_UM = [0, 20, 50, 100, 200, 500, 1000, 1e9]          # start separation of a same-cluster pair
V_BINS_MM = [-3.0, -1.0, -0.3, -0.1, 0.0, 0.1, 0.3, 1.0, 3.0]
DU_BINS_MM = [0.0, 0.1, 0.3, 0.7, 1.5]
R_EFF_TAIL_UM = [22.0, 25.0, 30.0, 40.0, 60.0]


def rec_source(lut):
    """1 = extra single-electron record, 0 = archive record; None if unknown. LUTs built before v2.2 do not store it:
    their records are sorted by event id, so the 'extra_*' records come first when every archive id sorts after them."""
    z, m = lut.z, lut.meta
    if "rec_extra" in z:
        return z["rec_extra"].astype(int), "stored"
    n, nx = len(z["rec_n"]), int(m.get("records_extra") or 0)
    if nx == 0:
        return np.zeros(n, int), "no extra records"
    xf = lut.dir / "extra_events.txt"
    if xf.exists() and min(lut.train()) > max(xf.read_text().split()):
        s = np.zeros(n, int); s[:nx] = 1
        return s, "inferred from the build's event-id order"
    return None, "unknown"


def binned(x, edges):
    return np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)


def blabel(edges, i, unit=""):
    hi = edges[i + 1]
    return f"{edges[i]:g}-{'inf' if hi >= 1e8 else f'{hi:g}'}{unit}"


def records_decomposition(lut, k, rng, max_queries=60000):
    """delay(start) = mu(start) + eps on the LUT records (dominant cloud = first cloud of a record): mu by the
    leave-one-out mean of the k nearest records; var(eps) = mean(residual^2) k/(k+1). Within-cell variance =
    positional part (var of mu inside the cell) + var(eps)."""
    z = lut.z
    idx = np.flatnonzero(z["rec_n"] > 0)
    d = z["cl_delay_ns"][z["rec_first"][idx]].astype(float)
    x, y, cell = z["rec_du"][idx], z["rec_v"][idx], z["rec_cell"][idx]
    K = KNN(x, y, k + 1)
    q = np.sort(rng.choice(len(idx), size=min(max_queries, len(idx)), replace=False))
    mu, kd = np.empty(len(q)), np.empty(len(q))
    for j, i in enumerate(q):
        nb, dk = K.query(x[i], y[i])
        nb = nb[nb != i][:k]
        mu[j], kd[j] = d[nb].mean(), dk
    res = d[q] - mu
    cm = pd.Series(d).groupby(cell).transform("mean").to_numpy()
    dev2 = (d - cm) ** 2
    r = np.hypot(x, y)
    rows = []
    for name, m_all, m_q in [("all", np.ones(len(idx), bool), np.ones(len(q), bool))] + \
            [(f"r {blabel(R_BINS_MM, b, ' mm')}", binned(r, R_BINS_MM) == b, binned(r[q], R_BINS_MM) == b)
             for b in range(len(R_BINS_MM) - 1)]:
        if m_q.sum() < 20:
            continue
        vt = float(np.mean(dev2[m_all])); ve = float(np.mean(res[m_q] ** 2) * k / (k + 1))
        rows.append({"subset": name, "records": int(m_all.sum()), "within_cell_rms_ns": np.sqrt(vt),
                     "residual_rms_ns": np.sqrt(ve), "positional_within_cell_rms_ns": np.sqrt(max(vt - ve, 0.0)),
                     "positional_fraction_of_within_cell_variance": max(vt - ve, 0.0) / vt if vt > 0 else None})
    src, how = rec_source(lut)
    if src is not None:
        for s, nm in ((0, "archive records"), (1, "extra records")):
            m_all, m_q = src[idx] == s, src[idx][q] == s
            if m_q.sum() >= 20:
                vt = float(np.mean(dev2[m_all])); ve = float(np.mean(res[m_q] ** 2) * k / (k + 1))
                rows.append({"subset": nm, "records": int(m_all.sum()), "within_cell_rms_ns": np.sqrt(vt),
                             "residual_rms_ns": np.sqrt(ve), "positional_within_cell_rms_ns": np.sqrt(max(vt - ve, 0.0)),
                             "positional_fraction_of_within_cell_variance": max(vt - ve, 0.0) / vt if vt > 0 else None})
    return {"k": k, "query_records": int(len(q)), "records_with_ions": int(len(idx)), "record_source": how,
            "kth_distance_um_median": float(1e3 * np.median(kd)), "rows": rows,
            "note": "residual = delay - leave-one-out mean of the k nearest records; its variance estimates the stochastic "
                    "part (k/(k+1) corrects for the mean's own noise; smoothing bias where mu curves inflates it slightly)"}


def load_clouds(extract, vfast, events, variant):
    """True and generated clouds of the events, joined with the start of their primary (event, replica, primary)."""
    T, G = [], []
    for eid in events:
        pr = read_primaries(extract, eid).drop_duplicates("primary")[["primary", "k0", "du0_mm", "v0_mm", "w0_mm", "t0_ns",
                                                                       "cluster"]]
        T.append(pd.read_csv(Path(extract) / f"{eid}.moments.csv").merge(pr, on="primary", how="left").assign(event=eid, replica=-1))
        for gp in sorted((Path(vfast) / "moments" / variant).glob(f"{eid}.r*.moments.csv")):
            rep = int(gp.name[len(eid) + 2: len(eid) + 5])
            G.append(pd.read_csv(gp).merge(pr, on="primary", how="left").assign(event=eid, replica=rep))
    out = []
    for D in (T, G):
        D = pd.concat(D, ignore_index=True) if D else pd.DataFrame()
        if len(D):
            D["dk"] = D.wire - D.k0
            D["delay_ns"] = D.t_ns - D.t0_ns
            D["r_start_mm"] = np.hypot(D.du0_mm, D.v0_mm)
            D["n_clouds_primary"] = D.groupby(["event", "replica", "primary"]).N_fC.transform("size")
        out.append(D)
    return out


def dominant(D):
    i = D.groupby(["event", "replica", "primary"]).N_fC.idxmax()
    return D.loc[i.to_numpy()].reset_index(drop=True)


def boot_sigma(fn, n_events, B, rng):
    v = [fn(rng.integers(n_events, size=n_events)) for _ in range(B)]
    v = np.array([x for x in v if x is not None and np.isfinite(x)])
    sd = float(np.std(v)) if len(v) > 1 else None
    return sd if sd is not None and sd > 1e-12 * (1.0 + float(np.max(np.abs(v)))) else None   # one event: no spread


def per_event_sums(D, ev_index, keys, vals):
    """sum of vals per (event index, key bin): array [n_events, n_bins] for each val column."""
    e = D.event.map(ev_index).to_numpy()
    nb = int(keys.max()) + 1 if len(keys) else 1
    out = []
    for v in vals:
        a = np.zeros((len(ev_index), nb)); np.add.at(a, (e, keys), v); out.append(a)
    return out


def weighted_bins(T, G, ev_index, nrep, label, tkey, gkey, labels, qty, B, rng):
    """Charge-weighted mean of qty per bin, true vs generated (replicas pooled), with event-bootstrap sigma of the
    difference and each bin's contribution to the difference of the overall charge-weighted mean."""
    tq, tn = per_event_sums(T, ev_index, tkey, [T.N_fC.to_numpy(), (T.N_fC * T[qty]).to_numpy()])
    gq, gn = per_event_sums(G, ev_index, gkey, [G.N_fC.to_numpy(), (G.N_fC * G[qty]).to_numpy()])
    nb = max(tq.shape[1], gq.shape[1])
    pad = lambda a: np.pad(a, ((0, 0), (0, nb - a.shape[1])))
    tq, tn, gq, gn = pad(tq), pad(tn), pad(gq) / nrep, pad(gn) / nrep

    def stats(ix):
        TQ, TN, GQ, GN = tq[ix].sum(0), tn[ix].sum(0), gq[ix].sum(0), gn[ix].sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return TN / TQ, GN / GQ, GN / GQ.sum() - TN / TQ.sum(), TQ / TQ.sum(), GQ / GQ.sum()
    allx = np.arange(len(ev_index))
    mt, mg, contrib, ft, fg = stats(allx)
    bs = []
    for _ in range(B):
        s_ = stats(rng.integers(len(allx), size=len(allx)))
        bs.append(np.r_[s_[1] - s_[0], s_[2]])
    sd = np.nanstd(np.array(bs), axis=0)
    sd = np.where(sd > 1e-12, sd, np.nan)
    rows = []
    for b in range(nb):
        if ft[b] == 0 and fg[b] == 0:
            continue
        rows.append({"binning": label, "bin": labels[b] if b < len(labels) else str(b), "charge_share_true": ft[b],
                     "charge_share_gen": fg[b], f"{qty}_qw_true": mt[b], f"{qty}_qw_gen": mg[b], "diff": mg[b] - mt[b],
                     "diff_sigma": sd[b], "z": (mg[b] - mt[b]) / sd[b] if np.isfinite(sd[b]) else None,
                     "contribution_to_overall_diff": contrib[b], "contribution_sigma": sd[nb + b]})
    return rows


def pair_stats(P, events, B, rng):
    """Pooled same-cluster delay-difference RMS per variant vs true; separation bins; same-record fraction."""
    ev_index = {e: i for i, e in enumerate(events)}
    P = P[P.event.isin(ev_index)].copy()
    P["e"] = P.event.map(ev_index)
    P["sep"] = binned(1e3 * P.d_uv_mm.to_numpy(), SEP_BINS_UM)
    nrep = P[P.variant != "true"].groupby("variant").replica.nunique().to_dict()
    nb = len(SEP_BINS_UM) - 1

    def sums(V):
        s2 = np.zeros((len(events), nb)); n = np.zeros((len(events), nb))
        np.add.at(s2, (V.e.to_numpy(), V.sep.to_numpy()), V.dt_ns.to_numpy() ** 2); np.add.at(n, (V.e.to_numpy(), V.sep.to_numpy()), 1)
        return s2, n
    ts2, tn = sums(P[P.variant == "true"])
    tabs = P[P.variant == "true"].dt_ns.abs().to_numpy()
    out = {"true_pairs": int(tn.sum()), "true_pooled_rms_ns": float(np.sqrt(ts2.sum() / tn.sum())) if tn.sum() else None,
           "variants": {}}
    for v in sorted(set(P.variant) - {"true"}):
        V = P[P.variant == v]
        gs2, gn = sums(V)

        def diff(ix):
            a, b = gn[ix].sum(), tn[ix].sum()
            return np.sqrt(gs2[ix].sum() / a) - np.sqrt(ts2[ix].sum() / b) if a and b else None
        allx = np.arange(len(events))
        sd = boot_sigma(diff, len(events), B, rng)
        rows = []
        for b in range(nb):
            if tn[:, b].sum() == 0 and gn[:, b].sum() == 0:
                continue
            fb = lambda ix: (np.sqrt(gs2[ix, b].sum() / gn[ix, b].sum()) - np.sqrt(ts2[ix, b].sum() / tn[ix, b].sum())
                             if gn[ix, b].sum() and tn[ix, b].sum() else None)
            sdb = boot_sigma(fb, len(events), max(B // 2, 50), rng)
            rows.append({"separation_um": blabel(SEP_BINS_UM, b), "pairs_true": int(tn[:, b].sum()),
                         "pairs_gen_per_replica": float(gn[:, b].sum() / nrep[v]),
                         "rms_true_ns": float(np.sqrt(ts2[:, b].sum() / tn[:, b].sum())) if tn[:, b].sum() else None,
                         "rms_gen_ns": float(np.sqrt(gs2[:, b].sum() / gn[:, b].sum())) if gn[:, b].sum() else None,
                         "diff_sigma": sdb})
        sr = V.same_record.dropna()
        g_pooled = float(np.sqrt(gs2.sum() / gn.sum())) if gn.sum() else None
        d = diff(allx)
        out["variants"][v] = {"replicas": nrep[v], "pairs_per_replica": float(gn.sum() / nrep[v]), "pooled_rms_ns": g_pooled,
                              "pooled_diff_ns": d, "pooled_diff_sigma": sd, "z": d / sd if (d is not None and sd) else None,
                              "ks_abs_dt_vs_true": ks(V.dt_ns.abs().to_numpy(), tabs),
                              "same_record_fraction": float(sr.astype(float).mean()) if len(sr) else None,
                              "same_wire_fraction": float(V.same_wire.astype(float).mean()) if len(V) else None,
                              "by_separation": rows}
    out["true_same_wire_fraction"] = float(P[P.variant == "true"].same_wire.astype(float).mean()) if tn.sum() else None
    return out


def pairs_from_moments(T, G):
    """Same-cluster pairs from moments (dominant = largest-charge cloud) when pairs.csv.gz is absent (older outputs)."""
    rows = []
    for name, D in (("true", T), ("lut_real_heed", G)):
        if not len(D):
            continue
        dd = dominant(D)
        dd = dd[dd.cluster >= 0]
        for (e, rp, c), g in dd.groupby(["event", "replica", "cluster"]):
            if len(g) < 2:
                continue
            u = 3.0 * g.k0.to_numpy() + g.du0_mm.to_numpy(); v = g.v0_mm.to_numpy(); w = g.w0_mm.to_numpy()
            t = g.delay_ns.to_numpy(); wi = g.wire.to_numpy(); p = g.primary.to_numpy()
            for i in range(len(g)):
                for j in range(i + 1, len(g)):
                    rows.append((name, rp, e, c, p[i], p[j], float(np.hypot(u[i] - u[j], v[i] - v[j])),
                                 float(np.sqrt((u[i] - u[j]) ** 2 + (v[i] - v[j]) ** 2 + (w[i] - w[j]) ** 2)),
                                 t[i] - t[j], bool(wi[i] == wi[j]), None))
    return pd.DataFrame(rows, columns=PAIR_COLS)


def tail_table(T, G, label, tkey, gkey, labels):
    rows = []
    for b in sorted(set(tkey) | set(gkey)):
        t, g = T[tkey == b], G[gkey == b]
        r = {"binning": label, "bin": labels[b] if b < len(labels) else str(b), "clouds_true": int(len(t)),
             "clouds_gen": int(len(g))}
        for nm, D in (("true", t), ("gen", g)):
            x, q = D.r_eff_um.to_numpy(), D.N_fC.to_numpy()
            r[f"rms_{nm}"] = float(np.std(x)) if len(x) else None
            for th in (25.0, 30.0):
                r[f"P_gt{th:g}_{nm}"] = float(np.mean(x > th)) if len(x) else None
                r[f"Pq_gt{th:g}_{nm}"] = float(np.sum(q * (x > th)) / np.sum(q)) if len(x) and np.sum(q) > 0 else None
        rows.append(r)
    return rows


def cmd_diagnose(a):
    import warnings
    warnings.simplefilter("ignore", RuntimeWarning)               # empty bins and one-event bootstraps give NaN / None
    lut = LUT(a.lut)
    vf = Path(a.vfast)
    vj = json.loads((vf / "validate_fast.json").read_text())
    out = new_dir(a.report)
    rng = np.random.default_rng(7)
    fe = read_events_table(vf / "fast_chain_events.csv")
    events = sorted(fe[fe.variant == "true"].event.unique())
    if Path(vj["lut"]).resolve() != lut.dir.resolve():
        print(f"NOTE: {vf} was made with LUT {vj['lut']}; the record decomposition uses {lut.dir}")
    if set(events) - set(lut.holdout()):
        die("the validate-fast events are not all held-out events of this LUT")
    rep = {"version": VERSION, "lut": str(lut.dir.resolve()), "vfast": str(vf.resolve()), "events": len(events),
           "draw": vj.get("draw") or {"draw": "cell", "k": None, "note": "validate-fast output before v2.2 (cell draw)"}}
    # 1 records
    rep["records_delay_decomposition"] = records_decomposition(lut, a.k_decomp, rng)
    T, G = load_clouds(a.extract, vf, events, "lut_real_heed")
    if not len(G):
        die(f"no lut_real_heed moments in {vf}/moments")
    nrep = G.replica.nunique()
    ev_index = {e: i for i, e in enumerate(events)}
    # 2 paired per-primary delay residual (dominant clouds of the same real primary)
    Td, Gd = dominant(T), dominant(G)
    M = Gd.merge(Td[["event", "primary", "delay_ns", "N_fC", "r_eff_um"]], on=["event", "primary"], suffixes=("", "_true"))
    M["res"] = M.delay_ns - M.delay_ns_true
    eps = {r["subset"]: r["residual_rms_ns"] for r in rep["records_delay_decomposition"]["rows"]}
    e_ix = M.event.map(ev_index).to_numpy()
    s2 = np.bincount(e_ix, weights=M.res.to_numpy() ** 2, minlength=len(events)); nn = np.bincount(e_ix, minlength=len(events))
    rows = []
    for nm, m in [("all", np.ones(len(M), bool))] + [(f"r {blabel(R_BINS_MM, b, ' mm')}", binned(M.r_start_mm.to_numpy(), R_BINS_MM) == b)
                                                   for b in range(len(R_BINS_MM) - 1)]:
        x = M.res[m].to_numpy()
        if len(x) < 10:
            continue
        floor = eps.get(nm if nm != "all" else "all")
        rms = float(np.sqrt(np.mean(x ** 2)))
        rows.append({"subset": nm, "primaries_x_replicas": int(len(x)), "mean_ns": float(np.mean(x)), "rms_ns": rms,
                     "robust_sigma_ns": float(1.4826 * np.median(np.abs(x - np.median(x)))),
                     "frac_abs_gt_5ns": float(np.mean(np.abs(x) > 5)),
                     "floor_sqrt2_eps_ns": float(np.sqrt(2) * floor) if floor else None,
                     "positional_mismatch_rms_ns": float(np.sqrt(max(rms ** 2 - 2 * floor ** 2, 0))) if floor else None})
    rep["paired_delay_residual"] = {"rows": rows, "rms_sigma_event_bootstrap": boot_sigma(
        lambda ix: np.sqrt(s2[ix].sum() / nn[ix].sum()) if nn[ix].sum() else None, len(events), a.bootstrap, rng),
        "definition": "delay(gen) - delay(true) of the largest-charge cloud of the SAME real Heed primary; with an exact "
                      "position-conditional draw its rms is sqrt(2) x the stochastic rms (floor); the excess is positional"}
    # 3 same-cluster pairs
    pp = vf / "pairs.csv.gz"
    P = read_pairs(pp) if pp.exists() else pairs_from_moments(T, G)
    rep["same_cluster_pairs"] = {"source": "pairs.csv.gz" if pp.exists() else "moments (older output: no pairs.csv.gz; "
                                 "dominant = largest-charge cloud, lut_real_heed only)", **pair_stats(P, events, a.bootstrap, rng)}
    # 4 A_event and S1_event: event level and charge-weighted cloud level
    def ev_level(D, q):
        return D.assign(w=D.N_fC * D[q]).groupby(["event", "replica"]).agg(num=("w", "sum"), den=("N_fC", "sum")).reset_index()
    rep["event_asymmetry"] = {}
    for q in ("A", "S1"):
        te, ge = ev_level(T, q), ev_level(G, q)
        te["Aev"], ge["Aev"] = te.num / te.den, ge.num / ge.den
        gm = ge.groupby("event")[["num", "den", "Aev"]].mean()
        tm = te.set_index("event")[["num", "den", "Aev"]].reindex(events); gm = gm.reindex(events)
        d = (gm.Aev - tm.Aev).to_numpy()
        ok = np.isfinite(d)
        sd = boot_sigma(lambda ix: float(np.nanmean(d[ix])), len(d), a.bootstrap, rng)
        pr = lambda ix: gm.num.to_numpy()[ix].sum() / gm.den.to_numpy()[ix].sum() - tm.num.to_numpy()[ix].sum() / tm.den.to_numpy()[ix].sum()
        sdp = boot_sigma(pr, len(events), a.bootstrap, rng)
        sec = {"event_mean_true": float(np.nanmean(tm.Aev)), "event_mean_gen": float(np.nanmean(gm.Aev)),
               "paired_diff": float(np.nanmean(d[ok])), "paired_diff_sigma": sd, "z": float(np.nanmean(d[ok]) / sd) if sd else None,
               "pooled_ratio_true": float(tm.num.sum() / tm.den.sum()), "pooled_ratio_gen": float(gm.num.sum() / gm.den.sum()),
               "pooled_ratio_diff_sigma": sdp, "numerator_mean_true": float(tm.num.mean()), "numerator_mean_gen": float(gm.num.mean()),
               "denominator_mean_true": float(tm.den.mean()), "denominator_mean_gen": float(gm.den.mean()),
               "cloud_mean_true": float(T[q].mean()), "cloud_mean_gen": float(G[q].mean()),
               "cloud_qweighted_true": float(np.sum(T.N_fC * T[q]) / T.N_fC.sum()),
               "cloud_qweighted_gen": float(np.sum(G.N_fC * G[q]) / G.N_fC.sum())}
        sec["charge_correlation_term_true"] = sec["cloud_qweighted_true"] - sec["cloud_mean_true"]
        sec["charge_correlation_term_gen"] = sec["cloud_qweighted_gen"] - sec["cloud_mean_gen"]
        qe = np.quantile(T.N_fC, [0, .2, .4, .6, .8, 1.0]); qe[0], qe[-1] = -np.inf, np.inf
        qlab = [f"N q{20 * i}-{20 * (i + 1)}%" for i in range(5)]
        dk_t = np.clip(T.dk.to_numpy(), -1, 1) + 1; dk_g = np.clip(G.dk.to_numpy(), -1, 1) + 1
        mul_t = (T.n_clouds_primary.to_numpy() > 1).astype(int); mul_g = (G.n_clouds_primary.to_numpy() > 1).astype(int)
        tabs = []
        for label, tk, gk, labs in (
                ("cloud charge quintile", binned(T.N_fC.to_numpy(), qe), binned(G.N_fC.to_numpy(), qe), qlab),
                ("start v [mm] (signed)", binned(T.v0_mm.to_numpy(), V_BINS_MM), binned(G.v0_mm.to_numpy(), V_BINS_MM),
                 [blabel(V_BINS_MM, i) for i in range(len(V_BINS_MM) - 1)]),
                ("start |du| [mm]", binned(np.abs(T.du0_mm.to_numpy()), DU_BINS_MM), binned(np.abs(G.du0_mm.to_numpy()), DU_BINS_MM),
                 [blabel(DU_BINS_MM, i) for i in range(len(DU_BINS_MM) - 1)]),
                ("collecting wire - start wire", dk_t, dk_g, ["<= -1", "0", ">= +1"]),
                ("clouds of the primary", mul_t, mul_g, ["1 (single wire)", ">= 2 (shared)"])):
            tabs += weighted_bins(T, G, ev_index, nrep, label, tk, gk, labs, q, max(a.bootstrap // 2, 100), rng)
        sec["by_bin"] = tabs
        rep["event_asymmetry"][q] = sec
    # 5 r_eff tail
    def tail_summary(D):
        x, w = D.r_eff_um.to_numpy(), D.N_fC.to_numpy()
        r = {"clouds": int(len(x)), "mean": float(np.mean(x)), "rms": float(np.std(x)),
             **{f"q{p}": float(np.percentile(x, p)) for p in (50, 90, 99, 99.9)}, "max": float(np.max(x)),
             "rms_without_r_gt_40um": float(np.std(x[x <= 40]))}
        for th in R_EFF_TAIL_UM:
            r[f"P_gt{th:g}"] = float(np.mean(x > th)); r[f"Pq_gt{th:g}"] = float(np.sum(w * (x > th)) / np.sum(w))
        return r
    tails = {"true": tail_summary(T), "gen": tail_summary(G)}
    rb_t, rb_g = binned(T.r_start_mm.to_numpy(), R_BINS_MM), binned(G.r_start_mm.to_numpy(), R_BINS_MM)
    qe = np.quantile(T.N_fC, [0, .2, .4, .6, .8, 1.0]); qe[0], qe[-1] = -np.inf, np.inf
    tails["by_bin"] = (tail_table(T, G, "start distance to wire [mm]", rb_t, rb_g, [blabel(R_BINS_MM, i) for i in range(len(R_BINS_MM) - 1)])
                       + tail_table(T, G, "cloud charge quintile", binned(T.N_fC.to_numpy(), qe), binned(G.N_fC.to_numpy(), qe),
                                    [f"N q{20 * i}-{20 * (i + 1)}%" for i in range(5)])
                       + tail_table(T, G, "clouds of the primary", (T.n_clouds_primary.to_numpy() > 1).astype(int),
                                    (G.n_clouds_primary.to_numpy() > 1).astype(int), ["1", ">= 2"]))
    z = lut.z
    src, how = rec_source(lut)
    if src is not None:
        crec = np.repeat(np.arange(len(z["rec_n"])), z["rec_n"])
        cs = src[crec]
        for s, nm in ((0, "lut_archive_records"), (1, "lut_extra_records")):
            m = cs == s
            if m.sum():
                tails[nm] = tail_summary(pd.DataFrame({"r_eff_um": z["cl_r_eff_um"][m], "N_fC": z["cl_N_fC"][m]}))
        tails["lut_record_source"] = how
    rep["r_eff_tail"] = tails
    # 6 cloud-level distributions (KS screening, as validate)
    rep["cloud_ks"] = [{"quantity": k, "ks": ks(T[k], G[k]),
                        "ks_crit_95": float(1.36 * np.sqrt((len(T) + len(G)) / (len(T) * len(G))))}
                       for k in ("N_fC", "delay_ns", "r_eff_um", "C1", "S1", "C2", "S2", "A")]
    jwrite(out / "diagnose.json", rep)
    md = diagnose_md(rep)
    (out / "diagnose.md").write_text(md)
    print(md)
    print(f"DIAG={out}")


def diagnose_md(r):
    f = lambda x, n=4: "–" if x is None else (f"{x:.{n}g}" if isinstance(x, float) else str(x))
    dr = r["draw"]
    L = [f"# Diagnose: {dr.get('draw')}{'' if not dr.get('k') else ' k=' + str(dr['k'])} ({r['events']} events)", "",
         f"LUT {r['lut']}  \nvalidate-fast {r['vfast']}", ""]
    d = r["records_delay_decomposition"]
    L += [f"## 1. Delay on the LUT records = mu(start) + residual (k = {d['k']}, k-th neighbour median "
          f"{d['kth_distance_um_median']:.1f} um; {d['query_records']} of {d['records_with_ions']} records; source "
          f"{d['record_source']})", "", "| subset | records | within-cell rms | residual (stochastic) rms | positional rms | positional share of var |",
          "|---|---|---|---|---|---|"]
    for x in d["rows"]:
        L.append(f"| {x['subset']} | {x['records']} | {f(x['within_cell_rms_ns'])} | {f(x['residual_rms_ns'])} | "
                 f"{f(x['positional_within_cell_rms_ns'])} | {f(x['positional_fraction_of_within_cell_variance'], 3)} |")
    p = r["paired_delay_residual"]
    L += ["", f"## 2. Paired delay residual gen - true, same real primary (rms bootstrap sigma {f(p['rms_sigma_event_bootstrap'], 2)} ns)", "",
          "| subset | n | mean | rms | robust sigma | floor sqrt2*eps | positional mismatch rms |", "|---|---|---|---|---|---|---|"]
    for x in p["rows"]:
        L.append(f"| {x['subset']} | {x['primaries_x_replicas']} | {f(x['mean_ns'], 3)} | {f(x['rms_ns'])} | {f(x['robust_sigma_ns'])} | "
                 f"{f(x['floor_sqrt2_eps_ns'])} | {f(x['positional_mismatch_rms_ns'])} |")
    s = r["same_cluster_pairs"]
    L += ["", f"## 3. Same-cluster pairs (pooled over pairs; source {s['source']}); true pooled rms "
          f"{f(s['true_pooled_rms_ns'])} ns from {s['true_pairs']} pairs", ""]
    for v, x in s["variants"].items():
        L += [f"**{v}**: pooled rms {f(x['pooled_rms_ns'])} ns, diff {f(x['pooled_diff_ns'], 3)} ± {f(x['pooled_diff_sigma'], 2)} "
              f"(z {f(x['z'], 3)}); KS |dt| {f(x['ks_abs_dt_vs_true'], 3)}; same record {f(x['same_record_fraction'], 3)}; "
              f"same wire {f(x['same_wire_fraction'], 3)} (true {f(s['true_same_wire_fraction'], 3)})", "",
              "| separation [um] | pairs true | pairs gen/replica | rms true | rms gen | diff sigma |", "|---|---|---|---|---|---|"]
        for b in x["by_separation"]:
            L.append(f"| {b['separation_um']} | {b['pairs_true']} | {f(b['pairs_gen_per_replica'])} | {f(b['rms_true_ns'])} | "
                     f"{f(b['rms_gen_ns'])} | {f(b['diff_sigma'], 2)} |")
        L.append("")
    for q, e in r["event_asymmetry"].items():
        L += [f"## 4. {q}_event = sum(Q {q}) / sum(Q)", "",
              f"event mean true {f(e['event_mean_true'])} gen {f(e['event_mean_gen'])}: paired diff {f(e['paired_diff'], 3)} ± "
              f"{f(e['paired_diff_sigma'], 2)} (z {f(e['z'], 3)}); pooled ratio true {f(e['pooled_ratio_true'])} gen "
              f"{f(e['pooled_ratio_gen'])} (± {f(e['pooled_ratio_diff_sigma'], 2)}); numerator {f(e['numerator_mean_true'])} / "
              f"{f(e['numerator_mean_gen'])}, denominator {f(e['denominator_mean_true'])} / {f(e['denominator_mean_gen'])}  ",
              f"cloud mean {q} true {f(e['cloud_mean_true'])} gen {f(e['cloud_mean_gen'])}; charge-weighted true "
              f"{f(e['cloud_qweighted_true'])} gen {f(e['cloud_qweighted_gen'])}; charge-correlation term true "
              f"{f(e['charge_correlation_term_true'], 3)} gen {f(e['charge_correlation_term_gen'], 3)}", "",
              f"| binning | bin | Q share true | Q share gen | {q} (Q-wt) true | gen | diff ± sigma | contribution to overall diff ± sigma |",
              "|---|---|---|---|---|---|---|---|"]
        for b in e["by_bin"]:
            L.append(f"| {b['binning']} | {b['bin']} | {f(b['charge_share_true'], 3)} | {f(b['charge_share_gen'], 3)} | "
                     f"{f(b[q + '_qw_true'], 3)} | {f(b[q + '_qw_gen'], 3)} | {f(b['diff'], 2)} ± {f(b['diff_sigma'], 2)} | "
                     f"{f(b['contribution_to_overall_diff'], 2)} ± {f(b['contribution_sigma'], 2)} |")
        L.append("")
    t = r["r_eff_tail"]
    L += ["## 5. r_eff tail [um]", "", "| sample | clouds | mean | rms | rms (r <= 40) | q99 | q99.9 | max | P>25 | P>30 | P>40 | "
          "Q-wt P>30 | Q-wt P>40 |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for nm in ("true", "gen", "lut_archive_records", "lut_extra_records"):
        if nm in t:
            x = t[nm]
            L.append(f"| {nm} | {x['clouds']} | {f(x['mean'])} | {f(x['rms'])} | {f(x['rms_without_r_gt_40um'])} | {f(x['q99'])} | "
                     f"{f(x['q99.9'])} | {f(x['max'])} | {f(x['P_gt25'], 3)} | {f(x['P_gt30'], 3)} | {f(x['P_gt40'], 3)} | "
                     f"{f(x['Pq_gt30'], 3)} | {f(x['Pq_gt40'], 3)} |")
    L += ["", "| binning | bin | clouds true | rms true | rms gen | P>30 true | P>30 gen | Q-wt P>30 true | Q-wt P>30 gen |",
          "|---|---|---|---|---|---|---|---|---|"]
    for b in t["by_bin"]:
        L.append(f"| {b['binning']} | {b['bin']} | {b['clouds_true']} | {f(b['rms_true'])} | {f(b['rms_gen'])} | "
                 f"{f(b['P_gt30_true'], 3)} | {f(b['P_gt30_gen'], 3)} | {f(b['Pq_gt30_true'], 3)} | {f(b['Pq_gt30_gen'], 3)} |")
    L += ["", "## 6. Cloud-level KS (lut_real_heed vs true; replicas pooled: a screening flag, not a test)", "",
          " ".join(f"{x['quantity']} {f(x['ks'], 3)}" for x in r["cloud_ks"]) + f" (95% crit {f(r['cloud_ks'][0]['ks_crit_95'], 3)})", ""]
    return "\n".join(L) + "\n"


SELECT_RULE = ("among the draw settings without a cloud-level KS screening flag (lut_real_heed vs true), take the smallest "
               "|z| of the pooled same-cluster delay-difference RMS (lut_real_heed vs true); among settings within 0.5 of "
               "that |z|, take the smoothest one (largest k; the cell draw counts as the largest)")


def cmd_diag_table(a):
    rows = []
    for d in a.diags:
        r = json.loads((Path(d) / "diagnose.json").read_text())
        dr = r["draw"]; v = r["same_cluster_pairs"]["variants"].get("lut_real_heed", {})
        pr = r["paired_delay_residual"]["rows"][0]; ae = r["event_asymmetry"]["A"]; t = r["r_eff_tail"]
        ksr = max(x["ks"] / x["ks_crit_95"] for x in r["cloud_ks"] if x["ks"] is not None)
        rows.append({"diag": str(Path(d).resolve()), "draw": dr.get("draw"), "k": dr.get("k"), "events": r["events"],
                     "pairs_true_rms": r["same_cluster_pairs"]["true_pooled_rms_ns"], "pairs_gen_rms": v.get("pooled_rms_ns"),
                     "pairs_z": v.get("z"), "pairs_diff": v.get("pooled_diff_ns"), "pairs_ks_abs_dt": v.get("ks_abs_dt_vs_true"), "same_record": v.get("same_record_fraction"),
                     "residual_rms": pr["rms_ns"], "residual_floor": pr["floor_sqrt2_eps_ns"],
                     "positional_mismatch": pr["positional_mismatch_rms_ns"], "A_event_diff": ae["paired_diff"], "A_event_z": ae["z"],
                     "S1_event_z": r["event_asymmetry"]["S1"]["z"], "r_eff_rms_true": t["true"]["rms"], "r_eff_rms_gen": t["gen"]["rms"],
                     "Pq_r_eff_gt30_true": t["true"]["Pq_gt30"], "Pq_r_eff_gt30_gen": t["gen"]["Pq_gt30"],
                     "cloud_ks_max_over_crit": ksr})
    D = pd.DataFrame(rows)
    for c in ("pairs_z", "pairs_diff", "pairs_true_rms", "cloud_ks_max_over_crit"):
        D[c] = pd.to_numeric(D[c], errors="coerce")
    D["k_order"] = [np.inf if x == "cell" else (k or 0) for x, k in zip(D.draw, D.k)]
    D = D.sort_values("k_order").reset_index(drop=True)
    res = {"version": VERSION, "rows": rows}
    if a.select:
        D["score"], tol, notes = D.pairs_z.abs(), 0.5, []
        if D.score.isna().any():                      # no bootstrap spread (e.g. a single event): relative difference
            D["score"], tol = (D.pairs_diff / D.pairs_true_rms).abs(), 0.05
            notes.append("no bootstrap z for every setting (too few events): score = |pooled diff| / true rms, tolerance 0.05")
        c = D[(D.cloud_ks_max_over_crit <= 1) & D.score.notna()]
        if not len(c):
            c = D[D.score.notna()]
            notes.append("every setting has a cloud-level KS flag; rule applied to all")
        if not len(c):
            die("no setting has a same-cluster pair comparison")
        best = c.score.min()
        ch = c[c.score <= best + tol].sort_values("k_order").iloc[-1]
        res.update({"rule": SELECT_RULE, "select_notes": notes,
                    "chosen": {"draw": ch.draw, "k": None if ch.draw == "cell" else int(ch.k),
                               "pairs_z": None if pd.isna(ch.pairs_z) else float(ch.pairs_z), "score": float(ch.score), "diag": ch.diag}})
    jwrite(Path(a.out), res)
    f = lambda x, n=4: "–" if x is None or (isinstance(x, float) and not np.isfinite(x)) else (f"{x:.{n}g}" if isinstance(x, float) else str(x))
    print("| draw | k | events | pairs rms true | gen | z | KS abs dt | same record | residual rms | floor | positional | "
          "A_event diff (z) | S1_event z | r_eff rms true / gen | Q-wt P(r>30) true / gen | cloud KS/crit max |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in D.itertuples():
        print(f"| {r.draw} | {f(r.k if r.draw == 'knn' else None)} | {r.events} | {f(r.pairs_true_rms)} | {f(r.pairs_gen_rms)} | "
              f"{f(r.pairs_z, 3)} | {f(r.pairs_ks_abs_dt, 3)} | {f(r.same_record, 3)} | {f(r.residual_rms)} | {f(r.residual_floor)} | "
              f"{f(r.positional_mismatch)} | {f(r.A_event_diff, 3)} ({f(r.A_event_z, 3)}) | {f(r.S1_event_z, 3)} | "
              f"{f(r.r_eff_rms_true)} / {f(r.r_eff_rms_gen)} | {f(r.Pq_r_eff_gt30_true, 3)} / {f(r.Pq_r_eff_gt30_gen, 3)} | "
              f"{f(r.cloud_ks_max_over_crit, 3)} |")
    if a.select:
        print(f"rule: {SELECT_RULE}")
        for n in res["select_notes"]:
            print("note:", n)
        print(f"CHOSEN draw={res['chosen']['draw']} k={res['chosen']['k']} (score {res['chosen']['score']:.3g})")
    print(f"TABLE={a.out}")



def main():
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("build")
    b.add_argument("extract"); b.add_argument("lut")
    b.add_argument("--holdout-fraction", type=float, default=0.2); b.add_argument("--holdout-list")
    b.add_argument("--no-fold", action="store_true"); b.add_argument("--du-bin", type=float, default=0.1)
    b.add_argument("--v-bin", type=float, default=0.2); b.add_argument("--min-records", type=int, default=20)
    b.add_argument("--max-start-wire", type=int, default=1); b.add_argument("--extra"); b.add_argument("--exclude-list")
    g = sp.add_parser("generate")
    g.add_argument("lut"); g.add_argument("extract"); g.add_argument("out")
    g.add_argument("--events", default="holdout"); g.add_argument("--seed", type=int, default=1)
    g.add_argument("--replicas", type=int, default=1); g.add_argument("--oracle", action="store_true")
    g.add_argument("--allow-train", action="store_true")
    for x in (g,):
        x.add_argument("--draw", default="cell", choices=DRAWS); x.add_argument("--k", type=int)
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
    vf.add_argument("--draw", default="cell", choices=DRAWS); vf.add_argument("--k", type=int)
    bn = sp.add_parser("bench")
    bn.add_argument("lut"); bn.add_argument("extract"); bn.add_argument("out")
    bn.add_argument("--k2a-bin", required=True); bn.add_argument("--kernel", required=True)
    bn.add_argument("--events", type=int, default=40); bn.add_argument("--repeat", type=int, default=5)
    bn.add_argument("--k2a-repeat", type=int, default=5); bn.add_argument("--seed", type=int, default=1)
    bn.add_argument("--spread", default="empirical", choices=["empirical", "point"])
    bn.add_argument("--s0-outcomes", nargs="*", default=[]); bn.add_argument("--frame-tol-mm", type=float, default=0.25)
    bn.add_argument("--draw", default="cell", choices=DRAWS); bn.add_argument("--k", type=int)
    isp = sp.add_parser("inner-split")
    isp.add_argument("lut"); isp.add_argument("extract"); isp.add_argument("out_list")
    isp.add_argument("--fraction", type=float, default=0.2); isp.add_argument("--salt", default="inner-v1")
    bo = sp.add_parser("build-options")
    bo.add_argument("lut")
    dg = sp.add_parser("diagnose")
    dg.add_argument("lut"); dg.add_argument("extract"); dg.add_argument("vfast"); dg.add_argument("report")
    dg.add_argument("--k-decomp", type=int, default=20); dg.add_argument("--bootstrap", type=int, default=500)
    ld = sp.add_parser("landau")
    ld.add_argument("extract"); ld.add_argument("out"); ld.add_argument("--bg-min", type=float, default=50.0)
    mc = sp.add_parser("mip-chain")
    mc.add_argument("extract"); mc.add_argument("out"); mc.add_argument("--k2a-bin", required=True); mc.add_argument("--kernel", required=True)
    mc.add_argument("--events", type=int, default=0); mc.add_argument("--tp", default="25,50,100,200"); mc.add_argument("--example")
    dt = sp.add_parser("diag-table")
    dt.add_argument("out"); dt.add_argument("diags", nargs="+"); dt.add_argument("--select", action="store_true")
    ss = sp.add_parser("same-split")
    ss.add_argument("lut1"); ss.add_argument("lut2"); ss.add_argument("report")
    s = sp.add_parser("strips")
    s.add_argument("true"); s.add_argument("gen"); s.add_argument("report")
    a = ap.parse_args()
    {"build": cmd_build, "generate": cmd_generate, "validate": cmd_validate, "strips": cmd_strips, "same-split": cmd_same_split, "bench": cmd_bench,
     "ionization": cmd_ionization, "validate-fast": cmd_validate_fast, "inner-split": cmd_inner_split,
     "build-options": cmd_build_options, "diagnose": cmd_diagnose, "diag-table": cmd_diag_table,
     "landau": cmd_landau, "mip-chain": cmd_mip_chain}[a.cmd](a)


if __name__ == "__main__":
    main()
