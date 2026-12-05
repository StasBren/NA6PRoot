#!/usr/bin/env python3
"""PI chain from the central33 v2 full-waveform K2A replay of the 977 archived microscopic muons.

No Geant4, Heed, Garfield++ or LUT sampling: the archived Garfield++ cloud moments are evaluated by
k2a_waveforms_central33 (bounded central33 v2 evaluator + anode accumulation, 0-7000 ns, 10 ns), and this script
turns its compact output into the PI observables and ROOT inputs.

  manifest MIP_EVENTS EXTRACT OUT.csv [--pilot N_ACCEPTED N_BLOCKED]
        977 non-sealed muons of the frozen mip-chain (all, or a pilot: the first N previously accepted and the first N
        previously blocked), in the k2a_waveforms_central33 manifest format
  pilot RUN EXTRACT OLD_MIP_DIR OUT
        parity checks on a small run: physical strip labels, units, ion-charge integration, prompt electrons, omission
        accounting and waveform consistency, against the frozen-K2A mip-chain of the same muons
  analyze RUN EXTRACT OLD_MIP_DIR OUT [--seven-wire BATCH_CSV] [--tp 25,50,100,200] [--examples muon_0587]
        all checks on the full run, comparison with the 929 frozen-K2A accepted muons (and the seven-wire 100 ns
        replay where given), then mip_events.csv (same columns as the old mip-chain, for pi_landau_match.py),
        electron_gain.csv, mip_chain.json and root_inputs/ for pi_waveform_atlas_root.C

Definitions are those of the frozen mip-chain (primary_lut.py mip-chain): charge on a plane = sum over its strips;
integrated to t = floor(t / 10 ns) bins; CR-RC^3 stand-in shaper (impulse (t/tau)^3 e^(-t/tau), tau = Tp/3, unit
peak for a delta charge, output in fC-equivalent) applied to ion + approximate prompt-electron current; lead strip =
largest 0-7 us total charge. The amplifier is not the VMM3a response.
"""
import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("primary_lut", HERE / "primary_lut.py")
PL = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(PL)

TIMES = [25, 50, 100, 200, 500, 1000, 2000, 5000, 7000]
OMIT_ABS, OMIT_REL = 1e-3, 1e-6
TRIPLE = np.dtype([("s", "<i4"), ("b", "<i4"), ("v", "<f4")])
VERSION = "mip-chain-c33 v1"


def die(msg):
    sys.exit(f"MIP-CHAIN-C33 FAILED: {msg}")


def jwrite(path, obj):
    Path(path).write_text(json.dumps(PL.jsafe(obj), indent=1, allow_nan=False) + "\n")


def fresh(path):
    p = Path(path)
    if p.exists():
        die(f"{p} exists (refusing overwrite)")
    p.mkdir(parents=True)
    return p


# --------------------------------------------------------------------------------------------------------- run access
class Run:
    def __init__(self, d):
        self.dir = Path(d)
        self.meta = json.loads((self.dir / "run.json").read_text())
        if not self.meta.get("complete"):
            die(f"{d}: run.json not complete")
        self.ev = pd.read_csv(self.dir / "events.csv", dtype={"id": str, "U_strips": str, "V_strips": str, "class": str,
                                                                "k2a_status": str, "k2a_usable": str, "strict_usable": str},
                              keep_default_na=False)
        text = {"id", "source", "station", "U_strips", "V_strips", "class", "k2a_status", "k2a_usable", "strict_usable"}
        for c in self.ev.columns:
            if c not in text:      # blocked rows leave the waveform fields empty
                self.ev[c] = pd.to_numeric(self.ev[c].replace("", np.nan))
        for c in ("k2a_usable", "strict_usable"):
            if not self.ev[c].isin(["true", "false"]).all():
                die(f"{d}: {c} not true/false")
            self.ev[c] = self.ev[c] == "true"
        if not self.ev["class"].isin(["STRICT", "BOUNDED", "BLOCKED"]).all():
            die(f"{d}: unknown class")
        if not (self.ev.k2a_usable == self.ev["class"].isin(["STRICT", "BOUNDED"])).all():
            die(f"{d}: class and k2a_usable disagree")
        self.clouds = pd.read_csv(self.dir / "clouds_flagged.csv", dtype={"id": str, "status": str, "omitted": str},
                                  keep_default_na=False)
        self.clouds["omitted"] = self.clouds.omitted == "true"
        self.raw = np.memmap(self.dir / "waveforms.f32", dtype=np.uint8, mode="r") \
            if (self.dir / "waveforms.f32").stat().st_size else np.zeros(0, np.uint8)

    def accepted(self):
        return self.ev[self.ev.k2a_usable]

    def waves(self, row):
        """{plane: (strip labels, ion [n x nb], electron [n x nb])} in float64, fC/ns."""
        nb, o = int(row.nbins), int(row.wf_offset)
        n = {"U": int(row.nU), "V": int(row.nV)}
        ion = np.frombuffer(self.raw, np.float32, count=(n["U"] + n["V"]) * nb, offset=o).astype(float)
        ion = ion.reshape(n["U"] + n["V"], nb)
        o += ion.size * 4
        ne = {"U": int(row.neU), "V": int(row.neV)}
        tri = np.frombuffer(self.raw, TRIPLE, count=ne["U"] + ne["V"], offset=o)
        out, start = {}, 0
        for p, k0 in (("U", 0), ("V", n["U"])):
            labels = np.array([int(x) for x in str(getattr(row, f"{p}_strips")).split()], int)
            if len(labels) != n[p]:
                die(f"{row.id}: {p} strip label count {len(labels)} != {n[p]}")
            e = np.zeros((n[p], nb))
            t = tri[start:start + ne[p]]
            start += ne[p]
            if len(t) and (t["s"].min() < 0 or t["s"].max() >= n[p] or t["b"].min() < 0 or t["b"].max() >= nb):
                die(f"{row.id}: electron triple out of range")
            np.add.at(e, (t["s"], t["b"]), t["v"].astype(float))
            out[p] = (labels, ion[k0:k0 + n[p]], e)
        return out


def old_waves(old_dir, eid):
    d = Path(old_dir) / "k2a" / eid
    if not (d / "replay" / "waveforms.csv").exists():
        return None
    t, ion = PL.read_wave(d, "replay", "waveforms.csv")
    _, ele = PL.read_wave(d, "prompt", "prompt_waveforms.csv")
    out = {}
    for p in "UV":
        idx, I = ion[p]
        ide, E = ele[p]
        if len(ide) and not np.array_equal(ide, idx):
            die(f"{eid}: old prompt and replay strips differ")
        out[p] = (np.asarray(idx, int), I, E if len(ide) else np.zeros_like(I))
    return t, out


def read_old_mip(old_dir):
    d = pd.read_csv(Path(old_dir) / "mip_events.csv", dtype={"event": str, "k2a_status": str}, keep_default_na=False)
    d["k2a_usable"] = d.k2a_usable.astype(str).str.lower() == "true"
    return d.set_index("event")


# ------------------------------------------------------------------------------------------------------------ checks
def check_event(run, row, extract):
    """Structural checks of one event; returns a dict of measured quantities (raises via die on a hard failure)."""
    r = {"id": row.id, "class": row["class"]}
    mom = pd.read_csv(Path(extract) / f"{row.id}.moments.csv")
    q_mom = float(mom.N_fC.sum()) if len(mom) else 0.0
    r["charge_rel_diff_vs_moments"] = abs(row.charge_fC - q_mom) / max(q_mom, 1e-30)
    if r["charge_rel_diff_vs_moments"] > 1e-9:
        die(f"{row.id}: evaluator birth charge {row.charge_fC} != moments {q_mom}")
    cl = run.clouds[run.clouds.id == row.id]
    if row["class"] == "BOUNDED":
        stat = set(row.k2a_status.split("|")) - {"T_AFTER_WINDOW", "SHIFT_NEAR_TIE"}
        if stat != {"R_EFF_ABOVE_GRID"}:
            die(f"{row.id}: bounded omission with blocking statuses {stat}")
        if not (0 < row.omitted_fC <= OMIT_ABS and row.omitted_fC / row.charge_fC <= OMIT_REL):
            die(f"{row.id}: omitted charge {row.omitted_fC} fC outside the bounds")
        if not (len(cl) == int(row.omitted_clouds) and cl.omitted.all() and cl.status.str.contains("R_EFF_ABOVE_GRID").all()):
            die(f"{row.id}: omitted cloud census inconsistent")
        if abs(cl.N_fC.sum() - row.omitted_fC) > 1e-12 * max(1.0, row.omitted_fC):
            die(f"{row.id}: omitted cloud charge {cl.N_fC.sum()} != {row.omitted_fC}")
    elif row["class"] == "STRICT":
        if row.omitted_fC != 0 or len(cl):
            die(f"{row.id}: strict event with omission or blocking clouds")
    else:
        if row.k2a_usable or not len(cl) or (cl.omitted.any() if len(cl) else False):
            die(f"{row.id}: blocked event census inconsistent")
        return r
    w = run.waves(row)
    worst = 0.0
    for p in "UV":
        labels, I, E = w[p]
        if np.any(np.diff(labels) <= 0):
            die(f"{row.id}: {p} strip labels not ascending")
        for kind, A in (("ion", I), ("electron", E)):
            tot = A.sum() * 10.0
            ref = getattr(row, f"{p}_{kind}_total_fC")
            worst = max(worst, abs(tot - ref) / max(abs(ref), 1e-12))
            for t in TIMES:
                q = A[:, : t // 10].sum() * 10.0
                ref = getattr(row, f"{p}_{kind}_fC_t{t}")
                worst = max(worst, abs(q - ref) / max(abs(ref), 1e-9))
    r["binary_vs_csv_max_rel"] = worst
    if worst > 1e-5:
        die(f"{row.id}: float32 waveforms disagree with the double integrals ({worst})")
    r["electron_over_ion_UV_t100"] = (row.U_electron_fC_t100 + row.V_electron_fC_t100) / max(row.U_ion_fC_t100 + row.V_ion_fC_t100, 1e-30)
    return r


def compare_old(run, row, old_dir, old_row):
    """New central33 vs frozen K2A (old kernel) on the same muon, both accepted."""
    o = old_waves(old_dir, row.id)
    if o is None:
        return None
    t_old, ow = o
    if len(t_old) != int(row.nbins):
        die(f"{row.id}: old time grid {len(t_old)} bins")
    nw = run.waves(row)
    r = {"id": row.id}
    for p in "UV":
        lo, Io, Eo = ow[p]
        ln, In, En = nw[p]
        r[f"{p}_labels_equal"] = bool(np.array_equal(lo, ln))
        if not r[f"{p}_labels_equal"]:
            r[f"{p}_labels_old"] = " ".join(map(str, lo)); r[f"{p}_labels_new"] = " ".join(map(str, ln))
            continue
        for kind, a, b in (("ion", Io, In), ("electron", Eo, En)):
            d = b - a
            r[f"{p}_{kind}_max_abs_fC_ns"] = float(np.abs(d).max())
            r[f"{p}_{kind}_rel_L2"] = float(np.sqrt((d ** 2).sum() / max((a ** 2).sum(), 1e-300)))
        for t in (100, 500, 7000):
            qo = float(old_row[f"{p}_ion_fC_t{t}"]); qn = float(getattr(row, f"{p}_ion_fC_t{t}"))
            r[f"{p}_Q{t}_rel"] = (qn - qo) / qo if qo else None
        lead_o, lead_n = (Io + Eo).sum(1).argmax(), (In + En).sum(1).argmax()
        r[f"{p}_lead_equal"] = bool(lead_o == lead_n)
    return r


def stats(x):
    x = np.asarray([v for v in x if v is not None and np.isfinite(v)], float)
    if not len(x):
        return None
    return {"n": int(len(x)), "mean": float(x.mean()), "rms_about_zero": float(np.sqrt((x ** 2).mean())),
            "rms_about_mean": float(x.std()), "min": float(x.min()), "max": float(x.max()), "max_abs": float(np.abs(x).max())}


# ---------------------------------------------------------------------------------------------------------- manifest
def cmd_manifest(a):
    d = pd.read_csv(a.mip_events, dtype={"event": str}, keep_default_na=False)
    ids = list(d.event)
    n_all, n_acc = a.expect
    if len(ids) != n_all or len(set(ids)) != n_all or not all(k.startswith("muon_") and k[5:].isdigit() for k in ids):
        die(f"expected exactly the {n_all} non-sealed muons of the frozen mip-chain, found {len(ids)}")
    acc = d.k2a_usable.astype(str).str.lower() == "true"
    if int(acc.sum()) != n_acc:
        die(f"frozen mip-chain has {int(acc.sum())} accepted, expected {n_acc}")
    if a.pilot:
        # first N previously accepted (plus the deck example muon_0587 when present) and N previously blocked, taken
        # round-robin over the frozen blocking statuses so that every status is represented
        na, nbk = a.pilot
        ida = list(d.event[acc][:na])
        if "muon_0587" in set(d.event[acc]) and "muon_0587" not in ida:
            ida.append("muon_0587")
        by = {st: list(g.event) for st, g in d[~acc].groupby("k2a_status", sort=True)}
        idb, k = [], 0
        while len(idb) < nbk and any(k < len(v) for v in by.values()):
            idb += [v[k] for v in by.values() if k < len(v)][: nbk - len(idb)]
            k += 1
        ids = sorted(ida + idb)
    out = Path(a.out)
    if out.exists():
        die(f"{out} exists")
    with out.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("id", "moments_path", "edep_eV", "n_primaries", "source", "station"))
        for k in ids:
            m = (Path(a.extract) / f"{k}.moments.csv").resolve()
            if not m.is_file():
                die(f"missing moments {m}")
            w.writerow((k, str(m), "", "", "microscopic_2100V_archive", ""))
    print(f"PASS manifest: {len(ids)} muons ({'pilot' if a.pilot else f'all {n_all} non-sealed'}) -> {out}")


# ------------------------------------------------------------------------------------------------------------- pilot
def cmd_pilot(a):
    run = Run(a.run)
    out = fresh(a.out)
    old = read_old_mip(a.old_mip)
    checks, comps, recovered = [], [], []
    for _, row in run.ev.iterrows():
        checks.append(check_event(run, row, a.extract))
        if row.id not in old.index:
            die(f"{row.id} not in the frozen mip-chain")
        o = old.loc[row.id]
        if row.k2a_usable and o.k2a_usable:
            c = compare_old(run, row, a.old_mip, o)
            if c:
                comps.append(c)
        elif row.k2a_usable:
            recovered.append({"event": row.id, "k2a_class": row["class"], "omitted_fC": row.omitted_fC,
                              "frozen_k2a_status": o.k2a_status})
    C = pd.DataFrame(comps)
    labels_ok = bool(C[["U_labels_equal", "V_labels_equal"]].all().all()) if len(C) else None
    q100 = None
    if a.batch100:
        B = pd.read_csv(a.batch100, dtype={"id": str, "k2a_usable": str}, keep_default_na=False).set_index("id")
        worst, mismatch = 0.0, []
        for _, row in run.ev.iterrows():
            b = B.loc[row.id]
            if (b.k2a_usable == "true") != bool(row.k2a_usable) or abs(float(b.omitted_fC) - row.omitted_fC) > 1e-15:
                mismatch.append(row.id)
            elif row.k2a_usable:
                for p in "UV":
                    ref = float(b[f"Q_{p}_ion_100ns_fC"])
                    worst = max(worst, abs(row[f"{p}_ion_fC_t100"] - ref) / max(abs(ref), 1e-12))
        q100 = {"file": str(Path(a.batch100).resolve()), "class_or_omission_mismatch": mismatch, "max_rel_diff": worst}
    rep = {"version": VERSION, "run": str(run.dir.resolve()), "kernel_id": run.meta["kernel_id"],
           "events": len(run.ev), "class_counts": run.meta["class_counts"], "compared_with_frozen": len(C),
           "physical_strip_labels_identical": labels_ok, "recovered_vs_frozen": recovered,
           "units": "currents fC/ns on 10 ns bins; charges fC; integrated to t = floor(t/10 ns) bins",
           "binary_vs_csv_max_rel": max((c.get("binary_vs_csv_max_rel", 0) for c in checks), default=0),
           "prompt_electron_over_ion_UV_t100": stats([c.get("electron_over_ion_UV_t100") for c in checks]),
           "old_vs_new": {k: stats(C[k]) for k in C.columns if k != "id" and C[k].dtype != object and not k.endswith("_equal")}
           if len(C) else {}, "q100_vs_k2a_batch_central33_100ns": q100}
    rep["pass"] = bool(labels_ok is not False and (q100 is None or (not q100["class_or_omission_mismatch"]
                                                                     and q100["max_rel_diff"] <= 1e-9)))
    if len(C):
        rep["lead_strip_identical_fraction"] = float(C[["U_lead_equal", "V_lead_equal"]].mean().mean())
    C.to_csv(out / "pilot_comparison.csv", index=False)
    pd.DataFrame(checks).to_csv(out / "pilot_checks.csv", index=False)
    jwrite(out / "pilot_report.json", rep)
    print_report(rep)
    if q100:
        print(f"Q100 vs k2a_batch_central33_100ns: max rel {q100['max_rel_diff']:.2e}; class/omission mismatches "
              f"{q100['class_or_omission_mismatch']}")
    if labels_ok is False:
        die("physical strip labels differ from the frozen K2A for a commonly accepted muon (see pilot_comparison.csv)")
    if not rep["pass"]:
        die("100 ns parity with k2a_batch_central33_100ns failed (see pilot_report.json)")
    print(f"PASS pilot -> {out}")


def print_report(rep):
    print(f"kernel {rep['kernel_id']}; events {rep['events']}; classes {rep['class_counts']}")
    print(f"compared with frozen K2A: {rep['compared_with_frozen']} muons; strip labels identical: "
          f"{rep['physical_strip_labels_identical']}; lead strip identical fraction: {rep.get('lead_strip_identical_fraction')}")
    print(f"float32 waveforms vs double integrals: max rel {rep['binary_vs_csv_max_rel']:.2e}")
    e = rep.get("prompt_electron_over_ion_UV_t100")
    if e:
        print(f"prompt electron / ion (U+V, 100 ns): mean {e['mean']:.4f}, min {e['min']:.4f}, max {e['max']:.4f}")
    for k, s in rep.get("old_vs_new", {}).items():
        if s:
            print(f"  {k:28s} mean {s['mean']:+.3e}  rms(about mean) {s['rms_about_mean']:.3e}  max|.| {s['max_abs']:.3e}  (n {s['n']})")
    for r in rep.get("recovered_vs_frozen", [])[:60]:
        print(f"  recovered {r['event']}: {r['k2a_class']}, frozen status {r['frozen_k2a_status']}, omitted {r['omitted_fC']:.3g} fC")


# ----------------------------------------------------------------------------------------------------------- analyze
def shaped(row_waves, tps):
    """Old mip_event definitions: lead strip = largest 0-7 us total; CR-RC^3 peaks of lead strip and plane sum."""
    res, curves = {}, {}
    for p in "UV":
        labels, I, E = row_waves[p]
        tot = I + E
        L = int(np.argmax(tot.sum(1)))
        res[f"{p}_lead_strip"] = int(labels[L])
        res[f"{p}_strips"] = len(labels)
        for tp in tps:
            ts, y = PL.shape_binned(tot, 10.0, tp)
            ys = y.sum(0)
            pk = y.max(1); Lp = int(np.argmax(pk))
            res[f"{p}_tp{tp:g}_lead_peak_fC"] = float(pk[Lp]); res[f"{p}_tp{tp:g}_lead_peak_t_ns"] = float(ts[np.argmax(y[Lp])])
            res[f"{p}_tp{tp:g}_sum_peak_fC"] = float(ys.max()); res[f"{p}_tp{tp:g}_sum_peak_t_ns"] = float(ts[np.argmax(ys)])
            curves[(p, tp)] = (ts, ys, y[L])
    return res, curves


DEFINITIONS = {
    "D1_UV_ion_over_birth_mean": "mean over muons of [Q_U,ion(t) + Q_V,ion(t)] / Q_birth (both cathode planes, avalanche "
                                 "ion charge as denominator; the definition of the earlier deck)",
    "D2_UV_ion_over_birth_ratio_of_sums": "sum over muons of [Q_U,ion(t) + Q_V,ion(t)] / sum of Q_birth (charge-weighted)",
    "D3_one_plane_ion_over_birth_mean": "mean over muons and planes of Q_plane,ion(t) / Q_birth (a single cathode plane)",
    "D4_UV_signal_over_birth_mean": "mean over muons of [ion + prompt-electron U+V charge](t) / Q_birth",
    "D5_UV_ion_over_UV_ion_7us_mean": "mean over muons of Q_UV,ion(t) / Q_UV,ion(7 us): share of the charge induced "
                                      "by 7 us that is already induced at t (no avalanche normalisation)",
}


def fraction_definitions(samples):
    """Fractions (percent) under D1-D5 for each sample and integration time, and the times at which the D1-D5 curves
    cross 30% and 40% (log-time interpolation between the integration checkpoints; None if not crossed)."""
    rows, cross = [], {}
    for name, S in samples:
        if not len(S) or name == "recovered":
            continue
        qb = S.ion_charge_fC
        for t in TIMES:
            ion = S[f"U_ion_fC_t{t}"] + S[f"V_ion_fC_t{t}"]
            ele = S[f"U_electron_fC_t{t}"] + S[f"V_electron_fC_t{t}"]
            uv7 = S["U_ion_fC_t7000"] + S["V_ion_fC_t7000"]
            one = pd.concat([S[f"U_ion_fC_t{t}"] / qb, S[f"V_ion_fC_t{t}"] / qb])
            vals = {"D1_UV_ion_over_birth_mean": (ion / qb), "D2_UV_ion_over_birth_ratio_of_sums": None,
                    "D3_one_plane_ion_over_birth_mean": one, "D4_UV_signal_over_birth_mean": (ion + ele) / qb,
                    "D5_UV_ion_over_UV_ion_7us_mean": ion / uv7}
            for k, v in vals.items():
                if v is None:
                    m, r = ion.sum() / qb.sum(), float("nan")
                else:
                    m, r = v.mean(), v.std(ddof=0)
                rows.append({"sample": name, "definition": k, "n": len(S), "t_ns": t, "mean_pct": 100 * m,
                             "rms_pct": 100 * r if np.isfinite(r) else None})
    F = pd.DataFrame(rows)
    for (name, k), g in F.groupby(["sample", "definition"], sort=False):
        g = g.sort_values("t_ns")
        lt, y = np.log(g.t_ns.to_numpy(float)), g.mean_pct.to_numpy(float)
        c = {}
        for thr in (30.0, 40.0):
            hit = None
            for i in range(1, len(y)):
                if y[i - 1] < thr <= y[i]:
                    f = (thr - y[i - 1]) / (y[i] - y[i - 1])
                    hit = float(np.exp(lt[i - 1] + f * (lt[i] - lt[i - 1])))
                    break
            if hit is None and len(y) and y[0] >= thr:
                hit = f"<= {int(g.t_ns.iloc[0])}"
            c[f"t{int(thr)}_ns"] = hit
        cross.setdefault(name, {})[k] = c
    return F, cross


def population_summary(D):
    """Selection check with K2A-independent quantities, defined for every muon: Heed electrons and avalanche ion charge.
    Populations: all 977, frozen-K2A accepted (929), central33 accepted, common to both, recovered, blocked now."""
    pops = {"all_977": D, "frozen_k2a_accepted": D[D.frozen_k2a_usable], "central33_accepted": D[D.k2a_usable],
            "common_both": D[D.k2a_usable & D.frozen_k2a_usable], "recovered_by_central33": D[D.k2a_usable & ~D.frozen_k2a_usable],
            "blocked_central33": D[~D.k2a_usable], "lost_by_central33": D[~D.k2a_usable & D.frozen_k2a_usable]}
    out = []
    for name, S in pops.items():
        r = {"population": name, "n": len(S)}
        for c in ("electrons", "ion_charge_fC", "zero_ion_electrons"):
            x = S[c].astype(float)
            r[f"{c}_mean"] = float(x.mean()) if len(x) else None
            r[f"{c}_rms"] = float(x.std(ddof=0)) if len(x) else None
        out.append(r)
    return pd.DataFrame(out)


def cmd_analyze(a):
    run = Run(a.run)
    out = fresh(a.out)
    rin = out / "root_inputs"; rin.mkdir()
    tps = [float(x) for x in a.tp.split(",")]
    old = read_old_mip(a.old_mip)
    if len(run.ev) != a.expect_events:
        die(f"analyze expects the full {a.expect_events}-muon run, found {len(run.ev)} (use pilot for subsets)")
    rows, checks, comps, prim_q = [], [], [], []
    examples = [e for e in a.examples.split(",") if e]
    ex_curves = {}
    for i, (_, row) in enumerate(run.ev.iterrows()):
        eid = row.id
        checks.append(check_event(run, row, a.extract))
        pr = PL.read_primaries(a.extract, eid)
        mom = pd.read_csv(Path(a.extract) / f"{eid}.moments.csv")
        pp = pr.drop_duplicates("primary")
        q_by_p = mom.groupby("primary").N_fC.sum().reindex(pp.primary.to_numpy(), fill_value=0.0)
        prim_q.append(q_by_p.to_numpy())
        o = old.loc[eid] if eid in old.index else None
        if o is None:
            die(f"{eid} not in the frozen mip-chain")
        base = {"event": eid, "electrons": int(len(pp)),
                "clusters": int(pp.cluster[pp.cluster >= 0].nunique()),
                "ion_charge_fC": float(mom.N_fC.sum()), "zero_ion_electrons": int((q_by_p == 0).sum()),
                "k2a_usable": bool(row.k2a_usable), "k2a_status": row.k2a_status, "k2a_class": row["class"],
                "omitted_fC": row.omitted_fC, "omitted_clouds": int(row.omitted_clouds),
                "frozen_k2a_usable": bool(o.k2a_usable), "frozen_k2a_status": o.k2a_status}
        if row.k2a_usable:
            w = run.waves(row)
            s, curves = shaped(w, tps)
            base.update(s)
            for p in "UV":
                base[f"{p}_ion_total_fC"] = row[f"{p}_ion_total_fC"]
                base[f"{p}_electron_total_fC"] = row[f"{p}_electron_total_fC"]
                for t in TIMES:
                    base[f"{p}_ion_fC_t{t}"] = row[f"{p}_ion_fC_t{t}"]
                    base[f"{p}_electron_fC_t{t}"] = row[f"{p}_electron_fC_t{t}"]
                base[f"{p}_peak_current_fC_ns"] = row[f"{p}_peak_current_fC_ns"]
            if o.k2a_usable:
                c = compare_old(run, row, a.old_mip, o)
                if c:
                    for p in "UV":
                        for tp in tps:
                            if f"{p}_tp{tp:g}_sum_peak_fC" in o.index:
                                c[f"{p}_tp{tp:g}_sum_peak_rel"] = (base[f"{p}_tp{tp:g}_sum_peak_fC"] - float(o[f"{p}_tp{tp:g}_sum_peak_fC"])) \
                                    / float(o[f"{p}_tp{tp:g}_sum_peak_fC"])
                    comps.append(c)
            if eid in examples:
                ex_curves[eid] = (w, curves, base)
        rows.append(base)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1}/{len(run.ev)} muons", flush=True)
    D = pd.DataFrame(rows)
    C = pd.DataFrame(comps)
    # automatic extra example: the bounded-recovered muon with the largest ion charge
    rec = D[(D.k2a_usable) & (~D.frozen_k2a_usable)]
    if len(rec):
        eid = rec.sort_values("ion_charge_fC").event.iloc[-1]
        if eid not in ex_curves:
            row = run.ev[run.ev.id == eid].iloc[0]
            w = run.waves(row)
            _, curves = shaped(w, tps)
            ex_curves[eid] = (w, curves, D[D.event == eid].iloc[0].to_dict())
    D.to_csv(out / "mip_events.csv", index=False)
    C.to_csv(out / "frozen_vs_central33.csv", index=False)
    P = np.concatenate(prim_q)
    pd.DataFrame({"ion_charge_fC": P, "ions": P / PL.E_FC}).to_csv(out / "electron_gain.csv", index=False)
    pd.DataFrame(checks).to_csv(out / "checks.csv", index=False)
    U = D[D.k2a_usable]
    # ---- ROOT inputs
    O = old.reset_index()
    O = O[O.k2a_usable].copy()
    for c in O.columns:
        if c not in ("event", "k2a_status", "k2a_usable"):
            O[c] = pd.to_numeric(O[c])
    samples = (("accepted", U), ("frozen_common", U[U.frozen_k2a_usable]), ("recovered", U[~U.frozen_k2a_usable]),
               ("frozen_k2a", O))
    fr, pk = [], []
    for name, S in samples:
        if not len(S):
            continue
        for t in TIMES:
            u = S[f"U_ion_fC_t{t}"] / S.ion_charge_fC; v = S[f"V_ion_fC_t{t}"] / S.ion_charge_fC
            e = (S[f"U_electron_fC_t{t}"] + S[f"V_electron_fC_t{t}"]) / S.ion_charge_fC
            sig = S[f"U_ion_fC_t{t}"] + S[f"V_ion_fC_t{t}"] + S[f"U_electron_fC_t{t}"] + S[f"V_electron_fC_t{t}"]
            share = (S[f"U_electron_fC_t{t}"] + S[f"V_electron_fC_t{t}"]) / sig
            fr.append({"sample": name, "n": len(S), "t_ns": t, "U_mean": 100 * u.mean(), "U_rms": 100 * u.std(ddof=0),
                       "V_mean": 100 * v.mean(), "V_rms": 100 * v.std(ddof=0), "UV_mean": 100 * (u + v).mean(),
                       "UV_rms": 100 * (u + v).std(ddof=0), "eUV_mean": 100 * e.mean(), "eUV_rms": 100 * e.std(ddof=0),
                       "eshare_mean": 100 * share.mean(), "eshare_rms": 100 * share.std(ddof=0)})
        for tp in tps:
            for p in "UV":
                if f"{p}_tp{tp:g}_sum_peak_fC" not in S.columns:
                    continue
                sp = S[f"{p}_tp{tp:g}_sum_peak_fC"] / S.ion_charge_fC; lp = S[f"{p}_tp{tp:g}_lead_peak_fC"] / S.ion_charge_fC
                pk.append({"sample": name, "tp_ns": tp, "plane": p, "n": len(S), "sum_mean": 100 * sp.mean(),
                           "sum_rms": 100 * sp.std(ddof=0), "lead_mean": 100 * lp.mean(), "lead_rms": 100 * lp.std(ddof=0),
                           "sum_peak_fC_mean": S[f"{p}_tp{tp:g}_sum_peak_fC"].mean(),
                           "sum_peak_fC_rms": S[f"{p}_tp{tp:g}_sum_peak_fC"].std(ddof=0),
                           "sum_peak_t_mean": S[f"{p}_tp{tp:g}_sum_peak_t_ns"].mean()})
    FR = pd.DataFrame(fr)
    FR.to_csv(rin / "fraction_vs_time.csv", index=False)
    pd.DataFrame(pk).to_csv(rin / "peak_vs_tp.csv", index=False)
    # ---- the "30-40% ion fraction": the same integrals under explicitly different definitions
    FD, crossings = fraction_definitions(samples)
    FD.to_csv(rin / "fraction_definitions.csv", index=False)
    PS = population_summary(D)
    PS.to_csv(rin / "population_summary.csv", index=False)
    wl, sl, ml = [], [], []
    for eid, (w, curves, base) in ex_curves.items():
        ml.append({"event": eid, "ion_charge_fC": base["ion_charge_fC"], "k2a_class": base["k2a_class"],
                   "frozen_k2a_usable": base["frozen_k2a_usable"], "U_lead_strip": base["U_lead_strip"],
                   "V_lead_strip": base["V_lead_strip"], "electrons": base["electrons"]})
        for p in "UV":
            labels, I, E = w[p]
            for k, lab in enumerate(labels):
                for b in range(I.shape[1]):
                    wl.append((eid, p, int(lab), int(lab == base[f"{p}_lead_strip"]), 10.0 * b + 5.0, I[k, b], E[k, b]))
            for tp in tps:
                ts, ys, yl = curves[(p, tp)]
                keep = ts <= 1500.0
                for t_, a_, b_ in zip(ts[keep], ys[keep], yl[keep]):
                    sl.append((eid, p, tp, t_, a_, b_))
    pd.DataFrame(wl, columns=["event", "plane", "strip", "is_lead", "t_ns", "ion_fC_ns", "electron_fC_ns"]).to_csv(
        rin / "examples_waveforms.csv", index=False)
    pd.DataFrame(sl, columns=["event", "plane", "tp_ns", "t_ns", "sum_out_fC", "lead_out_fC"]).to_csv(
        rin / "examples_shaped.csv", index=False)
    pd.DataFrame(ml).to_csv(rin / "examples_meta.csv", index=False)
    # ---- comparisons and summary
    seven = None
    if a.seven_wire:
        S7 = pd.read_csv(a.seven_wire, dtype={"id": str}, keep_default_na=False)
        S7["ok"] = S7.k2a_usable.astype(str).str.lower() == "true"
        M = U.merge(S7[S7.ok], left_on="event", right_on="id")
        seven = {"file": str(Path(a.seven_wire).resolve()), "seven_wire_rows": len(S7), "seven_wire_accepted": int(S7.ok.sum()),
                 "both_accepted": len(M),
                 "accepted_central33_not_seven": sorted(set(U.event) - set(S7.id[S7.ok])),
                 "accepted_seven_not_central33": sorted(set(S7.id[S7.ok]) - set(U.event)),
                 "Q100_rel": {p: stats((M[f"{p}_ion_fC_t100"] - M[f"Q_{p}_ion_100ns_fC"]) / M[f"Q_{p}_ion_100ns_fC"]) for p in "UV"}}
        M.assign(U_rel=(M.U_ion_fC_t100 - M.Q_U_ion_100ns_fC) / M.Q_U_ion_100ns_fC,
                 V_rel=(M.V_ion_fC_t100 - M.Q_V_ion_100ns_fC) / M.Q_V_ion_100ns_fC)[
            ["event", "U_ion_fC_t100", "Q_U_ion_100ns_fC", "U_rel", "V_ion_fC_t100", "Q_V_ion_100ns_fC", "V_rel"]].to_csv(
            out / "seven_wire_vs_central33_q100.csv", index=False)
    cls = D.k2a_class.value_counts().to_dict()
    blocked = D[~D.k2a_usable][["event", "k2a_status", "frozen_k2a_status"]].to_dict("records")
    rec = D[D.k2a_usable & ~D.frozen_k2a_usable][["event", "k2a_class", "omitted_fC", "frozen_k2a_status"]].to_dict("records")
    lost = D[~D.k2a_usable & D.frozen_k2a_usable].event.tolist()
    du = lambda p: sum(f.stat().st_size for f in Path(p).rglob("*") if f.is_file())
    rep = {"version": VERSION, "run": str(run.dir.resolve()), "extract": str(Path(a.extract).resolve()),
           "frozen_mip_chain": str(Path(a.old_mip).resolve()), "kernel_id": run.meta["kernel_id"],
           "events": len(D), "class_counts": cls, "accepted": int(D.k2a_usable.sum()),
           "frozen_accepted": int(D.frozen_k2a_usable.sum()),
           "frozen_accepted_now_blocked": lost, "recovered_vs_frozen": rec, "blocked": blocked,
           "compared_with_frozen": len(C),
           "physical_strip_labels_identical": bool(C[["U_labels_equal", "V_labels_equal"]].all().all()) if len(C) else None,
           "lead_strip_identical_fraction": float(C[["U_lead_equal", "V_lead_equal"]].mean().mean()) if len(C) else None,
           "old_vs_new": {k: stats(C[k]) for k in C.columns if k != "id" and C[k].dtype != object and not k.endswith("_equal")},
           "seven_wire": seven,
           "binary_vs_csv_max_rel": float(pd.DataFrame(checks).get("binary_vs_csv_max_rel", pd.Series([0])).max()),
           "prompt_electron_over_ion_UV_t100": stats(pd.DataFrame(checks).get("electron_over_ion_UV_t100", pd.Series(dtype=float))),
           "timing_s": run.meta["timing_s"], "evaluate_ms_per_accepted_muon_mean": float(run.accepted().evaluate_ms.mean()),
           "disk_bytes": {"run": du(run.dir), "analysis": du(out)},
           "examples": list(ex_curves), "tp_ns": tps, "integration_times_ns": TIMES,
           "scope": "archived microscopic Heed + Garfield++ cloud moments (no LUT2) -> central33 v2 bounded K2A (anode "
                    "accumulation) 0-7 us at 10 ns -> CR-RC^3 stand-in (not VMM3a). Numerical coverage is not detector efficiency."}
    Pn = P[P > 0]
    rep["electrons_per_muon_accepted"] = stats(U.electrons)
    rep["ion_charge_per_muon_fC_accepted"] = stats(U.ion_charge_fC)
    rep["gain_per_electron_all_977"] = {"electrons": int(len(P)), "zero_fraction": float(np.mean(P == 0)),
                                        "mean_ions": float(P.mean() / PL.E_FC),
                                        "mean_ions_nonzero": float(Pn.mean() / PL.E_FC) if len(Pn) else None,
                                        "rms_ions_nonzero": float(Pn.std() / PL.E_FC) if len(Pn) else None,
                                        "polya_theta_moments_nonzero": float(Pn.mean() ** 2 / Pn.var() - 1.0) if len(Pn) > 2 else None}
    rep["fractions_percent"] = FR.to_dict("records")
    rep["fraction_definitions"] = DEFINITIONS
    rep["fraction_threshold_times_ns"] = crossings
    rep["populations"] = PS.to_dict("records")
    rep["shaped_peaks_percent"] = pd.read_csv(rin / "peak_vs_tp.csv").to_dict("records")
    for p in "UV":
        rep[f"{p}_tp100_sum_peak_fC_accepted"] = stats(U[f"{p}_tp100_sum_peak_fC"]) if f"{p}_tp100_sum_peak_fC" in U else None
    jwrite(out / "mip_chain.json", rep)
    print_report(rep)
    print(f"classes {cls}; accepted {rep['accepted']} of {len(D)} (frozen K2A: {rep['frozen_accepted']}); "
          f"frozen-accepted now blocked: {len(lost)}")
    for b in blocked:
        print(f"  blocked {b['event']}: {b['k2a_status']} (frozen: {b['frozen_k2a_status']})")
    if seven:
        print(f"seven-wire 100 ns: both accepted {seven['both_accepted']}; Q100 rel U {seven['Q100_rel']['U']} V {seven['Q100_rel']['V']}")
    for _, r in FR[(FR["sample"] == "accepted") & FR.t_ns.isin([100, 200, 500, 1000, 7000])].iterrows():
        print(f"t {int(r.t_ns):5d} ns: U {r.U_mean:.2f}%  V {r.V_mean:.2f}%  U+V {r.UV_mean:.2f} +- {r.UV_rms:.2f}%  "
              f"electrons {r.eUV_mean:.2f}% (share of signal {r.eshare_mean:.1f}%)  N {int(r.n)}")
    for name, defs in crossings.items():
        for k, c in defs.items():
            print(f"  {name:14s} {k:38s} 30% at {c['t30_ns']} ns, 40% at {c['t40_ns']} ns")
    for _, r in PS.iterrows():
        print(f"  population {r.population:24s} N {int(r.n):4d}  electrons {r.electrons_mean:.2f}  ion charge {r.ion_charge_fC_mean:.1f} fC"
              if r.n else f"  population {r.population:24s} N    0")
    print(f"disk: run {rep['disk_bytes']['run'] / 1e6:.1f} MB, analysis {rep['disk_bytes']['analysis'] / 1e6:.1f} MB; "
          f"K2A evaluate {rep['timing_s']['evaluate_sum']:.2f} s total, {rep['evaluate_ms_per_accepted_muon_mean']:.2f} ms per accepted muon")
    if rep["physical_strip_labels_identical"] is False:
        die("physical strip labels differ from the frozen K2A for a commonly accepted muon")
    print(f"MIPCHAINC33={out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    m = sp.add_parser("manifest")
    m.add_argument("mip_events", type=Path); m.add_argument("extract", type=Path); m.add_argument("out", type=Path)
    m.add_argument("--pilot", type=int, nargs=2, metavar=("N_ACCEPTED", "N_BLOCKED"))
    m.add_argument("--expect", type=int, nargs=2, default=(977, 929), metavar=("N_MUONS", "N_FROZEN_ACCEPTED"),
                   help="refuse unless the frozen mip-chain has exactly these counts (default 977 929)")
    p = sp.add_parser("pilot")
    p.add_argument("run"); p.add_argument("extract"); p.add_argument("old_mip"); p.add_argument("out")
    p.add_argument("--batch100", help="k2a_batch_central33_100ns output for the same manifest (100 ns parity gate)")
    z = sp.add_parser("analyze")
    z.add_argument("run"); z.add_argument("extract"); z.add_argument("old_mip"); z.add_argument("out")
    z.add_argument("--expect-events", type=int, default=977)
    z.add_argument("--seven-wire"); z.add_argument("--tp", default="25,50,100,200"); z.add_argument("--examples", default="muon_0587")
    a = ap.parse_args()
    {"manifest": cmd_manifest, "pilot": cmd_pilot, "analyze": cmd_analyze}[a.cmd](a)


if __name__ == "__main__":
    main()
