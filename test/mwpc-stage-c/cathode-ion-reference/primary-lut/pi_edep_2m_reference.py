#!/usr/bin/env python3
"""Large-statistics Geant4 energy-deposition reference from the completed 2M-parent-per-channel native exports.

READ-ONLY: streams the existing manifest-verified geant_muon_crossings.csv exports (J/psi, phi, omega; 40 chunks each),
applies the SAME eligibility function as pi_penning057_select_original2m_v1.choose (muon, six stations, straight
chord consistent with the stored path, |v| <= 3.05 mm, fiducial u, nine-wire patch extent, momentum 0.11-1e5 GeV/c)
and histograms

  edep_keV            Geant4 energy deposited in the gas by the crossing   (0-40 keV, 0.1 keV bins + overflow)
  dedx_keV_per_mm     edep / gas path                                       (0-10 keV/mm, 0.025 bins + overflow)
  path_mm             gas path length                                       (0-20 mm, 0.05 bins + overflow)
  log10_p_GeV         log10 of the parent-track momentum at gas entry       (-1..3, 0.01 bins + overflow; v2)

for two crossing populations per channel: every eligible crossing, and one eligible crossing per generated parent
(SHA-ranked like the selector; the frozen 1000-crossing microscopic sample has one crossing per parent and equal
channel shares). Moments (N, mean, RMS about the mean) are exact sums, overflow included.

It also checks the composite identity (source, chunk, event, hit_index, track, station, det) and edep_eV of every
crossing of the frozen 1000 selection against the exports, to state whether the matched microscopic sample is a
sub-sample of this large population.

No Geant4, Heed, Garfield++ or K2A run. Not a detector-efficiency or occupancy denominator (eligible crossings only).

v2 (2026-12-06) adds the momentum histogram and, with --archive-events, the same four variables for the archived
microscopic muons (momentum, path and Edep read from their extract event.json; population "archive"), so the momentum
spectrum of the archived sample can be compared with the large bank. The v1 histograms are unchanged.

  python3 pi_edep_2m_reference.py --out NEW_DIR [--export-root DIR] [--selection CSV] [--chunks N] [--jobs 4]
                                  [--archive-events EXTRACT/events]
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STAGE_C = HERE.parents[1]
_spec = importlib.util.spec_from_file_location("sel2m", STAGE_C / "pi_penning057_select_original2m_v1.py")
SEL = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(SEL)

VARS = {"edep_keV": (0.0, 40.0, 400), "dedx_keV_per_mm": (0.0, 10.0, 400), "path_mm": (0.0, 20.0, 400),
        "log10_p_GeV": (-1.0, 3.0, 400)}
POPS = ("all_eligible", "one_per_parent", "archive")
VERSION = "PI_EDEP_2M_REFERENCE_v2"


def die(msg):
    sys.exit(f"PI-EDEP-2M FAILED: {msg}")


class Acc:
    def __init__(self):
        self.h = {(p, v): np.zeros(VARS[v][2] + 1, np.int64) for p in POPS for v in VARS}   # last bin = overflow
        self.m = {(p, v): [0, 0.0, 0.0] for p in POPS for v in VARS}

    def fill(self, pop, vals):
        for v, x in vals.items():
            lo, hi, nb = VARS[v]
            k = nb if x >= hi else max(0, int((x - lo) / (hi - lo) * nb))
            self.h[(pop, v)][k] += 1
            m = self.m[(pop, v)]
            m[0] += 1; m[1] += x; m[2] += x * x

    def add(self, o):
        for k in self.h:
            self.h[k] += o.h[k]
            self.m[k] = [a + b for a, b in zip(self.m[k], o.m[k])]


def lines_with_sha(path, h):
    with open(path, "rb") as f:
        for raw in f:
            h.update(raw)
            yield raw.decode("utf-8")


def manifest(root, channel, i):
    """Same provenance checks as the selector's source_chunk, except that the CSV SHA-256 is computed during the single
    streaming pass below instead of in a separate read."""
    folder = root / channel.lower() / f"chunk{i:04d}"
    path, m = folder / "geant_muon_crossings.csv", folder / "crossings_manifest.json"
    if not path.exists() and not m.exists():
        return None
    if not (path.is_file() and m.is_file()):
        raise RuntimeError(f"partially exported chunk {folder}")
    doc = json.loads(m.read_text())
    info = doc["immutable_input"]
    if not (info["channel"] == channel and info["chunk"] == i and info["source"] == SEL.CHANNEL_SOURCE[channel]
            and info["n_generated_parent_events"] == 50000 and info["global_parent_index_interval"] == [(i - 1) * 50000, i * 50000]):
        raise RuntimeError(f"provenance mismatch {m}")
    return path, doc


def scan_chunk(job):
    channel, i, root, want = job
    found = manifest(Path(root), channel, i)
    if found is None:
        return channel, i, None
    path, doc = found
    src = SEL.CHANNEL_SOURCE[channel]
    acc, best, matched = Acc(), {}, {}
    h = hashlib.sha256()
    rd = csv.reader(lines_with_sha(path, h))
    head = next(rd)
    idx = {c: k for k, c in enumerate(head)}
    if not SEL.NEEDED.issubset(idx):
        raise RuntimeError(f"{path}: missing fields")
    need = [c for c in head if c in SEL.NEEDED]
    n_rows = n_elig = 0
    for row in rd:
        n_rows += 1
        d = {c: row[idx[c]] for c in need}
        ident = (src, i, int(d["event"]), int(d["hit_index"]), int(d["track_id"]), int(d["station"]), int(d["det_id"]))
        mom = SEL.choose(d)                       # the selector's eligibility; returns |p_in| in GeV/c
        ok = mom is not None
        if ident[:4] in want:
            matched[ident[:4]] = (ident, float(d["edep_eV"]), ok)
        if not ok:
            continue
        n_elig += 1
        e = float(d["edep_eV"]) / 1000.0
        L = float(d["path_length_mm"])
        vals = {"edep_keV": e, "dedx_keV_per_mm": e / L, "path_mm": L, "log10_p_GeV": math.log10(mom)}
        acc.fill("all_eligible", vals)
        rank = hashlib.sha256((SEL.TAG + "|crossing|" + "|".join(map(str, ident))).encode()).hexdigest()
        par = ident[:3]
        if par not in best or rank < best[par][0]:
            best[par] = (rank, vals)
    if h.hexdigest() != doc["csv_sha256"]:
        raise RuntimeError(f"{path}: CSV SHA-256 differs from its manifest")
    for _, vals in best.values():
        acc.fill("one_per_parent", vals)
    return channel, i, {"acc": acc, "rows": n_rows, "eligible": n_elig, "parents": len(best), "matched": matched,
                        "csv_sha256": doc["csv_sha256"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export-root", type=Path, default=Path.home() /
                    "na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_six_geometry_2m_native_exports_v1")
    ap.add_argument("--selection", type=Path, default=STAGE_C / "p3_wiretruth_1000_selection.csv")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--chunks", type=int, default=40, help="first N chunks per channel (default all 40)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--archive-events", type=Path, default=None,
                    help="extract events dir of the archived microscopic muons (muon_*.event.json)")
    a = ap.parse_args()
    out = a.out.expanduser().resolve()
    if out.exists():
        die(f"{out} exists (refusing overwrite)")
    root = a.export_root.expanduser().resolve()
    sel = list(csv.DictReader(a.selection.open()))
    want = {(r["source"], int(r["chunk"]), int(r["event"]), int(r["hit_index"])): r for r in sel}
    if len(want) != len(sel):
        die("duplicate identities in the selection")
    t0 = time.time()
    jobs = [(ch, i, str(root), set(want)) for ch in SEL.CHANNEL_SOURCE for i in range(1, a.chunks + 1)]
    per_ch = {ch: Acc() for ch in SEL.CHANNEL_SOURCE}
    census, matched, missing = [], {}, []
    try:
        with Pool(a.jobs) as pool:
            results = list(pool.imap_unordered(scan_chunk, jobs))
    except RuntimeError as e:          # raised in a worker: report and stop, nothing written
        die(str(e))
    for ch, i, res in sorted(results, key=lambda x: (x[0], x[1])):
        if res is None:
            missing.append((ch, i)); continue
        per_ch[ch].add(res["acc"])
        matched.update(res["matched"])
        census.append({"channel": ch, "chunk": i, "rows": res["rows"], "eligible": res["eligible"],
                       "eligible_parents": res["parents"], "csv_sha256": res["csv_sha256"]})
        print(f"  {ch} chunk {i:02d}: {res['rows']} crossings, {res['eligible']} eligible, {res['parents']} parents",
              flush=True)
    if not census:
        die("no verified export chunk found")
    # frozen 1000 selection: identity and Edep agreement for the chunks scanned
    scanned = {(SEL.CHANNEL_SOURCE[c["channel"]], c["chunk"]) for c in census}
    in_scope = [k for k in want if (k[0], k[1]) in scanned]
    found = [k for k in in_scope if k in matched]
    full_id = [k for k in found if matched[k][0][4:] == (int(want[k]["track_id"]), int(want[k]["station"]), int(want[k]["det_id"]))]
    edep_eq = [k for k in full_id if abs(matched[k][1] - float(want[k]["edep_eV"])) <= 1e-6 * max(1.0, abs(matched[k][1]))]
    elig = [k for k in edep_eq if matched[k][2]]
    arch = None
    if a.archive_events is not None:
        arch = {"ARCHIVE": Acc()}
        files = sorted(a.archive_events.expanduser().resolve().glob("muon_*.event.json"))
        if not files:
            die("no muon_*.event.json under --archive-events")
        for f in files:
            ev = json.loads(f.read_text())
            e, L, p = ev.get("edep_eV"), float(ev["path_length_mm"]), float(ev["momentum_GeV"])
            vals = {"path_mm": L, "log10_p_GeV": math.log10(p)}
            if e is not None:
                vals.update(edep_keV=float(e) / 1000.0, dedx_keV_per_mm=float(e) / 1000.0 / L)
            arch["ARCHIVE"].fill("archive", vals)
        per_ch.update(arch)
    out.mkdir(parents=True)
    rows = []
    for ch, acc in per_ch.items():
        for (p, v), hist in acc.h.items():
            lo, hi, nb = VARS[v]
            w = (hi - lo) / nb
            for k, n in enumerate(hist):
                rows.append((ch, p, v, lo + k * w if k < nb else hi, lo + (k + 1) * w if k < nb else math.inf, int(n)))
    with (out / "histograms.csv").open("w", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(("channel", "population", "variable", "lo", "hi", "count"))
        wr.writerows(rows)
    mom = []
    for ch, acc in per_ch.items():
        for (p, v), (n, s, s2) in acc.m.items():
            if not n:
                continue
            mean = s / n
            mom.append({"channel": ch, "population": p, "variable": v, "n": n, "mean": mean,
                        "rms": math.sqrt(max(s2 / n - mean * mean, 0.0))})
    with (out / "census.csv").open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(census[0]), lineterminator="\n")
        wr.writeheader(); wr.writerows(sorted(census, key=lambda c: (c["channel"], c["chunk"])))
    summ = {"version": VERSION, "export_root": str(root), "selection": str(a.selection.resolve()),
            "chunks_per_channel_requested": a.chunks, "chunks_scanned": len(census), "missing_chunks": missing,
            "crossings_read": sum(c["rows"] for c in census), "eligible_crossings": sum(c["eligible"] for c in census),
            "eligible_parents": sum(c["eligible_parents"] for c in census), "moments": mom,
            "eligibility": "pi_penning057_select_original2m_v1.choose (identical function, imported)",
            "frozen_1000_selection": {"rows": len(want), "in_scanned_chunks": len(in_scope), "identity_found": len(found),
                                      "full_identity_equal": len(full_id), "edep_equal": len(edep_eq),
                                      "eligible_under_choose": len(elig)},
            "archive_events": (str(a.archive_events.expanduser().resolve()) if arch else None),
            "archive_muons": (arch["ARCHIVE"].m[("archive", "log10_p_GeV")][0] if arch else 0),
            "wall_s": time.time() - t0,
            "note": "Geant4 energy deposition per eligible gas crossing; NOT the Heed ionisation used by the microscopic "
                    "chain (Heed regenerates the primary ionisation from the track), not microscopic avalanches, not an "
                    "efficiency denominator."}
    (out / "summary.json").write_text(json.dumps(summ, indent=1) + "\n")
    s = summ["frozen_1000_selection"]
    print(f"read {summ['crossings_read']} crossings in {len(census)} chunks; eligible {summ['eligible_crossings']} "
          f"({summ['eligible_parents']} parents); missing chunks {missing}")
    print(f"frozen 1000 selection: {s['in_scanned_chunks']} in scanned chunks, identity found {s['identity_found']}, "
          f"full identity {s['full_identity_equal']}, Edep equal {s['edep_equal']}, eligible {s['eligible_under_choose']}")
    for m in mom:
        if m["variable"] in ("edep_keV", "log10_p_GeV"):
            print(f"  {m['channel']:7s} {m['population']:15s} {m['variable']:12s} N {m['n']:9d}  mean {m['mean']:.3f}  RMS {m['rms']:.3f}")
    print(f"PASS edep 2M reference -> {out}  ({summ['wall_s']:.0f} s)")


if __name__ == "__main__":
    main()
