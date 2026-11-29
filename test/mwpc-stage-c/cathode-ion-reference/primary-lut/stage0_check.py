#!/usr/bin/env python3
"""Stage 0 of the primary-LUT validation: READ-ONLY check of the inputs before anything is extracted.

  python3 stage0_check.py PF [SELECTION_DIR] [S0ROOT] [KERNEL_DIR]

PF             K2A campaign preflight (inventory/events_nonsealed.txt, inventory/inventory_check.json, moments_nonsealed/)
SELECTION_DIR  phase_space_2100_signal40_v1 holding sealed_validation20.csv; default: the selection the preflight
               inventory itself recorded (inventory_check.json "selection"). It must be that same directory.
S0ROOT, KERNEL_DIR  optional, stage 2 only (reported, never required here)

Reads: the inventory files, ONLY the index column of sealed_validation20.csv, directory listings of the non-sealed
archive slots, and outcome.json of NON-sealed S0 slots. Never opens a sealed slot's files, PF/moments_sealed or
inventory/events_sealed.txt. Writes nothing. Exit 0 only if stage 1 can start.
"""
import csv
import json
import os
import sys
from pathlib import Path

fails = []


def chk(ok, msg):
    print(("OK    " if ok else "FAIL  ") + msg)
    if not ok:
        fails.append(msg)
    return ok


def info(msg):
    print("INFO  " + msg)


def slot(name):
    return int(name.rsplit("_", 1)[1])


def main():
    if not 2 <= len(sys.argv) <= 5:
        sys.exit(__doc__)
    pf = Path(sys.argv[1])
    ic_path = pf / "inventory" / "inventory_check.json"
    ic = json.loads(ic_path.read_text()) if ic_path.is_file() else None
    chk(ic is not None, f"preflight inventory report {ic_path}")
    if ic is not None:
        chk(ic.get("pass") is True, f"preflight inventory passed (problems: {ic.get('problems')})")
        info(f"preflight archive: {ic.get('archive')}")
        info(f"preflight selection: {ic.get('selection')}  (exists here: {Path(str(ic.get('selection'))).is_dir()})")
    sel = Path(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] else (Path(ic["selection"]) if ic else None)
    if sel is None:
        chk(False, "no selection directory given and none recorded"); return finish()
    if ic is not None:
        chk(os.path.realpath(sel) == os.path.realpath(ic["selection"]),
            f"selection {sel} is the one the preflight used ({ic['selection']})")
    sealed_csv = sel / "sealed_validation20.csv"
    sealed = set()
    if chk(sealed_csv.is_file(), f"sealed list {sealed_csv}"):
        with sealed_csv.open() as f:
            sealed = {int(r["index"]) for r in csv.DictReader(f)}
        chk(len(sealed) > 0, f"sealed list: {len(sealed)} slots in its index column (20 expected for the real selection)")
        if ic is not None:
            chk(ic.get("n_sealed") == len(sealed), f"preflight recorded n_sealed = {ic.get('n_sealed')}")

    inv = pf / "inventory" / "events_nonsealed.txt"
    rows = [l.split() for l in inv.read_text().splitlines() if l.strip()] if inv.is_file() else []
    chk(bool(rows) and all(len(r) == 2 and r[0].startswith("muon_") for r in rows), f"inventory: {len(rows)} lines 'muon_NNNN PATH'")
    ids = {r[0] for r in rows}
    chk(len(ids) == len(rows), "inventory ids unique")
    chk(not ({slot(i) for i in ids} & sealed), "inventory contains no sealed slot")
    roots = [Path(r[1]) for r in rows]
    miss = [str(p) for p in roots if not p.is_file()]
    chk(not miss, f"archive ROOT files present: {len(roots) - len(miss)}/{len(roots)}" + (f"; first missing {miss[0]}" if miss else ""))
    one = lambda d, pat: len(list(d.glob(pat))) == 1
    heed = sum(p.is_file() and one(p.parent, "*_heed_clusters.csv") and one(p.parent, "*_heed_primaries.csv") for p in roots)
    tim = sum(p.is_file() and one(p.parent, "*_muon_timing.csv") for p in roots)
    info(f"Heed cluster + primary CSVs next to the archive: {heed}/{len(roots)} (needed by ionization, validate-fast-ion)")
    info(f"muon timing CSV next to the archive: {tim}/{len(roots)} (bench only)")
    if roots and roots[0].is_file():
        info(f"example archive dir {roots[0].parent}: " + ", ".join(sorted(x.name for x in roots[0].parent.iterdir())[:15]))

    refs = {}
    for p in pf.glob("moments_nonsealed/chunk_*/*.moments.csv"):
        refs.setdefault(p.name[: -len(".moments.csv")], []).append(p)
    chk(all(i in refs for i in ids), f"preflight moments for the identity check: {sum(i in refs for i in ids)}/{len(ids)} inventory events")
    chk(not [i for i in ids if len(refs.get(i, [])) > 1], "no inventory event has two preflight moments files")

    if len(sys.argv) > 4 and sys.argv[4]:
        kd = Path(sys.argv[4])
        info(f"kernel {kd}: kernel.json {'present' if (kd / 'kernel.json').is_file() else 'MISSING'}, "
             f"K.npy {'present' if (kd / 'K.npy').is_file() else 'MISSING'} (stage 2 only)")
    if len(sys.argv) > 3 and sys.argv[3] and sealed:
        s0 = Path(sys.argv[3])
        nested = sorted(s0.glob("muon_*/muons/muon_*/outcome.json")); flat = sorted(s0.glob("muons/muon_*/outcome.json"))
        outs = [o for o in nested + flat if slot(o.parent.name) not in sealed]
        good = set()
        for o in outs:
            try:
                S = (json.loads(o.read_text()).get("runtime") or {}).get("S0") or {}
                if isinstance(S.get("total_T1_single_pass"), (int, float)):
                    good.add(o.parent.name)
            except ValueError:
                pass
        info(f"S0 outcome.json under {s0}: {len(nested)} nested, {len(flat)} flat (sealed slots not opened); "
             f"non-sealed with runtime.S0.total_T1_single_pass: {len(good)}, of them in the inventory: {len(good & ids)} (stage 2 only)")
    return finish()


def finish():
    print("\nSTAGE 0 " + ("PASS" if not fails else f"FAIL ({len(fails)}): " + "; ".join(fails)))
    sys.exit(0 if not fails else 1)


if __name__ == "__main__":
    main()
