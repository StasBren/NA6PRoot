#!/usr/bin/env python3
"""READ-ONLY scan of the 2100 V campaign archive for primaries whose Heed start lies inside an anode wire.

  python3 anode_scan.py PF OUT.json

PF      K2A preflight directory (PF/inventory/inventory_check.json names the archive root and the selection)
OUT     report (strict JSON); also prints a summary

Why: the frozen generator's HeedPrimaries() places primaries in a wire-free gas volume (only |v| < 3 mm is cut).
A primary inside a 30 um anode then fails AvalancheElectron (successful = 0) and the frozen archive reader refuses the
WHOLE archive, so such events cannot be in the usable sample. This scan measures how often that happens.

For every slot directory muon_NNNN of the archive root that is NOT a sealed validation slot (sealed indices from the
selection's sealed_validation20.csv, index column only; a sealed slot is skipped before any of its files is opened),
reads the per-seed table (*_seed.csv[.gz], not *_wire_seed.csv): primary_index, seed_u_mm, seed_v_mm, successful.
r = distance to the nearest wire (wires at u = 3 k mm in the patch frame). Reports per slot: primaries, unsuccessful,
starts inside the anode (r < 15 um), unsuccessful starts outside it, and whether the slot is in the usable list.
Writes nothing but OUT.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R_WIRE_MM, PITCH_MM = 0.015, 3.0


def clean(df):
    return [{k: (None if isinstance(v, float) and v != v else (bool(v) if isinstance(v, (bool, np.bool_)) else
                 int(v) if isinstance(v, (np.integer,)) else float(v) if isinstance(v, np.floating) else v))
             for k, v in r.items()} for r in df.astype(object).to_dict("records")]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    pf, out = Path(sys.argv[1]), Path(sys.argv[2])
    if out.exists():
        sys.exit(f"{out} exists")
    inv = json.loads((pf / "inventory" / "inventory_check.json").read_text())
    root, sel = Path(inv["archive"]), Path(inv["selection"])
    with open(sel / "sealed_validation20.csv", newline="") as f:
        sealed = {int(r["index"]) for r in csv.DictReader(f)}
    usable = {l.split()[0] for l in (pf / "inventory" / "events_nonsealed.txt").read_text().splitlines() if l.strip()}
    slots, rows = [], []
    for d in sorted(root.glob("muon_*")):
        try:
            i = int(d.name[5:])
        except ValueError:
            continue
        if i in sealed:
            continue                                   # never look inside a sealed slot
        slots.append(d.name)
        f = [p for p in sorted(d.glob("*_seed.csv*")) if "wire_seed" not in p.name]
        r = {"slot": d.name, "usable": d.name in usable, "seed_table": f[0].name if f else None}
        if not f:
            rows.append({**r, "primaries": None}); continue
        try:
            s = pd.read_csv(f[0], usecols=["primary_index", "seed_u_mm", "seed_v_mm", "successful"])
        except (pd.errors.EmptyDataError, ValueError) as x:     # empty or truncated table (e.g. a failed slot)
            rows.append({**r, "primaries": None, "seed_table_problem": type(x).__name__ + ": " + str(x)[:120]}); continue
        g = s.groupby("primary_index").agg(u=("seed_u_mm", "first"), v=("seed_v_mm", "first"), ok=("successful", "min"))
        rr = np.hypot(g.u - PITCH_MM * np.rint(g.u / PITCH_MM), g.v)
        inside, bad = rr < R_WIRE_MM, g.ok != 1
        rows.append({**r, "primaries": int(len(g)), "unsuccessful": int(bad.sum()), "inside_anode": int(inside.sum()),
                     "unsuccessful_inside": int((bad & inside).sum()), "unsuccessful_outside": int((bad & ~inside).sum()),
                     "successful_inside": int((~bad & inside).sum()), "r_min_mm": float(rr.min()) if len(rr) else None})
    D = pd.DataFrame(rows)
    have = D[D.primaries.notna()].copy()
    rep = {"tool": "anode_scan.py", "archive": str(root), "selection": str(sel), "pf": str(pf.resolve()),
           "sealed_slots_skipped": len(sealed), "slots_scanned": len(slots), "slots_without_seed_table": int(D.primaries.isna().sum()),
           "slots_with_unreadable_seed_table": clean(D[D.get("seed_table_problem", pd.Series(dtype=object)).notna()]) if "seed_table_problem" in D else [],
           "primaries": int(have.primaries.sum()), "primaries_inside_anode": int(have.inside_anode.sum()),
           "fraction_primaries_inside_anode": float(have.inside_anode.sum() / max(have.primaries.sum(), 1)),
           "slots_with_unsuccessful": int((have.unsuccessful > 0).sum()),
           "slots_with_unsuccessful_inside_anode_only": int(((have.unsuccessful > 0) & (have.unsuccessful_outside == 0)).sum()),
           "slots_with_unsuccessful_outside_anode": int((have.unsuccessful_outside > 0).sum()),
           "usable_slots_with_unsuccessful": int(((have.unsuccessful > 0) & have.usable).sum()),
           "successful_starts_inside_anode": int(have.successful_inside.sum()),
           "affected_slots": clean(have[have.unsuccessful > 0]), "not_usable_slots": clean(D[~D.usable])}
    out.write_text(json.dumps(rep, indent=1, allow_nan=False) + "\n")
    for k in ("slots_scanned", "slots_without_seed_table", "primaries", "primaries_inside_anode",
              "fraction_primaries_inside_anode", "slots_with_unsuccessful", "slots_with_unsuccessful_inside_anode_only",
              "slots_with_unsuccessful_outside_anode", "usable_slots_with_unsuccessful", "successful_starts_inside_anode"):
        print(f"{k}: {rep[k]}")
    for r in rep["affected_slots"][:20]:
        print(f"  {r['slot']}: usable={r['usable']} primaries={r['primaries']} unsuccessful={r['unsuccessful']} "
              f"(inside anode {r['unsuccessful_inside']}, outside {r['unsuccessful_outside']})")
    for r in rep["slots_with_unreadable_seed_table"][:20]:
        print(f"  unreadable seed table: {r['slot']} usable={r['usable']} {r['seed_table_problem']}")
    for r in rep["not_usable_slots"][:20]:
        print(f"  not usable: {r['slot']} seed_table={r['seed_table']} primaries={r.get('primaries')} unsuccessful={r.get('unsuccessful')}")
    print(f"REPORT={out}")


if __name__ == "__main__":
    main()
