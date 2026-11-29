#!/usr/bin/env python3
"""Gate 1 of the primary-LUT chain: the extraction is complete and reproduces the K2A preflight moments byte for byte.

  python3 identity_check.py PF EXTRACT SEALED.csv OUT.json

Read-only on PF, EXTRACT and the sealed list (only its "index" column). Writes OUT.json. Exit 0 only if ALL hold:
  * the inventory PF/inventory/events_nonsealed.txt has unique muon_NNNN ids and no sealed slot;
  * EXTRACT/batch.json lists exactly the inventory ids, each once, all with status OK (n_failed == 0);
  * every inventory id has its four extraction files (primaries.csv, moments.csv, frame.json, event.json), and no
    extraction file exists for an id outside the inventory;
  * every inventory id has exactly ONE reference PF/moments_nonsealed/chunk_*/ID.moments.csv (none missing, none
    duplicated) and the extracted moments are byte-identical to it.
Every event that fails any condition is listed by reason; nothing is excluded silently.
"""
import csv
import filecmp
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

SUFFIXES = (".primaries.csv", ".moments.csv", ".frame.json", ".event.json")


def slot(eid):
    return int(eid.rsplit("_", 1)[1])


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    pf, ex, sealed_csv, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
    problems = defaultdict(list)                       # reason -> [event ids or messages]

    inv_file = pf / "inventory" / "events_nonsealed.txt"
    lines = [l.split() for l in inv_file.read_text().splitlines() if l.strip()]
    bad_lines = [" ".join(l) for l in lines if len(l) != 2 or not l[0].startswith("muon_")]
    if bad_lines:
        problems["inventory_malformed_line"] += bad_lines[:20]
    inv = [l[0] for l in lines if len(l) == 2]
    dup = sorted(k for k, n in Counter(inv).items() if n > 1)
    if dup:
        problems["inventory_duplicate_id"] += dup
    with sealed_csv.open() as f:
        sealed = {int(r["index"]) for r in csv.DictReader(f)}
    if not sealed:
        problems["sealed_list_empty"].append(str(sealed_csv))
    problems["inventory_contains_sealed_slot"] += sorted(e for e in set(inv) if slot(e) in sealed)
    inv_set = set(inv)

    batch = json.loads((ex / "batch.json").read_text())
    bev = batch.get("events", [])
    bids = [e.get("id") for e in bev]
    problems["batch_duplicate_id"] += sorted(k for k, n in Counter(bids).items() if n > 1)
    problems["inventory_id_not_in_batch"] += sorted(inv_set - set(bids))
    problems["batch_id_not_in_inventory"] += sorted(set(bids) - inv_set)
    failed = {e["id"]: e.get("error", "") for e in bev if e.get("status") != "OK"}
    problems["extraction_failed"] += [f"{k}: {v}" for k, v in sorted(failed.items())]
    if batch.get("n_failed", 0) != len(failed):
        problems["batch_n_failed_inconsistent"].append(f"n_failed={batch.get('n_failed')} vs {len(failed)} non-OK entries")
    ok_ids = sorted(e["id"] for e in bev if e.get("status") == "OK" and e.get("id") in inv_set)

    for suf in SUFFIXES:
        have = {p.name[: -len(suf)] for p in ex.glob("*" + suf)}
        problems[f"missing_extraction_file{suf}"] += sorted(set(ok_ids) - have)
        problems[f"extraction_file_outside_inventory{suf}"] += sorted(have - inv_set)

    refs = defaultdict(list)
    for p in pf.glob("moments_nonsealed/chunk_*/*.moments.csv"):
        refs[p.name[: -len(".moments.csv")]].append(p)
    identical = 0
    for e in ok_ids:
        r = refs.get(e, [])
        if not r:
            problems["reference_missing"].append(e); continue
        if len(r) > 1:
            problems["reference_duplicated"].append(f"{e}: " + ", ".join(sorted(str(x) for x in r))); continue
        m = ex / f"{e}.moments.csv"
        if not m.exists():
            continue                                   # already listed as a missing extraction file
        if filecmp.cmp(m, r[0], shallow=False):
            identical += 1
        else:
            problems["moments_differ"].append(e)
    refs_outside = sorted(set(refs) - inv_set)

    problems = {k: v for k, v in problems.items() if v}
    passed = not problems and identical == len(inv_set) and len(inv_set) > 0
    rep = {"tool": "identity_check v1", "pass": passed, "preflight": str(pf), "extract": str(ex),
           "sealed_list": str(sealed_csv), "sealed_slots": len(sealed), "inventory_events": len(inv_set),
           "batch_events": len(bids), "batch_ok": len(ok_ids), "batch_failed": len(failed),
           "byte_identical": identical, "problems": problems,
           "references_outside_inventory": {"count": len(refs_outside), "first": refs_outside[:20],
                                            "note": "informational: preflight moments of events not in the inventory"}}
    out.write_text(json.dumps(rep, indent=1, allow_nan=False) + "\n")
    print(f"identity: inventory {len(inv_set)}, batch {len(bids)} ({len(ok_ids)} OK, {len(failed)} failed), "
          f"byte-identical {identical}")
    for k, v in problems.items():
        print(f"  {k}: {len(v)}  e.g. {v[:5]}")
    if refs_outside:
        print(f"  info: {len(refs_outside)} preflight moments files belong to events outside the inventory (not used)")
    print(("PASS" if passed else "FAIL") + f" identity (every inventory event extracted and byte-identical to its unique "
          f"preflight moments file); report {out}")
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
