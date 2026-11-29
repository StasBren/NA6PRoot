#!/usr/bin/env python3
"""Allowed-diff check: the seeded-primaries generator copy may differ from the FROZEN generator only inside marked blocks.

  check_seeded_generator_diff.py [--frozen FROZEN.cxx] [--seeded SEEDED.cxx] [--report OUT.json]

Rules (exit 0 = PASS, 1 = FAIL), as check_inline_generator_diff.py of the K2A-inline copy:
  * the frozen source has its recorded sha256 (1436a715...f874f); the frozen file itself is never modified;
  * blocks are '// SEEDED-PRIMARIES BEGIN <name>' ... '// SEEDED-PRIMARIES END <name>', not nested, each name exactly
    once, and the set of names is exactly ALLOWED;
  * removing every block and putting back the block's '//@frozen <line>' lines (verbatim, in order) gives a file that is
    BYTE-IDENTICAL to the frozen source: every frozen line is untouched or kept verbatim inside the block replacing it;
  * no '//@frozen' line and no seeded-mode identifier outside a block.
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AV = HERE.parents[2] / "mwpc-avalanche"
FROZEN_SHA = "1436a71575cc34c002b49130a017409364e551ed11a35d1ee31df17224f5874f"
ALLOWED = {
    "header": "comment describing the copy",
    "state": "seed-list path and SeededPrimaries() reader (new code only, after the frozen HeedPrimaries)",
    "options": "main: --seeded-cathode-ion-reference ... SEEDS.csv -> frozen --cathode-ion-reference argument list",
    "primaries": "main: electrons from SeededPrimaries() when a seed list is given, else the frozen HeedPrimaries() call",
}
TAG = "SEEDED-PRIMARIES"
BEGIN = re.compile(rf"^// {TAG} BEGIN (\S+)$")
END = re.compile(rf"^// {TAG} END (\S+)$")
OUTSIDE = re.compile(r"SeededPrimaries|gSeedPath|seeded-cathode|SEEDED")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--frozen", type=Path, default=AV / "phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx")
    ap.add_argument("--seeded", type=Path, default=AV / "phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx")
    ap.add_argument("--report", type=Path)
    a = ap.parse_args()
    problems = []
    fb = a.frozen.read_bytes()
    sha = hashlib.sha256(fb).hexdigest()
    if sha != FROZEN_SHA:
        problems.append(f"frozen source sha256 {sha} != recorded {FROZEN_SHA}")
    lines = a.seeded.read_text().split("\n")
    out, blocks, cur, replaced = [], {}, None, []
    for no, l in enumerate(lines, 1):
        mb, me = BEGIN.match(l), END.match(l)
        if mb:
            if cur:
                problems.append(f"line {no}: nested block {mb.group(1)} inside {cur}")
            cur = mb.group(1)
            if cur in blocks:
                problems.append(f"line {no}: block {cur} appears twice")
            blocks[cur] = {"begin_line": no, "frozen_lines_kept": 0, "new_lines": 0}
            continue
        if me:
            if me.group(1) != cur:
                problems.append(f"line {no}: END {me.group(1)} does not close {cur}")
            else:
                blocks[cur]["end_line"] = no
            cur = None
            continue
        if cur:
            if l.startswith("//@frozen "):
                out.append(l[len("//@frozen "):]); blocks[cur]["frozen_lines_kept"] += 1
                replaced.append({"block": cur, "frozen_line": l[len("//@frozen "):]})
            else:
                blocks[cur]["new_lines"] += 1
            continue
        if "//@frozen" in l or OUTSIDE.search(l):
            problems.append(f"line {no}: seeded-mode text outside a marked block: {l.strip()[:100]}")
        out.append(l)
    if cur:
        problems.append(f"unterminated block {cur}")
    if set(blocks) != set(ALLOWED):
        problems.append(f"block names {sorted(blocks)} != allowed {sorted(ALLOWED)}")
    identical = "\n".join(out).encode() == fb
    if not identical:
        fl = fb.decode().split("\n")
        for i, (x, y) in enumerate(zip(out, fl), 1):
            if x != y:
                problems.append(f"restored line {i} differs from frozen: {x!r} vs {y!r}"); break
        else:
            problems.append(f"restored length {len(out)} lines vs frozen {len(fl)} lines")
    rep = {"tool": "check_seeded_generator_diff.py", "status": "PASS" if not problems else "FAIL", "frozen": str(a.frozen),
           "frozen_sha256": sha, "seeded": str(a.seeded), "seeded_sha256": hashlib.sha256(a.seeded.read_bytes()).hexdigest(),
           "restored_identical_to_frozen": identical,
           "blocks": {k: {**v, "purpose": ALLOWED.get(k, "NOT ALLOWED")} for k, v in blocks.items()},
           "replaced_frozen_lines": replaced, "problems": problems}
    if a.report:
        a.report.write_text(json.dumps(rep, indent=1) + "\n")
    for k, v in blocks.items():
        print(f"  block {k:<10} lines {v['begin_line']}-{v.get('end_line', '?')}: {v['new_lines']} new, "
              f"{v['frozen_lines_kept']} frozen kept verbatim")
    for p in problems:
        print("  PROBLEM:", p)
    print(("PASS" if not problems else "FAIL") + f" seeded generator diff: {len(blocks)} marked blocks; restored source "
          f"{'IS' if identical else 'is NOT'} byte-identical to the frozen generator (sha256 {sha[:12]}...)")
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())
