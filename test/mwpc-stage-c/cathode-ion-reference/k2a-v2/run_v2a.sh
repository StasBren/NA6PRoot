#!/usr/bin/env bash
# Versioned, read-only NA60+ K2A-v2a exploratory scan on exactly 977
# existing NONSEALED 2100V microscopic muons. Never modifies frozen K2A,
# kernel or LUT; no new Heed/Garfield/Geant4 runs.
#   bash run_v2a.sh check
#   bash run_v2a.sh run v1
# Different tag for a rerun; directories never overwritten.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
MIP="$R/mip_chain_20261201T175528Z/mip_events.csv"
EXTRACT="$R/extract_20261129T205739Z/events"
KERNEL="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
BUILD="$R/k2a_v2a_build_v1"
MODE="check"
[[ "$#" -ge 1 ]] && MODE="$1"
TAG="v1"
[[ "$#" -lt 2 ]] || TAG="$2"
[[ "$MODE" == check || "$MODE" == run ]] || {
 echo "Usage: bash $0 check | run v1" >&2; exit 2;
}
[[ "$TAG" =~ ^v[0-9]+$ ]] || {
 echo "STOP invalid result tag; expected v1, v2, ...";exit 2;
}
[[ -f "$MIP" && -d "$EXTRACT" && -f "$KERNEL/kernel.json" ]] || {
 echo "STOP: missing original 2100V nonsealed sample or kernel" >&2;exit 2;
}
python3 - "$R" "$MIP" <<'PY'
import json,pathlib,sys
r=pathlib.Path(sys.argv[1]);m=pathlib.Path(sys.argv[2])
assert m.is_file()
for directory,file,key,N in [
    ("fast10k_frame_gate_v1","frame_gate.json","pass",977),
    ("k2a_batch_gate_v2","gate.json","gate_pass",38)]:
    d=json.loads((r/directory/file).read_text())
    assert d[key] is True,f"STOP {directory} numerical gate not passed"
    seen=d.get("events_checked") if N==977 else d.get("usable_checked",0)+d.get("blocked_checked",0)
    assert seen==N,f"STOP {directory} census mismatch"
print("PASS original geometry and 100ns K2A numerical preconditions")
PY
cmake -S "$HERE" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD" --target k2a_v2_scan k2a_v2_test -j2
GOOD="$(python3 - "$MIP" "$EXTRACT" <<'PY'
import csv,pathlib,sys
f=pathlib.Path(sys.argv[1]);extract=pathlib.Path(sys.argv[2])
with f.open(newline="") as h:rows=list(csv.DictReader(h))
assert len(rows)==977 and len({r["event"] for r in rows})==977
for x in rows:
    eid=x["event"]
    assert eid.startswith("muon_") and eid[5:].isdigit(),"Refusing non-muon event ID"
    if x["k2a_usable"].lower()=="true":
        p=extract/(eid+".moments.csv")
        assert p.is_file()
        print(p)
        break
else:raise SystemExit("STOP no nonsealed K2A accepted source event")
PY
)"
"$BUILD/k2a_v2_test" "$KERNEL" "$GOOD"
if [[ "$MODE" == check ]]; then
 echo "PASS K2A-v2a compiled and passed synthetic/real-sample invariance tests."
 echo "Next: bash \"$HERE/run_v2a.sh\" run v1"
 exit 0
fi

OUTPUT="$R/k2a_v2a_$TAG"
[[ ! -e "$OUTPUT" ]] || {
 echo "STOP result directory already exists: $OUTPUT" >&2
 echo "Use a NEW versioned tag for a rerun (e.g. run v2)." >&2
 exit 2
}
mkdir "$OUTPUT"
{
 sha256sum "$MIP"
 sha256sum "$KERNEL/K.npy" "$KERNEL/KPHI0.npy" "$KERNEL/kernel.json"
 cat "$BUILD/k2a_v2_build_info.txt"
} > "$OUTPUT/source_provenance.txt"
echo "=== K2A-v1 exact replay, 977 existing nonsealed events ==="
"$BUILD/k2a_v2_scan" --mip-events "$MIP" --extract "$EXTRACT" \
  --kernel "$KERNEL" --out "$OUTPUT/exact_v1.csv" \
  > "$OUTPUT/exact.log" 2>&1 || {
  tail -n 40 "$OUTPUT/exact.log" >&2; exit 2;
}
cat "$OUTPUT/exact.log"
echo "=== K2A-v2a RESEARCH PROPOSAL only; physical validation NOT performed ==="
"$BUILD/k2a_v2_scan" --mip-events "$MIP" --extract "$EXTRACT" \
  --kernel "$KERNEL" --out "$OUTPUT/proposal_unvalidated.csv" \
  --experimental-radius-proposal --max-invalid-fraction 1e-5 \
  --max-UV-bound-fC 0.01 \
  > "$OUTPUT/proposal.log" 2>&1 || {
  tail -n 40 "$OUTPUT/proposal.log" >&2; exit 2;
}
cat "$OUTPUT/proposal.log"
python3 "$HERE/v2a_compare.py" \
  --exact "$OUTPUT/exact_v1.csv" \
  --proposal "$OUTPUT/proposal_unvalidated.csv" \
  --out "$OUTPUT/comparison"
cat "$OUTPUT/comparison/summary.md"
echo "K2A-v2a is an UNVALIDATED research proposal; baseline production K2A remains unchanged."
echo "Results: $OUTPUT"
