#!/usr/bin/env bash
# Frozen 2100V seven-wire K2A numerical-domain studies; no new transport.
# Modes: bash run_v2b_coverage.sh s0|micro|fast v1
# Original 977 reference, 10k model and kernels are read-only.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
MIP="$R/mip_chain_20261201T175528Z/mip_events.csv"
EXTRACT="$R/extract_20261129T205739Z/events"
FAST="$R/fast10k_jpsi_full_v1"
S0="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740"
KERNEL="$R/k2a_v2b_green_kernel_v2/kernel"
PLAN="$R/k2a_v2b_grid_plan_v2/grid_plan.json"
BATCH="$R/fast10k_batch_build_v1/k2a_batch_100ns"
STAGE="s0"
TAG="v1"
if [[ "$#" -ge 1 ]];then STAGE="$1";fi
if [[ "$#" -ge 2 ]];then TAG="$2";fi
[[ "$#" -le 2 && ( "$STAGE" == s0 || "$STAGE" == micro || "$STAGE" == fast ) ]] || {
  echo "Usage: bash $0 s0|micro|fast v1" >&2; exit 2;
}
[[ "$TAG" =~ ^v[0-9]+$ ]] || { echo "STOP invalid version tag: $TAG" >&2; exit 2; }
for p in "$V" "$KERNEL/kernel.json" "$PLAN" "$MIP" "$FAST/events.csv" \
         "$FAST/batch.csv" "$BATCH" "$S0/kernel_r14t72edge5/kernel.json" ; do
  [[ -f "$p" ]] || { echo "STOP missing input: $p" >&2; exit 2; }
done
"$V" - "$KERNEL" "$R/k2a_v2b_green_kernel_v2/kernel_regression/kernel_overlap.json" "$PLAN" <<'PY'
import json,pathlib,sys
k,overlap,plan=map(pathlib.Path,sys.argv[1:])
d=json.loads(overlap.read_text());g=json.loads(plan.read_text())
if d["status"]!="PASS_NUMERICAL_OVERLAP":
    raise SystemExit("STOP frozen kernel regression failed")
meta=json.loads((k/"kernel.json").read_text())
if meta["green_axes"]["wires"]!=list(range(-3,4)):
    raise SystemExit("STOP not a seven-wire K2A kernel")
if meta["green_axes"]["r_um"]!=g["grid"]["r_um"]:
    raise SystemExit("STOP new kernel radial axis not verified")
print("PASS seven-wire kernel provenance/old-grid regression")
PY

if [[ "$STAGE" == s0 ]];then
  DEST="$R/k2a_v2b_S0_summary_$TAG"
  [[ ! -e "$DEST" ]] || { echo "STOP output already exists: $DEST" >&2; exit 2; }
  "$V" "$HERE/v2b_validation_summary.py" s0 \
     --green-s0 "$R/k2a_v2b_green_kernel_v2/S0_green_closure_report" \
     --k2a-s0 "$R/k2a_v2b_green_kernel_v2/S0_k2a_waveform_report" \
     --plan "$PLAN" --out "$DEST"
  cat "$DEST/summary.md"
  exit 0
fi

DEST="$(printf '%s/k2a_v2b_%s_%s' "$R" "$STAGE" "$TAG")"
[[ ! -e "$DEST" ]] || { echo "STOP output already exists: $DEST" >&2; exit 2; }
mkdir "$DEST"
if [[ "$STAGE" == micro ]];then
  "$V" - "$MIP" "$EXTRACT" "$DEST/k2a_jobs.csv" <<'PY'
import csv,pathlib,sys
mip,extract,out=map(pathlib.Path,sys.argv[1:])
with mip.open(newline="") as f: orig=list(csv.DictReader(f))
ids=[r["event"] for r in orig]
if len(orig)!=977 or len(set(ids))!=977 or any(
    not (k.startswith("muon_") and k[5:].isdigit()) for k in ids):
    raise SystemExit("STOP expected exactly 977 existing nonsealed muons")
if sum(r["k2a_usable"].lower()=="true" for r in orig)!=929:
    raise SystemExit("STOP frozen 929/48 sample does not match")
with out.open("w",newline="") as f:
    w=csv.writer(f)
    w.writerow(("id","moments_path","edep_eV","n_primaries","source","station"))
    for k in ids:
        file=(extract/(k+".moments.csv")).resolve()
        if not file.is_file():
            raise SystemExit("STOP missing source moments: "+str(file))
        # Do not invent Geant4 deposited energy, primaries or station.
        w.writerow((k,str(file),"","","microscopic_2100V_reference",""))
print("PASS 977 explicit nonsealed microscopic event manifest")
PY
  echo "K2A-v2b seven-wire response on existing 977 MICROSCOPIC muons"
  "$BATCH" --kernel "$KERNEL" --manifest "$DEST/k2a_jobs.csv" \
       --out "$DEST/batch.csv" > "$DEST/batch.log" 2>&1 || {
     tail -n 60 "$DEST/batch.log" >&2; exit 2;
  }
  tail -n 15 "$DEST/batch.log"
  "$V" "$HERE/v2b_validation_summary.py" micro --original-mip "$MIP" \
    --new-batch "$DEST/batch.csv" \
    --v2a-proposal "$R/k2a_v2a_v1/proposal_unvalidated.csv" \
    --out "$DEST/comparison"
else
  [[ -f "$FAST/k2a_jobs.csv" ]] || { echo "STOP missing frozen 10k jobs" >&2; exit 2; }
  echo "K2A-v2b seven-wire response on FROZEN 10k preliminary fast-model muons"
  "$BATCH" --kernel "$KERNEL" --manifest "$FAST/k2a_jobs.csv" \
      --out "$DEST/batch.csv" > "$DEST/batch.log" 2>&1 || {
    tail -n 60 "$DEST/batch.log" >&2; exit 2;
  }
  tail -n 15 "$DEST/batch.log"
  "$V" "$HERE/v2b_validation_summary.py" fast \
    --original-batch "$FAST/batch.csv" --new-batch "$DEST/batch.csv" \
    --out "$DEST/comparison"
fi
cat "$DEST/comparison/summary.md"
echo "Numerical-domain/charge comparison ONLY; extended wires require independent S0 physics approval."
