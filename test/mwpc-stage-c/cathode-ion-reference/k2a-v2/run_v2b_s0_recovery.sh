#!/usr/bin/env bash
# Recover physical S0 for true-ion outer-wire muon_0599 from its EXISTING
# 96k-row archived frozen 2100V ion path export. No Garfield transport, Heed,
# or avalanches are rerun; ONLY physical strip origin is translated U-2, V0.
#
# bash run_v2b_s0_recovery.sh check v1 [source_recenter_plan_version]
# bash run_v2b_s0_recovery.sh run   v1 [source_recenter_plan_version]
#
# S0 and K2A have overlapping, not identical 11-strip physical windows.
# The old K2A D grid also excludes some edge strips. Its unmodified Python
# evaluator requires EQUAL strip counts on U/V, so construct only the largest
# exact common D-supported contiguous ROI. This is NOT full detector readout.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SA="$(cd "$HERE/../spatial-ablation" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
P="$R/k2a_v2b_S0_target_prep_v1"
NEW="$R/k2a_v2b_green_kernel_v2/kernel"
EXTRACT="$R/extract_20261129T205739Z/events"
MODE="check"
TAG="v1"
PLANTAG="v1"
if [[ "$#" -ge 1 ]];then MODE="$1";fi
if [[ "$#" -ge 2 ]];then TAG="$2";fi
if [[ "$#" -ge 3 ]];then PLANTAG="$3";fi
[[ "$#" -le 3 && ( "$MODE" == check || "$MODE" == run ) ]] || {
 echo "Usage: bash $0 check|run v1 [recenter_plan_tag]" >&2;exit 2;
}
[[ "$TAG" =~ ^v[0-9]+$ && "$PLANTAG" =~ ^v[0-9]+$ ]] || {
 echo "STOP invalid recovery tag" >&2;exit 2;
}
PLAN="$R/k2a_v2b_S0_recenter_plan_$PLANTAG/plan.json"
OUT="$R/k2a_v2b_S0_recenter_replay_$TAG"
SRC="$P/muon_0599/frozen_export"
MOM="$EXTRACT/muon_0599.moments.csv"
[[ -f "$PLAN" && -f "$P/source_sha256.txt" ]] || {
 echo "STOP missing audited source plan or frozen input hashes" >&2;exit 2;
}
[[ -f "$MOM" && -f "$NEW/kernel.json" &&
    -s "$SRC/ions.csv" && -s "$SRC/vertices.f64" ]] || {
 echo "STOP missing preserved 96k real S0 sources or seven-wire kernel" >&2;exit 2;
}
[[ ! -e "$OUT" ]] || { echo "STOP versioned output exists: $OUT" >&2;exit 2; }
(cd / && sha256sum -c --status "$P/source_sha256.txt") || {
 echo "STOP original 2100V source hashes changed" >&2;exit 2;
}
[[ -f "$HOME/t_ladder_deps.env" ]] || {
 echo "STOP missing pinned t_ladder_deps.env" >&2;exit 2;
}
source "$HOME/t_ladder_deps.env"
[[ -n "$(printenv MWPC_SPECTRAL_LUT || true)" &&
   -n "$(printenv MWPC_NUMW_DIR || true)" &&
   -f "$MWPC_SPECTRAL_LUT" &&
   -f "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" ]] || {
 echo "STOP frozen spectral LUT/replay dependencies unavailable" >&2;exit 2;
}
"$V" - "$PLAN" "$SRC" "$MOM" "$MWPC_SPECTRAL_LUT" \
      "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" <<'PY'
import hashlib,json,pathlib,shutil,sys
plan=json.load(open(sys.argv[1]))
source=pathlib.Path(sys.argv[2])
mom=pathlib.Path(sys.argv[3])
lut=pathlib.Path(sys.argv[4])
replay=pathlib.Path(sys.argv[5])
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<22),b""):h.update(b)
    return h.hexdigest()
for path,key in ((source/"ions.csv","source_ions_sha256"),
                 (source/"complete.txt","source_complete_sha256"),
                 (source/"vertices.f64","source_vertices_sha256"),
                 (mom,"source_moments_sha256")):
    if sha(path)!=plan[key]:
        raise SystemExit("STOP source changed since exact frozen phase preflight: "+str(path))
if plan["shift"]!={"U":-2,"V":0}:
    raise SystemExit("STOP physical strip mapping not exact audited -2/0 choice")
counts=plan["shared_roi_counts"]
if counts["U"]!=counts["V"] or not 7<=counts["U"]<=9:
    raise SystemExit("STOP no valid same-width U/V ROI within frozen D support")
selected=plan["K2A_evaluated_roi_labels"]
if any(len(selected[side])!=counts[side] or
       selected[side]!=plan["shared_roi_labels"][side]
       for side in ("U","V")):
    raise SystemExit("STOP planned strip identities incompatible with K2A evaluator")
print("PASS identical physical-strip ROI selection:",counts,"(not full 11+11)")
provenance=pathlib.Path.home()/"na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/provenance_prepare_0000.txt"
d=dict(line.split("=",1) for line in provenance.read_text().splitlines() if "=" in line)
for p,k in ((lut,"lut_sha256"),(replay,"replay_sha256")):
    if sha(p)!=d[k]:
        raise SystemExit("STOP LUT/replay does NOT match previously frozen S0 "+k)
size=(source/"vertices.f64").stat().st_size
if shutil.disk_usage(source).free < max(3*size,2*1024**3):
    raise SystemExit("STOP insufficient free disk for safe independent S0 path copies")
print("PASS exact source hashes, frozen spectral replay and space preflight")
PY
"$V" - "$MWPC_NUMW_DIR" <<'PY'
import sys,numpy,scipy
sys.path.insert(0,sys.argv[1])
import p3_replay_full_spectral_muon
print("PASS pinned numerical weighting runtime imports")
PY
if [[ "$MODE" == check ]];then
 echo "PASS check-only, no output created; original ion paths preserved"
 exit 0
fi

mkdir "$OUT"
cp "$PLAN" "$OUT/readout_frame_plan.json"
echo "REFRAME original RKF ion trajectories: translate ONLY physical strip origins"
"$V" "$HERE/v2b_s0_recenter.py" reframe \
  --plan "$PLAN" --out "$OUT/S0_raw/export" > "$OUT/reframe.log" 2>&1 || {
 tail -n 60 "$OUT/reframe.log" >&2;exit 2;
}
# Header only: s_kernel.py apply reads just column names. This file does
# NOT contain waveform values and must never be treated as a S0 measurement.
"$V" - "$PLAN" "$OUT/K2A_physical_header_ONLY.csv" <<'PY'
import json,pathlib,sys
p=json.load(open(sys.argv[1]))
d=p["K2A_evaluated_roi_labels"]
if not len(d["U"])==len(d["V"])>=7:
    raise SystemExit("STOP K2A cannot write unequal plane strip dimensions")
pathlib.Path(sys.argv[2]).write_text(
    "time_center_ns,"+",".join(d["U"]+d["V"])+"\n")
print("PASS selected exact D-supported physical K2A strip ROI (header only)",
      len(d["U"]),len(d["V"]))
PY
echo "K2A-v2b response: selected exact D-supported equal-width U/V ROI; other channels are NOT computed"
"$V" "$SA/s_kernel.py" apply "$NEW" "$MOM" \
   "$OUT/K2A_physical_header_ONLY.csv" "$OUT" \
   --model K2A --suffix "_baseline_$TAG" --window-ns 7000 --repeat 1 \
   > "$OUT/K2A.log" 2>&1 || {
 tail -n 60 "$OUT/K2A.log" >&2;exit 2;
}

echo "S0_raw: unchanged original numerical weighting replay on phase-safe physical strips"
(cd "$MWPC_NUMW_DIR" && "$V" p3_replay_full_spectral_muon.py \
   "$MWPC_SPECTRAL_LUT" "$OUT/S0_raw/export" \
   "$OUT/S0_raw/replay" --half-strips 5) \
   > "$OUT/S0_raw.log" 2>&1 || {
 tail -n 60 "$OUT/S0_raw.log" >&2;exit 2;
}

echo "S0_cloud: original RKF ion positions and rebased readout, collapsed original cloud timing"
"$V" "$HERE/v2b_cloud_time_reference.py" \
    --frozen-export "$OUT/S0_raw/export" --moments "$MOM" \
    --out "$OUT/S0_cloud/export" > "$OUT/cloud_time.log" 2>&1 || {
 tail -n 60 "$OUT/cloud_time.log" >&2;exit 2;
}
"$V" "$SA/s_kernel.py" moments "$OUT/S0_cloud/export" \
    "$OUT/S0_cloud_moments.csv" > "$OUT/moments.log" 2>&1 || {
 tail -n 60 "$OUT/moments.log" >&2;exit 2;
}
"$V" "$HERE/v2b_target_moment_gate.py" \
    --original "$MOM" --independent-s0 "$OUT/S0_cloud_moments.csv" \
    --shift-u -2 --shift-v 0 --out "$OUT/moment_parity.json"

echo "S0_cloud: unchanged original numerical weighting replay after controlled cloud-time collapse"
(cd "$MWPC_NUMW_DIR" && "$V" p3_replay_full_spectral_muon.py \
  "$MWPC_SPECTRAL_LUT" "$OUT/S0_cloud/export" \
  "$OUT/S0_cloud/replay" --half-strips 5) \
  > "$OUT/S0_cloud.log" 2>&1 || {
 tail -n 60 "$OUT/S0_cloud.log" >&2;exit 2;
}

echo "COMPARE 7us ion-only waveforms and explicitly quantify unshared physical edge channels"
"$V" "$HERE/v2b_s0_roi_compare.py" --plan "$PLAN" \
  --s0-raw "$OUT/S0_raw" --s0-cloud "$OUT/S0_cloud" \
  --k2a "$OUT/K2Akern_baseline_$TAG" \
  --out "$OUT/ROI_comparison"
cat "$OUT/ROI_comparison/comparison.md"
echo "S0 vs K2A comparison is D-supported physical ROI ONLY, not full 11-strip detector approval; uncomputed K2A edges are UNKNOWN."
