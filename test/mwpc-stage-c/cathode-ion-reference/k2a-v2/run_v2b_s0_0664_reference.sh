#!/usr/bin/env bash
# Exact archived muon_0664 S0 verification stages:
#    plan v1:  phase-safe, K2A D-grid physical-strip ROI (no physics)
#    check v1: sealed true-ion source/LUT/replay identity (no output)
#    run v1:   ONE independent raw-timed 100us S0 weighting replay, plus K2A
#    report v1: S0 versus K2A 7us physical ROI, no physics rerun
# Never rerun archived Heed, avalanche or the completed 188161-ion RKF paths.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SA="$(cd "$HERE/../spatial-ablation" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
PY="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
PRE="$R/k2a_v2b_S0_muon0664_export_v1"
SRC="$PRE/frozen_export"
PHASE="$R/k2a_v2b_S0_muon0664_phase_v1"
MOM="$R/extract_20261129T205739Z/events/muon_0664.moments.csv"
KERNEL="$R/k2a_v2b_green_kernel_v2/kernel"
PROV="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/provenance_prepare_0000.txt"
MODE="check"
TAG="v1"
if [[ "$#" -ge 1 ]];then MODE="$1";fi
if [[ "$#" -ge 2 ]];then TAG="$2";fi
[[ "$#" -le 2 && ( "$MODE" == plan || "$MODE" == check || "$MODE" == run || "$MODE" == report ) ]] || {
  echo "Usage: bash $0 plan|check|run|report v1" >&2;exit 2;
}
[[ "$TAG" =~ ^v[0-9]+$ ]] || { echo "STOP invalid output version" >&2;exit 2; }
PLAN="$R/k2a_v2b_S0_muon0664_ROI_plan_$TAG"
OUT="$R/k2a_v2b_S0_muon0664_raw_$TAG"
for f in "$PY" "$PRE/export_sha256.txt" "$PHASE/phase.json" "$PHASE/domain.json" \
         "$SRC/ions.csv" "$SRC/complete.txt" "$SRC/vertices.f64" "$MOM" "$KERNEL/kernel.json";do
 [[ -f "$f" ]] || { echo "STOP missing original immutable input: $f" >&2;exit 2; }
done
# Original target is from the verified exactly 977 NONSEALED development muons.
"$PY" "$HERE/v2b_target_s0.py" check  --plan "$R/k2a_v2b_S0_target_plan_v1/target_plan.json"
# Real source is a sealed 268-million-vertex transport. Never recreate it.
(cd "$SRC" && sha256sum -c --status "$PRE/export_sha256.txt") || {
  echo "STOP original true-ion trajectories failed checksum" >&2;exit 2;
}

if [[ "$MODE" == plan ]];then
 [[ ! -e "$PLAN" ]] || { echo "STOP versioned plan already exists: $PLAN" >&2;exit 2; }
 "$PY" - "$PHASE/phase.json" "$PHASE/domain.json" <<'PY'
import json,sys
phase=json.load(open(sys.argv[1]))
domain=json.load(open(sys.argv[2]))
if not any(x["shift_U"]==x["shift_V"]==0 for x in phase["safe_11_strip_candidates"]):
 raise SystemExit("STOP original centered full 11+11 strip S0 phase not covered")
if domain["new_kernel_unsupported_wire_ions"]:
 raise SystemExit("STOP unsupported collecting wire in actual microscopic ion births")
print("PASS original unchanged 11+11 strip phase and cathode landing coverage")
print("NOTE true ions outside extended Green radius:",domain["new_kernel_outside_r_ions"])
print("NOTE no complete ion-by-ion Green-vs-S0 closure attempted")
PY
 "$PY" "$HERE/v2b_s0_recenter.py" plan \
   --phase "$PHASE/phase.json" --moments "$MOM" --kernel "$KERNEL" \
   --export "$SRC" --shift-u 0 --shift-v 0 --out "$PLAN"
 echo "NEXT: bash $0 check $TAG"
 exit 0
fi

[[ -f "$PLAN/plan.json" && -f "$PROV" && -f "$HOME/t_ladder_deps.env" ]] || {
 echo "STOP no plan or original immutable replay dependencies" >&2;exit 2;
}
source "$HOME/t_ladder_deps.env"
# The pinned source file may define shell variables without exporting them.
declare -p MWPC_NUMW_DIR MWPC_SPECTRAL_LUT >/dev/null 2>&1 || {
 echo "STOP original nonexported numerical weighting paths not set" >&2;exit 2;
}
[[ -n "$MWPC_NUMW_DIR" && -n "$MWPC_SPECTRAL_LUT" &&
   -f "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" &&
   -f "$MWPC_SPECTRAL_LUT" ]] || {
 echo "STOP no frozen numerical weighting LUT/replay source" >&2;exit 2;
}
"$PY" - "$PLAN/plan.json" "$SRC" "$MOM" "$KERNEL/kernel.json" \
   "$PROV" "$MWPC_SPECTRAL_LUT" "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" \
   "$PHASE/domain.json" <<'PY'
import hashlib,json,pathlib,shutil,sys
d=json.load(open(sys.argv[1]));src=pathlib.Path(sys.argv[2])
mom=pathlib.Path(sys.argv[3]);kernel=pathlib.Path(sys.argv[4])
prov=pathlib.Path(sys.argv[5]);lut=pathlib.Path(sys.argv[6])
replay=pathlib.Path(sys.argv[7]);domain=json.load(open(sys.argv[8]))
def sha(p):
 h=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(1<<22),b""):h.update(b)
 return h.hexdigest()
for path,key in ((src/"complete.txt","source_complete_sha256"),
                 (src/"ions.csv","source_ions_sha256"),
                 (src/"vertices.f64","source_vertices_sha256"),
                 (mom,"source_moments_sha256"),
                 (kernel,"source_kernel_meta_sha256")):
 if sha(path)!=d[key]:raise SystemExit("STOP original 0664 physics input changed: "+str(path))
if d["shift"]!={"U":0,"V":0}:
 raise SystemExit("STOP current raw S0 reference requires unchanged physical strip origin")
N=d["shared_roi_counts"]
if N["U"]!=N["V"] or not 7<=N["U"]<=11:
 raise SystemExit("STOP no valid common same-width K2A physical strip ROI")
if domain["new_kernel_unsupported_wire_ions"]:
 raise SystemExit("STOP not all collecting wires supported by 7-wire K2A")
pin=dict(line.split("=",1) for line in prov.read_text().splitlines() if "=" in line)
for p,key in ((lut,"lut_sha256"),(replay,"replay_sha256")):
 if sha(p)!=pin[key]:raise SystemExit("STOP frozen source hash mismatch "+key)
if shutil.disk_usage(src).free<2*1024**3:
 raise SystemExit("STOP insufficient disk headroom for 100us independent S0 waveform")
print("PASS all frozen physics/LUT/replay hashes; common physical channels:",N)
print("NOTE K2A vs original S0 includes ion-birth-time collapse; not isolated.")
print("NOTE individual ions outside extended Green radial grid:",
      domain["new_kernel_outside_r_ions"])
PY
"$PY" - "$MWPC_NUMW_DIR" <<'PY'
import sys,numpy,scipy
sys.path.insert(0,sys.argv[1])
import p3_replay_full_spectral_muon
print("PASS original numerical weighting Python runtime")
PY
if [[ "$MODE" == check ]];then
 [[ ! -e "$OUT" ]] || { echo "STOP output version already exists: $OUT" >&2;exit 2; }
 echo "PASS check only; no physical calculations or new output"
 exit 0
fi

if [[ "$MODE" == run ]];then
 [[ ! -e "$OUT" ]] || { echo "STOP output version exists; no overwrite: $OUT" >&2;exit 2; }
 mkdir "$OUT"
 cp "$PLAN/plan.json" "$OUT/physical_roi_plan.json"
 cp "$PHASE/domain.json" "$OUT/real_ion_domain.json"
 # Header ONLY for K2A; this is never a waveform source.
 "$PY" - "$PLAN/plan.json" "$OUT/physical_channel_header_ONLY.csv" <<'PY'
import json,pathlib,sys
x=json.load(open(sys.argv[1]));d=x["K2A_evaluated_roi_labels"]
if len(d["U"])!=len(d["V"]) or not 7<=len(d["U"])<=11:
 raise SystemExit("STOP K2A channels are not equal-width")
pathlib.Path(sys.argv[2]).write_text(
 "time_center_ns,"+",".join(d["U"]+d["V"])+"\n")
print("PASS exact physical K2A ROI header",len(d["U"]),len(d["V"]))
PY
 echo "COMPUTE K2A-v2b 7us only on verified D-supported physical strips"
 "$PY" "$SA/s_kernel.py" apply "$KERNEL" "$MOM" \
    "$OUT/physical_channel_header_ONLY.csv" "$OUT" \
    --model K2A --suffix "_0664_$TAG" --window-ns 7000 --repeat 1 \
    > "$OUT/k2a.log" 2>&1 || {
    tail -n 60 "$OUT/k2a.log" >&2;exit 2;
 }
 echo "COMPUTE ONE independent raw-timed 100us S0; original 188161 RKF ion paths reused"
 (cd "$MWPC_NUMW_DIR" && "$PY" p3_replay_full_spectral_muon.py \
    "$MWPC_SPECTRAL_LUT" "$SRC" "$OUT/S0_raw/replay" --half-strips 5) \
    > "$OUT/s0_raw.log" 2>&1 || {
    tail -n 70 "$OUT/s0_raw.log" >&2
    echo "STOP S0 replay failed; original 188161 physical ion paths unchanged" >&2
    exit 2;
 }
 echo "PASS frozen independent S0_raw replay; NEXT bash $0 report $TAG"
 exit 0
fi

# Report does not rerun any physics if the first report attempt fails.
[[ -f "$OUT/S0_raw/replay/waveforms.csv" &&
   -f "$OUT/K2Akern_0664_$TAG/replay/waveforms.csv" ]] || {
 echo "STOP no completed S0 raw and K2A waveforms at $OUT" >&2;exit 2;
}
REPORT="$OUT/ROI_comparison"
[[ ! -e "$REPORT" ]] || { echo "STOP previous report exists: $REPORT" >&2;exit 2; }
"$PY" "$HERE/v2b_s0_raw_roi_compare.py" \
 --plan "$PLAN/plan.json" --s0-raw "$OUT/S0_raw" \
 --k2a "$OUT/K2Akern_0664_$TAG" --domain "$PHASE/domain.json" \
 --out "$REPORT"
cat "$REPORT/comparison.md"
echo "This is K2A versus original full-ion time S0 on exact physical ROI; cloud-time error is INCLUDED."
