#!/usr/bin/env bash
# Two *real-archive* nonsealed 2100V wire-outlier S0 comparisons.
#
#   bash run_v2b_target_s0.sh plan        v1
#   bash run_v2b_target_s0.sh phase-audit v1 [prepare_tag]  (READ ONLY on preserved prior exporter)
#   bash run_v2b_target_s0.sh recenter-plan v1 [prepare_tag] (READ ONLY: phase + K2A axis)
#   bash run_v2b_target_s0.sh prepare     v1 [plan_tag]
#   bash run_v2b_target_s0.sh analyze v1 [prepare_tag]
#   bash run_v2b_target_s0.sh shape   v1 [analyze_tag]
#
# Read-only archived ROOT ion births, microscopic moments and frozen old/new
# kernels. No Heed/avalanche regeneration; exporter merely drifts saved
# physical ion starts through the frozen nine-wire 2100V local field.
# The ORIGINAL microscopic ion timing and per-cloud-aligned time reference
# are distinct branches. No files are overwritten, even for failed stages.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SA="$(cd "$HERE/../spatial-ablation" && pwd)"
TA="$(cd "$HERE/../timing-ablation" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
MIP="$R/mip_chain_20261201T175528Z/mip_events.csv"
EXTRACT="$R/extract_20261129T205739Z/events"
OLD="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
NEW="$R/k2a_v2b_green_kernel_v2/kernel"
GREEN="$R/k2a_v2b_green_kernel_v2/green"
MODE="plan"
TAG="v1"
BASE="v1"
if [[ "$#" -ge 1 ]];then MODE="$1";fi
if [[ "$#" -ge 2 ]];then TAG="$2";fi
if [[ "$#" -ge 3 ]];then BASE="$3";fi
[[ "$#" -le 3 ]] || { echo "Usage: $0 plan|phase-audit|recenter-plan|prepare|analyze|shape v1 [source_tag]" >&2;exit 2; }
[[ "$TAG" =~ ^v[0-9]+$ && "$BASE" =~ ^v[0-9]+$ ]] || { echo "STOP bad version tag" >&2;exit 2; }
[[ "$MODE" == plan || "$MODE" == phase-audit || "$MODE" == recenter-plan || "$MODE" == prepare || "$MODE" == analyze || "$MODE" == shape ]] || {
 echo "Usage: $0 plan|phase-audit|recenter-plan|prepare|analyze|shape v1 [source_tag]" >&2;exit 2;
}
PLAN="$R/k2a_v2b_S0_target_plan_$BASE"
PREP="$R/k2a_v2b_S0_target_prep_$BASE"
ANALYSIS="$R/k2a_v2b_S0_target_analysis_$BASE"
SELF="$HERE/v2b_target_s0.py"

if [[ "$MODE" == plan ]];then
 [[ -f "$MIP" && -f "$EXTRACT/batch.json" ]] || {
    echo "STOP missing unchanged 977 nonsealed microscopic source" >&2;exit 2;
 }
 "$V" "$SELF" plan --mip "$MIP" --extract "$EXTRACT" \
     --ids muon_0599,muon_0664 --out "$R/k2a_v2b_S0_target_plan_$TAG"
 echo "NEXT: bash $0 prepare $TAG"
 exit 0
fi

# Audit the already-preserved frozen ion trajectories without any replay,
# Garfield ion transport, or changes to archived T1 / S0 data. This is the
# correct recovery from the finite |eta| <= 12 mm LUT error on muon_0599.
if [[ "$MODE" == phase-audit ]]; then
 [[ -f "$PREP/source_target_plan.json" ]] || {
   echo "STOP prior incomplete S0 preparation not found: $PREP" >&2;exit 2;
 }
 "$V" "$SELF" check --plan "$PREP/source_target_plan.json"
 if [[ -f "$HOME/t_ladder_deps.env" ]];then
   source "$HOME/t_ladder_deps.env"
 fi
 [[ -n "${MWPC_SPECTRAL_LUT:-}" && -f "${MWPC_SPECTRAL_LUT:-}" ]] || {
   echo "STOP missing exact frozen MWPC_SPECTRAL_LUT (source t_ladder_deps.env)" >&2;exit 2;
 }
 DST="$R/k2a_v2b_S0_phase_audit_$TAG"
 [[ ! -e "$DST" ]] || {
    echo "STOP refusing to overwrite phase audit: $DST" >&2;exit 2;
 }
 FOUND=0
 for ID in muon_0599 muon_0664;do
   SRC="$PREP/$ID/frozen_export"
   if [[ -s "$SRC/complete.txt" && -s "$SRC/ions.csv" && -s "$SRC/vertices.f64" ]];then
     FOUND=$((FOUND+1))
   else
     echo "NOTE: $ID not yet independently exported; no phase audit for this target"
   fi
 done
 [[ "$FOUND" -gt 0 ]] || { echo "STOP no preserved real ion export was found" >&2;exit 2; }
 mkdir "$DST"
 for ID in muon_0599 muon_0664;do
   SRC="$PREP/$ID/frozen_export"
   if [[ -s "$SRC/complete.txt" && -s "$SRC/ions.csv" && -s "$SRC/vertices.f64" ]];then
     "$V" "$HERE/v2b_s0_phase_audit.py" --export "$SRC" \
         --lut "$MWPC_SPECTRAL_LUT" --out "$DST/$ID.json" --max-shift 4
     cat "$DST/$ID.md"
   fi
 done
 echo "PASS no-write-on-physics, phase audit complete; all previous failed replay/ion data preserved"
 exit 0
fi

# Use the already completed 96,000 true-ion trajectories and full-ion phase audit.
# Plan verifies exact physical strip translation and original K2A D support,
# without any microscopic transport, weighting queries, or changed input.
if [[ "$MODE" == recenter-plan ]];then
 DST="$R/k2a_v2b_S0_recenter_plan_$TAG"
 [[ ! -e "$DST" ]] || {
   echo "STOP nonoverwriting recenter plan already exists: $DST" >&2;exit 2
 }
 [[ -f "$R/k2a_v2b_S0_phase_audit_$BASE/muon_0599.json" ]] || {
   echo "STOP missing physical phase audit; first run phase-audit" >&2;exit 2
 }
 [[ -s "$PREP/muon_0599/frozen_export/vertices.f64" &&
    -f "$EXTRACT/muon_0599.moments.csv" &&
    -f "$NEW/kernel.json" ]] || {
   echo "STOP original S0 ion data or new K2A kernel not found" >&2;exit 2
 }
 "$V" "$HERE/v2b_s0_recenter.py" plan \
   --phase "$R/k2a_v2b_S0_phase_audit_$BASE/muon_0599.json" \
   --export "$PREP/muon_0599/frozen_export" \
   --moments "$EXTRACT/muon_0599.moments.csv" \
   --kernel "$NEW" --shift-u -2 --shift-v 0 --out "$DST"
 cat "$DST/plan.md"
 exit 0
fi

if [[ "$MODE" == prepare ]];then
 [[ -f "$PLAN/target_plan.json" ]] || {
   echo "STOP missing immutable target PLAN: $PLAN" >&2;exit 2;
 }
 [[ ! -e "$R/k2a_v2b_S0_target_prep_$TAG" ]] || {
   echo "STOP refusing overwrite of preparation: $R/k2a_v2b_S0_target_prep_$TAG" >&2;exit 2;
 }
 "$V" "$SELF" check --plan "$PLAN/target_plan.json"

 # Existing setup from the prior S-/T-ladder development; no new toolkit.
 if [[ -f "$HOME/t_ladder_deps.env" ]];then
   source "$HOME/t_ladder_deps.env"
 fi
 if ! command -v root-config >/dev/null 2>&1;then
   ROOT_ENV="$HOME/na6p/install/root/bin/thisroot.sh"
   [[ -f "$ROOT_ENV" ]] || { echo "STOP frozen ROOT runtime missing" >&2;exit 2; }
   source "$ROOT_ENV"
 fi
 if [[ -n "$(printenv MWPC_GARFIELD_LIB_DIR || true)" ]];then
   LIB="$(printenv MWPC_GARFIELD_LIB_DIR)"
   [[ -f "$LIB/libHeed.so" ]] || {
     echo "STOP incompatible MWPC_GARFIELD_LIB_DIR: $LIB" >&2;exit 2;
   }
   export LD_LIBRARY_PATH="$LIB:$(printenv LD_LIBRARY_PATH || true)"
 fi
 for x in MWPC_EXPORT_BIN MWPC_ION_MOBILITY MWPC_SPECTRAL_LUT MWPC_NUMW_DIR;do
   value="${!x:-}"
   [[ -n "$value" ]] || { echo "STOP unset prior frozen dependency $x" >&2;exit 2; }
   [[ -e "$value" ]] || { echo "STOP missing frozen dependency $x" >&2;exit 2; }
 done
 [[ -f "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" ]] || {
   echo "STOP frozen replay module missing" >&2;exit 2;
 }
 for x in "$MWPC_EXPORT_BIN" "$MWPC_ION_MOBILITY" "$MWPC_SPECTRAL_LUT";do
   [[ -f "$x" ]] || { echo "STOP missing exact frozen input $x" >&2;exit 2; }
 done
 MISSING="$(ldd "$MWPC_EXPORT_BIN" 2>&1 | grep 'not found' || true)"
 [[ -z "$MISSING" ]] || { echo "STOP missing exporter runtime libraries: $MISSING" >&2;exit 2; }
 USAGE="$("$MWPC_EXPORT_BIN" 2>&1 || true)"
 [[ "$USAGE" == *"usage: PROGRAM frozen.root MOBILITY NEW_DIR"* ]] || {
  echo "STOP wrong frozen original ROOT ion-path exporter" >&2;exit 2;
 }
 "$V" - "$MWPC_NUMW_DIR" <<'PY'
import sys
import numpy,scipy
sys.path.insert(0,sys.argv[1])
import p3_replay_full_spectral_muon
print("PASS frozen ROOT+Garfield runtime and Python spectral weighting imports")
PY
 # Strong physics provenance: both targeted S0 sources MUST use the exact
 # already-validated November 2026 development exporter, mobility and
 # numerical weighting replay. A tool with the correct CLI is insufficient.
 EXISTING_PROV="$(dirname "$OLD")/provenance_prepare_0000.txt"
 [[ -f "$EXISTING_PROV" ]] || {
   echo "STOP frozen November 2026 S0 exporter/mobility/LUT hashes unavailable: $EXISTING_PROV" >&2
   exit 2
 }
 "$V" - "$EXISTING_PROV" "$MWPC_EXPORT_BIN" "$MWPC_ION_MOBILITY" \
        "$MWPC_SPECTRAL_LUT" "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" <<'PY'
import hashlib,pathlib,sys
prov=pathlib.Path(sys.argv[1])
old=dict(line.split("=",1) for line in prov.read_text().splitlines() if "=" in line)
for key,name in zip(("export_bin_sha256","mobility_sha256","lut_sha256","replay_sha256"),
                    sys.argv[2:]):
    if key not in old:raise SystemExit("STOP missing frozen source provenance "+key)
    h=hashlib.sha256()
    with open(name,"rb") as f:
        for b in iter(lambda:f.read(1<<22),b""):h.update(b)
    if h.hexdigest()!=old[key]:
        raise SystemExit("STOP independent S0 reference input differs from validated source: "+key)
print("PASS EXACT exporter/mobility/spectral-LUT/replay hashes from frozen five-muon S0")
PY

 PREP="$R/k2a_v2b_S0_target_prep_$TAG"
 mkdir "$PREP"
 cp "$PLAN/target_plan.json" "$PREP/source_target_plan.json"
 {
    sha256sum "$MWPC_EXPORT_BIN" "$MWPC_ION_MOBILITY" "$MWPC_SPECTRAL_LUT"
    sha256sum "$OLD/kernel.json" "$NEW/kernel.json"
 } > "$PREP/source_sha256.txt"
 for ID in muon_0599 muon_0664;do
   ARCHIVE="$("$V" - "$PREP/source_target_plan.json" "$ID" <<'PY'
import json,sys
p=json.load(open(sys.argv[1]))
print(next(x["archive"] for x in p["samples"] if x["id"]==sys.argv[2]))
PY
)"
   echo "=== INDEPENDENT REAL ARCHIVED ION S0 SOURCE: $ID ==="
   [[ -f "$ARCHIVE" ]] || { echo "STOP missing archived ROOT $ARCHIVE" >&2;exit 2; }
   (cd "$(dirname "$ARCHIVE")" && sha256sum -c SHA256SUMS >/dev/null) || {
     echo "STOP archive checksum failed for $ID" >&2;exit 2;
   }
   DEST="$PREP/$ID"
   mkdir "$DEST"
   echo "Frozen 2100V RKF transport of existing individual ion births"
   "$MWPC_EXPORT_BIN" "$ARCHIVE" "$MWPC_ION_MOBILITY" "$DEST/frozen_export" \
     > "$DEST/export.log" 2>&1 || {
       tail -n 50 "$DEST/export.log" >&2; exit 2;
     }
   grep -q '^PASS archive census' "$DEST/export.log" || {
     echo "STOP frozen exporter did not PASS $ID" >&2;exit 2;
   }

   echo "S0_raw: preserve REAL individual microscopic ion birth times"
   (cd "$MWPC_NUMW_DIR" && "$V" p3_replay_full_spectral_muon.py \
     "$MWPC_SPECTRAL_LUT" "$DEST/frozen_export" "$DEST/S0_raw/replay" \
     --half-strips 5) > "$DEST/S0_raw.log" 2>&1 || {
       tail -n 50 "$DEST/S0_raw.log" >&2;exit 2;
     }
   "$V" "$TA/t_prompt_electron_term.py" "$MWPC_SPECTRAL_LUT" \
     "$DEST/frozen_export" "$DEST/S0_raw/prompt" \
     --replay-dir "$MWPC_NUMW_DIR" --half-strips 5 \
     > "$DEST/S0_raw_prompt.log" 2>&1 || {
      tail -n 50 "$DEST/S0_raw_prompt.log" >&2;exit 2;
     }

   echo "S0_cloud: preserve paths, collapse timing per (primary, collecting wire)"
   "$V" "$HERE/v2b_cloud_time_reference.py" \
     --frozen-export "$DEST/frozen_export" \
     --moments "$EXTRACT/$ID.moments.csv" \
     --out "$DEST/S0_cloud/export" > "$DEST/cloud_time.log" 2>&1 || {
       tail -n 60 "$DEST/cloud_time.log" >&2;exit 2;
     }
   (cd "$MWPC_NUMW_DIR" && "$V" p3_replay_full_spectral_muon.py \
     "$MWPC_SPECTRAL_LUT" "$DEST/S0_cloud/export" \
     "$DEST/S0_cloud/replay" --half-strips 5) \
     > "$DEST/S0_cloud.log" 2>&1 || {
       tail -n 50 "$DEST/S0_cloud.log" >&2;exit 2;
     }
   "$V" "$TA/t_prompt_electron_term.py" "$MWPC_SPECTRAL_LUT" \
     "$DEST/S0_cloud/export" "$DEST/S0_cloud/prompt" \
     --replay-dir "$MWPC_NUMW_DIR" --half-strips 5 \
     > "$DEST/S0_cloud_prompt.log" 2>&1 || {
       tail -n 50 "$DEST/S0_cloud_prompt.log" >&2;exit 2;
     }
   "$V" "$SA/s_kernel.py" moments "$DEST/S0_cloud/export" \
      "$DEST/S0_cloud_moments.csv" > "$DEST/moments.log" 2>&1 || {
       tail -n 40 "$DEST/moments.log" >&2;exit 2;
     }
   "$V" "$HERE/v2b_target_moment_gate.py" \
      --original "$EXTRACT/$ID.moments.csv" \
      --independent-s0 "$DEST/S0_cloud_moments.csv" \
      --out "$DEST/cloud_moment_identity.json" || {
       echo "STOP frozen S0 cloud moments do not match original K2A inputs $ID" >&2;exit 2;
     }
   echo "PASS independent S0_raw and S0_cloud replay for $ID"
 done
 echo "PASS both real archived nonsealed S0 references prepared; NEXT: bash $0 analyze $TAG"
 exit 0
fi

if [[ "$MODE" == analyze ]];then
 [[ -d "$PREP" && -f "$PREP/source_target_plan.json" ]] || {
    echo "STOP missing prepared original independent S0 references: $PREP" >&2;exit 2;
 }
 [[ -f "$OLD/kernel.json" && -f "$NEW/kernel.json" &&
    -f "$GREEN/axes.json" ]] || {
   echo "STOP missing frozen seven-wire Green/kernel or original kernel" >&2;exit 2;
 }
 OUT="$R/k2a_v2b_S0_target_analysis_$TAG"
 [[ ! -e "$OUT" ]] || { echo "STOP refusing analysis output overwrite: $OUT" >&2;exit 2; }
 "$V" "$SELF" check --plan "$PREP/source_target_plan.json"
 for ID in muon_0599 muon_0664;do
   for file in "$PREP/$ID/S0_raw/replay/waveforms.csv" \
       "$PREP/$ID/S0_cloud/replay/waveforms.csv" \
       "$PREP/$ID/S0_cloud_moments.csv" \
       "$PREP/$ID/cloud_moment_identity.json";do
     [[ -f "$file" ]] || { echo "STOP incomplete independent S0: $file" >&2;exit 2; }
   done
 done
 mkdir "$OUT"
 cp "$PREP/source_target_plan.json" "$OUT/source_target_plan.json"
 for ID in muon_0599 muon_0664;do
   DEST="$OUT/$ID"
   mkdir "$DEST"
   # This is a link to our NEW preparation, NOT the original ROOT archive.
   ln -s "$PREP/$ID/S0_cloud" "$DEST/S0"
   echo "=== PHYSICAL NEW-DOMAIN $ID: full-ion bounds and S0/K2A ==="
   "$V" "$SELF" audit --export "$PREP/$ID/S0_cloud/export" \
     --old "$OLD" --new "$NEW" --out "$DEST/domain.json" \
     > "$DEST/domain.log" 2>&1 || {
       tail -n 60 "$DEST/domain.log" >&2;exit 2;
     }
   "$V" "$SA/s_kernel.py" apply "$NEW" "$EXTRACT/$ID.moments.csv" \
      "$PREP/$ID/S0_cloud/replay/waveforms.csv" "$DEST" \
      --model K2A --suffix "_target_$TAG" --window-ns 7000 --repeat 1 \
      > "$DEST/K2A.log" 2>&1 || {
        tail -n 60 "$DEST/K2A.log" >&2;exit 2;
      }
   COVERED="$("$V" - "$DEST/domain.json" <<'PY'
import json,sys
print("yes" if json.load(open(sys.argv[1]))["new_kernel_G_full_ion_domain_covered"] else "no")
PY
)"
   if [[ "$COVERED" == yes ]];then
     echo "Full individual-ion Green grid COVERS $ID; test true-ion G closure"
     "$V" "$SA/s_synthesize.py" "$GREEN" \
       "$PREP/$ID/S0_cloud/export" \
       "$PREP/$ID/S0_cloud/replay/waveforms.csv" "$DEST" \
       --variants G --suffix "_target_$TAG" --window-ns 7000 \
       > "$DEST/G.log" 2>&1 || {
         tail -n 60 "$DEST/G.log" >&2;exit 2;
       }
   else
     echo "PHYSICS GAP: $ID individual ion radius/wire outside 7-wire G; no G interpolation/extrapolation."
   fi
 done
 "$V" "$SELF" report \
    --plan "$PREP/source_target_plan.json" --prepared "$PREP" \
    --analysis "$OUT" --tag "$TAG" --out "$OUT/report"
 cat "$OUT/report/results.md"
 echo "RESULTS from real archived ion births. No experimental VMM threshold/gain calibration."
 exit 0
fi

# PROVISIONAL shaping sensitivity only: NOT the measured VMM3a impulse response.
[[ "$MODE" == shape ]] || { echo "STOP impossible mode" >&2; exit 2; }
[[ -d "$ANALYSIS" ]] || { echo "STOP no physical S0 analysis $ANALYSIS" >&2;exit 2; }
[[ -f "$ANALYSIS/report/results.json" ]] || { echo "STOP first inspect ion-only S0 comparison" >&2;exit 2; }
for ID in muon_0599 muon_0664;do
  [[ -f "$ANALYSIS/$ID/S0/replay/waveforms.csv" &&
     -f "$ANALYSIS/$ID/K2Akern_target_$BASE/replay/waveforms.csv" ]] || {
       echo "STOP missing S0/model waveform $ID" >&2;exit 2;
     }
done
SHP="$R/k2a_v2b_S0_target_shaping_$TAG"
[[ ! -e "$SHP" ]] || { echo "STOP no overwrite $SHP" >&2;exit 2; }
"$V" "$TA/t_shaped_compare.py" "$ANALYSIS" \
  --variants "S0,K2Akern_target_$BASE" --tp 100,200 \
  --window-ns 6000 --dt 1 --no-prompt --out "$SHP"
cat "$SHP/t_ladder_summary.txt"
echo "PROVISIONAL CR-RC^3 only; threshold fractions from S0 lead, NOT VMM3a calibrated discriminator"
