#!/usr/bin/env bash
# Reproduce the basic MWPC response study (RESPONSE_STUDY_RESULTS_20261223.md) into a NEW output root.
# Nothing existing is read for writing: every step refuses an existing output directory, and a failed step keeps its
# partial output as <out>.failed-<time>.
#
#   bash run_response_study.sh                 # studies 1-8 from the existing runs
#   PITCHSCAN=1 bash run_response_study.sh     # also regenerate the study-2 input (90,000 muons, new tag)
#
# Inputs: R/strip_incidence_v2 (native + controlled scan), R/strip_incidence_pitchscan_v1 (study 2), and the VMM3a
# curves from vmm_performance_c33.py analyze (branch dev/claude-vmm3a-performance-20261222) for study8cmp.
set -euo pipefail
cd "$(dirname "$0")"
R=${R:-$HOME/na6p/primary_lut_2100_runs}
OUT=${OUT:-$R/response_study_repro_$(date +%Y%m%d_%H%M)}
W=${WORKERS:-4}
PS_TAG=${PS_TAG:-pitchscan_v1}
test ! -e "$OUT" || { echo "refusing: $OUT exists"; exit 1; }
mkdir -p "$OUT"

python3 mwpc_response.py selftest

if [ "${PITCHSCAN:-0}" = 1 ]; then
  PS_TAG=pitchscan_repro_$(date +%Y%m%d_%H%M)
  python3 strip_pitch_scan.py prepare --root "$R" --tag "$PS_TAG" --per-point 2000
  python3 strip_incidence_scan.py heed --root "$R" --tag "$PS_TAG" --heed-bin "$R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1"
  python3 strip_incidence_scan.py moments --root "$R" --tag "$PS_TAG"
  python3 strip_incidence_scan.py waveforms --root "$R" --tag "$PS_TAG" --wave-bin "$R/pi_c33_build_v1/k2a_waveforms_central33"
fi

python3 mwpc_response.py extract --root "$R" --out "$OUT/extract" --workers "$W"
python3 mwpc_response.py extract --root "$R" --run-dir "strip_incidence_$PS_TAG" --samples scan --out "$OUT/extract_pitchscan" --workers "$W"

for s in study1 study3 study4 study6 study7; do
  python3 mwpc_response.py $s "$OUT/extract" --out "$OUT/$s"
done
python3 mwpc_response.py study2 "$OUT/extract_pitchscan" --out "$OUT/study2"
python3 mwpc_response.py study2sep "$OUT/study2/study2_pitch_scan.csv" --out "$OUT/study2sep" --tail-ratio 0.327
python3 mwpc_response.py study5 "$OUT/extract" --root "$R" --out "$OUT/study5" --workers "$W"
python3 mwpc_response.py timing "$OUT/extract" --root "$R" --out "$OUT/timing" --workers "$W"
python3 mwpc_response.py study8 "$OUT/extract" --out "$OUT/study8"

VP=$R/vmm3a_performance_v1
if [ -f "$VP/native35k/curves_qcut.csv" ] && [ -f "$VP/micro977/curves_qcut.csv" ]; then
  python3 mwpc_response.py study8cmp "$OUT/study8" --out "$OUT/study8cmp" \
    --vmm "micro977=$VP/micro977/curves_qcut.csv" "native35k=$VP/native35k/curves_qcut.csv"
else
  echo "study8cmp skipped: VMM3a curves not found under $VP"
fi
echo "done: $OUT"
