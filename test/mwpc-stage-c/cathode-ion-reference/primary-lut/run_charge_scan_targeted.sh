#!/usr/bin/env bash
# Targeted particle-gun scans (30 points, 66,000 muons, 10 GeV/c), the zero-delay test and the lost-crossing audit.
# New directories only; the frozen LUT2, kernel and all earlier runs are only read.   bash run_charge_scan_targeted.sh
set -euo pipefail
cd "$(dirname "$0")"
R=${R:-$HOME/na6p/primary_lut_2100_runs}
TAG=${TAG:-chargegun_targeted_p10_v1}
OUT=$R/charge_scan_targeted_results_v1
ZD=$R/zero_delay_test_v1
MAIN=$R/pi_charge_scan_table_chargegun_p10_v1/crossings.csv
FINE=$R/pi_charge_scan_table_chargegun_fine_p10_v1/crossings.csv
HEED=$R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1
WAVE=$R/pi_c33_build_v1/k2a_waveforms_central33
KID=44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97
step() { echo "[$(date +%H:%M:%S)] $*"; }
for f in "$HEED" "$WAVE"; do test -x "$f" || { echo "missing $f"; exit 1; }; done
for f in "$MAIN" "$FINE"; do test -f "$f" || { echo "missing $f"; exit 1; }; done
for d in "$OUT" "$ZD" "$R/strip_incidence_$TAG" "$R/pi_charge_scan_table_$TAG"; do
  test ! -e "$d" || { echo "exists already, nothing done: $d"; exit 1; }; done
FREE=$(df -Pk "$R" | awk 'NR==2{print int($4/1048576)}')
test "$FREE" -ge 15 || { echo "only $FREE GB free, 15 GB wanted"; exit 1; }
step "self-tests ($FREE GB free)"
python3 charge_scan_targeted.py selftest
python3 lut_side_switch_map.py selftest
mkdir "$OUT"
step "1/5 blind LUT prediction, written before the run"
python3 charge_scan_targeted.py predict --root "$R" --out "$OUT/lut_prediction.csv"
step "2/5 zero-delay test on the existing perpendicular muons"
python3 charge_scan_targeted.py zd-prepare --root "$R" --out "$ZD"
"$WAVE" --kernel "$R/k2a_central33_v2/kernel" --kernel-id "$KID" --manifest "$ZD/k2a_jobs.csv" --out "$ZD/run" > "$ZD/waveforms.log" 2>&1
python3 charge_scan_targeted.py zd-analyse --root "$R" --zd "$ZD" --out "$OUT/zero_delay"
step "3/5 targeted run"
python3 charge_scan_targeted.py prepare --root "$R" --tag "$TAG"
step "    Heed";      python3 strip_incidence_scan.py heed      --root "$R" --tag "$TAG" --heed-bin "$HEED"
step "    moments";   python3 strip_incidence_scan.py moments   --root "$R" --tag "$TAG"
step "    waveforms"; python3 strip_incidence_scan.py waveforms --root "$R" --tag "$TAG" --wave-bin "$WAVE"
step "    table";     python3 pi_charge_scan.py table --root "$R" --tag "$TAG" --samples scan --workers "${WORKERS:-4}" --out "$R/pi_charge_scan_table_$TAG"
step "4/5 figures"
python3 charge_scan_targeted.py analyse --new "$R/pi_charge_scan_table_$TAG/crossings.csv" --main "$MAIN" --fine "$FINE" \
  --prediction "$OUT/lut_prediction.csv" --out "$OUT/figures"
step "5/5 lost-crossing audit"
python3 charge_scan_targeted.py audit --root "$R" --out "$OUT/lost_crossings.csv" \
  --tags chargegun_p10_v1 chargegun_p4_v1 chargegun_fine_p10_v1 "$TAG"
step "done: $OUT"
