#!/usr/bin/env bash
# Follow-up to Sasha's questions (27 December 2026).  New directories only; frozen LUT2, kernel and earlier runs are only read.
#   bash run_sasha_followup.sh quick    minutes: spread of one avalanche around its wire, and up/down charge per wire
#   bash run_sasha_followup.sh grid     long: 208 settings x 1,000 muons (16 entry points x 13 angles, 10 GeV/c)
set -euo pipefail
cd "$(dirname "$0")"
R=${R:-$HOME/na6p/primary_lut_2100_runs}
TAG=${TAG:-chargegun_dense_p10_v1}
N=${PER_POINT:-1000}
OUT=$R/sasha_followup_v1
HEED=$R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1
WAVE=$R/pi_c33_build_v1/k2a_waveforms_central33
MAIN=$R/pi_charge_scan_table_chargegun_p10_v1/crossings.csv
FINE=$R/strip_incidence_chargegun_fine_p10_v1/scan
step() { echo "[$(date +%H:%M:%S)] $*"; }
python3 sasha_followup.py selftest > /dev/null && echo "self-test passed"
case "${1:-}" in
quick)
  test -f "$MAIN" || { echo "missing $MAIN"; exit 1; }
  test ! -e "$OUT" || { echo "exists already, nothing done: $OUT"; exit 1; }
  step "1/2 azimuthal spread in the drift table"; python3 sasha_followup.py azimuth --root "$R" --out "$OUT/azimuth"
  step "2/2 upper and lower charge per wire";     python3 sasha_followup.py wires --root "$R" --tag chargegun_p10_v1 --table "$MAIN" --out "$OUT/per_wire.csv"
  step "done: $OUT" ;;
grid)
  for f in "$HEED" "$WAVE"; do test -x "$f" || { echo "missing $f"; exit 1; }; done
  for d in "$R/strip_incidence_$TAG" "$R/pi_charge_scan_table_$TAG"; do test ! -e "$d" || { echo "exists already, nothing done: $d"; exit 1; }; done
  FREE=$(df -Pm "$R" | awk 'NR==2{print $4}')
  if test -d "$FINE"; then
    USED=$(du -sm "$FINE" | cut -f1); NEED=$(( USED * 208 * N / 108000 * 12 / 10 ))
    T=$(( $(stat -c %Y "$FINE/waveforms.log") - $(stat -c %Y "$FINE/heed_jobs.csv") ))
    echo "the 108,000-muon run took $((T/60)) min and $USED MB; expected now: about $(( T * 208 * N / 108000 / 60 )) min and $NEED MB; free: $FREE MB"
  else NEED=60000; fi
  test "$FREE" -ge "$NEED" || { echo "not enough free space: $FREE MB, wanted $NEED MB"; exit 1; }
  step "1/5 prepare";   python3 sasha_followup.py prepare --root "$R" --tag "$TAG" --per-point "$N"
  step "2/5 Heed";      python3 strip_incidence_scan.py heed      --root "$R" --tag "$TAG" --heed-bin "$HEED"
  step "3/5 moments";   python3 strip_incidence_scan.py moments   --root "$R" --tag "$TAG"
  step "4/5 waveforms"; python3 strip_incidence_scan.py waveforms --root "$R" --tag "$TAG" --wave-bin "$WAVE"
  step "5/5 table";     python3 pi_charge_scan.py table --root "$R" --tag "$TAG" --samples scan --workers "${WORKERS:-4}" --out "$R/pi_charge_scan_table_$TAG"
  step "done: $R/pi_charge_scan_table_$TAG" ;;
*) echo "usage: bash run_sasha_followup.sh quick|grid"; exit 1 ;;
esac
