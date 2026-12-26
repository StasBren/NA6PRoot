#!/usr/bin/env bash
# Fine particle-gun scan (charge_scan_gun.py --design fine): d_in = 0 ... 1.375 mm in 0.125 mm steps x theta_u = -30, -20,
# -10, -5, 0, +5, +10, +20, +30 deg at theta_w = 0, 1,000 muons per point (108,000 crossings) at 10 GeV/c, through the
# unchanged stages of strip_incidence_scan.py; then the crossing table, the read-only LUT2 side-switching map with its
# prediction, and the fine-scan analysis.  New directories only; frozen LUT2 / central33 K2A are not touched.
#
#   bash run_charge_scan_fine.sh
set -euo pipefail
cd "$(dirname "$0")"
R=${R:-$HOME/na6p/primary_lut_2100_runs}
W=${WORKERS:-4}
N=${PER_POINT:-1000}
TAG=${TAG:-chargegun_fine_p10_v1}
HEED=$R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1
WAVE=$R/pi_c33_build_v1/k2a_waveforms_central33
test -x "$HEED" || { echo "missing Heed executable $HEED"; exit 1; }
test -x "$WAVE" || { echo "missing waveform executable $WAVE"; exit 1; }

python3 charge_scan_gun.py selftest
python3 lut_side_switch_map.py selftest
# 1) LUT2 side-switching map (read-only, a minute or so), with the first gun run overlaid
python3 lut_side_switch_map.py --lut "$R/lut_20261130T190842Z" \
  --gun "$R/pi_charge_scan_table_chargegun_p10_v1/crossings.csv" --out "$R/lut_side_switch_map_v1"
# 2) the fine gun run
python3 charge_scan_gun.py prepare --design fine --root "$R" --tag "$TAG" --momentum 10 --per-point "$N"
python3 strip_incidence_scan.py heed      --root "$R" --tag "$TAG" --heed-bin "$HEED"
python3 strip_incidence_scan.py moments   --root "$R" --tag "$TAG"
python3 strip_incidence_scan.py waveforms --root "$R" --tag "$TAG" --wave-bin "$WAVE"
python3 pi_charge_scan.py table --root "$R" --tag "$TAG" --samples scan --workers "$W" --out "$R/pi_charge_scan_table_${TAG}"
# 3) analysis of the fine run, with the LUT prediction drawn on the A_aval panels
python3 pi_charge_scan_xscan.py "$R/pi_charge_scan_table_${TAG}/crossings.csv" \
  --prediction "$R/lut_side_switch_map_v1/prediction.csv" --out "$R/pi_charge_scan_xscan_${TAG}"
python3 lut_side_switch_map.py --lut "$R/lut_20261130T190842Z" \
  --gun "$R/pi_charge_scan_table_chargegun_p10_v1/crossings.csv" "$R/pi_charge_scan_table_${TAG}/crossings.csv" \
  --out "$R/lut_side_switch_map_v1_with_fine"
echo "done: $R/lut_side_switch_map_v1  $R/pi_charge_scan_xscan_${TAG}  $R/lut_side_switch_map_v1_with_fine"
