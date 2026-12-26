#!/usr/bin/env bash
# PI charge scan with a particle gun (charge_scan_gun.py): 12 fixed points x 2,000 muons at 10 and at 4 GeV/c,
# through the unchanged stages of strip_incidence_scan.py, then the crossing tables and the analysis.
# Every step writes new directories only and refuses to overwrite; frozen LUT2 / central33 K2A are not touched.
#
#   bash run_charge_scan_gun.sh                    # both momenta
#   MOMENTA="10" bash run_charge_scan_gun.sh       # one momentum only
set -euo pipefail
cd "$(dirname "$0")"
R=${R:-$HOME/na6p/primary_lut_2100_runs}
W=${WORKERS:-4}
N=${PER_POINT:-2000}
MOMENTA=${MOMENTA:-"10 4"}
HEED=$R/mixed_heed_build_v1/mwpc_heed_native_reference_trace_v1
WAVE=$R/pi_c33_build_v1/k2a_waveforms_central33
test -x "$HEED" || { echo "missing Heed executable $HEED"; exit 1; }
test -x "$WAVE" || { echo "missing waveform executable $WAVE"; exit 1; }

python3 charge_scan_gun.py selftest
TABLES=()
for P in $MOMENTA; do
  TAG=chargegun_p${P}_v1
  python3 charge_scan_gun.py prepare --root "$R" --tag "$TAG" --momentum "$P" --per-point "$N"
  python3 strip_incidence_scan.py heed      --root "$R" --tag "$TAG" --heed-bin "$HEED"
  python3 strip_incidence_scan.py moments   --root "$R" --tag "$TAG"
  python3 strip_incidence_scan.py waveforms --root "$R" --tag "$TAG" --wave-bin "$WAVE"
  python3 pi_charge_scan.py table --root "$R" --tag "$TAG" --samples scan --workers "$W" --out "$R/pi_charge_scan_table_${TAG}"
  python3 pi_charge_scan.py analyse "$R/pi_charge_scan_table_${TAG}/crossings.csv" --out "$R/pi_charge_scan_figs_${TAG}"
  TABLES+=("$R/pi_charge_scan_table_${TAG}/crossings.csv=$P")
done
python3 charge_scan_gun.py analyse "${TABLES[@]}" --out "$R/charge_scan_gun_figs_v1"
echo "done: $R/charge_scan_gun_figs_v1"
