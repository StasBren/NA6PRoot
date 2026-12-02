#!/usr/bin/env bash
# Publication-style NA60+ ROOT histograms from an EXISTING matched PI CSV.
# Never runs Geant4, Heed, Garfield++, K2A or any sealed-event processing.
#
# bash test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_pi_landau_atlas_root.sh check
# bash test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_pi_landau_atlas_root.sh run
# Optional args: mode [new_output_dir] [existing_numeric_input_dir]
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../../../.." && pwd)"
MODE=check
if [[ $# -gt 0 ]]; then MODE="$1"; fi
RUNS="$HOME/na6p/primary_lut_2100_runs"
INPUT="$RUNS/pi_landau_numeric_v1"
OUTPUT="$RUNS/pi_landau_root_v1"
if [[ $# -gt 1 ]]; then OUTPUT="$2"; fi
if [[ $# -gt 2 ]]; then INPUT="$3"; fi
MATCHED="$INPUT/matched_events.csv"
SUMMARY="$INPUT/summary.json"
GEANT="$REPO/test/mwpc-stage-c/p3_wiretruth_1000_selection.csv"
MACRO="$HERE/pi_landau_atlas_root.C"

if [[ "$MODE" != check && "$MODE" != run ]]; then
  echo "Usage: bash $0 check|run [new_output_dir] [numeric_input_dir]" >&2
  exit 2
fi
for f in "$MATCHED" "$SUMMARY" "$GEANT" "$MACRO"; do
  if [[ ! -f "$f" ]]; then echo "ERROR: missing existing input: $f" >&2; exit 1; fi
done
# Use the existing NA60+ WSL ROOT installation if the current shell has not activated it.
# This changes only this script's process environment, not the system Python or physics inputs.
if ! command -v root >/dev/null 2>&1; then
  ROOT_SETUP="$HOME/na6p/install/root/bin/thisroot.sh"
  if [[ -f "$ROOT_SETUP" ]]; then
    # shellcheck source=/dev/null
    source "$ROOT_SETUP"
  fi
fi
command -v root >/dev/null 2>&1 || {
  echo "ERROR: ROOT executable is not available. Expected WSL setup: $HOME/na6p/install/root/bin/thisroot.sh" >&2
  exit 1
}
command -v root-config >/dev/null 2>&1 || {
  echo "ERROR: ROOT was located but root-config is missing from PATH" >&2
  exit 1
}

# ROOT plotting consumes only the already-checked numerical join, not archives.
python3 - "$SUMMARY" "$MATCHED" <<'PY'
import csv, json, sys
from pathlib import Path
j=json.loads(Path(sys.argv[1]).read_text())
with open(sys.argv[2], newline="") as f:
    rows=list(csv.DictReader(f))
assert j["archive"]["n_matched"]==len(rows), "Summary/CSV event counts differ"
n=sum(str(r["k2a_usable"]).lower()=="true" for r in rows)
assert j["archive"]["n_k2a_usable"]==n, "Summary/CSV accepted counts differ"
assert n>0 and len(rows)<=1000
print(f"READ-ONLY INPUT CHECK PASS: matched={len(rows)}, K2A usable={n}")
PY

echo "INPUT:  $INPUT"
echo "GEANT4: $GEANT"
echo "OUTPUT: $OUTPUT"
if [[ "$MODE" == check ]]; then
  echo "CHECK ONLY: no output created"
  exit 0
fi
if [[ -e "$OUTPUT" ]]; then
  echo "ERROR: output already exists, refusing overwrite: $OUTPUT" >&2
  exit 1
fi
mkdir -p "$OUTPUT"
# ROOT interpreter (not ACLiC) avoids compiling generated libraries into source.
root -l -b -q "$MACRO(\"$MATCHED\",\"$GEANT\",\"$OUTPUT\")" \
  >"$OUTPUT/root_plot.log" 2>&1 || {
    cat "$OUTPUT/root_plot.log"
    echo "ERROR: ROOT plot generation failed; inspect $OUTPUT/root_plot.log" >&2
    exit 1
  }
for file in histograms.root 01_geant4_energy.png 02_heed_electrons.png \
  03_garfield_ions.png 04_k2a_induced_500ns.png \
  05_mean_normalized_shapes.png 06_geant4_selection_bias.png \
  07_U_V_induced_500ns.png 08_effective_ion_gain_per_muon.png \
  09_UV_ion_fraction_100_to_1000ns.png \
  10_geant4_vs_k2a_100ns_mean_normalized.png; do
  if [[ ! -s "$OUTPUT/$file" ]]; then
    cat "$OUTPUT/root_plot.log"
    echo "ERROR: missing nonempty ROOT output: $OUTPUT/$file" >&2
    exit 1
  fi
done
echo "PASS ATLAS-style ROOT plots at: $OUTPUT"
echo "Underlying histograms: $OUTPUT/histograms.root"
echo "Open Windows Explorer:"
printf '  explorer.exe "$(wslpath -w "%s")"\n' "$OUTPUT"
