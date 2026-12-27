#!/usr/bin/env bash
# Phases III-IV on WSL: rebuild the 144 pilot trials with full ion census and photon ancestry, compare them with the
# archived pilot, draw the four broad events. Writes only to a new directory. About 10 CPU-minutes and 60 MB.
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ARCHIVE="${1:-$HOME/na6p/analysis/photon_pilot_gn65afh1}"
source "$HOME/na6p/env.sh"
export GARFIELD_INSTALL="${GARFIELD_INSTALL:-$HOME/na6p/install/garfieldpp}"
PY="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"; "$PY" -c "import numpy, matplotlib" 2>/dev/null || PY=python3
"$PY" -c "import numpy, matplotlib" || { echo "numpy/matplotlib not found"; exit 1; }
[ -f "$ARCHIVE/photons.csv" ] || { echo "archived pilot not found: $ARCHIVE"; exit 1; }
OUT="$HOME/na6p/analysis/photon_ancestry_$(date -u +%Y%m%dT%H%M%SZ)"; mkdir "$OUT" "$OUT/run"
{ git -C "$HERE" rev-parse HEAD; git -C "$HOME/na6p/src/garfieldpp" rev-parse HEAD; git -C "$HOME/na6p/src/garfieldpp" status --short | head; root-config --version; } > "$OUT/versions.txt" 2>&1 || true
trap '[ $? -eq 0 ] || { echo "FAILED, last lines of $OUT/build.log:"; tail -15 "$OUT/build.log"; }' EXIT
cmake -S "$HERE" -B "$OUT/build" -DCMAKE_BUILD_TYPE=Release -DGarfield_DIR="$GARFIELD_INSTALL/lib/cmake/Garfield" > "$OUT/build.log" 2>&1
cmake --build "$OUT/build" -j2 >> "$OUT/build.log" 2>&1
cd "$OUT"; ./build/gas_tables > gas_tables.txt 2>&1
pids=(); for m in reference cascade photons; do ./build/photon_ancestry $m pilot 8 run/pilot_$m > run/$m.log 2>&1 & pids+=($!); done
for p in "${pids[@]}"; do wait "$p" || echo "WARNING: a model run ended with an error, see run/*.log"; done
"$PY" "$HERE/check_against_pilot.py" "$ARCHIVE" run | tee check.txt || true
i=0; for s in 54179:33 57206:36 61242:40 67296:46 53170:32; do f=${s#*:}; ./build/photon_ancestry photons pilot 8 run/disp${s%:*} ${s%:*} 19873 $f $((f+1)) >> run/disp.log 2>&1; done
"$PY" "$HERE/event_display.py" run fig 54179 57206 61242 67296 53170
echo "Output: $OUT"
