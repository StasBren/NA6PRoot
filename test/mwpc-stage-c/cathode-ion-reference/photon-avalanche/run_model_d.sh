#!/usr/bin/env bash
# Model D (C with Penning thinned to the measured 0.57) with photon yield x1, x2, x0.5, same seeds as model_d_20261227/.
# Two jobs at a time, about 30 CPU-minutes, new output directory. Compares with the committed CSVs and redraws the figure.
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; N="${CHUNKS:-6}"
source "$HOME/na6p/env.sh"; export GARFIELD_INSTALL="${GARFIELD_INSTALL:-$HOME/na6p/install/garfieldpp}"
PY="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"; "$PY" -c "import numpy, matplotlib" 2>/dev/null || PY=python3
OUT="$HOME/na6p/analysis/photon_model_d_$(date -u +%Y%m%dT%H%M%SZ)"; mkdir "$OUT" "$OUT/run" "$OUT/fig"
trap '[ $? -eq 0 ] || echo "FAILED, see $OUT"' EXIT
cmake -S "$HERE" -B "$OUT/build" -DCMAKE_BUILD_TYPE=Release -DGarfield_DIR="$GARFIELD_INSTALL/lib/cmake/Garfield" > "$OUT/build.log" 2>&1
cmake --build "$OUT/build" -j2 >> "$OUT/build.log" 2>&1; cd "$OUT"
job() { ./build/photon_ancestry "$1" "$HERE/grid36.txt" 2 "run/$2_$4" none "$3" > "run/$2_$4.log" 2>&1; echo "$2 $4 $?" >> run/status.txt; }
export -f job; export HERE
for ((c=0; c<N; ++c)); do echo "D:0.677:1 D1 $((61000000+c*72648)) $c"; if ((c<3)); then echo "D:0.677:2 D2 $((71000000+c*72648)) $c"; echo "D:0.677:0.5 Dh $((81000000+c*72648)) $c"; fi; done | xargs -P2 -L1 bash -c 'job "$@"' _
bad=0; for f in run/*_events.csv; do cmp -s <(sed 's/,[^,]*$//' "$f") <(sed 's/,[^,]*$//' "$HERE/model_d_20261227/$(basename "$f")") || { echo "differs: $f"; bad=1; }; done   # last column is CPU time
[ $bad = 0 ] && echo "PASS: identical to the committed results" || echo "NOT IDENTICAL (see above)"
"$PY" "$HERE/model_d_analysis.py" "$HERE/campaign_20261227" run fig 2>/dev/null | cut -c1-200
echo "Output: $OUT"
