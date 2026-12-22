#!/usr/bin/env bash
# Run from any directory via bash. Keep build products and private inputs outside git.
set -eo pipefail
src="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
base="${TB26_WORK:-$HOME/na6p/tb2026-prototype3}"
prefix="${TB26_GARFIELD:-$HOME/na6p/install/garfieldpp}"
setup="$prefix/share/Garfield/setupGarfield.sh"
if [[ -f "$setup" ]]; then
  source "$setup"
fi
set -u
export CMAKE_PREFIX_PATH="$prefix${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
python3 "$src/test_scan.py"
cmake -S "$src" -B "$base/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$base/build" --parallel 2
(cd "$base/build" && ctest --output-on-failure)
python3 "$src/scan.py" run "$base/build/tb26_gain" "$base/pilot" --muons 1 --hv 1600 1800
cat "$base/pilot/results/summary.csv"
