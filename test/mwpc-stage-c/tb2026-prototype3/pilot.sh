#!/usr/bin/env bash
# Smoke test. Run from any directory via bash. Build products and results go outside git.
# Never overwrites: every output folder must be new (scan.py and compare_gain.py refuse otherwise).
set -eo pipefail
src="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
base="${TB26_WORK:-$HOME/na6p/tb2026-prototype3}"
tag="${TB26_TAG:-review1}"
prefix="${TB26_GARFIELD:-$HOME/na6p/install/garfieldpp}"
setup="$prefix/share/Garfield/setupGarfield.sh"
if [[ -f "$setup" ]]; then
  source "$setup"
fi
set -u
export CMAKE_PREFIX_PATH="$prefix${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
export TB26_GARFIELD_REV="$(git -C "${TB26_GARFIELD_SRC:-$HOME/na6p/src/garfieldpp}" rev-parse HEAD 2>/dev/null || echo unrecorded)"
mkdir -p "$base"
{
  echo "date: $(date -Is)"
  echo "na6proot: $(git -C "$src" rev-parse HEAD) $(git -C "$src" status --porcelain | wc -l) uncommitted"
  echo "garfield source: $TB26_GARFIELD_REV"
  echo "compiler: $(c++ --version | head -1)"
  echo "cmake: $(cmake --version | head -1)"
  echo "python: $(python3 --version)"
  echo "cpus: $(nproc)"
} | tee "$base/environment_$tag.txt"
python3 "$src/test_scan.py"
cmake -S "$src" -B "$base/build-$tag" -DCMAKE_BUILD_TYPE=Release
cmake --build "$base/build-$tag" --parallel 2
(cd "$base/build-$tag" && ctest --output-on-failure)
# Field check printed in full: finite 21-wire cell vs infinite grid vs analytic grid formula.
mkdir "$base/fieldcheck-$tag"
(cd "$base/fieldcheck-$tag" && "$base/build-$tag/tb26_gain" --check)
# Heed-only primary statistics: 2000 tracks, same set-up and seeds as the gain runs (seconds).
mkdir "$base/primaries-$tag"
(cd "$base/primaries-$tag" && time "$base/build-$tag/tb26_gain" --primaries 260900 2000)
python3 "$src/compare_gain.py" primaries "$base/primaries-$tag/heed_primaries.csv" "$base/primaries-$tag/stats"
# One matched track at two voltages: timing, counters, endpoint census.
time python3 "$src/scan.py" run "$base/build-$tag/tb26_gain" "$base/pilot-$tag" --muons 1 --hv 1600 1800
cat "$base/pilot-$tag/results/summary.csv"
