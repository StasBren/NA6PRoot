#!/usr/bin/env bash
# Run 96, second pass: keep only x-y pairs whose two clusters occur in exactly one pair; single-plane spectra.
# Only reads the original; writes a new directory. Optional argument: path of the ROOT file.
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
N=file_00001_20260829130206_20260829131211_hm_on_right.root
BYTES=2898847885
IN="${1:-}"
if [ -z "$IN" ]; then
  for d in "$HOME/na6p/data" "$HOME/na6p/downloads" /mnt/c/Users/stanm/Downloads; do
    if [ -f "$d/$N" ]; then IN="$d/$N"; break; fi
  done
fi
if [ -z "$IN" ] || [ ! -f "$IN" ]; then
  echo "Run 96 file not found. First download $N from Drive to the Windows Downloads folder."; exit 1
fi
if [ "$(basename "$IN")" = "$N" ] && [ "$(stat -c %s "$IN")" != "$BYTES" ]; then
  echo "$IN has $(stat -c %s "$IN") bytes, expected $BYTES: the download is not finished."; exit 1
fi
source "$HOME/na6p/env.sh"
OUT="$HOME/na6p/analysis/beamtest_run96_clean_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir "$OUT"
cp "$HERE/clean_pairs.C" "$OUT/"
echo "Reading $IN (a few minutes)"
cd "$OUT"
root -l -b -q "clean_pairs.C+O(\"$IN\",\"$OUT\",70000)" > run.log 2>&1 || true
if ! grep '^OK' run.log; then echo "FAILED, last lines of $OUT/run.log:"; tail -15 run.log; exit 1; fi
du -sh "$OUT"
echo "Output: $OUT"
