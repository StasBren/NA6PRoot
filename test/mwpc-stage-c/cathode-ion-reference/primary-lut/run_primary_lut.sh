#!/usr/bin/env bash
# 2100 V primary LUT: archived Heed primaries -> per-start-cell avalanche records -> K2A moments (see README.md).
# READ-ONLY on the archive, the selection, the K2A campaign preflight, the validated kernel and the repo.
# Writes only below $OUT/<step>_<timestamp>/ (umask 077). No Garfield++ run, no Geant4, no avalanche, no ion transport.
# Never opens sealed validation slots (sealed_validation20.csv index column, refused before any file is opened).
#
#   bash run_primary_lut.sh selftest WORK                   SYNTHETIC stub chain (no ROOT needed; not physics)
#   bash run_primary_lut.sh prepare                         cmake build: primary_lut_extract (ROOT), k2a_strip_eval
#   bash run_primary_lut.sh extract PF                      PF = K2A preflight dir (inventory/events_nonsealed.txt)
#   bash run_primary_lut.sh identity PF EXTRACT             EXTRACT/*.moments.csv byte-identical to PF/moments_nonsealed
#   bash run_primary_lut.sh build EXTRACT [build options]   LUT (default: 20 % hashed holdout, folded 15 x 15 grid)
#   bash run_primary_lut.sh oracle LUT EXTRACT              generate --oracle for every event == true moments (gate)
#   bash run_primary_lut.sh validate LUT EXTRACT [REPLICAS] held-out events: generate (default 5 replicas) + validate
#   bash run_primary_lut.sh k2a LUT EXTRACT GEN [N]         unchanged k2a_strip_eval on true and generated moments of
#                                                           N held-out events (default 40) + strip-observable comparison
#   bash run_primary_lut.sh ionization LUT EXTRACT [HISTDIR] Heed cluster/electron statistics of the archive (train,
#                                                           holdout, all) vs the historical 20k-track calibration; no K2A
#   bash run_primary_lut.sh validate-fast-ion LUT EXTRACT [N [REPLICAS]]  as validate-fast, ion clouds only: no kernel,
#                                                           no evaluator (Poisson clusters + LUT vs archive, cloud level)
#   bash run_primary_lut.sh validate-fast LUT EXTRACT [N [REPLICAS]]  COMPLETE fast chain (chord -> Poisson clusters ->
#                                                           empirical electrons -> primary LUT -> unchanged K2A) vs the
#                                                           held-out archive events (N = 0: all held-out events)
#   bash run_primary_lut.sh bench LUT EXTRACT [N [S0DIR ...]] wall time per muon of three chains (README "Benchmark"):
#                                                           1 Heed+Garfield++ avalanche+S0, 2 Heed+Garfield++ avalanche+K2A,
#                                                           3 Poisson clusters+primary LUT+K2A. S0DIR = k2a validation
#                                                           output(s) holding muons/muon_NNNN/outcome.json (measured S0)
# Environment: MWPC_SIGNAL40_OUTPUT (selection dir, sealed_validation20.csv), MWPC_K2A_REFERENCE_RUN / MWPC_K2A_TAG
#   (validated kernel), MWPC_PRIMARY_LUT_BUILD (build dir), MWPC_PRIMARY_LUT_OUT (output root)
set -Eeo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../../../.." && pwd)"
if [[ -f "$HOME/na6p/env.sh" ]]; then source "$HOME/na6p/env.sh"; fi
if [[ -f "$HOME/na6p/install/garfieldpp/share/Garfield/setupGarfield.sh" ]]; then
  source "$HOME/na6p/install/garfieldpp/share/Garfield/setupGarfield.sh"
fi
set -u
umask 077
SELECTION="${MWPC_SIGNAL40_OUTPUT:-$HOME/NA6PRoot-signal40-2100/test_runs/mwpc_stage_c/phase_space_2100_signal40_v1}"
SEALED="$SELECTION/sealed_validation20.csv"
RUN="${MWPC_K2A_REFERENCE_RUN:-$REPO/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740}"
TAG="${MWPC_K2A_TAG:-r14t72edge5}"; KD="$RUN/kernel_$TAG"
BUILD="${MWPC_PRIMARY_LUT_BUILD:-$HERE/build}"
OUT="${MWPC_PRIMARY_LUT_OUT:-$REPO/test_runs/mwpc_stage_c/primary_lut_2100}"
PL="$HERE/primary_lut.py"
fail(){ echo "PRIMARY LUT FAILED: $*" >&2; exit 2; }
stamp(){ date -u +%Y%m%dT%H%M%SZ; }
newdir(){ local d="$OUT/$1_$(stamp)"; mkdir -p "$OUT"; [[ ! -e "$d" ]] || fail "$d exists"; echo "$d"; }
note(){ { echo "commit $(git -C "$REPO" rev-parse HEAD 2>/dev/null || echo unknown)"; echo "date_utc $(stamp)"; echo "step $*"; } ; }

case "${1:-}" in
  selftest)
    W="${2:?usage: selftest WORK (must not exist)}"
    bash "$HERE/tests/test_primary_lut_stub.sh" "$W" ;;
  prepare)
    cmake -S "$HERE" -B "$BUILD" && cmake --build "$BUILD" -j2 || fail "build"
    "$BUILD/primary_records_t0" | tail -1
    echo "built: $BUILD/primary_lut_extract $BUILD/k2a_strip_eval (info: $BUILD/primary_lut_build_info.txt)" ;;
  extract)
    PF="${2:?usage: extract PF}"; L="$PF/inventory/events_nonsealed.txt"
    [[ -s "$L" ]] || fail "missing $L (run the K2A campaign inventory first)"
    [[ -s "$SEALED" ]] || fail "missing sealed list $SEALED"
    [[ -x "$BUILD/primary_lut_extract" ]] || fail "run prepare first"
    D="$(newdir extract)"; mkdir -p "$D"; note extract "$PF" > "$D.provenance.txt"
    sha256sum "$L" "$SEALED" >> "$D.provenance.txt"
    nice -n 10 "$BUILD/primary_lut_extract" --batch "$L" "$D/events" --sealed "$SEALED" --keep-going | tee "$D/extract.log" | tail -3
    echo "EXTRACT=$D/events" ;;
  identity)
    PF="${2:?usage: identity PF EXTRACT}"; E="${3:?}"; n=0; bad=0; miss=0
    for f in "$E"/*.moments.csv; do
      id="$(basename "$f" .moments.csv)"; ref="$(ls "$PF"/moments_nonsealed/chunk_*/"$id".moments.csv 2>/dev/null | head -1)"
      if [[ -z "$ref" ]]; then miss=$((miss+1)); continue; fi
      n=$((n+1)); cmp -s "$f" "$ref" || { bad=$((bad+1)); echo "DIFFERS $id"; }
    done
    echo "identity: $n compared, $bad differ, $miss without a preflight file"
    [[ $bad == 0 && $n -gt 0 ]] && echo "PASS identity (extracted moments == preflight moments, byte for byte)" || fail "identity" ;;
  build)
    E="${2:?usage: build EXTRACT [options]}"; shift 2; D="$(newdir lut)"
    python3 "$PL" build "$E" "$D" "$@" | tee "$D.log"; note build "$E" "$@" > "$D.provenance.txt"; echo "LUT=$D" ;;
  oracle)
    LUT="${2:?usage: oracle LUT EXTRACT}"; E="${3:?}"; D="$(newdir oracle)"
    python3 "$PL" generate "$LUT" "$E" "$D" --events all --oracle | tail -1
    python3 - "$E" "$D" <<'PY' || fail "oracle identity"
import sys, numpy as np, pandas as pd
from pathlib import Path
e, d = Path(sys.argv[1]), Path(sys.argv[2]); worst, n = 0.0, 0
for g in sorted(d.glob("*.moments.csv")):
    t = pd.read_csv(e / g.name); h = pd.read_csv(g)
    assert list(t.columns) == list(h.columns) and len(t) == len(h), g.name
    if len(t):
        worst = max(worst, float(np.max(np.abs(t.to_numpy(float) - h.to_numpy(float)) / np.maximum(1, np.abs(t.to_numpy(float))))))
    n += 1
print(f"oracle: {n} events, max relative |diff| {worst:.2e}")
assert worst < 1e-9
print("PASS oracle identity (records + frame reproduce every true moments file)")
PY
    ;;
  validate)
    LUT="${2:?usage: validate LUT EXTRACT [REPLICAS]}"; E="${3:?}"; R="${4:-5}"
    G="$(newdir gen)"; python3 "$PL" generate "$LUT" "$E" "$G" --replicas "$R" --seed 1 | tail -1
    V="$(newdir validate)"; python3 "$PL" validate "$LUT" "$E" "$G" "$V" | tee "$V.log"
    echo "GEN=$G"; echo "REPORT=$V" ;;
  k2a)
    LUT="${2:?usage: k2a LUT EXTRACT GEN [N]}"; E="${3:?}"; G="${4:?}"; N="${5:-40}"
    [[ -s "$KD/kernel.json" && -s "$KD/K.npy" ]] || fail "missing kernel $KD"
    [[ -x "$BUILD/k2a_strip_eval" ]] || fail "run prepare first"
    D="$(newdir k2a)"; mkdir -p "$D/true" "$D/gen"; note k2a "$LUT" "$G" "$KD" > "$D/provenance.txt"
    head -n "$N" "$LUT/holdout_events.txt" > "$D/events.txt"
    while read -r id; do
      "$BUILD/k2a_strip_eval" --kernel "$KD" --no-verify --moments "$E/$id.moments.csv" --out "$D/true/$id" > "$D/true/$id.log" 2>&1 || true
      for g in "$G/$id".*moments.csv; do
        [[ -e "$g" ]] || continue; b="$(basename "$g" .moments.csv)"
        "$BUILD/k2a_strip_eval" --kernel "$KD" --no-verify --moments "$g" --out "$D/gen/$b" > "$D/gen/$b.log" 2>&1 || true
      done
    done < "$D/events.txt"
    echo "evaluated: $(ls -d "$D"/true/*/ 2>/dev/null | wc -l) true, $(ls -d "$D"/gen/*/ 2>/dev/null | wc -l) generated (blocked events have no waveforms)"
    python3 "$PL" strips "$D/true" "$D/gen" "$D/strips.json" | tee "$D/strips.log"; echo "K2A=$D" ;;
  ionization)
    LUT="${2:?usage: ionization LUT EXTRACT [HISTDIR]}"; E="${3:?}"; H="${4:-}"
    D="$(newdir ionization)"; note ionization "$LUT" "$E" "$H" > "$D.provenance.txt"
    python3 "$PL" ionization "$LUT" "$E" "$D" ${H:+--historical-dir "$H"} | tee "$D.log"
    echo "ION=$D  (ionization_report.md, ionization_report.json)" ;;
  validate-fast-ion)
    LUT="${2:?usage: validate-fast-ion LUT EXTRACT [N [REPLICAS]]}"; E="${3:?}"; N="${4:-0}"; R="${5:-3}"
    D="$(newdir validate_fast_ion)"; note validate-fast-ion "$LUT" "$E" "$N" "$R" > "$D.provenance.txt"
    nice -n 10 python3 "$PL" validate-fast "$LUT" "$E" "$D" --no-k2a --events "$N" --replicas "$R" | tee "$D.log"
    echo "VFASTION=$D  (validate_fast.json, fast_chain_events.csv, moments/; no K2A)" ;;
  validate-fast)
    LUT="${2:?usage: validate-fast LUT EXTRACT [N [REPLICAS]]}"; E="${3:?}"; N="${4:-0}"; R="${5:-3}"
    [[ -s "$KD/kernel.json" && -s "$KD/K.npy" ]] || fail "missing kernel $KD"
    [[ -x "$BUILD/k2a_strip_eval" ]] || fail "run prepare first"
    D="$(newdir validate_fast)"; note validate-fast "$LUT" "$E" "$KD" "$N" "$R" > "$D.provenance.txt"
    nice -n 10 python3 "$PL" validate-fast "$LUT" "$E" "$D" --k2a-bin "$BUILD/k2a_strip_eval" --kernel "$KD" \
      --events "$N" --replicas "$R" | tee "$D.log"
    echo "VFAST=$D  (validate_fast.json, fast_chain_events.csv, k2a/, moments/)" ;;
  bench)
    LUT="${2:?usage: bench LUT EXTRACT [N [S0DIR ...]]}"; E="${3:?}"; N="${4:-40}"; shift $(( $# < 4 ? $# : 4 ))
    [[ -s "$KD/kernel.json" && -s "$KD/K.npy" ]] || fail "missing kernel $KD"
    [[ -x "$BUILD/k2a_strip_eval" ]] || fail "run prepare first"
    for s0 in "$@"; do [[ -d "$s0/muons" ]] || fail "S0DIR $s0 has no muons/ (expected a k2a validation output)"; done
    D="$(newdir bench)"; note bench "$LUT" "$E" "$KD" "$N" "$@" > "$D.provenance.txt"
    python3 "$PL" bench "$LUT" "$E" "$D" --k2a-bin "$BUILD/k2a_strip_eval" --kernel "$KD" --events "$N" \
      ${1:+--s0-outcomes "$@"} | tee "$D.log"
    echo "BENCH=$D  (bench.png, bench.json, bench_events.csv)" ;;
  *) sed -n 2,28p "$0"; exit 2 ;;
esac
