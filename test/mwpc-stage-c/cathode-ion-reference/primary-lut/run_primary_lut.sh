#!/usr/bin/env bash
# 2100 V primary LUT: archived Heed primaries -> per-start-cell avalanche records -> K2A moments (see README.md).
# READ-ONLY on the archive, the selection, the K2A campaign preflight, the validated kernel and the repo.
# Writes only below $OUT/<step>_<timestamp>/ (umask 077). No Garfield++ run, no Geant4, no avalanche, no ion transport.
# Never opens sealed validation slots (sealed_validation20.csv index column, refused before any file is opened).
#
#   bash run_primary_lut.sh selftest WORK                   SYNTHETIC stub chain (no ROOT needed; not physics)
#   bash run_primary_lut.sh prepare                         cmake build: primary_lut_extract (ROOT), k2a_strip_eval
#   bash run_primary_lut.sh extract PF                      PF = K2A preflight dir (inventory/events_nonsealed.txt)
#   bash run_primary_lut.sh identity PF EXTRACT             gate 1 (identity_check.py): every inventory event extracted,
#                                                           exactly one preflight moments file each, byte-identical
#   bash run_primary_lut.sh build EXTRACT [build options]   LUT (default: 20 % hashed holdout, folded 15 x 15 grid);
#                                                           --extra EXTRA_EXTRACT adds the checked extra records
#   bash run_primary_lut.sh oracle LUT EXTRACT              gate 2: --oracle reproduces EVERY extracted event (LUT.oracle.json)
# Every step after build needs gate 1 of its EXTRACT; every step after oracle needs gate 2 of its LUT and EXTRACT.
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
#   bash run_primary_lut.sh diagnose LUT EXTRACT VFAST      delay decomposition, paired residuals, same-cluster pairs vs
#                                                           start separation, A_event / S1_event by bin, r_eff tail
#                                                           (of an existing validate-fast(-ion) output; cheap, no K2A)
#   bash run_primary_lut.sh tune-k LUT EXTRACT [REPLICAS [K ...]]  choose the draw on TRAINING data only: inner split of
#                                                           the LUT's training events (generator-event grouped), inner LUT
#                                                           (same options, outer held-out events excluded), lut_real_heed
#                                                           for the cell draw and kNN K (default 20 50 100), diagnose each,
#                                                           pre-declared selection rule (select_k.json); no K2A
#                                                           (MWPC_TUNE_FRACTION, default 0.2; MWPC_TUNE_SALT, default inner-v1)
#   bash run_primary_lut.sh validate-knn LUT EXTRACT K [N [REPLICAS]]  held-out events, cell draw and kNN K side by side
#                                                           (validate-fast --no-k2a, same seeds) + diagnose + table
#   bash run_primary_lut.sh landau EXTRACT                  primary ionisation per crossing from the archives' Heed
#                                                           clusters: Poisson clusters, 1/n^2 cluster sizes, Landau-like
#                                                           total with a Landau fit (landau.png/.pdf; read-only)
#   bash run_primary_lut.sh mip-chain EXTRACT [N]           per muon (all non-sealed, or the first N): electrons, gain per
#                                                           electron, ion charge, unchanged K2A induced current/charge per
#                                                           strip vs time, CR-RC^3 stand-in amplifier, ion fraction vs time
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
absdir(){ [[ -d "$1" ]] || fail "not a directory: $1"; (cd "$1" && pwd); }
# gate FILE [key=path ...]: FILE is a JSON report with "pass": true whose recorded paths equal the given ones
gate(){
  [[ -s "$1" ]] || fail "gate report $1 missing: run the step that writes it first"
  python3 - "$@" <<'PY' || fail "gate $1 not passed for these inputs"
import json, os, sys
j = json.load(open(sys.argv[1]))
assert j.get("pass") is True, "pass is not true"
for kv in sys.argv[2:]:
    k, v = kv.split("=", 1)
    assert os.path.realpath(j[k]) == os.path.realpath(v), f"{k}: report has {j[k]}, given {v}"
PY
}
identity_gate(){ gate "$(dirname "$1")/identity.json" extract="$1"; }           # gate 1 for EXTRACT = $1
oracle_gate(){ gate "${1%/}.oracle.json" lut="$1" extract="$2"; }              # gate 2 for LUT = $1, EXTRACT = $2
# a passed gate report is never overwritten; a failed one is kept aside (renamed) so a corrected rerun is possible
fresh_gate(){
  [[ -e "$1" ]] || return 0
  if python3 -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1])).get("pass") is True else 1)' "$1"; then
    fail "$1 already passed; nothing to redo"
  fi
  local keep="$1.failed_$(stamp)_$$"; mv -n "$1" "$keep"; [[ ! -e "$1" && -e "$keep" ]] || fail "could not keep $1 aside"
  echo "previous failed report kept as $keep"
}

case "${1:-}" in
  selftest)
    W="${2:?usage: selftest WORK (must not exist)}"
    bash "$HERE/tests/test_primary_lut_stub.sh" "$W" ;;
  prepare)
    cmake -S "$HERE" -B "$BUILD" && cmake --build "$BUILD" -j2 || fail "build"
    "$BUILD/primary_records_t0" | tail -1
    python3 "$HERE/check_seeded_generator_diff.py" | tail -1
    echo "built: $BUILD/primary_lut_extract $BUILD/k2a_strip_eval $BUILD/mwpc_p3_noFW_penning057_seeded_primaries_v1 (info: $BUILD/primary_lut_build_info.txt)" ;;
  extract)
    PF="${2:?usage: extract PF}"; L="$PF/inventory/events_nonsealed.txt"
    [[ -s "$L" ]] || fail "missing $L (run the K2A campaign inventory first)"
    [[ -s "$SEALED" ]] || fail "missing sealed list $SEALED"
    [[ -x "$BUILD/primary_lut_extract" ]] || fail "run prepare first"
    D="$(newdir extract)"; mkdir -p "$D"; note extract "$PF" > "$D.provenance.txt"
    sha256sum "$L" "$SEALED" >> "$D.provenance.txt"
    set +e; nice -n 10 "$BUILD/primary_lut_extract" --batch "$L" "$D/events" --sealed "$SEALED" --keep-going > "$D/extract.log" 2>&1
    rc=$?; set -e; tail -3 "$D/extract.log"
    # every event must extract: with failures EXTRACT is NOT printed, so no later step can use a partial extraction
    [[ $rc == 0 ]] || fail "extractor exit $rc; failed events: $(grep -c ': FAILED ' "$D/extract.log" || true) (see $D/extract.log and $D/events/*.error.txt); EXTRACT not set"
    echo "EXTRACT=$D/events" ;;
  identity)
    PF="$(absdir "${2:?usage: identity PF EXTRACT}")"; E="$(absdir "${3:?usage: identity PF EXTRACT}")"
    [[ -s "$SEALED" ]] || fail "missing sealed list $SEALED"
    G="$(dirname "$E")/identity.json"; fresh_gate "$G"
    # complete AND byte-identical: every inventory event extracted OK, exactly one reference each, all identical
    python3 "$HERE/identity_check.py" "$PF" "$E" "$SEALED" "$G" || fail "identity (details in $G)"
    echo "IDENTITY=$G" ;;
  build)
    E="$(absdir "${2:?usage: build EXTRACT [options]}")"; shift 2; identity_gate "$E"
    # --extra EXTRA_EXTRACT: the extra single-electron records must have passed their check gate (run_extra_electrons.sh extract)
    args=("$@"); for ((i = 0; i < ${#args[@]}; i++)); do
      if [[ "${args[$i]}" == --extra ]]; then
        [[ $((i + 1)) -lt ${#args[@]} ]] || fail "--extra needs a directory"
        X="$(absdir "${args[$((i + 1))]}")"; args[$((i + 1))]="$X"
        gate "$(dirname "$X")/extra_check.json" extract="$X"
      fi
    done
    set -- ${args[@]+"${args[@]}"}; D="$(newdir lut)"
    python3 "$PL" build "$E" "$D" "$@" | tee "$D.log"; note build "$E" "$@" > "$D.provenance.txt"; echo "LUT=$D" ;;
  oracle)
    LUT="$(absdir "${2:?usage: oracle LUT EXTRACT}")"; E="$(absdir "${3:?usage: oracle LUT EXTRACT}")"; identity_gate "$E"
    G="$LUT.oracle.json"; fresh_gate "$G"
    D="$(newdir oracle)"
    python3 "$PL" generate "$LUT" "$E" "$D" --events all --oracle | tail -1
    # every event of the (complete, identity-checked) extraction must be reproduced; a missing file is a failure
    python3 - "$E" "$D" "$LUT" "$G" <<'PY' || fail "oracle identity"
import sys, json, numpy as np, pandas as pd
from pathlib import Path
e, d, lut, gate = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
ids = sorted(x["id"] for x in json.loads((e / "batch.json").read_text())["events"] if x.get("status") == "OK")
missing, bad, worst = [], [], 0.0
for i in ids:
    g = d / f"{i}.moments.csv"
    if not g.exists():
        missing.append(i); continue
    t = pd.read_csv(e / g.name); h = pd.read_csv(g)
    if list(t.columns) != list(h.columns) or len(t) != len(h):
        bad.append(i); continue
    if len(t):
        r = float(np.max(np.abs(t.to_numpy(float) - h.to_numpy(float)) / np.maximum(1, np.abs(t.to_numpy(float)))))
        worst = max(worst, r)
        if not r < 1e-9:
            bad.append(i)
extra = sorted({p.name[:-len(".moments.csv")] for p in d.glob("*.moments.csv")} - set(ids))
ok = bool(ids) and not missing and not bad and not extra
print(f"oracle: {len(ids)} extracted events, {len(ids) - len(missing) - len(bad)} reproduced, {len(missing)} missing "
      f"{missing[:5]}, {len(bad)} differ {bad[:5]}, {len(extra)} unexpected; max relative |diff| {worst:.2e}")
gate.write_text(json.dumps({"pass": ok, "lut": lut, "extract": str(e), "oracle_dir": str(d), "events": len(ids),
                            "missing": missing, "differ": bad, "unexpected": extra, "max_rel_diff": worst}, indent=1) + "\n")
assert ok
print("PASS oracle identity (records + frame reproduce every extracted event)")
PY
    echo "ORACLE=$G" ;;
  validate)
    LUT="${2:?usage: validate LUT EXTRACT [REPLICAS]}"; E="${3:?}"; R="${4:-5}"
    oracle_gate "$LUT" "$E"
    G="$(newdir gen)"; python3 "$PL" generate "$LUT" "$E" "$G" --replicas "$R" --seed 1 | tail -1
    V="$(newdir validate)"; python3 "$PL" validate "$LUT" "$E" "$G" "$V" | tee "$V.log"
    echo "GEN=$G"; echo "REPORT=$V" ;;
  k2a)
    LUT="${2:?usage: k2a LUT EXTRACT GEN [N]}"; E="${3:?}"; G="${4:?}"; N="${5:-40}"
    oracle_gate "$LUT" "$E"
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
    oracle_gate "$LUT" "$E"
    D="$(newdir ionization)"; note ionization "$LUT" "$E" "$H" > "$D.provenance.txt"
    python3 "$PL" ionization "$LUT" "$E" "$D" ${H:+--historical-dir "$H"} | tee "$D.log"
    echo "ION=$D  (ionization_report.md, ionization_report.json)" ;;
  validate-fast-ion)
    LUT="${2:?usage: validate-fast-ion LUT EXTRACT [N [REPLICAS]]}"; E="${3:?}"; N="${4:-0}"; R="${5:-3}"
    oracle_gate "$LUT" "$E"
    D="$(newdir validate_fast_ion)"; note validate-fast-ion "$LUT" "$E" "$N" "$R" > "$D.provenance.txt"
    nice -n 10 python3 "$PL" validate-fast "$LUT" "$E" "$D" --no-k2a --events "$N" --replicas "$R" | tee "$D.log"
    echo "VFASTION=$D  (validate_fast.json, fast_chain_events.csv, moments/; no K2A)" ;;
  validate-fast)
    LUT="${2:?usage: validate-fast LUT EXTRACT [N [REPLICAS]]}"; E="${3:?}"; N="${4:-0}"; R="${5:-3}"
    oracle_gate "$LUT" "$E"
    [[ -s "$KD/kernel.json" && -s "$KD/K.npy" ]] || fail "missing kernel $KD"
    [[ -x "$BUILD/k2a_strip_eval" ]] || fail "run prepare first"
    D="$(newdir validate_fast)"; note validate-fast "$LUT" "$E" "$KD" "$N" "$R" > "$D.provenance.txt"
    nice -n 10 python3 "$PL" validate-fast "$LUT" "$E" "$D" --k2a-bin "$BUILD/k2a_strip_eval" --kernel "$KD" \
      --events "$N" --replicas "$R" | tee "$D.log"
    echo "VFAST=$D  (validate_fast.json, fast_chain_events.csv, k2a/, moments/)" ;;
  bench)
    LUT="${2:?usage: bench LUT EXTRACT [N [S0DIR ...]]}"; E="${3:?}"; N="${4:-40}"; shift $(( $# < 4 ? $# : 4 ))
    oracle_gate "$LUT" "$E"
    [[ -s "$KD/kernel.json" && -s "$KD/K.npy" ]] || fail "missing kernel $KD"
    [[ -x "$BUILD/k2a_strip_eval" ]] || fail "run prepare first"
    for s0 in "$@"; do [[ -d "$s0/muons" ]] || fail "S0DIR $s0 has no muons/ (expected a k2a validation output)"; done
    D="$(newdir bench)"; note bench "$LUT" "$E" "$KD" "$N" "$@" > "$D.provenance.txt"
    python3 "$PL" bench "$LUT" "$E" "$D" --k2a-bin "$BUILD/k2a_strip_eval" --kernel "$KD" --events "$N" \
      ${1:+--s0-outcomes "$@"} | tee "$D.log"
    echo "BENCH=$D  (bench.png, bench.json, bench_events.csv)" ;;
  diagnose)
    LUT="$(absdir "${2:?usage: diagnose LUT EXTRACT VFAST}")"; E="$(absdir "${3:?}")"; V="$(absdir "${4:?}")"
    oracle_gate "$LUT" "$E"
    D="$OUT/diagnose_$(stamp)"; [[ ! -e "$D" ]] || fail "$D exists"
    nice -n 10 python3 "$PL" diagnose "$LUT" "$E" "$V" "$D" > "$D.log" 2>&1 || { tail -5 "$D.log"; fail "diagnose"; }
    note diagnose "$LUT" "$E" "$V" > "$D.provenance.txt"; cat "$D/diagnose.md"; echo "DIAG=$D" ;;
  tune-k)
    LUT="$(absdir "${2:?usage: tune-k LUT EXTRACT [REPLICAS [K ...]]}")"; E="$(absdir "${3:?}")"; R="${4:-3}"
    shift $(( $# < 4 ? $# : 4 )); KS=("$@"); [[ ${#KS[@]} -gt 0 ]] || KS=(20 50 100)
    oracle_gate "$LUT" "$E"
    mapfile -t BO < <(python3 "$PL" build-options "$LUT")
    for ((i = 0; i < ${#BO[@]}; i++)); do
      if [[ "${BO[$i]}" == --extra ]]; then gate "$(dirname "${BO[$((i + 1))]}")/extra_check.json" extract="${BO[$((i + 1))]}"; fi
    done
    D="$(newdir tune_k)"; mkdir -p "$D"; note tune-k "$LUT" "$E" "$R" "${KS[@]}" > "$D/provenance.txt"
    python3 "$PL" inner-split "$LUT" "$E" "$D/inner_validation.txt" --fraction "${MWPC_TUNE_FRACTION:-0.2}" \
      --salt "${MWPC_TUNE_SALT:-inner-v1}" | tee "$D/tune.log"
    # inner LUT: the LUT's own build options; the inner list held out; the outer held-out events used for nothing
    python3 "$PL" build "$E" "$D/inner_lut" --holdout-list "$D/inner_validation.txt" --exclude-list "$LUT/holdout_events.txt" \
      "${BO[@]}" | tee -a "$D/tune.log"
    for k in cell "${KS[@]}"; do
      if [[ "$k" == cell ]]; then dr=(--draw cell); else dr=(--draw knn --k "$k"); fi
      echo "=== draw $k" | tee -a "$D/tune.log"
      nice -n 10 python3 "$PL" validate-fast "$D/inner_lut" "$E" "$D/vf_$k" --no-k2a --spread none --replicas "$R" "${dr[@]}" \
        > "$D/vf_$k.log" 2>&1 || { tail -5 "$D/vf_$k.log"; fail "validate-fast draw $k"; }
      nice -n 10 python3 "$PL" diagnose "$D/inner_lut" "$E" "$D/vf_$k" "$D/diag_$k" > "$D/diag_$k.log" 2>&1 \
        || { tail -5 "$D/diag_$k.log"; fail "diagnose draw $k"; }
    done
    dirs=("$D/diag_cell"); for k in "${KS[@]}"; do dirs+=("$D/diag_$k"); done
    python3 "$PL" diag-table "$D/select_k.json" "${dirs[@]}" --select | tee -a "$D/tune.log"
    echo "TUNEK=$D  (select_k.json; diag_*/diagnose.md; inner_lut; vf_*)" ;;
  validate-knn)
    LUT="$(absdir "${2:?usage: validate-knn LUT EXTRACT K [N [REPLICAS]]}")"; E="$(absdir "${3:?}")"; K="${4:?K}"; N="${5:-0}"; R="${6:-3}"
    oracle_gate "$LUT" "$E"
    D="$(newdir validate_knn)"; mkdir -p "$D"; note validate-knn "$LUT" "$E" "$K" "$N" "$R" > "$D/provenance.txt"
    for k in cell "$K"; do
      if [[ "$k" == cell ]]; then dr=(--draw cell); else dr=(--draw knn --k "$k"); fi
      echo "=== draw $k" | tee -a "$D/validate_knn.log"
      nice -n 10 python3 "$PL" validate-fast "$LUT" "$E" "$D/vf_$k" --no-k2a --events "$N" --replicas "$R" "${dr[@]}" \
        > "$D/vf_$k.log" 2>&1 || { tail -5 "$D/vf_$k.log"; fail "validate-fast draw $k"; }
      grep -A16 "^== lut_real_heed" "$D/vf_$k.log" | tee -a "$D/validate_knn.log"
      nice -n 10 python3 "$PL" diagnose "$LUT" "$E" "$D/vf_$k" "$D/diag_$k" > "$D/diag_$k.log" 2>&1 \
        || { tail -5 "$D/diag_$k.log"; fail "diagnose draw $k"; }
    done
    python3 "$PL" diag-table "$D/table.json" "$D/diag_cell" "$D/diag_$K" | tee -a "$D/validate_knn.log"
    echo "VKNN=$D  (table.json; diag_*/diagnose.md; vf_*: validate_fast.json, pairs.csv.gz)" ;;
  mip-chain)
    E="$(absdir "${2:?usage: mip-chain EXTRACT [N]}")"; N="${3:-0}"
    [[ -s "$KD/kernel.json" && -s "$KD/K.npy" ]] || fail "missing kernel $KD (set MWPC_K2A_REFERENCE_RUN)"
    [[ -x "$BUILD/k2a_strip_eval" ]] || fail "run prepare first"
    D="$(newdir mip_chain)"
    note mip-chain "$E" "$KD" "$N" > "$D.provenance.txt"
    nice -n 10 python3 "$PL" mip-chain "$E" "$D" --k2a-bin "$BUILD/k2a_strip_eval" --kernel "$KD" --events "$N" | tee "$D.log" ;;
  landau)
    E="$(absdir "${2:?usage: landau EXTRACT}")"
    D="$(newdir landau)"
    python3 "$PL" landau "$E" "$D" | tee "$D.log"
    note landau "$E" > "$D.provenance.txt" ;;
  *) sed -n 2,48p "$0"; exit 2 ;;
esac
