#!/usr/bin/env bash
# Stage 1 of the primary-LUT validation on the real archives: NO K2A. No kernel is read and no evaluator is run
# (MWPC_K2A_REFERENCE_RUN is forced to a non-existent path, so any accidental kernel access fails).
#
# Fail-fast wrapper around run_primary_lut.sh, one step per call:
#   * every step refuses to start unless the steps before it are recorded in STATE (and the runner re-checks the gate
#     reports: identity.json for the extraction, LUT.oracle.json for the LUT);
#   * a step's output path is appended to STATE only after the step exited 0 and printed its path;
#   * any failure stops THIS script with a non-zero exit and leaves STATE unchanged; the calling shell keeps running.
#
#   bash run_stage1_lut_only.sh STATE init PF          new STATE file (refused if it exists); runs stage0_check.py and
#                                                      refuses unless it passes. Needs MWPC_PRIMARY_LUT_OUT exported.
#                                                      Selection: MWPC_SIGNAL40_OUTPUT if exported, else the one the
#                                                      preflight recorded; it must BE the recorded one.
#   bash run_stage1_lut_only.sh STATE extract
#   bash run_stage1_lut_only.sh STATE identity         gate 1
#   bash run_stage1_lut_only.sh STATE build [build options]
#   bash run_stage1_lut_only.sh STATE oracle           gate 2
#   bash run_stage1_lut_only.sh STATE ionization [HISTDIR]
#   bash run_stage1_lut_only.sh STATE validate [REPLICAS]            (default 5)
#   bash run_stage1_lut_only.sh STATE validate-fast-ion [N [REPLICAS]] (default all held-out events, 3)
#   bash run_stage1_lut_only.sh STATE status
set -Eeuo pipefail
STEP="?"
trap 'rc=$?; echo "STAGE 1 STOPPED: step \"$STEP\" failed (exit $rc, line $LINENO); STATE not updated" >&2' ERR
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; R="$HERE/run_primary_lut.sh"
STATE="${1:?usage: run_stage1_lut_only.sh STATE STEP [args]}"; STEP="${2:?usage: run_stage1_lut_only.sh STATE STEP [args]}"
shift 2
refuse(){ echo "STAGE 1 REFUSED ($STEP): $*" >&2; exit 2; }
get(){ if [[ -f "$STATE" ]]; then sed -n "s/^$1=//p" "$STATE" | tail -1; fi; }
need(){ [[ -n "$(get "$1")" ]] || refuse "$1 not in $STATE: run step '$2' first"; }
fresh(){ [[ -z "$(get "$1")" ]] || refuse "$1 already recorded ($(get "$1")); start a new STATE file to redo it"; }
record(){ [[ -n "$2" && -e "$2" ]] || refuse "step printed no valid $1 (got '${2:-}')"; printf '%s=%s\n' "$1" "$2" >> "$STATE"; echo "recorded $1=$2"; }
key(){ sed -n "s/^$1=\([^ ]*\).*/\1/p" "$2" | tail -1; }
runner(){ local log="$LOGS/$1.$(date -u +%Y%m%dT%H%M%SZ).log"; shift; LAST_LOG="$log"; bash "$R" "$@" 2>&1 | tee "$log"; }

export MWPC_K2A_REFERENCE_RUN=/nonexistent/stage1-reads-no-k2a-kernel MWPC_K2A_TAG=none
# the code that runs must be the committed code recorded in STATE (MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 only for the stub test)
clean(){ git -C "$HERE" diff --quiet HEAD -- "$HERE" || [[ "${MWPC_PRIMARY_LUT_ALLOW_DIRTY:-0}" == 1 ]] \
  || refuse "uncommitted changes to tracked files in $HERE"; }
clean

if [[ "$STEP" == init ]]; then
  PF="${1:?usage: STATE init PF}"
  [[ ! -e "$STATE" ]] || refuse "$STATE exists"
  [[ -n "${MWPC_PRIMARY_LUT_OUT:-}" ]] || refuse "export MWPC_PRIMARY_LUT_OUT first"
  [[ -s "$PF/inventory/inventory_check.json" ]] || refuse "no $PF/inventory/inventory_check.json"
  if [[ -z "${MWPC_SIGNAL40_OUTPUT:-}" ]]; then
    MWPC_SIGNAL40_OUTPUT="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["selection"])' "$PF/inventory/inventory_check.json")"
    echo "selection taken from the preflight inventory: $MWPC_SIGNAL40_OUTPUT"
  fi
  python3 "$HERE/stage0_check.py" "$PF" "$MWPC_SIGNAL40_OUTPUT" || refuse "stage 0 check failed (see above); nothing created"
  [[ -d "$MWPC_SIGNAL40_OUTPUT" ]] || refuse "selection $MWPC_SIGNAL40_OUTPUT missing"
  mkdir -p "$(dirname "$STATE")" "$MWPC_PRIMARY_LUT_OUT"
  {
    echo "# primary LUT stage 1 (no K2A), created $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "COMMIT=$(git -C "$HERE" rev-parse HEAD)"
    git -C "$HERE" diff --quiet HEAD -- "$HERE" || echo "DIRTY=1"
    echo "PF=$(cd "$PF" && pwd)"
    echo "SELECTION=$(cd "$MWPC_SIGNAL40_OUTPUT" && pwd)"
    echo "OUTROOT=$(cd "$MWPC_PRIMARY_LUT_OUT" && pwd)"
    echo "BUILDDIR=${MWPC_PRIMARY_LUT_BUILD:-$HERE/build}"
  } > "$STATE"
  cat "$STATE"; exit 0
fi

[[ -f "$STATE" ]] || refuse "$STATE does not exist: run 'init PF' first"
need PF init
export MWPC_SIGNAL40_OUTPUT="$(get SELECTION)" MWPC_PRIMARY_LUT_OUT="$(get OUTROOT)" MWPC_PRIMARY_LUT_BUILD="$(get BUILDDIR)"
[[ "$(git -C "$HERE" rev-parse HEAD)" == "$(get COMMIT)" ]] || refuse "code is at $(git -C "$HERE" rev-parse --short HEAD), STATE was started at $(get COMMIT | cut -c1-7)"
LOGS="${STATE%.env}.logs"; mkdir -p "$LOGS"
PF="$(get PF)"; E="$(get EXTRACT)"; LUT="$(get LUT)"

case "$STEP" in
  extract)    fresh EXTRACT; runner extract extract "$PF"; record EXTRACT "$(key EXTRACT "$LAST_LOG")" ;;
  identity)   need EXTRACT extract; fresh IDENTITY; runner identity identity "$PF" "$E"; record IDENTITY "$(key IDENTITY "$LAST_LOG")" ;;
  build)      need IDENTITY identity; fresh LUT; runner build build "$E" "$@"; record LUT "$(key LUT "$LAST_LOG")" ;;
  oracle)     need LUT build; fresh ORACLE; runner oracle oracle "$LUT" "$E"; record ORACLE "$(key ORACLE "$LAST_LOG")" ;;
  ionization) need ORACLE oracle; fresh ION; runner ionization ionization "$LUT" "$E" "$@"; record ION "$(key ION "$LAST_LOG")" ;;
  validate)   need ORACLE oracle; fresh REPORT; runner validate validate "$LUT" "$E" "${1:-5}"
              g="$(key GEN "$LAST_LOG")"; r="$(key REPORT "$LAST_LOG")"; [[ -n "$g" && -n "$r" ]] || refuse "validate printed no GEN/REPORT"
              record GEN "$g"; record REPORT "$r" ;;
  validate-fast-ion)
              need ORACLE oracle; fresh VFASTION; runner vfastion validate-fast-ion "$LUT" "$E" "${1:-0}" "${2:-3}"
              record VFASTION "$(key VFASTION "$LAST_LOG")" ;;
  status)     cat "$STATE" ;;
  *)          sed -n 2,21p "$0"; exit 2 ;;
esac
echo "STAGE 1 step $STEP: OK"
