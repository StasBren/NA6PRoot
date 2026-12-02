#!/usr/bin/env bash
# Second independent new-wire S0: muon_0664 only, archived REAL ion births.
# Physical transport and waveform evaluation are strictly separate:
#
#   bash run_v2b_s0_0664.sh check  v1     (read-only source/runtime preflight)
#   bash run_v2b_s0_0664.sh export v1     (one frozen RKF ion transport)
#   bash run_v2b_s0_0664.sh phase  v1     (READ ONLY frozen phase and K2A ion-domain audit)
#
# NO weighting replay occurs before phase audit and safe physical-strip ROI
# selection. NO avalanche or Heed regeneration, no sealed sample, no changes
# to old K2A/Green/LUT or muon_0599 S0. Version tags are nonoverwriting.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
SRCPLAN="$R/k2a_v2b_S0_target_plan_v1/target_plan.json"
OLD="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
NEW="$R/k2a_v2b_green_kernel_v2/kernel"
PROV="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/provenance_prepare_0000.txt"
MODE="check"
TAG="v1"
if [[ "$#" -ge 1 ]]; then MODE="$1"; fi
if [[ "$#" -ge 2 ]]; then TAG="$2"; fi
[[ "$#" -le 2 && ( "$MODE" == check || "$MODE" == export || "$MODE" == phase ) ]] || {
  echo "Usage: bash $0 check|export|phase v1" >&2;exit 2;
}
[[ "$TAG" =~ ^v[0-9]+$ ]] || { echo "STOP invalid output tag" >&2;exit 2; }
[[ -f "$V" && -f "$SRCPLAN" ]] || {
 echo "STOP missing original 977-nonsealed source plan or isolated Python" >&2;exit 2;
}
"$V" "$HERE/v2b_target_s0.py" check --plan "$SRCPLAN"

if [[ -f "$HOME/t_ladder_deps.env" ]];then
  source "$HOME/t_ladder_deps.env"
fi
for VAR in MWPC_EXPORT_BIN MWPC_ION_MOBILITY MWPC_SPECTRAL_LUT MWPC_NUMW_DIR;do
  declare -p "$VAR" >/dev/null 2>&1 || { echo "STOP unset frozen $VAR" >&2;exit 2; }
done
for FILE in "$MWPC_EXPORT_BIN" "$MWPC_ION_MOBILITY" "$MWPC_SPECTRAL_LUT" \
            "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" \
            "$OLD/kernel.json" "$NEW/kernel.json" "$PROV"; do
  [[ -f "$FILE" ]] || { echo "STOP missing frozen source $FILE" >&2;exit 2; }
done
"$V" - "$PROV" "$MWPC_EXPORT_BIN" "$MWPC_ION_MOBILITY" \
      "$MWPC_SPECTRAL_LUT" "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" <<'PY'
import hashlib,pathlib,sys
known=dict(line.split("=",1) for line in pathlib.Path(sys.argv[1]).read_text().splitlines() if "=" in line)
for label,path in zip(("export_bin_sha256","mobility_sha256","lut_sha256","replay_sha256"),
                      sys.argv[2:]):
    if label not in known: raise SystemExit("STOP missing pinned frozen hash "+label)
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1<<22),b""):h.update(chunk)
    if h.hexdigest()!=known[label]:
        raise SystemExit("STOP frozen S0 source hash differs: "+label)
print("PASS original 2100V S0 exporter/mobility/LUT/replay source hashes")
PY
ARCHIVE="$("$V" - "$SRCPLAN" <<'PY'
import json,sys
p=json.load(open(sys.argv[1]))
samples=[x for x in p["samples"] if x["id"]=="muon_0664"]
if len(samples)!=1:raise SystemExit("STOP target muon_0664 missing or duplicated")
print(samples[0]["archive"])
PY
)"
[[ -f "$ARCHIVE" && -f "$(dirname "$ARCHIVE")/SHA256SUMS" ]] || {
 echo "STOP original nonsealed ROOT archive or checksum missing" >&2;exit 2;
}
(cd "$(dirname "$ARCHIVE")" && sha256sum -c --status SHA256SUMS) || {
 echo "STOP frozen target ROOT archive checksum differs" >&2;exit 2;
}

OUT="$R/k2a_v2b_S0_muon0664_export_$TAG"
if [[ "$MODE" == check || "$MODE" == export ]];then
  [[ ! -e "$OUT" ]] || {
    echo "STOP already existing versioned physical transport: $OUT" >&2;exit 2;
  }
  if ! command -v root-config >/dev/null 2>&1;then
    ROOT_ENV="$HOME/na6p/install/root/bin/thisroot.sh"
    [[ -f "$ROOT_ENV" ]] || {
      echo "STOP missing frozen ROOT runtime; no ion transport" >&2;exit 2;
    }
    source "$ROOT_ENV"
  fi
  LIB="$HOME/na6p/install/garfieldpp/lib"
  [[ -f "$LIB/libHeed.so" ]] || {
    echo "STOP original installed Garfield++ runtime cannot be found" >&2;exit 2;
  }
  export LD_LIBRARY_PATH="$LIB:$(printenv LD_LIBRARY_PATH || true)"
  MISSING="$(ldd "$MWPC_EXPORT_BIN" 2>&1 | grep 'not found' || true)"
  [[ -z "$MISSING" ]] || { echo "STOP missing runtime libraries: $MISSING" >&2;exit 2; }
  USAGE="$("$MWPC_EXPORT_BIN" 2>&1 || true)"
  [[ "$USAGE" == *"usage: PROGRAM frozen.root MOBILITY NEW_DIR"* ]] || {
    echo "STOP wrong frozen physical ion trajectory exporter" >&2;exit 2;
  }
  echo "PASS exporter runtime and nonsealed original muon_0664 source ready"
  if [[ "$MODE" == check ]];then
    echo "PASS read-only check; no output, no physics run"
    exit 0
  fi
  mkdir "$OUT"
  cp "$SRCPLAN" "$OUT/frozen_target_source_plan.json"
  {
    sha256sum "$MWPC_EXPORT_BIN" "$MWPC_ION_MOBILITY" "$MWPC_SPECTRAL_LUT"
    sha256sum "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py" "$ARCHIVE"
  } > "$OUT/source_sha256.txt"
  echo "EXPORT independent full-ion RKF trajectories from EXACT archived muon_0664 ion starts"
  "$MWPC_EXPORT_BIN" "$ARCHIVE" "$MWPC_ION_MOBILITY" "$OUT/frozen_export" \
      > "$OUT/export.log" 2>&1 || {
    tail -n 60 "$OUT/export.log" >&2
    echo "STOP incomplete physical ion export retained under $OUT" >&2;exit 2;
  }
  grep -q '^PASS archive census' "$OUT/export.log" || {
    tail -n 60 "$OUT/export.log" >&2
    echo "STOP exporter did not seal original archive census" >&2;exit 2;
  }
  for F in ions.csv vertices.f64 complete.txt;do
    [[ -s "$OUT/frozen_export/$F" ]] || {
      echo "STOP incomplete physical ion export $F; previous source retained" >&2;exit 2;
    }
  done
  (cd "$OUT/frozen_export" && sha256sum ions.csv vertices.f64 complete.txt) \
      > "$OUT/export_sha256.txt"
  echo "PASS sealed original-ion physical RKF transport, without weighting replay"
  cat "$OUT/frozen_export/complete.txt"
  echo "NEXT: bash $0 phase $TAG"
  exit 0
fi

# The 'phase' stage is read-only with respect to the expensive physical ion
# trajectories. It runs the exact frozen phase-range test BEFORE any 100us
# waveform replay, and an independent true-ion Green/K2A coverage inventory.
[[ -f "$OUT/export_sha256.txt" ]] || {
  echo "STOP no complete sealed muon_0664 ion transport; run export stage" >&2;exit 2;
}
(cd "$OUT/frozen_export" && sha256sum -c --status "$OUT/export_sha256.txt") || {
  echo "STOP original physical ion paths changed after transport" >&2;exit 2;
}
PHASE="$R/k2a_v2b_S0_muon0664_phase_$TAG"
[[ ! -e "$PHASE" ]] || {
  echo "STOP nonoverwriting phase/domain output exists: $PHASE" >&2;exit 2;
}
mkdir "$PHASE"
"$V" "$HERE/v2b_s0_phase_audit.py" \
     --export "$OUT/frozen_export" --lut "$MWPC_SPECTRAL_LUT" \
     --out "$PHASE/phase.json" --max-shift 4
"$V" "$HERE/v2b_target_s0.py" audit \
     --export "$OUT/frozen_export" --old "$OLD" --new "$NEW" \
     --out "$PHASE/domain.json" > "$PHASE/domain.log" 2>&1 || {
  tail -n 60 "$PHASE/domain.log" >&2
  echo "STOP true-ion seven-wire domain incomplete; preserve diagnostics" >&2;exit 2;
}
echo "PASS independent muon_0664 phase and full-ion grid coverage audit"
cat "$PHASE/phase.md"
"$V" - "$PHASE/domain.json" <<'PY'
import json,sys
d=json.load(open(sys.argv[1]))
for key in ("ion_starts","observed_ion_birth_wires",
 "original_wire_outlier_Q_fraction","original_radial_outlier_Q_fraction",
 "new_kernel_unsupported_wire_ions","new_kernel_outside_r_ions",
 "new_kernel_G_full_ion_domain_covered"):
 print(key+":",d.get(key))
PY
echo "Review phase-safe physical strip candidates and actual D support BEFORE any weighting replay."
