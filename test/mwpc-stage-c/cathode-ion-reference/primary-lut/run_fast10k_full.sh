#!/usr/bin/env bash
# Manifest-verified 10k *preliminary fast-model* NA60+ MWPC 2100 V run.
# Usage: bash run_fast10k_full.sh check | run | plot
# No new Geant4/Heed/Garfield, no sealed samples, no overwrite, no PDFs.
set -euo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
SRC="$HOME/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_penning057_from_original2m_v1/jpsi/native_muon_crossings_input.csv"
LUT="$R/lut_20261130T190842Z"
KERNEL="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
BATCH="$R/fast10k_batch_build_v1/k2a_batch_100ns"
PILOT="$R/fast10k_pilot100_v1"
PILOT_REPORT="$R/fast10k_pilot100_report_v1"
FULL="$R/fast10k_jpsi_full_v1"
REPORT="$R/fast10k_jpsi_report_v1"
PLOTS="$R/fast10k_jpsi_plots_v1"
MODE="${1:-check}"
[[ "$#" -eq 1 ]] || { echo "Usage: bash $0 check|run|plot" >&2; exit 2; }
[[ "$MODE" == check || "$MODE" == run || "$MODE" == plot ]] || {
  echo "Usage: bash $0 check|run|plot" >&2; exit 2;
}
check_file() { [[ -f "$1" ]] || { echo "STOP missing $1" >&2; exit 2; }; }
verify_gates() {
  for file in "$V" "$SRC" "$SRC/../selection_manifest.json" "$LUT/lut.json" "$LUT/lut.npz" \
              "$LUT/ionization.npz" "$BATCH" "$PILOT/manifest.json" "$PILOT_REPORT/report.json"; do
    # SRC/../selection_manifest.json is a path with the CSV filename as an intermediate:
    # use the parent directory explicitly below instead.
    if [[ "$file" != "$SRC/../selection_manifest.json" ]]; then check_file "$file"; fi
  done
  check_file "$(dirname "$SRC")/selection_manifest.json"
  "$V" - "$R" "$SRC" "$LUT" <<'PY'
import hashlib, json, pathlib, sys
root, source, lut = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
def digest(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()
for folder,filename,key,expected in [
    ("fast10k_frame_gate_v1","frame_gate.json","pass",977),
    ("k2a_batch_gate_v2","gate.json","gate_pass",38),
]:
    p=root/folder/filename
    if not p.is_file():raise SystemExit(f"STOP missing validated gate: {p}")
    x=json.loads(p.read_text())
    if x.get(key) is not True:raise SystemExit(f"STOP failed gate: {p}")
    n=x.get("events_checked") if folder.startswith("fast10k") else (
        x.get("usable_checked",0)+x.get("blocked_checked",0))
    if n!=expected: raise SystemExit(f"STOP wrong gate census: {p}, {n}")
    if folder.startswith("k2a") and x["max_absolute_delta_fC"]>1e-5:
        raise SystemExit(f"STOP inaccurate K2A parity: {p}")
    print(f"PASS {folder} ({n} entries)")
meta=json.loads((source.parent/"selection_manifest.json").read_text())
if (meta.get("n_selected")!=10000 or meta.get("schema")!="NA60_PENNING057_ORIGINAL_2M_SOURCE_SELECTION_V1"
        or meta["input_sha256"]!=digest(source)):
    raise SystemExit("STOP original 2M campaign 10k Geant4 selection SHA mismatch")
p=json.loads((root/"fast10k_pilot100_v1/manifest.json").read_text())
q=json.loads((root/"fast10k_pilot100_report_v1/report.json").read_text())
if (p["source_sha256"]!=digest(source) or
    p["lut_json_sha256"]!=digest(lut/"lut.json") or
    p["lut_npz_sha256"]!=digest(lut/"lut.npz") or
    p["ionization_npz_sha256"]!=digest(lut/"ionization.npz") or
    p["events_generated"]!=100 or p["draw"]["mode"]!="cell" or
    q.get("generated")!=100 or q.get("accepted")!=97 or q.get("blocked")!=3):
    raise SystemExit("STOP pilot metadata/model/count mismatch")
print("PASS source integrity and 100-event pilot, same LUT2, same Geant4 selection")
print("FULL 10k remains a preliminary fast-model prediction, not microscopic Garfield truth")
PY
}
case "$MODE" in
check)
  verify_gates
  if [[ -e "$FULL" || -e "$REPORT" || -e "$PLOTS" ]]; then
    echo "INFO: at least one full-run output directory already exists." >&2
    echo "Check carefully before trying run or plot; outputs never overwrite." >&2
  fi
  echo "PASS full 10k preflight"
  ;;
run)
  verify_gates
  [[ ! -e "$FULL" && ! -e "$REPORT" ]] || {
    echo "STOP versioned full output exists; refusing overwrite" >&2; exit 2;
  }
  echo "PRELIMINARY fast model: Geant4 original 10k → empirical Heed → 2100V cell LUT"
  "$V" "$P/fast10k_prepare.py" --source "$SRC" --lut "$LUT" \
       --out "$FULL" --events 10000 --draw cell
  echo "K2A 100ns batch: same previously verified kernel/evaluator (one load)"
  "$BATCH" --kernel "$KERNEL" --manifest "$FULL/k2a_jobs.csv" --out "$FULL/batch.csv"
  "$V" "$P/fast10k_report.py" --prepared "$FULL" --batch "$FULL/batch.csv" --out "$REPORT"
  echo "PASS full preliminary 10k chain: $REPORT/report.md"
  echo "View: explorer.exe \"\$(wslpath -w '$REPORT')\""
  ;;
plot)
  check_file "$FULL/batch.csv"
  check_file "$REPORT/report.json"
  [[ ! -e "$PLOTS" ]] || { echo "STOP plot directory exists; refusing overwrite: $PLOTS" >&2; exit 2; }
  if ! command -v root >/dev/null 2>&1; then
    ROOT_SETUP="$HOME/na6p/install/root/bin/thisroot.sh"
    check_file "$ROOT_SETUP"
    source "$ROOT_SETUP"
  fi
  command -v root >/dev/null 2>&1 || { echo "STOP ROOT not in PATH" >&2; exit 2; }
  mkdir "$PLOTS"
  root -l -b -q "$P/pi_fast10k_root.C(\"$FULL/batch.csv\",\"$PLOTS\")" \
      > "$PLOTS/root.log" 2>&1 || { tail -n 50 "$PLOTS/root.log" >&2; exit 2; }
  check_file "$PLOTS/fast10k_geant4_vs_K2A_100ns.png"
  check_file "$PLOTS/fast10k_histograms.root"
  echo "PASS ATLAS-style preliminary PNG + ROOT only"
  echo "View: explorer.exe \"\$(wslpath -w '$PLOTS/fast10k_geant4_vs_K2A_100ns.png')\""
  ;;
esac
