#!/usr/bin/env bash
# Approved 100-muon preliminary fast-chain PILOT, with prerequisite gates.
# Reads frozen, already verified inputs; leaves all previous outputs untouched.
# Never processes sealed events and never reruns Geant4/Heed/Garfield++.
# Invoke via: bash test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_fast10k_pilot.sh
set -euo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
SRC="$HOME/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_penning057_from_original2m_v1/jpsi/native_muon_crossings_input.csv"
LUT="$R/lut_20261130T190842Z"
KERNEL="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
BATCH="$R/fast10k_batch_build_v1/k2a_batch_100ns"
PILOT="$R/fast10k_pilot100_v1"
REPORT="$R/fast10k_pilot100_report_v1"
for f in "$V" "$SRC" "$LUT/lut.json" "$LUT/lut.npz" "$LUT/ionization.npz" "$BATCH" "$P/fast10k_prepare.py"; do
  if [[ ! -f "$f" ]]; then echo "STOP: missing prerequisite: $f" >&2; exit 2; fi
done
if [[ -e "$PILOT" || -e "$REPORT" ]]; then
  echo "STOP: versioned output already exists; refusing overwrite: $PILOT or $REPORT" >&2
  exit 2
fi
"$V" - "$R" <<'PY'
import json, pathlib, sys
root=pathlib.Path(sys.argv[1])
for folder,file,key,n in [
    ("fast10k_frame_gate_v1","frame_gate.json","pass",977),
    ("k2a_batch_gate_v2","gate.json","gate_pass",None)
]:
    path=root/folder/file
    if not path.is_file(): raise SystemExit("STOP missing passed gate: "+str(path))
    report=json.loads(path.read_text())
    if report.get(key) is not True: raise SystemExit("STOP gate failed: "+str(path))
    if n is not None and report.get("events_checked")!=n:
        raise SystemExit("STOP frame gate wrong event census")
    if folder.startswith("k2a") and not (report.get("usable_checked")==30 and report.get("blocked_checked")==8
                                         and report.get("max_absolute_delta_fC",1e30)<1e-5):
        raise SystemExit("STOP batch gate event census/accuracy mismatch")
    print("PASS",folder,file)
PY
echo "=== PREPARING PRELIMINARY 100-MUON FAST MODEL ==="
"$V" "$P/fast10k_prepare.py" \
  --source "$SRC" --lut "$LUT" --out "$PILOT" --events 100 --draw cell
echo "=== BATCH K2A 100 NS (UNCHANGED KERNEL/PHYSICS) ==="
"$BATCH" --kernel "$KERNEL" --manifest "$PILOT/k2a_jobs.csv" --out "$PILOT/batch.csv"
echo "=== VERIFYING MATCHED MOMENTS / CHARGE / BLOCKED CENSUS ==="
"$V" "$P/fast10k_report.py" --prepared "$PILOT" \
  --batch "$PILOT/batch.csv" --out "$REPORT"
echo "PRELIMINARY PILOT COMPLETED. THIS IS NOT A 2100V MICROSCOPIC GARFIELD VALIDATION."
echo "Open in Explorer:"
printf '  explorer.exe "$(wslpath -w "%s")"\n' "$REPORT"
printf '  explorer.exe "$(wslpath -w "%s")"\n' "$PILOT"
