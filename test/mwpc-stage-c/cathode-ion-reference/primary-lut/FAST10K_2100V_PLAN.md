# NA60+ 2100 V: 10,000-muon fast study, K2A and primary LUT gates

**Status 2026-12-02:** WSL geometry parity PASSED (977/977 archived nonsealed muons), K2A 100 ns batch compilation and numerical parity PASSED (30 usable plus 8 blocked, maximum absolute U/V charge difference 1.4210854715202004e-13 fC). The 100-muon pilot, full 10k source/physical validation and LUT density audit are still pending. No new 2100 V microscopic Garfield 10k campaign has been performed. No sealed events or frozen K2A kernels/criteria are changed. Only ATLAS-style ROOT PNG and ROOT files, never PDFs.

## Scope: do not mix 1800 V and 2100 V data

Existing pi_penning057_original2m_cluster10k_v1.py is a genuine Heed + Garfield 10k campaign at **1800 V**, not 2100 V. Its avalanche results cannot be passed as the new 2100 V reference. Its **original Geant4 source** is reusable. pi_penning057_select_original2m_v1.py already selected 10,000 independent generated J/psi parents (one eligible gas crossing per parent) with SHA-verified manifests from 2M original parents. The selection excludes some large-angle paths (|Δu| > 8 mm, |Δw| > 40 mm); this test does **not** validate arbitrary-angle hadrons.

The planned fast model is

    real Geant4 10k crossings
      → Poisson clusters + empirical Heed multiplicities/offsets (unresolved electron count deficit)
      → existing 2100 V primary LUT (cell, or validated kNN)
      → unchanged K2A ion-only 100 ns strip response.

It is a **PRELIMINARY FAST-MODEL extrapolation**, not 10,000 real Garfield++ microscopic avalanches. The microscopic 929-muon 2100 V source remains the published development reference from a different earlier Geant4 selection.

## Implemented new tools

| Script/file | Function |
|---|---|
| fast10k_prepare.py | Validates 10k selected-Geant4 manifest SHA, reconstructs station anode phase/readout frame, draws primary ionization+LUT, writes new per-event moments and job CSV |
| k2a_batch_100ns.cc | Loads the exact existing K2A kernel once; uses unchanged K2AStripEvaluator, 10 ns samples with 150 ns integration window; sums only [0,100] ns ion charge in U/V; no 7us waveform file per muon |
| k2a_batch_gate.py | MANDATORY parity versus the original 7us K2A at the first 100 ns: 30 nonsealed usable and 8 blocked events; verifies acceptance and Q_U/Q_V to specified tolerances |
| fast10k_frame_gate.py | MANDATORY 2100V station phase, anode patch shift, U/V base-strip and entry/exit geometry parity against all existing nonsealed microscopic event/frame metadata |
| fast10k_report.py | Verifies event/primary/cloud/ion-charge census across preparation and K2A, reports accepted/blocked and mean/RMS; explicitly marks prediction preliminary |
| pi_fast10k_root.C | Two-curve ATLAS-style mean-normalized Geant4 versus fast K2A U+V(100ns); PNG + ROOT file |
| k2a_domain_audit.py | Nonsealed 977-event read-only wire/radius domain and blocked-cloud charge audit; no clipping, no event recovery |
| lut_subsample_audit.py | Training-only 100/250/500/1000 per-cell resampling precision audit of whole primary records; no new Garfield, holdout or sealed access |

**Do not run the 10k stage until the parity gate passes.** The 150 ns K2A window must reproduce precisely the first 100 ns from the existing 7us response. A successful gate validates a numerical optimization, NOT the physical LUT.

## First WSL steps: current K2A domain and batch parity

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git status --short
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

# Provenance from already generated matched Geant4/MIP-chain analysis:
MIP="$(python3 -c 'import json,pathlib; p=pathlib.Path.home()/"na6p/primary_lut_2100_runs/pi_landau_numeric_v1/summary.json"; print(json.loads(p.read_text())["provenance"]["mip_events"])')"
EXTRACT="$(python3 -c 'import json,pathlib; p=pathlib.Path.home()/"na6p/primary_lut_2100_runs/pi_landau_numeric_v1/summary.json"; print(json.loads(p.read_text())["provenance"]["extract"])')"
KERNEL="$(python3 - "$MIP" <<'PY'
import json,pathlib,sys
print(json.loads((pathlib.Path(sys.argv[1]).parent/"mip_chain.json").read_text())["kernel"])
PY
)"

# No ROOT, Garfield, Heed or physics simulation is run here.
"$V" "$P/fast10k_frame_gate.py" --mip-events "$MIP" --extract "$EXTRACT" \
  --out "$R/fast10k_frame_gate_v1"
explorer.exe "$(wslpath -w "$R/fast10k_frame_gate_v1/frame_gate.json")"

python3 "$P/k2a_domain_audit.py" --mip-events "$MIP" --extract "$EXTRACT" \
  --kernel-dir "$KERNEL" --out "$R/k2a_domain_audit_v1"
explorer.exe "$(wslpath -w "$R/k2a_domain_audit_v1/audit.md")"

cmake -S "$P" -B "$R/fast10k_batch_build_v1" \
  -DPRIMARY_LUT_NO_ROOT=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$R/fast10k_batch_build_v1" --target k2a_batch_100ns -j2
BATCH="$R/fast10k_batch_build_v1/k2a_batch_100ns"
python3 "$P/k2a_batch_gate.py" --mip-events "$MIP" --extract "$EXTRACT" \
  --kernel "$KERNEL" --batch-bin "$BATCH" --out "$R/k2a_batch_gate_v1"
explorer.exe "$(wslpath -w "$R/k2a_batch_gate_v1/gate.json")"
~~~

**The archived-geometry frame gate and the batch-vs-7us K2A charge gate must BOTH pass before generating the pilot or 10k sample.** **Any C++ compile, parity, or kernel identity failure stops the 10k execution.** Do not bypass it or change frozen inputs.

## Reuse original 10k source and augmented LUT2

~~~bash
SRC="$HOME/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_penning057_from_original2m_v1/jpsi/native_muon_crossings_input.csv"
if [[ ! -f "$SRC" ]]; then
  find "$HOME/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c" \
    -path '*/jpsi/native_muon_crossings_input.csv' -type f -print
fi
# Locate the augmented 2100 V LUT2, not an 1800 V LUT or inner-training candidate:
python3 - "$R" <<'PY'
import json,pathlib,sys
for p in sorted(pathlib.Path(sys.argv[1]).rglob("lut.json")):
    try:
        j=json.loads(p.read_text())
        if j.get("records_extra",0)>=180000 and j.get("ionization"):
            print(p.parent, "records",j["records"],"extras",j["records_extra"])
    except Exception: pass
PY
~~~

Set LUT to the **exact augmented LUT2 directory** reported above, with source oracle/identity checks already passed. A new ROOT/Geant4 run is not required.

## Pilot 100 muons, then the 10k study

**Recommended one-command pilot (2026-12-02):** use [run_fast10k_pilot.sh](run_fast10k_pilot.sh). It takes the verified LUT2, J/psi 10k Geant4 source, frozen 2100 V kernel and exact previously passed geometry and K2A-100ns gates; stops if a gate fails or an output exists. It runs *only 100 pilot muons*, uses the unchanged K2A evaluator and generates a provenance-checked report (not a microscopic validation). The earlier `fast10k_prepare.py` local-`Path` shadowing error has been fixed before the first pilot.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"
bash "$P/run_fast10k_pilot.sh"
explorer.exe "$(wslpath -w "$R/fast10k_pilot100_report_v1")"
~~~



~~~bash
# Set LUT to the verified path from the previous listing:
# LUT=/absolute/path/to/augmented/2100v/LUT2
test -f "$SRC" && test -f "$LUT/lut.json" && test -f "$LUT/ionization.npz"

# Choose hashed muons across all source chunks (not the first 100 lines):
PILOT="$R/fast10k_pilot100_v1"
"$V" "$P/fast10k_prepare.py" --source "$SRC" --lut "$LUT" \
  --out "$PILOT" --events 100 --draw cell
python3 - "$R/k2a_batch_gate_v1/gate.json" <<'PY'
import json,sys
assert json.load(open(sys.argv[1]))["gate_pass"],"STOP: batch K2A parity failed"
PY
"$BATCH" --kernel "$KERNEL" --manifest "$PILOT/k2a_jobs.csv" \
  --out "$PILOT/batch.csv"
python3 "$P/fast10k_report.py" --prepared "$PILOT" --batch "$PILOT/batch.csv" \
  --out "$R/fast10k_pilot100_report_v1"
explorer.exe "$(wslpath -w "$R/fast10k_pilot100_report_v1/report.md")"
~~~

Review the pilot's K2A domain-coverage and means before full 10k. Do not silently remove blocked events from a detector-efficiency denominator.

~~~bash
FULL="$R/fast10k_jpsi_full_v1"
"$V" "$P/fast10k_prepare.py" --source "$SRC" --lut "$LUT" \
  --out "$FULL" --events 10000 --draw cell
"$BATCH" --kernel "$KERNEL" --manifest "$FULL/k2a_jobs.csv" \
  --out "$FULL/batch.csv"
python3 "$P/fast10k_report.py" --prepared "$FULL" --batch "$FULL/batch.csv" \
  --out "$R/fast10k_jpsi_report_v1"
mkdir "$R/fast10k_jpsi_plots_v1"
root -l -b -q "$P/pi_fast10k_root.C(\"$FULL/batch.csv\",\"$R/fast10k_jpsi_plots_v1\")" \
  > "$R/fast10k_jpsi_plots_v1/root.log" 2>&1
explorer.exe "$(wslpath -w "$R/fast10k_jpsi_plots_v1/fast10k_geant4_vs_K2A_100ns.png")"
explorer.exe "$(wslpath -w "$R/fast10k_jpsi_report_v1/report.md")"
~~~

## K2A extension (high priority, after domain audit)

The existing frozen evaluator ALREADY superposes multiple ion clouds and shifting strip groups. Its real limitations are tabulated collecting wires, effective radius, strip offset and time, plus **event-level refusal** whenever any cloud is invalid. A large cloud count by itself is not a physics reason for rejection.

1. Classify every blocked cloud and its charge, wire, radius, angle, number of illuminated anodes. Do not conflate tiny invalid clouds and physically important out-of-domain clouds. The audit marks candidate tiny charge fractions **without dropping them**.
2. For a versioned K2A-v2 proposal, verify the impact of an explicitly bounded correction on **complete strip waveform and lead-strip/100ns charge**, not merely on charge summation. Retain the original K2A and frozen acceptance test.
3. Validate **interior periodic wire translation** against S0 for wires 0,±1,±2,±3 and 1/2/3/5/8 illuminated anodes; earlier tests found early-time KA basis disagreement even where K0 was accurate. Generate additional wire kernels if necessary, rather than applying an unvalidated translation.
4. Physical chamber fringes and ion space-charge/nonlinear gain saturation are distinct limitations; they cannot be fixed by only extending the linear response table.

## Primary LUT improvement: training data first

**Legacy LUT2 schema note (2026-12-02):** the validated augmented LUT at `/home/stanm/na6p/primary_lut_2100_runs/lut_20261130T190842Z` has 224,989 records, including 185,825 additional single-primary records, but its pre-v2.2 `lut.npz` does **not** store `rec_extra`. The original [primary_lut.py](primary_lut.py) already has a guarded fallback using the event-ID sort order. [lut_subsample_audit.py](lut_subsample_audit.py) now uses that same provenance-checked inference, reports how record sources were identified and retains unknown status rather than inventing a per-source split. It never edits the LUT. Synthetic tests: `tests/test_lut_subsample_audit.py`. Initial audit failed before output creation due to that schema mismatch; no LUT physics error was established.



Current paired-development differences include same-cluster delay RMS (true about 3.245 ns; LUT2 cell about 3.772 ns), too-broad r_eff tail, charge-weighted event asymmetry bias and about 12% fewer retained primary electrons with the approximate Heed generator.

The new diagnostic performs repeated **complete-record** draws of 100/250/500/1000 per cell from the existing LUT2. It measures numerical sampling precision, not microscopic predictive accuracy.

~~~bash
"$V" "$P/lut_subsample_audit.py" --lut "$LUT" \
  --out "$R/lut2_density100_250_500_1000_v1"
explorer.exe "$(wslpath -w "$R/lut2_density100_250_500_1000_v1/sampling_precision.csv")"
find "$R" \( -name diagnose.json -o -name select_k.json -o -name validate_fast.json \) -type f -print
~~~

Then review the **existing train-only tune-k and kNN reports**. Spatial conditioning should improve delay residuals without excessive reuse of individual source records for nearby electrons. Diagnose r_eff conditional on start position, charge and source; diagnose joint charge-A, not only A marginal. No radial clipping, gain correction to hide an ionization deficit, or Garfield regeneration without evidence of a real phase-space hole. The inspected 202-event holdout is now developmental; do not inspect sealed 20 events.

## Post-pilot execution update (2026-12-02)

The **100-muon fast-cell/LUT2/K2A pilot completed**: 97 accepted, 3 radius-grid rejected. Mean all-event Geant4 Edep 1.3042 keV (RMS 0.86968), mean fast primaries 50.87 (RMS 50.502), and among 97 accepted mean Qav 294.23 fC (RMS 299.68) and mean U+V ion-only 100 ns charge 63.198 fC (RMS 68.576). Ratio of means 21.48%, close to microscopic 21.23%. This does **not** validate the broad charge distribution: accepted Geant4 Edep RMS/mean 0.665, versus K2A-100ns RMS/mean 1.085; use 10k and stage-decomposition before attributing the discrepancy.

The actual 133-event training-only `tune_k_20261130T202418Z/select_k.json` selected **cell** using the original prespecified timing/KS rule: cell z=-0.662, kNN20=-1.902, kNN50=-2.771, kNN100=-1.907. Retain cell for the 10k control and treat alternate conditional samplers as independent physics-development models, with no sealed-data tuning.

**Preferred full-sample wrapper**: [run_fast10k_full.sh](run_fast10k_full.sh) has separate `check`, `run` and `plot` modes. `check` verifies the exact source CSV SHA, both numerical gates, the selected LUT's SHA and the completed 100-pilot census. `run` first validates all 10k source geometries, then prepares the 10k fast cloud moments, verifies exact event and cloud SHA parity with the first 100 pilot events, evaluates 100 ns K2A, verifies all 100 shared U/V charges and statuses again, then writes a versioned sample report. `plot` creates a **PNG + ROOT histograms only**; it never overwrites an output folder.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

bash "$P/run_fast10k_full.sh" check
bash "$P/run_fast10k_full.sh" run
bash "$P/run_fast10k_full.sh" plot
explorer.exe "$(wslpath -w "$R/fast10k_jpsi_plots_v1/fast10k_geant4_vs_K2A_100ns.png")"
explorer.exe "$(wslpath -w "$R/fast10k_jpsi_report_v1")"

# Physics diagnosis of which stage broadens the charge:
"$V" "$P/fast10k_variance_audit.py" \
  --prepared "$R/fast10k_jpsi_full_v1" \
  --batch "$R/fast10k_jpsi_full_v1/batch.csv" \
  --out "$R/fast10k_jpsi_variance_v1"
explorer.exe "$(wslpath -w "$R/fast10k_jpsi_variance_v1/stage_variance.md")"

# Read-only K2A-v2a radius-only charge budget. No event is recovered.
python3 "$P/k2a_radius_charge_budget.py" \
  --audit "$R/k2a_domain_audit_v1" \
  --out "$R/k2a_radius_budget_v1"
explorer.exe "$(wslpath -w "$R/k2a_radius_budget_v1/budget.md")"
~~~

The interpretation and actual numerical comparison are preserved in [FAST10K_PILOT_AND_KNN_DECISION_20261202.md](FAST10K_PILOT_AND_KNN_DECISION_20261202.md). The validation rules for a future radius-extended waveform kernel and an improved *position-conditioned* primary LUT remain separate tasks.

## Acceptance gates

| Gate | State |
|---|---|
| Original matched 929 Geant4→Heed→Garfield(2100V)→K2A | already reproduced in ROOT |
| 10k native Geant4 selected input | existing verified campaign selection |
| 2100V fast geometry parity vs frozen real 977 frames | **PASS** (977/977) |
| K2A short-window parity against 7us | **PASS** on 30 usable + 8 blocked nonsealed events; maximum U/V difference 1.42e-13 fC |
| 100 fast-muon pilot + domain rate | **pending** |
| 10k fast chain + ATLAS PNG | **pending**, clearly preliminary |
| K2A-v2 extended interior response | **not yet implemented**: needs S0 validation |
| LUT2 density/kNN/ionization corrective analysis | **pending**: use existing validated train/dev separation |

All scripts refuse to overwrite previously created output directories. No existing physics archive or frozen kernel is modified.
