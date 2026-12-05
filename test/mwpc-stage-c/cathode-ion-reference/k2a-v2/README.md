# NA60+ K2A-v2: versioned response development

**New-chat entry point (2026-12-05):** [PROJECT_MANIFEST.md](PROJECT_MANIFEST.md) is the master navigation map. Follow its mandatory reading list and latest CURRENT_HANDOVER rather than relying on historical status snapshots in this README.

**Checkpoint 2026-12-02. K2A-v2a C++ tests and 977-event replay PASSED on WSL; 46 experimental radius proposals remain NOT PHYSICS VALIDATED. Seven-wire K2A-v2b Green and harmonic kernels are now built; old-grid kernel overlap passed at 8.35657e-08 maximum relative difference. Five development S0/Green/K2A waveforms were produced; the final report comparator needs its first rerun with corrected time-column label handling. S0 physics agreement is NOT YET ESTABLISHED.** No frozen K2A, S-ladder kernel, Garfield archive, LUT2 or sealed event is modified.

## Two different problems

**v2a — tiny radius-grid outliers.** In the 977-muon microscopic 2100 V reference, 929 were K2A usable, 46 blocked principally because of tiny out-of-grid effective-radius clouds, and two due to substantial unsupported-wire charge. The current kernel covers wires -1,0,+1 and effective radius 15.0001–135.246 µm.

**v2b — additional collecting wires.** New kernel data and S0 waveform validation are needed for wires ±2, ±3 and beyond, especially high-angle/higher-multiplicity tracks. A new particle-specific summation algorithm is NOT necessary: the existing K2AStrip evaluator already reads arbitrary wire axes and linearly superposes clouds. Its existing reference kernel is the restriction, as are upstream nonlinear avalanche assumptions.

The 10k fast J/ψ-muon study has 9549/10000 K2A-domain-usable muons; 422 radius-only, 21 wire-only and 8 mixed domain failures. These are not experimental hit inefficiencies. WSL v2a replay reproduced all 929 original v1-accepted signals to max 2.27374e-13 fC, flagged **46 experimental radius-only proposals** (no recalculated strip shifts), and kept two unsupported-wire events blocked. The separate wire inventory found two of 977 microscopic and 29 of 10000 fast-model muons on wires outside ±1, and **none outside ±3**. These muon-only datasets do not establish high-angle hadron coverage.

## The implemented v2a experiment

[K2AV2.hh](K2AV2.hh) wraps the UNMODIFIED [K2AStripEvaluator.hh](../k2a-inline/K2AStripEvaluator.hh).

1. An already K2A-usable event produces its **byte-identical v1 response**, in every mode.
2. Existing blocked events stay blocked by default. Only an explicit research switch enables an *experimental proposal*.
3. Proposed omission requires **radius-only** blocking and both study budgets: missing ion charge / total positive-ion birth charge <= 1e-5; and conditional integrated two-plane charge budget 2Q_missing <= 0.010 fC.
4. Every in-domain cloud is retained; original FULL-event per-primary U/V strip recentering is preserved. If a reduced-source recomputation changes a strip shift, the proposal is rejected.
5. Unsupported wires, strip-coordinate failures, invalid moments, large omitted charge and every other domain violation remain rejected.
6. A proposed waveform is labelled **EXPERIMENTAL_RADIUS_NOT_VALIDATED**. This is NOT a physically validated K2A prediction, new efficiency or approved replacement.

The conditional bound concerns cumulative electrode-summed charge under ideal weighting-potential assumptions, NOT instantaneous current, individual-strip relative errors, shaped voltage, trigger threshold, time or hit position. These need direct S0/extended-radius response comparisons before any production use.

## First WSL run: compile, prove v1 identity and replay 977 nonsealed muons

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"

# CMake rootless build; real archived source + synthetic tests, no new physics:
bash "$P/run_v2a.sh" check

# Complete 977-event exact-v1 versus research-proposal scan:
bash "$P/run_v2a.sh" run v1

cat "$R/k2a_v2a_v1/comparison/summary.md"
explorer.exe "$(wslpath -w "$R/k2a_v2a_v1")"
~~~

Do NOT bypass a failed check. Reruns need a new tag (run v2 etc.), never overwrite previous results. The runner requires the already-passed 977 geometry and 38-event K2A numerical parity gates and refuses unknown/sealed archive slots.

## K2A-v2b: plan new wire kernels using actual source occupancy

~~~bash
python3 "$P/wire_inventory.py" \
  --mip-events "$R/mip_chain_20261201T175528Z/mip_events.csv" \
  --extract "$R/extract_20261129T205739Z/events" \
  --fast-events "$R/fast10k_jpsi_full_v1/events.csv" \
  --fast-moments "$R/fast10k_jpsi_full_v1/moments" \
  --kernel-dir "$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5" \
  --out "$R/k2a_v2b_wire_inventory_v1"

cat "$R/k2a_v2b_wire_inventory_v1/inventory.md"
~~~

The source inventory is 977 existing nonsealed microscopic and 10k already-generated *preliminary* fast-model J/ψ muons. These do NOT establish acceptance of arbitrary hadrons or large-angle tracks.

## v2b: plan and build a new physically transported seven-wire Green kernel

The standalone [v2b_grid_plan.py](v2b_grid_plan.py) performs a no-physics scan of exactly the existing 977 microscopic and 10,000 fast-model nonsealed moments plus the **full ion-birth radii** from the existing independently prepared S0 development exports. It retains every original kernel radius node, D coordinate and time/angle axis, and extends radius only if an observed cloud or S0 individual ion requires it. It plans a symmetric −3,−2,−1,0,+1,+2,+3 wire axis, predicts Green/K memory and disk consumption, and rejects unsupported physical radii beyond the original nine-wire model's generator domain.

The [run_v2b.sh](run_v2b.sh) tool has two explicitly separate, versioned stages:

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"

# Synthetic-only preflight regression (no transport or kernel builds):
"$HOME/na6p/venvs/mwpc-viz-isolated/bin/python" -m unittest discover \
  -s "$P/tests" -p 'test_v2b_*.py' -v

# ONLY a read-only preflight; requires existing nonsealed S0 full-ion exports.
bash "$P/run_v2b.sh" plan v1
cat "$R/k2a_v2b_grid_plan_v1/grid_plan.md"
~~~

**Review the radius maximum, 7-wire table memory/disk estimates and S0 source selection first.** The second command actually runs the original P3 single-ion RKF transport generator, applies the frozen spectral weighting LUT, compresses a new K2A harmonic kernel and checks every original common-wire/common-radius K0/Kc/Ks/KA row for numerical consistency. Nothing overwrites original kernel outputs. This step is resource-intensive:

~~~bash
# Only after successful, reviewed plan and frozen T-ladder dependency setup:
# source ~/t_ladder_deps.env     # run_v2b.sh sources it automatically if present
bash "$P/run_v2b.sh" build v1

cat "$R/k2a_v2b_green_kernel_v1/S0_green_closure_report/waveform_comparison.md"
cat "$R/k2a_v2b_green_kernel_v1/S0_k2a_waveform_report/waveform_comparison.md"
~~~

First the existing S-ladder G method checks **full individual-ion Green transport versus S0**, including an automatic hard 7 µs plane-charge/polarity/leading-strip consistency gate. Only then are the separately **S0 versus new K2A-v2b** U/V waveforms compared on the same nonsealed development ion starts, with full signed waveform relative L2, per-strip and plane 100/500 ns integrated charge, leading strip and charge centroids. This is a descriptive comparison, **not an automatic physics PASS**. Shaped pulse, threshold/timing, reconstruction and larger-angle/multitrack validation require subsequent checks. Do not promote the new kernel for production merely because it covers ±3 collecting wires or reproduces old K rows.

The current original local nine-wire analytic patch is physically distinct from an arbitrary full chamber; the seven-wire kernel is valid only after closure in its actual field/weighting geometry.

## WSL shared-library preflight fix (2026-12-02)

The user's v2b grid `plan v1` and all five synthetic tests **PASSED**. The plan requires 7 collecting wires, 23 radial nodes, 11,592 frozen Green ion starts, and approximately 2.30 GiB for the Green and compact harmonic arrays. It includes five pre-existing nonsealed S0 full-ion development sources. The attempted `build v1` **FAILED BEFORE ANY PHYSICS** while the executable loader reported `libHeed.so: cannot open shared object file`. Its versioned `k2a_v2b_green_kernel_v1` folder is therefore an incomplete failed attempt; **do not overwrite, delete or interpret it as a computed kernel**. The S0 comparison reports do not exist.

The runner now sources the verified ROOT runtime when needed, accepts the matching Garfield++ runtime directory via `MWPC_GARFIELD_LIB_DIR` (or `GARFIELD_HOME` if it contains the correct library), and **checks every `ldd` shared-library dependency plus the executable's own usage identity before creating any outputs**. A new no-output `check` mode is available. Use the exact build-linked Garfield++ installation—not whichever `libHeed.so` happens to be found first.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"

# Test the existing v1 PLAN without touching failed v1 output:
bash "$P/run_v2b.sh" check v1

# If check reports libHeed.so missing, locate the matching installation:
find "$HOME/na6p" -name libHeed.so -print 2>/dev/null
grep -E '^(Garfield_DIR|Garfield_LIBRARY_DIR):' "$HOME/na6p/build-spatial/CMakeCache.txt" || true

# Replace with the ACTUAL directory containing the matching libHeed.so:
# export MWPC_GARFIELD_LIB_DIR=/full/path/to/matching/garfield/lib
# bash "$P/run_v2b.sh" check v1

# Following PASS and review of memory/disk/physical radius plan, use a NEW tag:
bash "$P/run_v2b.sh" plan v2
bash "$P/run_v2b.sh" check v2
bash "$P/run_v2b.sh" build v2

# After a successful build:
cat "$R/k2a_v2b_green_kernel_v2/S0_green_closure_report/waveform_comparison.md"
cat "$R/k2a_v2b_green_kernel_v2/S0_k2a_waveform_report/waveform_comparison.md"
~~~

The runtime failure says nothing about K2A physics. Neither the seven-wire Green transport nor the original-grid numerical regression nor the S0 physics validation has been executed yet.

## WSL SciPy failure and restart from sealed Green paths (2026-12-02)

The user-run `plan v2` and runtime `check v2` **PASSED**, and the complete physical Green ion-path generation on the seven-wire grid **completed**. The subsequent `s_green_table.py` failed *at import time*, before creating the Green weighting output, because the fixed `$HOME/na6p/venvs/mwpc-viz-isolated/bin/python` does not include `scipy`; the frozen weighting-field dependency imports `scipy.special.k0`. This is an environment error, not Green transport or K2A physics failure.

Do **not** delete or overwrite `$R/k2a_v2b_green_kernel_v2`: it already contains the expensive 11,592 original Green ion trajectories and matching sealed source provenance. `run_v2b.sh` now checks all SciPy and frozen numerical-weighting imports in its output-free `check` mode and adds a guarded **`resume`** mode. The resume verifies the SHA256 of the original transport binary, mobility table, spectral LUT, original K2A kernel and exact v2 plan; validates the sealed `green_paths` row/vertex census and wire/radius axes, and refuses existing Green/kernel/physics products. It then skips ion transport entirely, building the weighting table and proceeding through frozen-kernel overlap and independent S0 comparisons. It writes `python_environment.json` with the NumPy, SciPy and interpreter versions. It does not modify any original physics inputs.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

# Install only in the same isolated interpreter used by the frozen workflow:
"$V" -m pip install scipy
"$V" -c "import numpy,scipy; from scipy.special import k0; print(numpy.__version__,scipy.__version__)"

# This must check C++ Garfield++/ROOT libraries AND Python SciPy/frozen weighting imports:
bash "$P/run_v2b.sh" check v2

# RESUME original v2 physical grid; do not repeat 11,592 RKF ion paths:
bash "$P/run_v2b.sh" resume v2

# AFTER a complete success:
cat "$R/k2a_v2b_green_kernel_v2/S0_green_closure_report/waveform_comparison.md"
cat "$R/k2a_v2b_green_kernel_v2/S0_k2a_waveform_report/waveform_comparison.md"
~~~

If `pip` is missing or SciPy requires an incompatible NumPy version, inspect the venv first; do not use `sudo pip` or mix system Python paths. If resume stops, inspect the new stage log; subsequent partial Green/kernel outputs are retained for investigation rather than overwritten. A successful `resume` is still **only a kernel generation and S0 diagnostic checkpoint**, not production approval.

## Completed seven-wire build; report-only comparison recovery

The user's WSL execution of `bash "$P/run_v2b.sh" resume v2` successfully used the previously sealed Green paths (11,592 starts, 14,579,239 vertices), built the complete seven-wire Green weighting table and K0/Kc/Ks/KA harmonic kernel, and PASSED the **original wire/radius grid overlap regression** at maximum peak-normalized difference `8.356572264419662e-08` on the original three wires and 14 radii. Five development muons (`muon_0000`, `muon_0444`, `muon_0711`, `muon_0858`, `muon_0873`) generated both ion-by-ion Green and compact K2A candidate waveforms using the same frozen S0 reference.

The final, **read-only S0 comparison script** originally failed with `S0 and K2A waveform channels/time grid differ`. Code inspection revealed an overly strict combined test requiring the *first CSV column's label* to match, although the physics writer explicitly outputs `time_center_ns` and the frozen S0 may name the time coordinate differently. The revised [v2b_waveform_compare.py](v2b_waveform_compare.py) verifies the exact physical U/V strip channel set, correctly reorders equivalent strip channels, and requires equal numeric time arrays within 1e-10 ns, **without shifting/resampling time points**. It explicitly rejects genuine timing offsets, missing channels, mismatched lengths, or inconsistent bin centers. Added synthetic tests for header/column-order differences and real mismatches.

Do not regenerate the 11,592 trajectories, Green table, kernel or five waveform predictions. After fetching the new commit, use the new guarded **report-only mode**:

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_*.py' -v
bash "$P/run_v2b.sh" report v2

cat "$R/k2a_v2b_green_kernel_v2/S0_green_closure_report/waveform_comparison.md"
cat "$R/k2a_v2b_green_kernel_v2/S0_k2a_waveform_report/waveform_comparison.md"
~~~

A successful report is **descriptive**, not a physics acceptance certificate; full-waveform Green-versus-S0 closure and K2A-versus-S0 discrepancy limits must be assessed. If the failure was not solely a header naming difference, the corrected comparator now identifies which physical grid or channel constraint failed and reports the actual timestamps and dimensions without modifying any waveform.

## S0 100us versus seven-wire-model 7us comparison fix

The new S0 comparison failure reported **10000 reference time bins versus 700 synthesized bins**, where both use 10ns. This is intentional, not a scientific mismatch: the frozen S0 extends to **100 us**, whereas the new Green/K2A simulations cover **7 us**. The model is to be compared on **all 700 model bins versus exactly the first 700 S0 bins**. No extrapolation or zero-padding of a reference/model tail is permitted.

The updated [v2b_waveform_compare.py](v2b_waveform_compare.py) now fails if S0 is shorter than the model, if numerical time stamps disagree within the common window, if strip channels differ, or if the samples are not 10ns bin centers. The read-only metadata preserves `S0_total_time_bins=10000`, `candidate_total_time_bins=700`, `S0_tail_bins_excluded=9300`, and `comparison_window_ns=[0,7000]`. The "full waveform" relative L2 now explicitly means **all bins in the shared model window**, not the original entire 100us S0 reference. All 100/500ns integrated-charge differences are computed on the identical time/strip subset.

Three additional regression tests use the real 10,000-versus-700 sample lengths, reject a genuine within-window time-coordinate error and reject insufficient S0 reference coverage. The report-only runner now validates all five G and all five K2A comparisons with `--check-only` first, before creating either output report folder. The sealed 11,592 ion paths, 2.3GiB Green and harmonic kernel, and five precomputed candidate waveforms are **never rerun**.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_*.py' -v
bash "$P/run_v2b.sh" report v2

cat "$R/k2a_v2b_green_kernel_v2/S0_green_closure_report/waveform_comparison.md"
cat "$R/k2a_v2b_green_kernel_v2/S0_k2a_waveform_report/waveform_comparison.md"
~~~

These descriptive S0 comparisons must still be evaluated for physical accuracy; the existence of a comparison report is not S0 validation, and neither charge/timing tolerances nor high-angle/multiple-track domain coverage are automatically established by the original three-wire overlap test.

## First full seven-wire S0 waveform results — successful five-muon diagnostic

The user ran the corrected report-only comparison against five independently prepared nonsealed S0 ion-only waveforms. **Every modeled bin from 0–7000ns was compared to the exact S0 prefix**, with later S0 (7–100us) excluded. Source: `$R/k2a_v2b_green_kernel_v2/S0_green_closure_report/waveform_comparison.md` and `S0_k2a_waveform_report/waveform_comparison.md`.

- Physical ion-by-ion G interpolation versus S0: relative waveform L2 **0.002138–0.003043** (0.214–0.304%), maximum absolute 100ns U/V-plane integrated charge error **0.012605 fC**.
- Compact cloud K2A harmonic approximation versus S0: relative waveform L2 **0.004392–0.005307** (0.439–0.531%), maximum absolute 100ns U/V-plane charge error **0.14892 fC**.
- All ten K2A 100ns signed U/V charge differences are negative (an apparent small systematic low bias); original G differences are positive on these ten comparisons. Physics cause is not established, and absolute errors alone do not establish *relative* per-event accuracy.
- Five cases alone do **not** prove that these small errors apply on ±2/±3 or the extended r>135µm domain. No shaped electronics, timing, multi-track or high-ionization benchmark exists yet.

Therefore the immediate next step is to quantify **S0 domain coverage**, per-strip and 100/500ns relative charge errors, and old-versus-new K2A acceptance before approving any extended-region predictions.

A new [v2b_validation_summary.py](v2b_validation_summary.py) and [run_v2b_coverage.sh](run_v2b_coverage.sh) provide explicit **three nonoverwriting stages**, requiring a physically constructed 7-wire kernel and a passed old-grid numerical overlap regression. Both frozen K2A and LUT are unchanged:

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"

# 1. No physics runs: use already completed five S0 reports and exact
# per-ion S0 wire/radius bounds to reveal whether EXTENDED regions were tested.
bash "$P/run_v2b_coverage.sh" s0 v1
cat "$R/k2a_v2b_S0_summary_v1/summary.md"

# 2. On the fixed 977 NONSEALED original microscopic muons, the existing
# K2A C++ batch evaluator uses the NEW kernel, once. Compare its first 100ns
# against the original exact 929 events and v2a's 46 omission proposals.
bash "$P/run_v2b_coverage.sh" micro v1
cat "$R/k2a_v2b_micro_v1/comparison/summary.md"

# 3. After reviewing micro and S0, optional fast-model 10k re-evaluation:
bash "$P/run_v2b_coverage.sh" fast v1
cat "$R/k2a_v2b_fast_v1/comparison/summary.md"
~~~

The S0 and 977 scripts are source-committed and **have not yet been executed in WSL**, so no future acceptance counts are asserted. These comparisons establish numerical coverage and stability on the old domain; **newly supported wires/radii still need independent S0 validation at those locations**. A recovered numerical event is not a measured hit.

## Immediate next gate: independent real-archive S0 on the two newly supported wires

**Source committed, NOT YET RUN IN WSL as of 2026-12-02.** [run_v2b_target_s0.sh](run_v2b_target_s0.sh) uses the original immutable `primary_lut_extract` 977-nonsealed `batch.json` archive provenance to select **`muon_0599` and `muon_0664`**, which were the *only* two original 977 muons rejected for `WIRE_NOT_IN_KERNEL` (no radius status). [v2b_target_s0.py](v2b_target_s0.py) checks IDs, MIP status, archive/checksum identity and sealed slot exclusion. It records the charge fraction genuinely carried on collecting wires outside ±1, not simply the number of cloud rows.

There are **two independent S0 references** from each previously archived 2100 V ROOT ion-birth record, with **zero new Heed/Garfield avalanches**:

1. `S0_raw`: the exact archived ion birth times and newly drifted individual ion paths using the original frozen ion transport and spectral weighting-field replay. This is the underlying physically timed reference.
2. `S0_cloud`: the **same spatial ion paths and charges**, with each entire individual-ion trajectory translated in time so every ion from the same `(primary, collecting wire)` has exactly the original archived cloud mean time. [v2b_cloud_time_reference.py](v2b_cloud_time_reference.py) verifies original cloud census/charge/time before any output; [v2b_target_moment_gate.py](v2b_target_moment_gate.py) independently recreates and compares all **K2A input moments**, correctly excluding `t_rms_ns`, which the timing-collapse deliberately changes.

This separates **physics error of K2A's cloud-time collapse** (S0_cloud versus raw S0) from **spatial response and harmonic approximation errors** (Green/K2A versus cloud-aligned S0). Do not compare the raw S0 waveform against a cloud-collapsed K2A and attribute the whole difference to its seven-wire spatial response.

The analyzer checks each actual individual ion's birth `(wire, r)` against **both** old and new Green axes. In the event of any full-ion birth outside the new 7-wire physical Green grid, it **does not interpolate/extrapolate G**, but still compares the all-cloud seven-wire K2A response with independent S0 and flags the unmet Green closure. The same original source cloud moments are used for K2A as in the previous 977-vs-7-wire numerical-domain study. A successful match of source moments and physical waveforms is an S0 *diagnostic*, not a calibrated VMM discriminator or final finite-detector model approval.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
export MWPC_GARFIELD_LIB_DIR="$HOME/na6p/install/garfieldpp/lib"

# Purely synthetic safeguards, no physical simulation:
"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_target_*.py' -v

# PLAN does not drift, transport or replay any ion:
bash "$P/run_v2b_target_s0.sh" plan v1
cat "$R/k2a_v2b_S0_target_plan_v1/target_plan.md"

# FIRST REAL PHYSICS STAGE: reuse exact archive ions and export independent
# 100us S0_raw and S0_cloud, then enforce original K2A moment parity.
bash "$P/run_v2b_target_s0.sh" prepare v1

# Analyze K2A vs S0_cloud, ion-by-ion Green vs S0_cloud where covered,
# and S0_cloud vs fully timed S0_raw, without modifying any original kernel.
bash "$P/run_v2b_target_s0.sh" analyze v1
cat "$R/k2a_v2b_S0_target_analysis_v1/report/results.md"
~~~

The optional *provisional* electronics sensitivity comparison (only after the ion-only S0 report) is:

~~~bash
bash "$P/run_v2b_target_s0.sh" shape v1
cat "$R/k2a_v2b_S0_target_shaping_v1/t_ladder_summary.txt"
~~~

`shape` uses the existing CR-RC³ placeholder at Tp=100,200ns, 1ns numerical interpolation, and S0-relative threshold *fractions*. **NOT the calibrated VMM3a shaper/gain/threshold.** This stage is independent of later realistic VMM dead time/FIFO/ROC modeling. If a stage fails, preserve that output and choose a new version tag, e.g. `prepare v2 v1` (reuse plan v1), `analyze v2 v1` (reuse preparation v1).

See [NA60_VMM3A_READOUT_CONTRACT_20261202.md](NA60_VMM3A_READOUT_CONTRACT_20261202.md) for the actual readout specification extracted from `SPSC-P-373.pdf` §2.4.6 and the August 2026 `New_chamber_design(1).pdf`. Proposal features: **64-channel VMM3a, continuous discriminator mode, 10-bit peak and 8-bit ToA digitization, 40MHz global timing, per-channel ~240ns dead time and 4-deep FIFO, ROC/MRU readout chain.** No final peaking time, noise, gain or threshold is established by those documents. The 2026 memo favors two-sided 1.7mm MuTr strips, with station-dependent multiplexing choices still under discussion.

## 2026-12-02: real S0 outer-wire replay blocked by frozen LUT strip-phase window

**User-run result, not a physical K2A rejection.** `bash "$P/run_v2b_target_s0.sh" prepare v1` verified both archived nonsealed sources, exact pinned exporter/mobility/LUT/replay hashes, and completed physical ion transport of the existing `muon_0599` birth records. The saved exporter source comprises **96,000 individual ion rows**, and the frozen Python `S0_raw` weighting replay stopped while processing row approximately 35,072/96,000. The frozen module raised `ValueError("query outside declared strip phase range")` from `WeightingLUT.upper`. This checks **|eta| ≤ 12 mm**, not the ion's radial or collecting-wire kernel support. The original 11-strip (±5) S0 replay window may exceed that limit when an ion path reaches larger transverse wire positions, even though the seven-wire K2A kernel was built entirely within the allowed spectral LUT domain.

**Do not rerun `prepare v1` or delete its partial output.** The original `$R/k2a_v2b_S0_target_prep_v1/muon_0599/frozen_export` is the expensive and completed ion-path calculation; later S0 waveform replay failed before producing valid results. `muon_0664` was not yet prepared. No new-domain S0 comparison or VMM study was completed. Neither the previous 977/977 and 10k/10k K2A numerical acceptance nor the five original-domain S0 comparisons is changed.

A read-only **phase boundary and cathode-landing audit** now examines exactly the saved ion paths without any weighting-potential queries. For both U and V it computes extrema of `eta_U = D_U - 1.7*(offset+shift_U) - 0.1*u` and `eta_V = D_V - 1.7*(offset+shift_V) + 0.1*u` over every drift path. It enumerates physical 11/9/7/5-strip windows, integer strip-origin translations, and whether each actual ion's landing electrode remains included. Shifting strip origin is equivalent only when **both the longitudinal strip coordinate and the absolute readout channel names** are translated by the same integer number of pitches; no shift is applied by the audit. A safe phase window alone does *not* guarantee coverage of the broader K2A output channel union. No clipping, dropping channels, interpolating outside the LUT, or unverified periodic wrapping is allowed.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_phase_audit.py' -v
bash "$P/run_v2b_target_s0.sh" phase-audit v1
cat "$R/k2a_v2b_S0_phase_audit_v1/muon_0599.md"
~~~

Only after reviewing that actual source-domain report should we choose between an exact recentered absolute strip window or a new, independently validated wider-phase weighting reference. If neither covers the full relevant U/V readout, **stop** rather than silently zero uncomputed channels. The prepared raw true-ion path is preserved for either approach.

**Electronics deferred by user request:** first finalize the K2A model and physical new-domain S0 reference. Do not run the optional `shape` mode or implement VMM hit thresholds until the K2A physics gate is settled. [The VMM3a source requirements](NA60_VMM3A_READOUT_CONTRACT_20261202.md) remain documentation for later work.

## 2026-12-02: exact phase-safe 96,000-ion S0 recovery — U shifted −2 strips

**Actual user WSL audit**, not simulated validation:

- Frozen original `muon_0599` contains **96,000 true individual-ion RKF paths**, already completed and saved under `$R/k2a_v2b_S0_target_prep_v1/muon_0599/frozen_export`. The original frozen S0 weighting replay failed after ~35,072 rows solely because its fixed U readout window passed outside the spectral LUT's **|eta|≤12mm** declared phase range.
- The centered 11-strip U window requires **max |eta_U|=13.9060373mm**, with 56,323/96,000 individual ion paths affected, containing **57.705293%** of the frozen ion-birth charge by weight. Original V window requires **max |eta_V|=10.9421502mm**, all within range.
- The exhaustive read-only source audit found **two complete 11-strip, phase-safe AND cathode-landing-complete windows**: physical strip origin shifts **(U=-2,V=0)** or **(U=-2,V=-1)**. The first choice preserves all 11 original V strips and retains **9/11 physical U strips** common to original K2A (U [-5,+3] relative to original strip base). It also measures S0-only U [-7,-6] and K2A-only U [+4,+5], which must NEVER be silently equated.
- Thus the frozen LUT **can** compute a source-true S0 reference for the recentered U/V readout without enlarging the physical potential table, but it cannot validate the original full centered 11+11 channel set with this original LUT. This is **ROI-limited physical validation** unless excluded edges are subsequently shown negligible or independently modeled.

[v2b_s0_recenter.py](v2b_s0_recenter.py) `plan` checks the real phase-safe window, original archived true-ion source and its SHA256, source moments and kernel D axes on every shared absolute strip before creating a new versioned plan. Its `reframe` implementation applies the physical gauge/strip-origin translation **in separate output files only**:

`base_U' = base_U - 2`, `D_U' = D_U + 3.4 mm`; V unchanged. The exact physical weighting request `w = D_U' - 1.7 j` equals `D_U - 1.7 (j-2)`. It changes neither ion x/y/time nor weight, mobility, trajectories or weighting LUT. Frozen `p3_replay_full_spectral_muon.py` source is reused and hash-verified; no temporary approximation, clipping, periodic wrapping or output-channel renaming is permitted.

For independent timing decomposition the new recovery runner [run_v2b_s0_recovery.sh](run_v2b_s0_recovery.sh) generates `S0_raw` (original true ion times) and `S0_cloud` (same ion paths, same translated readout, original per-(primary,wire) K2A mean time). It gates original cloud charge/geometry and rebased `D_U, base_U` with [v2b_target_moment_gate.py](v2b_target_moment_gate.py). K2A is evaluated on its **original** 11+11 absolute strip channels and compared on exact 9 U + 11 V common channels in [v2b_s0_roi_compare.py](v2b_s0_roi_compare.py), with explicit 100ns edge-charge fractions for source-only and candidate-only channels. Outputs are new and versioned. The old failed `prepare v1` files are **never overwritten**, and **no 96k RKF transport is repeated**.

The proposed recovery code has NOT been run in the user's WSL. Start with synthetic tests and *read-only* plan/check:

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_s0_*.py' -v
bash "$P/run_v2b_target_s0.sh" recenter-plan v1
bash "$P/run_v2b_s0_recovery.sh" check v1
cat "$R/k2a_v2b_S0_recenter_plan_v1/plan.md"
~~~

If all pass, **the expensive but physics-independent reference waveform replay** (using the original frozen 100us implementation, not a new approximating replay) is:

~~~bash
bash "$P/run_v2b_s0_recovery.sh" run v1
cat "$R/k2a_v2b_S0_recenter_replay_v1/ROI_comparison/comparison.md"
~~~

The recovered S0 source-true waveforms are restricted to the *actual* audited physical strip set, and the comparison is clearly an ROI diagnostic, not full 11-strip detector validation. A failed run preserves that versioned output and should be investigated, not deleted. For the second event `muon_0664`, which has NOT yet been exported, independently verify its phase domain and strip frame before starting another full-ion replay. **Electronics remains deferred at the user's request.**

## 2026-12-02: recenter-plan failure on K2A frozen D-grid V edge

**Actual user WSL result:** all **six synthetic tests** of the previous 11/11 physical translation and ROI comparison passed. But `bash "$P/run_v2b_target_s0.sh" recenter-plan v1` correctly STOPPED before any real S0 replay: for several original source clouds (e.g. primary 188, 195, 199, collecting wire 1) the old centered V physical strip **193** requires a longitudinal K2A interpolation grid corner **−1/−2/−3**, outside the 121-node frozen K2A D grid. The U shared nine strips were in range. Consequently `bash "$P/run_v2b_s0_recovery.sh" check v1` also STOPPED because **no plan was written**. This is not a failure of 977/977 or 10k/10k numerical K2A event coverage, or of the spectral 11-strip S0 weighting phase.

**Fix committed; not yet tested in user's WSL.** The read-only [v2b_s0_recenter.py](v2b_s0_recenter.py) planner now scans **all original source clouds** and checks both actual K2A radial/D interpolation corners for each physical strip at the exact 121-node kernel D grid; it does NOT extrapolate. It chooses the **largest same-width contiguous U and V physical strip ROI, at least seven strips/plane**, within both the phase-audited S0 window and the frozen K2A D axis. The unchanged `s_kernel.py apply` requires equal U/V widths, so a 9+9 candidate is expected from the prior 9 U plus the V edge failure, but **the exact chosen ROI is to be verified from the actual new plan output**. The script retains the full original S0 11+11 channels; only the K2A prediction is computed on the selected shared physical strips. The new [v2b_s0_roi_compare.py](v2b_s0_roi_compare.py) quantifies actual **excluded S0** charge fractions on 100/500/7000ns, lists all unevaluated K2A edge strips with their charge **unknown, never zero**, and restricts L2 and ΔQ to actual shared absolute physical channels. Synthetic tests [test_v2b_s0_recenter.py](tests/test_v2b_s0_recenter.py) and [test_v2b_s0_roi.py](tests/test_v2b_s0_roi.py) now cover an artificial V D-grid error, selecting 9+9 while rejecting source changes and physical strip misidentification.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

# Synthetic regression only, without any physical run:
"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_s0_*.py' -v

# Previous v1 plan FAILED before creating a directory; rerun same v1
# identifier. This tests each original cloud's D interpolation corners.
bash "$P/run_v2b_target_s0.sh" recenter-plan v1

# This is still a NO-WRITE preflight. It must see equal-width U/V ROI.
bash "$P/run_v2b_s0_recovery.sh" check v1
cat "$R/k2a_v2b_S0_recenter_plan_v1/plan.md"
~~~

**Only after the read-only plan and check PASS**, `bash "$P/run_v2b_s0_recovery.sh" run v1` will reuse the existing **96,000 physical ion trajectories** for the frozen S0 replays (100us with real and cloud-collapsed birth timing) and the 7us K2A prediction. No ion transport, Heed avalanches or original LUT are rerun. Keep `muon_0664` on hold until the first independent target is assessed. Electronics remains deferred.

## 2026-12-02: independent 96,000-ion S0 extended-wire ROI comparison PASSED

**Actual WSL result** from `bash "$P/run_v2b_s0_recovery.sh" run v1` on the archived nonsealed **`muon_0599`** (original three-wire K2A rejected `WIRE_NOT_IN_KERNEL`), with **375 exact original (primary, collecting-wire) cloud moments independently re-derived and verified**. The full 96,000-true-ion RKF transport was **reused unchanged**: S0 replay used the pinned frozen numerical weighting LUT with the exact phase-safe U-origin `−2` strip translation, V-origin unchanged, and produced independent `S0_raw` and `S0_cloud` references. No new avalanche or transport, no clipping/extrapolation of the weighting LUT.

The frozen seven-wire K2A has a separate D-axis boundary on some original V edges; the validated common **physical** strip ROI contains **9 U + 9 V** strips out of the two 11+11 readouts. All 700 10ns bins in the common **0–7000ns** window were compared. K2A relative waveform L2 versus S0_cloud is **0.0055137 (U) and 0.00545386 (V)**; relative 0–100ns signed plane charge errors are **−0.14898% (−0.4749855 fC) U** and **−0.15485% (−0.4477868 fC) V**. The 0–500ns absolute plane charge errors are **−0.131646 fC U** and **−0.1159593 fC V**. Independent raw-ion-timed S0 versus per-cloud-aligned S0 signed waveform L2 over the original 100us is **7.75178×10⁻⁵ U**, **7.44605×10⁻⁵ V**; timing collapse is much smaller than total K2A ROI waveform discrepancy **for this muon**.

Importantly, excluded **S0** channels have measurable 0–100ns **absolute-channel-charge** fractions: **U 1.93287%** on `U_166,U_167`, and **V 1.02988%** on `V_183,V_193`. K2A values for its **unevaluated** physical edges `U_177,U_178` and `V_183,V_193` are **UNKNOWN, not zero**. Thus this is the **first successful independent original-unsupported-wire S0 accuracy diagnostic on a 9+9 ROI**, NOT complete 11-strip detector-response closure, NOT a validated global new-wire or new-radius domain, and NOT detector-efficiency or VMM3a electronics validation. The 0.5% waveform error is not yet an acceptance gate over a multi-event ensemble.

The full source-true report lives at `$R/k2a_v2b_S0_recenter_replay_v1/ROI_comparison/comparison.json` and `comparison.md`. It includes further per-strip, 100/500ns leading-strip and centroid diagnostics under `common_roi_comparison.planes.*.charge`. **Next priorities:** inspect leading strip/centroids and per-strip differences in this *existing* report (no reruns), then build a new independent source-true S0 reference on `muon_0664`, with phase and D-axis preflight **before** the expensive weighting replay. Separately target high-effective-radius microscopic events with genuine S0 birth data; extension from U/V 9+9 ROI to the full 11+11 readout requires a physically valid enlarged numerical-weighting and/or K2A D domain, not extrapolation or setting omitted strips to zero. Electronics is explicitly deferred.

## 2026-12-02: full spatial-observable diagnostics for independent wire-outlier muon_0599

**Actual user WSL report**, from the original **9U+9V common physical ROI** at 2100V, no VMM3a electronics:

| ROI observable | U at 100ns | V at 100ns | U at 500ns | V at 500ns |
|---|---:|---:|---:|---:|
| Leading S0→K2A physical strip | 171→171 | 187→187 | 171→171 | 187→187 |
| Absolute centroid difference [strip] | 1.7498493e-05 | 3.4132670e-05 | 7.3104189e-05 | 1.4119389e-06 |
| Centroid difference at **1.7mm pitch [µm]** | 0.0297474 | 0.0580255 | 0.124277 | 0.00240030 |
| Max per-strip absolute integrated Q difference [fC] | 0.1345124 | 0.1540076 | 0.0792731 | 0.0831847 |
| Max per-strip Q difference / largest |Q_S0 strip| | 0.171167% | 0.196504% | 0.055882% | 0.065018% |

These values are numerically excellent on the *measured common physical strip ROI* and preserve the leading physical strip in both U/V and at both 100/500ns. They are **not a detector resolution measurement**, are not the errors of a large sample and **exclude non-computed edge channels**, so no full detector position/charge-collection acceptance certificate follows. The first original-source new-wire muon is physically promising. There is no motivation to optimize the compact basis or fast kernel until more independent S0 cases are checked.

**Next independent second wire-outlier event:** a dedicated [run_v2b_s0_0664.sh](run_v2b_s0_0664.sh) now uses frozen source `muon_0664` alone, preventing a repeat of the previous combined `prepare v1` failure. It has THREE **nonoverwriting** stages: `check v1` (verify unsealed 977-source archives, immutable exporter/mobility/LUT/replay SHA256 and executable libraries; no output); `export v1` (ONE physical ion drift of the original archived true ion births; no Heed, new avalanches or spectral weighting replay); and `phase v1` (read-only exactly bounded LUT phase/landing-channel search plus independent seven-wire actual-ion birth domain audit on the sealed exported paths). If `phase` has no safe full 11-strip window or the physical ion start lies outside Green, this is reported and the frozen reference must be redesigned, **not patched by clipping**. Choosing a physical readout ROI and doing expensive raw/cloud-time S0 weighting replay is postponed until the *real* 0664 audit reports its strip-domain limits.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"

bash -n "$P/run_v2b_s0_0664.sh"
bash "$P/run_v2b_s0_0664.sh" check v1
bash "$P/run_v2b_s0_0664.sh" export v1
bash "$P/run_v2b_s0_0664.sh" phase v1

cat "$R/k2a_v2b_S0_muon0664_phase_v1/phase.md"
~~~

The exporter/replay modules used for event 0664 are verified against the original, **not edited**. Real independent weighting replay and K2A ROI comparison have **not** been executed for muon_0664 yet. The new S0 code/data do not modify previous 0599 results or the seven-wire kernel. **Electronics remains deferred by user request.**

## 2026-12-02: second real extended-wire muon_0664 source and phase audit completed

**Actual user WSL result:** the dedicated `run_v2b_s0_0664.sh` stages `check v1`, `export v1` and `phase v1` all passed with frozen source hashes and a complete independent RKF transport of **188,161 original ion trajectories**, **31,247,757 exact positive ions in weighted multiplicity**, and **268,155,038 frozen trajectory vertices** at the 2100V static gas/field. Frozen transport is at `$R/k2a_v2b_S0_muon0664_export_v1/frozen_export`. **No weighting replay was yet performed**. NEVER repeat this completed expensive transport.

Physical source range: collecting wires **0,1,2,3**, charge by collecting wire (fC): 0 **156.9936034**, +1 **938.5618013**, +2 **3013.3223834**, +3 **897.5648250**. Total original ion-birth charge **5006.4426130 fC**; fraction on old ±1-unsupported wires **78.1170885%**. Microscopic radial start range **15.000000966–209.8704344 µm**. Original 3-wire Green radius excluded **3 ions**, carrying **9.28754×10⁻⁶** of source birth charge; 7-wire expanded Green radius excludes only **2 actual ion starts**, while all collecting wire indices are supported. This prevents claiming **exact complete true-ion Green-versus-S0 closure**, but **does NOT prevent full independent S0-versus-K2A** on the original cloud moments, because all 977 microscopic events had already passed expanded K2A cloud coverage.

The phase/landing audit confirms original centered **11 physical U and 11 physical V strips** are BOTH valid (no readout translation needed): max `|eta_U|=10.0586645 mm`, max `|eta_V|=9.9880859 mm`, frozen source phase limit **12 mm**. It found 9 fully phase-safe 11×11 window translations, and the preferred **shift U=0, V=0** preserves original absolute strip labels. This is better than `muon_0599`, which required U−2 and a 9×9 common readout ROI due to frozen phase and longitudinal D domain restrictions.

**Important next independent preflight:** The phase/landing audit does **not** test every cloud's K2A **121-node longitudinal D-grid** at each of the original 11+11 strips. Reuse [v2b_s0_recenter.py](v2b_s0_recenter.py) **with shift U=0,V=0** to select the largest complete *D-supported* equal-width absolute U/V strip ROI **before** any frozen 100µs S0 replay. Full 11+11 can be claimed only if all original clouds pass all 11 D interpolation corners; otherwise physically identified excluded edges are explicitly reported as unknown K2A signal, not zero.

New [run_v2b_s0_0664_reference.sh](run_v2b_s0_0664_reference.sh) provides separate `plan/check/run/report` stages. It checks immutable source/transport/LUT/replay SHA256, a nonsealed target-plan checksum, exact phase-and-D-supported strips, and disk headroom before ONE frozen original-TIMED 100µs S0 weighting replay. It evaluates the already physically built seven-wire K2A on the same planned original-strip ROI for the first 7µs. [v2b_s0_raw_roi_compare.py](v2b_s0_raw_roi_compare.py) writes signed waveform/charge/leading-strip/centroid comparisons on exact absolute physical common strips and quantifies S0 excluded edge currents, while marking K2A uncomputed edges unknown. **No raw-S0 versus S0_cloud time-collapse experiment is run in this first stage**: the raw true-ion versus K2A residual **contains both the original ion timing approximation and spatial/harmonic approximation**. A separate expensive cloud-time S0 replay may be warranted only if needed to disentangle the error. This differs from `muon_0599`, where both independent timing variants were already performed.

Commands (not yet run in WSL):

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

bash -n "$P/run_v2b_s0_0664_reference.sh"
"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_s0_raw_roi.py' -v
bash "$P/run_v2b_s0_0664_reference.sh" plan v1
cat "$R/k2a_v2b_S0_muon0664_ROI_plan_v1/plan.md"
bash "$P/run_v2b_s0_0664_reference.sh" check v1

# ONLY if the audit passes and selected physical ROI is scientifically
# adequate: reuse 268M complete frozen vertices; ONE weighting replay.
bash "$P/run_v2b_s0_0664_reference.sh" run v1

# Separate report; NO recomputation of expensive RKF or weighting fields
bash "$P/run_v2b_s0_0664_reference.sh" report v1
cat "$R/k2a_v2b_S0_muon0664_raw_v1/ROI_comparison/comparison.md"
~~~

These source changes are committed and have **not been executed locally in the user's WSL**; the observed audit data above are actual user WSL output. A failed versioned output is preserved. The seven-wire LUT and kernel, the original 3-wire source, and the 188161-ion transport remain immutable. **Electronics is deferred until K2A is finalized.**

## 2026-12-02 night: nine-hour checkpointed original-ion S0 radius-outlier validation

**Actual S0 result, user WSL, not inferred:** Frozen archived `muon_0664` with **188,161 individual RKF ion trajectories** and **78.117% of ion-birth charge on formerly unsupported collecting wires +2/+3** successfully completed an independent S0 **original ion-timing 100µs replay**. All original **11 U + 11 V** physical strips were verified against the frozen 2100V phase-LUT and seven-wire D axes; NO channels were dropped, clipped or extrapolated.

On **all 11+11 real physical strips**, seven-wire K2A-v2b versus original-timing S0 gives U/V full waveform **0–7µs L2 = 0.004412091 / 0.004413916** (0.4412% each); **ΔQ100 = −0.84969 / −0.8491049 fC** (−0.1661945% / −0.1629136%); **ΔQ500 = −0.2234873 / −0.2033293 fC**. Largest per-strip 100ns error relative to the largest absolute S0 strip = **0.2251027% / 0.2149234%**; centroid difference = **+7.672912e−05 / +4.436956e−05 strip**, leading strips unchanged **U_102 / V_104**. Two microscopic individual-ion radii still lie outside the seven-wire Green grid, so full individual-ion Green interpolation closure cannot be claimed, although this does NOT impair the independently computed full-11×11 S0 versus cloud K2A diagnostic. The current first pass **includes** time-collapse plus harmonic/radial kernel errors; it does not partition them.

Previous `muon_0599` validated on only 9+9 physical strips due phase and D-domain boundaries: relative waveform L2 0.55137%/0.54539%; ΔQ100 relative −0.14898%/−0.15485%, and unchanged leading strips. Combined, this is strong *two-event new-wire evidence* but is not an arbitrary radius-domain validation or full detector hit simulation.

**New overnight workflow:** [v2b_overnight.py](v2b_overnight.py) operates on the **frozen 977 nonsealed 2100V micro muons**, independently selecting **exactly 46 original radius-only blocked events** from the original archival MIP manifest and cloud moments, stratifying maximum effective radius, omitted original-grid charge and source event size. It does not use artificial 10k fast-model ion births, sealed holdout, new Heed/avalanche, electron shaping or VMM3a electronics. It is a **9-hour, configurable 8–10h wall-clock cap**, not a guaranteed runtime or number of completed cases. Its ordered steps are (1) optional **existing `muon_0664` S0_cloud time-collapse control**, only if free disk ≥40GiB, preserving higher-priority radius experiments; (2) nonsealed source `SHA256SUMS`, independent frozen exact RKF transport for each selected radius event, immutable full-ion LUT phase/landing audit, source true-ion versus seven-wire Green-domain check, read-only all-cloud K2A D-axis absolute-strip plan, physical frame translation only if needed, raw original ion-timed 100µs S0 replay and 0–7µs K2A prediction on the exact same real physical strip ROI, and finally signed waveform/charge/centroid/leading-strip report. K2A excluded edges are UNKNOWN, never zero; raw S0 versus cloud K2A timing error is not artificially attributed to the spatial model.

Each stage logs in **versioned per-event folders with `.ok.json` seals**. Completed stages are not overwritten; partial failed steps are retained; subprocess groups are terminated on wall-clock budget expiry; no new radius event starts with less than 30 minutes or less than 15GiB free disk. The job does NOT delete heavy original or processed files (disk space can limit how many events fit). Source hash mismatches abort. Do not run two copies concurrently. A plan and separate `status` mode permit read-only monitoring; `console.log` captures stdout.

**Code committed but not yet run in user's WSL. Run all checks first:**

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

"$V" -m py_compile "$P/v2b_overnight.py" "$P/v2b_s0_raw_roi_compare.py"
"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_overnight.py' -v

"$V" "$P/v2b_overnight.py" plan --tag v1
sed -n '1,36p' "$R/k2a_v2b_overnight_v1/plan.md"

nohup "$V" "$P/v2b_overnight.py" run --tag v1 --hours 9   > "$R/k2a_v2b_overnight_v1/console.log" 2>&1 < /dev/null &
echo "Overnight PID=$!"
disown
~~~

Check while running, or in the morning:

~~~bash
"$V" "$P/v2b_overnight.py" status --tag v1
tail -n 50 "$R/k2a_v2b_overnight_v1/console.log"
cat "$R/k2a_v2b_overnight_v1/summary.md"
~~~

The summary exists after the run finishes or reaches its time/disk budget. Live status is in `status.json` and per-event `.log` files. Keep laptop **on AC power and prevent Windows from entering Sleep**; `nohup` alone does not keep WSL running when Windows sleeps.

Warning: the optional 0664 control copies approximately 10.7GB of original trajectory data and is skipped when the free-space threshold is too low; radius validation remains priority. Each radius-only S0 may generate large outputs. The job does **not** delete completed events to force 9 hours of activity. The nine-hour cap is approximate at subprocess shutdown boundaries and includes source hashing. Avoid competing heavy jobs in the same WSL checkout. **Electronics explicitly deferred.**

## 2026-12-03: overnight real S0 radial-domain validation physically completed — ensemble still needs analysis

**Actual user WSL completed overnight result:** recorded run `$R/k2a_v2b_overnight_v1` started **2026-12-02 21:23:59 UTC**, completed after **5.072h**, with **44 of the 46** original nonsealed radius-only old K2A blocked microscopic muons obtaining complete independent source-true ion S0 versus seven-wire K2A signed waveform comparison JSON. The original source Heed/avalanche births were reused and independent original-timed S0 weighting was calculated on frozen 2100V ion trajectories. 40/44 include **full 11U+11V** physical strips, and four are explicitly ROI-limited (muon_0993, muon_0202, muon_0915 each 10+10; muon_0230 9+9). 32/44 have completely covered individual-ion Green grids; 12 others contain one or more individual ion birth outside new Green domain (direct independent source-true S0 versus K2A is still valid). The 46/46 source attempts ended without overwriting immutable inputs. Two events **muon_0126, muon_0133** have completed ion transport/phase audit but cannot use ANY **11+11** strip reference frame inside the frozen weighting LUT ±12mm range, and were skipped before weighting replay. Do not regenerate already completed ion transport or silently clip the physical strips.

**Accuracy is NOT established from the overnight summary alone.** The summary lists completion and physical domain coverage, NOT U/V L2/charge/centroid errors. New [v2b_overnight_ensemble.py](v2b_overnight_ensemble.py) reads the existing 44 `radius/muon_XXXX/raw_ROI_comparison/comparison.json` plus physical ROI provenance and `status.json`, performs strict 46-candidate census and actual 700×10ns physical strip-window cross-check, and creates nonoverwriting `ensemble_analysis_v1/{summary.md,summary.json,plane_metrics.csv,event_metrics.csv}`. The report includes median/p95/max waveform L2, 100ns signed/relative charge, max per-strip discrepancy, centroid µm error at 1.7mm pitch, 100/500ns leading-strip mismatch, omitted physical S0 edge-charge budget, and top outlier events, with extended-r_eff cloud fraction/radius accompanying each. It also audits the 2 unvalidated cases' already saved phase windows, including whether narrower windows (9,7,5 physical strips) would be viable without clipping or lost cathode-landing charge. This is **source-true microscopic signal**, not model-only comparison.

**Known 0664 status reporting bug:** original overnight runner initialized `0664_cloud_control="NOT_ATTEMPTED"` but updated `s0_0664_cloud_control` on skip/success. The historical `summary.md` therefore ALWAYS printed `NOT_ATTEMPTED` even if a timing-control job was attempted/completed. This is **not proof** of absence. The analysis script checks the actual runner key and `0664_cloud_time_control/ROI_comparison/comparison.json` file. Original historical output is preserved; future runner summaries/status have been fixed.

Run the read-only postmortem (NO physics work):

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"

"$V" -m py_compile "$P/v2b_overnight_ensemble.py"
"$V" -m unittest discover -s "$P/tests" -p 'test_v2b_overnight_ensemble.py' -v
"$V" "$P/v2b_overnight_ensemble.py" \
  --root "$R/k2a_v2b_overnight_v1" \
  --out "$R/k2a_v2b_overnight_v1/ensemble_analysis_v1"
cat "$R/k2a_v2b_overnight_v1/ensemble_analysis_v1/summary.md"
~~~

**Before freezing the seven-wire 23-radius compact response**, review the worst outliers and whether independent S0 waveform/charge/centroid errors grow as the newly added radius domain is exercised. Distinguish original true-ion birth time vs per-cloud K2A timing approximation (not isolated for these 44), and distinguish **full 11-strip** samples from restricted ROI. Only then decide whether the two phase-limited cases or a new 0664 cloud-time ablation are worth additional compute. Electronics explicitly deferred.

## 2026-12-03: transition from K2A muon validation to slow charged-hadron stress

**Decision:** the 44 nonsealed radius-outlier original-S0 comparisons show median 0.55–0.56% L2 and worst 0.839%, 100ns relative charge maximum 0.266%, no 100/500ns leading-strip changes. The second independent extended-wire 0664 model has full 11+11 S0 comparison with 0.441% L2 and tiny raw-versus-cloud timing difference. The K2A response is sufficiently accurate for current **muon-like cloud inputs**; no need to enlarge development validation indefinitely. This does NOT prove full physical efficiency or a hadron-ionization source distribution.

**User priority now is slow highly ionizing hadrons/ions entering the MWPC, especially background secondaries after an absorber.** Source code has been committed and remains unbuilt/unexecuted in user's WSL:

- [HADRON_STRESS_20261203.md](HADRON_STRESS_20261203.md): complete build, scenario and interpretation guide; the three simulation stages and their limits.
- [hadron_stress_panel.py](hadron_stress_panel.py): 13 independent direct-to-prototype Geant4 FTFP_BERT gun plus native Garfield TrackHeed source-ionization cases: μ control, π/K, slow p/pbar, d, α. Geant4 may stop a slow particle in FR4 before gas; Heed is injected inside gas by design. Both physically relevant but **NOT the same event**. No Garfield avalanche or K2A induced signal from hadrons has yet been calculated.
- [run_hadron_bg_full_geometry_smoke.sh](run_hadron_bg_full_geometry_smoke.sh): full detector Geant4 at 40 AGeV, existing source `genDimuonBgEvent.C` **Bg=true**, actual absorbers and six MWPC stations; exactly 10 small exploratory events, not absolute flux/occupancy simulation. The previous 6M J/ψ/φ/ω parent campaign used **Bg=false**, so cannot simply be relabeled hadron background.
- `test/mwpc-particle-gun/mwpc_gun.C` and `mwpc_particle_gun.cxx`: original isolated test extended to selected charged-hadron/light-ion PDG IDs; original muon smoke behavior unchanged. `test/mwpc-avalanche/phaseA_heed_hadron_stress.cxx`: independent seeded 2100V Heed ionization with bounded source electron counts, explicit no-K2A label. Its own new CMake target does not modify previously frozen muon physics.

**Physics boundary:** K2A uses per-primary avalanche ion birth moments, **not raw Geant4 deposited energy** and not bare Heed primary-electron counts. The muon-trained empirical cluster/LUT may not be reused for low-β hadrons. Before a real K2A hadron-ion signal, run species-correct TrackHeed primary electrons into true +2100V Garfield avalanche, build exact original ion-cloud moments and then evaluate the unchanged seven-wire K2A. Dense high-ionization events could be affected by space charge/discharges outside K2A's linear model; no physics-accuracy or detector-safety claims from this pilot. **Electronics remains deferred.**

## Mandatory physics work after the v2a replay

- Generate a *new versioned* radial and wider-wire S-ladder Green table (not replacing the existing kernel), starting with ±2, ±3.
- Compare extended-radius and wider-wire Green transport to original S0 trajectories for identical ion starts before comparing waveform approximations.
- Validate signed per-strip U/V waveforms and integrated 100/500 ns charge, charge sharing, strip centroid, leading strip, shaped peak and threshold timing on matched nonsealed S0 references. Include 1/2/3/5/8 illuminated anodes and large-angle tracks. Avoid extrapolating a nine-wire *local patch* into an infinite periodic detector without validation.
- Treat space charge, avalanche-gain saturation, delta-electron generation and primary ionization as upstream issues independent of K2A.
- Keep full acceptance accounting and fail closed on all unsupported regions until independent physics evidence supports extending it.

The goal is a general *interior-anode linear induced-signal evaluator*, not a different readout algorithm per particle species. This commit introduces **experimental v2a code and a v2b coverage audit**, not an already validated general K2A-v2 detector response.


### 2026-12-03 K2A 3 stress focus
Hadron source panel v2 passed all 13 Geant4/Heed cases (small samples only). User prioritizes high ion charge per anode and many active anodes for inclined tracks; fixed-field linear avalanche model, no space charge/gain suppression. See [hadron supplementary log](HADRON_STRESS_20261203.md) for WSL runtime recovery, per-track observations and revised bounded microscopic plan. [Controlled high-charge/multiwire runner](k2a_charge_multiwire_stress.py) committed (004412e), not yet executed; reuses original 0664 moments and 11+11 physical strip frame for numerical scaling/superposition, no new S0/avalanche physics. The new inclined hadron microscopic pilot remains pending. Frozen kernels and previous source archives unchanged.
