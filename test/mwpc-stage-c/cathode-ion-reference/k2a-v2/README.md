# NA60+ K2A-v2: versioned response development

**Checkpoint 2026-12-02. Code committed; new v2a needs first WSL build and replay. NOT PHYSICS VALIDATED.** No frozen K2A, S-ladder kernel, Garfield archive, LUT2 or sealed event is modified.

## Two different problems

**v2a — tiny radius-grid outliers.** In the 977-muon microscopic 2100 V reference, 929 were K2A usable, 46 blocked principally because of tiny out-of-grid effective-radius clouds, and two due to substantial unsupported-wire charge. The current kernel covers wires -1,0,+1 and effective radius 15.0001–135.246 µm.

**v2b — additional collecting wires.** New kernel data and S0 waveform validation are needed for wires ±2, ±3 and beyond, especially high-angle/higher-multiplicity tracks. A new particle-specific summation algorithm is NOT necessary: the existing K2AStrip evaluator already reads arbitrary wire axes and linearly superposes clouds. Its existing reference kernel is the restriction, as are upstream nonlinear avalanche assumptions.

The 10k fast J/ψ-muon study has 9549/10000 K2A-domain-usable muons; 422 radius-only, 21 wire-only and 8 mixed domain failures. These are not experimental hit inefficiencies.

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

## Mandatory physics work after the v2a replay

- Generate a *new versioned* radial and wider-wire S-ladder Green table (not replacing the existing kernel), starting with ±2, ±3.
- Compare extended-radius and wider-wire Green transport to original S0 trajectories for identical ion starts before comparing waveform approximations.
- Validate signed per-strip U/V waveforms and integrated 100/500 ns charge, charge sharing, strip centroid, leading strip, shaped peak and threshold timing on matched nonsealed S0 references. Include 1/2/3/5/8 illuminated anodes and large-angle tracks. Avoid extrapolating a nine-wire *local patch* into an infinite periodic detector without validation.
- Treat space charge, avalanche-gain saturation, delta-electron generation and primary ionization as upstream issues independent of K2A.
- Keep full acceptance accounting and fail closed on all unsupported regions until independent physics evidence supports extending it.

The goal is a general *interior-anode linear induced-signal evaluator*, not a different readout algorithm per particle species. This commit introduces **experimental v2a code and a v2b coverage audit**, not an already validated general K2A-v2 detector response.
