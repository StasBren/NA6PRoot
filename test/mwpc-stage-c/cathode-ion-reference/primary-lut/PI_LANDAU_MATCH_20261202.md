# PI sanity check: Geant4 deposited energy to induced strip charge

**Status 2026-12-02:** analysis program and tests committed, real WSL execution pending. No Geant4, Heed, Garfield or K2A physics simulation is launched by this workflow. Never open sealed 20-event ion archives.

## Reuse the exact frozen 1000 input crossings

**Input provenance correction:** the frozen 1000-crossing wire-truth selection was drawn from an earlier **30k Geant4 crossing export**, as specified by p3_wiretruth_1000_selection.json (source archive NA60_30k_farm_five_raw_exports.zip). It is not itself a 1000-event subset selected from the later **2M-generated-parents-per-channel** Geant4 campaign. It is appropriate for matching the same Garfield/Heed/K2A muons, but it must not be described as a high-statistics spectrum from the 2M/channel production. The 2M/channel native exports remain a separate Geant4 source for independent large-sample Edep distributions.

**Current plotting deliverable:** use [run_pi_landau_atlas_root.sh](run_pi_landau_atlas_root.sh) + [pi_landau_atlas_root.C](pi_landau_atlas_root.C) on existing numeric matched_events.csv. They generate PNG plots and ROOT histograms in the standing [ATLAS/ROOT style](ATLAS_ROOT_PLOT_STANDARD.md). Older Plotly HTML output is retained but not the active workflow.



The 2100 V campaign's [HV2100 README](../../hv2100-uncapped/README.md) explicitly identifies its source as the **same 1000 Geant4 muon crossings as the wire-truth reference**, with frozen order/seeds. The files are already in GitHub:

- [p3_wiretruth_1000_selection.csv](../../p3_wiretruth_1000_selection.csv)
- [p3_wiretruth_1000_selection.json](../../p3_wiretruth_1000_selection.json)

They contain 334 J/psi, 333 phi and 333 omega crossings, each with Geant4 deposited gas energy in **edep_eV**, gas path length, momentum and station. There is **no need to read 34 GB of native CSV exports or 176 GB of ROOT**, or to select a different 10k-per-channel sample, for the initial PI check.

The 2100 V generator constructs an exact crossing identifier from seven fields:

    source|chunk|event|hit_index|track_id|station|det_id

The non-sealed archive extractor writes the same identifier into each existing muon_NNNN.event.json. The analysis demands **exact identity matching**, plus station, detector, particle ID and gas-path consistency. It does **not** assume the archive slot number is the original Geant4 event ID.

## Physical observables and samples

For each matched, K2A-usable muon, compare distributions:

1. Geant4 gas energy deposition, Edep (keV).
2. Heed retained primary-electron count.
3. Garfield++ total avalanche positive-ion charge (fC).
4. Ion-induced U/V cathode strip charge integrated to **500 ns** (fC), from the unchanged K2A simulation.
5. Separately, the nominal 100 ns CR-RC³ pulse peaks (fC-equivalent), not actual integrated induced charge.

All four main distributions are evaluated on the **same K2A-usable selection**. A separate population figure contrasts all original 1000 crossings, matched non-sealed archive events and K2A-usable events to show numerical selection effects.

**Crucial:** Geant4's original Edep and the subsequently simulated Heed electron count are **different stochastic draws of ionization for the same track**. A large event-by-event Edep/Heed correlation is not a validation requirement. Their *conditional distributions, scales, and tails* are the sanity check. Avalonche gain fluctuations, strip weighting, integration and shaping can change the Landau-like spectrum; neither identical fit MPV nor exact Landau agreement is predicted.

## Already extracted from the frozen input selection

| Channel | Events | Mean Edep | Median Edep |
|---|---:|---:|---:|
| J/psi | 334 | 1.307 keV | 1.213 keV |
| phi | 333 | 1.202 keV | 1.053 keV |
| omega | 333 | 1.297 keV | 1.066 keV |
| All | 1000 | 1.268 keV | 1.096 keV |

The overall 99th percentile is around 5.60 keV. These figures describe the frozen Geant4 input, not a new detector simulation. For LUT/K2A model development, use only non-sealed event outputs.

## Run in WSL — read-only on existing input physics

From the existing primary-LUT worktree:

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git status --short
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"

# First validate exact matching and numeric summaries: only Python stdlib.
python3 "$P/pi_landau_match.py" --runs-root "$R" \
  --no-plots --out "$R/pi_landau_numeric_v1"

# Optional self-contained interactive HTML. Install compatible plotly in
# the separate visualization virtual environment (not the Garfield Python).
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
"$V" "$P/pi_landau_match.py" --runs-root "$R" \
  --out "$R/pi_landau_html_v1"

explorer.exe "$(wslpath -w "$R/pi_landau_html_v1/pi_landau_chain.html")"

# Synthetic tests only, plus source selection SHA check.
python3 -m unittest discover -s "$P/tests" -p 'test_pi_landau_match.py' -v
~~~

The script auto-discovers the newest existing mip_chain_*/mip_events.csv and reads the extraction path from its mip_chain.json. For full reproducibility, exact inputs may instead be passed using --mip-events and --extract. It only looks up event.json files whose slot IDs occur in the already non-sealed mip-chain CSV. It never accesses any frozen ion ROOT archive or sealed K2A waveform. The source selection SHA is checked against its committed JSON manifest.

**Outputs:** summary.json (input hashes, population counts and physical moments); matched_events.csv (actual seven-field identity and detector observables); pi_landau_chain.html (physical-unit stage histograms, median-normalized descriptive shape comparison, eventwise scatter, numerical selection-bias histogram).

The script **refuses to overwrite** its output folder. Use a different fresh folder for retries. If a matching or provenance check fails, do not replace it with a nearest-position match or invent Geant4 identifiers.

## Interpretation and next steps

The K2A-only signal sample excludes 48/977 non-sealed muons and is biased toward smaller avalanche charge; compare energy-deposition selections before concluding that a Landau tail propagated unchanged. At 500 ns the U/V signal is induced ion charge, not the actual collected ion charge. The CR-RC³ peak is expressed in fC-equivalent, not fC of collected charge.

This script demonstrates the physics of **real Heed + Garfield++ + K2A** using frozen archive moments. It does **not** validate the Poisson/empirical Heed replacement or primary-LUT avalanche approximation. Those are independent next stages. The frozen 192-event signal-stage validation and sealed 20-event set remain separate and unchanged.

Reference documents: [GEANT4_2M_DATASET_INDEX.md](GEANT4_2M_DATASET_INDEX.md), [THESIS_METHODS_20261202.md](THESIS_METHODS_20261202.md), [S-ladder](../spatial-ablation/README.md).
