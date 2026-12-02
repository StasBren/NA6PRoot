# NA60+ MWPC: ROOT/ATLAS plotting convention (from 2026-12-02)

This is the standing convention for **all new physics analysis plots** in this MSc project. **Use C++/ROOT** for statistical plots, histograms, fits, uncertainty graphics, and saved ROOT histograms. Python may be used for file manifest parsing and read-only provenance checks, not as an alternative plotting backend.

## Style (ATLAS inspired, but not an ATLAS collaboration result)

- Plain **white background**; black frame, axes and tick marks; inward ticks on **all four sides**, without grid.
- ROOT font 42 for axis labels, units, legends and annotations; ROOT font 62 for the small bold **NA60+** label, followed by **Simulation** in normal font. Do **not** put ATLAS, ATLAS Preliminary, or ATLAS Internal on a NA60+ simulation plot.
- Clearly distinguish **numerical simulation** from actual detector data. Use **NA60+ Simulation** and a concise configuration subtitle, e.g. MWPC | +2100 V | Ar/CO2 (70:30) | B=0.
- Use concise x-axis names with **units in square brackets**, e.g. Edep [keV], Q [fC], time [ns], and y-axis units that match normalization (Muons/bin, Probability density). Do not use undefined "charge" or "Landau" titles.
- No ROOT statistics box, opaque legend frame, crowded annotations, nonessential decorations or illegible colors.
- **Use arithmetic means and RMS for all new PI-facing plot summaries. Do not normalize by, annotate with, or headline medians.** For normalized shape comparisons, divide each event value by that observable's sample arithmetic mean; x = 1 denotes its mean. Older exploratory graphics with median labels remain historical and are not presentation figures.
- One central physical message per plot, with explicit event selection, integration window, sample counts and model/source provenance in caption or adjacent notes.
- Underlying unrounded data and complete histograms (including overflow tails) preserved in a **.root file**. Figures exported as **PNG only** (plus a ROOT histogram file for full numerical reproducibility). Do not create PDFs unless specifically requested. Do not hide upper-tail losses by plot-range cropping without an explicit note.
- ROOT-based plots are **not automatically Landau-distribution evidence**; a fitted function must be physically justified and uncertainties/selection made explicit.
- Store run configuration (physics version, software commit, input SHA, sample selection, cuts) with or adjacent to the histograms.

An existing implementation is [pi_landau_atlas_root.C](pi_landau_atlas_root.C), launched safely with [run_pi_landau_atlas_root.sh](run_pi_landau_atlas_root.sh). It reads **existing matched_events.csv**, performs ROOT histogramming and outputs: 01 Geant4 Edep; 02 Heed electrons; 03 Garfield ion charge; 04 U+V induced ion charge at 500 ns; 05 **arithmetic-mean-normalized** 4-stage comparison; 06 Geant4 source/selection bias; 07 U/V plane comparison; 08 event-averaged ion gain and central Gaussian diagnostic; 09 ion-only 100–1000 ns U+V charge fraction. All nine as PNG, plus histograms.root.

The 100 ns PI follow-up adds **figure 10**, Geant4 Edep versus K2A U+V ion charge by 100 ns. Both distributions use the same 929 accepted muons, normalized separately by their **arithmetic means**. New output versions must use new directories; avoid overwriting previously inspected v3 figures. See [PI_100NS_FRACTION_AND_GAIN.md](PI_100NS_FRACTION_AND_GAIN.md) for v4 Bash commands.

## Safe WSL commands / directly open in Windows Explorer

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git status --short
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"
bash "$P/run_pi_landau_atlas_root.sh" check "$R/pi_landau_root_v3"
bash "$P/run_pi_landau_atlas_root.sh" run "$R/pi_landau_root_v3"

# Open the exact OUTPUT FOLDER, do not hunt for files:
explorer.exe "$(wslpath -w "$R/pi_landau_root_v3")"

# Open the key physics comparison PNG directly:
explorer.exe "$(wslpath -w "$R/pi_landau_root_v3/05_mean_normalized_shapes.png")"

# Open methods/source directory directly:
explorer.exe "$(wslpath -w "$P")"
~~~

The ROOT macro has no runtime on the assistant's container and so must be verified on the actual ROOT-enabled WSL machine. The runner checks required inputs and ROOT, refuses output overwrite, and verifies nine PNGs plus the ROOT file.

The preexisting Plotly HTML viewer and Python-generated HTML from earlier development are retained for provenance but are **not the recommended deliverables or the active workflow**. Do not repeat dashboard development until explicitly requested.

## Sample-selection caveats for the PI comparison

The frozen original Geant4 source comprises 1000 muons. The 2100 V archive provides 977 nonsealed/matched events and K2A covers 929. The 48 blocked events must remain visible in domain accounting. Geant4 Edep and Heed primary ionization on the same crossing are **independent stochastic realizations**, so an eventwise Edep-electron correlation is not required.

We must not represent K2A coverage loss as physical inefficiency, infer an exact Landau law from the tail alone, or imply the 100 ns CR-RC3 stand-in equals the measured VMM transfer function.

The ROOT work reads existing numerical matched CSV and source-selection metadata only; no fresh Heed/Garfield/K2A or sealed events are run.
