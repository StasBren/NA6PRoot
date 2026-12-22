# August 2026 MWPC Prototype 3 | Stage A

**Status** — independent development target. Python reduction tested with synthetic tracks.
Real Garfield++ build, field check, sample statistics and physics validation are pending.
See [Claude handoff](CLAUDE.md). The existing 2100 V simulation and VMM analysis remain independent.

## Two geometry definitions

| Parameter | This beam-test hypothesis | Existing design simulation |
| --- | --- | --- |
| Anode pitch, diameter | 4 mm, 30 µm | 3 mm, 30 µm |
| Cathodes relative to wire plane | +2 mm pickup, −4 mm back | ±3 mm |
| Readout | Both coordinates on one cathode | One coordinate per cathode |
| Pattern | Interconnected 1.2 × 2 mm pixels, tan α magnitude 0.3 | 1.7 mm stereo strips, tan α magnitude 0.1 |
| Bias | +1600 to +1950 V | +2100 V archive |

The working hypothesis is that chambers 0 and 1 share this bulk geometry. A possible
difference in PCB grounding is unconfirmed. Neither PCB stack nor pixel weighting is simulated.
The older program names containing `p3` can refer to **3 mm pitch**. Inspect actual
geometry before reusing any field, response or archive.

## WSL quick start

From this branch's repository root, with Garfield++, CMake, C++17 and Python ≥3.9 available:

```bash
d=test/mwpc-stage-c/tb2026-prototype3
bash "$d/pilot.sh"
```

The helper uses the existing `~/na6p/install/garfieldpp` environment. Override with
`TB26_GARFIELD` or configure the intended Garfield environment first. It builds only this
target, runs CTest including a field-direction and angular-convention check, and launches
one matched track at 1600 and 1800 V. This is a smoke test. Review the logs, counters
and exit status before proceeding. Uncapped avalanches can be costly.

For a first 20-track exploratory scan, in a shell with the same Garfield setup loaded:

```bash
d=test/mwpc-stage-c/tb2026-prototype3
base="${TB26_WORK:-$HOME/na6p/tb2026-prototype3}"
source "${TB26_GARFIELD:-$HOME/na6p/install/garfieldpp}/share/Garfield/setupGarfield.sh"
python3 "$d/scan.py" run "$base/build/tb26_gain" "$base/scan20" --muons 20 --first-seed 260900
```

Default grid in V: 1600, 1650, 1700, 1750, 1800, 1825, 1850, 1875, 1900, 1925, 1950.
Use `--hv 1700 1800 1900` for a subset. The seed, grid, count, source and binary
hashes are frozen in each run's manifest. Resume with the identical command and
unchanged environment. A changed configuration requires a fresh directory. Use a
single writer per output directory. A failure leaves a pending folder with the log.
Completed event CSV checksums are verified before reuse. Never skip a failed event.
Keep the local Garfield version, environment and git revision with the results.

## What is generated

The gain target follows the [existing microscopic program](../../mwpc-avalanche/phaseB_native_muon_p3_noFW_penning057_2100_uncapped_v1.cxx)
for gas, collision model, single-electron start and endpoint proximity.
The input here is a **controlled MIP benchmark**. The default is a 20 GeV/c negative
muon normal to the chamber, with a uniform transverse phase over one pitch. This is
a modelling choice, independent of the actual incident ion and secondary spectrum.
The test includes neither the Pb target nor the reconstructed tracks from a run.

* Local x is across wires, y is the gap normal, z is along wires. TrackHeed starts
  1 µm inside the back side. Ar/CO₂ 70:30, 293.15 K, 760 Torr, B = 0, argon Penning
  probability 0.57 as in the prior model. These environmental values are assumptions.
* Generate primaries once per muon using a separate constant-field gas box with delta
  transport. Reuse positions and times across voltages with separate avalanche seeds.
  Count starts outside gas or in wire metal separately. All valid seeds enter the denominators.
* For gain only, translate starts by whole pitches into the central cell of 21 wires.
  Preserve original coordinates in the files. Both cathodes are grounded continuous
  planes. Use 0.1 eV isotropic starts and uncapped AvalancheMicroscopic. Fail on an
  invalid avalanche or lateral escape. No space charge, streamer or discharge prediction.
* Each track has `track.csv`, `primaries.csv`, `avalanches.csv`, `checksums.json` and
  `run.log`. Per-seed counts include ionisation callbacks and Garfield's separate ion
  counter. Review any disagreement before interpreting the response. Attached endpoints
  (status −7) are counted separately. The collection proxy is a nonattached endpoint
  within 1.5 radii of an anode. Inspect other endpoints and test this choice.
* `results/summary.csv` reports Σ births / Σ valid Heed electrons and Σ collected /
  Σ valid Heed electrons, zero fraction, per-primary SD and CV, primary statistics,
  fraction of seeds giving collection, fraction of endpoints collected and hemisphere
  asymmetry. The ion gain SE uses the sample SD of (births − gain × primaries) per
  muon times √N / Σ primaries. It is blank for N=1. Voltage points are paired.
* `results/events.csv` retains per-track totals including empty events.
  `results/angles.csv` counts ion births in 10° bins around the nearest wire from
  −180° to 180° measured from +x toward +y. `results/gain.svg` shows simulated gain.
  Increase statistics and check convergence before quoting estimates.

## Compare a private run log

Optional dependency: openpyxl. Supply an existing local workbook as the first argument.
Keep the workbook, extracted values, plots, presentations and all private sources outside git.

```bash
d=test/mwpc-stage-c/tb2026-prototype3
base="${TB26_WORK:-$HOME/na6p/tb2026-prototype3}"
python3 "$d/scan.py" compare "$HOME/MWPC NA60+ RunLog.xlsx" "$base/comparison" \
  --summary "$base/scan20/results/summary.csv"
```

Omit `--summary` to draw only the beam points. Use a new comparison folder each time.
The importer reads the August workbook's `log` tab, follows chamber switches, keeps
individual runs with numerical MPVs, and flags selected cautionary comments without
silently cutting them. A fresh Excel calculation may be required for formula caches.
The SVG marks flagged runs with open symbols. Review the flags and run selections in
`inferred.csv`. The scan deliberately avoids fitting the gas parameters to those points.

The threshold column records the excess above baseline. Nominal charge cut = mV / (mV/fC).
The provisional spreadsheet convention inferred from populated rows is
`2 × MPV_ADC × 0.8 × 6240 / (50 × electronics_gain_mV_per_fC)`.
The factor 2, ADC scale, primary count and total charge observable require confirmation.
Missing cached gains are labelled reconstructed. Disagreement over 1% with the cached
value stops the import. These are spectrum-derived estimates from selected clusters.
The simulation ratio is direct ion production per primary. The overlay is a diagnostic
of scale and trend. It cannot establish absolute gain calibration or track efficiency.

Run the Python-only tests with `python3 test_scan.py` in this directory. The tests cover
the ratio, empty events, angle totals, simulated subprocess failure, resumption, damaged
files and synthetic run-log rows. No actual beam data is bundled.
