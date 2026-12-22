# August 2026 MWPC Prototype 3 | Stage A

**Status** — independent development target, reviewed (see [the review](REVIEW_CLAUDE_20261222.md)).
Python reduction tested with synthetic tracks and the real workbook. The C++ compiles against
stub headers with the installed Garfield++ signatures; the real build, field check, pilot and
scan are pending in WSL. See [Claude handoff](CLAUDE.md). The existing 2100 V simulation and
VMM analysis remain independent.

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

The helper uses the existing `~/na6p/install/garfieldpp` environment (override with
`TB26_GARFIELD`) and writes into `~/na6p/tb2026-prototype3` (override with `TB26_WORK`)
under the tag `review1` (override with `TB26_TAG`). It records the environment, runs the
Python tests, builds into `build-review1`, runs CTest, prints the field check, runs 2000
Heed-only tracks for primary statistics and one matched track at 1600 and 1800 V.
Every output folder must be new: a second run needs a new `TB26_TAG`.

The exploratory campaign, 20 tracks at all 11 voltages, in a shell with the same set-up:

```bash
d=test/mwpc-stage-c/tb2026-prototype3
base="${TB26_WORK:-$HOME/na6p/tb2026-prototype3}"
source "${TB26_GARFIELD:-$HOME/na6p/install/garfieldpp}/share/Garfield/setupGarfield.sh"
export TB26_GARFIELD_REV="$(git -C ~/na6p/src/garfieldpp rev-parse HEAD)"
python3 "$d/scan.py" run "$base/build-review1/tb26_gain" "$base/scan20-760Torr" \
  --muons 20 --first-seed 260900 --jobs "$(nproc)"
```

Default grid in V: 1600, 1650, 1700, 1750, 1800, 1825, 1850, 1875, 1900, 1925, 1950.
`--pressure` (Torr) and `--temperature` (K) set the gas conditions (default 760, 293.15);
use the measured beam-test values when known, in a separate output folder.
The seed, grid, count, gas conditions, source and binary hashes are frozen in each run's
manifest. Resume with the identical command and unchanged environment (`--jobs` may change).
A changed configuration requires a fresh directory. Use a single writer per output directory.
A failure leaves a pending folder with the log. Completed event CSV checksums are verified
before reuse. Never skip a failed event.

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
  `run.log`. End points are classified as attached, collected (within 1.5 radii of an
  anode), on a cathode plane, or other. Per-seed counts include ionisation callbacks and Garfield's separate ion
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

## Compare with the run log

Optional dependencies: openpyxl, matplotlib. Keep the workbook, extracted values, plots,
presentations and all private sources outside git.

```bash
d=test/mwpc-stage-c/tb2026-prototype3
base="${TB26_WORK:-$HOME/na6p/tb2026-prototype3}"
python3 "$d/compare_gain.py" gain "$HOME/MWPC NA60+ RunLog.xlsx" "$base/comparison-scan20" \
  --summary "760 Torr, 293 K=$base/scan20-760Torr/results/summary.csv"
```

`gain_vs_hv.png/pdf` shows chambers 0 and 1 in separate panels, the run-log estimates by
electronics gain (open markers: flagged runs), the Prototype 3 simulation, and the earlier
design-geometry simulation with its HV scaled to equal wire charge (an independent
prediction, see the review). `comparison_table.csv` lists every run with the simulated gain
at the same HV. `scan.py compare` still writes the plain SVG and `inferred.csv`.

The importer reads the `log` tab, follows the chamber markers, keeps individual runs with
numerical MPVs, and flags cautionary comments without cutting them. The spreadsheet formula is
`Gain = MPV × 0.8 × 6240 / 50 × 2 / G_el` (cells V3, V4, V5). The factor 2, ADC scale,
primary count and charge observable are unconfirmed; see the review, item 11. These are
spectrum-derived estimates from selected clusters. The simulation ratio is ion production per
primary electron. The overlay shows scale and trend; it cannot establish absolute calibration
or efficiency.

Primary statistics from the Heed-only mode:

```bash
python3 "$d/compare_gain.py" primaries "$base/primaries-review1/heed_primaries.csv" "$base/primaries-stats-2"
```

Run the Python-only tests with `python3 test_scan.py` in this directory. They cover the ratio,
empty events, angle totals, simulated subprocess failure, resumption, parallel execution,
damaged files and synthetic run-log rows in both plain and Excel-float form.
No beam data is bundled.

## Stage B1/B2: signal on the continuous cathodes (no pixels)

`signal.cxx` (`tb26_signal`) reuses the Stage A gas, Penning, geometry and Heed source (the same
seed gives the same primaries). For one track at one voltage it records, on the 2 mm readout
plane, the 4 mm back plane and the anodes, the prompt electron current of every microscopic
avalanche and the current of up to 500 ions per avalanche drifted with `DriftLineRKF`
(scaled to all ion births), 0-4 us in 1 ns bins, plus the final induced charges from the
weighting potentials at the ion start and end points. Ion mobility: Ar+ in Ar, the provisional
surrogate of the earlier design-cell work; CO2+ in CO2 brackets it. `tb26_signal --check`
verifies the weighting potentials (sum to 1, readout = 1 on its plane, 0 on the wires).

`stage_b.py analyze` gives f_peak(Tp), the VMM3a peak on the readout plane over the avalanche
charge, for Tp = 25-200 ns, per track and per avalanche grouped by the gap the primary started
in (`b1_by_gap.csv`). Avalanches stay on the side of the wire the electron came from and their
ions return to that side's cathode, so the final readout charge follows where the track ionised
(about the 2 mm gap's share of the charge on average, not 2/3). Check: readout + back + anode
final charges sum to zero.
`stage_b.py observable` predicts the most probable U+V cluster charge (whole readout plane,
no pixel thresholds: an upper bound) from the Heed primary counts per gap (`tb26_gain
--primaries`), the Stage A per-electron gains per gap and the B1 f_peak per gap, and compares it run by run with the logged MPV in ADC counts and
fC-equivalent, with no factor 2 and no assumed primary count. It also reports what the
run-log formula returns for the simulated spectrum compared with the true simulated gain.
`python3 stage_b.py selftest` checks the shaper (unit peak, linearity, peaking time) and the
mode estimator. Pixel weighting fields are not part of this stage.
