# Linear VMM3a replay of the central33 977-muon waveforms — 2026-12-22

Status: **run on WSL 2026-12-22 (commit f08be13); results at the end, read from the user's run folders.**
Branch: `dev/claude-vmm3a-replay-20261222`, based on `a1b1c41`. Not merged.

## Purpose

This step replays the archived central33 v2 K2A strip currents of the 977 muons through two linear front ends:
- the repository's CR-RC³ stand-in;
- the nominal three-pole VMM3a response.

All detector inputs stay fixed. The steps are:
1. Save the unthresholded channel peaks.
2. Check the code against the repository reader, the archived CR-RC³ results and the supplied kit.
3. Only then apply the provisional discriminator settings, as a separate step.

## Inputs

The input is `~/na6p/primary_lut_2100_runs/pi_c33_977_v1/run/`: `run.json`, `events.csv`, `waveforms.f32` and `clouds_flagged.csv`. It is documented in `../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md`.
- Kernel `44ffdfa7…`.
- 977 STRICT muons; omitted charge 0.

Each record holds ion currents plus sparse prompt-electron currents, in fC/ns, as 700 bins of 10 ns. The archive is read with the repository reader, `mip_chain_c33.Run.waves`. The kit's stand-alone decoder is used only as an independent check.

The geometry is that of the archive, and nothing here changes it:
- double-sided, 3 + 3 mm gas, 3 mm anode pitch;
- two instrumented cathodes, strip tan α = ±0.1, 1.7 mm strip pitch;
- 30 µm wires, +2100 V, Ar/CO₂ 70:30;
- the current U/V sign convention.

## Definitions

- **Input.** For each strip (one electronics channel per K2A strip label), ion plus prompt-electron current. All strips are kept, signed tails included, and nothing is rectified.
- **CR-RC³.** `primary_lut.crrc_step`, imported unchanged. Impulse (t/τ)³e^(−t/τ) with τ = Tp/3, unit peak.
- **VMM3a.** The ATLAS `VMM_Shaper.cxx` rounded poles and residues, written in real form with x = 1.5 t/Tp:
  f(x) = 1.584 e^(−1.263x) + e^(−1.149x)[−1.584 cos 0.786x + 0.230 sin 0.786x].
  The function is normalised by its own maximum, found numerically and not copied: x_peak = 1.48361257733, f_max = 0.168248154480.
  The ATLAS Micromegas ion-flow factor and the absolute prefactor are omitted, because K2A already supplies the ion current.
- **Exact bin integration.** Box responses are built from the closed-form step functions and convolved by FFT. The mesh convention is that of the repository: samples at the end of each fine step, window 0–7000 ns, mesh 1 ns or 0.25 ns.
- **Calibration.** Unit peak for a delta charge, so outputs are in fC-equivalent. The replay applies no gain, baseline, noise, threshold, time window, neighbour logic, multiplexing, dead time or digitisation.
- **Recorded per channel:** the peak and its time.
- **Recorded per plane:**
  - the plane-sum peak, for the legacy comparison only;
  - the largest channel peak, which is the electronics observable;
  - the sum of channel peaks;
  - window-end flags (peak time ≥ 7000 ns − Tp).

## Provisional discriminator (separate command)

A channel fires if gain × unthresholded channel peak ≥ threshold. The threshold is the excursion above the channel baseline in the signal direction. The defaults are 3 mV/fC with 40, 60 and 80 mV, i.e. equivalent peaks of 13.33, 20.00 and 26.67 fC. Gain, thresholds, filter and Tp are all options.

A plane passes if any of its channels fires; the plane sum never enters the decision. Counts of U, V, either and both are given over **all 977 valid events**. The same counts are also given on the 929 muons accepted by the frozen kernel, for comparison with the legacy regression.

**This is provisional, pending the electronics colleague.** Only the "excursion above baseline" meaning is implemented. If the settings are absolute voltages or DAC codes, the measured baseline and conversion are needed first. The output is not a detector efficiency.

## Checks

### `selftest` (no archive needed, passes here)

- **VMM response:** the constants match the brief; the samples at t/Tp = 0.25–3 agree to 5 × 10⁻⁹; the area is 1.617914 Tp; the response is causal; the peak is at 0.98908 Tp.
- **Step functions:** they equal the kit to 10⁻¹⁰ and Gauss quadrature to 2 × 10⁻¹¹. The CR-RC³ step equals the kit.
- **FFT path:** equals the direct exact bin sum to 10⁻¹⁰ at 1 ns and 0.25 ns. The CR-RC³ path equals `primary_lut.shape_binned` bit for bit.
- **Synthetic archive** in the `k2a_waveforms_central33` layout:
  - the repository reader and the kit decoder give identical currents;
  - CR-RC³ peaks equal `mip_chain_c33.shaped`;
  - `replay`, `verify` and `thresholds` run end to end;
  - the "both" count is reproduced independently;
  - existing outputs are never overwritten.

### `verify` on the real archive

1. The repository reader and the kit decoder must agree exactly, for every current of all 977 muons.
2. CR-RC³ lead and sum peaks (all Tp) must agree with the archived `pi_c33_977_v1/analysis/mip_events.csv` to within 10⁻⁹ relative.
3. VMM peaks must agree with the kit's FFT path and with its direct integration to within 10⁻⁹ relative. This runs on about 60 muons plus muon_0587 by default, or on all with `--all-vmm`.

## Commands (WSL)

These are in the branch report and the chat. Every command writes to a new folder under `~/na6p/primary_lut_2100_runs/vmm3a_replay_v1/` and refuses to overwrite.

## Not done here

- Noise, baseline and trim, ADC/TDC, peak capture and timing;
- neighbour logic (`sng`) and the channel-to-chip map;
- multiplexing, dead time and buffers;
- saturation and recovery (`stlc`, `sbip`, `srec`, `stgc`);
- measured transfer function or gain.

All of these need the run's configuration export and calibration data. Nothing has been tuned to an assumed efficiency.

## Files

| File | Role |
|---|---|
| `vmm_replay_c33.py` | `selftest`, `replay`, `verify`, `mesh`, `summary`, `example`, `thresholds` |
| `kit/vmm_reference.py`, `kit/central33_replay.py`, `kit/NA60_VMM3a_handoff_v3.md`, `kit/mip_events.csv` | supplied kit, **unchanged** (SHA-256 recorded in every replay manifest); the CSV is the older 929-usable regression file, kept separate |

## Results — WSL run 2026-12-22 (read from `~/na6p/primary_lut_2100_runs/vmm3a_replay_v1/`)

Inputs: `waveforms.f32` with SHA-256 fe55f02f…, `events.csv` 6daa5fdb…, kernel 44ffdfa7…. All 977 muons are STRICT, with 22,608 channels per filter and Tp. Python 3.12.3, NumPy 1.26.4.

**Checks.**
- selftest: PASS.
- Kit tests and `central33_replay.py --check`: PASS. The frozen regression reproduces [256, 259, 277, 238], [105, 102, 116, 91] and [53, 51, 58, 46].
- `verify`: PASS.
  - The repository reader and the kit decoder agree exactly on 1,954 planes (max |difference| 0).
  - CR-RC³ lead and sum peaks match the archived `analysis/mip_events.csv` (SHA-256 3f43ebc7…) in 15,632 values, max relative difference 2.2 × 10⁻¹⁶.
  - VMM matches the kit on 504 plane × Tp cases: 1.4 × 10⁻¹⁴ against its FFT path, 6.6 × 10⁻¹⁵ against its direct integration.

**Mesh.** Changing the output mesh from 1 ns to 0.25 ns changes channel peaks by at most:

| Tp | max change (fraction of the plane's lead peak) |
|---:|---:|
| 25 ns | 2.1 × 10⁻⁴ |
| 50 ns | 7.0 × 10⁻⁵ |
| 100 ns | 2.0 × 10⁻⁵ |
| 200 ns | 6.1 × 10⁻⁶ |

No peak time moves by more than 1 ns. The 1 ns mesh is therefore sufficient, and the results below use it. No plane-sum peak falls in the last Tp of the 7 µs window.

**Unthresholded peaks.** Means over 977 muons, U plane; V agrees within 0.5%. Peaks are divided by the avalanche ion (birth) charge.

| Tp | CR-RC³ plane sum | VMM plane sum | VMM/CR-RC³ − 1 (sum, both planes) | CR-RC³ lead channel | VMM lead channel | VMM/CR-RC³ − 1 (lead) |
|---:|---:|---:|---:|---:|---:|---:|
| 25 ns | 6.238% | 6.645% | +6.52% | 1.896% | 2.019% | +6.52% |
| 50 ns | 8.900% | 9.333% | +4.86% | 2.704% | 2.835% | +4.85% |
| 100 ns | 11.597% | 12.034% | +3.77% | 3.523% | 3.656% | +3.77% |
| 200 ns | 14.313% | 14.753% | +3.06% | 4.350% | 4.484% | +3.07% |

The CR-RC³ column reproduces the archived central33 values (6.24, 8.90, 11.60 and 14.31%).

The direct replay supersedes the interpolation estimates of the handoff brief, which were:

| Tp | brief, coarse inputs | brief, withheld-peak fits | direct replay |
|---:|---:|---:|---:|
| 25 ns | +5.73% | +7.50 / +7.81% | +6.52% |
| 50 ns | +5.46% | +4.83 / +4.90% | +4.86% |
| 100 ns | +3.65% | +3.74 / +3.75% | +3.77% |
| 200 ns | +2.88% | +2.89 / +3.04% | +3.06% |

At 200 ns the lead-channel peak is 9.93 fC-equivalent (VMM, U, median) and 86.2 fC-equivalent (99th percentile).

**Provisional thresholds.** Tp = 200 ns, 3 mV/fC, threshold = excursion above baseline, one channel per strip, no noise, timing or neighbour logic. Counts of U / V / either / both:

| Threshold | VMM, 977 muons | CR-RC³, 977 muons | CR-RC³, frozen 929 | Plane sum used instead (wrong; VMM, 977) |
|---|---|---|---|---|
| 40 mV (13.33 fC) | 299 / 302 / 319 / 282 (28.9%) | 279 / 283 / 301 / 261 (26.7%) | 256 / 259 / 277 / 238 | both 916 |
| 60 mV (20.00 fC) | 131 / 126 / 140 / 117 (12.0%) | 122 / 119 / 133 / 108 (11.1%) | 105 / 102 / 116 / 91 | both 773 |
| 80 mV (26.67 fC) | 72 / 66 / 74 / 64 (6.6%) | 65 / 62 / 70 / 57 (5.8%) | 53 / 51 / 58 / 46 | both 601 |

- On the frozen 929, CR-RC³ with central33 reproduces the legacy regression exactly.
- The 48 muons that the frozen kernel had refused (a high-ionisation tail) add 23, 17 and 12 "both" events with VMM.
- The VMM shape raises "both" by 7–12% relative to CR-RC³. This is the +3% amplitude acting on the steep part of the lead-channel distribution near threshold.
- muon_0587, with the archived numbers for CR-RC³: lead-channel U/V peaks are 27.0 / 28.1 mV, below all three thresholds. The plane sums are about 92 / 96 mV, which would pass all three.

Every number here is a simulation of the nominal linear front end at the simulated gas gain (mean 35.9 × 10³ ions per Heed electron). None is a measured efficiency. In this model the 200 ns VMM lead-channel median is about 30 mV at 3 mV/fC. The threshold outcome therefore depends directly on the absolute gas gain and electronics gain. Both are uncalibrated and were not tuned here.
