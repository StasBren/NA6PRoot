# Linear VMM3a replay of the central33 977-muon waveforms — 2026-12-22

Status: **code and synthetic tests only. Nothing below is a result until the WSL commands are run.**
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
