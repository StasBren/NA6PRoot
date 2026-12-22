# Stages B–E on the linear VMM3a replay — 2026-12-22

Status: **code and synthetic tests only; WSL results go here.**
Branch: `dev/claude-vmm3a-performance-20261222`, a child of `dev/claude-vmm3a-replay-20261222` at 373e0d3. Not merged.

## Decisions taken from the review

- **Front end.** Nominal linear VMM3a, Tp = 200 ns, 1 ns output mesh.
- **CR-RC³.** Retired from defaults, analysis and plots. `vmm_replay_c33.py` now defaults to `--filters vmm --tp 200`. CR-RC³ stays available only to reproduce historical results, and those outputs are unchanged.
- **Input.** Analysis uses the validated 977-event replay (`vmm3a_replay_v1/replay_1ns`, VMM rows at 200 ns) without recomputing it.

## `vmm_performance_c33.py analyze`

### Gates (exit code 1 on any failure)

Inputs:
- unique (event, plane, strip) keys;
- the replay events match the run's accepted events;
- exactly one U and one V record per event;
- plane lead = largest channel peak;
- truth exists for every event;
- primary counts agree between the extract and `events.csv`;
- optional: truth equals `pi_questions` `strips_per_muon.csv`.

Logic:
- the nominal counts are reproduced (977, native gas gain, 3 mV/fC):

  | Threshold | U | V | Either | Both |
  |---|---|---|---|---|
  | 40 mV | 299 | 302 | 319 | 282 |
  | 60 mV | 131 | 126 | 140 | 117 |
  | 80 mV | 72 | 66 | 74 | 64 |

- detection fractions are monotone in the threshold;
- the effective-threshold path gives the same decision as explicit amplitude scaling;
- configurations with identical Q_cut give identical results;
- neighbour recording leaves independent detection unchanged.

`vmm_replay_c33.py verify` now exits with 1 on failure.

### Native gas gain and scaling

- **Native gas gain:** Σ `ion_births_exact` / Σ `n_primaries` over the extract, zero-ion primaries included. The charge-based value Σ `charge_fC` / (e Σ `n_primaries`) is reported alongside.
- **Other gas gains** use A_scaled = A_native · G_gas / G_native.
- **Effective threshold:** Q_cut = V_th / G_el · G_native / G_gas. Every threshold decision is made on the native peaks.

### Stage B: gain and threshold scan

- **Grid:** gas gain {native, 50,000, 80,000} × G_el {1, 3, 4.5, 6, 9, 12, 16} mV/fC × V_th {40, 60, 80} mV, plus the unthresholded reference.
- **Continuous curves:** 49 values of Q_cut from 0.25 to 60 fC-equivalent.
- **Per point:**
  - U, V, either and both fractions, with Wilson 68% intervals;
  - triggered strips per plane, mean and histogram;
  - single-strip fraction;
  - leading-strip amplitude distributions.
- **Paired identities:** `per_event.csv` holds lead_U and lead_V. Every decision is lead ≥ Q_cut, so each event's outcome under any configuration can be reproduced from it.
- **Minimum electronics gain** for 90, 95, 98 and 99% "both", per gas gain and threshold:
  - from the (1−f) order statistic of min(lead_U, lead_V);
  - bootstrap 68% interval;
  - nearest available VMM setting at or above it (0.5, 1, 3, 4.5, 6, 9, 12, 16 mV/fC), or "not reachable".

### Stage C: clusters and neighbours

- **Mode 1:** independently triggered strips only.
- **Mode 2:** plus their immediate physical neighbours (label ±1 inside the contiguous simulated window).
  - Non-recursive: forced neighbours never trigger further neighbours or establish detection.
  - A forced strip with amplitude ≤ 10⁻⁶ × the plane's largest |peak| is "recorded-empty" (numerical zero or negative) and never counts as a hit.
  - Neighbours beyond the simulated window are counted.
- **Clusters:** contiguous recorded strips with positive amplitude.
- **Selected cluster:** largest summed amplitude; an exact tie goes to the cluster holding the leading strip. No Monte Carlo truth is used.
- **Reported:**
  - multiplicity, size histogram, mean size, single-strip fraction;
  - recorded fraction of the positive amplitude;
  - U/V amplitude asymmetry;
  - neighbour share of the reconstructed amplitude.

### Stage D: reconstruction

- **Centroid:** amplitude-weighted over the selected cluster.
- **Truth:** exactly as `pi_questions.py strips` — track strip coordinate at mid-gap, U = (w − 0.1u)/1.7 mm, V = (w + 0.1u)/1.7 mm.
- **Residuals:** Δw = 0.85 (d_U + d_V) mm, Δu = 8.5 (d_V − d_U) mm.
- **Unthresholded reference:** every channel with peak > 10⁻⁶ × the plane's largest |peak|. Stability against 10⁻³ is reported.
- **Statistics:**
  - bias, std, RMS, σ68 (half the 16–84% interval) with bootstrap errors;
  - 95% interval;
  - tail fraction beyond 3 σ68.
- **Common subsets:** each configuration on its own accepted events, and on a common subset — events accepted at 80 mV / 3 mV/fC for the discrete table, and at the strictest grid point still holding ≥ 50 events for the curves. With and without neighbours the accepted samples are identical by construction (checked).
- **Dependence:** cluster size, |θ_w|, anode distance and strip phase.

### Stage E: parallax

- **Fit:** v_eff per plane, through the origin, residual = v_eff · g with g = (dw/dv ∓ 0.1 du/dv)/1.7 per mm. Signed slopes come from the extract endpoints.
- **Dependence:** Q_cut, mode, cluster size and |θ_w|.
- **References:** integrated charge to 100 ns and 500 ns on the same events.
- **Correction:** two-fold cross-validated, with the halves set by a SHA-256 of the event ID. Δu and Δw are reported before and after.

### Outputs

- `per_event.csv`, `per_config.csv`, `curves_qcut.csv`, `min_gain.csv`;
- `resolution_common_subsets.csv`, `resolution_dependence.csv`, `parallax.csv`;
- `reference_unthresholded.csv`, `summary.json`, `gates.json`;
- `figures/01–11` (PNG and PDF);
- `root_inputs/` for `vmm_performance_root.C`, which writes `root/vmm_performance.root` and the key canvases. The macro is not run here (no ROOT in the sandbox).

## Other commands

- **`firstpeak`.** On the actual waveforms: how often the first local peak after the threshold crossing is lower than the global maximum, by more than 1% or 0.1%, or more than 5 ns earlier. Separately, the threshold-crossing-time convergence between the 1 ns and 0.25 ns meshes.
- **`occupancy`.** A realistic-environment proximity check with no simulation. It uses the 147 complete parametric Pb–Pb collisions at 40 AGeV in `mixed_crossings_100000_v1/crossings.csv`: a π/K/p cocktail plus a forced J/ψ, with FTFP_BERT transport. For every muon crossing it finds the nearest other charged crossing in the same collision and chamber, in U and V strip units. Limits: one collision per event, no pile-up from other collisions, not rate-calibrated, and not the collaboration's FLUKA reference.
- **Larger angular sample (optional, cheap).** `strip_incidence_v2/native` holds 35,802 usable muon crossings from the same 147 collisions, with full fast-chain waveforms (LUT2 + central33). It can be replayed (`replay … --expect-events 0 --allow-bounded`) and analysed with `--no-nominal-gate`. This replays existing waveforms; no new simulation is involved.

## Limitations of the gas-gain scaling (stated in every output)

- **Amplitudes, not avalanche statistics.** Scaling multiplies all amplitudes, so the relative event-to-event and strip-to-strip fluctuations stay those of the native avalanches. A real gain change alters avalanche statistics (Polya shape, fraction of zero-ion primaries), the spatial extent of the ion cloud (r_eff and the angular moments) and the prompt-electron share.
- **Missing effects.** Space charge, saturation and any Penning-transfer or field dependence are not included. The Garfield++ gas parameters, Penning transfer and K2A kernel are unchanged.
- **Noise.** Without electronic noise, higher gas gain or electronics gain only helps. Real thresholds are set relative to noise, so the high-gain points are upper bounds.
