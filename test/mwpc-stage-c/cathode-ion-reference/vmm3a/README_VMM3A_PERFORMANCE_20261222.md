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

---

# Results (WSL run, 22 Dec 2026, commit 300937a)

Output: `~/na6p/primary_lut_2100_runs/vmm3a_performance_v1/` (`micro977/`, `firstpeak_micro977/`,
`occupancy_147collisions/` (first version, superseded), `occupancy_147collisions_v2/`).
Sample: the 977 central33 muons, linear VMM3a, Tp = 200 ns, 1 ns mesh, no noise, double-sided 3+3 mm geometry.

## Validation

All 12 gates pass. These include the following:
- unique keys and complete joins;
- one U and one V record per event;
- lead strip = the largest channel, exactly;
- truth = `pi_questions` strips to 5.7e-14 strips;
- nominal counts reproduced exactly: 299/302/319/282, 131/126/140/117, 72/66/74/64;
- monotonic in threshold;
- effective-threshold path = explicit amplitude scaling: 0 differing decisions over 12 groups with equal Q_cut;
- neighbour recording changes no detection decision.

`n_primaries` is empty for all 977 rows of the archive's `events.csv`. The cross-check of primary counts against
`events.csv` therefore compared 0 events, and the charge-based gain estimate is not available. The native gain
comes from the event extract alone.

First peak against global maximum, at Q_cut = 1–26.7 fC (11,775 to 339 channels):
- The first qualifying peak is never > 0.1 % lower than the global maximum, nor > 5 ns earlier.
- Threshold-crossing time, 1 ns against 0.25 ns mesh: median 0.0005 ns, max 0.083 ns.
- So the global-maximum amplitude is exact for detection here, and the 1 ns mesh is sufficient.

## Native gas gain

G_native = Σ ion births / Σ Heed primaries = **35,959**. The mean of per-muon ratios is 35,921, and 16.8 % of
primaries produce no ions (included in the sum). The scale factors are 1.390 (50k) and 2.225 (80k).

## Stage B — both-plane detection (U and V lead strip ≥ threshold), 977 muons

| electronics gain | native 40/60/80 mV | 50k 40/60/80 mV | 80k 40/60/80 mV |
|---|---|---|---|
| 3 mV/fC  | 28.9 / 12.0 / 6.6 % | 48.6 / 25.0 / 12.8 % | 79.3 / 53.6 / 34.7 % |
| 6 mV/fC  | 73.8 / 46.3 / 28.9 % | 87.5 / 68.8 / 48.6 % | 98.4 / 90.4 / 79.3 % |
| 9 mV/fC  | 90.6 / 73.8 / 54.2 % | 98.2 / 87.5 / 75.8 % | 99.7 / 98.4 / 93.2 % |
| 12 mV/fC | 97.7 / 86.6 / 73.8 % | 99.3 / 95.9 / 87.5 % | 99.9 / 99.6 / 98.4 % |
| 16 mV/fC | 99.1 / 95.1 / 86.6 % | 99.8 / 98.7 / 95.9 % | 100 / 99.8 / 99.6 % |

Everything depends only on the effective lead-strip threshold Q_cut, expressed as native-gain charge. The
targets need these values (68 % bootstrap intervals in brackets):

| target | Q_cut needed |
|---|---|
| 90 % | ≤ 4.51 fC (4.36–4.60) |
| 95 % | ≤ 3.76 fC (3.65–3.90) |
| 98 % | ≤ 3.26 fC (2.99–3.40) |
| 99 % | ≤ 2.56 fC (2.31–2.69) |

Minimum electronics gain for 95 % / 99 %, with the nearest VMM setting:

| gas gain | 40 mV | 60 mV | 80 mV |
|---|---|---|---|
| native | 10.6 / 15.6 → 12 / 16 | 16.0 / 23.5 → 16 / none | 21.3 / 31.3 → none / none |
| 50k | 7.7 / 11.3 → 9 / 12 | 11.5 / 16.9 → 12 / none | 15.3 / 22.5 → 16 / none |
| 80k | 4.8 / 7.0 → 6 / 9 | 7.2 / 10.6 → 9 / 12 | 9.6 / 14.1 → 12 / 16 |

The nominal configuration (3 mV/fC, 40–80 mV, native gain) is a factor 3.5–7 above the threshold needed for 95 %.

## Stages C and D — residuals (truth at mid-gap; σ68 in mm), independent strips → + immediate neighbours

- Unthresholded reference (all 977): σ68(u) = 0.68, σ68(w) = 0.073.
- At a 99 % operating point (native, 40 mV, 16 mV/fC, Q_cut 2.5 fC):
  - u: 1.07 → **0.75**;
  - w: 0.129 → **0.091**.
- At a 95 % operating point (native, 60 mV, 16 mV/fC, Q_cut 3.75 fC):
  - u: 1.27 → 0.86;
  - w: 0.162 → 0.105.
- At the nominal 40 mV, 3 mV/fC point (282 accepted):
  - u: 1.92 → 1.19;
  - w: 0.218 → 0.148.
- Recording immediate neighbours improves σ68 by ≈ 30 % in both coordinates at every point, and brings u to
  within ≈ 10 % of the unthresholded value for Q_cut ≲ 2.5 fC.
- Common-subset comparison: the events that survive high thresholds are the large-charge ones (δ-electron
  events). On the 64 events that pass 80 mV, 3 mV/fC:
  - w σ68 is 0.23 mm even unthresholded (0.073 mm for all events);
  - thresholded: 0.38 mm (0.29 mm with neighbours).
  - Part of the apparent loss at high threshold is therefore event selection, not centroid degradation.

## Stage E — parallax

- v_eff (slope of residual against inclination, through the origin) from the unthresholded VMM peaks:
  - U: 0.29 ± 0.03 mm;
  - V: 0.16 ± 0.03 mm.
- For comparison, integrated charge gives U 0.24, V 0.15 mm at 100 ns, and U 0.32, V 0.13 mm at 500 ns.
- It is stable for Q_cut ≤ 10 fC (U 0.29–0.46 mm). Above that it becomes negative with large errors (n ≤ 213):
  not measurable.
- The 2-fold cross-validated correction changes u σ68 by only 1–2 % (0.676 → 0.665 unthresholded). Parallax is
  not a significant term at these inclinations.
- The U/V difference and any threshold dependence need the 35.8k native sample.

## Occupancy — 147 parametric Pb–Pb collisions at 40 AGeV, 35,814 muon crossings

The test is another crossing within k strips in both planes, at mid-gap, from the same collision only.

| | ≤ 1 strip | ≤ 3 strips | ≤ 10 strips |
|---|---|---|---|
| independent particle, all stations | 0.19 % | 1.39 % | 11.1 % |
| independent particle, station 0 | 0.45 % | 3.44 % | 24.9 % |
| muon's own Geant4 secondaries (already in the Heed signal) | 8.5 % | 9.6 % | 10.4 % |

The first version's 10.9 % within 3 strips was dominated by the muon's own δ-electrons (3,452 of 3,628 nearby e⁻).

Independent neighbours within 3 strips, by PDG:

| e⁻ | μ± | e⁺ | p | π± | K⁺ |
|---|---|---|---|---|---|
| 194 | 186 | 47 | 32 | 34 | 4 |

No signal is simulated, and there is no pile-up from other collisions inside the ion-tail window. Rates are not
calibrated, and the generator is the parametric cocktail (not FLUKA).

## Assumptions still open

1. Thresholds of 40/60/80 mV above baseline, 3 mV/fC and Tp 200 ns: provisional, pending the electronics colleague.
2. Linear gas-gain scaling: there is no space charge, avalanche saturation or change of the ion-cloud shape.
3. No noise, baseline, ADC, dead time or multiplexing. The ≈ 2.5–3.8 fC thresholds needed for ≥ 95 % must be
   compared with the real VMM3a noise at the strip capacitance, which is the next decisive input.
4. Only 977 events: parallax and the cluster-size/inclination dependences are statistics-limited.
5. Occupancy is geometric and from single collisions only.
