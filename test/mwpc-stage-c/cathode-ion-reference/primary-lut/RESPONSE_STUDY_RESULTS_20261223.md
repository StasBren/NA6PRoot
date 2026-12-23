# Basic MWPC response study: results (2026-12-23)

Branch `dev/claude-mwpc-response-study-20261223`. Plan, inventory and costs: `RESPONSE_STUDY_PLAN_20261223.md`.
Code: `mwpc_response.py` (+ `atlas_style.py`, `strip_pitch_scan.py`). Outputs (WSL):
`~/na6p/primary_lut_2100_runs/response_study_v1/` — `extract/`, `extract_pitchscan/`, `figs_v2/study{1,2,2sep,3,4,6,7}`,
`study5/`, `timing/`, `study8/`, `study8cmp_v2/`; VMM3a native replay `vmm3a_replay_v1/replay_native_1ns`,
`vmm3a_performance_v1/native35k`. Every number below is read from those outputs (CSV/JSON next to each figure).

Configuration everywhere: 2100 V, Ar/CO2 70:30, Heed → frozen LUT2 → frozen central33 K2A (kernel `44ffdfa7…`),
strip currents 0–7 µs in 10 ns bins, no electronics/noise/threshold unless stated. Strip coordinate U = (w − 0.1u)/1.7,
V = (w + 0.1u)/1.7 (strip units); w_reco = 0.85 (U + V) mm, u_reco = 8.5 (V − U) mm; truth at mid-gap; σ68 = half the
16–84 % interval. "Native" sample: 35,802 Geant4 muon crossings, 35,356 with |θw| < 45° used throughout.

| Source of each result | |
|---|---|
| Existing data | studies 1, 3, 4, 5, 6, 7, 8 (native + controlled angle scan, `strip_incidence_v2`) |
| New simulation | study 2: 90,000 vertical muons across one strip pitch (`strip_incidence_pitchscan_v1`, unchanged chain) |
| Existing tools, new sample | VMM3a linear replay (Tp 200 ns) of the 35,802 native crossings (all 9 gates pass) |
| Analytical / model | window-loss estimate, bias separation (model built from the scan's own sharing + measured tail) |

## Corrections to earlier statements

- **7 µs is not the full ion drift.** It is the end of the K2A window. Field near the wire ≈ 318 V / r, ion mobility
  ≈ 1.5 cm²/V/s → ions are ≈ 0.8 mm from the wire at 7 µs and need ≈ 50 µs to reach the cathode. Fixed in
  `cluster_shape_atlas.py`, the cluster-shape slide figure and its notes.
- **The window is not always 11 strips** (strips under the track's ionisation ± 5: 11 for 40 % of planes, 12 for 50 %,
  up to 63), and **no integrated strip charge is negative** (v9 reconstruction slide corrected).
- **The 1.46-strip RMS width is measured inside the window.** Adding the extrapolated tail (0.33 % of the charge beyond
  ±5.5 strips, at ≈ 6 strips) gives ≈ 1.50 strips (1.49–1.52). RMS shrinks fast with truncation: 1.40 for 9 strips.

## Study 1 — individual muons (scan sample; event closest to its class median avalanche charge)

Classes (events in class): vertical at the cell centre (24), at the cell boundary (32), θw = 45° (150), θu = 20° (300);
unusual = native crossing with the largest Heed cluster. At 100 ns:
- centre: 46 primaries, 41 avalanches, Q_aval 325 fC, one anode; Q_U 40.5, Q_V 38.3 fC; Δw +23 µm, Δu −58 µm;
- boundary (d = −1.50 mm): two anodes (0.73 / 0.27); Δu +685 µm;
- θw = 45°: Δw −624 µm, Δu −1.44 mm (parallax);
- θu = 20°: Δw +16 µm, Δu +309 µm;
- unusual (native_00013353): one 31.6 keV cluster of 1,125 electrons; 1,188 primaries, Q_aval 6,800 fC; both centroids
  pulled by ≈ 2 strips: Δw −3.5 mm, Δu −3.8 mm.

## Study 2 — scan across one strip pitch (new simulation, 2,000 vertical muons per point, on an anode)

- Charge sharing is symmetric about the strip centre to < 0.1 % (max |f_k(δ) − f_−k(−δ)| = 0.0009).
  Strip under the track 31.7 % at the centre; two strips share 28.6 % each at the boundary.
- **Periodic w bias** (median, robust to δ-electron tails): +10.5 µm at δ = −0.75 mm, −13.4 µm at δ = +0.70 mm, ≈ 0 at
  the centre and at the boundary. 100 and 500 ns identical; same at d = 0.75 and 1.25 mm.
- **Cause (study2sep):** a model built only from the scan's own sharing curves plus the measured exponential tail
  (×0.327 per strip) reproduces it: r = 0.989 (100 ns), 0.988 (500 ns). Window truncation 8.5 µm RMS; discrete sampling
  only a flat −1.4 µm. Exception: at the boundary the run's window is 12 strips (symmetric), the model assumes 11.
  → the periodic bias is an artefact of the finite K2A window, not detector physics.
- σ68(w) at a fixed point: 21–23 µm mid-strip, 25–26 µm within 0.1 mm of the boundary (worse, not better).
- **u at a fixed point** (median Δu, σ68): d = 0: ≈ 0, 21 µm; d = 0.75 mm: −0.60 mm, 17 µm; d = 1.25 mm: −1.05 mm, 9 µm
  (100 ns; −0.50 and −0.92 mm at 500 ns). u_reco follows only ≈ 20 % (100 ns) – 30 % (500 ns) of the displacement from
  the anode, with very small spread: the realistic 0.71 mm u resolution is mostly a response curve, not noise.
  Hypothesis, not tested: inverting that curve (with its angle dependence) could improve u substantially.

## Study 3 — strips needed (native, paired, 100 ns)

| strips (lead ± n) | charge kept | σ68(w) mm | σ68(u) mm | Δσ68(u) vs full | \|Δu\| > 1 mm |
|---|---|---|---|---|---|
| 1 | 30.1 % | 0.406 | 3.78 | +430 % | 78 % |
| 3 | 72.8 % | 0.265 | 2.32 | +225 % | 66 % |
| 5 | 90.9 % | 0.161 | 1.23 | +72 % | 42 % |
| 7 | 97.2 % | 0.120 | 0.82 | +14 % | 21 % |
| 9 | 99.3 % | 0.112 | 0.73 | +2.4 % | 12 % |
| 11 | 99.96 % | 0.111 | 0.717 | +0.4 % | 9.0 % |
| full window | 100 % | 0.111 | 0.714 | — | 8.6 % |

u needs ≈ 9 strips, w ≈ 7. Requested strips outside the window: 0.1 % of events, only at ± 5. 500 ns: same pattern
(full window σ68(u) 0.66 mm). Charge outside the 11-strip window ≈ 0.33 % (bound 0.45–0.49 %).

## Study 4 — U/V charges and asymmetry (native)

- r(Q_U, Q_V) = +0.994 (100 ns), +0.983 (500 ns).
- r(Q_U/Q_aval, Q_V/Q_aval) = +0.357 at 100 ns, −0.980 at 500 ns.
- **Timing test confirms the cause of the 100 ns sign:** (Q_U + Q_V)/Q_aval at 100 ns vs the charge-weighted mean
  avalanche time (mean 25.9 ns, RMS 8.2 ns): r = −0.988. Within avalanche-time deciles r(f_U, f_V) at 100 ns is −0.90 to
  −0.98 (last decile, 37–75 ns wide, +0.75); at 500 ns −0.998 in every decile. Common timing makes the fractions move
  together at 100 ns; at fixed timing they redistribute (anticorrelate) as expected.
- A_UV = (Q_U − Q_V)/(Q_U + Q_V): mean +0.0001 ± 0.0002, RMS 0.029 (100 ns), 0.051 (500 ns); 68 % [−0.028, +0.028].
- A_UV is the avalanche's up/down split: r(A_UV, f_up) = 0.957 (f_up = avalanche charge above the anode plane).
- RMS(A_UV) does **not** fall with avalanche size or primary electrons: 0.025 → 0.031 across primary deciles, 0.039 in
  the top decile (δ electrons). The cause is not yet established.

## Study 5 — electron and ion signals (native, run waveforms)

Prompt electrons in K2A are a one-bin step (their ≈ 1 ns shape is not simulated); ions have full 10 ns structure.
Near-normal tracks (11,594 planes; 20–45° identical within 1 %):
- plane charge reached, relative to 7 µs: 4 % (0–20 ns), 24 % (50), 39 % (100), 51 % (200), 65 % (500), 75 % (1 µs);
- prompt-electron share of the charge so far: 30 % (20 ns), 16 % (50), 9.9 % (100), 7.7 % (200), 6.0 % (500),
  3.9 % (7 µs);
- plane current peaks at 35 ns (25–45 ns); t50 ≈ 190 ns, t90 ≈ 3.2 µs (of the 7 µs charge);
- neighbour currents: 4–9 % of planes have a negative bin, negligible integral — effectively unipolar here.

## Study 6 — what sets the cluster width (native, 100 ns)

- median 1.456 strips (U and V), 68 % 1.444–1.479; U − V: RMS 0.022 strips.
- independent of avalanche charge and primary electrons (medians within ± 0.002 across deciles; Spearman −0.009),
  of the position in the strip and of the distance to the anode.
- grows with |θw| (1.65 at 40–45°), with the number of anodes (≥ 3 anodes: 1.50–1.61, δ electrons), and for inclined
  tracks with time (1.457 at 0–20 ns → 1.51 at 100 ns).
- window truncation: RMS over 9 strips 1.40, 11 strips 1.454, full window 1.456; ≈ 1.50 with the extrapolated tail.

## Study 7 — profile vs integration time (native)

- normalised to its own total, the profile is unchanged from 50 ns to 1 µs (lead fraction 0.306, width 1.449 for
  near-normal tracks); longer integration mostly adds amplitude.
- but the spatial information changes: σ68(w) is best at the earliest times (20–45° tracks: 0.22 mm at 0–20 ns,
  0.38 mm at 100 ns — early charge comes from primaries near the anode, less parallax); σ68(u) for near-normal tracks
  0.78 (100 ns) → 0.66 (500 ns) → 0.59 (1 µs) → 0.37 mm (7 µs), for 20–45° tracks 0.82 → 1.01 → 1.15 → 2.27 mm.

## Study 8 — thresholds and VMM3a (idealised integrated charge; VMM3a replay of the same 35,802 crossings)

Idealised strip-charge threshold, 100 ns, VMM-study cluster rules (unit-checked):

| threshold | both planes | σ68(u) / σ68(w), hits only | + ±1 neighbours | mean cluster (strips) | \|Δu\| > 1 mm |
|---|---|---|---|---|---|
| none | 100 % | 0.72 / 0.111 mm | | 9.5 | 9.8 % |
| 1.69 fC | 99 % | 1.11 / 0.159 mm | 0.81 / 0.123 mm | 4.5 (6.5) | 37 % (20 %) |
| 2.40 fC | 95 % | 1.29 / 0.179 mm | 0.87 / 0.132 mm | 3.9 | 43 % |
| 3.42 fC | 90 % | 1.51 / 0.203 mm | 0.96 / 0.144 mm | 3.3 | 50 % |

At 500 ns the same efficiencies allow 2.87 / 4.08 / 4.87 fC. Five definitions of cluster size (0–100 ns): strips with
≥ 1 % of the charge 8.0; RMS width 1.46; fewest strips holding 90 % 5.1; strips above threshold and the selected cluster
depend on the threshold (4.5 and 6.5 with neighbours at the 99 % point).

**Comparison on the both-plane efficiency axis (study8cmp):** the idealised integrated-charge curves (100 and 500 ns)
and the VMM3a replay of the same native crossings coincide in σ68(u), σ68(w) and mean cluster size. At a given
efficiency, the 200 ns shaping does not change the spatial performance in this noise-free model. The 977-muon
microscopic sample gives somewhat better w (σ68 ≈ 0.20 vs 0.25 mm at 50 % efficiency): a different sample, not yet
explained.

## Open items

- Mechanism for the non-averaging A_UV spread (study 4).
- u response curve vs anode distance and angle (study 2 hint), and whether it can be inverted.
- Weighting-field check of the sharing curves (needs the kernel field table read on WSL).
- Microscopic vs fast-chain difference in w at low efficiency (study 8).
- Electronics noise, baseline and the real VMM3a thresholds (unchanged open item from the VMM3a study).
