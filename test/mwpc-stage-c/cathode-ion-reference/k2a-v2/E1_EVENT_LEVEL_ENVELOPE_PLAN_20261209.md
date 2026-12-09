# E1 — event-level response, provisional electronics and source-envelope propagation (plan, Claude, 2026-12-09)

**Status.** This is a plan only. No code has been written and nothing has run.

**Context.** It implements E1 of `INDEPENDENT_DETECTOR_LEVEL_REVIEW_20261209.md` §8.

**Owner.** Claude (downstream validation), in parallel with ChatGPT's E0 (input contract) and E2 (ownership core). It does not touch frozen LUT2, the central33 kernel, the joint sources or any existing run. All output goes to fresh tags.

## 1. Decisions this experiment must enable

| # | Decision | How it is read off |
|---|---|---|
| D1 | Close the e± transport question (stop, or carry as a systematic) | Variant shifts against the tolerances in §6, using the stopping rule S2 of the review |
| D2 | Size the double-counting effect before E2 is finished | Bracket variant with and without gas-born direct daughters of H-owned parents |
| D3 | Whether crossing-level upstream files are acceptable for e± | Chord-placement variant against step-level placement |
| D4 | Which electronics knobs the detector observables are most sensitive to (shaping time, threshold, noise) | Sensitivity across the electronics grid. This prioritises the inputs to request for E3. |
| D5 | Deliver the event-level summation and electronics code | Needed for E3, E5 and E6 in any case |

## 2. Inputs (existing, hash-verified, read-only)

**Native mixed bank** `$R/mixed_crossings_100000_v1`:
- 147 collisions, 93,158 gas crossings, the existing H-source moments (75,975 computed), crossing times and chamber/plane identity;
- native `gasStepsMuonSpec` positive steps, with the exact original-ID map of `electron_gas_step_identity_v2`.

**Start with a fixed, predeclared subset of 30 collisions** (hash-selected on the event ID), then all 147 if the intervals are too wide.

**Signal-muon control** for resolution against angle: `strip_incidence_v2/native` (35,802 bank muons, existing waveforms).
- It is the baseline for the core/tail and angle bins with no background.
- Mixed-event signal muons give the same observables *in* background.

**Frozen models:** LUT2 `$R/lut_20261130T190842Z`, central33 kernel `44ffdfa7…`, `MUON_JOINT_V1`, `HADRON_JOINT_V1`. These are unchanged and hash-gated.

**Tools to reuse (verify the actual schemas before coding):**
- `mixed_full_geometry_fast_v2.py` (frames, H moments);
- the P1 / `edep_*` source helpers (Edep → binomial births → LUT2 moments);
- `k2a_waveforms_central33` (per-job 10 ns strip currents);
- `t_shaped_compare.py` (provisional CR-RC^n, threshold conventions).

## 3. Chain (all new code in a new folder, e.g. `event-level-e1/`)

1. **Sources per crossing (baseline V0):**
   - Fast μ/h in the supported domain: the existing H moments, unchanged (unrestricted; ownership is bracketed in V2).
   - e± and all unsupported charged particles: native Geant4 gas steps → W = 28.4 eV, binomial F = 0.2 → births uniform along the pre→post segment → LUT2 moments.
     - The pre-step point is the previous post point of the same track and visit. For the first step it is the crossing entry point. Log ambiguous cases as a separate class; do not drop them.
   - Every crossing ends up COMPUTED, ZERO, BLOCKED or UNKNOWN, with counts and Edep reported. No silent omission.
   - Seeds derive from (global event, crossing, variant-independent stream). Variants that leave a crossing unchanged therefore reuse its exact draws: a **paired design**.
2. **Strip currents per crossing:** `k2a_waveforms_central33` over 0–2000 ns at 10 ns.
   - This window is enough for shaping ≤ 200 ns. Record the fraction of the ion charge beyond 2 µs as a diagnostic.
   - Keep the approximate prompt-electron term as a separate channel.
3. **Event-level summation:**
   - Sum the signed currents per (event, chamber, plane, physical strip label).
   - Shift each crossing by its Geant4 hit time, rounded to the 10 ns grid; record the sub-bin residual.
   - Sum before any nonlinear step.
4. **Provisional electronics** (explicit knobs, labelled PROVISIONAL, not VMM3a):
   - Unit-peak CR-RC³ shaper, Tp ∈ {25, 50, 100, 200} ns, or `--impulse FILE` later.
   - Gaussian noise generated as white noise passed through the same shaper, with σ_n ∈ {0, 1, 3}% of the reference peak.
   - Threshold thr ∈ {2, 5, 10, 20}% of the reference peak.
   - The **reference peak** is fixed once per Tp: the median leading-strip shaped peak of V0 signal muons. The same absolute threshold and noise are then used for every variant.
   - Leading-edge time by linear interpolation; peak in [t_cross, t_cross + 2Tp].
   - Non-paralysable dead time of 240 ns per channel. The FIFO depth of 4 is recorded but not enforced in E1.
   - No ADC saturation in E1; report the peak distribution instead.
5. **Clustering and position:**
   - Contiguous strips above threshold per plane, one-strip gap allowed (also report no-gap).
   - Peak-weighted centroid; U/V → (u, w) with the exporter convention (pitch 1.7 mm, A = 0.1).
   - Truth matching for signal muons: the cluster nearest to the true mid-gap position within ±5 mm.

## 4. Variants (all against V0, paired)

| Variant | Change | Answers |
|---|---|---|
| V1a / V1b | e± births smeared laterally (Gaussian, perpendicular to the step) with σ = 0.05 / 0.10 × R_CSDA(E_pre). This covers the Urban / single-scattering / Degrade / Heed spread seen in P1 and P2 at 1–10 keV. | D1 |
| V2 | Remove the E-source response of gas-born direct daughters of H-owned parent crossings (the P0b candidate list) on all their gas steps in the birth chamber's first visit. Keep re-entries. This is a *bracket* of double counting, not the final scheme. | D2 |
| V3± | Relative yield of E and G sources ±3% (W scaled), with H unchanged | D1 (Tier B) |
| V4 | Births conversion with F = 1 (Poisson) instead of 0.2 | D1 (near-threshold statistics) |
| V5 | e± with crossing-level information only: total Edep placed on the entry→exit chord | D3 |

The Heed-delta-like thin-layer variant is excluded, because P2b falsified it.

## 5. Observables, by stratum

**Strata:**
- (S) signal muons: mixed events and the single-muon control;
- (B) background μ/h;
- (E) e±-dominated clusters;
- (T) thin-layer/boundary crossings: P0a classes near outward or tangent, re-entry;
- (O) high-occupancy chambers: top 10% by number of crossings.

| Observable | Strata |
|---|---|
| Plane hit efficiency for signal muons (matched cluster), against threshold | S |
| Residual core σ (robust, MAD×1.4826) and tail fraction \|r\| > 3σ, per θ_w / θ_u bin | S |
| Cluster size (strips per plane), P(≥ 5 strips) | S, B, E |
| Cluster charge quantiles P5 / P50 / P95 / P99; leading-strip peak; U/V ratio | S, B, E |
| Leading-edge time minus true crossing time: mean and RMS | S |
| Strips over threshold and clusters per chamber per event (occupancy); dead-time-lost hits | all, O |
| P(no strip over threshold) for thin-layer crossings | T |

## 6. Predeclared decision rule

- For each observable × stratum × electronics cell, compute the paired event-bootstrap shift Δ = variant − V0 (4000 resamples, by collision).
- Compare |Δ| (upper 95% bound) with the tolerance τ from review §3.2:

| Observable | τ |
|---|---|
| Plane efficiency | 0.2 pp |
| Core σ | 10% |
| Tail fraction | 0.5 pp |
| Cluster size mean | 0.1 strip |
| Charge quantiles | 10% (P99: 20%) |
| U/V ratio mean | 2% |
| Occupancy | 10% |
| Time mean | 2 ns |
| Thin-layer P(0) | 0.05 |

- Verdict per cell:
  - **NEGLIGIBLE** if the bound is < τ/3;
  - **SYSTEMATIC** if < τ;
  - **RELEVANT** if ≥ τ;
  - **UNDERPOWERED** if the CI width is > τ.
- Report the nominal cell (Tp = 100 ns, thr = 10%, σ_n = 1%) and the worst cell over the grid.
- Report family size. No multiplicity correction is claimed; the rule is used for prioritisation, not significance.
- **D1 closes** if every V1/V3/V4 cell is NEGLIGIBLE or SYSTEMATIC for strata S and B.
- **D2:** the V2 shift itself sizes the urgency of E2.
- **D3:** V5 RELEVANT in strata E or O ⇒ require step-level e± in the upstream contract.
- **D4:** rank the electronics knobs by the spread of each V0 observable across the grid.

## 7. Gates (Tier A, before any variant is interpreted)

- Input hashes match.
- The step-owner census sums to the native gas Edep (≤ 10⁻⁶ relative).
- Each per-crossing waveform's integral equals the K2A endpoint charge (parity with `k2a_batch_central33_100ns` Q100, ≤ 10⁻⁶ relative).
- Event summation is linear: summed integral = sum of crossing integrals.
- The shaper's unit-delta response peaks at 1.
- Deterministic rerun of 2 collisions is byte-identical.
- Seeds are disjoint from all named prior panels.

## 8. Cost and outputs

- **Cost (est.).** V0 per-crossing work matches the mixed benchmark: about 4 s per collision, mostly preparation and I/O. Each variant recomputes only the affected e± crossings. Electronics is post-processing on the summed waveforms.
  - 30 collisions × 6 variants: expect under 1 CPU-hour plus about 1–2 GB.
  - Measure on 2 collisions first and extrapolate before the full set.
- **Output:** `$R/event_level_e1_v1/{plan.json, census.json, crossings.csv, events/…, hits.parquet|csv, clusters.csv, shifts.csv, verdicts.csv, summary.json}`. The tag refuses overwrite.

## 9. Explicitly out of scope

- The real VMM3a transfer function, gain and threshold (E3).
- Two-track separation curves (E5, by overlay along the wire-direction symmetry, to be verified).
- The restricted H_r source (E2).
- Any new Heed, Degrade or avalanche runs.
- Absolute efficiency or occupancy claims.
