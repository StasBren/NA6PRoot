# PI waveforms of the 977 archived muons with the central33 v2 K2A — 2026-12-04

Status (updated 2026-12-05, later): **run on WSL, results below** (earlier the same day: no evidence of a WSL run (no pilot,
full-run or pack output reported in any document or chat). No result below is a measurement until the commands at the
end are run and the outputs sent back). Independent review of the wider programme: `../k2a-v2/INDEPENDENT_REVIEW_20261205.md`.

## Purpose

The PI figures of the earlier deck (current vs time, charge vs time, CR-RC³ stand-in output, ion fraction, peak
distributions) came from the frozen seven-wire K2A on the 929 of 977 archived muons it accepted. This step recomputes
them with the updated central33 v2 kernel on **the same 977 non-sealed microscopic muons**, full waveforms 0–7000 ns in
10 ns bins, with the same definitions, so that the new plots compare directly with the old ones.

## What is and is not done

| Item | This step |
|---|---|
| Geant4, Heed, Garfield++ | **not rerun**. The archived Garfield++ cloud moments (`extract_20261129T205739Z/events/*.moments.csv`) are read as they are |
| LUT2 sampling | **not used** (the 977 bypass LUT2) |
| sealed events | never listed (the 977 ids come from the frozen mip-chain's `mip_events.csv`) |
| kernel | `k2a_central33_v2/kernel`, id `44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97`, checked before every run |
| evaluator | unchanged `K2AStripEvaluatorCentral33Bounded.hh` + unchanged `kernel_eval_anode_accum.cc` |
| omission | bounded: ≤ 0.001 fC and ≤ 1e-6 of the birth charge, only when `R_EFF_ABOVE_GRID` is the sole blocking status; no wire/D omission, no extrapolation; original strip windows; every omitted cloud listed |
| frozen results | untouched (`mip_chain_20261201T175528Z`, `pi_landau_numeric_v1`, `pi_landau_root_v*`, `k2a_v2b_micro_v1`) |

Scientific distinctions that the outputs keep explicit:

- Sparse-time evaluation and anode (node) accumulation are **algebraic rearrangements** of the same finite sum: no
  physics change.
- The central33 translation (one central-wire kernel computed in a 33-wire field, queried at `D_U − 0.3k`, `D_V + 0.3k`
  mm for birth wire `k`, |k| ≤ 8) is an **approximate interior-wire model**: no finite-chamber edges.
- Cloud-moment compression (Q, r_eff, C1, S1, C2, S2, A, t) is a **separate approximation**, common to old and new K2A.
- Coverage (accepted / 977) is numerical coverage, **not detector efficiency**.
- The prompt-electron term is an approximate step (charge e·φ(0) in bin ⌊t_c/10 ns⌋), not electron tracking.
- The amplifier is a **CR-RC³ stand-in**, not a calibrated VMM3a.
- The 93k mixed benchmark is for performance and coverage only; it is not used here.

## New code

| File | Role |
|---|---|
| `k2a_waveforms_central33.cc` (CMake target `k2a_waveforms_central33`) | one process, kernel opened and hash-checked once; per muon: class STRICT / BOUNDED / BLOCKED, physical strip labels, double-precision integrals at 25, 50, 100, 200, 500, 1000, 2000, 5000, 7000 ns (⌊t/10 ns⌋ bins), compact binary waveforms (float32 ion current per strip × 700 bins; sparse prompt-electron triples), `clouds_flagged.csv`, `run.json` with timing and bytes |
| `mip_chain_c33.py` | `manifest` (977 or pilot subset), `pilot` (parity gates), `analyze` (PI observables, comparisons, ROOT inputs) |
| `pi_waveform_atlas_root.C` | ROOT figures 11–20 in the ATLAS-style standard (PNG + `waveforms.root`) |
| `run_mip_chain_c33.sh` | `check`, `build`, `pilot`, `full`, `root`, `pack`; fresh directories only |
| `tests/test_mip_chain_c33_stub.sh` | synthetic test N1–N8 (below) |
| `pi_edep_2m_reference.py` (2026-12-05) | optional read-only 2M-parent Geant4 Edep reference (below) |
| `pi_edep_2m_reference.py` v2, `pi_parent_momentum_root.C` (2026-12-06) | adds parent-muon momentum (log10 p at gas entry) to the 2M reference and the archived muons' momentum/path (`--archive-events`); figures 35–36 compare them |
| `pi_landau_atlas_root.C` | only change: figure 09 prints the actual accepted N instead of the hard-coded 929 |

### Definitions (identical to the frozen `primary_lut.py mip-chain`)

- Plane charge = sum over the plane's strips; integrated to t = sum of the first ⌊t/10 ns⌋ bins.
- Fractions are divided by the muon's avalanche ion (birth) charge.
- Shaper: impulse (t/τ)³e^(−t/τ), τ = Tp/3, unit peak for a delta charge (fC-equivalent), applied exactly to the
  piecewise-constant 10 ns current (ion + prompt electron); Tp = 25, 50, 100, 200 ns. Lead strip = largest 0–7 µs charge;
  `lead_peak` = largest single-strip peak; `sum_peak` = peak of the plane sum.
- Electrons per muon, clusters, zero-ion electrons and ions per electron from `*.primaries.csv` and the moments, as before.
- Means and RMS (about the mean) only.

### Binary layout (`run/waveforms.f32`)

Accepted muons only, at byte `wf_offset` of `run/events.csv`: float32 little-endian ion current [fC/ns], U strips × 700
bins (strip-major, strips as listed in `U_strips`), then V; then prompt-electron triples (int32 strip row, int32 bin,
float32 fC/ns), `neU` for U then `neV` for V. Expected size of order 10² MB for 977 muons (measured value goes in
`timing_disk.json`); the analysis keeps only per-muon numbers plus the full waveforms of the example muons.

## Gates

Pilot (`run_mip_chain_c33.sh pilot`; 8 previously accepted muons + `muon_0587` + 8 previously blocked, round-robin over
the frozen blocking statuses):

1. identical physical strip labels to the frozen K2A for every muon accepted by both (hard gate);
2. 0–100 ns ion integral identical to `k2a_batch_central33_100ns` on the same manifest (≤ 1e-9 relative) and identical
   class/omission (hard gate);
3. float32 waveforms reproduce the double integrals (≤ 1e-5 relative, hard gate);
4. bounded omission only for `R_EFF_ABOVE_GRID`, within both bounds, cloud census consistent (hard gate);
5. reported, not gated: per-strip ion and prompt-electron relative L2, Q100/Q500/Q7000 and shaped-peak differences vs
   the frozen K2A, lead-strip agreement, prompt-electron / ion ratio. These differ by the central33 model change
   (largest for |k| ≥ 2 births) and are not expected to be zero.

Full run: same structural checks on all 977; `analyze` refuses anything but 977 muons.

## Synthetic test (not physics)

`bash tests/test_mip_chain_c33_stub.sh STUB_WORKDIR NEW_WORKDIR` on a completed `test_primary_lut_stub.sh` directory
(toy kernel, 5 stub muons), measured here:

- N3: 0–100 ns ion integral = `k2a_batch_central33_100ns` to 6e-16; float32 vs double integrals 2e-8.
- N4: tiny above-grid cloud (1e-7 fC) → BOUNDED with that cloud listed; 0.01 fC above-grid cloud → BLOCKED; wire 9 →
  BLOCKED (`WIRE_NOT_IN_KERNEL`); bounded waveforms equal the strict muon without the cloud.
- N5: on the 4 stub muons whose clouds are all on wire 0, the new chain reproduces the frozen-kernel mip-chain (same
  toy wire-0 table): identical strip labels, waveform relative L2 ≤ 3e-8 (float32 storage), integrals and shaped peaks
  ≤ 1e-7, all 83 old `mip_events.csv` columns.
- N6–N7: refusals (overwrite, wrong counts); STRICT/BOUNDED/BLOCKED census, recovered example, samples in `analyze`.
- N7 also exercises the fraction definitions and population census; N8: the 2M Edep reference on a synthetic export
  tree (identical eligibility, embedded frozen-selection rows found with equal Edep, histogram/moment census, refusal of
  an export whose CSV no longer matches its manifest SHA-256).

The ROOT macro could not be run here (no ROOT in the sandbox); it was compiled against stub ROOT headers and its data
path executed on the synthetic analysis. The user's ROOT run is the first real rendering.

## Outputs

`$R = ~/na6p/primary_lut_2100_runs`

| Path | Content |
|---|---|
| `$R/pi_c33_build_v1/` | build, `source_commit.txt` |
| `$R/pi_c33_pilot_v1/report/pilot_report.json`, `pilot_comparison.csv`, `pilot_checks.csv`, `pilot.log` | pilot gates and frozen-vs-central33 numbers |
| `$R/pi_c33_977_v1/run/` | `events.csv`, `clouds_flagged.csv`, `run.json`, `waveforms.f32` |
| `$R/pi_c33_977_v1/analysis/` | `mip_events.csv` (old columns + `k2a_class`, `omitted_fC`, `frozen_k2a_*`), `mip_chain.json` (classes, blocked with reasons, recovered, comparisons, fractions, peaks, gain, timing, disk), `frozen_vs_central33.csv`, `seven_wire_vs_central33_q100.csv`, `electron_gain.csv`, `checks.csv`, `root_inputs/` |
| `$R/pi_c33_977_v1/match/` | `pi_landau_match.py --no-plots` on the new `mip_events.csv` (Geant4 Edep join) |
| `$R/pi_c33_977_v1/root_figures/` | figures 01–10 (existing macro) and 11–26 (new macro), `histograms.root`, `waveforms.root` |
| `$R/pi_c33_977_v1/analysis/root_inputs/fraction_definitions.csv`, `population_summary.csv` | the "30–40%" under five definitions D1–D5; K2A-independent population census |
| `$R/pi_edep_2m_v1/` (optional) | `pi_edep_2m_reference.py`: 2M-parent Geant4 Edep histograms, census, frozen-1000 identity check |
| `$R/pi_c33_977_v1/timing_disk.json` | measured wall times, driver timing, max RSS (if `/usr/bin/time` exists), bytes |
| `$R/pi_c33_977_v1_send.tar.gz` | everything above except `waveforms.f32` |

ROOT figures 11–20: example muon current / integrated charge / stand-in output per plane (`muon_0587` and the largest
recovered muon, if any); U, V, U+V ion and prompt-electron fraction vs time with the frozen-K2A U+V points overlaid and
30%/40% reference lines; stand-in peak / ion charge vs Tp (plane sum and lead strip, frozen overlay); induced U+V
charge at 100 ns, 500 ns, 7 µs; stand-in peak distribution (Tp = 100 ns); central33 vs frozen K2A relative charge
difference; central33 vs seven-wire 100 ns; ions per Heed electron.

Added 2026-12-05 (figures 21–26):

- 21: U+V ion fraction vs time for four samples — frozen K2A on its 929, central33 on the **same** muons (isolates the
  model change), central33 on **all** its accepted muons and on the recovered ones (isolates the selection change).
- 22–23: avalanche ion charge and Heed electrons per muon (independent of K2A) for all 977, frozen-accepted,
  central33-accepted, recovered and blocked: what each kernel's acceptance selects.
- 24: stand-in peak / ion charge vs Tp for the samples of figure 21.
- 25: the same integrals under five definitions (table below) with 30%/40% lines; the crossing times per definition
  are in `mip_chain.json` (`fraction_threshold_times_ns`).
- 26: Geant4 Edep of the 977 matched crossings (all, frozen-accepted, central33-accepted) and, if `edep2m` was run, the
  2M-parent reference with equal channel weights and one crossing per parent; the note gives ΣEdep/ΣN_e (mean Geant4
  Edep per Heed electron). Geant4 Edep is not an input of the signal chain: Heed regenerates the ionisation.

| | Numerator | Denominator |
|---|---|---|
| D1 | U+V ion charge integrated to t | avalanche ion charge, mean of per-muon ratios (earlier deck) |
| D2 | same | same, ratio of sums |
| D3 | one cathode plane | avalanche ion charge |
| D4 | U+V ion + prompt-electron charge | avalanche ion charge |
| D5 | U+V ion charge to t | U+V ion charge to 7 µs |

Time axis caveat: the Green functions use Ar⁺-in-Ar ion mobility for Ar/CO₂ 70:30. For a field-independent mobility
ratio r every fraction obeys F_alt(t) = F_ref(r·t), so the 30%/40% times scale by 1/r.

### Optional 2M-parent Geant4 Edep reference

`pi_edep_2m_reference.py` (runner mode `edep2m`) streams the existing 120 manifest-verified exports once
(SHA-256 computed in the same pass and compared with each manifest), applies the selector's own `choose` function
(imported, not copied), and histograms Edep, Edep/path and path for all eligible crossings and for one crossing per
parent. It also looks up every crossing of the frozen 1000 selection by composite identity and compares its Edep.
No Geant4, Heed, Garfield++ or K2A run; not an efficiency denominator. Runtime not measured (single pass over ≈33 GiB of
CSV with 4 worker processes).

## WSL commands

```bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git pull --ff-only origin dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
bash $P/run_mip_chain_c33.sh status      # what already exists; writes nothing
bash $P/run_mip_chain_c33.sh check
bash $P/run_mip_chain_c33.sh build
bash $P/run_mip_chain_c33.sh pilot
# inspect the pilot printout; then
bash $P/run_mip_chain_c33.sh full
bash $P/run_mip_chain_c33.sh edep2m      # optional, read-only, before root so that figure 26 includes it
bash $P/run_mip_chain_c33.sh root
bash $P/run_mip_chain_c33.sh pack
```

Verification before trusting the outputs:

1. `status` shows no earlier `pi_c33_*_v1` directory (otherwise inspect it; use tag `v2` only for a deliberate rerun).
2. `check` prints the kernel id `44ffdfa7…`, central33 (wires [0], physical 33), 977 muons / 929 frozen-accepted.
3. Pilot prints `PASS pilot` with identical strip labels, Q100 parity with `k2a_batch_central33_100ns` ≤ 1e-9 and no
   class/omission mismatch; inspect the frozen-vs-central33 L2 and recovered list.
4. Full: `run.json` `complete: true`; `analyze` ends with `MIPCHAINC33=`; the class counts, blocked reasons and
   `frozen_accepted_now_blocked` list are printed — none of these is assumed.
5. Root: `PASS NA60+ waveform figures` and the figure list; open 21, 22 and 25 first.

## Results — WSL run 2026-12-05 (read from the user's run folders)

Status line at the top of this file is superseded: the pilot, full run, 2M Edep reference and ROOT figures were run.

**Pilot** (`pi_c33_pilot_v1`, 17 muons: 9 frozen-accepted + `muon_0587`-inclusive set + 8 frozen-blocked): PASS.
Strip labels identical; 0–100 ns charge vs `k2a_batch_central33_100ns` max rel. 9.8e-16, no class/omission mismatch;
float32 vs double 2.1e-8; lead strip identical for all compared muons.

**Full run** (`pi_c33_977_v1`): **977 STRICT, 0 BOUNDED, 0 BLOCKED, omitted charge 0.** All 48 frozen-K2A refusals are
evaluated exactly: the 46 `R_EFF_ABOVE_GRID` because the central33 v2 radial grid extends to 523 µm (frozen kernel
`kernel_r14t72edge5`: 14 radii to 135 µm), the 2 `WIRE_NOT_IN_KERNEL` because of the central-wire translation (frozen
kernel: wires −1, 0, +1). No frozen-accepted muon is lost.

| Comparison | Result |
|---|---|
| central33 vs frozen K2A, 929 common muons | strip labels identical, lead strip identical (100%); U/V charge at 100 ns: mean −3.2e-5, max abs 2.1e-4; at 7 µs mean −1.3e-5; shaped peaks mean −3e-5 |
| central33 vs seven-wire v2b, 100 ns, 977 muons | mean −3.9e-5, max abs 3.7e-3 |
| float32 storage vs double integrals | max rel 3.8e-8 |

**Populations (K2A-independent quantities):** all 977: 52.8 Heed electrons and 304.0 fC avalanche ions per muon
(RMS 62.1, 359.5); frozen 929: 48.8 and 281.6 fC; the 48 recovered: 129.1 and 736.6 fC. The frozen acceptance removed
part of the high-ionisation tail: means of absolute charges in the earlier deck were ≈8% low. Ratios are unchanged.

**PI observables (977 muons, means; RMS in `mip_chain.json`):**

| Quantity | Value |
|---|---|
| Geant4 Edep per crossing | 1.27 keV (RMS 0.84); frozen 929: 1.26 keV; ΣEdep/ΣN_e = 24.0 eV |
| Ions per primary electron | 16.8% zero; non-zero mean 43.2e3, RMS 37.4e3, θ = 0.33 (51,550 electrons) |
| U+V ion fraction (D1) | 21.22% at 100 ns, 28.42% at 200 ns, 36.80% at 500 ns, 42.70% at 1 µs, 58.53% at 7 µs (RMS 0.2–1.4%) |
| 30% / 40% crossing (D1, D2) | 238 / 728 ns |
| with prompt electrons (D4) | 186 / 552 ns |
| relative to the 7 µs signal (D5) | 76 / 123 ns |
| one plane (D3) | never within 7 µs (29.3% at 7 µs) |
| prompt electrons | 2.36% of the avalanche ion charge; 10.0% of the U+V signal at 100 ns, 3.9% at 7 µs |
| stand-in plane-sum peak / ion charge | 6.24, 8.90, 11.60, 14.31% (U) for Tp = 25, 50, 100, 200 ns; lead strip 1.90–4.35% |
| stand-in peak, Tp = 100 ns | U 35.3, V 35.2 fC-equiv. (RMS 42.0, 41.4) |
| U+V induced charge (ion + prompt) | 71.7 fC at 100 ns, 119.0 fC at 500 ns, 185.1 fC at 7 µs |

**Runtime and disk (measured):** K2A full 0–7 µs waveforms for 977 muons 5.35 s wall (4.75 s evaluation, 4.87 ms per
muon), peak RSS 28 MB; run folder 65.5 MB (waveforms.f32 64.6 MB), analysis 6.8 MB, analyze 25.8 s, Geant4 match 0.4 s.

**2M Edep reference** (`pi_edep_2m_v1`): 120/120 chunks, 66,819,466 crossings read, 46,093,608 eligible, 5,238,379
eligible parents, 224 s. All 1000 frozen-selection crossings found with identical identity and Edep, all eligible.
One-per-parent mean Edep: J/ψ 1.355, φ 1.225, ω 1.206 keV.

**Figures:** first rendering usable; readability fixes (axis exponents, legends) committed in 13c305c, redraw with
`run_mip_chain_c33.sh replot v1 r2` (same analysis, new folder). Figures 18–19 are better quoted as numbers (table
above) than shown.

## Follow-up figures 11b, 11c, 16b and 27–34 — WSL run 2026-12-05 (read from the user's run folders)

Requested on the slide-by-slide notes. All read-only from existing outputs; no Heed, Garfield++ or K2A run.

| Figure (macro, output) | Measured |
|---|---|
| 27–29 gain composition (`pi_gain_composition_root.C`, `pi_gain_composition_v2`) | single electron, zero-ion avalanches included: mean 35,959, RMS 37,776 ions (5.761 ± 6.052 fC), 16.82% zeros; mean gain per muon ⟨g⟩ = Q/(eN): 35.92 ± 6.21 thousand (resampled with each muon's own N: 35.90 ± 6.38); 69.8% of muons inside 1 ± 1.05/√N; Q: measured 304.0 ± 359.5 fC, N × mean gain 304.0 ± 357.5, resampled 303.6 ± 359.7; compound-sum variance: gain 1,933 fC², electron count 127,837 fC² (1.5% / 98.5%, RMS 360.2 fC) |
| 30–33 event display of muon_0587 (`pi_event_display_root.C`, `pi_event_display_0587_v2`) | 39 primaries in 21 clusters (one delta cluster of 18), 33 avalanches all on wire 42 (u = 127.5 mm), 6 without ions; chord 0.75 mm from the wire; 8,448 sampled ion births, mostly within ~10 µm of the wire surface on the −u side; muon-level ion-weighted moments C1 −0.840, S1 −0.161, C2 0.464, S2 0.254, A −0.352 |
| 11b/11c log-time and log-log current (`pi_waveform_atlas_root.C`, `root_figures_r5`) | plane-sum current close to 1/t from ~20 to ~300 ns, steeper afterwards (guide through the 100 ns bin, not a fit) |
| 16b U+V charge vs log integration time (same) | mean grows roughly linearly in log t, ~60 fC per decade after 100 ns |
| 34 all long-tailed distributions / own mean (same) | RMS/mean: Heed N 1.18, ion charge 1.18, U+V 100 ns 1.19, U+V 7 µs 1.18, U+V stand-in peak (Tp 100 ns) 1.18; Geant4 Edep 0.66. Per-muon factors: Q/N 0.17, Q100/Q 0.043, peak/Q 0.006 |

Interpretation: the per-muon charge, induced charge and shaped peak are the Heed electron count times factors with
small spread, so they inherit the primary-ionisation shape; the gain contributes 1.5% of the charge variance. The
Geant4 deposit (not used by the signal chain) has a lighter tail than Heed on the same muons, which is also why the mean
deposit per Heed electron (24.0 eV) is below the ~28 eV W of Ar/CO2 70:30 (PDG W: Ar 26, CO2 34 eV). Figures 27–29 and
30–33 were redrawn once for legend placement (v1 → v2, content unchanged); `root_figures_r3` stopped at compilation
(namespace error, fixed in 24dfb4d) and `root_figures_r4` precedes the layout fixes.

### Parent momentum check (2026-12-06, committed, not yet WSL executed)
PI question: do the archived microscopic muons have the momentum of the full bank? The archived extract `event.json` of each of the 977 muons stores `momentum_GeV` and `path_length_mm`; the 2M exports store p_u, p_v, p_w at gas entry, and the eligibility function already returns |p|. `pi_edep_2m_reference.py` v2 histograms log10 p for every eligible crossing and one per parent, plus the 977 archived muons ("archive" population); v1 histograms unchanged. `pi_parent_momentum_root.C` draws figure 35 (log10 p) and 36 (gas path): archived muons vs the equal J/ψ:φ:ω-share mixture of the one-per-parent spectra (the selection used equal channel shares), with the parent-weighted pooled bank dashed, per-channel dotted, mean/RMS and a binned KS distance. The old 929-muon sample is not included (its event list is not in this extract). Run: `pi_edep_2m_reference.py --out $R/pi_edep_2m_v2 --archive-events $R/extract_20261129T205739Z/events` (~4 min), then the macro into a new folder.

### PI presentation questions (2026-12-07, committed, not yet WSL executed)
Questions: W value; Landau fits; how Geant4 treats hadrons and whether the deposit depends on particle type; time for 10×10⁶; hits per station per muon; the Geant4 code and setup; strip charge versus incidence angle and distance to the anode.
- `pi_questions.py` (read-only, fresh output folders): `strips` (977 central33 waveforms + extract geometry: plane charge, lead fraction, centroid, RMS width, residual, U/V asymmetry and strip profile vs |θ_w|, θ_u and distance to the nearest anode at mid-gap; angle bins are tertiles/sextiles), `wvalue` (Heed W_eff = Σ energy transfer / Σ conduction electrons per source and species), `dedx` (Geant4 dE/dx vs βγ per species, 147-collision bank), `hits` (chambers per muon per station, 2M exports and the bank), `timing` (completed.json of all 2M chunks, bank transport time, central33 evaluate time, extrapolations to 10⁷).
- `garfield_w_check.C`: W and Fano factor that Garfield++ assigns to Ar/CO2 70/30, Ar, CO2.
- `pi_questions_root.C`: figures 40–44 Landau and Landau⊗Gauss fits (archived Edep, Heed electrons, ion charge, Q100; 2M Edep), 45 dE/dx vs βγ, 46 chambers per station, 47–55 strip response vs incidence.
Known facts used in the answers: Geant4 11.4.2 via Geant4-VMC, `TG4RunConfiguration("geomRoot","FTFP_BERT")` (NA6PSim.cxx), single-thread application with process-level workers; the ArCO2 MuonSpec medium has no entry in data/simcuts.dat (default Geant4 production cut); MuonSpec hit = one gas crossing with Edep summed over the track's steps. Geant4 2M chunk jpsi/0028: 50,000 parents in 236.1 s with 4 workers (4.7 ms wall per parent, signal only). 147-collision bank: 2999.9 s single process (20.4 s per full event).
**Executed 2026-12-07** (`$R/pi_questions_v1`, strips and figures rerun as `pi_questions_v2` after folding angles): Garfield W 28.38 eV / Fano 0.215 for Ar/CO2 70/30 (Ar 26.40/0.170, CO2 33.00/0.320). Heed Σenergy/Σelectrons: μ 30.4, π 29.5, K 35.8, p 33.9, e± 39.8 eV; single-electron clusters 25.3 eV. Landau fits (977): Geant4 Edep Landau χ²/ndf 202/66, L⊗G MPV 1.07 keV σ 0.45 (core nearly Gaussian); Heed electrons MPV 27.2 (140/73); ion charge MPV 151 fC (87/65); U+V Q100 MPV 32.5 fC (102/87); 5.2 M-crossing Edep rejected by both shapes. Geant4 dE/dx (81,589 bank crossings): μ, π, K, p on one βγ curve, minimum ≈0.165 keV/mm at βγ≈3–4, rise ≈45% to ≈0.24 at βγ~10³, e± same plateau. Chambers per muon per station 1.10–1.13 (MS1–5), 1.16–1.18 (MS0); J/ψ: 85–90% single, 10–14% double, <1% three/four; 86% of J/ψ muons cross all six stations (φ 79%, ω 76%). Geant4 4.58 ms/parent wall on 4 workers (120 chunks), full Pb–Pb 20.4 s/event; central33 waveform 4.87 ms/crossing. Strips: centroid − track 0.004 strips mean, 0.12 strips RMS; profile independent of |θ_w| and anode distance (lead strip ≈0.31); RMS width 1.45 strips to 10°, 1.59 near 28°; plane fraction of avalanche charge 12% (100 ns), 19.6% (500 ns), 30% (7 µs), flat in anode distance and θ_u; U/V asymmetry within ±2%. Slides added to the PI deck (v20).

### Larger strip-response sample (2026-12-07; v2 executed in WSL)
`strip_incidence_scan.py` prepare/heed/moments/waveforms → `$R/strip_incidence_v2/{native,scan}` (`strip_incidence_v1` is a broken partial prepare from the seed-collision bug fixed in d0c1b6e; never used): (native) every eligible muon crossing of the 147-collision bank; (scan) synthetic 10 GeV/c muons, |θ_w| ∈ {0,5,10,15,20,30,45}°, θ_u ∈ {0,±5,±10,±20,±30}°, 150 per point, anode distance and strip phase uniform. Direct Heed → frozen LUT2 (one draw; validated by the full-crossing PASS) → moments → frozen central33 full waveforms. `pi_questions.py strips` gained configurable angle/width/anode bins, U-only profiles, centroid RMS (intrinsic resolution) and cluster size versus angle, and a K2A census by angle bin (blocked crossings are excluded from the profiles and must be read with the census). Figures 58–63 added to `pi_questions_root.C`.

#### Results — `strip_incidence_v2` (read from the user's run folder, 2026-12-07)
Samples: native 35,802 K2A-accepted of 35,806 muon crossings (3 rejected at prepare for a Geant4 chord/length mismatch; 4 K2A-blocked, all at |θ_w| > 45° or high charge); scan 9,450 of 9,450 accepted (63 angle points × 150). One chance Heed-seed collision in native, resolved deterministically.

| quantity (U, 100 ns unless stated) | scan θ_w = 0° | 10° | 20° | 30° | 45° | native |θ_w| < 10° | native 35–45° bin mean 36° |
|---|---|---|---|---|---|---|---|
| charge RMS width (strips) | 1.451 | 1.459 | 1.487 | 1.540 | 1.714 | 1.45 | 1.59 |
| strips with > 5% of plane charge | 5.02 | 5.04 | 5.14 | 5.28 | 5.80 | 5.02–5.04 | 5.41 |
| lead-strip fraction | 0.306 | 0.303 | 0.294 | 0.279 | 0.242 | 0.304–0.306 | 0.269 |
| centroid spread, RMS (strips) | 0.10 | 0.11 | 0.17 | 0.26 | 0.38 | 0.10–0.11 | 0.32 |

- Induced fraction per plane (plane charge / avalanche ion charge): 0.118 / 0.196 / 0.304 at 100 / 500 / 7000 ns, flat in θ_u within 0.003 (scan and native). Versus anode distance it falls from 0.120–0.121 over the wire to 0.112–0.114 at the cell edge (−7%), the same in both samples; the 977-muon sample could not resolve this.
- Plane charge rises at large |θ_u| only through the path length (scan ±30°: ×1.16 ≈ 1/cos 30°). U/V asymmetry within ±0.5% (±1.2% at one 7000 ns point).
- **Parallax (new finding).** In the scan every track has dw/dv > 0, and the mean residual is not zero: U +0.013 / +0.024 / +0.076 strips, V −0.014 / −0.026 / −0.077 at 100 / 500 / 7000 ns. Split by angle (rows read from `strips_per_muon.csv`): θ_w = 0°, 999 muons: U −0.003 ± 0.003, V +0.001 ± 0.003 at 7000 ns (zero); θ_w = 45°, 449 muons: U +0.227 ± 0.017, V −0.221 ± 0.019. U reads the upper cathode (v = +3 mm), V the lower; ions drift towards the nearer cathode, so each plane weights the half-track on its side and its centroid follows the track at v_eff ≈ +0.38 mm (U) / −0.38 mm (V) from mid-gap at 7000 ns, ≈ ±0.07 mm at 100 ns. In the native sample both slope signs occur, so the mean cancels (|mean| < 0.001 strips) but the RMS grows (0.165 vs 0.10 at normal incidence). This is physics of the two-cathode readout, not a convention offset; the summary note claiming otherwise is corrected.
- `pi_questions.py strips` now records the signed slopes (dw/dv, du/dv; from the event endpoints, or from the folded angles for older extracts without v), fits v_eff per plane and time (residual = v_eff × g, g = strip shift per mm of v) and writes the corrected residuals; figures 64 (residual vs signed θ_w) and 65 (centroid spread after the correction). The macro's hard-coded "977 muons" in the profile titles is removed.

#### Parallax fit — `strip_incidence_v2/{native_q2,scan_q2}` (WSL rerun 2026-12-07, existing waveforms, figures 64–65)
Fitted effective height of the track seen by each plane (residual = v_eff × g, least squares through zero; mm from mid-gap):

| plane | 100 ns scan | 100 ns native | 500 ns scan | 500 ns native | 7000 ns scan | 7000 ns native |
|---|---|---|---|---|---|---|
| U (upper cathode) | +0.063 ± 0.008 | +0.073 ± 0.005 | +0.120 ± 0.008 | +0.126 ± 0.005 | +0.369 ± 0.008 | +0.364 ± 0.005 |
| V (lower cathode) | −0.071 ± 0.008 | −0.065 ± 0.005 | −0.126 ± 0.008 | −0.119 ± 0.005 | −0.375 ± 0.007 | −0.359 ± 0.004 |

The two independent samples agree within errors; the effect is antisymmetric between the planes and odd in dw/dv (figure 64). After evaluating the track at ±v_eff the mean residual is < 0.001 strips and the native RMS about zero at 7000 ns falls from 0.178 to 0.164 (U) and 0.174 to 0.160 (V) strips, equal to the 100 ns value; per |θ_w| bin the U and V spreads at 100 and 7000 ns coincide (figure 65: 0.10 strips below 10°, 0.32 at 36°, ≈0.7 at 54°). Consequence for reconstruction: compare the U and V centroids with the track at ±v_eff for the integration time used, not at mid-gap. PI deck v22: q2-strips, q2-strips2, new q2-strips3 (parallax), q2-app-strips rebuilt from these samples.

#### Explanatory diagrams and presenter guide (2026-12-07)
`pi_strip_incidence_diagrams.py --scan-profiles R/strip_incidence_v2/scan_q2/strips/profiles.csv --out NEW` draws D1 geometry (strips measure w; θw, θu, d), D2 side view along the wire with the simulated profiles at 0/20/45°, D3 centroid spread (two illustrative toy events + simulated spread with σ ≈ √(0.10² + (L/√12)²/N_eff), L = 6 mm·tan θw/1.7 mm; N_eff ≈ 7 inferred from the simulated spread, not computed from cluster records), D4 parallax mechanism, D5 anode distance (avalanche on top/bottom vs side of the wire; the induced-fraction mechanism is an interpretation, not isolated; its time dependence 7% / 1.5% / 5% at 100 / 500 / 7000 ns is unexplained). Width model √(1.45² + (L/√12)²) reproduces the simulated widths within 3% (1.77 vs 1.71 at 45°). PI deck v23 strip section: q2-geo, q2-side, q2-strips, q2-centroid, q2-strips2, q2-anode, q2-parallax-why, q2-strips3; presenter guide as a Claude Doc (slide-by-slide).

