# PI waveforms of the 977 archived muons with the central33 v2 K2A — 2026-12-04

Status (updated 2026-12-05): code committed and tested on synthetic stub data; **no evidence of a WSL run** (no pilot,
full-run or pack output reported in any document or chat). No result below is a measurement until the commands at the
end are run and the outputs sent back. Independent review of the wider programme: `../k2a-v2/INDEPENDENT_REVIEW_20261205.md`.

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

## Results

Pending the WSL run. To be recorded here: class counts (strict / bounded / blocked with reasons), comparison with the
929 frozen accepted, seven-wire 100 ns comparison, measured runtime and disk usage.
