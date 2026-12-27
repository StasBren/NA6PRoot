# 2100 V primary LUT for K2A (v2)

**New-chat entry point (2026-12-05):** [PROJECT_MANIFEST.md](../k2a-v2/PROJECT_MANIFEST.md) is the master navigation map. Follow its mandatory reading list and latest CURRENT_HANDOVER rather than relying on historical status snapshots in this README.



**New (2026-12-27) photons and the angular width of single-electron avalanches:** [photon-avalanche/README.md](../photon-avalanche/README.md) — pilot reproduced exactly, the 88 missing ions are photoionisations, broad avalanches are separate photon-started clouds. Decision (model D): LUT2 kept for single electrons, photon effect as a systematic uncertainty.

**New (2026-12-04) PI waveforms of all 977 archived muons with the central33 v2 K2A:** [PI_CENTRAL33_977_WAVEFORMS_20261204.md](PI_CENTRAL33_977_WAVEFORMS_20261204.md) — full 0–7 µs waveforms of the archived Garfield++ cloud moments (no LUT2, no transport rerun) with the bounded central33 evaluator and anode accumulation: `k2a_waveforms_central33`, `mip_chain_c33.py`, `pi_waveform_atlas_root.C`, runner `run_mip_chain_c33.sh` (check → build → pilot → full → root → pack), synthetic test `tests/test_mip_chain_c33_stub.sh`.

**New 100 ns PI comparison:** [PI_100NS_FRACTION_AND_GAIN.md](PI_100NS_FRACTION_AND_GAIN.md) documents the new ROOT figure `10_geant4_vs_k2a_100ns_mean_normalized.png`, comparing Geant4 gas Edep with K2A's 100 ns U+V ion-only signal using the same 929 muons, arithmetic-mean normalized. Use a new v4 output directory.

**Current PI plotting convention:** arithmetic-mean scaling and mean/RMS annotations only; v3 ROOT plotting outputs are nine PNGs plus histograms.root, with the gain/fraction legends positioned away from the data.

**Charge-fraction literature and per-muon gain follow-up:** [PI_100NS_FRACTION_AND_GAIN.md](PI_100NS_FRACTION_AND_GAIN.md), showing which 100 ns denominators are comparable and the new ROOT plots 08 and 09.

**Presentation/analysis output standard:** use [ATLAS_ROOT_PLOT_STANDARD.md](ATLAS_ROOT_PLOT_STANDARD.md): C++/ROOT-based NA60+ style, PNG only, persisted ROOT histograms. For the PI Landau sanity check, run [run_pi_landau_atlas_root.sh](run_pi_landau_atlas_root.sh) on the existing matched numeric CSV; the earlier HTML dashboard is not the active deliverable. The exact frozen 1000-source provenance is described in [PI_LANDAU_MATCH_20261202.md](PI_LANDAU_MATCH_20261202.md).

> **Status note (2026-12-02).** The original "Status" table below is a historical 2026-11-29 implementation snapshot and is now outdated: real non-sealed archive extraction, augmented single-electron LUT construction, validation and benchmarks have since been performed. For current methods, measured-result provenance, open physics issues and a thesis-ready reproducibility checklist see [THESIS_METHODS_20261202.md](THESIS_METHODS_20261202.md). The original 6M-parent Geant4 campaign paths and deposited-energy schema are pinned in [GEANT4_2M_DATASET_INDEX.md](GEANT4_2M_DATASET_INDEX.md). For a read-only U/V strip waveform viewer see [na60_strip_dashboard.py](na60_strip_dashboard.py). The frozen S0/K2A result, criteria, kernel and sealed slots are untouched. For the **matched Geant4 Edep → Heed → Garfield → K2A PI study**, see [PI_LANDAU_MATCH_20261202.md](PI_LANDAU_MATCH_20261202.md) and [pi_landau_match.py](pi_landau_match.py).


Goal: replace the Garfield++ microscopic avalanche (up to 256 stored ions per primary, then the ten numbers) by one
table draw per Heed primary electron, and replace Heed itself by a Poisson cluster model fitted to the same archives.
K2A is unchanged: the LUT writes the same moments CSV that `k2a_strip_eval` reads, and the frozen kernel is used as is.

```
Geant4 gas segment (p0 -> p1, momentum)                       [fast chain only]
  -> N_cl ~ Poisson(lambda(beta*gamma) * L), clusters uniform on the chord
  -> cluster size n = 1 + K from the archive's empirical Heed table (n_original), electron offsets from a whole
     archived cluster of that size; electrons with |v| >= 3 mm dropped (same cut as the generator)
Heed primary (u, v, w, t0)                                    [real or fast]
  -> start cell (du0 = u - 3 k0, v0) around its nearest wire k0
  -> draw one archived 2100 V outcome of a primary that started in that cell:
       survived?  dk  dw  delay  N  r_eff  C1 S1 C2 S2 A
  -> cloud: wire = k0 + dk, w = w0 + dw, t = t0 + delay, D_U / D_V in the event's strip frame
  -> K2A (unchanged kernel, unchanged evaluator; every blocked cloud reported with its reason)
```

> **Status (2026-12-02, extended research path).** The new high-statistics *preliminary* Poisson/empirical-Heed + primary-LUT + existing-K2A study has source code, and its geometry frame gate (977/977) and K2A 100 ns batch parity gate (30 usable + 8 blocked; maximum difference 1.42e-13 fC) have PASSED on real WSL data. The 100/10000-muon fast-model prediction and LUT training-density audit are still pending. Existing 10,000-muon Heed/Garfield production from the original 2M-parent Geant4 campaign is at **1800 V**, not the 2100 V microscopic reference. See [FAST10K_2100V_PLAN.md](FAST10K_2100V_PLAN.md) for approved order: audit numerical K2A domain → compile and parity-gate 100ns batch → 100-muon fast pilot → 10k prediction, plus separate LUT training-data-density and kNN diagnostics. Do not use the new fast plot as true 10k Garfield++ data.

> **K2A-v2 development started (2026-12-02):** [separate k2a-v2 component](../k2a-v2/README.md) now provides an experimental fail-closed radius-only proposal with byte-identical K2A-v1 passthrough, 977 nonsealed-event replay, synthetic out-of-domain tests and ±wire coverage inventory. It is **source-committed but not yet WSL-tested or physically S0 validated**. The original K2A kernel, 929/977 reference acceptance, LUT2 and sealed data remain unchanged. Do **not** count the 46 proposed radius-only candidates as experimentally or microscopically validated rescued events; full S0/extended-radius and wider-wire kernel validation remain pending.

## Status

| Level | What |
|---|---|
| Implemented | extraction, LUT build, generation, oracle, ionisation model, ionisation report, complete fast-chain validation, three-chain bench, K2A domain accounting |
| Synthetically tested | everything above, on stub Garfield++/ROOT archives and toy worlds (`selftest`, below). Not physics |
| Real-archive tested | **nothing yet.** The real-archive steps are prepared, not run (they must be started by hand after review) |
| Scientifically validated | **nothing.** The primary LUT and the fast chain are not validated against data or against the Garfield++ chain |

The validated S0 → K2A result (frozen kernel, 192-event statistics) is a separate, earlier result and is not changed
by anything here. The sealed 20-event holdout is refused by the extractor before any file is opened.

## Why records, not fitted distributions

Each archived primary is one joint sample of electron transport plus avalanche given its start point. Drawing a whole
record keeps every correlation (gain with cloud width, collecting wire with time and direction) without modelling it.
Ion-less primaries (attachment) are records with no cloud, so survival comes out right. A primary whose avalanche
reaches two wires gives a record with two clouds.

## Files

| File | What it does |
|---|---|
| `PrimaryRecords.hh` | pure C++: (primaries, ion births, frame) → one row per (primary, cloud). Cloud quantities from `BirthMoments::Compute` **unchanged**; adds k0, du0, v0, dk, dw, delay; checks D_U/D_V reconstruction (1e-9 mm) and the per-primary census |
| `primary_lut_extract.cc` | ROOT front end, batch, read-only. Refuses sealed slots. Writes `EVENT.primaries.csv`, `EVENT.moments.csv` (identity check), `EVENT.frame.json`, `EVENT.event.json` (Geant4 segment in/out, path length, momentum, patch shift; non-finite values written as `null`) |
| `ionization.py` | reads the archive Heed CSVs (`*_heed_clusters.csv`, `*_heed_primaries.csv`), the Poisson + empirical cluster model, statistics, bootstrap, historical comparison, displacement study |
| `historical_heed_reference.json` | the historical Heed calibrations, transcribed with provenance (not recomputed) |
| `primary_lut.py build` | leakage-free train/holdout split, start-cell grid, folding, pooling of sparse cells, ionisation model from the training events → `lut.npz`, `lut.json`, `ionization.npz`, `coverage.csv` |
| `primary_lut.py generate` / `validate` | moments for held-out events from their real primaries; LUT-alone comparison (`--oracle` must reproduce the true files) |
| `primary_lut.py ionization` | archive Heed statistics (train / holdout / all, bootstrap) vs history; λ vs βγ; displacements |
| `primary_lut.py validate-fast` | complete fast chain vs held-out archives, through the unchanged K2A; domain charge fractions. `--no-k2a`: ion-cloud level only |
| `primary_lut.py bench` | wall time per muon of the three chains (below), paired ratios, plot |
| `primary_lut.py strips` | strip observables from `k2a_strip_eval` outputs |
| `extra_electrons.py`, `run_extra_electrons.sh` | extra single-electron Garfield++ runs (plan, smoke, parallel run, status, extraction + check gate, comparison with the archive) |
| `check_seeded_generator_diff.py` | the seeded generator copy differs from the frozen one only in marked blocks |
| `stage0_check.py` | read-only input check before stage 1 (run by `init`; also standalone with S0 and kernel reports) |
| `identity_check.py` | gate 1: extraction complete and byte-identical to the preflight moments (no silent exclusions) |
| `run_stage1_lut_only.sh` | fail-fast stage-1 wrapper (no K2A), one step per call, STATE file of recorded outputs |
| `run_primary_lut.sh` | WSL runner for all steps; prints `EXTRACT=`, `LUT=`, `GEN=`, `REPORT=`, `K2A=`, `ION=`, `VFAST=`, `BENCH=` |
| `tests/` | `primary_records_t0.cc`, `test_primary_lut_synthetic.py`, `test_ionization_synthetic.py`, `test_primary_lut_stub.sh` |

All JSON output is strict: NaN and Infinity are written as `null` (`json.dumps(allow_nan=False)`); a reader with a
strict parser never sees a non-standard token.

## LUT design (all switchable)

* **Grid**: cells of 0.1 mm (u) × 0.2 mm (v) around the start wire.
* **Folding** (default on): mirror in u (C1 → −C1, S2 → −S2, dk → −dk) and in v (S1 → −S1, S2 → −S2, A → −A);
  15 × 15 cells with four times the statistics. `--no-fold` keeps 30 × 30 to test the assumption.
* **Sparse cells**: fewer than `--min-records` (20) records → the smallest square ring of neighbours reaching 20
  (radius per cell in `coverage.csv`).
* **Training wires**: start wire |k0| ≤ 1 (`--max-start-wire`).
* **Record draw** (`--draw`, on `generate`, `validate-fast`, `bench`): `cell` (default, unchanged) draws a record
  uniformly from the start cell's pool; `knn --k K` draws uniformly from the K records nearest to the actual
  (folded) start point, across cell boundaries (exact search, numpy only). Either way the drawn record is a complete
  joint avalanche outcome (charge, delay, r_eff, angular moments together); only the conditioning on the start
  position changes. Electrons of one Heed cluster keep independent draws (no shared random numbers): the shared
  start position is the only correlation the draw adds. A small K makes nearby electrons reuse the same record
  (`same_record` in `pairs.csv.gz`), so K is chosen on training data (below), not on the held-out events.

## Choosing the draw without the held-out events (`tune-k`)

The 202 held-out events have been inspected repeatedly and are a development sample now; the 20 sealed events stay
sealed. `tune-k LUT EXTRACT [REPLICAS [K ...]]`:

1. `inner-split`: about 20 % of the LUT's TRAINING events, grouped by generator event with a salted hash (independent
   of the outer split); the outer held-out events are never in it.
2. inner LUT: the same build options (`build-options LUT`, including `--extra`), the inner list held out,
   `--exclude-list LUT/holdout_events.txt` (the outer held-out events are used for nothing).
3. `validate-fast --no-k2a --spread none` (lut_real_heed only) for the cell draw and each K, then `diagnose`.
4. `diag-table --select`, rule fixed in advance: among settings without a cloud-level KS screening flag, the
   smallest |z| of the pooled same-cluster delay-difference RMS; within 0.5 of it, the smoothest (largest K; the
   cell draw counts as the largest). The metric is two-sided: too coarse a draw spreads the delays of neighbours
   (cell draw), too fine a draw reuses records and shrinks them.

`validate-knn LUT EXTRACT K` then compares the cell draw and the chosen K on the held-out events with the same seeds.

## Diagnostics (`diagnose LUT EXTRACT VFAST`)

On a `validate-fast` output (older ones without `pairs.csv.gz` work too; pairs are then rebuilt from the moments):

1. **Delay = mu(start) + residual** on the LUT records: mu by the leave-one-out mean of the k nearest records
   (`--k-decomp 20`); within-cell variance split into a positional part and the stochastic residual, overall, by
   start distance to the wire and by record source (archive / extra).
2. **Paired delay residual**: delay(gen) − delay(true) of the largest cloud of the SAME real Heed primary. With an
   exact position-conditional draw its rms is √2 × the stochastic rms; the excess is positional mismatch.
3. **Same-cluster pairs pooled** over pairs (not the mean of per-event RMS values): RMS of delay differences vs the
   pairs' start separation, KS of |Δt|, same-wire and same-record fractions, event bootstrap.
4. **A_event and S1_event** = Σ Q·A / Σ Q: numerator and denominator separately, the charge–asymmetry correlation
   term (charge-weighted minus plain mean), and charge-weighted A by cloud-charge quintile, signed start v, |du|,
   collecting-wire offset and cloud multiplicity, each with its contribution to the overall difference.
5. **r_eff tail**: quantiles, tail fractions plain and charge-weighted, by start distance, charge and multiplicity,
   and the LUT records' tail by source. No clipping: a tail is reported, not removed.

## Train / holdout split (no leakage)

The split unit is the **generator event** (`source|chunk|event` of the crossing id), not the archive slot: crossings
of one Geant4 event (several stations, or the same crossing re-simulated in two slots) share their track and must not
end up on both sides. The default holdout is 20 % of generator events by a hash of the group key (reproducible).
`--holdout-list` is accepted only if it does not split a group; otherwise `build` stops with
`splits generator events between training and holdout (leakage)`. `lut.json` → `split` records unit, counts and mode.
The LUT, the ionisation model and every fitted quantity come from the training events only.

## Ionisation model

From the archive Heed CSVs of the training events, with the generator's own rules (`microscopic_heed_*` writer):

* clusters counted: every Heed cluster whose along-chord coordinate lies in [−0.005, L + 0.005] mm, **including
  clusters with no electron kept** (n_accepted = 0);
* cluster size: `n_original` (all Heed electrons of the cluster, before the |v| < 3 mm gas cut);
* λ = clusters / summed chord length, per βγ bin (edges 1, 6, 12, 25, 50, 100, 200, ∞; bins merged to ≥ 300
  clusters), so a relativistic rise in the archive is followed, not averaged away;
* electron offsets: a whole archived cluster with exactly that size (only clusters with all electrons kept, so the
  offsets are complete); if none, the nearest larger one sub-sampled; if none, the largest re-sampled. Each fallback is
  counted in the generator statistics;
* `--spread point` puts all electrons of a cluster at the cluster position (to test whether the offsets matter);
* truncated pilot archives (ROOT primaries a strict prefix of the CSV list) are recognised and skipped with the reason;
  any other mismatch between the CSVs and ROOT is fatal.

### Historical comparison (`ionization` step)

`historical_heed_reference.json` holds the 20k-track calibration (10 GeV/c μ⁻, θ = 0, 5.9 mm sampled path,
438,898 clusters, 21.9449 clusters/track, var/mean 1.00399, 2.48003 e/cluster, 54.424 e/track, var/mean ≈ 60.05,
K pmf, P(≥ 10 e) = 4.399 %, largest 1,369) and the 36k-crossing geometry study (6.0944 mm, 22.63875 clusters,
55.99867 electrons per crossing). The report compares, with bootstrap uncertainties, clusters/mm, e/cluster, e/mm
(before and after the gas cut), cluster dispersion (expected count per βγ bin, so a mixed βγ sample does not fake
over-dispersion), E[n²]/E[n], K pmf 0–5, tail fraction and largest cluster; for all events and for βγ ≥ 50 (closest
to the 10 GeV/c library).

Known definitional differences, reported rather than corrected:

* **Path.** The quoted 3.65748/mm divides by 6.0 mm, but the library samples 5.9 mm; the documented density is
  21.9449 / 5.9 = 3.719475/mm (1.7 % higher). The report uses 5.9 mm.
* **Momentum.** The library is one momentum (βγ ≈ 95); the archives follow the Geant4 spectrum (median ≈ 4 GeV/c).
* **Gas cut.** The library counts all Heed electrons; the archive drops electrons with |v| ≥ 3 mm. Both "original"
  and "kept" numbers are reported.
* **Chord.** The library track is perpendicular; archive chords are inclined and slightly longer.

## Complete fast chain (`validate-fast` step)

For each held-out event, compared with the real Heed + Garfield++ archive of the same muon:

| Variant | Primaries | Avalanche |
|---|---|---|
| `true` | archived Heed | archived Garfield++ |
| `lut_real_heed` | archived Heed | primary LUT (isolates the LUT) |
| `fast_empirical` | Poisson clusters + empirical offsets | primary LUT (complete fast chain) |
| `fast_point` | Poisson clusters, point clusters | primary LUT (tests the offsets) |

Quantities: clusters per track and per mm, kept electrons per track and per mm, electrons per cluster, zero-ion
fraction, cloud multiplicity and charge, responding wires and main/second wire fractions, time spread, A, same-cluster
correlations (same collecting wire, delay difference), U/V charge and ratio, lead-strip peak and fraction, strips
above 5 % and 10 %, time to 10 % of the lead (CR-RC³ stand-in shaping, Tp = 100 ns). Each quantity has the
event-paired mean difference with a bootstrap σ, a KS distance, and a true-vs-true baseline (two random halves of the
held-out events) to show the size of ordinary sample fluctuations. The frame check (archived primaries on the Geant4
chord, median distance ≤ `--frame-tol-mm`, 0.25) is enforced: results are written, then the step fails.

## K2A domain accounting

The evaluator is never asked to clip. From each `clouds.csv`, the charge of clouds with each blocking status is
summed and reported as a fraction of the total cloud charge: `r_eff_outside_radial_grid`, `unsupported_anode`,
`strip_offset_outside_table`, `time_outside_window`, `other_blocking`, plus the informational `SHIFT_NEAR_TIE`.
An event with any blocking cloud has no waveforms and is counted as blocked (fraction reported per variant).

## Benchmark (`bench` step)

Per muon, Geant4 excluded (identical input to all chains):

| Chain | Stages | Timing source |
|---|---|---|
| 1 | Heed + Garfield++ microscopic avalanche + detailed S0 | Heed and avalanche: measured wall time, campaign `*_muon_timing.csv`; S0: measured, k2a validation `outcome.json` → `runtime.S0.total_T1_single_pass` |
| 2 | Heed + Garfield++ microscopic avalanche + ions → moments + K2A | as above; ions → moments measured by the extractor (upper bound of `p3_birth_moments`); K2A measured |
| 3 | Poisson clusters + primary LUT + K2A | measured wall time of the Python prototype (median of `--repeat`); K2A measured |

* The same compiled `k2a_strip_eval` and kernel serve chains 2 and 3. Kernel load, cold evaluation, warm evaluation
  (median of `--k2a-repeat`) and process wall (start-up, I/O) are kept apart.
* Chain 1 is reported only for events with a measured S0 time (pass the validation output directories as `S0DIR`);
  no S0 time is ever estimated.
* Ratios are medians of per-event paired ratios (with p10/p90): avalanche stage alone; chain 2 / chain 3 amortised
  (kernel loaded once per job); chain 2 / chain 3 single-event cold; chain 1 / chain 3 amortised.
* Counts: attempted, missing Garfield timing, K2A blocked (fast and true), both usable with timing, with S0. Every
  ratio states how many events entered it; nothing is dropped silently. No usable event → the step fails.
* Selection, fixed before timing: the first N held-out events in sorted id order, plus every event with a measured
  S0 time (timing only; those can be training events).
* Garfield++ and S0 times come from the campaign machine; fast-chain times from the machine running the bench.

## Tests (synthetic, stub Garfield++/ROOT: not physics)

`bash run_primary_lut.sh selftest WORK` runs `tests/test_primary_lut_stub.sh`:

* A: `PrimaryRecords.hh` unit test (14 checks).
* B–C: five stub archives (frozen generator; one inline generator with a zero-ion primary and a truncated primary
  list; one archive re-using another's crossing). Sealed list refused; extracted moments byte-identical to
  `p3_birth_moments`; the zero-ion primary kept.
* D: split by generator event (a leaking holdout list is refused); oracle reproduces `p3_birth_moments` ≤ 1e-9.
* E: the unchanged evaluator gives identical status and waveforms on true and oracle moments.
* G: bench: three chains, strict JSON, counts (attempted, missing timing, S0 pairs), frame check enforced, refusal
  without a usable event.
* H: ionisation report (historical table, λ vs βγ, displacements, strict JSON).
* I: validate-fast (all variants, domain charge by reason, truncated archive skipped with reason); `--no-k2a` runs
  no evaluator and reports no strip observable.
* J: `test_ionization_synthetic.py` (14 checks: λ per βγ bin, K pmf, dispersion, gas-boundary losses, template
  fallbacks, point mode, strict JSON).
* K: stage-1 wrapper and runner gates: missing, differing and duplicated references and a failed extraction each
  stop with nothing recorded; build/validate without gates refused; the complete stage 1 runs without K2A.
* L: seeded generator copy: diff check (tampering refused), equivalence with a frozen run, plan, smoke gate,
  parallel run, resume, failure kept, every planned electron extracted on wire 0 at its start point.
* M: `test_knn_synthetic.py` (exact neighbours vs brute force at edges, corners, outside the records, around the
  anode; the cell draw unchanged including its random-number use); draw options on generate/validate-fast/bench;
  `--exclude-list` refusals; inner split + inner LUT; `tune-k` and `validate-knn` through the runner; `diagnose`,
  also on an output without `pairs.csv.gz`.
* F: `test_primary_lut_synthetic.py` (24 checks: oracle identity, folding signs, held-out means, refusals).

## Running on the archives (WSL)

Prepared, not run. Read-only on archives, selection, preflight and kernel. `PF` is the K2A campaign preflight
directory (`inventory/events_nonsealed.txt` = archive inventory, `moments_nonsealed/` = identity reference). Each step
prints the variable to set for the next one.

**Stage 1, no K2A** (the kernel is not read; `MWPC_K2A_REFERENCE_RUN` is not needed):

| Step | Validates | Needs |
|---|---|---|
| `extract`, `identity` | the extraction reproduces the preflight moments byte for byte | archives, PF, sealed list |
| `build`, `oracle` | records + frame reproduce every true moments file | extraction |
| `ionization` | Poisson cluster model vs archive Heed and vs history | archive Heed CSVs |
| `validate` | **primary LUT alone**: real Heed primaries → LUT → clouds vs Garfield++ clouds | LUT, extraction |
| `validate-fast-ion` | Poisson clusters → LUT → clouds vs archive clouds | LUT with ionisation model |

**Stage 2, with the unchanged K2A** (kernel and evaluator): `k2a` (LUT-alone strip response), `validate-fast`
(complete fast chain, strip observables, domain), `bench` (speed).

Stage 1 goes through the fail-fast wrapper `run_stage1_lut_only.sh` (one step per call). Each step refuses to start
unless the steps before it are recorded in the STATE file, records its output path only after it succeeded, and
stops with a non-zero exit (STATE unchanged) on any failure. It forces `MWPC_K2A_REFERENCE_RUN` to a non-existent
path, so stage 1 cannot read the kernel even by accident, and refuses to run uncommitted code. `init` runs
`stage0_check.py` (read-only) and creates nothing unless it passes: preflight inventory passed; the selection is the one
the preflight recorded (`inventory/inventory_check.json`; used automatically when `MWPC_SIGNAL40_OUTPUT` is not
exported); sealed list readable and consistent with the recorded count; every inventory archive present; exactly one
preflight moments file per inventory event. It also reports the Heed CSVs and timing files next to the archives.

```bash
S1=test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_stage1_lut_only.sh
ST="$MWPC_PRIMARY_LUT_OUT/stage1_$(date -u +%Y%m%dT%H%M%SZ).env"
bash $S1 "$ST" init "$PF"
bash $S1 "$ST" extract              # every inventory event must extract; otherwise EXTRACT is not recorded
bash $S1 "$ST" identity             # gate 1
bash $S1 "$ST" build
bash $S1 "$ST" oracle               # gate 2
bash $S1 "$ST" ionization
bash $S1 "$ST" validate 5
bash $S1 "$ST" validate-fast-ion 0 3
bash $S1 "$ST" status
# stage 2 (direct runner calls; the runner re-checks gates 1 and 2)
R=test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_primary_lut.sh
bash $R k2a      "$LUT" "$EXTRACT" "$GEN" 40        # K2A=...
bash $R validate-fast "$LUT" "$EXTRACT" 40 3        # VFAST=...
bash $R bench    "$LUT" "$EXTRACT" 40 $S0DIRS       # BENCH=...  (each S0DIR holds muons/muon_NNNN/outcome.json)
```

Gates (also enforced by the runner itself, for direct calls):

* **Extraction**: the extractor exit is checked; if any event fails, `EXTRACT=` is not printed.
* **Gate 1** (`identity_check.py` → `EXTRACT/../identity.json`): the inventory has unique ids and no sealed slot;
  `batch.json` lists exactly the inventory, all OK; every event has its four files and exactly one preflight moments
  file (none missing, none duplicated across chunks), byte-identical. Every failing event is listed by reason.
  `build` and `oracle` refuse an extraction without a passed gate 1.
* **Gate 2** (`LUT.oracle.json`): `--oracle` reproduces every extracted event (missing or unexpected files fail).
  All later steps refuse a LUT/extraction pair without a passed gate 2.
* A passed gate report is never overwritten; a failed one is renamed aside so a corrected rerun is possible.

Send back: `LUT/lut.json`, `LUT/coverage.csv`, `ION/ionization_report.{md,json}`, `REPORT/validate.json`,
`VFASTION/validate_fast.json`, then `K2A/strips.json`, `VFAST/validate_fast.json`, `BENCH/bench.{json,png}`.

## Extra electrons (dedicated Garfield++ runs for the LUT)

The archive gives about 160 records per folded cell. More records per cell are needed to draw from the records that
started nearest to each electron (the LUT-only validation shows a 10 % excess in same-cluster delay differences from
the position inside a 0.1 x 0.2 mm cell) and to test the folding with full statistics.

* **Generator**: `mwpc-avalanche/phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx`, a copy of the frozen
  2100 V generator in which ONLY the source of the primary electrons changes: with `--seeded-cathode-ion-reference
  INPUT PREFIX 2100 0 weighted 256 OUT.root SEEDS.csv` they are read from a seed list instead of TrackHeed. Field, gas,
  Penning 0.57, 0.1 eV isotropic start, per-electron Garfield seed rule, K256 reservoir and archive writer are frozen
  code. `check_seeded_generator_diff.py` proves the copy restores byte-identically to the frozen source outside four
  marked blocks; the stub test runs the copy on a frozen muon's own Heed primaries and gets identical records, per-seed
  table and ion reservoir. CMake refuses to build if the frozen source's sha256 changed.
* **Plan** (`extra_electrons.py plan`): every folded cell is topped up to `TARGET` records; electrons uniform inside the
  cell, random quadrant (so the folding is tested), w = 0, t = 0, wire 0; shuffled into chunks (one generator job each,
  own synthetic crossing that is NOT a muon and fixes only the frame and the Garfield seed namespace).
* **Runner** (`run_extra_electrons.sh`): `smoke` (5 electrons: time, memory, disk, records on wire 0 at the planned
  points) gates `run`; `run PLAN JOBS` checks memory (1.3 x measured per job), disk (1.5 x) and CPUs, runs chunks with
  `nice 10`, is resumable (only chunks without DONE), keeps failed attempts, refuses a stale or uncommitted binary.

* **Repair** (`run_extra_electrons.sh repair PLAN [--dry-run]`): an electron planned inside the 30 µm anode is refused
  by Garfield (`successful = 0`), and the frozen archive reader then refuses the whole chunk. `repair` re-plans each such
  chunk without those electrons (old output kept as `out_failed_<stamp>`, original seed files kept, `plan.json` updated,
  `repairs.json` written); `run PLAN JOBS` then re-runs only those chunks. Failures with the start outside the anode are
  refused (inspect first). New plans no longer place starts within 15.5 µm of the wire axis. The repair writes a journal
  (`repair.pending.json`; `run` / `extract` / `check` refuse while it exists), updates `plan.json` atomically after each
  chunk, writes the old -> new electron index and Garfield-seed mapping (`repair_mapping_<stamp>.csv`; repaired chunks
  are a NEW random realisation) and recounts `cells.csv` / the plan's coverage (`cells_below_target`). `recount PLAN`
  does the mapping and the recount for a plan repaired by the first version. `run` refuses a chunk whose seed or
  input file no longer matches `plan.json`.
* **Anode scan** (`anode_scan.py PF OUT.json`, read-only, sealed slots skipped before any file is opened): the frozen
  generator draws Heed primaries in a wire-free volume, so a Heed start can lie inside an anode; Garfield refuses it
  and the frozen reader refuses that whole archive. The scan counts, over all non-sealed slot directories, primaries
  inside the anode and unsuccessful primaries, and lists the affected and the non-usable slots.
* **Extraction + check gate** (`run_extra_electrons.sh extract PLAN`): refuses unless every chunk is DONE; runs the
  unchanged `primary_lut_extract` (sealed list as always; extra ids are `extra_1000NN`) into `PLAN/extract_<stamp>/events`,
  then `extra_electrons.py check` writes `extra_check.json`: chunk outputs intact (`SHA256SUMS`), seed files unchanged
  since planning, every chunk extracted from its own archive, one record per planned electron with start
  (u0, v0) = placement (1e-9 mm), w0 = t0 = 0, start wire 0. `EXTRA_EXTRACT=` is printed only if it passes.
* **Comparison** (`run_extra_electrons.sh compare PLAN EXTRA_EXTRACT ARCHIVE_EXTRACT`, review report, not a gate):
  extras vs the archive TRAINING records of the plan's LUT (held-out events are not read), per folded cell: survival,
  multi-wire fraction, main-cloud charge, delay, dw, r_eff, folded C1, S1, A. Global means with the extras reweighted to
  the archive's cell occupancy (pulls), per-cell KS / two-proportion tests (fraction of cells with p < 0.01; 1 % if
  identical) and the folding test inside the extras (the start quadrants of each folded cell). Verdict CONSISTENT /
  DIFFERENT with the thresholds written into `compare.json`. Archive uncertainties from a bootstrap over whole generator
  events; extras also position-matched (reweighted to the archive's 2 x 2 sub-cell occupancy in each cell); relative
  differences reported. Exploratory: not a gate and not a proof of equivalence.
* **Build** (`run_primary_lut.sh build EXTRACT ... --extra EXTRA_EXTRACT`): gated on `extra_check.json`. The extra
  records join the training pool only; the split, the held-out events, the archive records and the ionisation model are
  unchanged (`lut.json`: `records_archive`, `records_extra`, `extra.inputs_sha256`; `coverage.csv`: own records per
  cell from each source). Then the usual oracle gate and validations on the archive's held-out events.

```bash
X=test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_extra_electrons.sh
R=test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_primary_lut.sh
bash $X plan "$LUT" 1000 1000          # PLAN=...  (186k electrons for the folded 2100 V LUT)
bash $X smoke "$PLAN"
bash $X run "$PLAN" 16                 # resumable; status: bash $X status "$PLAN"
bash $X repair "$PLAN" --dry-run && bash $X repair "$PLAN" && bash $X run "$PLAN" 12   # only if extract reports a failed primary
bash $X extract "$PLAN"                # EXTRA_EXTRACT=...  (check gate)
bash $X compare "$PLAN" "$EXTRA_EXTRACT" "$EXTRACT"            # review compare.md before building
bash $R build "$EXTRACT" --extra "$EXTRA_EXTRACT"              # LUT2=... (same split as the first LUT)
python3 $P/primary_lut.py same-split "$LUT" "$LUT2" lut1_vs_lut2.json    # same train/holdout/split/ionisation model
bash $R oracle "$LUT2" "$EXTRACT"; bash $R validate "$LUT2" "$EXTRACT"; bash $R validate-fast-ion "$LUT2" "$EXTRACT"
```

## Open physics questions

* **λ(βγ).** The ionisation step measures whether the archive cluster rate follows the relativistic rise and how it
  compares with the 10 GeV/c library; the fast chain uses the archive's own λ per βγ bin.
* **Track context.** Draws are independent per primary given its start cell; correlations between primaries of one
  muon (V0) are tested by the event-level spreads and same-cluster pairs in `validate-fast`.
* **Cluster offsets.** `fast_point` vs `fast_empirical` shows whether placing a cluster's electrons at one point is
  adequate; templates come only from complete clusters, which under-represents large clusters near the cathodes.
* **Heavy tail.** E[n²]/E[n] is dominated by rare large clusters; its bootstrap interval is wide.
* **Validity domain.** 2100 V, B = 0, Ar/CO2 70:30, interior wires, muons in the archive βγ range. Hadrons or other
  conditions need new archives.
* **Speed.** The fast stages are a Python prototype on a different machine from the Garfield++ campaign; a C++ port
  and timing on the campaign machine are needed before quoting a production speed-up.

## Basic MWPC response study (2026-12-23, branch dev/claude-mwpc-response-study-20261223)

Plan, data inventory, feasibility and costs: `RESPONSE_STUDY_PLAN_20261223.md`.
`mwpc_response.py` (+ `atlas_style.py`): `extract` (one pass over `strip_incidence_v2` native and scan runs) then
`study1` (individual muons), `study3` (strips needed, paired lead ± n), `study4` (U/V correlation and asymmetry),
`study6` (cluster width drivers); `selftest` runs everything on a mock run in the real file layouts. Existing data
only; every output directory is new.
Later additions on the same branch: `strip_pitch_scan.py` (study 2 input, 90,000 vertical muons across one strip pitch,
then the unchanged `strip_incidence_scan.py` stages), `study2`, `study2sep` (bias split: window truncation vs discrete
sampling), `study5` (electron/ion currents), `study7` (profile vs integration time), `timing` (avalanche times; test of
the 100 ns U/V correlation), `study8` / `study8cmp` (idealised thresholds; comparison with the VMM3a replay on the
both-plane efficiency axis). A failed step keeps its partial output as `<out>.failed-<time>`.
**Results and corrections: `RESPONSE_STUDY_RESULTS_20261223.md`.**
Reproduction into a new output root: `bash run_response_study.sh` (`PITCHSCAN=1` also regenerates the study-2 input).
PI deck v10 (slides 24–36, backups 52–58) and the technical report carry the figures with a six-point explanation each.
