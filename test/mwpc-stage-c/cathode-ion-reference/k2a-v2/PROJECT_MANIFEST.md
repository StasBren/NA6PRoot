# NA60+/DiCE MWPC project — master continuation manifest
**Maintained entry point for new chats and collaborators. Created 2026-12-05.**
Repository: `StasBren/NA6PRoot`; active branch: `dev/primary-lut-2100v-20261129`.
This manifest is a navigation map, not a second chronological notebook. Read current branch contents, not an old commit or chat summary. If the branch changes, update this entry point and NEW_CHAT_PROMPT.md. All paths in links are repository-relative to this directory unless otherwise stated.

## 1. Mandatory startup reading (in order)
| Priority | File | Purpose |
|---|---|---|
| 1 | [CURRENT_HANDOVER.md](CURRENT_HANDOVER.md) | Current state, environment, actual WSL execution evidence, next step |
| 2 | [LARGE_MIXED_VALIDATION_20261203.md](LARGE_MIXED_VALIDATION_20261203.md) | Chronological experiments, measurements, hashes, failure/recovery, decisions; read latest sections and earlier relevant ones |
| 3 | [GEOMETRY_CHANGE_REVALIDATION_20261205.md](GEOMETRY_CHANGE_REVALIDATION_20261205.md) | Dependency graph, conditions for reuse and targeted revalidation after layout/chamber changes |
| 4 | [THESIS_METHODS_20261202.md](../primary-lut/THESIS_METHODS_20261202.md) | Historical physical and numerical methods, thesis reproducibility context; snapshot, not latest status |
| 5 | [INDEPENDENT_REVIEW_20261205.md](INDEPENDENT_REVIEW_20261205.md) | Claude's independent scientific review, unresolved physical and statistical issues |

For PI/presentation work also read the current PI waveform document and dataset index below. For code changes fetch exact current source and relevant input/output schema before proposing edits. Do not infer schemas from filenames, memory or summaries. Read long documents in chunks if necessary; never silently skip recent sections because a tool truncated output.

## 2. Topic-specific documentation
| File | Read when |
|---|---|
| [k2a-v2 README](README.md) | Historical K2A-v2a/v2b development; older status snapshots superseded by later reports |
| [primary-lut README](../primary-lut/README.md) | LUT2 development, plotting, command references; follow newer status pointers |
| [Stage C README](../../README.md) | Native detector-response integration and test structure |
| [INDEPENDENT_ELECTRON_SOURCE_REVIEW_20261207.md](INDEPENDENT_ELECTRON_SOURCE_REVIEW_20261207.md) | Claude's independent review of the electron primary-ionisation candidate: installed Heed delta/Geant4/TrackDegrade source findings, numerical vs physical classification, broadening, library vs Geant4 ownership, prioritised discriminating experiments (P0–P4); read before choosing the next electron model |
| [E1_EVENT_LEVEL_ENVELOPE_PLAN_20261209.md](E1_EVENT_LEVEL_ENVELOPE_PLAN_20261209.md) | Claude's E1 plan: event-level strip-current summation, provisional parametrised electronics, paired source-envelope variants and predeclared detector-level decision rule (plan only) |
| [INDEPENDENT_DETECTOR_LEVEL_REVIEW_20261209.md](INDEPENDENT_DETECTOR_LEVEL_REVIEW_20261209.md) | Claude's detector-level review after P1/P2/P2b: stop microscopic arbitration, hybrid architecture and upstream data needs, stratified error budget, stopping criteria, ownership minimum at 990 eV, cost, roadmap E0–E6; read before planning further electron or validation work |
| [INDEPENDENT_P1_FACTORIAL_REVIEW_20261208.md](INDEPENDENT_P1_FACTORIAL_REVIEW_20261208.md) | Claude's review of P0b–P0d and the failed P1 pilot: URBAN_PEN segfault root cause and fix, Penelope/DPWA registration audit, independent Heed stopping decomposition, priorities, exclusive restricted-Heed ownership scheme and gates |
| [E2_OWNERSHIP_IMPLEMENTATION_PLAN_20261209.md](E2_OWNERSHIP_IMPLEMENTATION_PLAN_20261209.md) | GPT E2 pre-code plan, inspected existing schemas, proposed all-step/owner/closure/library contracts, archive limitations and reduced gates; review before implementation |
| `e2_archive_audit.py` | E2 A0/G1a completed: raw calibration transfer hashes/census verified, positive-step native energy census passes; full G1b pending |
| `e2_energy_ledger.py` and `e2-energy-ledger/` | E2 G2 standalone simple electron accounting at reproduced native cut; output `e2_energy_ledger_v1` (prepared, not executed) |
| [EXCLUSIVE_SOURCE_OWNERSHIP_DESIGN_20261209.md](EXCLUSIVE_SOURCE_OWNERSHIP_DESIGN_20261209.md) | Provisional exclusive per-step restricted-Heed/electron source design; reproduced native cut 990 eV, transport vs response ledgers and G1–G6 gates |
| [INDEPENDENT_HADRON_DOWNSTREAM_REVIEW_20261205.md](INDEPENDENT_HADRON_DOWNSTREAM_REVIEW_20261205.md) | Completed follow-up review, coverage priority, downstream gates; read with latest handover |
| [CLAUDE_REVIEW_REQUEST_20261205.md](CLAUDE_REVIEW_REQUEST_20261205.md) | Historical review request; response in independent hadron/downstream review |
| [FULL_CROSSING_LUT2_CRITERIA_20261205.md](FULL_CROSSING_LUT2_CRITERIA_20261205.md) | Claude's predeclared gates/verdict rule for full-crossing microscopic vs LUT2 (hash-locked by plan.json) |
| [HISTORICAL_AVALANCHE_CONFIGURATION_20261205.md](HISTORICAL_AVALANCHE_CONFIGURATION_20261205.md) | Verified generator/gas/arithmetic/reservoir/seed conventions, Magboltz in-process 200→400 eV table rebuild |
| [HADRON_BACKGROUND_RELIABILITY_20261205.md](HADRON_BACKGROUND_RELIABILITY_20261205.md) | Generator/Geant4/Heed reliability, provenance and background benchmark plan |
| [WIDE_CENTRAL_KERNEL_20261203.md](WIDE_CENTRAL_KERNEL_20261203.md) | Wire convergence, central33 physical tables and numerical extension |
| [HADRON_STRESS_20261203.md](HADRON_STRESS_20261203.md) | Hadron stress cases, direct ion-reservoir comparison and limitations |
| [NA60_VMM3A_READOUT_CONTRACT_20261202.md](NA60_VMM3A_READOUT_CONTRACT_20261202.md) | VMM3a, two-sided stereo-strip design, multiplexing, future electronics |
| [FAST10K_2100V_PLAN.md](../primary-lut/FAST10K_2100V_PLAN.md) | Earlier fast muon study and geometry/numerical gates |
| [GEANT4_2M_DATASET_INDEX.md](../primary-lut/GEANT4_2M_DATASET_INDEX.md) | Completed 6M-parent signal bank, exact native ROOT/CSV paths and provenance |
| [PI_2M_MUON_DATA_RETENTION.md](../../PI_2M_MUON_DATA_RETENTION.md) | Native sample retention and reuse policy |
| [PI_CENTRAL33_977_WAVEFORMS_20261204.md](../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md) | Latest archived microscopic-muon PI replay (read actual measured results, not old plan) |
| [PI_LANDAU_MATCH_20261202.md](../primary-lut/PI_LANDAU_MATCH_20261202.md) | Matched Geant4/Heed/Garfield sample definitions |
| [PI_100NS_FRACTION_AND_GAIN.md](../primary-lut/PI_100NS_FRACTION_AND_GAIN.md) | Charge fractions, time/denominator and gain |
| [ATLAS_ROOT_PLOT_STANDARD.md](../primary-lut/ATLAS_ROOT_PLOT_STANDARD.md) | ROOT/ATLAS-style analysis figures and persisted ROOT histograms |

Project attachments (not necessarily repository files): SPSC-P-373.pdf (proposal), New_chamber_design(1).pdf (design memo), heavy-ion-physics.pdf, 538204_merged.pdf, Study of hard and electromagnetic processes at SPS energy.pdf, electronics count.xlsx, Avalance Phase A.txt. Inspect actual attachment contents when needed; use proposal/memo for experimental requirements and distinguish candidate geometry from final design. K2A textbook note PDF/TeX was delivered in a prior chat; repository copies not established.

## 3. Code map (inspect task-specific files, not all files at startup)
- Native crossings and populations: `../../export_c_geant_muon_crossings.C`, `run_mixed_full_geometry.sh`, `run_mixed_100k_crossings.sh`, `mixed_particle_census.C`; repository `test/genDimuonBgEvent.C`, native geometry and stack implementations in repo.
- Geometry/frame and common chain: `../primary-lut/fast10k_prepare.py` (geometry/frames), `../primary-lut/ionization.py` (historical source), `../primary-lut/primary_lut.py` (LUT and moments), `mixed_full_geometry_fast_v2.py`, `mixed_v2_domain_audit.py`.
- Direct Heed: repository `test/mwpc-avalanche/phaseA_heed_native_reference_trace_v1.cxx`, `phaseA_heed_native_mixed_v2.cxx`; `select_microscopic_panel.py`, `audit_heed_reference.py`, `muon_ionization_calibration_scan.py` (generic trace run/report despite historical name).
- Muon primary source: `muon_rate_candidate.py`, `muon_rate_native_holdout.py`, `muon_multiplicity_audit.py`, `muon_spatial_template_audit.py`, `muon_directional_template_audit.py`, `muon_joint_source.py`, `muon_joint_holdout.py`, `muon_joint_response_holdout.py`, `muon_joint_closeout.py`.
- Hadron primary source: `hadron_heed_domain_scan.py`, `hadron_native_coverage.py`, `hadron_heed_calibration.py`, `hadron_pooled_mark_comparison.py`, `hadron_joint_source.py`, `hadron_native_holdout.py`, `hadron_native_response_holdout.py` (native source and Q100 comparison), `hadron_joint_closeout.py` (read-only closeout), `native_response_coverage.py` (all-species coverage/Edep census), `electron_heed_domain_scan.py`, `electron_heed_isolated.py`, `electron_native_domain.py`, `electron_delta_probe.py`, `electron_gas_step_export.C`, `electron_gas_step_audit.py`, `electron_raw_track_map.C`, `electron_gas_step_identity.py`, `electron_positive_steps.C`, `native_deposition_spatial_audit.py`, `native_electron_ownership.py` and `native_source_vertex_audit.C` (P0a/P0b native exposure and direct-secondary ownership candidates), `g4_electron_box_benchmark.py`, `g4_electron_box_statistics.py`, `g4_pai_box_benchmark.py`, `g4_pai_box_recover.py` and `pai-transport-benchmark/` (gas-only PAI and cost diagnostic), `edep_source_screen.py` (deposition-based spatial/yield source screen), `edep_source_holdout.py` (fresh independent midpoint feasibility panel), `edep_source_tail_audit.py` (rare-tail and electron accounting diagnostic), `edep_lut2_birth_screen.py` (exact frozen-LUT2 avalanche birth moment sensitivity), `edep_k2a_low_energy.py` (sampled low-energy midpoint/binomial response pilot), `edep_offgrid_domain.py` (fresh off-grid midpoint/binomial source and response panel), `edep_wire_diagnostic.py` (exact LUT2 wire occupancy and transverse-spread sensitivity), `edep_strip_replay.py` / `edep_strip_replay.cc` (P0c existing-cloud per-strip Q100 replay and parity), `electron_stopping_table.py` and `stopping-power-benchmark/` (P0d deterministic Geant4 loss/range tables and Heed source evidence), `heed_raw_stopping.py` (matched-material raw Heed stopping law, matched-I control and mesh evidence), `heed_effective_stopping.py` (corrected mesh reconstruction), `independent_heed_stopping_check.py` (independent stopping decomposition and discrete-step bound), `electron_factorial.py` and `electron-factorial/` (P1 controlled scattering/ionisation pilot), `electron_factorial_v2.py` and `electron-factorial-v2/` (gated recovery, preserve v1; I diagnostic), `electron_factorial_pilot_audit.py` (read-only pilot contrast and placement sensitivity), `track_degrade_pilot.py` and `track-degrade-probe/` (P2 independent endpoint API/cost pilot), `track_degrade_reference.py` (sealed-binary targeted P2 reference), `heed_thin_layer.py` (P2b discrete cluster thin-layer diagnostic), `native_gas_cut_evidence.py` (read-only archived gas couple-table evidence), `nativeGasCutDiagnostic.C` (direct native G4 converted cut table after first event), `electron-transport-benchmark/` and `electron-domain-probe/` (isolated signed-electron momentum guard diagnostics); check CURRENT_HANDOVER for execution state.
- Matched-start microscopic avalanche: `matched_start_pilot.py`, `matched_start_survival_audit.py`, `historical_matched_seed_control.py`, `historical_arithmetic_control.py`, `matched_start_seed_dispersion_audit.py` (read-only seed/config/dispersion audit), `full_crossing_lut2_validation.py` (prepare/run/report full-crossing microscopic vs LUT2, Claude); PI questions (Claude, ../primary-lut): `pi_questions.py` (strips/wvalue/dedx/hits/timing; strips includes per-plane parallax fit), `pi_questions_root.C` (figures 40–65), `garfield_w_check.C`, `strip_incidence_scan.py` (native bank muons + synthetic angle scan through Heed → LUT2 → central33), `pi_strip_incidence_diagrams.py` (explanatory diagrams D1–D5 for the strip-incidence slides); repository `test/mwpc-avalanche/phaseB_matched_start_avalanche_v1.cxx`, arithmetic control variant.
- K2A: `../spatial-ablation/s_kernel.py`, `s_green_table.py`, `engine/kernel_eval.cc`; `../k2a-inline/K2AStripEvaluator.hh`; `../primary-lut/kernel_eval_sparse_time.cc`, `kernel_eval_anode_accum.cc`, `K2AStripEvaluatorSparse.hh`, `K2AStripEvaluatorBounded.hh`, `K2AStripEvaluatorCentral33.hh`, `K2AStripEvaluatorCentral33Bounded.hh`, `k2a_batch_central33_100ns.cc`; `wire-convergence/` contains physical convergence/build/extension/audits. See wide-kernel report for exact paths and parity.
- PI: `../primary-lut/run_mip_chain_c33.sh`, `mip_chain_c33.py`, `k2a_waveforms_central33.cc`, `pi_waveform_atlas_root.C`. Claude owns parallel PI task; read current branch, avoid overwriting its work.

## 4. WSL local artifacts (not GitHub files)
Use CURRENT_HANDOVER's shell environment. `R=$HOME/na6p/primary_lut_2100_runs`. The user runs WSL; assistant must not claim access to local files or execution unless user supplies evidence. Check actual manifests and logs before reusing.
| Path under R | Contents / significance |
|---|---|
| lut_20261130T190842Z | Frozen LUT2 plus historical ionization.npz |
| fast10k_pilot100_v1/manifest.json | Frozen LUT checksums |
| k2a_central33_v2/kernel | Current central33 table; ID in handover |
| k2a_central33_v2/summary.json | Table extension hashes/bitwise check |
| k2a_sparse_build_v1 | Compiled endpoint and benchmark executables |
| mixed_heed_build_v1 | Traced reference Heed executable |
| mixed_crossings_100000_v1 | 147-event native bank, 93,158 crossings, native ROOT + crossing CSV |
| mixed_fast_crossings_100000_v1 | Mixed response coverage/timing ledger |
| native_response_coverage_v1 | Measured Edep/unknown-response census |
| electron_heed_domain_scan_v1 | Original exploratory e± guard scan, failed partial run retained |
| electron_heed_isolated_v1 | Completed fault-isolated replay, 54 clean of 72 nodes |
| electron_native_domain_v1 | Completed native endpoint screen, negligible recovery of unknown Edep |
| electron_delta_probe_v1 | Completed synthetic injected delta electron degradation diagnostic,33 clean nodes |
| electron_gas_step_audit_v1 | Completed event/chamber step-vs-hit Edep agreement |
| electron_gas_step_identity_v1 | Failed original-ID audit (ROOT dictionary missing), retained |
| electron_gas_step_identity_v2 | Completed exact raw-ID mapping and per-track/chamber Edep parity |
| native_deposition_spatial_audit_v1 | Completed archive spatial/coverage audit; no microscopic source |
| native_electron_ownership_v1 | Completed native entrance exposure and potential delta-ray source overlap census; no ownership rule yet |
| edep_strip_replay_v1 | Completed P0c per-strip replay; exact endpoint parity, small normalized profile differences, residual centroid differences |
| electron_stopping_table_v1 | Completed Geant4 deterministic tables; small 5–10keV stopping differences, exact Heed/ESTAR comparison pending |
| heed_raw_stopping_v1 | Completed WSL raw stopping reproduction; matched-I control and local mesh evidence |
| heed_effective_stopping_v1 | Completed WSL corrected-mesh reconstruction (index122, anchor 2181eV); independently reproduced |
| electron_factorial_pilot_v1 | P1 pilot: URBAN_MB PASS; URBAN_PEN SIGSEGV (null Penelope fluctuation model, see INDEPENDENT_P1_FACTORIAL_REVIEW); SS arms not run; preserve |
| electron_factorial_pilot_v2 | Completed all smoke, disk, baseline physical-byte parity and main-arm gates; n64 exploratory factorial and I diagnostic, 896 pointwise contrasts |
| electron_factorial_pilot_audit_v1 | Completed midpoint/segment placement audit; small correction does not explain SS/Urban transverse spread; pilot contrasts exploratory |
| track_degrade_pilot_v1 | Completed 64 injections and replay; clean Penning-off, .57 warning; endpoint/cost diagnostics only |
| track_degrade_reference_v1 | Completed 2560 injections, clean; energy-dependent model discrepancies, no production selection |
| heed_thin_layer_v1 | Completed P2b n512: NewTrack zero-birth .5734, G4 .5800, Heed delta .1503; supports straggling hypothesis, not physical equivalence |
| native_gas_cut_init_v1 | Zero-event configuration reproduction, all five original hashes match, no converted cut table obtained |
| native_gas_cut_direct_v1 | Completed one-collision native configuration reproduction; 990 eV e-/e+/gamma cuts, 1 mm range cuts, one used gas couple index18 across 298 logical volumes |
| independent_heed_stopping_check_v1 | Completed WSL independent desk check; reproduces corrected table to 1.6e-13, I-value decomposition, discrete-step upper bound |
| g4_electron_box_v1 | Baseline completed but converted-cut log missing; preserved |
| g4_electron_box_v2 | Completed 9216-event transport benchmark, exact baseline parity |
| g4_electron_box_statistics_v1 | Read-only event bootstrap and spatial comparison; see handover |
| g4_pai_box_v1 | Original failed PAI activation pilot; preserve |
| g4_pai_box_v2 | Explicit activation passed, six audited arms; timing gate interrupted second summary repeat |
| g4_pai_box_v2_recovery_v1 | Prepared recovery of three summary repeats; see handover for execution state |
| edep_source_screen_v1 | Completed expected-yield and spatial placement screen against Heed, midpoint candidate; no detector validation |
| edep_source_holdout_v1 | Completed independent 512-draw/node midpoint feasibility panel; limited equivalence, no detector acceptance |
| edep_source_tail_audit_v1 | Completed read-only tail/escape and electron accounting audit; boundary discrepancies unresolved |
| edep_lut2_birth_screen_v1 | Completed exact frozen LUT2 birth-moment comparison; promising low-energy binomial candidate, high-energy variance mismatch |
| edep_k2a_low_energy_v1 | Completed sampled response pilot: all3584 usable, good mean Q100, residual 10keV parallel wire-count bias |
| edep_offgrid_domain_v1 | Completed independent source/response panel; outward boundary charge excess and reproducible multiwire deficit |
| edep_wire_diagnostic_v1 | Prepared read-only exact wire occupancy and spread diagnostic; see handover |
| fast10k_jpsi_full_v1 | 10k fast muon dataset, not independent microscopic tracks |
| mixed_microscopic_panel_v1 | Independent reference panel, Heed warning audit, matched-start and survival controls; matched_start_v1/seed_dispersion_audit_v1 (read-only audit) |
| strip_incidence_v2 | PI strip response vs incidence: native (35,802 bank muons) and scan (9,450 synthetic, θ_w × θ_u grid) samples, `*_q` analysis + figures; strip_incidence_v1 is a broken partial prepare (unused) |
| full_crossing_lut2_validation_v1 | Full-crossing microscopic vs LUT2: plan, LUT2 arm, null calibration, micro shards, report_v1 (check handover for execution state) |
| muon_ionization_calibration_v1, muon_ionization_calibration_offgrid_v1 | 25k clean synthetic muon jobs, training/test separate |
| muon_ionization_calibration_native_v1 | Native rate holdout |
| muon_rate_candidate_v1, muon_joint_source_v1 | Separate provisional models |
| muon_multiplicity_audit_v1, muon_spatial_template_audit_v1, muon_directional_template_audit_v1 | Statistical/spatial diagnostics |
| muon_ionization_calibration_joint_v1 | Joint muon holdout, response_audit and closeout_audit |
| hadron_heed_domain_scan_v1, hadron_native_coverage_v1 | Supported-domain pilot and native census |
| hadron_heed_calibration_v1 | 60,400 clean jobs, raw tables, comparison and pooled_mark_comparison |
| hadron_joint_source_v1 | Separate provisional hadron model |
| muon_ionization_calibration_hadron_native_v1 | Fresh native hadron Heed holdout, response_audit_v1 and closeout audit (legacy runner directory name; check handover for status) |
| pi_c33_pilot_v1, pi_c33_977_v1 | PI waveform products; verify exact current paths in PI document |

The 6M-parent native signal bank and 977 archived microscopic muon inputs have other canonical locations: use GEANT4_2M_DATASET_INDEX and PI waveform docs. Do not confuse simulated parent count, gas crossings, distinct tracks, independent microscopic avalanches and LUT realizations. Keep local artifacts, hashes, and prior raw outputs. Never assume a local output exists merely from committed code.

## 5. Standing rules for new chats
- Use GitHub tools to fetch branch and exact source. User executes WSL commands; give explicit reproducible commands and restore ROOT/Garfield environment if needed.
- Treat terminal output as the result of the preceding task. Analyze, record measured results, decide next stage; do not ask user to repeat known context.
- Distinguish planned, committed, compiled, executed, numerical parity, independent simulated reference and experimental calibration; report failures and uncertainties. No silently dropping refused/unknown rows or counting them as zero. Preserve frozen references and use separate tags for new runs.
- Fixed-field independent avalanches, no space charge/gain suppression/streamer coupling for the present model, unless user explicitly changes scope. No extrapolation outside model domain. Warning-free Heed is not experimental validation. Validate physically and statistically, not just execution or speed.
- Reuse local physics when dependencies unchanged; regenerate only affected artifacts. Use GEOMETRY_CHANGE_REVALIDATION for new layout/chamber decisions. No automatic invalidation implemented yet.
- Prefer ROOT-style final scientific plots per plotting contract. Report reference, sample definition, normalization, uncertainty, units and exact observable. Keep the PI's microscopic replay separate from accelerated-model tests. Coordinate with Claude, do not duplicate ongoing work.
- After each completed experiment update CURRENT_HANDOVER and chronological notebook with actual results, local artifact paths, hashes where provided, decisions, limits and next command. Update this manifest if a new important document, artifact family, active branch or component appears. Update NEW_CHAT_PROMPT if standing workflow changes. Do not duplicate transient results in the prompt. If tools fail, disclose the incomplete documentation rather than claim success.
- The latest dated, source-supported measured result supersedes earlier plans/snapshots. In a conflict check actual source/logs and reconcile; never silently assume the most recent commit represents successful execution.

## 6. Start a new chat
Use [NEW_CHAT_PROMPT.md](NEW_CHAT_PROMPT.md). One short pointer to this manifest is enough once GitHub access is available. If GitHub access is unavailable, ask only for the essential missing documents or exact output, not a reconstruction of the entire conversation.

### S0 storage maintenance (2026-12-15)
- `s0_trajectory_cleanup.py` (622225a): two-phase strictly allowlisted completed-event trajectory cleanup; dry-run first, reviewed plan hash and explicit idle confirmation for apply. No local execution/deletion confirmed.
