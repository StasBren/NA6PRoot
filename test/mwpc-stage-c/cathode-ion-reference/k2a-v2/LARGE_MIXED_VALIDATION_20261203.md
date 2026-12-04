# Independent large mixed response benchmark and microscopic reference plan — 2026-12-03

Continuation of WIDE_CENTRAL_KERNEL_20261203.md. All figures below are user-reported completed WSL outputs, not newly executed remotely.

## Independent 93,158 crossing response benchmark — COMPLETE

Native bank $R/mixed_crossings_100000_v1, 147 collisions seed 202612038, 121153 generated primary hadrons + signal muons, 93158 gas crossings, 35737 unique gas-reaching tracks, all 298 chambers. Native SHA256 0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292. Transport 2999.883s. Response $R/mixed_fast_crossings_100000_v1, same seed, frozen LUT2 and central33 v2 (kernel ID 44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97), original and new K2A computed on same moments. 85710 geometry-ready.

| Outcome | Count |
|---|---:|
| K2A_COMPUTED | 75975 |
| GEOMETRY_BLOCKED | 7441 |
| OUTSIDE_HEED_SOURCE_DOMAIN | 9234 |
| UNSUPPORTED_PDG | 7 |
| K2A_BLOCKED_DOMAIN | 452 |
| NO_PRIMARY_ELECTRONS | 39 |
| NO_AVALANCHE_CLOUDS | 10 |

Coverage 75975/93158=81.5549926% of crossings, 75975/76427=99.4085860% of K2A jobs. Old accepted 74141, common accepted 74141, new only 1834, bounded accepted 21. No loss of old accepted. None of these are detector efficiency. Electron 20276/37091 computed, geometry 7411, source 9050, K2A 330, no primary 19, no avalanche 5; positron 8755/9083 computed, source184, K2A108, geometry27, no primary9. Momentum bins recorded in summary for geometry-ready subset, not all native crossings: below 1MeV/c 9050/184; 1–30MeV/c 15921/5154. Non-e +/- computed 46944/46984 including seven unsupported species. Full blocked case reasons not yet inspected in large sample.

| Station | Native | Computed |
|---|---:|---:|
| MS0 | 32706 | 26046 |
| MS1 | 25621 | 20588 |
| MS2 | 12532 | 10313 |
| MS3 | 11151 | 9344 |
| MS4 | 5554 | 4838 |
| MS5 | 5594 | 4846 |

Common 74141 Q100 plane-total relative L2 U .0016860310613550677 V .0016376902373688683; max absolute delta U 37.81683921367403fC V 36.09226952373683fC. Not per-strip or absolute physical validation.

Wall seconds setup 2.103843789023813, Heed 258.757585741987, LUT_prepare 284.09036636399105 (includes moment preparation/I/O), new batch 13.181225381995318, old batch 230.37320921500213, total before report incl old 793.5299095800146. New stage sum 558.133021277s, 2.36% K2A. Batch wall speedup 17.477x for same integrated observable (not full waveform), coverage differs; earlier common-source evaluation speedup 53.82x from pilot, not measured common-only compute ratio for large bank yet. Native transport separate. No further K2A speed optimization warranted now.

Measured stage-summed per crossing times (including partial refusals) n/mean/median/p95/p99/max ms: -321 87/7.87968/7.52042/10.1727/13.7294/16.1085; -211 2217/7.93409/7.48998/10.3614/14.8871/38.7149; -13 18071/2.19916/1.92625/3.61032/8.05008/25.2978; -11 9056/8.23841/7.84516/11.5407/16.8764/35.9021; 11 29680/5.81399/7.43868/10.6574/15.2427/51.7867; 13 17754/2.19891/1.93648/3.60181/7.70193/24.5493; 211 2457/7.93791/7.49705/10.287/15.6471/46.9139; 321 592/8.0495/7.41647/10.2976/17.4066/92.8461; 2212 5752/10.7435/8.27777/19.093/44.2968/799.979; d 43/26.5181/10.679/53.8125/305.669/397.653; alpha 1/130.004 throughout. Unsupported unknown, not zero. Per-track timings archived timing.json/md and particle_timing.csv; do not confuse crossing, track and event denominators.

## Independent microscopic validation selection — committed, not executed

select_microscopic_panel.py (7f04ff2) verifies native CSV identity/hash and large summary/ledger counts; seed 202612039. Up to 16 random ordinary common strict accepted crossings per signed major PDG (mu+/-,e+/-,pi+/-,K+/-,p), balanced across available stations by round-robin and distinct native event/track pairs, plus up to 4 d and 1 alpha if available; nominal maximum ordinary 149. Deliberate edge strata: top 4 per-plane absolute Q100 differences, top 4 normalized by old max absolute plane total, high/low nonzero birth charge, long chord, deflection, new-only recoveries, bounded radial, K2A domain refusal (random and long), low-momentum source refusals, short/long geometry refusals, no-primary/no-avalanche controls, all 7 unsupported species. Deduplicate crossing IDs while retaining multiple selection labels. Actual panel size depends on overlap and availability; ordinary stratum not population-weighted, targeted edges not random. All original identities and raw native coords, old/new fast metrics, selected moment paths + hashes preserved. No source mutation. Chord-eligible references get 20 independent true-Heed repeats with new seeds, actual species, chord/phase/momentum and exact existing geometry. Guard-refused/unsupported get NATIVE_STEPS_OR_SPECIES_MODEL_REQUIRED instead of made-up references. Muon Heed reference uses 30MeV/c lower guard for this diagnostic; below-domain requires special treatment. Candidate status does not establish chord physical validity, especially for low-energy e-/e+ scattering. Output $R/mixed_microscopic_panel_v1/{panel.csv,heed_reference_jobs.csv,heed_reference_index.csv,summary.json}. 

New independent primary reference executable mwpc_heed_native_reference_v1 (ee768a4,13ff3e5) derives from existing executed mixed v2 source and adds mu- and mu+ TrackHeed particle map. Retains guards, gas, delta transport, output schema, no change to fast source. Needs local compile/run and log/species checks. Run:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/select_microscopic_panel.py" --tag v1
MB="$R/mixed_heed_build_v1"
cmake -S "$REPO/test/mwpc-avalanche" -B "$MB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$HOME/na6p/install/root"
cmake --build "$MB" --target mwpc_heed_native_reference_v1 -j2
REF="$R/mixed_microscopic_panel_v1"
mkdir "$REF/heed_reference" &&
"$MB/mwpc_heed_native_reference_v1" "$REF/heed_reference_jobs.csv" "$REF/heed_reference/primaries.csv" "$REF/heed_reference/status.csv" "$REF/heed_reference/clusters.csv" > "$REF/heed_reference/heed.log" 2>&1
```
Inspect per-crossing outcomes, cluster/electron distributions and conditional path length/momentum, not one stochastic realization as pointwise truth. Repeat same geometry empirical muon source for matched distributions. Hadron/electron fast primary already true Heed on chord; independent repeats test statistics, NOT validate chord vs real steps. Low energy/short chord and production cuts/delta overlap require native step-level reference; no claim of absolute physical accuracy from repeated chord model.

Next stage: matched conduction starts (same Heed starts) LUT2 vs uncapped AvalancheMicroscopic with controlled reference field (nine-wire source patch consistent with LUT, separate wide-field physics check); compare distributions of gain, drift/birth time, wire, radial/angular moments and resulting charge. Start limited microscopic pilot, estimate cost/sampling convergence before expanding. Use independent seeds, repeated avalanches, stratified primary sampling if heavy tracks, record weights and uncertainty. Then compare K2A to direct weighting of same microscopic births (full/reservoir with convergence and mean-time distinction), including recovered wide cases and actual domain refusals with explicit scope; separate finite-chamber edge/space-charge limitations. Full per-strip waveforms and charge/centroid comparisons remain pending. Do not change LUT or fit to held-out comparisons without reserving independent confirmation set. Profile primary and LUT2 after physics validation, electronics last. Preserve both large ledgers, moments and native gas-step ROOTs; cleanup script reversible diagnostic archive only. No new microscopic results yet.


## Independent primary reference — process completed, accuracy warning unresolved (observed WSL)

User ran mwpc_heed_native_reference_v1 on mixed_microscopic_panel_v1/heed_reference_jobs.csv, output heed_reference/{primaries.csv,status.csv,clusters.csv,heed.log}. Tail reports Heed completed 3300..3800 and terminal PASS native mixed Heed source; inspect per-crossing statuses, but also TrackHeed::Initialise: "Problems occured when calculating the differential cross-section table. Results will be inaccurate." Actual total jobs, per-job census, species/momentum attribution, warning count and cause not yet established. No microscopic avalanches run at this stage. HEED_COMPLETE and terminal PASS are execution/census statuses, not cross-section accuracy gates. Do NOT treat warned data as reference truth. Existing mixed production runs may contain same warning; inspect their full logs before assuming unaffected. Untagged logs cannot reliably attribute warning to a specific crossing from progress counters. Keep all outputs, no overwrite, no threshold changes, no Geant4 rerun.

Diagnostic-only trace executable mwpc_heed_native_reference_trace_v1 (9209b16,3195efb) duplicates reference source with per-job markers HEED_JOB_BEGIN id pdg p_GeV, flush both streams, final HEED_JOB_END_ALL marker; same input jobs, seeds, physics and guard values. Run with stdout+stderr merged into fresh log. Audit audit_heed_reference.py (484d37f) verifies frozen panel manifests, job/index identity and counts, status/cluster/primary accounting in original and tagged replay, byte equality of primaries/clusters and non-timing status equality, exact job-marker order, differential cross-section warning attribution, broad diagnostic lines for review. Writes fresh heed_warning_audit_v1/{reference_job_quality.csv,warned_crossings.csv,log_diagnostics.csv,summary.json}. No-warning flag alone is not proof of physical accuracy; if replay differs, do not transfer warning flags to original untagged realizations as exact. Check actual installed Garfield source condition with grep, not a guess about species or momentum. New code unexecuted on WSL.

```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
cmake -S "$REPO/test/mwpc-avalanche" -B "$MB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$HOME/na6p/install/root"
cmake --build "$MB" --target mwpc_heed_native_reference_trace_v1 -j2
REF="$R/mixed_microscopic_panel_v1"
T="$REF/heed_reference_trace_v1"
mkdir "$T" &&
"$MB/mwpc_heed_native_reference_trace_v1" "$REF/heed_reference_jobs.csv" "$T/primaries.csv" "$T/status.csv" "$T/clusters.csv" > "$T/heed.log" 2>&1 &&
"$V" "$P/audit_heed_reference.py" --panel "$REF" --tag v1
```

Review warning counts in the pilot and large mixed heed.log files (does not attribute individual old jobs). Only after interpreting actual species/momentum warnings and installed cross-section code proceed to primary distribution comparison and matched-start microscopic avalanches. Preserve raw outputs and do not silently drop warned rows.


## Primary reference diagnostic — observed WSL census and installed code

Panel selected exactly 212 distinct native crossings (149 ordinary,63 other); 192 CHORD_HEED_CANDIDATE,20 NATIVE_STEPS_OR_SPECIES_MODEL_REQUIRED; 20 repeats each =>3840 reference jobs, all HEED_COMPLETE. Panel seed 202612039; panel.csv SHA256 50948ab823f063361ccaea3fb8c794dc80434dfd349aefc4806276d98f9a95da; jobs ba0d1a897c064a76cf8f4b3c4218f0ec4ba2ebbdb061ac71552ab355f8f418ed; index f4be4a2c00c8994a74451d843a88c8cd73c26a183c009a6c3173d8cad6ab968e. Large ledger SHA 487d278a820a533f5b6bb79ae9bdf7be97208f3866f30535614cc6b87d9dda52; summary 032d71358958772a6f593ee5d93bd3e1af85fdc6082019721893c77f1b8c6628; jobs a63b3f7f93a0c5b44811feb68bc36e9b0a7abf1e6d3855fe769f9bc32ffd6828.

240 occurrences of "Results will be inaccurate" in original untagged log. First shown after completed2000, preceding EnTransfCS reports 308 negative values in differential cross-section table and "particle speed might be too low". Installed Source/TrackHeed.cc lines 784–794 constructs EnTransfCS(1e-6*m_mass,GetGamma()-1.,m_isElectron,m_matter.get(),m_q), tests !m_transferCs->m_ok, prints warning but continues SetupDelta. This is a failed cross-section quality check, not I/O/census failure. Warning attribution to individual track still unresolved. 240 occurrences compatible with 12 crossings x20, not proved; trace audit counts matching table lines (may be two per occurrence, not same unit as grep count). Need species/velocity attribution with existing traced replay and audit; no new threshold or model change. 

Observed Heed jobs / p range MeV/c / mean,median,max retained electrons: K- 320 /412.170–5155.028 /49.750,36,297; pi- 340 /201.300–3566.349 /56.0853,38,1070; mu+ 320 /60.2797–6064.973 /52.2656,41,532; e+ 540 /1.05808–2559.115 /106.2611,54,940; e- 720 /1.18968–1245.363 /172.9042,62,1393; mu- 360 /152.715–16506.842 /92.1417,38,2054; pi+ 340 /305.905–7022.140 /45.3824,34,415; K+ 320 /115.681–5082.497 /87.8156,41.5,1331; p 460 /34.2924–6409.932 /3102.437,120,28212; d 100 /47.1564–3932.059 /3371.41,231.5,16110; alpha 20 /701.068 /6742.1,6486.5,8193. Pooled over deliberately nonrepresentative panel; not species population averages or physics validation. Max retained electrons 28212 in crossing_00001398_r000, proton p46.822668MeV/c, 12205 clusters. Slowest p beta~.0365, d~.0251, suspected cross-section applicability issue, not established which jobs. Need investigate kinetic-energy/Geant4 edep consistency and stopping/chord assumptions on these tails, do not use high count as physical evidence. 
Existing trace source, CMake target and audit already present; reuse them rather than duplicate. Run exact all-3840 replay with original seeds in separate directory for per-job attribution and byte-identical primary/cluster comparison. Original outputs remain untouched; no microscopic avalanche or Geant4 rerun. Check original pilot and large benchmark logs for warning occurrence counts; cannot assign old untagged warning to individual production jobs from progress messages. No-warning status is not independent validation. Warning-affected references stay explicitly quarantined pending alternative method; clean references can proceed to matched-start comparisons after log review.


## Tagged Heed replay — actual WSL audit COMPLETE, not physics PASS

3840 HEED_COMPLETE jobs, exact non-timing status equality and byte-identical primaries/clusters; 480 cross-section diagnostic lines (two per warning occurrence) both logs, no unattributed or other diagnostic flags. 240 warned jobs /12 crossings (20 each), 3600 no matched warning /180 crossings. Warned crossing PDG:p MeV/c:
321 00027902:115.681036;
2212 00001398:46.822668,00002166:109.859366,00009449:34.292362,00023228:295.676803,00047807:38.036687,00077068:389.253569,00087351:86.910689;
1000010020 00018095:316.206092,00043153:47.156401,00061660:676.585694;
1000020040 00040462:701.068197.
All flagged beta <~.384, no universal validated cutoff. No warning for all selected muons, electrons/positrons, pions, K-; one K+,7p,3d,1alpha warned. Panel selection deliberately nonrepresentative. Alpha has no clean selected reference; do not claim alpha primary validated. Preserve all flagged data. The existing production mixed logs contain 70,70,747 occurrences of Results will be inaccurate (v1/v2 10k, large93k respectively); no exact individual attribution yet. Numerical old/new paired K2A on same input valid conditional on moments, physical source results for warned populations questionable. A future traced production replay should build a separate quality ledger, verify replay identity and preserve previous results; not performed here. Do not apply a blanket beta threshold, or use warned data as primary reference truth.

## Matched-start microscopic pilot and primary comparison — committed, not executed

compare_muon_primary_reference.py (2ab72a8) compares 34 clean native muon chords x20 independent empirical source vs existing true-Heed realizations, same chord and p, frozen LUT2 ionization parameters, independent seeds, cluster/reported/retained counts, equal-crossing mean ratios with crossing-group bootstrap (not full stochastic uncertainty, not population weighted), zero fractions; no fit. Existing empirical source may retain starts within wires unlike Heed; report difference, do not silently filter empirical. 
matched_start_pilot.py (bdde44e) verifies trace gate and frozen LUT hash, selects up to 48 actual reference electron starts from replicate0 of clean panel, 3 folded abs-du bins x4 abs-v bins x4 starts, at most one per native crossing, no warned starts. Nominal 192 independent microscopic avalanches, 128 independent LUT draws per start. Selection deliberately position-balanced; may fewer than 48 if insufficient strata. Local recenter k0->0, w=t=0; offsets/delays are conditional local relative values. Native start provenance retained. C++ phaseB_matched_start_avalanche_v1.cxx (90bbba1), target (575881d), uses previous tested callback moments code, 9 wires -4..4, same field/gas/temperature/pressure/Penning/0.1eV isotropic seed/no size cap as LUT training (extra_electrons.py), independent avalanche seeds, exact callback counts and per-birth-wire moments, separate 64-birth uniform reservoir per cloud, zero-ion successes included, failed runs explicitly recorded and excluded from aggregates. Records endpoint census and compute time. Does not perform Heed, direct ion transport, K2A, space charge or electronics. Compare script validates status/cloud/reservoir census and compares conditional distributions/means, not stochastic pointwise equality. 4 microscopic replicates per start is pilot only (large gain fluctuations), not enough to validate tail distributions or declare full LUT accuracy. Compare per-start results and measure cost before expansion; independent confirmation sample if tuning. 
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/compare_muon_primary_reference.py" --tag v1
"$V" "$P/matched_start_pilot.py" prepare --tag v1
cmake -S "$REPO/test/mwpc-avalanche" -B "$MB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$HOME/na6p/install/root"
cmake --build "$MB" --target mwpc_matched_start_avalanche_v1 -j2
M="$REF/matched_start_v1"
"$MB/mwpc_matched_start_avalanche_v1" "$M/jobs.csv" "$M/microscopic" | tee "$M/microscopic.log"
"$V" "$P/matched_start_pilot.py" compare --tag v1
```
New sources committed, not compiled/executed on WSL. No threshold, source model, LUT or K2A parameter modified. Physical chord/stopping and secondary double-counting limitations persist; investigate energy-deposition based source for low velocity/short tracks separately. Direct cathode validation on matched microscopic ions follows pilot. 


## Matched-start pilot — actual WSL COMPLETE, 2026-12-04

Original C++ commit was incomplete (missing main, linker undefined reference); repaired cd29aee, locally compiled successfully. 48 selected actual Heed starts, 4 independent microscopic repeats per start (192), all ok, 128 LUT2 draws per start (6144); full census and reservoir gates passed. Garfield microscopic-only Penning warning about missing macroscopic table ionisation rates explicitly says ignore for microscopic tracking, 44 Ar excitation levels set to .57. No physical configuration changes. Measured microscopic compute seconds 283.200566328 (mean 1.475s per avalanche, median .9255s, p95 5.075s, p99 7.794s, max 10.6224s from rounded terminal), LUT sampling plus aggregation wall 1.860801033. Not comparable pure evaluator timing; no track-level speedup inferred. 5943505 microscopic callback ions, 51/192 zero-ion successes (26.5625%), 939/6144 LUT zero (15.283203125%). 17 starts no zero among 4,18 one,6 two,7 three,0 four. Equal-start pooled mean ion charge microscopic 4.959658768261547 fC, LUT 5.664962921410717, +14.2208%; pooled conditional positive mean 6.753577897207 vs 6.686941823084 fC (-.9867%). Decomposition E[Q]=P(Q>0)*E[Q|Q>0], pooled equal repetition design, not per-start conditional gain equality. Main aggregate difference survival probability, not conditional mean yield. Micro-only start-group bootstrap zero-fraction exploratory 95% ~.193–.339; not a matched difference interval. Need exact frozen pool probabilities, spatial localization, training record split, and check setup equivalence; do not rescale all gains or adjust zero probabilities yet. 
Equal-start microscopic/LUT/RMS start mean discrepancy: n_clouds .734375/.84716796875/.27856291966, birth delay ns 23.02667035274561/22.835589398126256/3.1068389976064528, r_eff um 17.534985448057423/17.85461885891426/1.2906623117190459, A .05425174677193693/.07282642985054973/.14890524752403225, dw mm .0037949932324440844/.00000361106016077965/.0623728740377102, off-wire fraction .005208333333333333/.008899898086976854/.040912100473362155. Timing/radius/asymmetry/offset means conditional on nonzero cloud support; no final validation claim with only four repeats. Full outputs $REF/matched_start_v1/{starts.csv,jobs.csv,plan.json,microscopic/{status.csv,clouds.csv,reservoir.csv},comparison/{samples.csv,lut_clouds.csv,per_start.csv,summary.json}}; preserve.

matched_start_survival_audit.py (22dbc91) checks original hashes, status/cloud/ion/reservoir census and observed 51 zero successes; uses exact frozen cell pool records rec_n, cl_N_fC, rec_extra to calculate per-start zero probabilities and mean charge without LUT resampling noise; reports archive and extra subsets and folded spatial bins. Convolves Bernoulli probabilities for exact predictive zero-count distribution under independent fixed-start frozen LUT null; hypothesis assumes identical physics/configuration, not universal acceptance criterion. Endpoint count for zero-ion runs (with/without collected electron) is diagnostic only, not direct mechanism classification. prepare mode writes separate survival_audit_v1/{pilot_per_start.csv,pilot_summary.json,jobs.csv,plan.json}, plans 12 additional repeats per same 48 positions (576 new avalanches, 16 total/start), distinct seeds and IDs, no alteration of old files. Report mode audits new status/cloud/reservoir census and original/continuation-only/combined predictions, per-start and bins, separate confirmation on same positions not independent geometry sample. New script not executed on WSL. Nominal counts chosen to reduce MC uncertainty while retaining original 192; further distinct positions held out for confirmation after any tuning. No new LUT fit, no primary source changes. 
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/matched_start_survival_audit.py" prepare --tag v1
S="$REF/matched_start_v1/survival_audit_v1"
(
  set -o pipefail
  "$MB/mwpc_matched_start_avalanche_v1" "$S/jobs.csv" "$S/microscopic" 2>&1 | tee "$S/microscopic.log"
) && "$V" "$P/matched_start_survival_audit.py" report --tag v1
```
Inspect prepare results before launching continuation, especially pool archive/extra zero rate and spatial bins; review training vs pilot exact microscopic configuration before interpreting difference as intrinsic LUT defect. Primary muon comparison result not yet reported. K2A matched microscopic-ion waveform stage still pending, may proceed independently after preserving reservoirs.

### Survival audit schema compatibility fix

WSL prepare initially raised KeyError: rec_extra. Frozen lut_20261130T190842Z predates the optional per-record archive/extra provenance array expected by the diagnostic. Fix d71f9c6 detects optional field, validates it if present, otherwise records UNAVAILABLE_NO_REC_EXTRA and skips provenance-specific aggregate columns. Full-pool exact zero probabilities, charge means, predictive convolution and continuation job generation unchanged; no inferred ordering or provenance, no modification of LUT. Failure occurred before output directory creation. Pull and rerun prepare --tag v1; no new microscopic simulation required for this diagnostic. Fix committed and source reviewed, local execution pending.


## Exact frozen-pool survival audit — actual WSL prepare PASS, 2026-12-04

$REF/matched_start_v1/survival_audit_v1/{pilot_per_start.csv,pilot_summary.json,jobs.csv,plan.json} created successfully after schema compatibility fix. No rec_extra in frozen NPZ; per-record provenance split unavailable, do not infer ordering. 48 starts,192 microscopic runs,51 zero-ion successes (.265625), exact equal-start LUT2 pool zero fraction .16090788254128752, expected zero count 30.894313447927196, fixed-start Poisson-binomial 95% predictive count interval [21,41], upper-tail probability P(N>=51)=.0001416188912098679 under independent frozen-LUT predictions and equivalent physics configurations. This rejects equality for the selected fixed starts under those assumptions; not a universal population efficiency result or proof of mechanism. Mean charge microscopic 4.959658768261547fC vs exact LUT pool 5.63073001701036fC (+13.53%); pooled conditional positive means 6.7535778972072125 vs 6.710502815904977fC (-.638%). Main pooled mean discrepancy zero-ion fraction. All 51 zero-ion cases have collected=0 under heuristic endpoint classifier, none have a classified collected endpoint. This is consistent with losses before multiplication, not proof of attachment; original simulator did not retain terminal status codes or exact terminal positions, so cause unresolved. 
Spatial bin zero probabilities (micro/exact LUT), u_bin 0: v0 .0625/.087645, v1 .375/.16475, v2 .0625/.18725, v3 .625/.19925; u_bin1: .125/.154,.1875/.15225,.3125/.17825,.375/.17725; u_bin2: .125/.1545,.25/.148,.5/.16,.1875/.16775. Four starts x4 runs each bin, bins equal-weighted; v-band pooled micro/LUT .1041667/.1320483,.2708333/.155,.2916667/.1751667,.3958333/.1814167. Farther-from-anode-plane pattern is exploratory with sparse per-position stats; cannot establish attachment or monotonic relation. Check exact archived microscopic configuration, loss endpoint statuses and start-position averaging before any model correction. No gain rescaling. Continue already prepared independent 576 avalanches (12 per start), same 48 positions, distinct seeds, original outputs unchanged. Continuation-only and combined reports; no Geant4 or Heed reruns needed. User has not reported continuation execution or independent muon primary comparison results yet.
