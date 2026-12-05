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


## Independent Claude review — proposed control before LUT2 changes (2026-12-04)

Claude reports historical archive zero-ion fraction 16.8% over 51550 real-Heed electrons, dedicated single-electron training population ~16.9% over 185825, and newer tune_k_20261130T202418Z/inner_lut/lut.npz with rec_extra. These are reported historical figures, not independently re-measured here; aggregate populations differ in starting positions and inner LUT is not the frozen full LUT. No rec_extra field in frozen LUT remains an observed fact; inner LUT offers separate provenance diagnostic, reconstruct full provenance only with verified exact training ordering/counts and extraction hashes. Compare historical per-cell probabilities and actual fixed starts, not only broad marginal |v| bands (different u and within-cell occupancy). Flat/rising marginal trend is suggestive not decisive.
Source review: historical phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx RunGeometry and new phaseB_matched_start_avalanche_v1.cxx both specify Ar/CO2 70:30,293.15K,760Torr,200eV max electron energy,Penning .57,9 wires,3mm pitch,30um dia,2100V,no field wires, +/-3mm cathodes, B=0, .1eV isotropic start, disabled size cap. No obvious nominal field/gas difference identified; setup/lifecycle/random state, execution build provenance, endpoint and extraction semantics still require audit. Historical generator uses explicit phase transform, seed rule 1+(heedSeed+104729*(i+1))%2e9, archived per-seed collected/attached/other and ion_births; use exact existing seeded runner/target with same starts and preferably same random seeds (synthetic station1, phase0; invert seed rule for single-entry job, verify printed seed and coordinates). Do a small paired debugging control first, include zero and nonzero outcomes; same-seed identity is diagnostic not necessary for statistical equivalence. Then compare distributions using same 48 positions and fresh independent seeds if needed. Do not tune LUT until configuration/training selection discrepancy understood. Existing 576 continuation may be reused if already run; if not started, prioritize control. No new simulation or correction done.
PI presentation recommendation: use matched archived microscopic Geant4/Heed/Garfield moments, not LUT2 for physical per-species charge; old 48-muon selection vs 977 nonsealed reference sample explicit. Existing seven-wire model accepted 977/977 at Q100, central33 full waveforms tested on smaller 7us subset, bounded v2 full waveform tested at 150ns; 100ns production endpoint batch is not full waveform. Re-evaluate archived microscopic moments on all 977 with 10ns/7us bounded central33, verify coverage and per-strip waveform/charge comparisons, then compute same provisional shaping observables, do not assert all accepted until run. 93k mixed benchmark suitable for speed and numerical coverage only, explicit source limitations. Claude's PI deck and plot contents not directly inspected here; review based on pasted response.


## Survival continuation — actual WSL COMPLETE, 2026-12-04

576 additional matched-start microscopic avalanches, all successful; continuation 91/576 zeros (.1579861111), expected 92.68294034 from exact pool, predictive 95% [76,110], upper tail .5935318747. Combined 142/768 (.1848958333), expected 123.57725379, predictive [104,144], upper tail .04040835139. Exact frozen LUT zero fraction .16090788254. Continuation-only mean Q 6.1937244725 fC, positive mean 7.3558459715 fC; combined 5.8852080465 and 7.2201913413 vs exact LUT 5.6307300170 and 6.7105028159 (LUT relative differences -4.32%, -7.06%). All 142 zero-ion runs have zero classified collected endpoints, terminal statuses unknown. Microscopic compute 1085.064419506s additional, 1368.264985834s combined. Continuation large initial survival deficit not replicated; combined modest excess remains, do not modify LUT or presume pure survival correction. Combined bins (micro/exact LUT) u0: .09375/.087645,.1875/.16475,.15625/.18725,.421875/.19925; u1:.125/.154,.140625/.15225,.109375/.17825,.265625/.17725; u2:.109375/.1545,.25/.148,.171875/.16,.1875/.16775. Localized cathode-side discrepancy exploratory, 64 microscopic runs per bin.
User also executed inner LUT provenance check (tune_k_20261130T202418Z/inner_lut/lut.npz): extra 185825 records zero .1694, marginal |v| bands 0-.25,.25-1,1-2,2-3.01mm .134/.162/.176/.178 (15521/45887/62163/62254); archive 31899 records zero .1675, .136/.157/.173/.178 (2557/8257/10311/10774). Historical populations closely agree in these marginals, not identical fixed-position comparison. 
Important observed simulator history: after sample340 of continuation, MediumMagboltz requested 218.192eV beyond table and expanded range 200->400eV, reset collision list, increased null-collision rate 5%; sample341 s028_r08 completed. This is a diagnostic lead, not established cause. Historical-generator matched positions/seeds and controlled gas-table initialization/history remain next; preserve all existing outputs. No further model change. K2A textbook note prepared separately for presentation, based on actual central33 builder, BirthMoments, PrimaryRecords, bounded evaluator and anode-accumulation source; separates numerical equivalence and physical approximation.


## Historical matched-seed debugging control — committed, not executed

historical_matched_seed_control.py (4fcd09d) reads original 192 pilot jobs/status and verified plan; selects six observed zero and six nonzero cases with distinct starts, cycles through four |v| bins, deterministic seed. For each, runs historical seeded training generator with unchanged weighted256 archive path and synthetic station1 phase0 input, inverted seed rule for one electron, and runs new matched-start executable in a separate fresh process. Compare original shared-state pilot / fresh new / fresh historical ion counts, endpoint counts, ne/ni; historical attached/other saved. Input positions and seeds verified, binary hashes and old build metadata if available. No physics changes, no archived sources opened or overwritten. Outcome-selected debugging panel not inferential probability sample. Exact agreement strengthens implementation replay; disagreement can reflect RNG call order, gas initialization or history, not prove physics defect. Fresh processes do not replicate historical multi-electron chunk state. Next decide controlled same-order chunk replay and 200/400eV table history tests based on result. User may build old binary in isolated ROOT-enabled CMake directory, keeping existing no-ROOT optimization build intact. Output $REF/matched_start_v1/historical_control_v1. 
Parallel PI deliverable: delegate full 977 nonsealed archived microscopic moment waveform replay to Claude/Codex, using central33 v2 bounded header and anode accumulation, 7000ns/10ns bins, explicit ion and approximate prompt components, report coverage and omissions, use same shaping observables and ROOT style as prior figures. Do not use sampled LUT2 avalanche populations, do not rerun Geant4/Heed/Garfield. First small parity pilot, then all 977, preserve archives, plan disk usage (stream summary and compact waveform format rather than giant repeated-metadata CSV if possible). Compare common 929 original accepted (or 977 seven-wire if full-waveform available), show recovered events separately, no claim all accepted until measured. Provisional shaping not calibrated VMM. 

### Historical control first WSL attempt

Both generators completed the first selected job and passed preliminary seed/start/status checks, but Python aggregation raised TypeError because pandas Series.ne is a method, not the ne column. Fixed explicit bracket access for ne and ni. Preserve partial historical_control_v1 directory; rerun with --tag v2 (same deterministic selection, starts and seeds; only output directory changes). No physics or executable changes. Full control still pending.


## Historical matched-seed control — actual WSL COMPLETE (v2)

12/12 original pilot vs fresh new ion counts identical; 5/12 new vs historical identical (four zero and one nonzero 7688). Outcome-selected six zero/six nonzero, not a probability sample. Counts new/historical: s032_r00 0/0, s005_r00 0/0, s042_r00 0/0, s014_r01 0/94337, s016_r00 0/22028, s038_r03 0/0, s019_r02 7688/7688, s037_r01 21598/7135, s008_r02 54638/61555, s046_r01 40322/5153, s017_r02 161857/139577, s004_r02 88096/117987. Shared gas state not needed to reproduce selected initial cases; not proof against history effects during later 200->400eV table expansion. Same seed divergence not statistical physics bias. No LUT changes.

Source inspection identified two concrete differences: old wire pitch .1*geom.pitchMm (.1*3.0) vs literal .3 in new, and sensor extent (4+.5)*p vs literal 1.35; tiny binary floating-point differences can alter stochastic trajectories. New explicitly sets Garfield ROOT RNG seed 202612040 before gas initialization; old does not. Both reseed for each avalanche via same RandomEngineRoot. Separate diagnostic executable phaseB_matched_start_arithmetic_control_v1.cxx (279f95a; CMake54d079a), modes baseline/geometry/init/both, only changes field pitch/extent and pre-init RNG, adds endpoint -7 attachment tally under same geometric classifier. Python historical_arithmetic_control.py (4785ea9) uses exact 12 existing fresh-process jobs, verifies previous input hashes and census, requires baseline exact count reproduction, records 48 fresh-process runs (4 per seed) and exact agreement with both references, endpoint census. Does not modify either original generator or frozen LUT. Not WSL compiled/executed yet. If geometry or init variant recovers old results, still need distribution-level evidence before claiming systematic bias. If not, inspect remaining setup/build/coordinate precision and RNG call sequence, then prioritize crossing-level signal validation rather than indefinitely chasing bitwise equality. 
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
cmake --build "$MB" --target mwpc_matched_start_arithmetic_control_v1 -j2
"$V" "$P/historical_arithmetic_control.py" --bin "$MB/mwpc_matched_start_arithmetic_control_v1" --tag v1
```
CMake reconfiguration if target unavailable. Output $REF/matched_start_v1/arithmetic_control_v1. Independent muon primary comparison remains pending.


## Geometry-arithmetic control — actual WSL COMPLETE, 2026-12-04

Diagnostic executable compiled successfully; 48 fresh-process runs on the same 12 outcome-selected starts/seeds, four modes. Exact callback ion-count matches to new/historical respectively: baseline 12/5; geometry 5/12; init 12/5; both 5/12. Geometry-only and both reproduced the historical count for every case, including 94337, 22028, 7688, 7135, 61555, 5153, 139577, 117987 ions; zero outcomes also reproduced. Baseline and init reproduced the original new counts for every case. Thus the bundled field-pitch and sensor-extent arithmetic differences fully account for the observed exact ion-count disagreement in this control. Old p=.1*3 vs new p=.3 differs by one binary64 ULP (~5.55e-17 cm); sensor extent arithmetic also differs. This experiment does not isolate pitch from sensor extent separately and does not establish equality or inequality of probability distributions. Initial explicit RNG seed has no observed effect on these counts; later dynamic gas-table rebuild history not tested here. Endpoint counts are saved in comparisons.csv but not supplied in terminal summary. Preserve $REF/matched_start_v1/{historical_control_v2,arithmetic_control_v1}; original simulators and LUT unchanged.

Decision: close immediate pointwise reproduction debugging. Use historical generator or explicit historical geometry arithmetic in future microscopic reference studies for comparability, not a gain/survival correction. Continue statistical validation at crossing level; independent continuation 91/576 vs 92.68 expected zeros, combined 142/768 vs 123.58 expected, pooled conditional mean difference remains -7.06% LUT vs combined micro. No final LUT physics pass. Next run existing compare_muon_primary_reference.py on 34 warning-free muon chords x20 realizations; source inspection verified chord coordinates are mm via fast10k_prepare.geometry -> select_microscopic_panel.py -> audit_heed_reference.py merge, and audit fields match comparison script. Existing Heed data reused, no new microscopic avalanches. If already run, inspect saved summary rather than overwrite. Separate PI full waveform work continues independently. 


## Independent muon primary source comparison — actual WSL COMPLETE, 2026-12-04

Existing $REF/muon_primary_comparison_v1/summary.json supplied. 34 clean muon chords x20 independent realizations per model, 680 Heed +680 empirical. Heed/empirical mean clusters 29.305882352941175/26.819117647058825, relative -0.08485547972701724, crossing bootstrap 95% [-0.16384292491549127,-0.0052105710072676645]; reported electrons 73.37647058823529/63.4, relative -0.13596280262946936, interval [-0.1933414644654377,-0.05310580535695811]; retained electrons 73.37647058823529/63.216176470588216, relative -0.13846801346801374, interval [-0.19267493872990404,-0.0523901254045013]. Each observable Heed zero fraction 1/680, empirical zero fraction0. Pooled reported electrons per cluster ~2.504 vs2.364 (~-5.6%); multiplicative decomposition of total deficit into cluster count and multiplicity factors, small retention difference. This is consistent with earlier ~12% deficit. Selected ordinary/extreme chord panel, not population-weighted, intervals grouped by crossing rather than independent native collision, reference not experimental truth. No correction yet. 
Source review ionization.py: Ncl~Poisson(lambda(bg)*L), lambda=count/length per merged BG_EDGES bins with minimum 300 clusters, lookup clipped at edge bins; K=n_original from single global training cluster-size pool, complete-cluster spatial templates keyed by size, gas-only retention, t0=0. Historical source uses entrance momentum direction with chord-length clipping and entry-centered transverse bounds, new Heed reference uses chord direction, patch-centered bounds, actual geometric chord length and extra inside-wire rejection. Source equivalence not established, despite no dropped electrons in selected clean panel. 
New read-only muon_primary_bias_audit.py (a4905cd) computes exact analytic frozen expected Ncl=lambda*L, Ne=lambda*L*E[K], checks original reference hashes and replicate census, compares by momentum lookup bins, per crossing, ordinary-only panel, cluster multiplicity tails and within-chord Fano factors. No new random draws or fitting; separate output $REF/muon_primary_bias_audit_v1. Source-reviewed, not WSL executed. This separates finite empirical sampling noise, rate/multiplicity differences, extremes and rare tails; cannot identify source-configuration cause alone. Next inspect per-bin residuals, if necessary paired historical/reference Heed source control, then construct a separately versioned training-only calibrated source and fresh held-out verification (do not tune and validate on the same 34 crossings). Crossing-level response study can compare true-Heed+LUT2 with empirical+LUT2 using same frozen K2A separately from primary source recalibration. 
Run:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_primary_bias_audit.py" --tag v1
```


## Analytic frozen muon source bias audit — actual WSL COMPLETE, 2026-12-04

34 distinct tracks,680 clean Heed realizations, p=.0602797–16.50684 GeV/c, chords1.47729–90.51465mm. Exact model expected clusters26.785965 vs Heed29.305882 (-8.5987%), sampled26.819118; expected reported electrons67.158625 vs Heed73.376471 (-8.4739%), sampled63.4. Pooled multiplicity 2.507232 frozen vs2.503814 Heed (+.1365%): earlier apparent global multiplicity deficit from finite sampling, not demonstrated model mean bias. 32 ordinary distinct tracks,640 reps, chords6.00519–10.37355mm: expected clusters20.055141 vs21.39375 (-6.2570%), expected electrons50.282889 vs52.503125 (-4.2288%), sampled46.353125; pooled multiplicity +2.1636%. One bg<1 crossing clipped to first rate bin, long/short extremes influence all-panel results. Heed within-chord cluster Fano all1.04793 ordinary.97808, consistent descriptively with Poisson; electron Fano79.22105/53.07124 vs frozen compound-Poisson Fano74.41508. Reference cluster sizes: all19928, mean2.503814, second moment215.97270, max1423; ordinary13692, mean2.454134, second moment132.41221, max636; training15971, mean2.507232, second moment186.57586, max834. Clusters >=10: all4.29546% contribute48.06197% electrons, ordinary4.18493% contribute46.81567%, training4.20136% contribute47.62630%. Clusters >=100: all.18065% contribute16.18166%, ordinary.17528% contribute15.00208%, training.17532% contribute17.30140%. Rare tails dominate statistical uncertainty, no tail equality claim.
Momentum lookup bins [1,6),[6,12),[12,25),[25,50),[50,100),[100,1e6): Ncross9,7,8,4,3,3; Heed rates3.424118,3.002526,3.297449,3.455667,3.619739,3.712251/mm vs model2.920568,2.936169,3.116577,3.429391,3.557298,3.740231. Rate bias -14.706,-2.210,-5.485,-.760,-1.725,+.754%; analytic electron mean bias -16.880,-9.333,+9.745,+3.078,+.638,-.012%. No fit to small diagnostic panel. Low-momentum dependence, long chords, training/reference source configuration and rare-tail statistics require further study; no universal normalization. 
Next: muon_source_response_audit.py (78baa5e), source propagation diagnostic, not independent microscopic physical validation. Reuses 680 clean Heed primary realizations and deterministically regenerates original 680 empirical sources, checking exact counts against prior comparison and chord/frame against panel. Four independent LUT2 draws per source realization (5440 total), both arms same frozen cell LUT2 and bounded central33 100ns ion endpoint. Keep true zero source/avalanche as zero, blocked as unknown, count empirical inside-wire starts without silently correcting original source, preserve original respective start times. Compare birth and U/V/U+V Q100, all and ordinary, only complete pairs and crossing bootstrap. No new Geant4/Heed/microscopic avalanche simulation, no fitting. Existing central binary from sparse build. New code source-reviewed, not WSL executed. After propagation, design independent larger training/held-out calibration for lambda(bg) especially low bg; use actual Heed as alternative baseline when feasible, compare historical/native source configs before fit. Complete matched full-crossing microscopic avalanche and direct weighting validations remain separate. Claude/Codex 977-waveform code appeared in pull, not execution evidence.
Run: `"$V" "$P/muon_source_response_audit.py" --central-bin "$OPT/k2a_batch_central33_100ns" --tag v1`. Output $REF/muon_source_response_audit_v1.


## Muon source response propagation — actual WSL COMPLETE, 2026-12-04

$REF/muon_source_response_audit_v1/summary.json: 34 native chords x20 source realizations x4 independent LUT2 draws x2 sources =5440 rows. EMPIRICAL2720 K2A_COMPUTED; HEED2716 K2A_COMPUTED and4 NO_PRIMARY_ELECTRONS (one original source repeated four times). Zero LUT failures or K2A refusals, zero inside-wire starts in both source populations, all 680 paired source realizations retained. Not detector efficiency. Mean birth charge Heed/empirical 420.9327323579967/362.2988551810728 fC, relative -13.9295%; U Q100 44.59473455002827/37.984046357489376 (-14.8239%); V44.1922360287114/38.04021924804195 (-13.9210%); U+V88.78697057873967/76.02426560553131 (-14.3745%, crossing bootstrap95% [-20.0341,-6.0093]%). Ordinary32/640 pairs birth300.8120993894548/264.9020265161747 (-11.9377%), U31.853212545641302/27.73086132109263 (-12.9417%), V31.540188295621494/27.757765195283582 (-11.9924%), U+V63.3934008412628/55.488626516376215 (-12.4694%, interval[-20.7822,-3.9936]%). Prepare18.064203s batch.966387s. Ratio of mean birth charge to mean retained electrons Heed~5.7366 vs empirical~5.7311 fC/e; ratio of mean Q100_UV to mean birth charge ~21.093% vs20.984%, not mean event fraction. Sampled electron deficit (-13.85%) closely propagates; exact frozen source expected electron deficit (-8.47% all,-4.23% ordinary) smaller because rare cluster sampling fluctuation. Four LUT draws not four independent source samples; do not infer asymptotic charge bias from these sampled means. No model corrections.

Next: muon_ionization_calibration_scan.py (f39614f) committed, unexecuted. Independent synthetic fixed-momentum Heed scan, existing phaseA_heed_native_reference_trace_v1 executable, 17 beta-gamma nodes .5,.65,.85,1,1.5,2,3,4.5,6,9,12,18,25,50,100,160,250; 500 training normal +250 independent normal test +250 inclined test at each node (17000 jobs, balanced signs). 6mm normal, sqrt(108)mm inclined, initial u=.75mm; no Geant4 or avalanches. Separate seed namespaces and collision refusal, output hashes, per-job warning attribution and census; report rate, SEM, Fano, multiplicity moments/tails, retention vs old frozen rates. Synthetic straight-chord source calibration, not experimental validation or actual native track population. Do not fit test cohorts; independent native validation still needed, no automatic model refit. Explicit low-bg coverage instead of silently clipping; warning nodes quarantined. New code not compiled/executed in WSL, reuses trace executable. Output $R/muon_ionization_calibration_v1. Historical source-config equivalence remains unresolved; calibrate against chosen native-chord reference, not assume old source error. Next inspect rates/uncertainty and fit only training normal nodes if warranted; assess test-normal/inclined and fresh native tracks. 


## Dedicated muon rate calibration — actual WSL COMPLETE, 2026-12-04

$R/muon_ionization_calibration_v1/audit: 17000/17000 clean jobs, no matched warning jobs, Heed batch wall 100.3411834659928 s. 500 TRAIN_NORMAL, 250 TEST_NORMAL,250 TEST_INCLINED per beta-gamma node. All rates below clusters/mm (rounded terminal output; use raw job_quality and status files for fitting).
| beta-gamma | Train normal | Test normal | Test inclined |
|---:|---:|---:|---:|
| 0.5 | 9.821333 | 9.636 | 9.806487 |
| 0.65 | 6.898333 | 6.986 | 6.917041 |
| 0.85 | 5.147333 | 5.079333 | 5.03026 |
| 1 | 4.333333 | 4.294667 | 4.385553 |
| 1.5 | 3.309333 | 3.242667 | 3.359794 |
| 2 | 2.959333 | 3.116 | 2.978742 |
| 3 | 2.797333 | 2.816667 | 2.762429 |
| 4.5 | 2.748 | 2.822 | 2.79553 |
| 6 | 2.853 | 2.901333 | 2.902532 |
| 9 | 3.006333 | 2.985333 | 3.012999 |
| 12 | 3.099333 | 3.070667 | 3.056107 |
| 18 | 3.180333 | 3.239333 | 3.231237 |
| 25 | 3.369333 | 3.451333 | 3.322843 |
| 50 | 3.595 | 3.560667 | 3.647314 |
| 100 | 3.728 | 3.74 | 3.762014 |
| 160 | 3.776333 | 3.756 | 3.771637 |
| 250 | 3.783333 | 3.822667 | 3.828217 |
Old first-bin rate 2.920568/mm underestimates training node rates by 70.263%,57.663%,43.261%,32.602%,11.748% at bg=.5,.65,.85,1,1.5; at bg3,4.5 overestimates by4.405%,6.280%. Minimum around3–4.5, relativistic rise to ~3.8/mm. Qualitatively consistent with ionization velocity dependence; cluster density is not Bethe-Bloch stopping power. Equal-node RMS relative train/test rate differences (train/test-1) 1.8821% normal and1.2780% inclined, max5.0278% and2.3274%, calculated from printed rounded numbers; no off-grid validation yet. Cluster-count Fano near1, range .870426–1.323174; no claim of exact Poisson process. Mean multiplicity varies across cohorts due to rare tails; retain old pooled distribution initially. No old model changes.

muon_rate_candidate.py (4826466) separately versioned rate-only candidate; train only on 8500 TRAIN_NORMAL jobs, lambda=Nclusters/total path per node, piecewise linear lambda vs log(bg), domain [.5,250] inclusive, explicit refusal outside (use true Heed only within independently validated domain, otherwise unknown). Subclass existing IonizationModel and override lam_for only; frozen sizes/templates/timing/retention unchanged, no edit to production chain or LUT. Verify calibration hashes, raw status and audit identities, 8500 on-grid held-out normal/inclined test jobs, compare analytical expected cluster/electron counts, old rate, and existing 34-crossing native panel (diagnostic already inspected, not fresh holdout). Prepare 8000 fresh off-grid jobs (16 geometric midpoints x250 normal +250 inclined), no training on tests; unique seed namespace checked against earlier jobs; existing traced runner accepts prepared manifest and audits results. Candidate model hash bound to off-grid plan. No freeze until interpolation, fresh native transfer and source-tail checks; source domain of slow/stopping particles remains limited. New code source-reviewed, WSL not executed.

Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_rate_candidate.py" build --tag v1
"$V" "$P/muon_rate_candidate.py" prepare-offgrid --tag v1
"$V" "$P/muon_ionization_calibration_scan.py" run --heed-bin "$MB/mwpc_heed_native_reference_trace_v1" --tag offgrid_v1
"$V" "$P/muon_rate_candidate.py" report-offgrid --tag v1
```
Outputs $R/muon_rate_candidate_v1/{model.json,summary.json,on_grid_test.csv,native_diagnostic.csv,offgrid_test.csv,offgrid_summary.json}, $R/muon_ionization_calibration_offgrid_v1. All are new directories, never overwrite prior outputs. Main handover: CURRENT_HANDOVER.md in k2a-v2. 


## Off-grid muon rate validation — actual WSL COMPLETE, 2026-12-04

$R/muon_ionization_calibration_offgrid_v1: 8000/8000 clean, zero matched warning jobs, 47.9115596160118 s Heed wall; 16 geometric midpoints, 250 independent normal and 250 inclined per midpoint. Candidate model already built (off-grid plan bound to model.json hash); original on-grid/native diagnostic summary not yet supplied in chat. $R/muon_rate_candidate_v1/offgrid_summary.json: TEST_NORMAL max abs rate delta .04287178319289464, RMS .017771317871315875 (old .23362586122919016), mean signed .011352751993504002, max abs expected electron delta .1544897082007115; TEST_INCLINED max abs rate delta .0347175850948207, RMS .0161930794795725 (old .23163421328289205), mean signed .005458071098914899, max abs electron delta .09990715147503204. Equal-node rate RMS improves by 13.15x normal and 14.30x inclined. Residuals contain reference and calibration sampling uncertainty; not pure interpolation error. Total 25000 clean synthetic Heed jobs across both campaigns. Rate interpolation supported on tested synthetic geometry and momentum grid; complete primary source not frozen. Multiplicity tails, displacement/retention, native transfer still open. No production integration, no LUT2/K2A changes.
Next: muon_rate_native_holdout.py (782df7a,8c533c0), source-reviewed, not executed. Fresh native track panel from same 147-collision bank (not a new independent collision sample), excludes every (event,track_id) in prior 212-crossing microscopic panel, no selection by existing signal or K2A status. Requires geometry/chord and Heed entry guards, bg in [.5,250]. Eight bg bins [.5,1,2,6,12,25,50,100,250], target16 distinct tracks/bin, preferentially 2 short L<5.9mm,2 long L>12mm,12 ordinary length; fill available quotas, balance sign/station round robin, actual counts from plan. 30 independent Heed replicates/chord, up to3840 jobs. Candidate model hash and source hashes checked, use existing traced scan runner with unique cohort per native chord; audit strict all clean, if warnings inspect and quarantine before interpreting. Report analytic expected cluster and generated electron counts, before retention, old vs candidate vs Heed, by momentum, length and sign, event-group bootstrap (selected panel not population weighted), reference SEM. No refit. Test criteria (<5% max off-grid rate difference) is a proposed engineering gate not experimental validation. Inspect prior build summary for existing 34-crossing diagnostic separately. 
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
cat "$R/muon_rate_candidate_v1/summary.json"
"$V" "$P/muon_rate_native_holdout.py" prepare --tag v1
"$V" "$P/muon_ionization_calibration_scan.py" run --heed-bin "$MB/mwpc_heed_native_reference_trace_v1" --tag native_v1
"$V" "$P/muon_rate_native_holdout.py" report --tag v1
```
Output $R/muon_ionization_calibration_native_v1/{plan.json,panel.csv,heed,audit,candidate_audit/summary.json,candidate_audit/per_crossing.csv}. No Geant4 or avalanche reruns. Subsequent assess multiplicity with existing 25000 Heed raw data using independent training and test cohorts, compare rate-only vs conditioned multiplicity only if justified, and propagate updated source through frozen avalanche LUT2/K2A. 


## Native muon rate validation — actual WSL COMPLETE, 2026-12-04

Candidate build summary supplied: on-grid RMS rate residual normal1.882087%, inclined1.277956%; previous 34-chord diagnostic new cluster/electron expectation +.142445%/+.279157% vs old -8.598674/-8.473895%; ordinary32 +.089602%/+2.255158% vs old -6.257009/-4.228770%. Earlier panel diagnostic, not new holdout.
New native $R/muon_ionization_calibration_native_v1:128 distinct tracks,90 native events,16 per each of eight bg bins;107 ordinary,15 short,6 long, path1.2161478–22.8230459mm. Eligible35562, prior panel tracks excluded196 crossings, outside rate domain67, geometry/entry rejected3. 3840/3840 clean Heed jobs,0 matched warnings,23.166606s. Candidate model SHA256 ff72bc335d56bd73557fed1400250ae81694a9706179cb6bd92ff8688f40fbbf, panel e035e515944732da7563c10382b651c63bb1327e5293ed93dc4173c45fa8f171, jobs 95bdbfc5244a1972155d4e3497784fdf249d6551506500604003518f2d3da541, index 5bb89293098ba01c3cb6bc180db1e553f0ad0c5943b863ac584d1e192748c725. Frozen ionization SHA 1b33fe5ccc07d3f0779daa199d10d0a9113089fcef4ff923836ac0d0c706eaeb. Preserve plan, panel, raw Heed, audit and candidate_audit.
All128 cluster mean Heed22.9580729167 old20.0918526547 new23.1463828056; old -12.484586%, new +.820234%, event bootstrap95 [.047143,1.571784]%; reported electron mean Heed60.1729166667 old50.3749330569 new58.0333483618; old -16.283046%, new -3.555700%, interval[-6.799724,-.287839]%. Reference SEM .07777 clusters,1.01489 electrons per crossing. Intervals conditional on calibrated rate, no training uncertainty or population weights. Expected generated, not retained, electrons.
| bg interval | Old cluster bias % | New cluster bias % | New electron bias % |
|---|---:|---:|---:|
| .5–1 | -47.9561 | +2.5791 | -5.7647 |
| 1–2 | -14.4344 | +.9069 | -6.1236 |
| 2–6 | +1.4185 | -2.0799 | -3.6706 |
| 6–12 | -1.8054 | -.3421 | -1.3111 |
| 12–25 | -.7547 | +.4539 | -1.1629 |
| 25–50 | -.8437 | +.4573 | -8.7414 |
| 50–100 | -.4829 | +2.1226 | +7.9802 |
| 100–250 | +.3279 | +.7696 | -4.2354 |
Length short15/ordinary107/long6 new cluster -1.8716/+ .7263/+2.4066%, new electron -3.1927/-3.6366/-3.2100%; old cluster -11.894/-9.131/-32.760%. PDG-13 (mu+)78 new cluster +1.0971%, electron -4.9116%; PDG13(mu-)50 +.3673%/-1.2352%, unequal kinematic samples not evidence of charge-sign effect. All8 momentum-bin aggregate cluster bias <2.6%, not per-track maximum. Rate candidate supported by native chord reference, no claim of exact zero bias or experimental calibration; no new collision bank. Accept rate interpolation for subsequent development, retain candidate status until complete source test. No changes to frozen LUT2, ionization.npz, K2A.
Next: muon_multiplicity_audit.py (c3d6efb), committed not WSL executed. Compare identical calibrated rate with 3 mark distributions: historical global pool, new global pool from TRAIN_NORMAL, new momentum-conditioned convex mixture of neighboring TRAIN_NORMAL PMFs (log-bg interpolation). Fit on 8500 training tracks only, analyze 8500 on-grid +8000 off-grid +3840 native test jobs separately. Raw cluster/job census and hashes, analytical generated-electron mean and within-fixed-chord compound-Poisson variance, mark first/second moments, tails >=10/20/50/100 and electron share, aggregate and by bg bin. No new simulation, no sampling code or changes to spatial templates, t0, retention; mark fit uncertainty and rare tail sampling remain; tests used for candidate comparison no longer untouched. New output $R/muon_multiplicity_audit_v1/{summary.json,per_group.csv}. Decide whether conditioning is justified, then assess spatial/retention and fresh independent native source-response validation. Next commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_multiplicity_audit.py" --tag v1
```


## Muon multiplicity comparison — actual WSL COMPLETE, 2026-12-04

$R/muon_multiplicity_audit_v1/summary.json and per_group.csv generated successfully. All three models use identical rate candidate MUON_RATE_LOG_LINEAR_V1. Only 8500 TRAIN_NORMAL tracks contribute to new multiplicity distributions. Tests:8500 on-grid,8000 off-grid,3840 native. Measured analytical expectation discrepancies (model/reference-1):
| Dataset | Model | Electron mean % | Within-group variance % | Mark mean % | Mark second moment % |
|---|---|---:|---:|---:|---:|
| Native | Historical pool | -3.555700 | +9.186230 | -4.340333 | +5.520416 |
| Native | New global pool | +.580603 | +9.843012 | -.237681 | +6.155148 |
| Native | New momentum mixture | -.884644 | +2.612700 | -1.691007 | -.832414 |
| Off-grid | Historical pool | -1.388257 | +.342776 | -2.383066 | +3.601100 |
| Off-grid | New global pool | +2.841003 | +.946364 | +1.803529 | +4.224286 |
| Off-grid | New momentum mixture | +2.313503 | -3.348556 | +1.281350 | -.210097 |
| On-grid | Historical pool | -1.472477 | +14.758155 | -1.260636 | +16.907646 |
| On-grid | New global pool | +2.753171 | +15.448454 | +2.974098 | +17.610875 |
| On-grid | New momentum mixture | +2.753171 | +15.448454 | +2.974098 | +17.610875 |
Reference mean SEM native1.0148917925,off-grid.8564176802,on-grid.7942404735 electrons. On-grid aggregate equality of new models is algebraic: equal training exposure per node and equal test exposure per node within cohorts, so predicted cluster weights proportional to training cluster counts. Does not imply identical per-node PMFs. Native conditioned mixture promising (mean <1%, variance ~2.6%, mark second moment <1%); historical pool better in some aggregate synthetic metrics, no universal dominance or demonstrated statistically significant superiority. Provisional preference for momentum mixture, not frozen. Need momentum-bin diagnostics and rare-tail uncertainty, spatial and timing transfer. Inspected test sets not untouched holdouts for subsequent selection. No production/LUT changes.
New muon_spatial_template_audit.py (14e6742), committed not run. Reads validated multiplicity per_group and summary, computes equal-bin RMS mean/variance errors and per-group residual diagnostics. On existing 3840 clean native Heed draws, conditions on actual counted cluster centers and original sizes, one deterministic historical complete-template draw per cluster, unchanged offset fallback and gas-only retention; same offsets with extra wire cut as diagnostic. Compare retained electrons, wire-interior starts, zero-kept and multiwire cluster fractions, offset lengths and axis RMS, absolute local du/v distributions, primary t0 quantiles, descriptive electron-level KS, size/length/bg strata. Actual Heed centers/positions in mm, reconstruct u=3*k0+du0, all counts/inputs verified. This isolates spatial-template error from Poisson rate and mark generation, does not test full joint source or direction-dependent rotation, and does not recover unobserved discarded electron positions. No new simulations/fits. Output $R/muon_spatial_template_audit_v1/{summary.json,per_cluster.csv}. Next decide if new spatial templates/timing are warranted; build opt-in full source and validate fresh native tracks/signal response. 
Run:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_spatial_template_audit.py" --tag v1
```


## Conditional spatial-template audit — actual WSL COMPLETE, 2026-12-04

$R/muon_spatial_template_audit_v1/summary.json, per_cluster.csv. Same 3840 native Heed realizations, 88159 counted clusters, 231064 generated conduction electrons. Reference kept231051 (99.994374%), old historical complete-template draws kept229752 (99.432192%), inside-wire9; with extra explicit wire cut229743 (99.428297%), zero inside-wire. Reference zero-kept clusters9, historical0, cut8. Nearest-start-wire multiwire fraction given >=2 retained electrons .00265412/.00277459/.00277459; not collected-wire avalanche sharing. Historical fallback subset290, resampled larger than max1, none0. One draw per actual cluster, actual original mark and center; no rate/multiplicity sampling. 
Reference vs historical retained-electron offset length mean .213677309/.194215192 mm; p50 .002015414/.001938698; p90 .302427723/.304093982; p99 4.834347946/3.624434842 (~-25.0%); max9.990896/7.104502. Signed mean offsets ref [-.01135859,.00701681,.03481641] mm, historical [-.08076481,-.02460523,.00904300]; axis RMS ref [.57341557,.39920149,.47792982] vs historical [.53989468,.23037631,.44063923] mm. v RMS deficit42.3%. KS offsets .010889, absdu .007936, absv .005466 (descriptive not p-values, electron correlations). Ref primary time mean .02182223ns, median .01500341, p90 .04935014, p99 .11804326, max .21605550; empirical all zero; zero t0 plausible for coarse10ns/100ns signal windows, not a bound on event response or precise timing. Extra wire cut removes9 starts, enforce in future candidate. Retention loss ~.566 percentage points vs ref after cut; not detector efficiency. Complete templates and chamber boundaries can bias tails, and historical lab-frame anisotropy not rotated. No causal attribution yet.
Momentum-resolved multiplicity equal-bin RMS mean (historical/new global/mixture): native .05537460/.05098299/.04679336; offgrid .04089264/.06293532/.03324135; ongrid .03592735/.06185932/.04469643. Equal-bin RMS within-group variance residual: native .43609492/.44192787/.47410822; offgrid .48614727/.49154813/.45833355; ongrid .63025640/.63786848/.74775752. Native group median abs variance residual1.43208/1.44671/1.23584; only30 repeats/chord, heavy tails, not proof of model error at that magnitude. Pooled variance agreement can hide bin cancellations; momentum mixture provisional, no universal superiority. Audit loop wall10.3434s.
Next: muon_directional_template_audit.py (e5c3e46), separate script, not WSL executed. Fresh complete-cluster offsets from 8500 TRAIN_NORMAL tracks only, pooled by original size, same exact-size/larger-subset/max-resampling policy as old. Compare old baseline (requires exact census replay), old+wire cut, new unrotated, new rotated; identical fresh template draws in both new arms. Proper minimal rotation maps training direction (0,-1,0) to native chord direction; checks orthogonality/determinant. Gas and wire cut applied after placement; same true cluster center/size; t0 remains zero for all template arms. No new simulations, no fit to native data. Geometry breaks rotational symmetry, boundary-selected complete offsets cannot recover discarded electrons, new library not guaranteed better; assess tails and marginal start positions jointly. New output $R/muon_directional_template_audit_v1/{summary.json,per_cluster.csv}. Then select spatial candidate, integrate rate+marks+offsets into separately versioned joint source, fresh independent native response test. No frozen components modified.
Run:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_directional_template_audit.py" --tag v1
```


## Directional template comparison — actual WSL COMPLETE, 2026-12-04

$R/muon_directional_template_audit_v1: training-only 8500 normal chords,205216 clusters and complete templates,536591 electrons, max size1036, all nonzero training templates complete. Old baseline census replay passed. Same native88159 clusters,231064 generated. Fresh template subset45, oversized resample1, none0 (old290/1/0). Fresh unrotated retained229644 (99.38545%), rotated228809 (99.02408%), vs reference231051 (99.99437%) and historical+wire cut229743 (99.42830%). All cut arms zero inside-wire. Zero-kept clusters fresh8/10 vs ref9/old cut8. Multiwire nearest-start fraction conditional >=2 kept: ref .00265412,old cut .00277459,new unrotated .00223187,rotated .00199071. Offset p50 ref .002015414, old cut .001938766,new .001986926/.001958177 mm; p90 .3024277/.304094/.2441922/.2277860; p99 4.834348/3.624435/3.892091/3.893915. Axis RMS ref [.573416,.399201,.477930],old cut [.539905,.230381,.440648],new unrotated [.374438,.238807,.526245],rotated [.449519,.234664,.583408] mm. New rotated signed means [.001899,.015810,-.031121] mm closer to ref [-.011359,.007017,.034816] in u,v vs old; not uniform improvement in all axes. KS offset old cut .010889,new unrotated .013100,rotated .015664; absdu .007960/.005676/.004916, absv .005496/.004820/.004060. Loop18.68549s. Rotation does not resolve v-spread deficit; worsens retention, bulk offset and multiwire fractions. Boundary-conditioned Heed templates and finite rare-tail sampling prevent interpreting rotation as exact physical symmetry. No causal isolation of anisotropy. 
Decision: provisional MUON_JOINT_V1 uses validated log-bg rate, neighboring-node mark mixture from 8500 TRAIN_NORMAL tracks, historical size-matched displacement templates (no rotation), explicit gas and wire cuts, zero primary t0 for coarse windows. Historical spatial choice preserves better bulk displacement, retention and nearest-wire sharing on inspected test, although p99 underestimated25% and v RMS42%. Not an independently validated spatial model or calibrated resolution. Multiplicity momentum mixture provisional based on prior mean errors and pooled variance, no universal superiority. Full source integration now preferred over further isolated tuning. 
New files committed, not WSL executed: muon_joint_source.py e624c4f builds separate $R/muon_joint_source_v1/{rate.json,marks.npz,manifest.json}, immutable input hashes, smoke count/geometry, no modifications to frozen ionization.npz/LUT2; refuses bg outside [.5,250]. muon_joint_holdout.py 5c56976 selects up to128 distinct fresh tracks from existing native bank, excludes BOTH earlier microscopic and native-rate panels, independent seed namespace and checks, 30 Heed reps per chord, same stratified bg/length/sign/station design; binds joint manifest hash to plan. muon_joint_response_holdout.py 970d038 compares original empirical, joint and true Heed sources with identical frozen LUT2/central33 endpoint. Two independent avalanche draws per primary realization, up to23040 rows; no new Geant4 or microscopic avalanche. Preserves genuine zero and blocked unknown; complete triple indices per observable, report excluded pairs, counts, birth charge, U/V/UV ion Q100, event-group bootstrap, by bg and ordinary lengths; no independent microscopic avalanche or strip-level spatial resolution pass. Original empirical source retains historical behavior including wire starts if any (counted, failures not concealed). Candidate not frozen, need fresh holdout results before production decision; signal means not sufficient for absolute efficiency or position resolution. 
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_joint_source.py"
"$V" "$P/muon_joint_holdout.py" prepare --tag v1
"$V" "$P/muon_ionization_calibration_scan.py" run --heed-bin "$MB/mwpc_heed_native_reference_trace_v1" --tag joint_v1
"$V" "$P/muon_joint_response_holdout.py" --central-bin "$OPT/k2a_batch_central33_100ns" --tag v1
```
Output $R/muon_ionization_calibration_joint_v1/{plan.json,panel.csv,heed,audit,response_audit/summary.json,response_audit/ledger.csv}. Strict clean reference gate; stop if warnings, inspect diagnostics; do not overwrite partial outputs. 


## Joint muon source native response holdout — actual WSL COMPLETE, 2026-12-05

$R/muon_joint_source_v1 manifest SHA256 2728eb45c911c886ac1d824e7236c7d1ccbbfb48390f742922b01d094922981d. $R/muon_ionization_calibration_joint_v1: 128 previously unused distinct tracks, 84 events from existing 147-collision bank, 16 tracks in each of eight bg bins, ordinary108/short14/long6. Eligible34828, prior panel track crossings excluded933, outside bg64, geometry/Heed entry3. Panel SHA256 2024f483d3558edbef1509cdb8ba48da2a1f4245bd2e5438ed5c5a6e303c2351; jobs 553197b7d98adbc807c9e4aed307b3a5c4275998473e49c92bfc170b4248ad54; index ce53401c3063e9d84ff95ccf1fb03e0a2d0b4664ac400bf2b24dcc01caaeac6d. 3840/3840 clean Heed runs, no matched warnings, 27.789175557962153s. 23040 response rows (128x30x3 sources x2 avalanche draws). Prepare103.14769116800744s, endpoint batch3.8518708720221184s; combined107.0s, not per-source end-to-end speed comparison.
Statuses HEED/JOINT/ORIGINAL: K2A_COMPUTED 7558/7560/7574; K2A_BLOCKED_DOMAIN 60/60/60; NO_AVALANCHE_CLOUDS 4/8/6; NO_PRIMARY_ELECTRONS 58/52/40. Sum genuine zero responses 62/60/46. Inside-wire electron starts (summed once per source realization)0/0/12. No LUT failures. All 3840 triple source indices in primary/birth comparisons; Q100 complete triples3810 on127 crossings (99.21875%); one crossing entirely excluded from all three arms, exact refusal reason/identity pending ledger audit. All108 ordinary crossings included. Blocked is unknown, not zero; coverage not detector efficiency.
| Observable | Heed mean | Original mean | Joint mean | Original relative % | Joint relative % | Joint event bootstrap95 % |
|---|---:|---:|---:|---:|---:|---|
| clusters |24.87473958|20.66692708|25.11822917|-16.9160|+.9789|[-.0474,1.9777]|
| generated e |62.27864583|53.54166667|66.06015625|-14.0289|+6.0719|[.6767,10.9994]|
| retained e |62.27604167|52.59557292|65.38125|-15.5445|+4.9862|[-.1214,9.6154]|
| birth fC |359.2981075|303.1912934|375.8491350|-15.6157|+4.6065|[-.4898,9.4812]|
| U Q100 fC |35.19061105|31.29149027|36.46516318|-11.0800|+3.6219|[-1.4136,8.5333]|
| V Q100 fC |35.16359655|31.28937563|36.22202567|-11.0177|+3.0100|[-1.6909,7.6750]|
| UV Q100 fC |70.35420760|62.58086590|72.68718884|-11.0489|+3.3161|[-1.4602,8.2440]|
Ordinary108,74 events,3240 source triples; relative old/joint % clusters -9.0668/+.2440, generated -5.0298/+2.5209, retained -6.9182/+1.2944, birth -6.8546/+.9839, U -6.8550/+1.2475, V -6.8617/+.4532, UV -6.8584/+.8503. UV means68.69332858/63.98208439/69.27743126 fC (Heed/original/joint), joint interval[-4.2856,5.9405]%. All intervals conditional on trained models and selected strata; not formal equivalence or experimental accuracy. No new collision population, no independent microscopic avalanche/K2A test.
Predeclared engineering point-estimate targets: abs cluster <=3%, generated/retained/birth/UV <=5%, zero inside-wire. All ordinary targets met; full panel generated+6.0719% misses target, retained+4.9862% barely meets; other means meet. No blanket acceptance: CIs not entirely within tolerance, and variance/by-bg still to inspect. Provisional preference for MUON_JOINT_V1 for coarse muon-response development; not production freeze, no renormalization to sampled holdout. Retain historical models unchanged and true Heed alternative. Previous native analytical predicted electron bias -.8846% for mixture on different panel; cannot attribute current +6.07% to sampling without checking analytic expectation on THIS panel.
Next: muon_joint_closeout.py (a5ad8fc) committed, not WSL executed. Read-only existing ledger, summary, raw Heed quality, frozen manifest and model checks. Compare exact analytic generated count expectations to sampled old/joint and Heed on same panel; report all/ordinary/bg; conditional complete triple means replay, within-crossing variance for single-draw response (average variance over two avalanche replicate indices, not variance of average), pooled quantiles/zero fractions, bg/length strata, blocked identities and reasons. No simulations/refit, preserve all unknowns. Output $R/muon_ionization_calibration_joint_v1/closeout_audit/{summary.json,analytic_per_crossing.csv,blocked_rows.csv}. Inspect before provisional adoption decision. Next major direction hadron species-dependent Heed source calibration and separate microscopic avalanche/ion response validation, not repeated muon tuning unless material issue. Do not silently extrapolate bg outside [.5,250].
Run:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/muon_joint_closeout.py"
```


## Joint muon closeout — actual WSL COMPLETE, 2026-12-05

$R/muon_ionization_calibration_joint_v1/closeout_audit/{summary.json,analytic_per_crossing.csv,blocked_rows.csv}; JOINT_CLOSEOUT_DIAGNOSTIC_NOT_FROZEN, original means replayed. Same 128 crossings, 3840 source indices, 2 independent avalanche draws per source realization. Exact expected vs sampled cluster bias: original -17.286121/-16.916006%, joint +.966271/+ .978863%; expected vs sampled generated-electron bias original -17.169122/-14.028852%, joint +4.794428/+6.071921%. Joint sample vs its own expectation +1.219047% electrons, +.012471% clusters. Ordinary108 joint expected/sample clusters +.639285/+.243963%, electrons +2.553060/+2.520944%; original expected/sample electrons -9.839306/-5.029770%. Exact model expectation is conditional on the trained model; Heed reference mean and training uncertainty remain finite.
| bg interval | Joint expected cluster delta % | Joint expected generated e delta % | Joint sampled generated e delta % | Joint UV Q100 delta % |
|---|---:|---:|---:|---:|
| .5–1 | +2.1787 | +8.8246 | +10.6867 | +6.7755 |
| 1–2 | +2.0113 | +1.9128 | +4.5579 | +2.3329 |
| 2–6 | +.3562 | +7.2520 | +10.1770 | +9.4976 |
| 6–12 | +1.0215 | +15.1848 | +14.9098 | +11.5142 |
| 12–25 | -2.4458 | +.5742 | -4.0607 | -5.0319 |
| 25–50 | +1.3570 | +6.9741 | +1.9824 | +.0699 |
| 50–100 | -.1614 | -4.1108 | -4.9378 | -6.9155 |
| 100–250 | +.8905 | -.7513 | +9.2710 | +7.4635 |
16 tracks/bin, only15 in lowest UV bin due refusal. Within-crossing single-draw variance delta original/joint %: clusters -20.2704/-5.2663; generated e +12.9846/+22.6349; retained e -6.9833/+11.5907; birth -7.5840/+10.3173; U -6.2012/+11.1558; V -2.5084/+7.5621; UV -4.3203/+9.4219. Descriptive finite-sample variances, not proof of equivalence. Pooled UV quantiles P10/P50/P90/P95/P99 (fC) Heed20.568707/50.247986/129.746785/187.015424/396.535247, original19.496029/45.264201/107.766255/156.049131/418.055722, joint20.508209/51.331075/137.069321/195.886513/409.330829. Common 127 crossings/3810 source triples; pooled zero fraction Heed .00813648, original .00603675, joint .00787402, not detector efficiency. All five joint UV quantiles within 5.65% of observed reference. 
Blocked crossing crossing_00036742, event58 track1463 MS1 PDG-13, bg .5640292976863037, L33.82885072349844mm, p0=(-1.009506226,-2.999877930,0)mm, p1=(27.993865967,2.999877930,16.346206665)mm. 180 blocked rows,60 per source, all WIRE_NOT_IN_KERNEL and at least one D_U/D_V_OUTSIDE_TABLE; additionally T_AFTER_WINDOW Heed17/joint19/original9. Across-wire delta29.003372193mm, ~9.67 pitches. Shared domain issue, not specific to joint; preserve moments/blocked rows as long-chord regression. Do not assume particular remedy from status alone, no silent clipping or zero. 
Decision: close immediate muon mean-response development provisionally. Prefer MUON_JOINT_V1 as opt-in for coarse fixed-field response inside tested source domain, not full production freeze or blanket 5% validation. Ordinary point estimates met targets, all-panel sampled generated e +6.07% misses5% target, exact expectation +4.79% within point target but bin discrepancies up to15.18% electron expectation and11.51% UV, variance/tails/spatial limitations remain. No universal renormalization or fitting to holdout. Retain old model and valid true-Heed alternative; no frozen files or production code changed. Independent microscopic avalanche/direct ion response, strip sharing/reconstruction/electronics still separate. 
Next major phase: signed-hadron source domain reconnaissance, before fitting any species model. hadron_heed_domain_scan.py commit3468c4d, source-reviewed not WSL executed. Reuses traced reference binary, 8 signed PDGs pi+/pi-/K+/K-/p/pbar/d/alpha; 17 nominal bg nodes [.15,.25,.35,.5,.65,.85,1,1.5,2,3,4.5,6,12,25,50,100,250]; 12 draws each normal6mm and inclined sqrt(108)mm, 3264 requested jobs. Below existing 30MeV/c guard deliberately retained as refusal; no validated threshold claim. Separate species and geometry nodes, per-job warnings traced and complete node quarantined if any failed/warned job or unattributed diagnostic. Clean pilot statistics only, no fitting or interpolation. Nominal mass used to set p, actual installed SetParticle identity not established for all aliases; inspect local Garfield Track.cc and TrackHeed.cc, especially pbar/d/alpha, before interpreting as correct species physics. Warning-free is not validity: constant entrance momentum, straight chord, stopping/curvature/energy loss, finite gas volume and possible Geant4 secondary double counting remain open. Subsequent native kinematic coverage census and calibration training/holdout grid only in supported domain. Electron/positron separate architecture, no muon/hadron extrapolation. 
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
grep -n -A 160 'Track::SetParticle' "$HOME/na6p/src/garfieldpp/Source/Track.cc"
"$V" "$P/hadron_heed_domain_scan.py" prepare --tag v1 \
&& "$V" "$P/hadron_heed_domain_scan.py" run \
  --heed-bin "$MB/mwpc_heed_native_reference_trace_v1" --tag v1
```
Output $R/hadron_heed_domain_scan_v1/{jobs.csv,index.csv,plan.json,heed,audit/summary.json,audit/momentum_scan.csv,audit/job_quality.csv,audit/diagnostics.csv}. No overwrite, no new Geant4 or avalanche calculations, no production source or kernel modification.


## Signed-hadron domain reconnaissance — actual WSL COMPLETE, 2026-12-05

$R/hadron_heed_domain_scan_v1/audit; 3264 requested jobs, 2688 clean, 528 cross-section-warning jobs, 48 failed (pi+ and pi- at bg=.15, both geometries, 12 each; nominal p=.0209356GeV/c below existing .03GeV/c guard). Wall21.245435479970183s. Each of eight signed PDGs, 17 bg nodes, 2 geometries, 12 independent draws. All eight species both geometries clean at every sampled node bg=.5–250 (224/272 species/bg/geometry nodes). At bg=.15,.25,.35 all nodes quarantined: 44 geometry nodes with warning jobs and four pion geometry nodes with failure. This is a discrete pilot domain result, NOT proof of a universal physical threshold or validity between nodes. Actual installed Track::SetParticle identity/alias and linked binary verification still pending (user did not supply requested Track.cc output). For normal incidence bg=.5, nominal singly charged species have rates ~8.667–10.708/mm, alpha39.2778/mm; at bg3 rates ~2.472–2.986/mm, alpha10.9028/mm. Qualitative approximate charge-squared behavior at matched velocity is encouraging, not proof of species equivalence or correct mass/charge identity. Only 12 realizations/node/geometry; no pooling signs/species, no fitted rates/marks or production integration. Next native kinematic/energy-loss census, explicit species identity verification and clean-domain calibration. No silent low-bg extrapolation. Full raw scan/status/diagnostic files preserved.

## PI presentation coordination — 2026-12-05

User asks whether to consult Claude and whether a larger PI sample was prepared. Decision recommended: independent Claude review and complete current PI-facing analysis now; hadron calibration need not delay it. Repository evidence: ../primary-lut/GEANT4_2M_DATASET_INDEX.md documents completed frozen 6M-parent native bank (2M each J/psi, phi, omega), 120 chunks/CSV exports, historical structural/hash PASS; reported 176GB native +34GB exports. Large independent Geant4 Edep statistics available, not 6M microscopic avalanches. Original microscopic archive is a different selection (1000 crossing sample, 977 nonsealed); earlier PI plots used 929 old-K2A accepted. Claude's ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md contains committed, stub-tested pipeline for central33 v2 full 0–7us/10ns waveforms on same 977 archived microscopic moments, no Heed/LUT2 rerun. Real WSL result still not supplied in chat or doc; inspect existing $R/pi_c33_pilot_v1 and $R/pi_c33_977_v1 before running, do not overwrite. The 93,158 native mixed crossings are for runtime/coverage, not full-waveform physical PI statistics. Existing 10k fast muon study used LUT-based chain, not 10k independently microscopic muons. No new expensive Geant4 required. 
Claude review request: confirm pilot/full/root/pack execution and actual acceptance; five PI topics (Geant4 Edep/primary electrons/gain, induced current, integrated charge, provisional amplified waveform, 30–40% ion-charge fraction and time/denominator). Update matched archived sample and old/common vs newly accepted plots; optional separate large Edep distribution with explicit selection and normalization; no use mixed benchmark as physical waveform population. Include new muon source holdout as separate validation, not recompute archived microscopic plots with empirical source; mark +.85% ordinary/+3.32% common all UV Q100 mean bias, variance +9.42%, conditional intervals, remaining spatial/tails/domain limits. Independent review of architecture and missing physical validations, no edits to frozen models. 


## Hadron native-coverage census — prepared, not WSL executed, 2026-12-05

User confirmed Claude is handling PI-facing analysis and independent review. Continue hadron development in parallel; do not duplicate or modify Claude's waveform pipeline. Next step before fitting is read-only hadron_native_coverage.py (a8f64c7,468db96). Requires completed 93158-crossing native bank and response ledger with matching identity/status census, completed 3264-job hadron pilot and 17000-job muon calibration; verifies native SHA and pilot/muon raw run hashes. Select all 11149 native crossings with requested hadron/ion PDGs, including previous failures; preserve actual signed PDG, station and event/track/hit identities. Antiproton absent in bank according to prior census, verify. Compute nominal-PDG-mass beta-gamma at entrance/exit, kinetic energies using cancellation-safe formula, fractional kinetic loss, local edep/entrance kinetic energy (not equivalent), chord/path, true momentum turn and entrance-momentum/chord angles. Reproduce existing geometry and traced-Heed guards. Classify entrance bg below .5 / within [.5,250] / above250; the middle band is only bracketed by clean discrete pilot nodes, NOT a proven continuous validity domain. Report species counts and range+guard fractions, distinct tracks and fully covered tracks, previous response status; sensitivity counts for kinetic loss >1/5/10/20%, angle >1/5/10deg, zero exit momentum, exit bg below.5. These are diagnostics, not new cuts. 
Also pool actual pilot cluster counts and path exposure over normal/inclined at shared clean nodes, compare with independent TRAIN_NORMAL muon rate: ratio lambda_a/(z^2 lambda_mu) and approximate propagated independent-track SEM (nominal charge, alpha z=2; no physical identity verification yet). Descriptive mean/RMS/max residual per signed species; no fit, no assumption of equality, no use of pilot as final training/holdout. Need actual installed Track::SetParticle and TrackHeed::SetParticle definitions and linked-library provenance, especially pbar,d,alpha. No new simulation or frozen model change. Output $R/hadron_native_coverage_v1/{crossings.csv,momentum_census.csv,pilot_rate_scaling.csv,summary.json}. Next choose targeted species/momentum calibration and independent tests; compare charge-squared baseline against species-specific fits with adequate statistics, keep multiplicity/offset/energy-loss validity separate. Low-bg warned region and electron/positron remain open.
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
grep -n -A 160 'Track::SetParticle' "$HOME/na6p/src/garfieldpp/Source/Track.cc"
grep -n -A 65 'TrackHeed::SetParticle' "$HOME/na6p/src/garfieldpp/Source/TrackHeed.cc"
ldd "$MB/mwpc_heed_native_reference_trace_v1" | grep -i garfield
"$V" "$P/hadron_native_coverage.py" --tag v1
```

### Local Garfield particle-source inspection and shell recovery — 2026-12-05

User supplied local Source/Track.cc: case-insensitive pi±, K±, p, pbar, d, alpha aliases all present; charges ±1 except alpha +2; m_mass pion139.57018e6, kaon493.677e6, p/pbar ProtonMass, d1875.612793e6, alpha3.727379240e9 (eV units). SetMomentum sets beta via p/m_mass. Local TrackHeed.cc Initialise constructs EnTransfCS(1.e-6*m_mass, GetGamma()-1., m_isElectron, m_matter.get(), m_q), prints warning if !m_ok. Source-level alias check supported; actual executable/library linkage and internal Heed implementation still not independently verified. ldd failed on /mwpc_heed_native_reference_trace_v1, Python shell command expanded to empty: shell variables MB and V unset. Native census did not execute. Restore environment from CURRENT_HANDOVER.md (also set GARFIELD_INSTALL, HEED_DATABASE, LD_LIBRARY_PATH), rerun ldd and hadron_native_coverage.py --tag v1. No packages needed, no data/model changes.


## Native hadron coverage and pilot scaling — actual WSL COMPLETE, 2026-12-05

ldd confirms libGarfield.so.0.3, libGarfieldRandom.so, libHeed.so, libMagboltz.so.11, libneBEM.so, libDegrade.so.3 all resolved under $HOME/na6p/install/garfieldpp/lib. Combined with local Track.cc alias/charge inspection, supports requested species interpretation; no independent build source-to-binary identity proof. $R/hadron_native_coverage_v1/{summary.json,crossings.csv,momentum_census.csv,pilot_rate_scaling.csv} completed. 11149 crossings,3493 tracks,147 events, all existing geometry and Heed guards READY. 10145 (90.994708%) entrance bg in [.5,250],1004 below,0 above;3038/3493 tracks all crossings in range. Discrete clean-node envelope, not certified continuous domain or efficiency.
| PDG | Crossings | Tracks | Below .5 | In range |
|---:|---:|---:|---:|---:|
| -321 |87|23|0|87|
| -211 |2217|698|12|2205|
| 211 |2457|774|11|2446|
| 321 |592|173|8|584|
| 2212 |5752|1808|953|4799|
| 1000010020 |43|16|19|24|
| 1000020040 |1|1|1|0|
Antiproton absent in native bank; 953/1004 low-bg protons (94.92%). Previous mixed responses11134 computed,10 blocked,4 no primary,1 no avalanche; no job-attributed warnings in old ledger, not evidence of correct low-bg physics. All10145 in-range endpoints known: zero kinetic loss >1%, 16 tiny negative changes (full sample min -7.12e-8), 3 momentum turns >1deg,0 >5deg,1 entrance-chord angle >1deg,0 >5deg,0 exits below bg.5 or p_out=0. Supports constant entrance momentum straight chord in this subset, not all trajectories or internal scattering/energy transfers. Full native sample bg min .02514186,median1.80452693,p90 10.2934134,p99 36.4547354,max83.3924205; path min .05405776,median6.37546505,p99 15.2339692,max70.3681342mm; max kinetic loss fraction1 (stopping), max turn6.394deg; edep median1370.7157eV,p99 19258.88195,max1089147.29208eV. Preserve low-bg problem for separate later study; no extrapolation.
Pilot scaling lambda_a/(z^2 lambda_mu), pooled normal/inclined exposure at 14 shared clean nodes, fixed muon TRAIN_NORMAL rates:
| PDG | Mean ratio | RMS residual | Max abs residual |
|---:|---:|---:|---:|
|-2212|.985138|.044176|.127386|
|-321|.985317|.038095|.087170|
|-211|1.013529|.023790|.050244|
|211|.992765|.031242|.073171|
|321|1.001750|.034433|.071126|
|2212|1.005524|.034893|.058419|
|1000010020|1.006704|.032842|.074826|
|1000020040|.998936|.017388|.034589|
Descriptive pilot statistics, 12 tracks/geometry/node; mean ratios within1.49%, RMS1.74–4.42%, not uniform agreement or formal equivalence. Hypothesis common charge-scaled rate, species marks potentially different. Do not fit to pilot.
Next prepared hadron_heed_calibration.py (3f8b1a9), separate $R/hadron_heed_calibration_v1; 8 signed PDGs,14 clean pilot nodes [.5,.65,.85,1,1.5,2,3,4.5,6,12,25,50,100,250],13 geometric midpoints. 250 TRAIN_NORMAL per node,150 TEST_INCLINED per node,150 TEST_OFFGRID_NORMAL per midpoint; total60400 (28000 training,32400 tests). Random interleaving, new seeds avoiding previous reference/pilot/muon seed collisions, same traced executable SHA as pilot, explicit complete-node quarantine, raw census/hash checks. Compare fixed z^2 muon rate vs species-specific log-bg interpolated rate from training only; independently combine each with muon vs species mark first/second moments (neighboring-node empirical PMF mixture). Four configurations, rate/electron/variance/mark moment residuals by signed species and test cohort; reference SEM and raw tails retained. No spatial/avalanche/signal tests or sampler yet. Entire species-specific interpolation refused if any training node quarantined; clean test nodes only, no extrapolation. Test data used for candidate comparison, fresh native holdout later. Equal-node RMS descriptive, no formal equivalence or training CI. All 8 species retained for generality though rare/absent in native sample; low-bg calibration explicitly excluded. No production or frozen model change. Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/hadron_heed_calibration.py" prepare --tag v1 \
&& "$V" "$P/hadron_heed_calibration.py" run --heed-bin "$MB/mwpc_heed_native_reference_trace_v1" --tag v1 \
&& "$V" "$P/hadron_heed_calibration.py" compare --tag v1
```
Outputs plan/jobs/index, heed/{primaries,status,clusters,log,run.json}, audit/{summary.json,momentum_scan.csv,job_quality.csv,diagnostics.csv}, comparison/{summary.json,per_node.csv,scores.csv}. Code committed/source-reviewed, not WSL executed. If report fails preserve raw output; report mode can re-audit only if audit dir absent. Compare mode separate. Large raw tables retained for later multiplicity/spatial audit. Claude continues independent PI work.

### Hadron calibration launch blocked — actual WSL 2026-12-05

$R/hadron_heed_calibration_v1: preparation completed 60400 jobs. Existing binary SHA gate passed (run reached subprocess invocation). Trace executable returned exit127, no successful run/audit/compare confirmed. Actual diagnostic redirected to heed/heed.log, not yet supplied; missing runtime library plausible, not established. Inspect tail -n 30 "$R/hadron_heed_calibration_v1/heed/heed.log", ldd "$MB/mwpc_heed_native_reference_trace_v1" | grep "not found", and ls -lh of heed dir. Preserve prepared jobs/index/plan and failed output; do not reprepare or overwrite. Once actual loader issue resolved, archive failed heed directory to a unique sibling path before retrying run then compare on original prepared jobs. No new physics results or frozen model changes.

### Exit127 cause identified — actual WSL 2026-12-05

User inspected heed/heed.log: executable loader error "libTree.so: cannot open shared object file: No such file or directory". Failed heed directory contains only 204-byte heed.log, no primary/status/cluster data. This establishes ROOT runtime library lookup failure at launch, not Heed physics failure. Restore ROOT environment with source "$HOME/na6p/install/root/bin/thisroot.sh", retain GARFIELD_INSTALL/lib in LD_LIBRARY_PATH; verify root-config --version and ldd resolution of libTree/no missing libraries. Archive failed heed directory with unique timestamp, then rerun only run and compare on unchanged 60400-job plan. Recovery not yet executed; ldd grep in user output had no printed missing entries, which does not contradict the actual earlier loader error (current environment may differ). No recompilation/model changes.


## Hadron high-statistics calibration — actual WSL COMPLETE, 2026-12-05

ROOT loader issue resolved; previous failed log preserved by retry protocol. $R/hadron_heed_calibration_v1 completed 60400/60400 clean Heed tracks, zero warning jobs, 449.0115078850067s; all 328 species/cohort/momentum nodes clean, no incomplete training grids. 28000 normal training and 32400 independent tests (16800 inclined on-grid,15600 normal off-grid); comparison/summary.json produced. From user terminal table, node-weighted RMS across all 216 independent test nodes (14 inclined+13 offgrid per signed species), calculated from printed six-decimal group RMSs:

| Rate | Marks | Rate RMS | Electron mean RMS | Electron variance RMS | Max absolute rate residual |
|---|---|---:|---:|---:|---:|
| scaled muon | muon | .01885556 | .08176462 | 1.03083951 | .061154 |
| scaled muon | species | .01885556 | .09918659 | 1.20194595 | .061154 |
| species | muon | .02151781 | .08095781 | 1.02655986 | .075735 |
| species | species | .02151781 | .09968361 | 1.21383309 | .075735 |

Common charge-scaled muon rate lower RMS than independent species rate in 13/16 species/cohort comparisons. Preferred common rate law provisionally, not a formal equivalence result. With common rate, muon marks lower electron-mean RMS in 12/16 groups; species marks improve alpha in both cohorts, also pbar offgrid and K- inclined. Variance residuals very large and noisy, relative to finite 150-track node variances (not 100% detector signal errors). No proof of universally identical mark PMFs. Preserve all raw Heed outputs and existing frozen models. Low-bg not calibrated.

Next: hadron_pooled_mark_comparison.py commit176b17f. Read-only moment-level comparison of cluster-count-weighted training-only unit-charge pool (seven signed unit-charge hadron species plus muon), hadron-only pool, leave-one-species-out pool, muon original 17-node and reduced common 14-node grid, and species-specific marks. Alpha separate, compare own marks to muon. Fixed charge-scaled muon rate throughout. Use prior audit node counts, first/second moments and tail probabilities/electron fractions, exact convex empirical mixture moments in log(bg). Verify calibration hashes and replay prior scaled-muon comparison for both existing mark models (432 rows). No new physical simulation, sampler or test fitting. Previously inspected test sets used for candidate selection, not fresh independent confirmation of selected architecture. Output $R/hadron_heed_calibration_v1/pooled_mark_comparison/{summary.json,per_node.csv,scores.csv,by_species.csv}. Then select provisional mark pool, implement separate candidate, fresh native holdout and common LUT2/K2A signal evaluation. Code committed but not executed in WSL. Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/hadron_pooled_mark_comparison.py"
```


## Pooled mark comparison — actual WSL COMPLETE, 2026-12-05

$R/hadron_heed_calibration_v1/pooled_mark_comparison. Replayed 432 prior scaled-muon comparisons. Unit-charge synthetic tests (98 inclined/91 offgrid nodes):
| Marks | Inclined aggregate e bias | Offgrid aggregate e bias | Inclined e RMS | Offgrid e RMS | Inclined variance RMS | Offgrid variance RMS |
|---|---:|---:|---:|---:|---:|---:|
| muon original grid | .023209 | .017217 | .082011 | .087870 |1.255361|.862783|
| muon common grid | .023209 | .021762 | .082011 | .090387 |1.255361|1.136541|
| species | .007558 | .007232 | .104345 | .104962 |1.382071|1.142322|
| hadron-only pool | .007445 | .007110 | .074548 | .085809 |1.043557|.927216|
| leave species out | .011419 | .010810 | .072967 | .084349 |1.052054|.932913|
| pooled unit charge | .010977 | .010398 | .072846 | .084837 |1.047077|.937429|
Alpha 14 inclined/13 offgrid nodes: muon original marks aggregate .018683/.015948, e RMS .055078/.055349, variance RMS .571150/.462422; alpha own aggregate .007293/.014681, e RMS .041161/.049395, variance RMS .422175/.527457. Prefer common charge-scaled rate, pooled muon+seven unit-charge hadron training marks and separate alpha training marks. Pool improves mean RMS vs prior muon and species-specific marks in both test cohorts; leave-species-out almost identical. Variance not uniformly improved, large reference sampling uncertainty; no physical equivalence or fresh confirmation. Alpha choice favors mean, not uniformly variance. Preserve existing MUON_JOINT_V1 unchanged.
User explicitly requested transferable validation documentation for future station placement and chamber optimization. New GEOMETRY_CHANGE_REVALIDATION_20261205.md (be73f7b) gives dependency graph/matrix, reuse vs regression vs regeneration, versioned migration and manifest fingerprint requirements. Same gas/volume supports reuse but finite-volume Heed conduction multiplicity not bare collision multiplicity; shape/gap/boundary/transport can matter. Rigid relocation with unchanged local E/B and chamber permits local model reuse within domain; new native transport, mapping/coverage and detector-level tests required. Future dependency fingerprint gates proposed, not fully implemented. No production changes.
New hadron_joint_source.py (004b153) builds separate $R/hadron_joint_source_v1/{manifest.json,rate.json,marks.npz}. Reuse original 17-node muon rate scaled z²; marks 14-node pooled unit/alpha pools constructed from raw TRAIN_NORMAL only, verify exact selected 216 analytical predictions; same historical muon spatial placement and explicit gas/anode cuts, t0=0. Historical spatial transfer to hadrons not yet validated. Strict [.5,250], no low-bg extrapolation. Geometry metadata and hashes, smoke tests. New hadron_native_holdout.py (76f14f3) selects fresh distinct tracks from existing native bank excluding prior panels; caps p64/pi±32 each/K+24/K-16/d12/pbar12/alpha12 (absent or insufficient eligible species allowed); 30 repeats, stratified momentum/length/station, no K2A/charge selection. No alpha in explored native range and no pbar native; synthetic evidence only. Reuse existing generic run/report path via muon_ionization_calibration_scan.py --tag hadron_native_v1, intentional legacy directory name. Fresh seeds avoid prior scan/pilot/calibration jobs. Plan binds candidate/native/selection hashes. Code committed/source-reviewed but not WSL executed. Next inspect native Heed clean status then implement source/signal comparison; no frozen models modified.
Commands:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/hadron_joint_source.py" \
&& "$V" "$P/hadron_native_holdout.py" \
&& "$V" "$P/muon_ionization_calibration_scan.py" run \
  --heed-bin "$MB/mwpc_heed_native_reference_trace_v1" --tag hadron_native_v1
```
Output $R/muon_ionization_calibration_hadron_native_v1/{plan.json,panel.csv,jobs.csv,index.csv,heed,audit}. Existing generic runner reports a historical muon frozen-rate column which is irrelevant for hadrons; use only raw/reference census until dedicated response comparison. Preserve raw warnings/failures, no force-overwrite. Check ROOT/Garfield runtime as before.


## Hadron joint candidate and native Heed holdout — actual WSL COMPLETE, 2026-12-05

User supplied terminal output: HADRON_JOINT_V1 manifest generated, status HADRON_JOINT_CANDIDATE_NOT_FROZEN; geometry Ar/CO2 70:30,293.15K,760Torr,half gap3mm,wire pitch3mm,radius.015mm; fixed charge-squared 17-node muon rate, pooled unit-charge and alpha-specific 14-node mark PMFs, historical unrotated muon offsets, explicit gas/wire cuts, t0=0. Build completed selected synthetic-prediction replay and sampler smoke checks. Unit pool789972 clusters, alpha350635. Manifest SHA f37e0e7254552be042209c798a10cbd445aba7b75586ffbeb13c4584a983bed0; marks.npz SHA7f3e92757ef349bf2046ac6b637822653fd881a2dfb01fd29368629e3d798114; rate SHAff72bc335d56bd73557fed1400250ae81694a9706179cb6bd92ff8688f40fbbf. No frozen inputs modified.
Fresh native holdout $R/muon_ionization_calibration_hadron_native_v1:163 distinct tracks,94 events from same147-event bank; 9825 eligible crossings, rejection prior panel track348/outside rate domain976; 80 ordinary/51 short/32 long. Selected p64/pi+32/pi-32/K+24/K-7/d4, no pbar/alpha. 30 reference repeats per crossing,4890 jobs. Panel SHA70683d6db6daa99020894ce99d332b0969bf67c71dfe754d907762291317fdb6, jobs SHA26100d8b25d32c0c518dd079efa92aef6c6de589d11b180b9c82f1d0927c24e2, index SHAf253d835056bbd3928c8dff41db9dcc567e9893b00ef33cafaa161dc786089d1. All4890 Heed jobs clean,0 warning jobs,30.539890377025586s; generic audit completed. Ignore frozen_lambda/relative_frozen_lambda column in generic runner output; it is the historical muon-only baseline, not a calibrated hadron prediction. No native candidate primary-response comparison or fast signal propagation executed yet. Next design dedicated comparison using actual panel/audit/primaries schemas and common frozen LUT2/central33 endpoint, include analytic generated means, retention, avalanche birth and U/V/UV Q100, complete matched indices, statuses, species/momentum/chord strata, conditional uncertainties, variance/quantiles where adequate. Proposed baseline charge-scaled muon marks with same cuts/rate vs pooled candidate vs direct Heed; do not use historical muon rate on hadron momentum as a physical baseline. Preserve all refusals, no fit to holdout, no new Geant4 or Heed rerun required. No script for this next response step committed yet.

## Durable new-chat continuation protocol — 2026-12-05

User explicitly requested a master manifest of relevant files, a reusable new-chat prompt, and persistent entry-point memory. Added PROJECT_MANIFEST.md (470d01a) with mandatory ordered reading, topic-specific documentation, code map, local artifact map, provenance and geometry reuse rules, and NEW_CHAT_PROMPT.md (8cdfa93) with full/minimal prompts. Stable entry point is PROJECT_MANIFEST.md in this directory on current development branch; CURRENT_HANDOVER remains latest status, this notebook detailed chronology. Update both after every completed experiment; update manifest when new important documents/artifact families/components or branch changes. Prompt points to current files, not stale copied numeric results. Account memory is not the authoritative experiment store; the repository handover is. No claim that permanent ChatGPT memory can be directly written or guaranteed.


## Native hadron response comparison — prepared, not WSL executed, 2026-12-05

hadron_native_response_holdout.py commits 739ee7d/9b51fac. Reuses fixed 163-track/4890-clean-Heed holdout from prior section; validates exact candidate and panel hashes, raw scan hashes/census, reference executable hash against hadron calibration, species/track/event/replicate/chord/momentum identities, frozen LUT and central33 table hashes. Three arms: HEED actual retained source positions/times; MUON_MARKS calibrated muon rate and original 17-node momentum-dependent muon mark library (all selected species singly charged, use actual hadron bg, NOT p/m_mu); HADRON_JOINT same common rate and 14-node pooled marks. Both statistical arms identical historical offsets, gas/wire cuts and t0=0, independent RNG; differences include both mark pooling and mark interpolation grid, not isolated pooling alone. No alpha/pbar native reference. Two independent frozen LUT2 draws per source realization, central33 Q100 ion endpoint, up to 29340 response rows (163x30x3x2); no new native transport, Heed or microscopic avalanche simulation. All source indices retained, genuine zero vs unknown distinct; bounded omission same policy. Source analytic compound-Poisson means and variance before cuts, sampled clusters/generated/retained e, template fallback and retention accounting; birth and U/V/UV ion Q100. Complete triple indices per observable, both avalanche draws required; equal-crossing means, event-cluster bootstrap (suppressed for <5 events), single-draw within-crossing variance averaged over avalanche replica indices, pooled quantiles, statuses, by species/bg/length and ordinary subset. Report includes excluded pairs; no response-based panel selection, no fit to holdout, no experimental/independent avalanche/ion validation. Stratified panel not population-weighted, rare K-/d groups limited. Candidate remains provisional. 
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/hadron_native_response_holdout.py" --central-bin "$OPT/k2a_batch_central33_100ns" --tag v1
```
Output $R/muon_ionization_calibration_hadron_native_v1/response_audit_v1/{summary.json,comparison_table.csv,analytic_per_crossing.csv,ledger.csv,blocked_rows.csv,prepared_ledger.csv,jobs.csv,batch.csv,batch.log,moments/}. Code derived from executed muon response runner, checked against current source interfaces, not compiled/executed in WSL; preserve partial failures, no overwrite. Inspect primary and signal agreement before choosing supported-domain candidate; if major discrepancies, localize source counts vs spatial retention vs domain/timing. No frozen models changed.


## Native hadron joint response holdout — actual WSL COMPLETE, 2026-12-05

$R/muon_ionization_calibration_hadron_native_v1/response_audit_v1. Three arms HEED/MUON_MARKS/HADRON_JOINT,163 distinct native tracks94 events,30 source reps,2 LUT draws,29340 rows. Prep113.97714911197545s,batch5.380706714990083s,119.35785582696553s combined. Existing frozen LUT2 and central33 endpoint; not independent microscopic detector response validation. All4890 matched source indices for primary/birth counts,4873 common complete for UV Q100 (99.65235%), all163 crossings represented. Ordinary80:2400 source indices/2399 UV common. Measured terminal table (rounded to 6 decimals, fractional discrepancies):

| Observable | All HEED mean | Muon marks bias | Joint bias | Joint within-crossing variance bias | Ordinary joint bias |
|---|---:|---:|---:|---:|---:|
| clusters |27.856851|.011981|.007958|.091065|.000230|
| generated electrons |70.813292|.077048|.011266|-.060264|-.012782|
| retained electrons |70.812679|.059947|-.001265|-.188390|-.029027|
| birth fC |406.831358|.058795|-.002362|-.189311|-.030809|
| UV ion Q100 fC |85.620437|.064799|.003658|-.115510|-.029556|

Exact expected cluster bias .01006130502784286, muon mark expected electron bias .04495039022053682, joint expected electron bias .039690767151134176. Joint sampled e +1.1266% vs expected +3.9691%, sample/own expectation ~-2.73%; muon marks sampled+7.7048% vs expected+4.4950%. Do not treat small UV aggregate bias as fraction-of-percent model accuracy; sampling/retention compensation matters. No renorm to this test. All aggregate mean point targets from previous response proposal met (clusters3%, analytical generated e5%, retained e/birth/UV5%); inside-wire zero and intervals not yet inspected. Joint variance not uniformly accurate.
| PDG | Tracks | Muon marks UV bias | Joint UV bias | Joint UV variance bias |
|---:|---:|---:|---:|---:|
|-321|7|.046720|-.146301|-.448091|
|-211|32|.108366|.009737|-.034711|
|211|32|.032523|-.026757|-.290228|
|321|24|.038735|-.017148|.153421|
|2212|64|.067467|.029274|-.094346|
|1000010020|4|.169306|.184451|1.369537|

BG bins [.5,1,2,4.5,12,25,100,250], observed first6 with tracks34/34/32/32/17/14. Joint UV biases .009992/.033106/.046315/-.081350/-.056769/.028851, variance biases -.136234/-.235859/.070928/-.192292/-.195704/.322077. Native pbar/alpha untested, K-/d low independent track counts. No uniform 5% or variance equivalence claim.
Statuses HEED computed9664/no primary76/no avalanche33/blocked7; MUON_MARKS9668/86/21/5; HADRON_JOINT9679/68/25/8. All 9780 rows/arm. 20 refused response rows,17 excluded matched source indices all pi+,15 in lowest bg bin/2 in bg4.5–12, actual geometry and refusal causes pending. Genuine zero retained, no LUT failures in status census. 
Decision: provisionally prefer joint for coarse aggregate supported-domain hadron response; not full production freeze, rare species and momentum strata, retention/spatial tails/variance and independent downstream physics unresolved. Closeout read-only hadron_joint_closeout.py commit0c68cf2, verifies existing hashes and ledger identities, replays primary means, extracts saved event-bootstrap intervals and UV quantiles, retention and birth per retained e, source fallbacks, analytic vs sampling residual by species/bg/length, blocked IDs and chords/statuses, point target checks. Output $R/muon_ionization_calibration_hadron_native_v1/closeout_audit_v1/{summary.json,diagnostics.csv,blocked_rows.csv,blocked_crossings.csv}. Source reviewed not executed in WSL. No new physics, model changes, or rerun of 29340 rows. Next inspect this closeout and proceed to independent full-crossing avalanche and direct ion-response validation (or targeted low-bg source research), not repeated arbitrary retuning.
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/hadron_joint_closeout.py"
```
