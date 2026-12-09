# Current project handover — 2026-12-05

New chat: first read [PROJECT_MANIFEST.md](PROJECT_MANIFEST.md), then this file. Copyable starter: [NEW_CHAT_PROMPT.md](NEW_CHAT_PROMPT.md). This is a navigation/status document, not a substitute for the detailed logs and actual source. Update after each completed experiment: distinguish committed, compiled, executed, numerical pass, and physical validation. Do not assume local runs from commits. User runs commands in WSL. Preserve all frozen models and existing runs; use fresh tags, hash manifests, no silent overwrites. Repo StasBren/NA6PRoot branch dev/primary-lut-2100v-20261129.

## Local environment

```bash
REPO="$HOME/na6p/src/NA6PRoot-primary-lut-2100"
P="$REPO/test/mwpc-stage-c/cathode-ion-reference/k2a-v2"
PL="$REPO/test/mwpc-stage-c/cathode-ion-reference/primary-lut"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
OPT="$R/k2a_sparse_build_v1"
MB="$R/mixed_heed_build_v1"
HB="$R/historical_control_build_v1"
REF="$R/mixed_microscopic_panel_v1"
M="$REF/matched_start_v1"
S="$M/survival_audit_v1"
export GARFIELD_INSTALL="$HOME/na6p/install/garfieldpp"
export HEED_DATABASE="$GARFIELD_INSTALL/share/Heed/database"
source "$HOME/na6p/install/root/bin/thisroot.sh"
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"
cd "$REPO"
```

## Physics chain and immutable reference inputs

Native Geant4 gas crossings -> primary ionization (TrackHeed or empirical muon model) -> single-electron microscopic avalanche or frozen cell LUT2 -> cloud moments -> K2A -> physical U/V strips -> future electronics, pileup and reconstruction. Fixed field, independent avalanches, no space charge. Ar/CO2 70:30,293.15K,760Torr,2100V,3mm wire pitch,30um diameter, cathode gap +/-3mm, 9-wire electron transport, no field wires, Penning .57,B=0. U/V pitch1.7mm, stereo tan .1. Interior-wire approximation, not finite chamber edge or HV scan.
- LUT2: $R/lut_20261130T190842Z; hashes in $R/fast10k_pilot100_v1/manifest.json. Keep avalanche LUT and ionization.npz unchanged.
- Extended central33 K2A: $R/k2a_central33_v2/kernel; kernel ID 44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97; singleton central wire from converged 33-wire transport, translated D, D nodes extended +/-11.73mm. Original central wire nodes bitwise preserved. Bounded omission only R_EFF_ABOVE_GRID alone, abs <=.001fC AND relative <=1e-6, no extrapolation. Physical ion charge bound is not a prompt/current/amplifier bound. Production endpoint executable $OPT/k2a_batch_central33_100ns; full waveform evaluator distinct.
- Numerical sparse and anode accumulation parity passed on same inputs. Central33 combined domain 4297/4297 prepared jobs usable in small mixed sample; large 93158-crossing native sample, 75975 computed /76427 prepared, 81.555% all, not efficiency. 147 collisions,121153 generated, all298 chambers. $R/mixed_crossings_100000_v1 and $R/mixed_fast_crossings_100000_v1. Old/common 74141, new-only1834, bounded21. New endpoint stage13.18s vs old waveform batch230.37s; unlike output/coverage, not full waveform speedup. Total new stage sum558.13s. Preserve native ROOT worker outputs, crossings, moments, manifests. Large transport is parametric background, not true minimum-bias occupancy.
- Source caveats: slow hadron Heed cross-section warnings; electron p<1MeV/c source refusal and short/scattering chord issues, unsupported species; straight chord not Geant4 step replay; potential secondary double counting. 212-crossing microscopic panel at $REF,192 chord candidates x20=3840 Heed jobs,240 warnings (12 crossings) quarantined; 3600 warning-free, not guaranteed physical accuracy. See warning audit.

## Completed statistical checks

- Matched-start 48 positions: pilot192, continuation576, total768; zeros51/192 then91/576; exact LUT2 zero probability16.0908%, combined18.4896%, combined mean Q5.8852 vs LUT5.6307fC, positive Q7.2202 vs6.7105. Large initial discrepancy not independently reproduced. No survival/gain correction. Inner LUT archive/extra provenance check, both ~17% zeros.
- Historical vs new same-seed control: pilot/new fresh12/12 exact ion counts; historical/new5/12. Four-mode geometry/init control reproduced all12 historical counts when historical field pitch .1*3 and sensor extent arithmetic used, independent of explicit pre-init RNG. Exact numerical divergence explained for these cases, not distribution proof. Preserve $M/historical_control_v2 and arithmetic_control_v1. Later gas-table200->400eV rebuild not isolated. Prefer historical arithmetic for future reference.
- Muon primary comparison $REF/muon_primary_comparison_v1:34 clean distinct tracks x20 realizations, sampled retained e deficit13.85%. Analytic audit $REF/muon_primary_bias_audit_v1: exact expected cluster rate deficit8.60%, electron deficit8.47%, global multiplicity agrees (+.14%). Ordinary32 expected electron deficit4.23%. Low bg/long chord influential, rare clusters dominate variance. Heed cluster Fano1.048 all,.978 ordinary, compatible with Poisson. Historical vs native source config differences remain unisolated.
- Source propagation $REF/muon_source_response_audit_v1:5440 rows,5436 computed +4 genuine zero source (one realization), no refusals. Sampled empirical birth charge -13.93%, UV Q100 -14.37%, ordinary -11.94/-12.47%. Same downstream models, per-retained-e birth charge5.7366/5.7311fC; source deficit propagates, not independent physical validation. 19.03s measured prep+batch.
- Calibration executed: $R/muon_ionization_calibration_v1/audit;17000/17000 clean,100.341s. 17 bg nodes .5,.65,.85,1,1.5,2,3,4.5,6,9,12,18,25,50,100,160,250;500 training normal +250 independent normal +250 inclined per node. Old first bin misses low bg by up to70.3%; new train rates reproduce test-node means within RMS1.88% normal,1.28% inclined (rounded terminal figures). Rate data in LARGE_MIXED_VALIDATION_20261203.md. No fitted production model yet.

- Off-grid executed: $R/muon_ionization_calibration_offgrid_v1/audit, 8000/8000 clean,47.91156s, total25000 clean synthetic jobs. Rate-only candidate MUON_RATE_LOG_LINEAR_V1 constructed (training8500 only; offgrid plan binds hash); RMS rate residual normal1.7771%, inclined1.6193% vs old23.3626/23.1634%; max4.2872/3.4718%; maximum generated electron mean discrepancy15.449/9.991%. Rate interpolation supported on tested synthetic domain, not complete source freeze. Candidate build summary supplied: old34 diagnostic new cluster +.1424%, electron +.2792%, ordinary32 +.0896/+2.2552%. No production integration or LUT/K2A change.

- Native rate holdout executed: $R/muon_ionization_calibration_native_v1. 128 distinct new tracks from90 events,3840/3840 clean,23.1666s,16 per bg bin,107 ordinary/15 short/6 long. Candidate SHA ff72bc335d56bd73557fed1400250ae81694a9706179cb6bd92ff8688f40fbbf. Cluster mean Heed22.9581 old20.0919 new23.1464 (-12.48% -> +.82%); generated electron mean Heed60.1729 old50.3749 new58.0333 (-16.28% -> -3.56%). New max aggregate momentum-bin cluster discrepancy2.58%; short/ordinary/long -1.87/+ .73/+2.41%. Native rate candidate supported, no complete source freeze; selected same collision bank, conditional intervals not experimental accuracy. No LUT2/K2A/production changes. Detailed hashes/intervals in LARGE_MIXED_VALIDATION_20261203.md.

- Multiplicity audit executed: $R/muon_multiplicity_audit_v1. Same calibrated cluster rate, training-only 8500 tracks, compare historical/global/conditioned multiplicity. Native mean discrepancies -3.56/+0.58/-0.88%, within-group variance +9.19/+9.84/+2.61%; off-grid mean -1.39/+2.84/+2.31%, variance +.34/+.95/-3.35%; on-grid mean -1.47/+2.75/+2.75%, variance +14.76/+15.45/+15.45%. On-grid new global/conditional equality explained by exposure weights, not identical PMFs. Conditioned mixture provisional preference, not frozen; need by-bin results and spatial/timing checks. No production changes.

- Spatial audit executed: $R/muon_spatial_template_audit_v1. 88159 same Heed clusters,231064 generated, reference kept231051, old template229752, with wire cut229743. Nine inside-wire starts removed. Old offsets p50/p90 agree, p99 3.624 vs4.834mm (-25%), v RMS .2304 vs.3992mm (-42.3%), marginal absdu/absv KS .00794/.00547. Reference t0 mean .02182ns, p99 .11804ns,max .21606ns; zero-time plausible coarse approximation. Old fallback290 subsets,1 oversized resample. Multiplicity equal-bin RMS mean native5.54/5.10/4.68%, offgrid4.09/6.29/3.32%, ongrid3.59/6.19/4.47% (historical/global/mixture). Variance residual RMS large43.6–74.8% depending dataset/model, heavy tails/finite repeats; pooled agreement not uniform, no universal winner. Momentum mixture remains provisional. Detailed results in chronological doc.

- Directional template audit executed: $R/muon_directional_template_audit_v1; training205216 complete clusters/536591 electrons from8500 tracks. Same native88159 clusters. Old+wire cut retention99.428%, new unrotated99.385%, rotated99.024%, ref99.994%; p99 offsets3.624/3.892/3.894 vs4.834mm; v RMS .230/.239/.235 vs.399mm; new rotation improves signed mean/marginal starts in some respects but worsens retention and multiwire fraction; no overall improvement. Keep historical offsets with wire cut as provisional choice for joint source, not validated spatial resolution. No further isolated tuning before joint signal test.

- Joint holdout executed 2026-12-05: MUON_JOINT_V1 built, manifest SHA 2728eb45c911c886ac1d824e7236c7d1ccbbfb48390f742922b01d094922981d. Joint holdout $R/muon_ionization_calibration_joint_v1:128 unused tracks from84 events,16 per bg bin,108 ordinary/14 short/6 long. Heed3840/3840 clean,27.7892s; response23040 rows, prep103.1477s/batch3.8519s. HEED/JOINT/ORIGINAL computed7558/7560/7574, blocked60 each, true zero62/60/46. Q100 common3810 source triples on127 crossings, one fully refused crossing, resolved in closeout below. Inside-wire e starts0/0/12. All-panel original->joint relative means: cluster -16.92%->+.98%, generated -14.03%->+6.07%, retained -15.54%->+4.99%, birth -15.62%->+4.61%, UV Q100 -11.05%->+3.32%. Ordinary108: -9.07%->+.24%, -5.03%->+2.52%, -6.92%->+1.29%, -6.85%->+.98%, -6.86%->+.85%. Joint UV CI all[-1.46,8.24]%, ordinary[-4.29,5.94]%. All ordinary point targets met, all-panel generated+6.07% misses predeclared5% target; CI not equivalence. Provisional preference for joint coarse response, NOT full production freeze. Same downstream LUT2/K2A, no independent microscopic or spatial-resolution pass. No model changes. Details chronological doc.

- Latest executed 2026-12-05: joint closeout $R/muon_ionization_calibration_joint_v1/closeout_audit. All-panel joint exact expected cluster +.9663%, generated e +4.7944%, sampled +.9789/+6.0719%; ordinary expected +.6393/+2.5531%, sampled +.244/+2.5209%. Joint within-crossing variance biases clusters -5.27%, generated +22.63%, retained +11.59%, birth +10.32%, UV +9.42%; pooled UV P10/P50/P90/P95/P99 within5.65% of observed reference. Per-bg expected electron bias up to15.18%, UV up to11.51%; not uniform accuracy. Blocked crossing_00036742 event58 track1463 MS1 mu+ bg.5640 L33.82885mm delta-u29.00337mm, delta-w16.34621mm, all180 rows wire/D refusal; T_AFTER_WINDOW some; preserve regression. Provisional decision: close immediate muon mean-response development, prefer MUON_JOINT_V1 opt-in for coarse response, not full production freeze. No retuning to holdout. All-panel sampled generated-e target missed, exact expectation within5% point target, intervals not equivalence. Spatial/tails/variance and microscopic/electronics remain open. No production modifications.

- Latest executed 2026-12-05: $R/hadron_heed_domain_scan_v1. 3264 requested,2688 clean,528 warned,48 failed (pi± bg.15, both geometries),21.24544s. All eight signed species at each sampled bg=.5–250 clean in both geometries (224 nodes), all .15/.25/.35 quarantined (48 nodes). Discrete pilot only; no inference of continuous safe range, no fit. Alpha rate ~4x singly charged at same bg, qualitative. Actual installed particle aliases and mass/charge verification pending. Native coverage/energy-loss census and clean-domain calibration next for hadron development. No frozen model changes.

- Latest executed: $R/hadron_native_coverage_v1. ldd resolves expected installed Garfield/Heed/Magboltz libraries. Native11149 hadron/ion crossings3493 tracks147 events, all existing guards ready;10145 (90.99%) bg [.5,250],1004 below, none above;3038 complete-range tracks. Low-bg953 protons,23 pions,8 K+,19d,1alpha. No pbar native. In range no kinetic loss>1%, only3 turns>1deg,1 entry-chord angle>1deg, none>5deg or exit below.5; supports straight chord/constant entrance p for tested subset. Full sample stopping exists. Pilot rate ratio lambda_a/(z² lambda_mu) mean .9851–1.0135, RMS1.74–4.42%, max abs3.46–12.74%, 14 shared nodes; descriptive low-statistics pilot, no uniform equivalence. See chronological doc for exact signed-species results. No new source cuts or production changes.

- Latest actual WSL: $R/hadron_heed_calibration_v1 COMPLETE; ROOT runtime recovered,60400/60400 clean,0 warnings,328 clean nodes,449.01151s; 28000 train/32400 test. Equal-node RMS across216 tests (from printed group RMS): scaled muon rate1.8856%, species rate2.1518%; max abs6.1154/7.5735%. Four rate/mark combinations A scaled/muon, B scaled/species, C species/muon, D species/species electron RMS8.1765/9.9187/8.0958/9.9684%, variance RMS103.08/120.19/102.66/121.38%. Common rate preferred in13/16 groups; muon marks vs species with common rate better in12/16, alpha own marks better both cohorts. No formal equivalence, noisy finite-sample variance; provisional common rate, mark pooling diagnostic next. Low-bg unresolved.

- Latest actual WSL: pooled mark comparison completed. Unit pooled marks aggregate electron bias +1.0977/+1.0398% inclined/offgrid, e RMS7.2846/8.4837% vs muon8.2011/8.7870% and species10.4345/10.4962%; variance RMS104.7077/93.7429%, not uniformly improved. Leave-species-out similar. Alpha own e RMS4.1161/4.9395% vs muon5.5078/5.5349%, variance mixed. Provisional common z² rate + pooled unit charge and separate alpha marks. No final freeze. 
- User requested geometry-change reuse policy. **GEOMETRY_CHANGE_REVALIDATION_20261205.md** (be73f7b): dependency graph, change/reuse/revalidate matrix, migration workflow, fingerprint requirements. Rigid station move unchanged local geometry/gas/E/B can reuse local models; new native transport/coverage/mapping and detector metrics. Same total gas volume not sufficient for finite-volume Heed mark transfer if gap/shape changes. Existing hashes not complete automatic invalidation; future manifest requirement. Do not rebuild unaffected tables or reinterpret old native hits.

- Latest actual WSL: HADRON_JOINT_V1 built, manifest SHA f37e0e7254552be042209c798a10cbd445aba7b75586ffbeb13c4584a983bed0, marks SHA7f3e92757ef349bf2046ac6b637822653fd881a2dfb01fd29368629e3d798114, unit pool789972 clusters/alpha350635. Selected synthetic analytic replay and smoke gates passed. Native holdout $R/muon_ionization_calibration_hadron_native_v1:163 unused distinct tracks from94 events, p64/pi±32 each/K+24/K-7/d4, no pbar/alpha,80 ordinary/51 short/32 long. 9825 eligible, rejection prior tracks348/outside rate976;4890/4890 Heed jobs clean,0 warnings,30.53989s. Panel SHA70683d6db6daa99020894ce99d332b0969bf67c71dfe754d907762291317fdb6. Candidate primary and signal comparison subsequently executed (see next bullet). Legacy runner frozen_lambda columns irrelevant for hadron candidate. Details chronological doc. No frozen model changes.

- Latest actual WSL: native hadron response holdout COMPLETE, $R/muon_ionization_calibration_hadron_native_v1/response_audit_v1. 29340 rows, prep113.97715s,batch5.38071s, 4890 primary/birth indices and4873 common UV Q100 (99.65%), all163 tracks represented. All-panel muon marks -> joint biases: clusters +1.1981% -> +.7958%, generated e +7.7048% -> +1.1266%, retained +5.9947% -> -.1265%, birth +5.8795% -> -.2362%, UV +6.4799% -> +.3658%. Heed UV85.620437fC. Exact expected cluster +1.00613%, muon/joint expected e +4.49504/+3.96908%; sampled joint ~-2.73% vs own expectation. Ordinary80 UV joint -2.9556%. Joint variance bias clusters+9.1065%,generated-6.0264%,retained-18.839%,birth-18.9311%,UV-11.551%. UV joint p+2.9274%,pi-+.9737%,pi+-2.6757%,K+-1.7148%,K- -14.6301% (7 tracks),d+18.4451% (4 tracks). BG UV max abs8.135%; no uniform 5% accuracy. HEED/MUON_MARKS/HADRON_JOINT computed9664/9668/9679; blocked7/5/8, genuine zero109/107/93. 17 common indices excluded all pi+, actual causes pending. All aggregate mean point targets met, zero-wire and intervals subsequently checked. Provisional coarse aggregate joint preference, not final freeze. See chronological doc for exact terminal values; no independent avalanche/ion validation or experimental equivalence.

- Latest actual WSL: hadron closeout COMPLETE at $R/muon_ionization_calibration_hadron_native_v1/closeout_audit_v1. All six aggregate point targets true, zero inside-wire starts. Joint UV85.933637 vs Heed85.620437fC, bias+.3658%, conditional event bootstrap95[-2.9804,+3.7436]%; muon +6.4799% CI[+2.5179,+10.4529]%. Ordinary80 joint -2.9556% CI[-9.1406,+3.8201], short51+8.533%, long32+1.1927%; K-7 -14.6301% CI[-30.7931,-.9811], d4+18.4451% no CI. Joint retention98.7601% vs Heed99.9991%, birth/retained5.738868 vs5.745177fC, gas drops4341/wire1, sample vs expected -2.734%. Joint UV within-crossing variance-11.55%; pooled quantiles/tails in chronological doc. All aggregate point gates met but not uniform or experimental equivalence. 20 refusals/17 indices on three pi+ tracks: crossing_00022653 (24.046mm), crossing_00084618 (6.734mm), crossing_00058235 (1.671mm); D_U/D_V, T_AFTER_WINDOW combinations and 2 radial-only refusals. Preserve regression, no clipping. Prefer HADRON_JOINT_V1 opt-in for coarse supported-domain response; no production freeze or holdout retune.

## Immediate next direction — published PAI/Heed transport interface benchmark

Actual WSL: injected delta-electron probe COMPLETE, $R/electron_delta_probe_v1,33/33 CLEAN_API_PROBE_ONLY,1056 draws. 0/10eV one e/no ion. At1keV normal mean ions34.15625;3keV106.40625;10keV352.28125, input energy/ion~29.28/28.19/28.39eV (not measured W). 10keV normal e353.28125 vs near exit12.4375; nonmonotonic high-energy yield consistent with escape, not directly measured exit energy. Detailed table in chronology. Finite20x6x20mm diagnostic box, nominal1V/cm, e- only, no actual MWPC/Geant4 handoff, no frozen changes.
IMPORTANT correction from actual export_c_geant_muon_crossings.C: path_length_mm is computed from endpoint displacement, not true integrated length. Prior path/chord checks are export consistency only, not evidence of straight path; affects earlier muon/hadron and pending electron screen. Endpoint energy/momentum checks remain valid as diagnostics. Gas-step tree positive Edep steps includes rows before hit-start handling; ordinary hit accumulation excludes start step; measure mismatch, do not assume. One-worker event mapping, raw track IDs not remapped. No blind joins.
Prior native census e±46174,17110 unknown,60.27% total Edep,53.09% e± Edep unknown; slow hadrons47.51% hadron Edep. Isolated NewTrack scan54 clean nodes/648 jobs p=.3–100MeV/c tested,18 quarantined below, no physical threshold. Low energy e- degradation API viable in pilot, e+ separate. Hadron coarse opt-in no retune. See chronology and background reliability review.


Actual WSL gas-step audit COMPLETE:114945 positive steps,84922 raw track/chamber groups,93158 crossings, step/hit sums184771616.1534819/184771616.06112164eV, relative4.9986e-10, all21139 event/chamber groups within rounding,6 hit-only zero Edep,0 step-only, abs group residual2.0024eV. No significant aggregate accounting defect. 71070 one-positive-step groups (83.69%),107563409.86798eV (58.21%),252 |v|>3.001mm steps. Species attribution subsequently recovered exactly; see below. Native endpoint summary now supplied; see below. 
Source discovery: NA6PMCStack::PushTrack stores original stack ID as second mother; NA6PMC::selectTracksToSave preserves primary copy and sets LastMother(original ID) for daughters, remaps first mother only. GetSecondMother() can recover exact map, validate archive before use. No naive raw/kept index match. 

Actual WSL endpoint screen COMPLETE:9410/46174 e± crossings pass,13.4612% e± Edep; only15/17110 unknown pass,55253.0173eV/.0934539% unknown e± Edep. e-/e+ pass Edep9.7121/32.9359%; p<.3MeV/c13289 crossings,44.835453MeV Edep; .3–1MeV/c3290 crossings only9 pass. >=100MeV/c excluded by tested interval, not proven invalid. Path/chord check tautological. Do not use lower guard as main recovery; transport-aware/deposition-driven source needs separate validation. Exact values chronology.

Actual WSL original-ID v2 COMPLETE:311547 saved tracks,84992 union track/chamber groups all truth matched,84922 positive-step/hit groups,70 hit-only zero Edep,0 step-only,0 mismatches. Total abs residual3.7837eV. e±38009 groups,46174 crossings,61951 positive steps,49 zero-deposit hit-only,5265 repeated-hit groups (5266 all species), one-positive-step e±28538 groups/52.919686MeV (47.5204% e± Edep); all252 out-of-gap steps e± (238 e-/14 e+). Raw ID from GetSecondMother verified. Original v1 dictionary failure preserved. No intra-step/visit/time/ownership information inferred.

Actual WSL native_deposition_spatial_audit_v1 COMPLETE: unknown e± Edep59.123278MeV; single-visit42.353802 (71.64%) split one-positive-step23.111596 and multiple19.242206; repeated visits16.769476. 42499 single-visit e± positive steps,11785 within1um exit (26.031020MeV),17601 >1mm from endpoint chord (32.136423MeV,41.42% of steps). Significant geometry ambiguity, not proof all residuals curvature. 252 nominal outside >1um steps/209 groups/.874583MeV (.7854% e± Edep), e-238/e+14; not actual material or ionization starts. Archive investigation complete; no more broad censuses. Exact identity and energy accounting established, spatial resolution insufficient.
Next standalone Geant4 e- benchmark, electron-transport-benchmark/{CMakeLists.txt,g4_electron_box.cc} 8d36193/bf5b0e3; g4_electron_box_benchmark.py ba4f7fc/34f8771. Same finite20x6x20mm box and injection as prior Heed delta probe,6 energies1–100keV x3 geometries x128 draws x4 settings =9216 G4 events; reuse32 independent Heed draws/node. Standard EM+step limiter, not actual VMC config, zero E/B vs nominal Heed1V/cm, no walls/wires. Baseline .7mm range cut/1keV floor and lowest e; .05mm max step; lower e floor100eV; then .01mm range cut/100eV production floor. Actual settings logged; pre/post states, true step length/time, track IDs, secondary records, Edep/escape balance, endpoint/midpoint/segment position moments; Wproxy28.4eV diagnostic vs Heed ions, not physical W calibration or source equivalence. No e+ or ion transport yet. Actual WSL compiled successfully with Geant4 11.4.2; v1 BASELINE completed but lacked cut table; v2 subsequently completed all four settings.


Actual WSL $R/g4_electron_box_v2 COMPLETE:9216 events,72 nodes,0 energy balance failures,0 step-limit violations, v1/v2 baseline step and secondary CSV byte-identical. Effective thresholds gamma/e-/e+ all1000eV first3 settings,100eV CUT_REFINED; lowest e KE1000/1000/100/100eV, range .7/.7/.7/.01mm. Refined Edep/Wproxy / Heed ion mean15/18 within10% point estimates, exceptions3keV near exit1.424828,30keV normal1.568712,60keV near exit1.346817. 10keV near exit1.016259→1.833214→1.818473→.954620,30keV normal1.361643→1.638809→1.638809→1.568712. Full table chronology. Contained means not independent W validation, 32 Heed draws vs128 G4, no inference of statistically established bias; no settings selection by best small-sample agreement.

Actual WSL statistics COMPLETE $R/g4_electron_box_statistics_v1: refined 3keV near exit ratio1.424828 CI[1.1064,1.8658],30keV normal1.568712 [1.1220,2.1463],60keV near exit1.346817 [.8361,2.1620],10keV near exit .954620 [.6213,1.3798]. Two contained1keV center ratios also pointwise exclude1; no multiplicity correction. 30keV normal midpoint-vs-ion centroid w+.881mm/RMS w+1.410mm;60/100keV normal RMS u-1.484/-1.388mm. Point estimates, spatial intervals in local spatial.csv not supplied. Full results chronology. No physical equivalence. 
User asked distinction G4 vs Garfield: original failure mainly straight-chord Heed NewTrack applicability, not G4 inability to handle species. Published Pfeiffer et al. arXiv:1806.05880 and Geant4GarfieldDegradInterface docs recommend PAI/PAIphoton in gas plus electron-only low-energy handoff, W/Fano calibration. Existing standard EM benchmark not PAI. Next design controlled PAI/Heed benchmark, keep G4-owned non-electrons, account for boundary escape and secondaries, independent larger samples and appropriate low-energy models. No new script committed or simulation requested this turn. Claude parallel full-crossing process Done reported but no numeric results here. Frozen models untouched.

User explicitly requires cost/accuracy tradeoff. Pfeiffer Table 2: 10k 1GeV e- in1cm ArCO2 70:30, single thread Haswell, primary pairs only: Heed5.8s, G4/Heed14.7s (1.47ms/injection), G4 PAI sampled17.9s, explicit34.7s. Not a runtime forecast for native slow particles. Next PAI/Heed prototype must measure warmed CPU/wall, initialization, I/O, RSS, per-event tail cost and species/energy strata; same inputs and output policy across standard EM, PAI, hybrid and fast sources. Small matched native full-event pilot before large campaign. Provisional <=3ms/crossing average incremental primary-source target (~300 CPU-s per100k) for discussion, not measured or frozen gate. If expensive, conditional source LUT/marked-cluster approximations with explicit boundary/ownership, preserve existing fast sources and validated downstream; no new code or timings yet. Detailed protocol chronology.

## New-chat continuity
Use [PROJECT_MANIFEST.md](PROJECT_MANIFEST.md) as stable root and [NEW_CHAT_PROMPT.md](NEW_CHAT_PROMPT.md) to start continuation chats. Mandatory reading includes latest handover, chronological validation, geometry contract, thesis methods and independent review; topic-specific files and local data map in manifest. Update handover and chronology after measured steps, manifest when relevant file/artifact families or branch change. Current files over stale chat memory.

## Claude parallel downstream validation — audit COMPLETE; full-crossing microscopic vs LUT2 **PASS** (2026-12-07)
Full-crossing result (chronology 2026-12-07): all predeclared gates pass; birth ratio 1.006, UV Q100 ratio 1.007, survival +0.41 pp, PIT KS p 0.86/0.97. Surface stratum unresolved (4 electrons). Next Claude item: S0 direct ion transport vs central33 regression on these microscopic reservoirs.

### Claude parallel downstream validation (2026-12-05) — audit COMPLETE, full-crossing PREPARED, micro run pending
Actual WSL: seed/dispersion audit complete (numbers in chronology): no configuration difference; table rebuild excluded as cause; non-surface pilot excess = fluctuation (state-matched P≈0.015), combined agrees with LUT2; LUT2 cathode-surface deficit confirmed (combined 29 vs 11.9 zeros, P≈1e-6). Heed boundary pinning: 2.5% of mixed-panel reference electrons within 1 µm of a cathode vs 0.01–0.02% in the muon/hadron holdouts — likely e±/slow-particle source property, species join pending (relevant to the e± work). Full-crossing prepare complete: 120 crossings, 10,151 electrons, 4 surface, null calibration 22 powered gates (B_zvar, U_zvar underpowered), joint specificity 0.925. Next: `run --parallel 4`, then `report`.
Earlier status of this section (before execution):
Division of work agreed by the user: ChatGPT owns e±, low-energy hadrons and the remaining inexpensive hadron statistical diagnostics; Claude owns independent downstream validation (matched-start audit, full-crossing microscopic vs LUT2, historical configuration, later S0 vs central33). Do not duplicate; coordinate through this file.
- `matched_start_seed_dispersion_audit.py` (read-only) -> `$M/seed_dispersion_audit_v1`: executable/library hashes vs output times, seed recomputation, zero classes, exact pilot/continuation exchangeability with cathode-surface split, Poisson-binomial vs frozen pools, Magboltz table state per avalanche and a state-matched exchangeability test, Heed cathode-surface census and LUT2 zero fraction vs cathode distance. Preliminary (computed from existing files before the script, to be confirmed by it): same generator, disjoint seeds; pilot vs continuation all P=5.9e-4, non-surface P=9.9e-4; combined non-surface 113 vs LUT 111.6; surface starts s013/s015/s030/s045 (v0≈−2.9999 mm) reproducibly ≈40–55% zero vs pool ≈16–21% (real LUT2 boundary-layer deficit). The "200→400 eV" event is an in-process Magboltz table rebuild: pilot never rebuilt; continuation rebuilt after sample 340; continuation 51/340 vs 40/236 zeros before/after; same-state pilot s000–s027 28/112 vs continuation 51/336 — the rebuild does not explain the pilot excess.
- `FULL_CROSSING_LUT2_CRITERIA_20261205.md` (hash-locked) + `full_crossing_lut2_validation.py` prepare/run/report -> `$R/full_crossing_lut2_validation_v1`. Hadron 40/20/20 + muon 28/6/6 crossings (r000 Heed starts of the two holdouts, metadata-only hash selection), every retained electron one avalanche with the arithmetic-control executable mode `both`, seeds in (2e9,4e9] (disjoint from all earlier avalanches), exact LUT2 cell-pool predictive with randomized PIT, 2000-sample crossing birth MC, 200 LUT2 draws per crossing through frozen central33, null calibration of every gate (underpowered gates reported but excluded from verdict), side arm 1000 paired electrons mode `baseline`. Prepare runs no avalanche; it prints the electron count and CPU estimate (expect ~10^4 electrons, several CPU-hours) — discuss before `run`.
- `HISTORICAL_AVALANCHE_CONFIGURATION_20261205.md`: verified configuration and conventions, open items.
```bash
cd "$REPO" && git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/matched_start_seed_dispersion_audit.py" --tag v1
"$V" "$P/full_crossing_lut2_validation.py" prepare --central-bin "$OPT/k2a_batch_central33_100ns" --tag v1
# only after reviewing the printed electron count / CPU estimate:
# nohup "$V" "$P/full_crossing_lut2_validation.py" run --tag v1 --parallel 4 > "$R/full_crossing_lut2_validation_v1.run.log" 2>&1 &
# "$V" "$P/full_crossing_lut2_validation.py" report --central-bin "$OPT/k2a_batch_central33_100ns" --tag v1 --rtag v1
```
Next Claude item after these: S0 direct ion transport vs central33 regression (review §5) on the full-crossing microscopic reservoirs.

## Parallel PI task and remaining priorities

2026-12-07 Claude: PI strip-response sample `strip_incidence_v2` executed (native 35,802 + scan 9,450 muons, fast chain). Profiles/widths/fractions as in ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md; new finding: per-plane parallax (U/V centroid follows the track at v_eff ≈ ±0.38 mm at 7 µs, ±0.07 mm at 100 ns) — physics of the two-cathode readout, relevant to reconstruction; parallax fit rerun done (native_q2/scan_q2): v_eff U +0.36/+0.12/+0.07 mm, V −0.36/−0.12/−0.07 mm at 7000/500/100 ns, both samples agree; PI deck v22 updated.

2026-12-05 Claude: independent review `INDEPENDENT_REVIEW_20261205.md` (pilot 51/192 vs continuation 91/576 differ at p≈1e-3 with the same generator — unexplained, zero-cost seed/dispersion audit proposed; combined 4% tail not confirmatory; joint holdout under-powered for ±5%; Ar+ mobility and absolute gain are the dominant PI caveats; no new simulation required before the PI talk). PI chain extended (figures 21–26: common vs expanded population, K2A-independent selection census, five explicit fraction definitions, Geant4 Edep with optional read-only 2M reference `run_mip_chain_c33.sh edep2m`). 977 replay later run on WSL: 977/977 STRICT, zero omission, central33 = frozen K2A within 3e-5 on the 929, recovered 48 are high-charge (737 vs 282 fC); results in ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md; PI deck updated.

Claude/Codex's 977 archived nonsealed microscopic muon full-waveform analysis is reported executed in the current PI document, as summarized above. Read ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md. Bypasses empirical source and LUT2; 7us/10ns, same archived births, explicit prompt approximation, provisional amplifier not calibrated VMM. Do not duplicate Claude work; share new findings if material. K2A textbook PDF and LaTeX in prior chat artifacts; no claim stored on GitHub.
1. Immediate muon mean-response development provisionally complete; MUON_JOINT_V1 preferred opt-in, no full production freeze. Retain unresolved spatial tails, bin-dependent bias, variance and timing qualifications. Long-chord regression crossing_00036742 remains blocked.
2. Hadron domain reconnaissance, native coverage, high-statistics calibration and pooled comparison complete; candidate built and native reference/response holdout completed; read-only closeout and independent review complete; limited source checks pending, no retune; handle warnings, actual particle aliases, low-energy/curved/stopping tracks; no silent extrapolation. True Heed alternative where valid. Electron/positron model separate.
3. Independent full-crossing avalanche validation (true primary starts, microscopic vs LUT2, same conditions); independent S0 direct ion transport vs K2A for same ions, per-strip Q100/Q500/centroid/lead/reservoir convergence; separate physical and algebraic error.
4. Optimize source and LUT2 bottlenecks, not already fast K2A. Preserve numerical parity.
5. Electronics VMM3a, physical channel overlap/multiplex, shaping/threshold/noise/deadtime, occupancy, SHR/DHR efficiency/resolution. No absolute efficiency/occupancy claims yet.

## Detailed references (relative to k2a-v2)

PROJECT_MANIFEST.md — master file map; NEW_CHAT_PROMPT.md — continuation prompt; GEOMETRY_CHANGE_REVALIDATION_20261205.md — reuse/dependency and minimal migration contract; LARGE_MIXED_VALIDATION_20261203.md — chronological measured results, commands, commits and limitations; WIDE_CENTRAL_KERNEL_20261203.md — geometry and kernel validation; HADRON_STRESS_20261203.md — stress checks and S0 reservoir; NA60_VMM3A_READOUT_CONTRACT_20261202.md — readout requirements. ../primary-lut/THESIS_METHODS_20261202.md and README.md — historical extraction, LUT construction, frozen methods; ../primary-lut/GEANT4_2M_DATASET_INDEX.md — original native samples. Use actual source schemas before editing.

## Immediate next WSL command — PAI transport/cost pilot (prepared 2026-12-07)

New isolated source and runner committed: `pai-transport-benchmark/{g4_pai_box.cc,CMakeLists.txt}`, `g4_pai_box_benchmark.py` (8961646/f3447be/dec8afc5). Existing G4 refined box reproduced as a new fresh-seed diagnostic (not replay of old events), compare STANDARD, PAI, PAIphoton with identical .05mm step, .01mm range,100eV production floor and lowest e KE, same gas box and six energies/three geometries. Default 64 draws per node,1152 jobs/arm, nine serial processes (10368 events); two SUMMARY timings in opposite order and one DETAIL replay/model. Effective model/cut log gate, exact output-mode event aggregate parity, independent detailed CSV reconstruction, energy/escape and step-limit checks; process CPU/wall/RSS/disk and per-event cost strata. BeamOn includes run initialization/table build; per-event callback timings isolate transport + stepping instrumentation, excluding event row serialization and primary generation. No Heed transfer, calibrated W/Fano, e+ or slow-ion physics yet; no physics-equivalence claim. No actual WSL compilation or result yet. Next after pilot inspect cost and model behavior, then separate hybrid design with explicit energy/particle ownership. Claude owns S0 direct ion regression. Frozen models and previous raw outputs unchanged.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/geant4/bin/geant4.sh"
PB="$R/g4_pai_box_build_v1"
cmake -S "$P/pai-transport-benchmark" -B "$PB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$HOME/na6p/install/geant4" \
&& cmake --build "$PB" -j 2 \
&& "$V" "$P/g4_pai_box_benchmark.py" --bin "$PB/mwpc_g4_pai_box_v1" --tag v1 --n 64
```
Output $R/g4_pai_box_v1. See chronological notebook's latest section for design and provenance. If fails preserve outputs and send actual terminal/log; no automatic retry or relaxation.

## Latest actual WSL — PAI pilot stopped after STANDARD_s1 (2026-12-07)

Built with Geant4 11.4.2/GNU13.3, checkout26d391a. STANDARD_s1 1152 events, zero energy/step failures, callback wall mean49.0263 us, p50 13.8345, p95 191.922, p99 267.458 us, BeamOn CPU .225226s, RSS37044 KiB. Self-parity only, no independent detail/repeat yet. PAI_s1 executable completion gate passed but runner stopped at line119 actual activation not established. Preserve $R/g4_pai_box_v1 and build; no rerun until inspect:
```bash
D="$R/g4_pai_box_v1/PAI_s1"
grep -inE 'PAI|eIoni|Moller|BOX_|warning|error' "$D/run.log"
tail -n 25 "$D/run.log"
cat "$D/process_time.txt"
ls -lh "$D"
```
Need actual model name/region/energy bounds, not merely requested flag. No PAI timing or accounting verdict yet. User wants alternatives: first cheap G4 electronic Edep-conditioned yield/step spatial surrogate (no duplicate daughter generation), then offline correlated low-energy electron degradation library if needed, full PAI+Heed as a reference rather than necessarily production. Direct strip response surrogate only if later downstream cost dominates. Details and caveats in latest chronological entry. No production model changes, no new run requested beyond log inspection.

## Latest WSL evidence and next command — explicit PAI retry (2026-12-07)

PAI_s1 actual log confirms automatic activation failed: e- eIoni final table only MollerBhabha; no PAI registration despite ActivatePAI for 1 regions. 1152 events completed with nominal cut settings, BeamOn CPU .22633s, process wall .27s, RSS36928 KiB; not PAI measurements. Exact automatic-registration cause not isolated. New commits e9ac192/cd23681 explicitly configure e- eIoni using G4EmConfigurator with PAI (or PAIPhot) as both loss and fluctuation model, 110eV–100TeV, and require effective model ranges in built electron/positron tables, exact v1 jobs replay and STANDARD prior physics parity. Same gas world/step/cuts, separate build and output. Code not compiled/run yet. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/geant4/bin/geant4.sh"
PB="$R/g4_pai_box_build_v2"
cmake -S "$P/pai-transport-benchmark" -B "$PB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$HOME/na6p/install/geant4" \
&& cmake --build "$PB" -j 2 \
&& "$V" "$P/g4_pai_box_benchmark.py" --bin "$PB/mwpc_g4_pai_box_v1" --tag v2 --replay-tag v1 --n 64
```
If a gate fails, inspect actual logs; preserve v1/v2. No frozen changes. Next physics priority remains Edep-conditioned surrogate feasibility and cost; PAI is comparative reference, not predetermined production choice.

## Latest actual WSL — PAI model activation PASS, recovery prepared (2026-12-07)

Explicit v2 compiled and six runs audited (STANDARD/PAI/PAIphoton s1,d1,1152 events each): actual model tables verified, zero balance or step-limit failures, exact prior STANDARD v1 replay and same-model SUMMARY/DETAIL physics parity, detailed CSV aggregate reconstruction passed. Summary mean event callback wall 51.531/68.320/69.472 us (+32.6/+34.8% PAI overhead), BeamOn CPU .226843/.248037/.250884 s; detailed logging factors7.37/6.63/6.42. Full detector, hybrid Heed and source accuracy not measured. Runner stopped on first reversed repeat PAIphoton_s2 at process resource timing gate, no complete report. Root cause of resource text missing/malformed not yet verified. Preserve all original runs. New recovery script 7419344 revalidates six original run hashes/gates, records partial resource text, repeats only three SUMMARY arms with same v2 binary/jobs and Linux wait4 instead of GNU time text parser. No rebuild or change of physics. Outputs $R/g4_pai_box_v2_recovery_v1, including node energy/secondary comparisons; no new independent physics draws. Code prepared, not executed yet.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/geant4/bin/geant4.sh"
"$V" "$P/g4_pai_box_recover.py" --bin "$R/g4_pai_box_build_v2/mwpc_g4_pai_box_v1" --tag v1
```
Next assess yield/placement simplification ladder A0 centroid, A1 step distribution, A2 calibrated local spread, vs microscopic Heed (reference still statistically limited). Edep/28.4eV not calibrated ion counts; preserve frozen avalanche/response, do not duplicate particle ownership. Chronology has exact timings.

## Next source experiment — deposition-driven feasibility screen (prepared 2026-12-07)

No PAI recovery result supplied yet. New edep_source_screen.py (236757b) uses six audited v2 arms (64 G4/node/model) and independent archived Heed delta reference (32/node), no dependency on completion of timing repeat. Hash and detail/retention gates, compare expected electron mass (Edep-NIEL)/28.4eV, not calibrated yield. A0 whole-event centroid, A1 uniform step segments (32-point midpoint quadrature, compare 8), midpoint and endpoint controls. Apply virtual wire/gas cuts; compare retained Heed counts, pooled/within-event spatial moments, bootstrap CIs, projected wire/U/V bin distributions and time. Source coordinate proxies not actual strip signals, no Fano/integer sampling, no production claim or fit. No new transport or avalanche. Run:
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/edep_source_screen.py"
```
Outputs $R/edep_source_screen_v1, details chronology. After screen decide whether A1 can proceed to explicit yield sampling and matched downstream LUT2/K2A, or needs A2 spread calibration; keep independent training/validation. PAI recovery command above remains pending and separate. All frozen models preserved.

## Latest WSL — deposition source screen complete, fresh midpoint panel prepared (2026-12-07)

Actual $R/edep_source_screen_v1 completed. A1 mean normalized nearest-wire TV PAI .0328, PAIphoton .0355, STANDARD .0415 vs A0 .0720/.0773/.0856; midpoint matches A1 pooled projections to ~.0001 in node mean, no downstream equivalence yet. A1 mean absolute yield ratio deviations from rounded terminal results 14.12/8.28/7.99%, within10% 9/14/15 nodes of18; no model selection with only32 Heed draws/node. Residual spatial spread discrepancies substantial at certain high energies; full containment agreement depends on W proxy. Keep fixed midpoint placement and W=28.4 eV as diagnostic, not tune. New edep_source_holdout.py (df0e8e5) uses same verified binaries, fresh 512 G4/model and Heed draws/node x18, no new avalanche, pointwise bootstrap4000 and exploratory mean-yield equivalence screen ±10% (CI entirely inside). Heed warnings fail closed, retain raw artifacts. No new results yet. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/geant4/bin/geant4.sh"
source "$HOME/na6p/install/root/bin/thisroot.sh"
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"
"$V" "$P/edep_source_holdout.py" \
 --g4-bin "$R/g4_pai_box_build_v2/mwpc_g4_pai_box_v1" \
 --heed-bin "$R/electron_domain_probe_build_v1/mwpc_heed_delta_electron_probe_v1" --n 512
```
Outputs $R/edep_source_holdout_v1. Next choose source strategy after higher-statistics results; no fitting to holdout; integer yield and downstream validation separate. PAI timing recovery still pending, independent. Frozen models unchanged.

## Latest WSL — independent midpoint panel complete; tail audit prepared (2026-12-07)

All 36,864 injections completed; each G4 model9216 and Heed9216, all numerical/API gates passed. Fixed midpoint W28.4 proxy, no fit. Mean absolute yield deviations STANDARD/PAI/PAIphoton 8.40/9.61/11.11%; exploratory pointwise equivalence CI entirely within ±10% 8/8/9 of18; outside1/1/2. Seven low-energy nodes (1keV all,3 and10keV central) pass all models. 3keV near exit confirmed +20.1/+21.2/+19.2% (all CIs entirely >1.1), 30keV normal PAIphoton +35.1% also outside. 30keV near exit ~half Heed mean but wide uncertainty; no demonstrated PAI superiority; slight PAI spatial advantage. Prefer STANDARD as minimal candidate only, not frozen. Detailed ratios and limitations in chronology. New read-only edep_source_tail_audit.py (0c30f6d) compares old/new Heed tails, retained vs reported electron/ion counts, exact capped/excess mean difference, G4 escape/containment and terminal step deposit, bootstrap intervals. No new transport, no Heed energy ledger, no causal claims.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/edep_source_tail_audit.py"
```
Output $R/edep_source_tail_audit_v1, script not executed. Next choose targeted boundary physics investigation and downstream integer-source pilot within supported regime. PAI timing recovery pending separately. Frozen models untouched.

## Latest WSL — tail diagnostic complete, exact LUT2 birth screen prepared (2026-12-07)

Actual tail audit completed. 30keV near exit Heed median4,max1071 (one event26.76% total), top5 share55.52%, yield-weighted effective count7.32 of512; old mean3.75/new7.816, large discrepancy rare-tail dominated, not a demonstrated transport bias. 3keV near exit STANDARD mean67.2225 vs55.9902, capped at20 difference−.5703, excess+11.8026 (both pointwise CIs exclude0); all three models overestimate upper contribution, not global W fix. 60/100keV near exit G4 STANDARD top5 shares34.12/47.43% vs Heed8.02/8.91%, mean agreement hides tail disagreement. Heed e-minus-ion mean1 in fully contained low-energy nodes, decreases with escape; no incident-electron event identity or energy ledger. Terminal G4 step Edep includes continuous loss; not just sub-cut residual. Detailed numbers in chronology. New edep_lut2_birth_screen.py (a083876) computes exact independent-avalanche conditional moments from frozen cell pools for all18 nodes, STANDARD midpoint vs retained Heed, count law rounding/binomial approximately F=.2/Poisson sensitivity, no fit or random avalanches. Bootstrap birth mean ratio, count/birth variances, zero-birth probability and surface-start fraction; no K2A yet. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/edep_lut2_birth_screen.py"
```
Output $R/edep_lut2_birth_screen_v1; script not executed. Next sampled K2A response pilot after examining expected birth and variance. Boundary physics remains separate unresolved, no global W retune, no frozen changes. PAI timing recovery pending.

## Latest WSL — exact birth screen complete, sampled low-energy K2A pilot prepared (2026-12-07)

Actual $R/edep_lut2_birth_screen_v1 complete. Seven previously identified low-energy nodes (1keV all,3/10keV central) expected birth ratios .987737–.999686, all pointwise 95% CIs within ±1.9%; binomial F~.2 birth variance ratios .9520–1.1387, six of seven within5% by point estimates. Rounding underdispersed and Poisson overdispersed in contained low-energy cases. High-energy birth variance ratios up to26.93; near-exit zero birth probabilities binomial vs Heed at30/60/100keV .22907/.00598, .43774/.05584, .58004/.15026. Do not extend candidate to escaping/high-energy configurations; no global Fano tuning. Detailed measured numbers and limitations in chronology. New edep_k2a_low_energy.py (efafb23): 256 hash-selected existing source draws per arm per seven nodes, fresh binomial/mark and LUT2 randomness, 3584 response rows. Same synthetic frame, frozen LUT2 and central33, summed U/V/UV ion Q100, wire count and cloud timing diagnostics; no actual strip multiplicity or electronics. Not a fresh source holdout. Retain blocked responses as unknown, pointwise bootstrap mean/variance, no acceptance/freeze.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/edep_k2a_low_energy.py" --central-bin "$R/k2a_sparse_build_v1/k2a_batch_central33_100ns" --n 256
```
Output $R/edep_k2a_low_energy_v1. Script not executed. Next evaluate response and decide fresh geometry/domain validation vs transport boundary investigation; PAI recovery remains pending. Frozen artifacts unchanged.

## Latest WSL — low-energy sampled K2A complete; independent off-grid panel prepared (2026-12-07)

Actual $R/edep_k2a_low_energy_v1 complete, all3584 usable. UV Q100 ratios .979267/.995127/.964055 (1keV parallel/normal/near exit),1.015439/.991292 (3keV central),1.014345/.997814 (10keV central); all within3.6%, five of seven pointwise CIs entirely within ±5%. 10keV parallel wire count .906818 CI[.8612975,.9529412], significant spatial discrepancy, 3keV normal UV variance ratio .782664 point only, interval in local comparison.csv. All14 MC z within2. T_AFTER_WINDOW informational only (actual evaluator header inspected), 29 candidate and30 Heed, not blocked. Reused source data, no independent source confirmation, no actual strip/electronics. New edep_offgrid_domain.py (e28b27d) freezes candidate and tests 12 new 2/5/8keV energy/angle/depth nodes plus three fresh-seed controls (1keV near exit,3keV normal,10keV parallel), 256/source/node, 7680 fresh injections and response rows. No fitting; verified binaries, source seed census, numerical/API and frozen model hashes, exact birth and sampled response, pointwise mean ±5% and variance [.8,1.25] exploratory screens. Prints prior variance intervals. No continuous domain or native acceptance.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/geant4/bin/geant4.sh"
source "$HOME/na6p/install/root/bin/thisroot.sh"
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"
"$V" "$P/edep_offgrid_domain.py" \
 --g4-bin "$R/g4_pai_box_build_v2/mwpc_g4_pai_box_v1" \
 --heed-bin "$R/electron_domain_probe_build_v1/mwpc_heed_delta_electron_probe_v1" \
 --central-bin "$R/k2a_sparse_build_v1/k2a_batch_central33_100ns" --n 256
```
Output $R/edep_offgrid_domain_v1. Script not executed. Next decide supported regime and additional spatial/transport correction from fresh data; native integration/ownership remains unresolved. Frozen models unchanged; PAI timing recovery pending separately.

## Latest WSL — fresh off-grid response complete; exact wire diagnostic prepared (2026-12-07)

Actual $R/edep_offgrid_domain_v1 complete, 7680 fresh injections/response rows, all usable. Mean Q100 pointwise CIs entirely within ±5% 10/15; wholly outside2/15 (5/8keV edge outward ratios1.195310/1.337943); 3 inconclusive. No variance CI wholly within [.8,1.25], none wholly outside either; variance equivalence unresolved. Prior3keV normal variance deficit not replicated on fresh control. Multiwire probabilities at8keV center/midgap and10keV parallel candidate .273438/.292969/.5625 vs Heed .371094/.398438/.777344; ratio CIs exclude unity, reproducible 26–28% relative deficit. All usable; one candidate R_EFF_ABOVE_GRID, prior bounded omission gate passed but exact omitted value not printed. Off-main charge on single-wire events has floating-point cancellation artifacts in old ledger; don't interpret. Detailed numerical results in chronology. New edep_wire_diagnostic.py (b2cd399) computes exact conditional nearest-wire and actual LUT2 wire-set occupancy via fixed-mark products / binomial PGF; compares source and avalanche occupancy and exact moments, sampled MC z. Development-only u-spread sensitivity sigma .05/.10/.20mm on three previously inspected nodes (mass preserved); no fitting or new validation. Recompute off-main charge from actual non-main wires, inspect moment hashes and omission row. No new simulations.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/edep_wire_diagnostic.py"
```
Output $R/edep_wire_diagnostic_v1, script prepared not executed. Next decide whether broadening can help, and separately test alternate low-energy transport on boundary configurations; no global W/Fano retuning or production acceptance. Native ownership, e+, slow hadrons, strip thresholds unresolved. PAI timing recovery pending. Frozen models unchanged.

## Latest WSL — exact wire diagnostic complete; independent review requested (2026-12-07)

Actual $R/edep_wire_diagnostic_v1 complete. Exact nearest-wire probability candidate vs Heed at8keV center/midgap,10keV parallel .183560/.296875,.109347/.214844,.488281/.699219; actual LUT2 multiwire .273302/.376836,.283296/.401583,.557605/.769816. All three difference CIs exclude zero at source and avalanche level, sample MC z consistent, discrepancy precedes avalanches. u-only spread sigma50/100/200um increases multiwire probability, brackets Heed at all3, birth ratios within .34%, no rejected mass; development sensitivity only, not calibrated physical correction. Corrected off-main ratios .572586/.495889/.712719 at those three nodes, plus .292167 at8keV edge in (all four pointwise CIs exclude1). Tiny ~1e-14 single-wire probabilities are roundoff, not physical. One bounded omission .00016fC of1654.816308fC (~9.67e-8), passed. Detailed actual results in chronology. User asks to consult Claude; review requested before selecting next physical model. No new experiment in this turn; do not fit W/Fano or sigma to already examined panel and claim validation. Ask independent review of source physics, transport and spatial discrepancy, alternative low-energy EM vs degradation library vs justified local correction, practical discriminating test and native domain/ownership. Avoid overlap with PI and S0 work. Frozen models unchanged; timing recovery pending separately.

## Independent electron-source review delivered (Claude, 2026-12-07)

INDEPENDENT_ELECTRON_SOURCE_REVIEW_20261207.md (read-only; installed Heed/Geant4/TrackDegrade sources inspected on WSL). Main points: the Edep→N conversion step is sound; every significant discrepancy is transport/geometry. Heed TransportDeltaElectron is a continuous-slowing-down transport with no energy-loss straggling, no knock-on secondaries and I_eff = 15.8·Z̄ ≈ 190 eV (vs ≈147 eV Bragg/NIST, to verify) — not a suitable referee for boundary escape, lateral reach or thin-layer zero probability (60–100 keV zero-birth 0.58 vs 0.15 is likely a Heed defect). No physical carrier for 50–200 µm broadening; do not adopt. Two-model comparison cannot decide; third references available: Geant4 SS-DPWA / GS error-free (opt4) and installed Garfield++ TrackDegrade (collision-by-collision Degrade; protected TransportDeltaElectron needs a derived class). Neither box reference has the real cathode materials (17 µm Cu / FR4 faces). Recommended order: P0 zero-cost audits (native weighting of discrepant classes, δ-ray double counting vs Heed-calibrated fast sources, strip-level relevance of multiwire deficit, stopping-power/range table), then P1 Geant4 2×2 msc × ionisation factorial on the existing box, P2 TrackDegrade reference with predeclared decision rules, P3 native-implementable inline step source and cost; library only if these fail. No code, simulation or frozen-model change.

## Post-review next step — P0a/P0b native archive audits (2026-12-08)

Claude's full electron-source review read and adopted as research roadmap, not physical validation. Suspend empirical transverse broadening. New native_electron_ownership.py and native_source_vertex_audit.C (latest source commits f3180c5/888c7ff) prepare read-only native crossing entrance KE/direction/nominal boundary exposure and direct electron daughter candidate Edep, with actual archived gas geometry vertex navigation and raw creator-process census. Separate e-/e+, all and historical UNKNOWN, full crossing Edep not local instantaneous step energy, separate step endpoint bands. Parent same-chamber fast proxy (muon/supported hadron, bg .5–250), historical source labels/status separately; no actual double-counting proof, creator enum interpretation, descendant closure or exclusion rule. See chronology for gates and limitations. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/root/bin/thisroot.sh"
"$V" "$P/native_electron_ownership.py"
```
Output $R/native_electron_ownership_v1, not executed. Next P0c per-strip existing moment replay, P0d stopping-power/range, P1 scattering×ionisation factorial, P2 Degrade arbitration, P3 native implementation/cost. Frozen artifacts untouched. PAI timing recovery pending independently.

## P0a/P0b complete; P0c strip replay prepared (2026-12-08)

Actual native_electron_ownership_v1 complete (checkout70c1632), all identity/vertex gates passed. UNKNOWN e± Edep entrance1–10keV45.125506%, 2–10keV near outward1.079615%, 8–10keV interior3.044999%, >=30keV near tangent10.583248%, higher-to-below10keV endpoint transition20.877319%. Not instantaneous Edep or occupancy. 12799 e± crossings born in same gas (35.217466% all e± Edep,66.296682% UNKNOWN). Direct fast-parent candidate4469 crossings/14.64028MeV (13.146562% all e±,24.749754% UNKNOWN Edep); 4468 code9 delta rays and one code4 decay per public VMC enum, installed header to verify. 4461 UNKNOWN candidate crossings/14.63287MeV. Potential overlap not proven double counting; parent source spectrum/cuts, escape/reentry and descendant ownership must be reconciled before integration, no automatic exclusion. Details in chronology. P0c new edep_strip_replay.cc (8766d50) and edep_strip_replay.py (c635bcb) replay all archived off-grid cloud moments with same central33 100ns configuration; compile standalone driver in fresh output. Exact statuses/census and signed Q100 parity gates, absolute per-strip ion output, conditional positive-charge centroid/RMS width/nonleading fraction, signed and negative charge accounting, pooled profile TV, pointwise bootstrap differences. No new stochastic draws, no PI code edits or detector acceptance. Fixed synthetic strip phase, no prompt/shaping/threshold. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/edep_strip_replay.py"
```
Output $R/edep_strip_replay_v1, driver/script prepared not compiled or executed on WSL. Next P0d direct stopping power/range, then P1/P2 and ownership design; all frozen artifacts unchanged, PAI timing recovery separate pending.

## P0c complete; P0d first stage prepared (2026-12-08)

Actual edep_strip_replay_v1 complete, checkout6375f4f, all endpoint and omission differences exactly0, positive charge total1460312.1151429173fC, negative0, all15360 plane/event rows positive. Pooled normalized strip-profile TV .000038–.010542 across30 node/plane combinations; 8keV center/midgap,10keV parallel multiwire deficits ~27–29% shrink to profile TV <=1.055%. Largest width difference -3.884um (10keV parallel U), nonleading fraction -.002536. Mean signed centroid differences all pointwise CIs include0, largest mean absolute centroid difference -44.981um at10keV parallel U CI[-82.644,-6.956]um. Not reconstruction resolution, fixed phase, ion-only Q100, same archived samples; no strip equivalence claim or acceptance. Deprioritize artificial u broadening, boundary physics/ownership more urgent. Chronology contains detailed values.
P0d first stage prepared electron_stopping_table.py (b8dea01), stopping-power-benchmark/ (941a376,34f9bcb). Deterministic G4 11.4.2 OPT0/OPT4 same gas and cuts, CSDA and restricted range, separate unrestricted collisional/radiative and restricted table loss, actual I/density/cuts and effective model logs. One neutral geantino per arm to initialize run, no electron transport. Bragg log estimate NIST component I and hypothesized Heed I=189.6eV, not actual Heed eLoss or ESTAR numerical results yet. Optional local --heed-src excerpts and hashes, verify installed formula and actual model names before interpreting. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
source "$HOME/na6p/install/geant4/bin/geant4.sh"
G4CFG="$(find "$HOME/na6p/install/geant4" -name Geant4Config.cmake -print -quit)"
"$V" "$P/electron_stopping_table.py" --geant4-dir "$(dirname "$G4CFG")"
```
Optional --heed-src actual Garfield++ source checkout; output $R/electron_stopping_table_v1, not compiled/executed. Finish Heed/ESTAR comparison next, then P1/P2; explicit ownership before integration. No frozen changes.

## P0d Geant4 tables complete; exact Heed comparison pending (2026-12-08)

Actual electron_stopping_table_v1 complete, checkout7174e46. Both constructors rho=.0017113323634316432g/cm3, I=146.4767259946801eV; elemental Bragg log146.4763335eV, molecular143.1046824eV, Heed189.6eV only hypothesis. Actual e- logs confirm OPT0 MollerBhabha/Urban (UseSafety .04 Skin1), OPT4 PenIoni up to100keV, MollerBhabha fallback and GS (SafetyPlus .08 Skin3). OPT4/OPT0 unrestricted collision stopping ratios at1/2/3/5/8/10keV 1.070389/1.033053/1.018188/1.006181/1.002036/1.002319; CSDA ratios .880507/.927925/.950266/.972013/.985738/.989512. Full measured table in chronology. 5–10keV stopping difference small, but not a guarantee of small escape difference. Option constructors vary other settings and table discretization; no causal isolation, no trajectories. 
Next recover exact WSL Heed source, no G4 rerun:
```bash
HCS="$(find "$HOME/na6p/src" -type f -name HeedDeltaElectronCS.cpp -print -quit)"
if [[ -n "$HCS" ]]; then
  HS="$(dirname "$(dirname "$(dirname "$HCS")")")"
  for f in "$HCS" "$HS/wcpplib/ioniz/e_cont_enloss.cpp" "$HS/wcpplib/ioniz/e_cont_enloss.h"; do
    echo "=== $f ==="; sha256sum "$f"; cat "$f"
  done
  grep -n -E 'Z_mean|Zmean|mean_Z|Z_mean' "$HS/wcpplib/matter/"{MatterDef,GasDef}.{h,cpp} || true
else
  echo "Heed source checkout not found under ~/na6p/src"
fi
```
Verify source corresponds to installed library; exact energy loss table/interpolation/units and low-energy behavior before Heed comparison. ESTAR numerical component stopping data still pending; do not average component ranges. Then P1 fixed scattering×ionisation factorial and P2 Degrade reference. No new transport or frozen changes.

## Raw Heed stopping-law comparison — source recovered, matched-I control (2026-12-08)

Actual supplied local source confirms delta constructor I_eff=15.8eV*Z_mean (NOT separate MatterDef 12eV formula), unrestricted relativistic electron e_cont_enloss at energy mesh centers and low-energy beta*eLoss linear correction. Source hashes in chronology and new heed_raw_stopping.py (a88b370). Assistant-executed matched-material raw formula at ideal Ar/CO2 70:30 atom Zbar12, ZA .4664009153mol/g, G4 density, I189.6 gives raw/OPT0 ratios .875509/.906657/.918559/.929812/.937705/.940853 at1/2/3/5/8/10keV, .952540/.957711/.960822 at30/60/100keV. Substituting G4 I146.476726eV into exact raw formula gives ratio ~.999999 at all nodes; adopted I explains raw difference under matched-material assumptions. Not actual Heed runtime table or validation; mesh correction, interpolation, density/atom weighting and source-to-installed-library provenance still need verification. Raw partial path integral from1keV only; no inferred full CSDA or projected range. ESTAR numeric comparison pending (legacy Ar-only mirror insufficient).
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/heed_raw_stopping.py" --garfield-src "$HOME/na6p/src/garfieldpp"
```
Output $R/heed_raw_stopping_v1/{comparison.csv,mesh_source_evidence.txt,summary.json}. Please provide terminal output AND mesh_source_evidence.txt. Script prepared, not WSL-executed; verifies old outputs and exact supplied source hashes, independent quadrature convergence and matched-I control, extracts local source mesh/material/interpolation evidence without modifying checkout. Next finish effective Heed table, then P1/P2. Frozen models unchanged.

## P0d raw WSL confirmation, corrected mesh reconstructed; P1 pilot prepared (2026-12-08)

WSL heed_raw_stopping_v1 succeeded, exact prior printed numbers, matched-I ratio .999999, source hashes/quadrature passed. Source evidence: TrackHeed default mesh2eV–200keV,200 log intervals/arithmetic centers, actual probe no override; HeedDeltaElectron linear interpolation/extrapolation, starting-energy loss, max(.1E,50eV) step loss, scattering at >=500eV. GasDef atom weights molecule number fraction times multiplicity, ideal gas density; AtomMixDef candidate files missing (declared via AtomDef.h). Actual library material/constant values not directly dumped. Assistant reconstructed corrected table at matched material: derivative index122, last changed center2059.253725eV, anchor2181.272179eV. Integral inverse interpolant to zero at1/2/3/5/8/10/30/100keV .05581359/.16246898/.30755349/.70187129/1.53106173/2.23049983/14.7215126/115.720017mm; relative OPT0 -1.20/+6.47/+7.85/+7.96/+7.44/+7.12/+5.67/+4.65%. Continuous proxy not discrete transport/projected range. ESTAR independent numeric reference and actual runtime material/table dump pending; no physical validation. 
New heed_effective_stopping.py (9b5f77f) reproduces local corrected mesh. P1 pilot electron_factorial.py (9a5b85d) and electron-factorial/ (837412e,291349c): common standard physics; only e- Urban vs pure DPWA SS and MollerBhabha vs added PenIoni <100keV. Same box/cuts/fluorescence defaults, independent arm seeds, eight review nodes, 64 per arm/node =2048 fresh G4 events; archived Heed comparison and exact frozen LUT2 occupancy/birth, no new avalanches. Check actual process inventory, eIoni logs, DPWA log and scattering steps, detailed energy/step audit; evaluate timing and storage before n512 fresh panel. No fit or setting selection on pilot. 
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/heed_effective_stopping.py" --garfield-src "$HOME/na6p/src/garfieldpp"
source "$HOME/na6p/install/geant4/bin/geant4.sh"
G4CFG="$(find "$HOME/na6p/install/geant4" -name Geant4Config.cmake -print -quit)"
"$V" "$P/electron_factorial.py" --geant4-dir "$(dirname "$G4CFG")" --n 64 --tag pilot_v1
```
Outputs $R/heed_effective_stopping_v1 and $R/electron_factorial_pilot_v1, not WSL executed or driver compiled. Preserve failed outputs, inspect logs; n512 only after feasibility. P2 Degrade, P2b thin layer, ownership design and native integration pending; no frozen changes. PAI recovery separate.

## P0d effective-table WSL confirmation; P1 pilot interrupted (2026-12-08)

User terminal from checkout af5bc31 confirms heed_effective_stopping_v1 completed. Correction index122, last modified center2059.25372517729eV, anchor2181.2721794792533eV. WSL reproduces prior assistant calculation to printed precision: corrected stopping powers at1/2/3/5/8/10keV 11725.885934/7898.302919/6131.455454/4346.388768/3113.729868/2647.588327eV/mm; continuous path/OPT0 CSDA ratios .988021/1.064665/1.078506/1.079628/1.074363/1.071204. At100/200/300/500/750eV ratios .265973/.496396/.657156/.832223/.933945; these are different low-energy extrapolations/threshold conventions, not measured transport. 30/60/100keV ratios1.056692/1.050108/1.046524. Local output $R/heed_effective_stopping_v1/{summary.json,mesh.csv,comparison.csv}; exact local output hashes not provided in terminal. Matched-material source reconstruction, not runtime dump or experimental validation.

P1 $R/electron_factorial_pilot_v1 compiled successfully, URBAN_MB PASS512 events,15809 detailed steps, beam CPU .313315s (~.612ms/injection including detailed output). URBAN_PEN subprocess failed before verification (electron_factorial.py line113, RuntimeError: transport failed URBAN_PEN); exact return code and Geant4 diagnostic not supplied, see URBAN_PEN/{run.log,process_time.json}. SS_MB/SS_PEN not executed; no final factorial summary or physics comparison. Preserve completed baseline and failed raw outputs. User proposes independent Claude consultation; request local inspection of exact log, Geant411.4.2 Penelope initialization/model precedence/energy ranges and pure DPWA registration, common nonfactor settings and effective activation gates; verify whether minimal fresh recovery can reuse exact sealed baseline and planned remaining-arm seeds. No model changes or automatic rerun before root cause, no frozen changes. Ask Claude to independently check source-equivalent Heed correction and prioritize P2 Degrade/ownership without duplicating PI/S0. ESTAR and runtime material dump remain pending.

## Independent P1/P0d review delivered (Claude, 2026-12-08) — for ChatGPT

INDEPENDENT_P1_FACTORIAL_REVIEW_20261208.md (read-only; no frozen, factorial or run changes; nothing launched). Findings:
1. URBAN_PEN rc -11 = SIGSEGV at first transported step: PenIoni added by `ion->AddEmModel(0,p)` in ConstructProcess while eIoni fluctModel is still null (G4eIonisation creates it later in PreparePhysicsTable, attaches only to MollerBhabha); G4VEnergyLossProcess::AlongStepDoIt dereferences `GetModelOfFluctuations()` without null check. Fix in a NEW versioned binary, all arms: `fl=G4EmStandUtil::ModelOfFluctuations(); ion->SetFluctModel(fl); ion->AddEmModel(0,p);` (option4 recipe). MB arms then physically unchanged -> expect byte-identical URBAN_MB for same seeds.
2. Penelope registration otherwise correct; effective table PenIoni 0-100keV, MollerBhabha 100keV-100TeV retained. Shell data safe with fluorescence off (OscillatorManager initialises transition manager). PEN arms are not option4 replicas by design; G4Material I override may not reach Penelope.
3. DPWA pure SS registration matches G4EmBuilder SS path; scp correction correct with condensed ionisation, same cut all arms; arms differ only in the two intended branches; no duplicated Coulomb/msc. Smoke-test SS step counts (expect 10-30x URBAN rows) before n64.
4. heed_effective_stopping reproduced independently to 2e-13 (new numpy-only independent_heed_stopping_check.py, not yet run on WSL). Correction index convention immaterial (<=1.3e-5). Density/material match. The +7-8% 3-10keV CSDA difference is entirely I_eff (189.6 vs 146.5 eV: +7.5..+10.6%), partly offset by mesh/correction/G4 threshold (-0.4..-2.5%). Heed discrete start-energy stepping adds up to +3.3..+3.7% (upper bound) -> Heed path up to +10..12% vs G4. Sub-keV ratios not interpretable. Correction anchor 2.18keV (corrects Claude 12-07 review wording).
5. Priority: (a) P1 v2 now: fix, decoded signal, `--seed-namespace` (seed currently includes output tag!) with v1 namespace, smoke tests, URBAN_MB parity, 4-arm n64, plus diagnostic control URBAN_MB with gas I=189.6eV (not a candidate setting; not valid for PEN). (b) Ownership design + cheap gates before TrackDegrade (P0b overlap potential > P0c strip-shape effects). (c) TrackDegrade targeted by P1 outcome.
6. Ownership: per-step owner by track type and pre-step state; fast-parent Heed source RESTRICTED to transfers < T_c (actual gas e- production threshold, read from couple table; recommend explicit ~1keV gas cut, negligible CPU); every explicit G4 e+- owned by electron source on every step and visit; per-track energy ledger; HeedChamber = full chamber gas volume. Gates G1 exclusivity, G2 ledger, G3 birth-spectrum overlap closure, G4 restricted+explicit=unrestricted, G5 threshold invariance (1 vs 3keV), G6 census vs P0b. 24.75% is an upper estimate, not measured overlap.
Requested from ChatGPT/user: implement P1 v2 per §1/§5 as new files and tag; read native gas couple table thresholds; run `"$V" "$P/independent_heed_stopping_check.py"` (writes $R/independent_heed_stopping_check_v1).

### Addendum 2026-12-09 (Claude)
Bridge restored; installed HeedDeltaElectronCS.cpp and HeedDeltaElectron.cpp re-read. Correction convention (n_deriv_min = start of steepest forward segment, replace ne < n_deriv_min-1, anchor n_deriv_min-1) exactly matches heed_effective_stopping.py. Delta step = min(energy cap max(0.1E,50eV)/dEdx(E_start), low-angle msc length, sampled high-angle path); loss = min(step*dEdx(E_start),E). Discrete-path +3.3..3.7% therefore confirmed as an upper bound. Review document §8 updated.

### independent_heed_stopping_check_v1 — actual WSL COMPLETE (2026-12-09)
User ran independent_heed_stopping_check.py (sha 87a3cc00...) on sealed inputs; all input hash gates passed. Max relative difference vs heed_effective_stopping_v1 path 1.62e-13; ideal-gas density ratio 1.00000000002; correction index 122 (G4-I 117), anchor 2181.27 eV. 3/5/8/10 keV: Heed/OPT0 1.0785/1.0796/1.0744/1.0712 = I part 1.1064/1.0919/1.0800/1.0751 x mesh/correction/threshold part .9748/.9888/.9948/.9964; anchor-convention ratio >= .999987; discrete/continuous upper bound 1.0335/1.0345/1.0360/1.0367 (Heed/OPT0 upper 1.1146/1.1169/1.1131/1.1105); molecular-Bragg I/G4 I path .9912/.9924/.9933/.9937. Output $R/independent_heed_stopping_check_v1/{summary.json,decomposition.csv} (decomposition sha 6d5bc811...). Desk check only, no transport.

## P1 v2 gated recovery and exclusive-source ownership proposal — prepared 2026-12-09

Read current manifest, handover, Claude INDEPENDENT_P1_FACTORIAL_REVIEW_20261208.md, latest chronology and geometry contract; inspected immutable v1 driver (blob656210c0a94c6ba2bd46c3aa8680fb21eb54531b), v1 runner, actual native runner/chamber/step schema, Heed cluster exporter, joint source domains. Accept null-fluctuation diagnosis, DPWA/MB/Penelope factor isolation, independently confirmed P0d decomposition and priorities. Qualifications before coding: g4_events.csv contains nondeterministic measured wall_ms/cpu_ms so exact physical-byte parity excludes ONLY these fields, full steps/secondaries byte parity required; material I override may affect range/step selection as well as stopping; Heed transfer omega differs from G4 delta kinetic T, binding/relaxation not free; native transport energy ledger separate from independently sampled response ledger; positron annihilation/rest masses/external work must not be forced into kinetic-only closure. P0b potential overlap not measured double count.

New electron-factorial-v2/g4_electron_factorial_v2.cc (34ba321), CMakeLists.txt (c45fd34), electron_factorial_v2.py (6f45dba,e7d5a7d). V1 source and outputs untouched. Common G4EmStandUtil::ModelOfFluctuations and SetFluctModel before Penelope registration in every arm, same settings and event schema. URBAN_MB_I1896 fifth diagnostic only: SetMeanExcitationEnergy(189.6eV) during material construction, verify runtime printed I and same converted cuts, no Penelope override. No fitting. Seed namespace defaults to tag; explicit pilot_v1 uses original 64 draws/node, original arm/node/rep ordering and named archive collision set; exclude v1 itself from collision walk during exact replay, hash all eight v1 jobs CSV/TXT against sealed plan. Fifth-arm seeds allocated after original arms. Other namespaces avoid archived factorial and smoke seeds. V1 progress and completed raw output hashes verified. Preflight identical archived Heed nodes and reference hashes, frozen LUT/kernel integrity. Fresh output tag refuses existing path. Smoke 1 event/node/arm (5x8=40, disjoint smoke seeds) validates process inventory, actual model bounds and I, e- no msc prep in SS (other particles still have msc), DPWA logs and CoulombScat steps, cut/energy/step/secondary audits. Extrapolate DETAIL row and byte counts, SS/Urban ratios, require free disk >=3x estimate+1GiB. Then rerun baseline from original seeds, compare full step and secondary byte hashes and event physical decimal-string bytes excluding exactly timing columns, save baseline_parity.json even on mismatch; halt on failure. No v1 output splicing. Only after gates, finish four-arm n64 (2048 total including baseline replay, not extra baseline run) and I control n64 (512), exact LUT2 occupancy/response moments and pointwise independent bootstrap contrasts including separate I effect; control excluded from factorial contrasts. Preserve output and print negative signal names and last60 log lines on failed run. Full DETAIL timing includes I/O; disk estimate heuristic, not bound. Not compiled or executed in WSL; no result yet. P1 v1 baseline remains 512 events,15809 steps,.313315s beam CPU; Penelope SIGSEGV; SS unrun. No n512 authorized yet.

Ownership document EXCLUSIVE_SOURCE_OWNERSHIP_DESIGN_20261209.md (0bab0f3) and native_gas_cut_evidence.py (69feebd,115d250). Source material via NA6PMuonSpec addName("ArCO2"); actual archived native couple table lives in local mixed_crossings_100000_v1/transport.log or retained transport worker logs. Cannot read WSL log remotely, historical converted T_c UNKNOWN; neither .7mm range cut nor synthetic100eV is evidence. Read-only extractor prints actual cut blocks with path/line/hash/units, rejects missing/ambiguous values. Verify used couple/region/worker identity and printed precision; no assumption. Design provisional until T_c evidence supplied. Explicit e± owned on every gas step/visit, restricted Heed fast parents on actual owned segment within full chamber gas; fallback labelled/UNKNOWN; neutral local deposit accounted, no killing or excluding daughters. G4 transport ledger (all media, rest-mass/process terms) and response ledger distinct; omega vs T mismatch and missing/duplicated above-cut binding energy addressed before adoption. G1/G2 exclusive census and conservation; G3 isolated muon bg3/30/300 compare transfer/secondary birth spectra/rates and energy per true path at actual threshold; bg300 diagnostic outside current calibrated .5–250. G4 restricted+explicit transfer expectation closure with relaxation, common support/tails; G5 fresh native threshold invariance 1/3keV only after isolated gates, actual converted values, no native implementation now; G6 expected removal vs delta birth census, not daughter Edep alone. No new model training. TrackDegrade after P1 targeted to SS/Urban differences.

```bash
REPO="$HOME/na6p/src/NA6PRoot-primary-lut-2100"
P="$REPO/test/mwpc-stage-c/cathode-ion-reference/k2a-v2"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/native_gas_cut_evidence.py"
source "$HOME/na6p/install/geant4/bin/geant4.sh"
G4CFG="$(find "$HOME/na6p/install/geant4" -name Geant4Config.cmake -print -quit)"
"$V" "$P/electron_factorial_v2.py" --geant4-dir "$(dirname "$G4CFG")" --n 64 --tag pilot_v2 --seed-namespace pilot_v1
```
Run threshold evidence and factorial independently; threshold failure blocks ownership only. Output $R/electron_factorial_pilot_v2/{plan.json,smoke/,smoke_report.json,disk_gate.json,baseline_parity.json,progress.json,ARMS/,URBAN_MB_I1896/,events.csv,means.csv,contrasts.csv,summary.json,build/}. If interrupted preserve fresh tag and report exact logs. All frozen models, LUT/kernel and existing runs unchanged. ESTAR and runtime Heed dump still outstanding.

## Archived native cut evidence attempt — WSL 2026-12-09

Checkout222b443. native_gas_cut_evidence.py executed, raised "No unambiguous native ArCO2 electron energy-cut entry parsed" (line36), with no material blocks printed. Thus no line matching its Material: ... ArCO2 pattern was encountered in the canonical transport.log or .log/.out/.err files under transport; absence of a matching pattern does not establish absence of the table or an actual threshold. Historical T_c remains UNKNOWN. Next read-only raw log/file inventory, search broader patterns ArCO2, Ar CO2, material-cuts couple, energy thresholds/cuts, region, production cut and cut configuration, including worker text files with nonstandard names. No parser change or simulation until evidence; if table absent, separate new configuration-only dump cannot by itself establish historical value. P1 v2 independent of this blocker and may proceed with previously specified command and fresh pilot_v2 tag; no P1 v2 output supplied yet. All existing runs and frozen artifacts unchanged.

## Native threshold archive search exhausted; zero-event initialization diagnostic proposed (2026-12-09)

User's broader WSL search under mixed_crossings_100000_v1/transport returned only non-ROOT file na6pLayout.ini (13141 bytes) and no matching lines in transport.log or retained text files for ArCO2/couple/energy cuts/production/range cuts. Historical converted T_c remains UNKNOWN. Source inspection: NA6PMC::init (blob db94a50d70228493cce72cf208d0a537332b08cb) suppresses stdout around Init/BuildPhysics for verbosity<2; original campaign uses default0. NA6PSim.cxx has --verbosity, --nevents, --load-ini, --configKeyValues, --doDigitization; initializes before conditional ProcessRun, n=0 and no generator skips transport, canGenerateMaxEvents null-safe. ConfigurableParam::updateFromFile(...,true) only updates CODE provenance, so CLI output-dir override precedes archived INI and wins; geometry and hit output paths follow output dir. No new C++ or native production changes. Prepare a separate fresh native_gas_cut_init_v1 directory, activate same checkout install, hash archived INI and current executable/library and compare archive source_sha256.txt. Run existing na6psim --nevents 0 --verbosity 2 --load-ini archived INI --configKeyValues keyval.output_dir=fresh --doDigitization false, no generator/decay hook (irrelevant to material cut initialization; distinguish from exact campaign replay). Preserve output/log, inspect for actual material-cuts couple and printed e- threshold. No event transport, no rebuild. It is a present-day configuration reproduction, not a directly archived measurement; even matching binary hashes do not prove all runtime inputs identical. If Geant4 does not print the table before BeamOn or verbosity2 is insufficient, stop and prepare explicit post-BuildPhysics/RunInitialization couple dump in separate diagnostic, not infer threshold. P1 v2 remains independent and unconfirmed; no frozen changes.

```bash
(
  set -euo pipefail
  cd "$REPO"
  D="$R/mixed_crossings_100000_v1"
  C="$R/native_gas_cut_init_v1"
  test -s "$D/transport/na6pLayout.ini"
  test ! -e "$C"
  source "$HOME/na6p/install/root/bin/thisroot.sh"
  source "$HOME/na6p/install/geant4/bin/geant4.sh"
  export NA6P_STAGEC_REQUIRE_ROOT_HADD=1
  source "$REPO/test/mwpc-stage-c/activate_pi_stagec_env.sh"
  mkdir "$C"
  sha256sum "$D/transport/na6pLayout.ini" "$(command -v na6psim)" "$NA6P_STAGEC_INSTALL_PREFIX/lib/libsimLib.so" > "$C/input_sha256.txt"
  sha256sum -c "$D/source_sha256.txt" > "$C/archive_hash_check.txt" 2>&1 || echo "Archive hash check mismatch; current configuration diagnostic only"
  na6psim --nevents 0 --verbosity 2 --rnd-seed 202612038 \
    --load-ini "$D/transport/na6pLayout.ini" \
    --configKeyValues "keyval.output_dir=$C" --doDigitization false \
    > "$C/init.log" 2>&1 || { tail -n 80 "$C/init.log"; exit 2; }
  cat "$C/archive_hash_check.txt"
  grep -inE -C 5 'ArCO2|Ar.CO2|couple|energy thresholds|energy cuts|production cut|range cut' "$C/init.log" | head -n 240 || true
)
```

## Native cut zero-event reproduction — WSL complete, table still absent; direct table hook prepared (2026-12-09)

User terminal for $R/native_gas_cut_init_v1: Stage-C runtime selected correct ROOT, Geant4, VMC and NA6PRoot-primary-lut-2100 install. All five original source_sha256.txt entries OK (genDimuonBgEvent.C, mwpcDimuonHooks.C, na6psim, na6psim_parallel, libsimLib.so). Log line930 "[WARN] Medium ArCO2_MuonSpec was not assigned special cuts"; no converted cut table in returned grep. No material-specific override indicated; cannot infer numeric range or converted energy. Original archived historical T_c remains UNKNOWN. Matching binary/source hashes and archived INI strengthen reproduction but do not establish identical all dependencies. Geant4 updates material-cuts couples during run initialization (https://geant4.web.cern.ch/documentation/dev/bfad_html/ForApplicationDevelopers/TrackingAndPhysics/physicsTable.html). Zero-event run has not yielded table.

New nativeGasCutDiagnostic.C (ebae104): standalone ACLiC diagnostic wrapper delegates original mwpcDimuonHooks at all calls and dumps actual G4ProductionCutsTable at first SelectParticles entry (after first event; NA6PMC::FinishEvent invokes selectTracksToSave). Validates nonempty table, converted vectors 0/1/2 size, every exact ArCO2_MuonSpec logical volume maps to used material couple and region; emits full-precision density/range cuts/converted gamma,e-,e+ cuts and logical-volume counts by region/couple plus completion marker. No modification of simulator, frozen models, original hook, generator or archived runs. Requires one isolated diagnostic collision (not zero-event; no production or training). Fresh copies of generator and wrapper in separate directory avoid ACLiC overwriting prior macro builds. Original mixed generator arguments and hook behavior retained; disable optional step/reference dumps for this diagnostic. Full runtime provenance still not sealed historically, so result is a same-configuration reproduction, not a directly archived cut measurement. Not compiled/executed yet. If ACLiC fails, inspect log, preserve output and use fresh tag. If multiple used gas couples, keep per-region threshold rather than force one number. P1 v2 independent, no result supplied yet.

Next command (one isolated diagnostic collision):
```bash
(
  set -euo pipefail
  cd "$REPO"
  git pull --ff-only origin dev/primary-lut-2100v-20261129
  D="$R/mixed_crossings_100000_v1"
  C="$R/native_gas_cut_direct_v1"
  test ! -e "$C"
  source "$HOME/na6p/install/root/bin/thisroot.sh"
  source "$HOME/na6p/install/geant4/bin/geant4.sh"
  export NA6P_STAGEC_REQUIRE_ROOT_HADD=1
  source "$REPO/test/mwpc-stage-c/activate_pi_stagec_env.sh"
  G4HDR="$(find "$HOME/na6p/install/geant4/include" -name G4ProductionCutsTable.hh -print -quit)"
  test -f "$G4HDR"
  export ROOT_INCLUDE_PATH="$(dirname "$G4HDR"):$REPO/test/mwpc-dimuon-validation:${ROOT_INCLUDE_PATH:-}"
  mkdir -p "$C/macros"
  sha256sum -c "$D/source_sha256.txt" > "$C/archive_hash_check.txt" 2>&1
  cp "$P/nativeGasCutDiagnostic.C" "$REPO/test/genDimuonBgEvent.C" "$C/macros/"
  sha256sum "$C/macros/"*.C "$D/transport/na6pLayout.ini" > "$C/input_sha256.txt"
  unset NA6P_MWPC_STORE_GAS_STEPS NA6P_MWPC_STORE_REFERENCE_PLANES
  na6psim --nevents 1 --verbosity 0 --rnd-seed 202612039 \
    --load-ini "$D/transport/na6pLayout.ini" \
    --configKeyValues "beam.energyPerNucleon=40;keyval.output_dir=$C" \
    --generator "$C/macros/genDimuonBgEvent.C+(1,\"Jpsi\",0.,5.,0.,6.,true)" \
    --user-hooks "$C/macros/nativeGasCutDiagnostic.C+" \
    --doDigitization false > "$C/run.log" 2>&1 || { tail -n 80 "$C/run.log"; exit 2; }
  grep -E 'NATIVE_(CUT_VERSION|GAS_COUPLE|GAS_REGION|GAS_CUT_COMPLETE)' "$C/run.log"
  grep -q 'NATIVE_GAS_CUT_COMPLETE' "$C/run.log"
)
```

## Native direct gas cut — WSL COMPLETE (2026-12-09)

Checkout6918031, $R/native_gas_cut_direct_v1/run.log: actual one-collision native diagnostic succeeded, completion marker NATIVE_GAS_CUT_COMPLETE logical_volumes=298 used_gas_couples=1. The run command gated on the five original source/executable/library hashes before launch, loaded the archived na6pLayout.ini, used the original generator and delegated hook in fresh output. G4Version geant4-11-04-patch-02 [MT] (native application configured single-thread). Direct G4ProductionCutsTable read:
```
NATIVE_GAS_COUPLE index=18 used=1 material=ArCO2_MuonSpec density_g_cm3=0.0017113385991111803 gamma_range_mm=1 electron_range_mm=1 positron_range_mm=1 gamma_cut_eV=990 electron_cut_eV=990 positron_cut_eV=990
NATIVE_GAS_REGION index=18 region=DefaultRegionForTheWorld logical_volumes=298
NATIVE_GAS_CUT_COMPLETE logical_volumes=298 used_gas_couples=1
```
Use T_c=990 eV as reproduced-native baseline for G3/G4 isolated muon transfer/birth diagnostics. No regional split required for these 298 logical volumes. Do not infer electron tracking threshold or step limit from the 1mm production range cut. The identical 990eV values could reflect the energy-conversion floor; floor itself not read here, so do not claim its cause. Future isolated tests must independently verify converted cuts and explicitly distinguish 990eV baseline from requested 1keV/3keV sensitivity; change range settings only with actual energy-cut verification. The original 147-event archive has no directly printed threshold; this is a high-confidence configuration reproduction with matching five hashes, not historical runtime-table evidence or complete dependency fingerprint. Local input/output hash files exist but their digest values were not supplied in terminal. No native production change, restricted source implementation/training or ownership validation. P1 v2 still unconfirmed; next execute the already prepared gated pilot, then target TrackDegrade where SS/Urban differ. G3/G4 design can proceed using measured threshold, not G5 yet. All previous runs and frozen models preserved.

## P1 v2 pilot — WSL COMPLETE, 2026-12-09; placement sensitivity and statistical review next

Checkout ea571e6, $R/electron_factorial_pilot_v2/summary.json produced, POINTWISE CONTRASTS896. Original four jobs reconstructed with pilot_v1 namespace, all 40 smoke events (including fifth I control) passed, all 2560 main events passed inventory/model bounds/I/cuts and detailed energy/identity/secondary checks, URBAN_MB baseline full step/secondary bytes and physical event bytes identical to v1 (timing excluded only). Null fluctuation fix successful, no frozen changes. No model adoption. Actual logs/hashes sealed locally, full digest values and CIs not supplied in terminal.
| arm | smoke steps | smoke Coulomb steps | main steps (512 events) | beam CPU s | CPU ms/event |
|---|---:|---:|---:|---:|---:|
| URBAN_MB |226|0|15809|.266664|.520828|
| URBAN_PEN |215|0|13727|.327457|.639564|
| SS_MB |1925|1866|125127|1.135406|2.217590|
| SS_PEN |1840|1779|101721|1.023817|1.999643|
| URBAN_MB_I1896 |276|0|17350|.279166|.545246|
Smoke estimates 5911616/5599936/48497152/46222848/7216320 bytes, total113447872 bytes vs453231267840 free; disk gate passed. SS/Urban same-ionisation main step ratios 7.915 and7.411, CPU ratios4.258 and3.127. Relative to URBAN_MB all arms1/1.228/4.258/3.839/1.047. Detailed output includes I/O, not native cost. Single scattering cost manageable for pilot, full n512 memory/storage and actual cost still to confirm.
Pilot means columns ordered HEED_ARCHIVE, URBAN_MB, URBAN_PEN, SS_MB, SS_PEN, URBAN_MB_I1896:
| E/geometry | exact multiwire probability | mean within-event u RMS mm |
|---|---|---|
|1 center normal|0/0/0/0/0/0|.005036/.001043/.000514/.005774/.004371/.001681|
|3 center normal|0/0/0/0/0/0|.028745/.019142/.016952/.026699/.024935/.018050|
|3 near exit outward|0/0/0/0/0/0|.017399/.020093/.018968/.016792/.020877/.016737|
|5 edge out|.000340/.001141/.003102/.000415/0/0|.051822/.052587/.050212/.047113/.046490/.045931|
|8 center oblique|.376836/.199546/.308705/.290711/.314652/.316679|.169700/.135131/.151660/.151860/.152746/.144620|
|8 edge out|.030697/.047994/.003233/.058280/.033362/.027019|.041495/.055193/.047100/.062282/.056283/.052803|
|8 midgap oblique out|.401583/.258034/.255280/.307901/.304573/.352228|.163973/.124451/.126835/.135796/.142466/.137022|
|10 center parallel|.769816/.638845/.552215/.611369/.572642/.659159|.273977/.217819/.197119/.226771/.237592/.222853|
Boundary Edep means eV in arm order URBAN_MB/URBAN_PEN/SS_MB/SS_PEN/I control:3keV near exit1902.021954/1971.840654/1866.957903/1789.921941/1909.716548;5keV edge3955.875973/3942.522357/4115.688404/3999.050017/3451.337430;8keV edge2667.888075/2253.481909/2446.170387/2668.967791/2430.299273. Contained fractions respectively .4375/.484375/.5/.453125/.421875; .640625/.65625/.671875/.640625/.53125; .171875/.140625/.171875/.1875/.1875. Other nodes fully contained except SS_PEN 8midgap .984375, mean7953.854140eV. Heed escape/Edep unknown, so do not claim boundary agreement from Edep comparison alone.
Interpretation exploratory: SS raises u RMS markedly at1/3keV center and moves 8keV interior multiwire means toward Heed; not universal (10parallel SS_MB multiwire decreases). I control increases 8keV multiwire at center/midgap and reduces Edep at5/8keV outward, consistent with longer paths but not isolated causal attribution or production proposal. Ionisation and scattering effects may interact, n64 independent arms too small to judge from means alone. 896 pointwise contrasts, no multiple-comparison correction. No claim of statistical significance from terminal means. Important potential confound: DPWA produces many short steps, Urban fewer long steps; fixed midpoint energy-to-pairs placement can suppress spatial spread even for the same piecewise linear path, particularly1keV. Separate placement effect from transport before interpreting u RMS or selecting TrackDegrade targets.
New electron_factorial_pilot_audit.py (a876626,d63e886) read-only on sealed pilot, validates all summary raw/output hashes and parity, exact midpoint N/RMS event identity, compares uniform straight-segment quadrature8/32 with existing midpoint under same gas/wire acceptance, records chord lengths and retained weights, paired event bootstrap placement differences and quadrature convergence, prints original pointwise factorial CIs for RMS/multiwire and boundary Edep/containment. No transport, no new LUT evaluation or count-law changes, no claim of actual within-step deposition. Output $R/electron_factorial_pilot_audit_v1. Prepared not WSL-executed. Next inspect contrasts and placement sensitivity before independent n512 factorial or targeted TrackDegrade (preliminary 1/3keV center and8keV interior;10parallel contrasting control; no selection based solely on agreement with Heed). G3/G4 ownership remains separate, 990eV reproduced cut. No native production changes.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/electron_factorial_pilot_audit.py"
```

## P1 placement audit COMPLETE; offline production interface and throughput review (2026-12-09)

User WSL checkout10c13dd, electron_factorial_pilot_audit_v1/summary.json produced. Midpoint parity and sealed input gates passed. Uniform chord quadrature32 changes mean u RMS by at most .0003927194mm (Urban Pen 3keV near exit); largest 8->32 change .000005472499mm (same node/arm). At 1keV center normal Urban_MB .001043->.001214mm, SS_MB .005774->.005796mm: midpoint correction removes only ~.0001496mm (~3.2%) of original SS-MB difference. At3keV center Urban_MB .019142->.019395, SS_MB .026699->.026717mm, gap remains .007322mm. At8keV center Urban_MB .135131->.135251, SS_MB .151860->.151879mm. Thus uniform chord placement alone does not explain scattering-related transverse spread; not a proof of true substep energy distribution. No recalculated occupancy. Pointwise midpoint SS_at_MB u RMS differences at1/3keV center .004731 CI[.00386132,.00562856] and .007557 CI[.00274821,.01236663]mm; SS_at_PEN .003857 CI[.00311374,.00464909] and .007983 CI[.00322559,.01308073]mm. At10keV parallel SS_at_PEN .040473 CI[.00451429,.075489]mm. All reported nondegenerate multiwire factorial/I contrasts include0; all boundary Edep/containment contrasts include0 (5keV I effect -504.54eV CI[-1058.67,53.33]). Exploratory pointwise CIs, not equivalence or family-wise claim. No evidence to change midpoint production candidate yet. Target TrackDegrade at1/3keV center normal then8keV center oblique and10keV parallel control, measure cost first. Full n512 factorial optional, not required before independent reference. No new transport in this turn. Local hashes not supplied.

User asks about Sasha's planned Geant4-file handoff and scaling. Inspected current branch test/mwpc-stage-c/README.md, sim/include/NA6PMuonSpecHit.h and NA6PBaseHit.h, sim/src/NA6PMuonSpec.cxx, test/mwpc-stage-c/export_c_geant_muon_crossings.C, NA6PSim.cxx, NA6PRec.cxx, rec/src/NA6PMuonSpecReconstruction.cxx, PI_2M_MUON_DATA_RETENTION.md, GEANT4_2M_DATASET_INDEX.md, NA60_VMM3A_READOUT_CONTRACT_20261202.md, mixed_full_geometry_fast_v2.py and existing measured chronology. Stage-C explicitly intended saved/full Geant4 crossings -> chamber transform -> Heed -> avalanche -> induced strips. Native files expected if same schema: HitsMuonSpec.root (hitsMuonSpec/MuonSpec vector per event, in/out pos/mom, Edep, time, det/track IDs and statuses); MCKine.root (mckine/tracks retained remapped truth); geometry.root, na6pLayout.ini; optional reference planes and gasStepsMuonSpec (positive deposits only, original raw trackID, post-step coordinates/mom, Edep; incomplete true-step/visit/time/pre-state ledger). Need raw-to-kept mapping and chunk/global event identity; not just CSV. Actual Sasha delivery, required output and target statistics/hardware not confirmed. Request example ROOT file and schema before large campaign. Rich offline step export with pre/post and true length/time/KE, Edep/NIEL, step/track/parent/visit/couple, secondary births, process/termination, production-cut metadata needed for proposed exclusive source; minimal separate diagnostic ledger for full energy closure may include non-gas steps, not necessarily production payload. No rerunning transport in offline response if saved input adequate. Existing NA6PSim digitize-only handles VerTel, not detailed MuonSpec; NA6PRec hitsToRecPoints currently uses hit position and Gaussian smearing, reads HitsMuonSpec.root and creates ClustersMuonSpec.root. Proposed real MS digitizer output should be agreed with Sasha, then integrate strip digitization -> cluster output compatible with existing tracking, not a claim implemented. Sum all tracks' signed strip currents per event/chamber/channel and relative arrival times before nonlinear electronics, not independent per-crossing clusters. Cross-event pileup needs absolute timing/spill model. No final VMM calibration, field map/gas/geometry not final.

Existing mixed benchmark147 full collisions,93158 crossings,75975 computed (81.55%, not efficiency), stages setup2.10384s, Heed258.75759s, LUT/moment preparation284.09037s (includes I/O), central33 integrated ion Q100 batch13.18123s, sum558.13302s excluding upstream transport and obsolete comparison230.37321s; not complete full-waveform/electronics model, and unknown32.7967% total Edep. Amortized 3.7968s/collision, ~6.0ms/input crossing; 2.36% kernel,97.27% Heed+preparation. Conditional linear estimates at same event complexity and rate 10k/100k/1M collisions ~10.55h/4.39d/43.95d one worker, 1M ~2.75d ideal16 workers, ~1.37d ideal32; no measured parallel scaling. 6M-parent signal campaign (176GB native,34GB CSV) is not 6M comparable mixed collisions. K2A integrated plane totals are not production strip waveform timing. Proposed architecture chunked direct ROOT/C++ or compiled vectorized in-memory pipeline, reuse LUT/kernel loaded once, event/chamber aggregation, avoid per-crossing temp files, sparse active-strip/time output and optional diagnostics only, deterministic seeds by global identity, independent workers where no inter-event pileup. First confirm Sasha file and digits/recpoint contract; representative full-event timing on already saved mixed chunks, then repeat with resolved ownership and target geometry/electronics; measure warm/cold CPU/wall, per-event quantiles, throughput/RSS/disk, 1/2/4/8 workers and parity; report completed response fractions and no hidden UNKNOWN rows. Set production budget with Sasha, e.g. 1M events in24h on32 workers requires <=2.7648 worker-s/event at ideal scaling, actual efficiency reduces budget. Do not promise speed or extrapolate isolated electron transport CPU to full PbPb. Keep TrackDegrade as independent validation, not automatic per-particle runtime stage. No production source modifications; all frozen artifacts intact.

## P2 next; production optimization deferred by user (2026-12-09)

User will clarify offline input/output and target scale with Sasha later; continue physics validation on existing knowledge, optimize after physics model is established. Preserve runtime measurements as design constraints, no premature production rewrite. P2 TrackDegrade independent reference next, not automatic production stage. P1 placement audit shows remaining SS/Urban transverse discrepancy at1/3keV center; all nondegenerate multiwire factorial contrasts inconclusive. Preliminary P2 pilot: 1 and10keV central normal/parallel matching P1 conditions, fresh seeds, small sample to establish actual initialization, collision transport and cost; then3keV center normal,8keV center oblique,10keV parallel reference, only expand after API/cost checks. Penning off baseline and separate .57 sensitivity, distinguish avalanche Penning from source; threshold 2eV vs ~12eV only if implementation supports meaningful stopping definition. Contained pair count mean/variance, distinguish incident electron and attachment; W/F proxy only after census/energy accounting. Compare thermal endpoint positions to source distributions, no assumed energy/escape ledger or exact ion birth positions unless returned by API. Inspect actual installed TrackDegrade.hh, TrackDegrade.cc, Track.hh, Degrade interface, source commit and library/header identity before writing probe; protected method and Initialise signature not yet verified firsthand. Check whether sensor boundary actually clips analog trajectories or merely post-filters endpoints; infinite-gas and finite-box comparison kept distinct. No fields, no avalanches, no native production changes. No n512 factorial needed before P2 pilot. G3/G4 ownership remains pending, reproduced native Tc990eV. 
Read-only local source evidence command:
```bash
G="$HOME/na6p/src/garfieldpp"
I="$HOME/na6p/install/garfieldpp"
git -C "$G" rev-parse HEAD
git -C "$G" status --short
for f in "$G/Include/Garfield/TrackDegrade.hh" "$G/Source/TrackDegrade.cc" "$G/Include/Garfield/Track.hh" "$I/include/Garfield/TrackDegrade.hh"; do
  if test -f "$f"; then
    echo "=== $f ==="
    sha256sum "$f"
    cat "$f"
  else
    echo "MISSING $f"
  fi
done
find "$I/lib" -maxdepth 1 -name 'libGarfield.so*' -exec ls -l {} \;
```
No simulation or compilation executed; next prepare a versioned probe after source evidence. No frozen changes.

## P2 TrackDegrade source evidence and API/cost pilot prepared — 2026-12-09

User WSL output confirms Garfield checkout22147afd2b8e5f9778eb1ce74fa54876f3d50caf, no dirty lines, source/installed TrackDegrade.hh identical SHA f6db37d7a720878121316d91c2b603c380103839fd7d536bc046ff77fc489be5; TrackDegrade.cc 32af8cc9140f20830481b05c8b2c3d5d3e43032d0676693d22dee93847a5d784; Track.hh 1a8f563ff2a6a37c858956af680ba6598c5c692cd65218cd79454868a748736c. libGarfield.so -> libGarfield.so.0.3 (6524096 bytes); actual library digest to record on WSL. Pasted terminal begins with earlier already-resolved v1 Penelope failure, not a fresh v2 failure. No new transport result.

Source findings: Initialise uses GetKineticEnergy, m_ethr and Degrade::deginit, passes gas temperature Celsius to Fortran but stores Kelvin in m_temperature; protected SetupPenning must be called explicitly when bypassing NewTrack; protected TransportDeltaElectron returns pair of electron endpoints and excitations, not ion birth points. NewTrack has TODO primary energy update and is not used for this experiment. TransportDeltaElectron initializes injected electron and recursively transports secondaries using null collisions and Degrade::getie/gettcf; no E/B field in transport, full cascade and brems enabled. IsInside verifies sensor area and medium after real flight; when next collision outside, breaks loop and appends last in-gas state even if E>threshold; attached electrons not appended; already subthreshold cascade products may start outside. Thus API's thermalisedElectrons vector includes energetic boundary-terminated states, must separate by returned energy, then apply nominal gas and wire acceptance. No exact escaped energy, ion births, attachment census or conservation ledger. Endpoint N includes incident electron where retained; E/(mean retained N-1) and endpoint variance/mean are explicitly diagnostic proxies only, not measured W/F. 12eV threshold endpoints not fully thermalized. Degrade is not experimental truth; source grid support and Fortran RNG not fully established.

New track-degrade-probe/track_degrade_probe.cc (75d4921,842c84e) and CMakeLists.txt (2eb6d59), track_degrade_pilot.py (43c38ce). Derived diagnostic class, no Garfield modifications; Initialise at10keV for both injections, verify start inside and outside point rejected; sample grid index/rate sanity at threshold,20,100,1000,E,initE (not full table coverage proof). Same 20x6x20mm gas sensor, ArCO2 70:30,293.15K,760Torr, u=.75mm,v=w=0; nominal 1V/cm component only for medium geometry, ignored by Degrade transport. 1keV normal and10keV parallel, 2/12eV thresholds, Penning off or .57 Ar only zero distance; check effective per-gas Penning array. Full cascade/brems on, store excitations >.001eV. Default 8 fresh injections per node,64 total plus same-seed separate-process first-event replay; named prior seeds excluded, hash-lock supplied source, installed headers, P1 audit output and binary/library provenance, capture ldd/build/run logs, CPU/wall and RSS, raw electron/excitation/status census and high-energy/retention partitions. First replay exact parsed physical rows excluding timing, not proof of all internal RNG streams. New output $R/track_degrade_pilot_v1 refuses overwrite, timeouts and signal diagnostics preserved. If library lacks Degrade support or grid/init/seed/medium gate fails, inspect exact logs before fresh tag. Diagnostic log warnings retained for review, not assumed harmless. No compiled or executed probe yet, no downstream LUT sampling, no physical arbitration. After successful pilot inspect grid source and initialization logs and decide adequate larger comparison at1/3keV center normal,8keV center oblique,10keV parallel, possibly independent expanded-box containment control and ion/attachment accounting if necessary. G3/G4 and production optimization deferred, frozen artifacts unchanged.

```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
export GARFIELD_INSTALL="$HOME/na6p/install/garfieldpp"
source "$HOME/na6p/install/root/bin/thisroot.sh"
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"
"$V" "$P/track_degrade_pilot.py"
```

## P2 Degrade API pilot completed; targeted reference prepared (2026-12-09)

The rerun refused overwrite correctly; user provided existing track_degrade_pilot_v1/summary.json. Eight nodes,64 main injections and successful first-injection replay gate (completion of runner implies gate passed); all rc0, all returned endpoints retained, no above-threshold or zero-count events in this small central panel. Plan SHA256 6ce35082167300082dd275f7ae8c35ae3cae729d1602dc1dac1c20df72c54a4b; binary 5cb2fd2d257c1706e02ceaefab22fc324f79f92f77df86b12e96fb9144b13f8d; nodes a046d14522739fa5b5b6a7b8a03ee3fbcd61dc86f691942ff54276091fbf5845; replay f9f47ee252af4dcf0e8b012c4fe6ab3e6cc4cfaae1137372cbce832df9717154. Raw hashes in existing summary, not independently rehashed remotely. Sample grid at2/20/100/1000/10000eV maps indices4/40/199/1981/19802, rates .6892863/12.0088315/13.8699363/12.2553488/6.2643624 in native gettcf units; 12eV index24 rate10.3485019. This verifies queried indices/rates but not interpolation/support everywhere. Peak RSS ~501MB (reported KiB ~501k; ~490MiB). Source Penning off logs clean; all .57 arms warn "present gas table has no ionisation rates" despite passing explicit Penning array gate. Likely Magboltz gas-table warning but cause not confirmed, don't adopt or treat as clean. Baseline reference Penning off only.

| E keV | threshold eV | Penning | mean retained N | mean u RMS mm | mean CPU ms | E/(Nmean-1) eV | var(N)/mean(N) |
|---|---|---|---|---|---|---|---|
|1|2|0|36.375|.0071222235|2.237875|28.268551|.133039|
|10|2|0|343.5|.1872249676|19.97825|29.197080|.227074|
|1|2|.57|38|.0058931659|2.15925|27.027027|.135338|
|10|2|.57|370.625|.1707747410|19.5605|27.054447|.057769|
|1|12|0|34.875|.0033123580|.2425|29.520295|.290323|
|10|12|0|352.375|.1799559635|1.124625|28.459623|.179952|
|1|12|.57|36.375|.0044535267|.221375|28.268551|.439372|
|10|12|.57|373.875|.1760991323|1.155625|26.818639|.299900|
At2eV off residual retained endpoint energies57.3246/532.0067eV per 1/10keV injection, at12eV off169.4248/1709.8842eV; not full energy ledger. Threshold speed ratios9.23/17.76 at1/10keV off (transport-only CPU, not init/I/O). N includes incident electron if retained; neither proxy is measured W/F, n8 insufficient. At1keV Degrade T2 7.12um vs Heed5.04, Urban midpoint1.04 and segment1.21, DPWA midpoint5.77 and segment5.80. At10keV Degrade187um vs Heed274, Urban218, DPWA227 (midpoint). Different stopping/endpoint definitions, cannot yet arbitrate model. Early threshold effects confounded with independent draws, don't infer paired trajectory effect.

New track_degrade_reference.py (0bf8c6b) reuses exact pilot binary/library, no rebuild; source/header/archived plan/binary and pilot raw/output hashes gated, P1 events/placement outputs verified and LUT2 frozen path gate. Fresh n256/node default, selected P1 nodes indices6,7,3,5,0:1/3keV center normal,8keV center oblique,10keV parallel,3keV v2.9mm near exit. 2/12eV, Penning off,2560 fresh injections plus first-event replay. Keep original source and pilot immutable. Fail on new baseline warnings. Same spatial/energy/identity checks; calculate exact conditional LUT2 source moments and wire occupancy by existing P1 source helper, treating retained endpoints as input positions. T12 is position-only diagnostic, not thermalized handoff; LUT ignores remaining KE/direction; even T2 endpoint interpretation not independently validated. Compare against archived P1 G4/Heed at matching conditions, unequal sample sizes, original G4 midpoint, independent bootstrap4000 pointwise exploratory mean differences, no model adoption. Compare N, u/v/w RMS, birth_mean, zero_birth_prob, nearest/avalanche multiwire. No K2A or new avalanches, no native production, no physical energy/ion accounting, no claims of equivalence. Output $R/track_degrade_reference_v1, no overwrite. Code committed not executed. If baseline warnings, halt and preserve logs. P2b and G3/G4 after this assessment; optimization deferred by user.
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
export GARFIELD_INSTALL="$HOME/na6p/install/garfieldpp"
source "$HOME/na6p/install/root/bin/thisroot.sh"
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"
"$V" "$P/track_degrade_reference.py"
```

## P2 targeted TrackDegrade reference COMPLETE; P2b prepared (2026-12-09)

WSL checkout e4352f4, all ten nodes n256=2560 injections, zero diagnostic lines, summary $R/track_degrade_reference_v1/summary.json completed (terminal text SHA256 8732084b700b9ed7cf2e71ea2ac2451aa656c10d4818ab853e1e764136e04b7a; actual summary/raw hashes not supplied remotely). Sealed pilot binary/library and archived input/frozen LUT checks, replay and endpoint census passed by completion. Penning disabled.
| node | T2 retained N | T12 retained N | T2 above-thr N | T12 above-thr N | T2 RMSu mm | T12 RMSu mm | T2 CPU ms | T12 CPU ms |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|1 center normal|35.136719|35.242188|0|0|.006925131|.004766107|1.880051|.157047|
|3 center normal|104.574219|105.378906|0|0|.022364273|.024092460|5.636|.347520|
|8 center oblique|278.871094|280.566406|0|0|.120637708|.123024549|14.785|.858|
|10 center parallel|348.535156|351.113281|0|0|.175608333|.181654071|18.531617|1.018816|
|3 near exit|74.902344|76.335938|1.023438|.468750|.018881160|.019822750|4.079348|.251441|
Central means N across all arms within ~1.35% (G4 constrained by W); near-exit Degrade T2 N74.90 vs Heed55.99 and Urban MB66.97, not a direct Edep/escape comparison. At1keV T2−Urban MB RMSu +.005882mm CI[.0055560,.0061980], SS_MB +.001152 CI[.00022373,.00202390], Heed +.001889 CI[.00156702,.00221342], T12 +.002159 CI[.00175157,.00255695]. At3keV center T2−Urban MB +.003222 CI[.00048081,.00601973], SS_MB −.004335 CI[−.00894423,−.00012241], Heed −.006380 CI[−.00852137,−.00423741]. 8keV center T2−Urban −.014493 CI[−.0341042,.0040121], SS_MB −.031223 CI[−.0506163,−.0121930], Heed −.049063 CI[−.0617325,−.0365452]. 10keV T2−Urban −.042211 CI[−.0692447,−.0160116], SS_MB −.051162 CI[−.0782671,−.0236814], Heed −.098369 CI[−.1153711,−.0817365]. All near-exit RMS contrasts include0. T2 vs T12 RMS only1keV interval excludes0; independent draws, not paired stopping histories. CPU T2/T12 ~12–18x, not production timing. 8keV multiwire T2/T12 .143787/.168373 vs Urban .199546, SS_MB .290711, Heed .376836; T2−Heed −.233048 CI[−.305676,−.158697], T2−Urban CI includes0. 10keV .441380/.385214 vs Urban .638845, SS_MB .611369, Heed .769816; T2−Heed −.328436 CI[−.404491,−.250305], T2−Urban −.197465 CI[−.326482,−.064046]. All T2 vs T12 multiwire contrasts include0; zero at other nodes not equivalence. Pointwise exploratory, not familywise tests. Geant4 Edep midpoint vs Degrade endpoints; no ion birth/escape ledger, no full thermal-energy handoff. No unique winner, no global u broadening or production setting change; retain model uncertainty, P0c strip sensitivity limited to original G4/Heed not Degrade. Need eventual downstream strip/electronics comparison of model spread. Prioritize ownership G3/G4 after P2b rather than indefinite arbitration.

P2b new heed_thin_layer.py (6f88cfe): reuses original electron guard binary verified against isolated summary (54 clean nodes); 100keV e- p=sqrt(E(E+2me))=.334962MeV/c, u=.75mm,v2.9->3mm,w0, outward nominal .1mm chord, existing guard 1um inset means .099mm actual. Fresh n512 seeds against named archives incl P2; same full sensor box, postfilter full nominal box (guard did not explicitly enforce x/w); clean log, identity/cluster/primary census and frozen LUT checks. Distinguish P(no cluster), P(no retained electron), conditional expected P(zero avalanche birth); compare latter directly to sealed archived G4 BINOMIAL_F02 and Heed delta n512 per-event birth results at matching node. Pointwise bootstrap, no physical truth, no forced equivalence; archived Heed delta and G4 use exact .1mm no inset. No new Geant4, avalanche or native production, no frozen modifications. Prepared not executed. Next:
```bash
cd "$REPO"
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/heed_thin_layer.py"
```
Output $R/heed_thin_layer_v1. G3/G4 ownership with reproduced 990eV threshold remains next major development priority.

## P2b thin-layer diagnostic COMPLETE; detector-level accuracy budget review requested (2026-12-09)

WSL checkout07c2ef4, $R/heed_thin_layer_v1/summary.json produced, n512 new Heed NewTrack injections, all required clean-process/census/frozen LUT gates passed by completion. Actual local summary/raw digests not supplied. 100keV e- outward v2.9->3mm, nominal0.1mm, guard inset1um ->0.099mm; archive exact0.1mm. Results mean and pointwise bootstrap95%:
| observable | mean | CI |
|---|---:|---|
| NewTrack no cluster |.525390625|[.482421875,.568359375]|
| NewTrack no retained electron |.525390625|[.482421875,.568359375]|
| NewTrack zero avalanche birth |.5734461054152838|[.5344059156210299,.6124535556706276]|
| G4 zero birth |.5800371743898282|[.5453939615640191,.6145535411229195]|
| Heed delta zero birth |.15025542276953124|[.1309691223354004,.17196965238408202]|
| NewTrack mean retained N |1.232421875|[.982421875,1.505859375]|
| G4 mean expected N |1.5782187137174062|[1.1637464255336492,2.17044517931882]|
| Heed delta mean retained N |1.447265625|[1.388671875,1.50390625]|
Zero-birth point difference NewTrack-G4 -0.6591 percentage points; vs Heed delta +42.3191pp. Strong support for Claude's thin-layer straggling hypothesis; comparing identical conditional zero-birth observable, not equating no cluster to zero birth. Overlapping individual CIs do not prove equivalence; different source conventions and 1um inset remain; no experimental truth. No model adoption or new physics implementation. 

User requests independent Claude consultation and acceptable accuracy vs speed. Shift decision criterion from microscopic model matching to detector-level validation with conservative physics uncertainty. Read current readout contract: 2025 proposal targets100–200um across field, mean ~3 strips per view; actual VMM response, gain/noise/threshold and final geometry uncalibrated. P0c (original G4/Heed only) ~27–29% relative multiwire deficit but normalized pooled strip TV<=1.054%, mean absolute centroid differences up to45um; latter not reconstructed position bias/resolution and not thresholded efficiency. P2 Degrade differences could be larger; propagate representative model envelope through signed per-channel event-level signals, provisional shaping/threshold scans then real calibration, clustering and reconstruction. Use paired/common downstream random draws where justified with independent source ensembles; uncertainty intervals and predeclared equivalence bounds, not non-rejection; stratify by signal/background species, chamber, geometry, angle, charge near threshold, high occupancy, tails and escape/reentry. Report absolute and relative efficiency/loss changes, quantiles and per-event occupancy; avoid global averages hiding vulnerable subgroups. Proposed discussion targets (not official, not yet gates): mean N/charge5% rel, charge distribution width10% rel, reconstructed position bias10–20um, resolution5–10% rel, efficiency1 percentage point absolute, background occupancy5% rel, two-hit efficiency1–2pp absolute. No fixed microscopic RMS tolerance; errors propagated to observables. Rate/threshold efficiency budgets may need much tighter limits depending Sasha's scientific requirements. Exact accounting/identity/ownership correctness separate hard gates, stochastic transfer expectation closure with uncertainties, not exact per-event Heed/G4 equality. 24.75% uncomputed e± Edep is potential direct-daughter overlap, not established detector error. Do not optimize before physics model established (user preference), but use accuracy-cost Pareto criteria. Existing partial throughput3.80s/mixed collision, not final model. Plan next: Claude independent assessment of P0–P2, P2b interpretation and practical error budgets/stopping rules; prioritize G3/G4 restricted transfer validation at reproduced native Tc990eV and downstream source-model sensitivity, no full production or frozen changes. No new experiment authorized in this turn.

## Independent detector-level review delivered (Claude, 2026-12-09) — for ChatGPT

INDEPENDENT_DETECTOR_LEVEL_REVIEW_20261209.md (read-only; no frozen/run changes, nothing launched). Main conclusions:
- STOP microscopic e± transport arbitration: P2b settles the only first-order observable (thin-layer P0: G4 .580 ~ NewTrack .573, Heed delta .150 falsified); P1/P2 residual envelope (tens of um, ~±30% rel multiwire at 8–10keV) cannot change architecture (S3). Propagate once as systematic (E1). Abandon n512 factorial, more Degrade, ESTAR, Heed runtime dump, low-bg Heed hadron sources (use labelled G4-deposit fallback); reduce G3, drop G6, postpone G5.
- Hybrid architecture justified in simplest form: restricted Heed-calibrated empirical H_r for fast mu/h (cluster statistics needed for resolution vs angle/timing; G4-only single long step lacks them), G4 deposits for all e± (native Urban/MB/990eV baseline) and slow charged (G fallback), routing by species + pre-step bg, NO genealogy. Upstream must provide per-step pre/post positions + pre-step KE + time for e±/G-owned, crossings for mu/h, event time, cut/geometry metadata.
- 990 eV is Geant4's default production-cut energy floor (gas range cuts clip to it); range-cut changes will not move T_c; 1 vs 3keV needs explicit energy setting.
- Ownership essential (up to ~7.9% of gas Edep double-countable, in tails); minimum: G1, G2, reduced closure (restricted H + G4 delta birth energy/cm vs unrestricted within 3% at bg~3,30; delta rate >10keV within 10%), restricted library as filter+refit if pools store energy_transfer_eV, E1 with/without daughters.
- Error budget re-specified (tiers A correctness / B calibratable / C modelling; stratified). Replace absolute yield/charge 5% by relative-between-populations 3% and post-calibration quantiles; per-plane efficiency response uncertainty <=0.2pp (1pp too loose for multi-plane), track-level 1pp; occupancy response 10% (upstream flux separate); add resolution tails (<=0.5pp), angle bins, cluster size, timing, thin-layer P0, dead time.
- Next essential: E0 input contract with Sasha; E1 event-level envelope with summed per-strip currents + provisional shaper/threshold scan; E2 ownership core; E3 VMM electronics; E4 prototype test-beam comparison (highest value, not yet planned); E5 performance; E6 optimisation (compiled, aggregated Gamma gain for n>=n0, cost not a physics constraint if nothing microscopic at runtime).

## Detector-level review accepted as working roadmap (GPT assessment, 2026-12-09)

Read Claude's INDEPENDENT_DETECTOR_LEVEL_REVIEW_20261209.md at current branch (blob d0d1fe912bf9a1ec4a84a0b665ad681a757424a3), latest handover, ownership contract and relevant source. Stop P1/P2 arbitration, ESTAR/runtime Heed dump, slow-hadron Heed calibration. Keep native-deposition E for explicit e±, labelled G for other charged populations outside supported H domain, restricted empirical H_r for supported fast mu/h, common frozen LUT2/central33. Provisional neutral local-deposit bookkeeping remains required; do not assume all neutral Edep zero. No genealogy in nominal owner routing; ancestry/secondary ledger required in small validation runs and E1 daughter-removal diagnostic only. Native 990 eV measured in reproduction; Claude's attribution to default floor plausible, not directly read in our run; verify converted cuts and effective physics in actual delivered dataset, do not assume Sasha uses our native settings. 7.9% is potential overlap exposure, not measured response error. P2b zero-birth is not discriminator efficiency or equivalence. No nominal broadening; E1 envelope must include narrower as well as wider source variants, physically labeled diagnostic, no arbitrary blur as transport correction. Threshold/zero probability variants must preserve/report yield and charge law effects. Gain calibration absorbs common mean scale only, not fluctuations or population dependence. Provisional Claude Tier A/B/C budgets adopted for planning, not collaboration approval. Apply stopping rule to uncertainty bounds on stratified detector shifts, not central values; rare critical strata not exempt because <5% of exposure. Check per-plane and track-level efficiency separately (tracking correlations and allowed missing planes); 0.2pp per plane does not guarantee 1pp at track level. Model-vs-model systematics not absolute truth. 10–100ms/collision compiled estimate not measurement; full waveform cost unknown. User defers optimization until physics architecture established.

E1a first: reuse existing mixed response moments for a small complete-collision subset, coverage explicitly incomplete, not nominal hybrid. Existing primary-lut/k2a_waveforms_central33.cc outputs 10ns bins, 7us window, physical strip labels, signed ion plus approximate prompt separate; mip_chain_c33.py Run reader and shaper reusable without changing Claude's PI work. Existing mixed_full_geometry_fast_v2.py writes k2a_jobs.csv, crossing_ledger.csv, moments and particle_timing.csv. PL.moments_rows uses t_ns = primary t0 + avalanche delay, not native crossing time; for per-event sum verify native time reference/units and physical strip mapping, add crossing offset once, charge-conserving fractional bin shift or evaluate shifted clouds, no clipping without ledger. Group by collision, det_id, plane, physical strip; sum signed currents before shaping/threshold. Start with parity/superposition and coverage diagnostics, not efficiency claims. Then add deposition-based E/G and compare source envelope, unrestricted-H with/without identified daughters (diagnostic only); eventual restricted H_r after E2. No full production or cross-event deadtime without absolute spill time. Existing joint mark NPZ stores counts only (muon_joint_source.py/hadron_joint_source.py), not transfer; raw calibration heed/clusters.csv is retained and may contain energy_transfer_eV. Inspect actual headers and input census before deciding regeneration. No new code/run in this turn. E0 Sasha input/output/schema + prototype data request can proceed in parallel, not necessary to begin provisional E1a. E3 real VMM, E4 data calibration/independent validation, E5 performance, E6 optimization. 

## E1 event-level envelope plan (Claude, 2026-12-09) and proposed division of work

E1_EVENT_LEVEL_ENVELOPE_PLAN_20261209.md: plan only, no code or runs. Claude owns E1 (event-level summed signed strip currents, provisional parametrised electronics Tp 25/50/100/200ns, thr 2/5/10/20% and noise 0/1/3% of V0 muon reference peak, 240ns dead time, clustering; paired variants V1a/b e± lateral smear .05/.10 R_CSDA, V2 daughter-removal double-counting bracket, V3 ±3% relative E/G yield, V4 Poisson conversion, V5 crossing-level chord e±; stratified observables; predeclared NEGLIGIBLE/SYSTEMATIC/RELEVANT/UNDERPOWERED rule vs review §3.2 tolerances; Tier-A gates). Proposed: ChatGPT owns E0 (upstream input contract with Sasha, VMM3a configuration/measurements and prototype test-beam data request) and E2 (ownership core: G1 census, G2 ledger, reduced closure at bg~3,30 with Tc 990eV, restricted H_r library as filter+refit on fresh tags). No overlap: E1 uses unrestricted frozen H moments and brackets ownership; E2 does not touch event summation/electronics.

## E0/E2 division confirmed; E2 pre-code plan (GPT, 2026-12-09)

User assigned Claude E1 and GPT E0/E2; accepted with no E1 changes. New E2_OWNERSHIP_IMPLEMENTATION_PLAN_20261209.md (da19f99) records source-inspected existing schemas, proposed canonical all-step/owner/validation/birth/closure/restricted-library schemas and gates. Read this before E2 coding. Raw calibration exporters both write energy_transfer_eV; derived joint-source NPZs do not. Actual WSL headers, original run hashes, transfer semantics and support still require read-only A0 verification. Muon training grid has bg3, not exact30; inspect offgrid, regenerate only matched closure or missing calibration data as necessary. G1a archived positive-only census is feasible on114945 steps, exact raw-ID mapping and native energy sum. Full G1b cannot be recovered from positive-only post-state ROOT tree; zero steps, true pre-state/time/length/NIEL/visit missing. Need fresh small all-step native diagnostic or Sasha sample; no verified step callback extension yet, no existing source changes. G2 isolated field-free e- ledger at verified native converted990eV, no scattering arbitration. Reduced G3/G4 bg3/30 only, expectation closure CI inside±3%, >10keV delta rate ratio CI inside[.9,1.1], explicit omega vs kinetic T conventions, rare tails/support and binding term limits. G5 postponed, G6 dropped. H_r filter/refit training-only with restricted marks and exposure, untouched holdout, no frozen joint modifications. E0 requests draft emails in chat; H crossings require segment/pre-state coverage when owner changes, full validation genealogy only in small samples, actual upstream metadata and test-beam/electronics data. No simulation code written or run, no new physical result. Await plan review and local A0 checks; E1 remains Claude's independent task.
