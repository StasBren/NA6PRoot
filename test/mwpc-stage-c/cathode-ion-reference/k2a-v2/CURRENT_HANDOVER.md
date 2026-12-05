# Current project handover — 2026-12-05

Start here in a new chat. This is a navigation/status document, not a substitute for the detailed logs and actual source. Update after each completed experiment: distinguish committed, compiled, executed, numerical pass, and physical validation. Do not assume local runs from commits. User runs commands in WSL. Preserve all frozen models and existing runs; use fresh tags, hash manifests, no silent overwrites. Repo StasBren/NA6PRoot branch dev/primary-lut-2100v-20261129.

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

## Immediate next commands — PI presentation priority

Claude's 977-muon full-waveform pipeline is committed/stub-tested; no actual WSL run confirmed. Check local outputs first:
```bash
ls -ld "$R/pi_c33_pilot_v1" "$R/pi_c33_977_v1" "$R/pi_c33_977_v1_send.tar.gz" 2>/dev/null
```
If not already completed, follow ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md using $PL (do not overwrite $P, which points to k2a-v2):
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
bash "$PL/run_mip_chain_c33.sh" check
bash "$PL/run_mip_chain_c33.sh" build
bash "$PL/run_mip_chain_c33.sh" pilot
# inspect actual pilot gates before full
bash "$PL/run_mip_chain_c33.sh" full
bash "$PL/run_mip_chain_c33.sh" root
bash "$PL/run_mip_chain_c33.sh" pack
```
Existing outputs/failure: inspect, do not overwrite. Send measured output/pack to Claude for independent review and presentation revision. Five topics: Landau-like Edep/primary counts/gain, current, integrated charge, amplified stand-in, 30–40% ion-charge fraction vs integration time/denominator. Same 977 microscopic archived births, not empirical source or LUT2; common old929 vs new accepted counts measured, not assumed. Larger completed 6M-parent native bank (2M each J/psi,phi,omega) independent Edep source, NOT 6M microscopic waveforms. 93k mixed benchmark only performance/coverage. Keep MUON_JOINT_V1 validation distinct from archived waveform plots. No need to wait for full hadron model.
For hadron work after/parallel: inspect installed alias/mass/charge definitions, then native momentum/path/energy-loss coverage, use clean nodes only for later training:
```bash
grep -n -A 160 'Track::SetParticle' "$HOME/na6p/src/garfieldpp/Source/Track.cc"
```
Pilot completed; do not rerun v1. No new calibration script yet. See chronological doc.

## Parallel PI task and remaining priorities

2026-12-05 Claude: independent review `INDEPENDENT_REVIEW_20261205.md` (pilot 51/192 vs continuation 91/576 differ at p≈1e-3 with the same generator — unexplained, zero-cost seed/dispersion audit proposed; combined 4% tail not confirmatory; joint holdout under-powered for ±5%; Ar+ mobility and absolute gain are the dominant PI caveats; no new simulation required before the PI talk). PI chain extended (figures 21–26: common vs expanded population, K2A-independent selection census, five explicit fraction definitions, Geant4 Edep with optional read-only 2M reference `run_mip_chain_c33.sh edep2m`). Still no WSL run of the 977 replay; start with `run_mip_chain_c33.sh status`.

Claude/Codex prepared 977 archived nonsealed microscopic muon full-waveform analysis (code present in branch; run result not yet supplied in this chat). Read ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md. Bypasses empirical source and LUT2; 7us/10ns, same archived births, explicit prompt approximation, provisional amplifier not calibrated VMM. Do not duplicate Claude work; share new findings if material. K2A textbook PDF and LaTeX in prior chat artifacts; no claim stored on GitHub.
1. Immediate muon mean-response development provisionally complete; MUON_JOINT_V1 preferred opt-in, no full production freeze. Retain unresolved spatial tails, bin-dependent bias, variance and timing qualifications. Long-chord regression crossing_00036742 remains blocked.
2. Hadron domain reconnaissance complete; native coverage and clean-domain calibration next; handle warnings, actual particle aliases, low-energy/curved/stopping tracks; no silent extrapolation. True Heed alternative where valid. Electron/positron model separate.
3. Independent full-crossing avalanche validation (true primary starts, microscopic vs LUT2, same conditions); independent S0 direct ion transport vs K2A for same ions, per-strip Q100/Q500/centroid/lead/reservoir convergence; separate physical and algebraic error.
4. Optimize source and LUT2 bottlenecks, not already fast K2A. Preserve numerical parity.
5. Electronics VMM3a, physical channel overlap/multiplex, shaping/threshold/noise/deadtime, occupancy, SHR/DHR efficiency/resolution. No absolute efficiency/occupancy claims yet.

## Detailed references (relative to k2a-v2)

LARGE_MIXED_VALIDATION_20261203.md — chronological measured results, commands, commits and limitations; WIDE_CENTRAL_KERNEL_20261203.md — geometry and kernel validation; HADRON_STRESS_20261203.md — stress checks and S0 reservoir; NA60_VMM3A_READOUT_CONTRACT_20261202.md — readout requirements. ../primary-lut/THESIS_METHODS_20261202.md and README.md — historical extraction, LUT construction, frozen methods; ../primary-lut/GEANT4_2M_DATASET_INDEX.md — original native samples. Use actual source schemas before editing. 
