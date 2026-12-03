# Wide central-anode kernel development — 2026-12-03

Continuation of HADRON_STRESS_20261203.md.

## Direct signal convergence — actual WSL COMPLETE

All 1024 previously saved independent RKF paths evaluated using frozen spectral weighting, local phase .37 mm, +/-5 strip offsets, unit ion charge, 10 ns bins. Maximum relative waveform L2 per starting condition:

| Central comparison | 100 ns | 500 ns | 7000 ns |
|---|---:|---:|---:|
| 9 vs 17 | .00179185875 | .00195192353 | .00167414169 |
| 17 vs 33 | .00179702623 | .00194950576 | .00167410605 |
| 33 vs 65 | .00179760297 | .00194986749 | .00167514173 |
| 9 vs 65 | .00213434721 | .00195544063 | .00167715472 |

Worst +/-3 in 9 wires .0339061,.0325196,.0273167; in 17 wires .00179841,.00194997,.00167487; in 33 wires .00213983,.00195658,.00167514. At +/-8 in 33 wires .00179731,.00194985,.00167514; 65 wires .00179703,.00194951,.00167411. Maximum discrepancy plateaus around .2% despite nanometre trajectory convergence; numerical floor plausible but not isolated. Tests transport-induced differences under same translated weighting model; no independent finite-chamber weighting, K2A or avalanche validation. Supports 33-wire central interior candidate and tested translation through +/-8, not arbitrary unvalidated distance or physical edges.

## New separate central33 build — committed, unexecuted

wire-convergence/central_grid.cc (91f3366), CMake target (f10934e), build_central.py (88a3814). Uses tested 33-wire Transport class, exports full RKF vertices (not sampled 10ns paths). Original 23 radii, theta midpoint grid, tau axis; same mobility, frozen spectral weighting table and prior S0 module hashes. Same float32 single-ion Green rounding and seven angular basis rows (K2A uses six). Stream one radius at a time rather than writing full Green table. Widen D provisionally to +/-11.56 mm at original grid spacing; check actual maximum local u against spectral LUT phase limit +/-12 mm. Separate output, no frozen model modifications, no evaluator change or recovered crossings yet.

```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
cmake -S "$WC" -B "$WB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL"
cmake --build "$WB" --target central_grid -j2
"$V" "$WC/build_central.py" --grid-bin "$WB/central_grid" --mobility "$MOBILITY" --tag v1
cat "$R/k2a_central33_v1/summary.json"
```

Output status BUILT_NOT_VALIDATED. Inspect transport.log if generator fails. New code not yet compiled/run. Next compare new kernel on existing moments, preserve original physical strip windows, inspect required D range of eight original wire refusals and eight new translated-D refusals, then independent direct weighting reference for actual wide sources. No silent extrapolation or strip truncation. Bounded radial pilot still needs output inspection. Electron/positron source, 100k benchmark, independent Heed/Garfield comparisons and LUT profiling remain prior to electronics. 


## Central33 build — actual WSL COMPLETE, not validated

User supplied k2a_central33_v1/summary.json BUILT_NOT_VALIDATED: 1656 full RKF paths, 2080478 vertices, D endpoints +/-11.56 mm, max local |u|=1.4623068606179817 mm, phase upper bound 11.7062306861 < 12 mm, K shape [7,2,1,23,137,200], float32 K ~33.66 MiB. 72 azimuth midpoints. K SHA256 4609f0a84749e4411d434f99dd7af46876928e3c771006bc509ebb9a5159dc33; KPHI0 29407e62190acaefc8cea7e7e8da5f619c76d9b4c4a614aa99cc2240b5271624; kernel.json 41f0433621e964c1bd90cade994f9f1f32b49f4aaec665c4ed2787e4cf9bfd2b; grid executable 6fb8bf3f35b6772c33bbc5c79a31ff5124a517c683e5b3f906b789ef4d1d168d; mobility f8611465d0a7157c698851c13bd9e5a1aad9366ffd0b3b7f780e53251a526cbe; spectral module 1bf2701a5c97a3732421b71faf8c7094a602c6e4868c92a2231d894974f77d31; spectral table 52624ebf8e9fd243e0a250937c40dd2f8c4fbd3cbc13a0c0458c187573d572e0. Files on user's WSL, no rerun needed.

## Central33 crossing audit — committed, not compiled/run

K2AStripEvaluatorCentral33.hh (40a6dd2), driver macro (3e02cdd), CMake target k2a_benchmark_central33 (a6284b8) links exact anode accumulation backend. Verify singleton wire 0 and physical_wire_count=33. Translate D_U by -0.3*k and D_V by +0.3*k after original per-primary strip shifts, preserve physical U/V window labels. Restrict patch-relative wire indices to [-8,8] because wider-field signal test sampled +/-8, +/-3; this is a candidate interior domain, not validation of finite chamber edges. Strict D, radius, finite/time checks remain; no radius omission, no recentering of physical strip windows, no extrapolation. If the widened D grid is insufficient, inspect actual blocked charges and required D before redesigning strip windows. Keep old frozen kernel as fallback.

central_event_audit.py (38340c0) verifies central kernel file hashes, compares all 4297 existing moments at 150ns to old sparse output (4286 old accepted/11 old refused), and long 7us controls (union of prior 37 and eight translated-D refusals and all 11 prior domain refusals, deduplicated). For both: same birth-charge census, physical channel/time labels, independent reconstruction of original strip windows; per-event ion/prompt L2, signed integrated Q100/Q500/Q7000 differences, peak-normalized max strip error, leading strip and centroid discrepancy; results by max abs wire. Separate outcomes COMPARED, RECOVERED_NOT_VALIDATED, NEWLY_BLOCKED, STILL_BLOCKED. No claim of accuracy for newly recovered crossings without independent direct-weighting reference. Compare timings as exploratory only (different model/backend; short old archived timing). New output $R/k2a_central33_event_audit_v1/summary.json status DIAGNOSTIC_ONLY. Source committed, WSL not compiled/run yet. No frozen data changed.

```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
PL="$REPO/test/mwpc-stage-c/cathode-ion-reference/primary-lut"
OPT="$R/k2a_sparse_build_v1"
cmake -S "$PL" -B "$OPT" -DCMAKE_BUILD_TYPE=Release -DPRIMARY_LUT_NO_ROOT=ON
cmake --build "$OPT" --target k2a_benchmark_central33 k2a_benchmark_sparse -j2
"$V" "$WC/central_event_audit.py" --build "$OPT" --tag v1
```

Next direct-weighting checks for actual wider-field sources (full microscopic birth records where available, matched effective cloud quadrature as a separate diagnostic if needed), radial pilot inspection, electron/positron source, 100k benchmark and held-out microscopic validation. No physical-model acceptance claimed. 


## Central33 event audit — actual WSL diagnostic complete

User supplied compact summary from k2a_central33_event_audit_v1/summary.json. 150 ns: all 4286 old accepted COMPARED, seven RECOVERED_NOT_VALIDATED, four STILL_BLOCKED, zero newly blocked (all eight translated-nine-wire D refusals resolved). 4293/4297=99.9069% of prepared K2A jobs, not efficiency/all crossings. 7 us selected 43 jobs: 32 compared, seven recovered, four blocked. Recovered IDs crossing_00001460,00001632,00003741,00003745,00004387,00006618,00008394; no old response reference, require independent microscopic comparisons. Still blocked 00001459 D_U_OUTSIDE_TABLE, 00003462/00006254/00006891 R_EFF_ABOVE_GRID. Radial omission not enabled. 
| Window | Max abs wire | N compared | Ion L2 median | p95 | max |
|---|---:|---:|---:|---:|---:|
|150ns|0|2857|1.89058863e-5|2.14838827e-5|2.53693628e-5|
|150ns|1|1323|8.86242885e-5|1.86801678e-4|3.55107409e-4|
|150ns|2|89|3.61863869e-4|1.13110990e-3|1.31695650e-3|
|150ns|3|17|1.79613081e-3|3.71809076e-3|5.05005957e-3|
|7000ns|0|6|1.77256787e-5|1.82246583e-5|1.83739905e-5|
|7000ns|1|13|7.50266022e-5|1.83959069e-4|1.85767845e-4|
|7000ns|2|4|3.25648241e-4|6.45878535e-4|6.92453261e-4|
|7000ns|3|9|2.04298654e-3|4.24459098e-3|4.86341544e-3|

Old sparse vs new central33 with aggregation evaluator computation time 2.237933121 vs 1.444769922 s at 150ns (1.549x, not same physical kernel, archive timing for old, includes seven additional evaluations). 7us 1.195553887 vs 1.659229258 s, old evaluates 32 accepted vs new 39; not a fair like-for-like speed comparison. Max observed old-vs-new ion waveform discrepancy .505% and .486%; not independent physical accuracy. Prompt, leading-strip, centroid and charge metrics in full CSV/JSON not yet inspected from user compact output. No production switch.

Read-only remaining_domain_audit.py (96cc223) reconstructs actual per-primary shifts and required D interpolation nodes for last 00001459, reports affected cloud charge (not missing strip charge), per-query plane and physical strip, checks archived radial pilot census and tighter controls without overwrite, summarizes Q100 leading/centroid/peak metrics. Run after git pull: `"$V" "$WC/remaining_domain_audit.py"`. The spectral phase limit is +/-12mm; conservative full-path D ceiling =12-.1*1.46230686=11.853769314mm. A wider D axis may only help if required interpolation nodes fit within that bound (or separately demonstrated phase coverage). A shift of coordinates cannot change D for a given physical cloud-strip pair. Changing which strips are evaluated is a new truncation/window policy, requiring tail/charge-sharing validation; do not silently clip/drop. If needed keep lone wide refusal explicitly for microscopic benchmark instead of delaying 100k campaign for a marginal extension. Existing radial pilot output was previously refused overwrite; verify archived result and integrate bounded omission separately with new central33, not assumed done. Next priorities unchanged electron/positron source, 100k fresh crossing benchmark and independent Heed/Garfield physics validation (include recovered seven, remaining D case, radial outliers and representative ordinary cases), profile LUT2 then electronics. No new physical evaluator changes in this step.


## Remaining domain audit — actual WSL result

00001459 proton, station 2, p=0.675233 GeV/c, chord 26.114739 mm, 325 clouds, birth charge 2371.317389 fC. One U query only: primary 381, wire -8, physical strip -175, original shift -6, nearest cloud-center shift -4, offset -5, r_eff=17.70998 um, birth charge 11.209148 fC (0.004726970847598797 of event birth charge, NOT missing strip signal). Required D_U max 11.5602426774942 mm, just 0.242677 um beyond old Dmax. Required interpolation nodes -9.35..11.73 mm, V -11.56..9.35 mm. One additional grid node each side suffices; phase safety 11.73+.1*1.4623068606179817=11.8762306861 <12mm. No window change, no clipping. All 4286 compared old-supported central33 crossings: Q100 per-strip error/peak max U .0052014485118299 V .0039935668680174, leading changes 0 in both, max abs centroid difference U 13.4083739566391 um V 11.01263435723596 um in strip coordinates. Not independent microscopic accuracy.

Archived original bounded pilot census consistent: 4297 jobs, 4286 strict accepted, 4289 bounded accepted. Three radial recoveries 00003462 (one cloud 0.0001602176634 fC, fraction 1.798306e-8), 00006254 (one cloud, fraction 4.129370e-7), 00006891 (two clouds 0.0003204353268 fC, fraction 1.177845e-8). All four r_eff=726.262775um, wire0; primary IDs 102,2,470/497 respectively. Tighter abs and rel controls all refused. ARCHIVED_CENSUS_CONSISTENT, not executable terminal PASS proof. No cutoff inferred from radius alone. 

## Final central33 domain extension and combined pilot — committed, not executed

extend_central.py (e9a9760) builds k2a_central33_v2/kernel by verifying old kernel hashes and full RKF vertex hash, reusing exact prior weighting table/module, r/theta/tau and trajectory samples. Adds only two D endpoints +/-11.73mm (139 nodes); original 137 nodes copied bitwise and checked for both K and KPHI0. Phase guard remains; no Garfield transport or new avalanche generation. Old kernel remains unchanged. New status BUILT_NOT_VALIDATED. 
K2AStripEvaluatorCentral33Bounded.hh (47c35f0) ports explicit opt-in bounded radial policy to central33; default strict, only R_EFF_ABOVE_GRID sole blocking bit, finite nonzero retained charge, <=.001fC and <=1e-6 relative, original cloud/group/strip windows and blocked charge/status retained. No unsupported wire/D omission. Combined driver k2a_central33_combined_pilot.cc (e730b7b), target (3c56228), compares old central33 v1 strict, extended strict, extended bounded on identical all 4297 jobs using 150ns 10ns-bin ion+prompt waveforms. Requires all 4293 prior usable unchanged to floating tolerance (atol 1e-9 fC/ns + rtol 1e-10; changing origin introduces tiny roundoff even with identical node values), recovers only 00001459 through extension, all 4294 extended strict usable unchanged exactly with omission enabled, three radial recoveries with tighter negative controls, zero remaining blocked, original strip labels preserved. Audit outputs crossings.csv, omitted_clouds.csv, recovered_strip_charges.csv (Q100 for radial recoveries). Expected PASS_CENTRAL33_COMBINED_DOMAIN_PILOT, not yet measured. All outputs fresh, no production dispatch changed. Physical ion integrated charge bound only, not shaped/instantaneous/prompt error bound. The eight wide crossings and all radial cases remain targeted microscopic checks; central33 candidate still not independently validated. 
WSL:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$WC/extend_central.py" --tag v2
cmake -S "$PL" -B "$OPT" -DCMAKE_BUILD_TYPE=Release -DPRIMARY_LUT_NO_ROOT=ON
cmake --build "$OPT" --target k2a_central33_combined_pilot -j2
"$OPT/k2a_central33_combined_pilot" "$R/k2a_central33_v1/kernel" "$R/k2a_central33_v2/kernel" "$R/mixed_fast_10000_v1/k2a_jobs.csv" "$R/k2a_central33_combined_pilot_v1"
```
After this finite domain check prioritize electron/positron Heed source support (do not apply muon model), integration into fresh mixed campaign, old/new identical-source comparison, independent held-out microscopic cases, LUT2 profiling and optimization, electronics afterward. No additional kernel optimization without measured need.


## Combined central33 v2 domain pilot — actual WSL PASS

User supplied terminal PASS_CENTRAL33_COMBINED_DOMAIN_PILOT strict_accepted=4294 radial_recovered=3 longitudinal_recovered=1 still_blocked=0 kernel_id=44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97. All 4297 prepared sources computed, 4294 strict and 3 with bounded radial omission, not 100% detector efficiency or all native crossing coverage. 00001459 recovered through D extension; 00003462 and 00006254 one cloud each .000160218fC, 00006891 two .000320435fC. Maximum central33 v1 vs extended strict waveform absolute difference 7.1054273576010019e-14 fC/ns, relative L2 1.9398315609833722e-15. All prior 4293 usable preserved to floating tolerance; strict vs bounded unchanged exactly where strict usable. Combined driver also checked tighter omission negative controls and preserved channel windows. Numerical/domain development stage closed on this development sample; independent microscopic physics accuracy still pending, including eight wide recoveries, physical edge limits and radial omissions. Do not conflate exact optimization with physical changes. Retain all previous kernel versions.

## Electron/positron candidate mixed chain — committed, not compiled or executed

New phaseA_heed_native_mixed_v2.cxx (e872d41), target mwpc_heed_native_mixed_v2 (29ec90a). Retains existing native-chord Heed hadron source, adds PDG 11 -> e-, -11 -> e+; electron minimum entrance momentum 1 MeV/c provisional exploratory guard (hadron unchanged 30 MeV/c), not a physical ionization threshold or validated applicability criterion. Existing L>.05mm and geometric domain checks retained; failures recorded. Uses species-specific TrackHeed and transported delta-electron conduction starts, NOT empirical muon primary model. Same single thermalized electron LUT conditional on local start. Verify installed Garfield Track::SetParticle and TrackHeed particle dispatch locally, review Heed log; public older source confirms e-/e+ aliases but installed version must be checked. Straight native chord at entrance p does not reproduce low-energy scattering/stopping, gas steps, or microscopic electron energy-loss history. Native Geant4 secondaries plus independent Heed delta transport may have overlapping ionization contributions; check Geant4 production cuts/energy accounting before quantitative occupancy; retain separate tracks and ancestry. No physical coverage claim for newly supported species.

New k2a_batch_central33_100ns (2d9cdd7,4bcd6a5), optimized endpoint using central33 bounded header and anode aggregation; explicitly reports omitted_fC/omitted_clouds and original status; 100ns single-bin integrated ion charge, not waveform electronics. Candidate mixed_full_geometry_fast_v2.py (6059d10), all native rows, existing source/LUT gates plus central33 v2 array hashes and combined pilot census, expected central kernel ID enforced by batch. Runs original K2A batch and new endpoint batch on identical moments, preserves unknown blocked charge as blank in ledger, separates omitted count, common accepted Q100 L2/absolute error, per-stage timing and electron statuses. Adds seed option, defaults old 202612037 for reproducibility on existing bank; fresh campaign use distinct seed. Keeps entrance/exit p and angular changes for e/positron domain audit. Original runner and frozen sources untouched. First run on existing 8897 crossing transport bank, not fresh Geant4. Existing sample 4597 e+/e- previously unsupported; inspect actual coverage and low-momentum/domain/failure counts, physical accuracy not established. Old and new K2A compute timings differ in physics and time window (old 150ns waveform for Q100 vs new endpoint); compare same-output Q100, retain full-waveform benchmarks separately. 
WSL:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
MB="$R/mixed_heed_build_v1"
cmake -S "$REPO/test/mwpc-avalanche" -B "$MB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$HOME/na6p/install/root"
cmake --build "$MB" --target mwpc_heed_native_mixed_v2 -j2
cmake -S "$PL" -B "$OPT" -DCMAKE_BUILD_TYPE=Release -DPRIMARY_LUT_NO_ROOT=ON
cmake --build "$OPT" --target k2a_batch_central33_100ns -j2
ARGS=(--transport "$R/mixed_full_geometry_10000_v1" --out "$R/mixed_fast_10000_v2" --heed-bin "$MB/mwpc_heed_native_mixed_v2" --central-bin "$OPT/k2a_batch_central33_100ns")
"$V" -m py_compile "$P/mixed_full_geometry_fast_v2.py"
"$V" "$P/mixed_full_geometry_fast_v2.py" check "${ARGS[@]}"
"$V" "$P/mixed_full_geometry_fast_v2.py" run "${ARGS[@]}"
```
Then inspect summary.md, summary.json electron_coverage and timing.json, heed.log. New integration unexecuted. Next fresh ~100k native crossing campaign (distinct from 100k PbPb collision events), original/new on identical moments, microscopic references including e+/e-, profile LUT2, electronics only after model validation.


## Electron-capable mixed v2 — actual WSL COMPLETE

User supplied summary.md and timing.md from mixed_fast_10000_v2. Same native transport 10819 generated primary hadrons+signal muons, 8897 chamber crossings. Outcomes K2A_COMPUTED 7181 (80.7115% all native; was 4286/8897=48.1735%), OUTSIDE_HEED_SOURCE_DOMAIN 883, GEOMETRY_BLOCKED 790, K2A_BLOCKED_DOMAIN 36, NO_PRIMARY_ELECTRONS 5, NO_AVALANCHE_CLOUDS 2. No unsupported PDG, no reported source/LUT failed status in this sample. Prepared K2A job coverage 7181/7217=99.5012%; not physical detector efficiency. Station native/computed MS0 3079/2449, MS1 2587/2035, MS2 1182/959, MS3 1007/834, MS4 523/452, MS5 519/452. Dominant new refusals upstream; actual causes/PDG, momentum distribution and 36 K2A statuses not yet inspected. Do not presume all refusals caused by minimum p or short chord before inspection.
Measured stage-summed response compute timing (includes partial early refusals, not full wall latency), PDG n/mean/median/p95/p99/max ms:
-321 10/7.90152/7.4556/9.76421/9.92291/9.96259; -211 245/7.7362/7.40659/9.67015/12.695/14.1797; -13 1650/2.16685/1.92116/3.45709/8.07613/21.4654; -11 876/8.306/7.79134/11.5048/17.0781/54.0306; 11 2932/5.80697/7.37191/10.4103/14.6817/26.1161; 13 1607/2.19611/1.88051/3.70866/8.43843/21.1411; 211 193/7.95332/7.5328/9.82346/12.482/38.1482; 321 58/7.55207/7.21758/8.64537/13.4397/16.7541; 2212 533/10.5783/8.05625/19.6231/43.5128/177.18; 1000010020 3/12.6672/12.9342/13.3629/13.4011/13.4106. (User terminal PDG 13 max 21.1411 rounded from 21.1411? actual supplied 21.1411; preserve original timing.md as authoritative.) Old/new mean improvements ~2.22x mu+,2.23x mu-,1.51x pi+,1.48x pi-,1.86x p,2.18x d across separate runs. Successful-only electron stage timing and paired old/new Q100 metrics remain to inspect. 
Read-only mixed_v2_domain_audit.py (e14bff1) joins exact native identities, reconstructs p from entrance vector even for geometry refusal, prints PDG/status cross tabs, p and chord bins, geometry reason, overlapping Heed guard flags, all 36 K2A refusal IDs/status, paired common-accepted old/new integrated charge metrics and times, successful-only e+/e- stage timing. Run `"$V" "$P/mixed_v2_domain_audit.py"`. No model changes. Low-energy e+/- primary physical validation still pending. Next fresh ~100k native crossing campaign after reviewing these counts; retain actual collision IDs, all blocked/no-signal rows. No requirement to force 100% all-species coverage by weakening guards.

## K2A disk housekeeping (user requested)

archive_k2a_benchmarks.py (d7708de) is a conservative reversible archive tool, plan mode by default. Exact allowlist of 11 redundant completed diagnostic waveform CSVs from sparse parity, anode parity and translated central-wire audit. Verify completed combined pilot/mixed run and each diagnostic summary gate. Archive one file at a time with gzip (level 3), SHA256/size verification after decompression, metadata sidecar, source change checks and no overwrite, then unlink verified original. Restore byte-identical CSV on demand, gzip retained. No recursive deletion, no wildcard deletion, no kernel/Green/LUT arrays, full RKF paths, ROOT data, ledgers, moments, active sparse_150/sparse_7000 replay inputs, manifests, summaries, metrics or logs touched. Actual disk usage and savings unknown until user's WSL plan/apply. Run only with completed diagnostics idle. Temporary free space required for largest compressed file. Old audit tools that read archived filenames require restore first; active mixed and central audits retain inputs. Source committed, not executed on WSL, no actual files deleted here.
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
"$V" "$P/archive_k2a_benchmarks.py" plan
"$V" "$P/archive_k2a_benchmarks.py" archive --apply
# if needed:
"$V" "$P/archive_k2a_benchmarks.py" restore --apply --only k2a_anode_parity_v1
```


## Mixed v2 domain audit — observed WSL, 2026-12-03

All 883 OUTSIDE_HEED_SOURCE_DOMAIN are the provisional p<1 MeV/c guard (866 e-,17 e+); none due to reconstructed length/gas endpoint guard. All 790 GEOMETRY_BLOCKED carry generic Geant4 chord/length mismatch message: 787 e- (784 L<.05mm,3 L>=100mm),2 e+ (one each),1 mu- (short prior case). The existing message combines range and mismatch, not evidence of incorrect coordinate transform. 3719 e- total and 878 e+ total; p>=1 MeV/c: e- 2035/2072 computed, e+ 849/861 computed; 2884/2933 combined. Physical primary-ionization accuracy not demonstrated; maintain guards and report unknown response. All 36 K2A refusals e-/e+ (27/9), all WIRE_NOT_IN_KERNEL, 34 also D_U_OUTSIDE_TABLE (31 both U/V), seven additionally informational T_AFTER_WINDOW. Chords 26.724937..98.909782 mm, p 1.098984..56.090250 MeV/c, n_clouds 82..611. Preserve all actual refusal IDs and moments in mixed_fast_10000_v2/crossing_ledger.csv and moments/. No new radial failures; do not expand wire/D domain or discard tail strips just for coverage. 7 no-source/no-cloud outcomes separate from model failures. Low energy native short segments, scattering, stopping and energy-loss/secondary bookkeeping require independent validation, especially Geant4/Heed double counting.

Old accepted 7009, common 7009, new 7181, bounded accepted 3. Common total Q100 relative L2 U .0008655350353417996, V .0008415519709844097; max absolute delta U 2.755663808966915 fC V 2.746216852971088 fC. Common-accepted evaluation seconds old 20.092654139 new .373328982 (~53.82x same Q100 observable, not full waveform speedup; old computes 150ns waveform, new endpoint). Stage wall s setup .670661273, Heed 25.417219317, LUT preparation 25.751310042, new K2A batch 1.222425719, old K2A batch 21.548516504, total before report including old 74.976032584. Optimized chain stage sum 53.061616351 (not full simulation wall time). Successful-only e- n2035 mean source/LUT/K2A/total compute ms 5.8294504/2.2761501/.06376884/8.1693694; e+ n849 5.8729823/2.4777261/.06754424/8.4182526. Main bottlenecks now source and LUT preparation (includes I/O), no further K2A acceleration priority. Preserve frozen model and no implied detector efficiency.

## Fresh large crossing campaign — runner committed, execution pending

run_mixed_100k_crossings.sh (8363d32) separate from original approximate generated-particle runner. Target interpreted as approximately 100k native gas crossings, not 100k PbPb collisions and not exact count or generated-particle count. Uses measured 13 complete events /8897 crossings /10819 generated particles, hashes pilot crossing CSV and plans ceil(100000/(8897/13))=147 complete fresh collisions; expected ~100605 crossings and ~122338 generated particles. Seed 202612038, same 40 AGeV parametric cocktail, full staggered chambers, gas-step/reference-plane storage and zero-hit event preservation, one worker, no thinning/truncation to exact target. Native bank output $R/mixed_crossings_100000_v1. Reuses prior validated full geometry export workflow; timing redirection adjusted, still existing recovery logic. New script not executed on WSL yet. Keep guard values unchanged for benchmark, preserve unsupported and all other statuses, comparison on identical LUT2 moments. Existing v2 mixed runner accepts new transport source and independent response seed 202612038, writes $R/mixed_fast_crossings_100000_v1. Original K2A and central33 bounded outputs, per-crossing and per-track timing and input provenance retained. Before large run use reversible K2A archive plan and disk free inspection (actual disk needs not measured). Full native ROOTs and worker output retained. No destructive cleanup of model inputs. 
Commands: `bash -n "$P/run_mixed_100k_crossings.sh"`; `bash "$P/run_mixed_100k_crossings.sh" plan v1 100000`; `bash "$P/run_mixed_100k_crossings.sh" run v1 100000`; `bash "$P/run_mixed_100k_crossings.sh" export v1 100000`; inspect transport_summary.json then mixed v2 check/run with --transport "$R/mixed_crossings_100000_v1" --out "$R/mixed_fast_crossings_100000_v1" --heed-bin "$MB/mwpc_heed_native_mixed_v2" --central-bin "$OPT/k2a_batch_central33_100ns" --seed 202612038. All prior outputs preserved. Subsequent stratified held-out microscopic references must include ordinary crossings, wide cases, low-energy/short tracks and radial tails. Need verify primary source and avalanche statistics separately from K2A vs direct ion weighting, fixed field/no space charge, finite chamber edge limitations. 


## Fresh large crossing campaign — actual WSL transport/export PASS

2026-12-03 user terminal: $R/mixed_crossings_100000_v1, 147 complete events, seed 202612038, generated 120859 primary hadrons +294 signal muons =121153, 93158 native gas crossings, 35737 distinct gas-reaching (event,track) pairs. 93158 is the actual denominator; no top-up or trimming planned. All 298 physical chambers hit, station chamber counts 32/20/42/42/72/90, station crossings 32706/25621/12532/11151/5554/5594, station unique tracks 23019/18874/10501/9750/4925/4980 (not additive). Native CSV SHA256 0436d081b1ec50106fee919d7304d9806300bd328dcbcaa26e9d222846824292. Transport 2999.883s (~50min), 24.7611119823694ms per generated particle amortized, 20.407367346938776s per event. Timing redirection still empty; fallback recovered terminal time from transport.log successfully; no data loss. Kept worker output .transport_workers_8ff57q51/worker000 per log, preserve gas steps and reference planes. PASS full native all-species crossing export; zero-hit events retained in ROOT. All counts are crossings rather than independent particle events, not calibrated occupancy.

Aggregated PDG census: {"11":37091,"13":17754,"211":2457,"321":592,"2212":5752,"3222":1,"1000010020":43,"1000010030":2,"1000020040":1,"1000080160":1,"1000120240":1,"1000140280":1,"1000180400":1,"-13":18074,"-11":9083,"-211":2217,"-321":87}. Unsupported by current v2 source: [["3222",1],["1000010030",2],["1000080160",1],["1000120240",1],["1000140280",1],["1000180400",1]]; retain explicitly as UNSUPPORTED_PDG, no reuse of incorrect species aliases. Do not change model parameters after seeing fresh sample. Next execute existing mixed_full_geometry_fast_v2.py check/run with --transport "$R/mixed_crossings_100000_v1" --out "$R/mixed_fast_crossings_100000_v1" --heed-bin "$MB/mwpc_heed_native_mixed_v2" --central-bin "$OPT/k2a_batch_central33_100ns" --seed 202612038. Same LUT2 moments to old/new K2A, explicit missing outcomes. Check disk availability; prior reversible cleanup optional, preserve all native banks and moments for reference selection. No response computations on fresh bank reported yet. Physical validation and full-waveform reference comparisons still pending.
