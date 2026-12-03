# Slow charged hadrons / light ions: detector-material and primary-ionization stress

**3 December 2026. Status: native build/runtime preflight passed in WSL; isolated stress binaries and physics execution not yet confirmed.** This is a bounded source-validation pilot, not a claim that a pion, proton, deuteron or alpha produces a validated K2A strip waveform.

## Why this test (and why TWO simulation levels)

The seven-wire, 23-radius K2A cloud response has now been validated against genuinely independent 2100 V microscopic S0 on 44 of the original 46 previously radial-outlier blocked nonsealed muons and both original unsupported-wire muons; the one full-11×11 wire-outlier gave 0.4412% waveform L2 and 0.16% signed 100ns charge difference. The 44-event radius ensemble had median 0.56% waveform L2 and maximum 0.839%, no leading-strip mismatch at 100 or 500 ns, and maximum absolute 100ns relative integrated charge discrepancy 0.266%. These support using K2A on ordinary muon-like **input cloud moments** for now, without more broad muon S0 campaigns.

K2A is a linear **ion-cloud response conditional on the source cloud moments**. The original Heed-primary LUT and empirical Poisson cluster generator were trained on **muons**. For a slow charged proton, deuteron, alpha or hadronic recoil, it is invalid to scale muon ionization or sample muon clusters and present them as independent species validation. The physics source must be species-appropriate first. Saturation, space-charge, discharge/streamer, gain quenching and real VMM3a deadtime are **not** simulated by K2A, which assumes linear ion induction on frozen field/weighting maps. Very dense avalanche bursts may break this assumption before any K2A numerical domain failure.

NA60+/DiCE's muon spectrometer sits after a thick hadron absorber, with a further absorber before downstream MS stations. Low-momentum *target-origin* hadrons cannot simply be assumed to arrive at a muon chamber. The local slow-ion gun is a deliberately exaggerated **if it reached the chamber** test; the full detector event must separately establish the flux and species/energies of absorber punch-through and material-produced secondaries. A primary charged particle with low momentum can stop in FR4/honeycomb/Cu before reaching the gas; this is a physics outcome, not a failed generator.

## Existing generators discovered

1. \`test/genDimuonBgEvent.C\`: NA6PRoot parametric **Pb–Pb π−, π+, K−, K+, proton** cocktail and forced signal (enable **Bg=true**), with parameters available for **40 and 158 GeV/n** in the source. It is not a correlated heavy-ion event generator with spectator fragments; especially 158GeV proton parameter placeholders are suspicious, so the small pilot runs at **40GeV/n** only. Existing Stage-C 2M-parent campaign used **Bg=false**, so it **does not contain the target hadronic background**. No re-use of pure-muon ROOT gas hits as background truth.
2. \`test/mwpc-particle-gun/mwpc_gun.C\` and \`mwpc_particle_gun.cxx\`: isolated real prototype MWPC ROOT/TGeo geometry, material navigation and Geant4 **FTFP_BERT**, now supports PDGs ±13, ±211, ±321, ±2212, **1000010020 (deuteron)** and **1000020040 (alpha)**. These last two can fail in Geant4VMC nuclear PDG registration even with correct input nuclear masses; treat that as a **FAILED PHYSICS SETUP** in the log, not a particle reaching the gas. Existing muon gun default and muon all-gas-entry smoke PASS condition are preserved.
3. \`test/mwpc-avalanche/phaseA_heed_hadron_stress.cxx\`: standalone **original gas injection** of \`mu-, pi±, K±, p, pbar, d, alpha\` using native \`Garfield::TrackHeed\`, Ar(70%)/CO2(30%), 293.15 K, 760 Torr, +2100V, pitch 3mm, wire diameter 30µm, 3+3mm gap; seeded and limited clusters. Counts actual Heed primary-ionization clusters, conduction electrons and transferred energy **without** drift-to-wire, avalanche or K2A. A small number of independent three-track trials is illustrative, not a rate or fitted ionization spectrum.

External references: official NA60+/DiCE detector-study website (absorber and muon system); Geant4 FTFP_BERT physics-list reference; Garfield++ \`TrackHeed::SetParticle\` lists all supported light charged hadrons/ions.

## Build once in the correct installed NA6PRoot and Garfield environment

Source the EXACT Stage-C native simulator built/installed from this checkout and use its Geant4/ROOT libraries. Do **not** link an older NA6PRoot executable against a newer incompatible \`simLib\`. If activation fails, stop; do not overwrite previous original production install.

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129

REPO="$(pwd -P)"
P=test/mwpc-stage-c/cathode-ion-reference/k2a-v2
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
export REPO NA6P_STAGEC_REQUIRE_ROOT_HADD=1
source test/mwpc-stage-c/activate_pi_stagec_env.sh

# Geant4 real MWPC material navigation; no modification of source install
cmake -S test/mwpc-particle-gun -B "$R/hadron_stress_geant_build_v1" \
  -DCMAKE_BUILD_TYPE=Release \
  -DNA6P_INSTALL="$NA6P_STAGEC_INSTALL_PREFIX"
cmake --build "$R/hadron_stress_geant_build_v1" --target mwpc_particle_gun -j 2

# Garfield++ TrackHeed ionisation, separately built isolated target.
# CMAKE_PREFIX_PATH supplements the existing ROOT/FairRoot/Geant4 environment.
cmake -S test/mwpc-avalanche -B "$R/hadron_stress_heed_build_v1" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$HOME/na6p/install/garfieldpp;$NA6P_STAGEC_INSTALL_PREFIX"
cmake --build "$R/hadron_stress_heed_build_v1" \
  --target mwpc_phase_a_heed_hadron_stress -j 2

"$V" -m py_compile "$P/hadron_stress_panel.py"
"$V" -m unittest discover -s "$P/tests" -p 'test_hadron_stress_panel.py' -v
~~~

If cmake cannot find Garfield, use the actual preexisting Garfield CMake installation prefix or source your previously validated Garfield environment; do not install an arbitrary new version just for the pilot.

## Run independent Geant4 and Heed slow-particle stress probes

13 scenarios: mu− at total p=3.0GeV/c as control; π+ 0.15/0.50; K+ 0.20/0.60; p 0.15/0.35/1.0; pbar 0.40; deuteron 0.30/1.0; alpha 0.30/1.0 GeV/c. **All momentum values are total laboratory momentum, not momentum per nucleon.** Each case uses 8 injected tracks through Geant4 and 3 independent true-Heed tracks from inside gas. The statistics are intentionally tiny; only pathological source multiplicity, material stopping and basic software stability are in scope.

~~~bash
"$V" "$P/hadron_stress_panel.py" plan --tag v1
"$V" "$P/hadron_stress_panel.py" run --tag v1 \
  --geant-bin "$R/hadron_stress_geant_build_v1/mwpc_particle_gun" \
  --heed-bin "$R/hadron_stress_heed_build_v1/mwpc_phase_a_heed_hadron_stress" \
  --max-generator-seconds 180

cat "$R/k2a_v2b_hadron_stress_v1/summary.md"
~~~

Every case has a fresh \`cases/<scenario>/\` directory with original \`geant/events.csv\` and \`geant/gas_steps.csv\`, the true Heed \`heed_tracks.csv\` and \`heed_clusters.csv\`, all run logs and individual status. Failed deuteron/alpha ion registration and extreme Heed cluster-census caps are marked as failures/incomplete rather than interpreted as zero signal. No original 2100V muon data are touched. One source is not reweighted into the other: they have different geometry/transport assumptions.

## Ten-event full target→absorber→MWPC smoke

The existing **native parametric** PbPb generator is activated with **Bg=true**, unlike the frozen signal-only source campaign. This tests the actual *route* through all apparatus materials and both absorbers, with real Geant4 FTFP_BERT transport and saved native gas-step ROOT data. It does NOT model spectator fragments with realistic correlations, and 10 events do not give sufficient statistics for occupancy, flux or rare heavy-ion tails.

~~~bash
bash "$P/run_hadron_bg_full_geometry_smoke.sh" check v1
bash "$P/run_hadron_bg_full_geometry_smoke.sh" run v1

cat "$R/k2a_v2b_real_hadron_bg_v1/scope.txt"
~~~

The native generator/hook and Geant4 executable/loaded lib hashes are saved. ROOT \`MCKine.root\`, \`HitsMuonSpec.root\`, \`geometry.root\` and their raw-worker files are retained, enabling a **later PDG/track-ancestry match** to each gas hit. Note that generated hadrons and actual MWPC gas crossings are distinct populations; the muon/secondary selection and remapped ROOT track IDs require explicit reconciliation.

## The real K2A hadron question: phase 2, conditional on phase 1

After the first Heed/Geant4 source panel, choose the most extreme **gas-reaching** charged species and momentum (plus typical muon). Use the actual Heed conduction-electron positions and times as seed input to the existing +2100V Garfield++ **AvalancheMicroscopic**, preserving all primary-electron and ion-birth counts; reduce the sample or stop if per-track size is prohibitive. Group the true avalanche ion births into \`(primary,collecting wire)\` clouds using the exact unchanged \`BirthMoments\` / \`MomentAccumulator\` pipeline, **then** pass those moments to the same frozen seven-wire K2A evaluator. Report blocked statuses \`WIRE/R_EFF/D\`, runtime, total true ion gain, peak per-cloud ion count and induced U/V ion charge; compare against S0 on a small number of cases if scientifically required.

Do not use Geant4 gas Edep as a surrogate for a specific micro-ionization electron cloud, duplicate muon primary templates for alphas, or silently extrapolate K2A beyond its calibrated wire/radius/\`D\` domain. Also do not claim that passing K2A's linear numerical checks establishes space-charge stability or absence of discharges. It would be scientifically invalid to conclude actual NA60+ MWPC occupancy or post-absorber ion flux from only the direct-to-chamber panel.

**No electronics simulation until K2A/avalanche physical source is assessed, by user's request.**


## WSL execution checkpoint — 2026-12-03 (K2A 3)

User terminal evidence: all three Python panel tests passed and the 13-case v1 plan was written. Initial execution stopped before either generator ran because the isolated Geant4 gun executable was absent. Native preflight initially failed because only the old NA6PRoot-mwpc CMake build existed. A separate Release build/install was configured for this checkout, using the existing dependency installations. Pythia8 discovery initially failed (FindPythia8.cmake uses PYTHIA8 or explicit PYTHIA8_LIBRARY/PYTHIA8_INCLUDES); the precise successful Pythia8 fix was not captured in the supplied terminal log.

Confirmed paths on WSL:
- Source: `~/na6p/src/NA6PRoot-primary-lut-2100`
- Native build: `~/na6p/build/NA6PRoot-primary-lut-2100` (export NA6PBUILDDIR to this path)
- Native install: `~/na6p/install/NA6PRoot-primary-lut-2100`
- ROOT: `~/na6p/install/root`; Geant4 11.4.2; Geant4VMC 6.8.0; VGM 5.4.0; VMC 2.1.0.
- Runtime activation and full-geometry `check v1` explicitly PASSED: ROOT/hadd consistency, native executables and library discovery, Bg=true parametric PbPb 40 AGeV configuration. No physics simulation was launched by that check.

Next: run full-geometry smoke v1, build the two isolated hadron executables and resume the existing stress v1 plan (do not repeat plan). For isolated gun configure, use the explicit dependency CMake package paths from the new native cache if package discovery fails. For Heed configure include both the existing Garfield and ROOT prefixes. No hadron physics results, validated hadron waveforms or occupancy claims yet. Frozen muon/K2A reference data remain outside these runs.


### Full-geometry transport execution — PASS (2026-12-03)

User terminal confirms `run_hadron_bg_full_geometry_smoke.sh run v1` completed with `PASS 10 full-background Geant4 events; original ROOT truth preserved.` Native command used one worker, seed 202612031, `-n 10`, `--doDigitization false`, `beam.energyPerNucleon=40`, and `genDimuonBgEvent.C+(1,"Jpsi",0.,5.,0.,6.,true)`. Output directory: `~/na6p/primary_lut_2100_runs/k2a_v2b_real_hadron_bg_v1`. Wrapper also reported retaining worker output. This establishes successful execution and the runner's output-file checks, not independent verification of ROOT tree content, event counts, PDG composition, ancestry or gas-step momentum. Next inspect ROOT files and reconcile worker truth track IDs to gas steps; no background-rate, occupancy or hadron K2A claims. Isolated stress panel execution remains unconfirmed. `tail -f` may remain open after the completed run; Ctrl+C exits the log viewer only.


### Isolated charged-particle stress v1 execution — PARTIAL PASS (2026-12-03)

User supplied the completed summary from `~/na6p/primary_lut_2100_runs/k2a_v2b_hadron_stress_v1/summary.md`. All 13 Geant4 scenarios returned PASS; all 13 TrackHeed scenarios returned FAILED, including the muon control. Both binaries were thus runnable by the panel's executable-file preflight, but the reason for Heed failure is not yet known. No Heed primary yields are available.

| Scenario | Primary gas-entry fraction | Total gas Edep, keV (8 injections) |
|---|---:|---:|
| muon_control_3p0 | 1 | 7.95401 |
| pi_plus_0p15 | 0.875 | 14.7952 |
| pi_plus_0p50 | 1 | 9.72582 |
| kaon_plus_0p20 | 1 | 39.2407 |
| kaon_plus_0p60 | 1 | 28.1738 |
| proton_0p15 | 0 | 0 |
| proton_0p35 | 1 | 53.2269 |
| proton_1p00 | 1 | 10.6447 |
| antiproton_0p40 | 1 | 43.6357 |
| deuteron_0p30 | 1 | 340.345 |
| deuteron_1p00 | 1 | 40.674 |
| alpha_0p30 | 0 | 0 |
| alpha_1p00 | 1 | 504.901 |

Mean gas Edep per injected particle (including zero-deposition shots): muon 0.9943 keV, deuteron 0.30 GeV/c 42.543 keV (~42.79x control), alpha 1.00 GeV/c 63.113 keV (~63.48x control). These are small-sample total gas deposition observations, not primary-only dE/dx, Heed electron yields, avalanche gains, post-absorber rates or K2A waveforms. Primary non-entry is observed for the 0.15 GeV/c proton and 0.30 GeV/c alpha; actual stopping mechanism requires track-level inspection.

Next diagnose the shared Heed failure using `cases/muon_control_3p0/heed.log`, `cases/alpha_1p00/heed.log`, return codes and elapsed times in `status.json`, executable ldd and Garfield/Heed environment variables. Preserve v1 unchanged; recover Heed in a separately versioned run after identifying the cause. No new physics implementation is justified until the logs are examined. Full-geometry ten-event run also passed earlier; particle composition analysis remains pending.


### Heed v1 failure diagnosed; first-order physics scope (2026-12-03)

All 13 Geant4 return codes were 0. All 13 Heed return codes were 127, elapsed 0–0.02 s. Muon and alpha logs explicitly show dynamic loader failure for libHeed.so; ldd also reports libMagboltz.so.11, libneBEM.so and libDegrade.so.3 missing. The environment contains MWPC_GARFIELD_LIB_DIR=/home/stanm/na6p/install/garfieldpp/lib, but that variable alone does not configure the dynamic linker. Proposed recovery: export LD_LIBRARY_PATH="$MWPC_GARFIELD_LIB_DIR:${LD_LIBRARY_PATH:-}", verify ldd, run the three-track muon control in a separate output directory, then plan/run a fresh v2 panel with unchanged generator seeds and configurations if successful. Preserve v1. Recovery has not yet been confirmed; no TrackHeed physics calculation was started in v1.

User decision: neglect space charge, gain suppression and avalanche–avalanche interactions in the first-order detector model. Treat these as explicit limitations, not as demonstrated negligible effects in highly ionizing tracks. Continue species-appropriate primary ionization, independent microscopic avalanches and fixed-field K2A/S0 comparisons; no separate nonlinear plasma study is required at this stage. Passing linear response validation does not establish real chamber behavior at extreme local charge densities.


### Heed runtime recovery checkpoint (2026-12-03)

User confirmed that prepending `$MWPC_GARFIELD_LIB_DIR` to `LD_LIBRARY_PATH` resolves all missing libraries reported by ldd. The standalone muon control then reached MediumMagboltz and TrackHeed initialization, but failed NewTrack because none of HEED_DATABASE, GARFIELD_INSTALL, GARFIELD_HOME was defined. Installed database directory found at `~/na6p/install/garfieldpp/share/Heed`. Proposed next fix: export GARFIELD_INSTALL="$HOME/na6p/install/garfieldpp", HEED_DATABASE="$GARFIELD_INSTALL/share/Heed", retain Garfield lib in LD_LIBRARY_PATH; inspect database contents and repeat muon control in `hadron_heed_runtime_check_v2` before launching fresh panel v2. Database fix not yet verified; no primary-ionization results yet. No rebuild or changes to frozen outputs required.


### Heed database directory correction (2026-12-03)

The second standalone muon control reached photoabsorption database initialization, then exited (1) because `$GARFIELD_INSTALL/share/Heed/shelllist.dat` could not be opened. User's directory listing shows a nested `database` directory. Correct the previous proposed HEED_DATABASE value to `$GARFIELD_INSTALL/share/Heed/database`, verify `shelllist.dat` exists directly there, then run the same seeded muon control in `hadron_heed_runtime_check_v3`. Only after successful initialization and complete tracks should panel v2 be launched. This corrected path is inferred from the directory listing and loader error, not yet verified by successful execution. No source changes or physics results.


### Stress panel v2 — all 13 Geant4 and TrackHeed cases PASS (2026-12-03)

User supplied completed summary from `~/na6p/primary_lut_2100_runs/k2a_v2b_hadron_stress_v2/summary.md`. After runtime library and nested Heed database correction, all 13 cases returned PASS/PASS. The displayed Geant4 values reproduce v1 exactly at printed precision. Heed direct gas: 3 injected tracks per configuration, Ar/CO2 70/30, 3+3 mm gaps, 2100 V, 3 mm pitch, 30 um wire. The standalone corrected muon log was not supplied separately, but panel execution confirms successful Heed operation. Working runtime configuration from preceding recovery: GARFIELD_INSTALL=~/na6p/install/garfieldpp, HEED_DATABASE=$GARFIELD_INSTALL/share/Heed/database, prepend $GARFIELD_INSTALL/lib to LD_LIBRARY_PATH.

| Scenario | Geant4 entry fraction | Geant4 Edep sum 8 shots (keV) | Heed mean conduction electrons/track | Heed max electrons/cluster |
|---|---:|---:|---:|---:|
| muon_control_3p0 | 1 | 7.95401 | 77.3333 | 40 |
| pi_plus_0p15 | 0.875 | 14.7952 | 47.6667 | 21 |
| pi_plus_0p50 | 1 | 9.72582 | 27 | 13 |
| kaon_plus_0p20 | 1 | 39.2407 | 194.333 | 72 |
| kaon_plus_0p60 | 1 | 28.1738 | 32.3333 | 42 |
| proton_0p15 | 0 | 0 | 832.333 | 391 |
| proton_0p35 | 1 | 53.2269 | 308.667 | 140 |
| proton_1p00 | 1 | 10.6447 | 71.3333 | 105 |
| antiproton_0p40 | 1 | 43.6357 | 353.667 | 469 |
| deuteron_0p30 | 1 | 340.345 | 1006.33 | 251 |
| deuteron_1p00 | 1 | 40.674 | 141 | 46 |
| alpha_0p30 | 0 | 0 | 11765 | 226 |
| alpha_1p00 | 1 | 504.901 | 1770 | 378 |

Ratios to sampled muon mean: deuteron 0.30 ~13.01, alpha 1.00 ~22.89, direct-gas alpha 0.30 ~152.13 (no Geant4 primary gas entry). Antiproton 0.40 has largest observed individual cluster (469 electrons). Three tracks per case are a smoke test, not converged distributions; Geant4 and Heed tracks are independent, and their energy/electron totals cannot be paired. No hadron rate, gain, or K2A validity conclusion.

Proposed next: inspect per-track CSVs and status, then choose muon control, proton 0.35, antiproton 0.40, deuteron 0.30, alpha 1.00 for bounded independent microscopic avalanche pilot, using actual Heed conduction-electron coordinates/times (not cluster-centre replication or muon LUT). Existing CSV source records cluster aggregates, not individual electron coordinates; extend/reuse true-electron microscopic interface only after inspecting existing code. Start with bounded samples and preserve frozen references; evaluate actual collecting-wire and ion-birth moments, K2A domain and selected S0 comparisons. Extreme direct-gas alpha 0.30 optional later. Analyze the ten-event full geometry truth in parallel before deciding realistic species/momentum coverage. Fixed-field independent avalanches remain the explicitly chosen first-order approximation.


### Track-level evidence and revised bounded microscopic pilot (2026-12-03)

User supplied the three-track Heed CSV rows for five cases (cluster count / conduction electrons / total transferred eV):
- muon 3.00: 22/101/2916.56; 21/77/2079.03; 26/54/1414.09.
- proton 0.35: 97/518/14546.1; 82/125/3540.02; 96/283/7878.35.
- antiproton 0.40: 83/170/4882.08; 82/750/21299.3; 60/141/4112.61.
- deuteron 0.30: 370/888/25241.6; 376/913/25696.9; 358/1218/34289.2.
- alpha 1.00: 556/1541/43276; 641/1496/42395.7; 630/2273/64708.9.
Pooled electrons/cluster are 232/69, 926/275, 1061/225, 3019/1104, 5310/1827, respectively. Alpha has 26.48x sampled muon cluster count; the pbar track with 750 electrons has a 469-electron cluster (62.53%). These are tiny pilot samples, not population-level estimates.

User prefers aggregate descriptions even for the slow reference; do not repeat the huge original muon archive campaign for every hadron. Revised proposed design (not implemented or validated): retain exact Heed cluster counts, sizes and coordinates/times; retrieve real conduction-electron starts in memory and select a bounded probability sample without replacement, independently of Garfield RNG, preserving large-cluster contributions and spatial/time strata. For stratum population N and sample m, weight each representative avalanche by N/m. Use all electrons for a small muon control and compare nested budgets, e.g. 64/128/256 per hadron track, with independent sampling/avalanche repeats when needed. These are provisional budgets, not established acceptance thresholds. Weighted sums estimate fixed-field mean responses conditional on the Heed track, not exact event-level avalanche fluctuations. Do not model a whole large cluster by one avalanche multiplied by N or merge different collecting wires. Keep exact ion counts/moment accumulators within each actually simulated avalanche, then use K2A's existing per-primary/collecting-wire input convention with weights applied to extensive quantities; preserve time origins and report domain failures without clipping. For independent S0, retain a small separately weighted ion-birth sample for selected comparisons on the SAME sampled source. K2A-vs-S0 conditional accuracy and primary-sampling convergence are separate validation gates. Avoid artificial microscopic avalanche-size cap; resource failures remain explicit.

Inspected existing `test/mwpc-avalanche/phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx`: uses actual GetElectron coordinates/times, 0.1 eV thermalized starts, uncapped AvalancheMicroscopic, exact ionization callback census, independent-RNG ion-birth reservoir and 0.57 Ar Penning transfer. Reuse these conventions in an isolated hadron target; do not change frozen reference code or kernel. Current Heed-only CSVs are cluster aggregates and cannot reconstruct actual electron starts. This revision avoids full ion trajectory archives by default, while retaining enough geometry/timing to audit K2A. No implementation or runtime result for this stage yet.


### User-refined K2A stress objective (2026-12-03)

Two priorities replace a comprehensive species-by-species avalanche campaign: (1) very large avalanche-ion populations per anode (distinguish a large individual avalanche from many ordinary independent avalanches collecting on the same wire); (2) multiple active anodes from highly inclined, highly ionizing tracks, with many primary clusters distributed across collection basins. Space charge and gain suppression remain excluded by explicit first-order modeling choice.

Proposed staged validation (not implemented/run): A. Controlled charge scaling of one unchanged source cloud or set of clouds (e.g. 1/10/100x) as a cheap numerical linearity/units/superposition check, not evidence of new microscopic shapes or nonlinear detector behavior. Use selected real muon cloud inputs, then bounded Heed+Garfield samples from gas-reaching d 0.30 and alpha 1.00 GeV/c at near-normal incidence to probe actual high-charge sources. Preserve individual primary/collecting-wire K2A moment convention; do not replace many clouds with one per-wire cloud without a separate compression test. B. Controlled multiwire sources from real archived clouds or selected inclined Heed/Garfield tracks, e.g. transverse angles 0/45/60/70 degrees, azimuth across wires, 6 mm total gas gap and 3 mm wire pitch. Geometric transverse span in pitch units = 2 tan(theta) for phi=0, not actual collecting-wire count; verify actual wire populations and vary intercept. C. Combined large charge and multiple wires using one or two high-ionization inclined tracks. Existing nine-wire local drift patch and seven-wire K2A axis impose limits; 75 degrees spans ~7.46 pitches, so boundary/unsupported cases must be flagged or recentered with correct physical frame, never clipped/extrapolated. Track total and per-wire charge, max per-primary charge, actual wire set, radial/D coverage, U/V signed waveform and 100/500 ns integrated charge, leading strip and centroid on shared physical channels. Compare K2A and independent S0 on identical weighted ion sources for a small representative set, plus sampling convergence separately. No requirement for huge full ion archives, exhaustive species runs, or electronics in this stage. No simulation code or frozen input/kernel changes yet.


### Controlled K2A high-charge and multiwire runner — source committed, not executed (2026-12-03)

New [k2a_charge_multiwire_stress.py](k2a_charge_multiwire_stress.py), code commit 004412ea209a7cb98e7e5d011ed9b75f38367eb4. Uses the original nonsealed muon_0664 moments and already-computed full 11+11 K2A waveform, seven-wire/23-radius kernel and overlap status. No new Garfield, RKF or S0 calculation; source and kernel remain read-only. Preflight checks source membership, four actual wires 0..3, numerical field validity, unique primary/wire pairs, physical strip header, radial/D interpolation support and 700-bin 10ns grid. New versioned output only. Records hashes of source moments, archived waveform, solver and kernel metadata/regression (array files are recorded by path/size, not fully hashed).

Run in WSL after fetching the branch:
```bash
"$V" "$P/k2a_charge_multiwire_stress.py" check --tag v1
"$V" "$P/k2a_charge_multiwire_stress.py" run --tag v1
cat "$R/k2a_charge_multiwire_stress_v1/summary.md"
```

Recompute all original clouds and each of their four wire subsets on the SAME absolute physical strip frame. Scale only dominant wire charge by 10 and 100; mix dominant x10 with unchanged other three wires. Compare both ion and separate prompt kernel components to linear sums, archived full replay to newly computed full replay; provisional 1e-9 relative L2 and peak-normalized max residual numerical gate, not physical accuracy threshold. Integrated signed 100ns ion charge is reported for original and unequal mixture. Source has ~31.25 million positive ions, dominant +2 ~3013 fC; x100 is artificial ~301 pC birth charge. This test cannot establish real high-charge shape changes, large-angle collection, new independent S0 accuracy or nonlinear gas response. Next physical stage: centered inclined Heed tracks and bounded true-electron avalanche samples with physical collecting-wire moments, not a repetition of the full muon archive campaign. Runner has not been syntax/runtime tested in WSL; inspect preflight or per-case run.log on failure and preserve partial outputs.


### Controlled high-charge/multiwire test — actual WSL PASS (2026-12-03)

User ran py_compile, check and run of k2a_charge_multiwire_stress.py v1. Original muon_0664 has 736 moment rows on wires 0,1,2,3, birth charges 156.9936033594, 938.5618013391, 3013.3223833572, 897.5648249753 fC. Archived replay exactly reproduced (L2=0). Ion waveform relative L2 for four-wire sum 6.82e-16, dominant x10 1.35e-15, dominant x100 1.32e-15, unequal four-wire mixture 1.27e-15. Maximum peak-normalized residual across all tests 2.14e-15. Prompt kernel component also passes. Signed integrated 100ns ion charge U/V 510.4125676199/520.3503803071 fC baseline and 3269.7043323423/3286.0857845866 fC with dominant wire x10. Result directory `$R/k2a_charge_multiwire_stress_v1`. This confirms numerical linearity on unchanged cloud shapes, not new S0 physics; no more artificial scaling tests required.

### Physical inclined-track source pilot — committed, NOT compiled/run

New isolated `test/mwpc-avalanche/phaseB_hadron_angle_moments_v1.cxx` (ecbab99), target `mwpc_hadron_angle_moments_v1` (19bbf9c). Reuses reference conventions: actual Heed conduction electron starts and 0.1eV thermalized initial energies, Ar/CO2 70/30, 293.15K, 760 Torr, 2100V, 3mm pitch, 30um anodes, 3+3mm gaps, nine-wire noFW analytic drift field, Penning 0.57, no microscopic avalanche-size cap or space charge. Straight direct-gas chord centered at u=0.3mm at v=0, angle across wires, zero longitudinal inclination. One independent track per invocation. Uniform Heed medium lookup box; report excluded starts outside gas/inside anode and fail on GetElectron retrieval errors. All original cluster and retrieved primary rows retained. Select true electron starts uniformly without replacement within initial-u nearest-wire strata, proportional allocation with at least one per populated stratum, weight N/m. This is a spatial stratification, not actual collecting-wire assignment or explicit large-cluster stratification. Per-primary RNG deterministic; sample RNG independent. Full callback moments per nearest birth wire of each simulated avalanche (as used by s_kernel.py moments), exact counts, geometric radius, angular moments, mean u/w and time, time RMS and radius extrema; retain a bounded 64-ion uniform reservoir per primary/birth-wire cloud, with separate primary and ion weights. Actual electron endpoint wires are recorded separately, not silently equated to birth-wire groups. Unsupported wire labels retained, not clipped. The output is raw source moments, NOT yet K2A D_U/D_V coordinates; must map to the verified stereo strip phase and perform domain/ROI checks before evaluating frozen K2A. Reservoir permits later selected weighted S0 checks, not exact full-ion S0.

Initial choices: one track each mu- 3 GeV/c 0deg (budget128), d 0.30 0deg, mu- 3 GeV/c 60deg, d 0.30 60deg, alpha 1.00 70deg (budget64 each; seeds 2026120601..605). These are provisional bounded smoke samples, no converged statistics. Different seed/geometry than direct-gas v2. Use fresh output dirs, build only isolated target, no change to original microscopic executables or frozen kernels. Next inspect actual weighted birth/endpoint wire counts, failed avalanches, exact moments/radial domain; then map D and compute K2A on shared physical strips, with small matched weighted S0 controls and sample-budget convergence as needed. No new S0, hadron K2A result or physical rate claim yet.


### Physical inclined-track source pilot — actual WSL COMPLETE (2026-12-03)

All five user-run source summaries report COMPLETE_SAMPLED_SOURCE, zero failed avalanches, zero excluded inside-wire/outside-gas electrons and zero GetElectron failures. Each case is one track. Weighted ion counts by nearest birth wire are below; endpoint wires match the reported birth-wire sets. No K2A waveform or independent S0 calculation yet.

| Case | Heed clusters | Electrons | Simulated avalanches | Weighted birth ions by wire | Total weighted ions |
|---|---:|---:|---:|---|---:|
| muon_0 | 26 | 49 | 49 | 0: 1807723.000 | 1807723.000 |
| deuteron_0 | 387 | 1023 | 64 | 0: 35692326.141 | 35692326.141 |
| muon_60 | 49 | 135 | 64 | -1: 662969.143; 0: 1036212.500; 1: 3181376.000; 2: 189019.163 | 5069576.806 |
| deuteron_60 | 756 | 2246 | 64 | -1: 27194224.765; 0: 24899196.667; 1: 24960705.101; 2: 10208875.364 | 87263001.896 |
| alpha_70 | 1779 | 4281 | 64 | -2: 13223324.444; -1: 32785524.800; 0: 36698242.615; 1: 19852533.000; 2: 38293961.709; 3: 15380890.800 | 156234477.369 |

User asked to clarify sampling: no per-cluster primary cap. All Heed clusters and conduction electron starts retrieved, eligibility cuts recorded (zero in these runs). Total track sample budget (muon 0deg 128, actual 49; other cases 64) allocated approximately proportionally across nearest-initial-u wire strata, at least one per stratum; random without replacement. Weight N_k/m_k applied to ion counts and moment contributions after uncapped actual single-electron avalanches; not to collision physics. Exact moments for each simulated primary/birth-wire group; separate 64-ion reservoir per group for future weighted S0. Weighted estimates do not preserve exact event-level avalanche fluctuations or guarantee sampling each cluster. Six active wires in alpha 70deg are within seven-wire index range, but radial/D/physical strip coverage remains untested. Next audit moments and sampling stability before waveform comparisons. No frozen source modifications.


### First K2A application to new physical inclined-track sources — committed, not run (2026-12-03)

New [k2a_hadron_angle_response.py](k2a_hadron_angle_response.py) (bb1929b). Uses five completed sampled source cases under `$R/k2a_hadron_angle_pilot_v1` and unchanged seven-wire/23-radius K2A-v2b kernel. Verified frozen coordinate convention from spatial-ablation/s_green_table.py and v2b_s0_phase_audit.py: eta_U=D_U-0.1*u-1.7*j, eta_V=D_V+0.1*u-1.7*j. For these direct-gas tracks no detector-global crossing/strip phase exists; choose explicitly local U_0 and V_0 at w=0,u=0, set D_U=D_V=mean birth w in mm, base_U=base_V=0. This is a declared geometry choice, not inferred physical global channel mapping. Do not include stereo u term in D, because frozen weighting kernel already does it. N_fC already includes primary sampling weight, never multiply twice. Exact per-simulated-primary/birth-wire moments preserved. Check primary sample weights sum to eligible population, cloud exact counts match avalanche callbacks and weighted wire charges match summary, unique cloud keys, complete statuses, finite values, frozen axes and exact D interpolation corners for every requested channel. Default eleven local strips per plane (-5..+5), 700 bins of 10ns. Unsupported wire/radius/D blocks affected event, no clipping or silent ROI reduction. Can explicitly choose a smaller centered ROI with --half-strips under a fresh tag only after reviewing limitations; uncomputed signals unknown. Save per-strip signed 100/500/7000ns charge, absolute-charge centroids and leading strips, full ion waveform and separate prompt kernel component (not complete microscopic electron current), domain reports and source/solver/kernel metadata hashes. K2A-only predictions, not independent S0 accuracy or sample convergence.

```bash
"$V" -m py_compile "$P/k2a_hadron_angle_response.py"
"$V" "$P/k2a_hadron_angle_response.py" check --tag v1
"$V" "$P/k2a_hadron_angle_response.py" run --tag v1
cat "$R/k2a_hadron_angle_response_v1/summary.md"
```

No recompilation or avalanche reruns necessary. WSL preflight/execution pending; next examine K2A domain and strip responses, then selective independent weighted S0 on matched sources, respecting the distinction between exact moments and finite birth reservoirs. No frozen kernel or source archive modified.


### Physical inclined source K2A application — actual WSL PASS (2026-12-03)

User ran k2a_hadron_angle_response.py run --tag v1. All five cases READY then K2A_COMPUTED; no unsupported wire/r_eff clouds, no D failures on all 11+11 requested local channels. Result directory `$R/k2a_hadron_angle_response_v1`. Exact sampled cloud moments, weighted primary charge, local zero-phase U/V geometry and frozen 7-wire/23-radius kernel; no new S0 calculation.

| Case | Active wires | Birth Q fC | r_eff min/max um | D min/max mm | U Q100 fC | V Q100 fC | Leading U/V |
|---|---|---:|---|---|---:|---:|---|
| muon_0 | 0 | 289.629 | 17.4981342670 / 17.5482693218 | -0.3763002344 / 0.3185584388 | 32.2645 | 33.0241 | U_0/V_0 |
| deuteron_0 | 0 | 5718.54 | 17.4918976140 / 17.5856486507 | -0.1667673957 / 0.1856618536 | 640.652 | 626.65 | U_0/V_0 |
| muon_60 | -1,0,1,2 | 812.236 | 17.5034374313 / 17.5884855723 | -0.2883015863 / 0.2523828456 | 84.2618 | 91.8087 | U_0/V_0 |
| deuteron_60 | -1,0,1,2 | 13981.1 | 17.5162426123 / 17.5579732739 | -0.2040060902 / 0.5601399112 | 1499.41 | 1476.51 | U_0/V_0 |
| alpha_70 | -2,-1,0,1,2,3 | 25031.5 | 17.4950867462 / 17.5463055075 | -0.4561557879 / 0.2705014666 | 2570.71 | 2593.23 | U_0/V_0 |

Across the five one-track pilots r_eff spans only 17.4919–17.5885 um (~0.0966 um); even high-weighted-charge samples do not expand the effective radius domain for individual sampled avalanches. This is consistent with independent thermalized single-electron avalanches in fixed field, not a measurement of gain saturation or combined-cloud size. Q100/Qbirth is ~10.27–11.40% per plane on requested ROI. This establishes numerical applicability on the tested sources, NOT independent hadron waveform accuracy or physical high-density behavior. All central leading strips expected to be plausible in this local zero-phase w-direction geometry; wide across-wire spans project by stereo tan 0.1, not directly one cathode strip per anode. Inspect saved per-strip charge distributions, centroids and widths before drawing charge sharing conclusions. Next compare a small number of S0 controls (deuteron_0 and alpha_70) on identical weighted birth reservoirs, deriving K2A moments from those same reservoirs for a clean kernel comparison, and separately quantify the difference versus exact all-ion moments. No repeat of expensive microscopic avalanches needed. Reservoir-based S0 is conditional on sampled source, not full microscopic truth. No frozen datasets changed.


### Independent matched-reservoir reference pilot — source committed, not run (2026-12-03)

User's plotting snippet failed because matplotlib is not installed in the isolated Python venv; install with `"$V" -m pip install matplotlib`, not system Python. Plotting is independent of the simulation.

User requested "C0" after discussion of S0; interpret provisionally as S0, the existing independent ion-transport/weighting reference. New [k2a_hadron_s0_reservoir.py](k2a_hadron_s0_reservoir.py), commits 55ee464 and e9ebd3f, selects deuteron_0 and alpha_70. Reuse frozen `spatial-ablation/p3_green_grid_paths.cc` executable's existing `--points FILE` mode (inspected source) to drift each saved actual reservoir ion separately with the same frozen RKF transport, 0.005 mm step, 2100 V and mobility. Run unit-weight paths at t=0, w=0; static 2D field allows exact translation in time and w, verified existing model assumption. Apply the original spectral LUT directly at 10 ns edges for 0–7us with actual reservoir w and local U/V labels -5..5, and weighted ion charge = e * birth_weight * primary_weight. Use same per-(primary,birth-wire) reservoir mean birth times for both independent direct-LUT reference and K2A; the raw-time approximation is not tested here. This is a new S0-style replay adapter, not an invocation of the unmodified full 100us replay; avoids its integer exact-ion census constraint for noninteger sampling weights. No Green interpolation or harmonic cloud approximation in direct reference. Domain guard checks all actual ion path phases within +/-12 mm; no clipping. Independently derive reservoir moments, verify cloud charge equality with exact moments, and compare reservoir K2A to direct S0-style waveform; separately compare prior all-ion-moment K2A to reservoir K2A. Report signed plane/strip charges, L2, leading strips, centroid for 100/500/7000ns. This is not full microscopic truth or independent validation of primary sampling. Transport binary hash pinned against v2 source_provenance.txt; mobility and frozen replay hash pinned, LUT hash matches kernel axes. New direct adapter has not been executed/validated on WSL yet. No frozen code, data or previous response modified.

```bash
source "$HOME/t_ladder_deps.env"
export LD_LIBRARY_PATH="$HOME/na6p/install/garfieldpp/lib:${LD_LIBRARY_PATH:-}"
GREEN="${MWPC_GREEN_BIN:-$HOME/na6p/build-spatial/p3_green_grid_paths}"
S0ARGS=(--tag v1 --green-bin "$GREEN" --mobility "$MWPC_ION_MOBILITY" --lut "$MWPC_SPECTRAL_LUT" --replay-dir "$MWPC_NUMW_DIR")
"$V" -m py_compile "$P/k2a_hadron_s0_reservoir.py"
"$V" "$P/k2a_hadron_s0_reservoir.py" check "${S0ARGS[@]}"
"$V" "$P/k2a_hadron_s0_reservoir.py" run "${S0ARGS[@]}"
cat "$R/k2a_hadron_s0_reservoir_v1/summary.md"
```
Preserve failed partial version outputs and completed paths, inspect logs rather than overwrite. No new avalanche or kernel construction required.


### Matched-reservoir independent reference — actual WSL results (2026-12-03)

User ran k2a_hadron_s0_reservoir.py run v1. Both cases completed on all 11+11 local strips, 700 x 10 ns bins, same weighted reservoir and mean times. deuteron_0: 2816 actual ion paths in 44 nonzero birth clouds, 5718.541095561677 fC; alpha_70: 3456 paths in 54 clouds, 25031.522906568534 fC. No new avalanches.

| Case | Plane | K2A vs S0 L2 % | Q100 signed error % | Leading S0/K2A | Exact-moment vs reservoir K2A L2 % |
|---|---|---:|---:|---|---:|
| deuteron_0 | U | 0.45088 | -0.13621 | 0/0 | 0.28611 |
| deuteron_0 | V | 0.46162 | -0.13889 | 0/0 | 0.29473 |
| alpha_70 | U | 0.37084 | -0.17576 | 0/0 | 0.37553 |
| alpha_70 | V | 0.37438 | -0.17217 | 0/0 | 0.31214 |

The reported observables meet the proposed <1% L2/Q100 and unchanged leading-strip gates; Q500 and centroid still need read-only inspection of summary.json. Exact-vs-reservoir discrepancy is separate, not independent physical truth. These results validate compact ion response conditional on the matched weighted sources/static field/mean birth times; do not validate primary sampling convergence, space charge, real electronics, or raw hadron ion timing. Recommend keeping kernel unchanged and ending routine high-charge/six-wire S0 repetition after reading remaining metrics. New S0 only for actual new response domains/geometry or detector-critical failures.

Detector-driven next priorities (proposals, not executed): August 30 2026 chamber design memo sections 1, 3, 4 and proposal section 2.4.3 emphasize >99% per-station efficiency, MuTr SHR about 0.1 mm across field and 0.5 mm along field in memo (proposal ranges 0.1–0.2 and 0.5–1 mm), DHR not yet specified, background shower hits near signal muons, high local occupancy, U/V amplitude asymmetry, 1.5–2 mm width, stereo tan 0.1, shorter modules, extra MS0 layer and 2-to-1 multiplexing alternatives. Use existing Geant4 full-background smoke truth to inspect gas-step species, momentum, both projected angles, positions/ancestry and station distribution before choosing realistic backgrounds (10 events not rate-calibrated). Next meaningful detector pilot is a signal muon plus one background track, same physical channel frame, signed waveforms added before electronics; scan relative transverse/longitudinal position, strip phase, time, and charge ratio, including strong backgrounds and both-track overlap. Measure muon hit efficiency, position bias/resolution, merged/split/ghost clusters, U/V matching and charge asymmetry, with provisional shaper initially, then calibrated VMM3a response including noise, threshold, dynamic range/saturation, time walk, deadtime/FIFO. Sampling convergence and raw timing can be targeted checks, not another extensive kernel campaign. Test off-center strip phases and along-wire/combined incidence; across-wire-only inclination at zero longitudinal phase did not test broad strip occupancy. Keep station/channel maps and multiplexing explicit. Geometry/HV/gas/B changes require revalidation of affected field/kernel stages. No code or frozen input changes in this documentation update.


### Mixed full-geometry 10k/100k integration campaign — implemented, not WSL-tested

User requested ~100,000 or first ~10,000 hadrons+muons in actual full experimental setup, preserving staggered chambers and testing fast models. Reuse existing 40 AGeV Bg=true parametric pi+/-, K+/-, proton cocktail + forced J/psi dimuon; no uniform artificial hadron/muon ratio. Source audit: sim/src/NA6PMC.cxx retains all generator primaries, sim/include/NA6PMCStack.h kPrimary=BIT(17), existing dimuon hook retains all resonance-descendant muons including no-hit tracks. New mixed_particle_census.C (76e471d) counts primary cocktail hadrons and retained J/psi daughter muons; does not count resonance parent twice. New run_mixed_full_geometry.sh (5e6f344) has separate plan/run/export stages for target 10000 or 100000. Plan uses actual existing ten-event smoke ROOT to estimate the number of complete events; multiplicities Poisson, target approximate, actual census measured after transport. One worker, fresh seed, complete native geometry, absorbers, six stations, existing physical layout/stagger, gas-step/reference-plane storage, digitization false, raw ROOT retained. Reuses export_c_geant_muon_crossings.C (despite name, loops ALL hits and joins PDG to matching remapped MCKine). Preserves event/track/hit/detector/station IDs, native local entry/exit and momenta, time/Edep; never flatten staggered chambers or select one crossing per particle. Summary counts generated particles, gas-reaching unique tracks, crossings, per-station/chamber/PDG. No occupancy/rate claim. May be few signal muons and gas-reaching hadrons in 10k GENERATED primaries; choose additional signal-rich sample or more complete events after actual census rather than confusing crossings with particles.

New phaseA_heed_native_mixed_v1.cxx (e141294), CMake target mwpc_heed_native_mixed_v1 (7d8d559), species-correct Heed for native gas chords of pi+/-, K+/-, p/pbar,d,alpha, actual entrance momentum, independently seeded, exact electron positions/time; uniform source field, finite chord selection, gas and wire-start cuts, explicit failure ledger. No microscopic avalanches. Straight chord/constant entrance momentum is approximate, especially stopping/scattering hadrons; not a Geant4 step-by-step ionization replay. New mixed_full_geometry_fast.py (3cb4791) uses existing 977-frame and K2A batch gates, original pilot LUT2 hashes, existing cell draw, same station-local phase/readout transform (geometry-only reuse of muon helper, actual PDG unchanged in ledger), original empirical muon Heed fast model for muons and species-specific native Heed for supported hadrons. Each conduction electron draws one existing single-electron 2100 V LUT record; use frozen seven-wire K2A batch 100 ns evaluator. No muon primary-ionization distribution reused for hadrons. Unsupported PDGs (including electrons/positrons pending explicit source validation), invalid geometry, zero-primary/cloud, Heed/LUT failure and K2A domain refusal all remain in complete per-crossing ledger; blocked charge UNKNOWN, not zero. Retain all actual chamber IDs so multiple hits in staggered layers are independent crossing records. K2A per-crossing charge only, no waveform overlay or VMM digitization, no efficiency claim. Existing LUT assumes same symmetric 3+3 mm 2100 V P3-noFW B=0 model; station-specific actual response geometry and finite edges not calibrated. Hybrid fast chain, not purely parametrized hadron source; old six-geometry timing-only LUTs are alternatives not cascaded. No run/compile confirmation yet; run transport and inspect actual census first.

WSL commands (use existing checkout-specific environment):
```bash
export NA6PBUILDDIR="$HOME/na6p/build/NA6PRoot-primary-lut-2100"
bash "$P/run_mixed_full_geometry.sh" plan v1 10000
bash "$P/run_mixed_full_geometry.sh" run v1 10000
bash "$P/run_mixed_full_geometry.sh" export v1 10000
cat "$R/mixed_full_geometry_10000_v1/transport_summary.json"

export GARFIELD_INSTALL="$HOME/na6p/install/garfieldpp"
export HEED_DATABASE="$GARFIELD_INSTALL/share/Heed/database"
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"
MB="$R/mixed_heed_build_v1"
cmake -S "$REPO/test/mwpc-avalanche" -B "$MB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$HOME/na6p/install/root"
cmake --build "$MB" --target mwpc_heed_native_mixed_v1 -j2
MARGS=(--transport "$R/mixed_full_geometry_10000_v1" --out "$R/mixed_fast_10000_v1" --heed-bin "$MB/mwpc_heed_native_mixed_v1")
"$V" -m py_compile "$P/mixed_full_geometry_fast.py"
"$V" "$P/mixed_full_geometry_fast.py" check "${MARGS[@]}"
"$V" "$P/mixed_full_geometry_fast.py" run "${MARGS[@]}"
cat "$R/mixed_fast_10000_v1/summary.md"
```
Do not launch 100k until actual transport/Heed/LUT/K2A wall times, coverage/status distribution and output sizes reviewed. No frozen physics source modified (CMake adds isolated target only).


### Laptop performance instrumentation and future hadron source model (2026-12-03)

User requests measured timing for each particle and later a statistical Heed replacement for hadrons. Before mixed full-geometry run, instrumented new components only: phaseA_heed_native_mixed_v1.cxx (233f171) now accepts fourth output argument CLUSTERS.csv and records per-job steady-clock Heed compute/setup and buffered output-write milliseconds, including failed job attempt times. Saves all accepted chord clusters, even zero kept electrons, with original/kept multiplicity, u/v/w, time, energy transfer and along-chord coordinate; no incomplete failed-track cluster records published. Python mixed_full_geometry_fast.py (9efdb3c, 555fac3) checks cluster/electron census, records individual muon empirical source or native hadron Heed compute ms, LUT moment computation ms, source/moment buffered CSV write ms and existing C++ K2A evaluate_ms for each crossing. No modification to frozen batch executable. Sum measured compute stages per crossing and by (event,track_id) over ALL visited physical chambers; report separate completeness flags and stage measurement counts (partial/failure times not successful-response latency). particle_timing.csv contains per gas-reaching track sums, crossing_ledger.csv contains per-crossing measurements and original identity; timing.json contains mean/median/p95/p99/max/n/sum, by PDG, station and successful-only subsets, plus CPU model/OS/logical CPU count. timing.md contains PDG summaries at crossing and track levels. Whole stage wall clocks remain in summary.json (includes shared initialization, reads, flushes and process overhead not allocated to individual tracks); summed component times are not exact end-to-end latency. Native transport runner (a9f2fc4) records whole transport wall seconds including startup and output via Bash time, reports amortized ms per generated particle and event; no exact individual Geant4 transport attribution, especially secondary showers. Old transport without timing file reports UNKNOWN (no rerun necessary). Recompile the new Heed target before running because its CLI changed. All changes committed but not compiled or WSL-executed; no measured runtimes yet.

For future fast hadron primary source: separate cluster count N_cl (test Poisson conditional on species, beta*gamma, path length and charge) from empirical mark n_e (electrons per cluster; not presumed Poisson). Test conditional dispersion, exponential intercluster gap distribution with finite-chord boundary handling, correlations, empirical multiplicity/energy and electron-offset distributions, high-multiplicity tails, total compound-Poisson electron counts and per-wire timing/charge. Use existing mixed native Heed marks as exploratory sample, then dedicated fixed-species/momentum/path bins and independent validation tracks for adequate statistics. Retain rare heavy-ion/low-beta cases; no extrapolating muon mark distribution. Compare held-out Heed to candidate statistical source, through identical LUT2 and K2A, for electron population and charge/multiwire distributions, as well as measured speed. Candidate 1000–10000 tracks per selected species/momentum bin is provisional; allocate based on uncertainty and tail statistics. Native crossing chord and constant entrance momentum are limitations of both source models. Existing frozen muon ionization and kernels unchanged. Timing is computational wall time on user's laptop, distinct from physical electron/ion drift time and electronic dead time.


### Mixed 10k transport completed; summary timing recovery (2026-12-03)
User terminal shows 13 complete native mixed events, seed 202612037, one worker retained at `.transport_workers_h4bk6tk0/worker000`, terminal transport wall time 273.874 s (~21.067 s/event; generated-particle denominator pending actual census). Ctrl+C stopped tail, not transport. Export reached Python summary after ROOT export and census but failed on float('') because Bash time redirection put elapsed seconds at end of transport.log and left transport_seconds.txt empty. No physics failure indicated. Fix commit 500981c separates timed command redirections using nested group; adds summarize mode which requires completed export markers and files, refuses overwrite of existing summary, and recovers numeric terminal log timing only immediately after worker-retention marker if timer file empty. Records timing provenance in summary. Shell grouping tested on a minimal local Bash example, not yet WSL recovery. Run `git pull --ff-only origin dev/primary-lut-2100v-20261129` then `bash "$P/run_mixed_full_geometry.sh" summarize v1 10000`; inspect transport_summary.json. Do NOT rerun transport or export, delete CSVs or modify original timing log. Actual generated particle/crossing census and fast response remain pending.


### Mixed 10k native transport and export — recovered WSL PASS (2026-12-03)

User ran summarize v1 10000 successfully after timing-redirection fix. Actual 13 complete events, 10793 generated primary cocktail hadrons and 26 forced J/psi daughter muons (10819 total), 8897 native gas crossings from 3493 distinct retained (event,track_id) tracks. All native chamber IDs retained, 275 distinct physical chambers hit across MS0..MS5. Timing recovered from terminal transport.log line: 273.874 s wall, 25.314169516591182 ms amortized per generated particle, 21.06723076923077 s/event; not per-track Geant4 latency. Crossings SHA256 2ae517a8e1dbacfc5b0ba89690ad81a2b757030879015e10e9cc24afa6a2a112. Original ROOT and CSV unchanged.

| Station | All crossings | Muon crossings (both signs) | Hadron/ion crossings | e-/e+ crossings | Distinct chamber IDs hit |
|---|---:|---:|---:|---:|---:|
| MS0 | 3079 | 738 | 337 | 2004 | 32 |
| MS1 | 2587 | 694 | 317 | 1576 | 20 |
| MS2 | 1182 | 570 | 195 | 417 | 40 |
| MS3 | 1007 | 536 | 160 | 311 | 42 |
| MS4 | 523 | 355 | 17 | 151 | 66 |
| MS5 | 519 | 365 | 16 | 138 | 75 |
| Total | 8897 | 3258 | 1042 | 4597 | 275 |

Electron/positron crossings are 51.67% of this parametric sample; current fast adapter explicitly excludes them, so only 4300 rows are eligible by PDG before geometry/LUT/K2A cuts. Recommend run existing mixed response first, compile instrumented Heed target and inspect timing/coverage; then extend and validate actual e-/e+ source physics separately, not apply muon or heavy-hadron source blindly. Signal muons cannot be identified by PDG alone: 3258 includes all muon crossings, many from secondary processes; use ancestry when analyzing signal recovery. Multiple crossings are not independent particles; 13 collision events do not establish physical background rates. No response runtime or K2A acceptance result yet. No rerun of native transport or export needed. Do not launch 100k until current fast model and unsupported-species inventory reviewed.


### Mixed full-geometry fast chain 10k — actual WSL COMPLETE (2026-12-03)

User supplied summary.md and timing.md from `$R/mixed_fast_10000_v1`. All 8897 native crossings retained in ledger. 4300 supported by PDG (3258 muon, 1042 hadron/ion), 4286 K2A_COMPUTED (99.6744% of supported, 48.1735% of all crossings), 4597 UNSUPPORTED_PDG (e-/e+), 1 GEOMETRY_BLOCKED, 11 K2A_BLOCKED_DOMAIN, 1 NO_PRIMARY_ELECTRONS, 1 NO_AVALANCHE_CLOUDS. No reported Heed or LUT processing failures. Zero-primary/cloud outcomes may be genuine stochastic zero signals, not necessarily errors. All stations >99.4% computation among supported species.

| Station | Supported | Computed | Domain blocked | Other supported outcomes |
|---|---:|---:|---:|---|
| MS0 | 1075 | 1071 | 3 | 1 no primary |
| MS1 | 1011 | 1009 | 1 | 1 geometry |
| MS2 | 765 | 763 | 2 | 0 |
| MS3 | 696 | 694 | 2 | 0 |
| MS4 | 372 | 370 | 2 | 0 |
| MS5 | 381 | 379 | 1 | 1 no cloud |

Laptop summed measured stage timings (source compute + LUT compute + K2A evaluation, excludes shared overhead and CSV write). Partial outcomes included in supplied aggregate tables, not successful-only latency. 4299 crossings with measured timings (one geometry rejection not timed). Approximate sums inferred from rounded means: 32.2511 s across 4299 crossings, 7.502 ms/crossing; muons 3257 crossings, 15.8082 s, 4.8536 ms/crossing; hadrons/ions 1042 crossings, 16.4429 s, 15.7801 ms/crossing. 994 gas-reaching tracks with measured stages, 981 with all crossings computed; muons 652 timed tracks, 650 complete, ~24.246 ms/track; hadron/ion 342 timed tracks, 331 complete, ~48.079 ms/track. These are sums across actual visited chambers, not per generated primary or whole pipeline wall clock. Actual elapsed stages and successful-only statistics remain to be read from summary.json/timing.json.

| PDG | Timed crossings | Mean compute ms | P95 ms | P99 ms | Max ms | Timed tracks | All crossings computed tracks | Mean track compute ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| -321 | 10 | 12.5896 | 18.1824 | 18.4209 | 18.4805 | 4 | 4 | 31.4739 |
| -211 | 245 | 11.4292 | 17.2759 | 28.762 | 31.288 | 79 | 76 | 35.4451 |
| -13 | 1650 | 4.81231 | 8.58295 | 24.9611 | 69.6398 | 327 | 326 | 24.2823 |
| 13 | 1607 | 4.89603 | 9.43231 | 22.8403 | 67.007 | 325 | 324 | 24.209 |
| 211 | 193 | 12.0145 | 18.8275 | 25.8709 | 103.32 | 66 | 66 | 35.1333 |
| 321 | 58 | 11.0219 | 15.5804 | 31.6965 | 42.658 | 18 | 18 | 35.515 |
| 2212 | 533 | 19.6545 | 47.4016 | 122.257 | 565.246 | 174 | 166 | 60.2061 |
| 1000010020 | 3 | 27.6418 | 30.2027 | 30.3655 | 30.4062 | 1 | 1 | 82.9255 |

Next read-only audit: actual summary.json seconds, timing.json per-stage/successful-only timing, 14 supported noncomputed ledger rows with exact reason, momentum, path, primaries and cloud charge; inspect proton extreme timing rows. No need to rerun existing 10k simulation. Extend e-/e+ primary-ionization source with independent validation before scaling to 100k, as 51.67% actual crossings currently unsupported. Do not interpret computation coverage as detector efficiency, or 13 events as calibrated rates. Hadron empirical source training later: retain existing cluster statistics and validate conditional cluster counts and marks, prioritize proton tail. No code or frozen data changes in this update.


### Mixed 10k performance decomposition and exact domain rejection audit — observed WSL (2026-12-03)

User supplied diagnostic from existing mixed_fast_10000_v1 summary/timing/ledger. Wall times seconds: setup/preflight 0.2963563, hadron Heed stage (including read/write/grouping) 7.7991389, LUT preparation (including empirical muon source and file writing) 16.6553201, K2A batch 14.8762557, total before final report 39.8550985. Not full report-inclusive wall time. Successful-only n=4286: primary source compute mean 1.868085 ms (sum 8.006612 s), LUT/moments 2.373677 ms (sum 10.173579 s), K2A evaluate 3.188274 ms (sum 13.664942 s), total mean 7.430036 ms, median 4.581009, p95 17.588413, p99 43.519548, max 565.245635 ms, sum 31.845133 s. Moment writes separately mean 0.975898 ms, sum 4.182697 s; hadron source writes n=1030 successful, mean 0.183985 ms. K2A ~42.91% of successful compute, LUT ~31.95%, source ~25.14%. These are laptop measurements, not physical drift times.

All 14 supported noncomputed crossing IDs and causes:
- WIRE_NOT_IN_KERNEL (8): 00001459, 00001460, 00001632, 00003741, 00003745, 00004387, 00006618, 00008394. Six proton, two pi-; chord lengths 11.987–30.210 mm; current patch is centered on entrance nearest wire, not necessarily optimal for long inclined crossing.
- R_EFF_ABOVE_GRID (3): 00003462 (p, 1485 primaries,1209 clouds,8909.37 fC), 00006254 (pi-,72,60,388.00 fC), 00006891 (p,4606,3771,27205.22 fC). These are LUT-generated moment tails, not independent real microscopic hadron radius observations.
- GEOMETRY_BLOCKED 00001233: mu-, MS1, chord length 0.03307833 mm, original geometry helper enforces L>0.05 mm; generic error message does not establish a coordinate discrepancy.
- NO_PRIMARY_ELECTRONS 00007175: mu+, MS0, 0.120332 mm, 0.251561 GeV/c.
- NO_AVALANCHE_CLOUDS 00008372: p, MS5, 1.142275 mm, 2.178357 GeV/c, two primaries no clouds.

Largest accepted crossing 00005514: p, MS0, entrance momentum 0.077386 GeV/c, chord 13.498436 mm, 6944 primary electrons, 5717 LUT clouds, 39111.42948 fC ion birth charge. Heed 14.615291 ms, LUT 168.617641 ms, K2A 382.012703 ms, total 565.245635 ms. K2A ~67.6% of this compute, LUT ~29.8%, Heed ~2.6%. Next accepted proton 00000793: 3304 primaries/2707 clouds/259.2144 ms; 00005296: 2261/1865/176.1656 ms. Expensive tail consistent with per-primary/per-cloud workload; no need to accelerate Heed solely to address this tail. Constant entrance momentum and straight chord are approximations, especially for very slow/stopping protons; high charge is model output, not demonstrated experimental gain or absence of saturation.

Recommended next: read-only cloud census on the eleven blocked inputs (wire min/max/span, charge by wire, exact r_eff extrema, above-grid charge fraction from moments, batch blocked charge). Distinguish truly >7-wire coverage from entrance-frame centering; a recenter would require shifting wire indices AND D_U/D_V consistently with unchanged physical strip IDs, checking numerical/physical translation and all D corners, not silently folding wires. No clipping or removal of radius outliers. If a small subset needs a wider kernel, evaluate targeted alternatives rather than immediately extend. Investigate exact linear preaccumulation of cloud contributions onto existing interpolation/time bins before approximate coalescing; any approximation must be validated against unchanged K2A on same sources, especially slow proton, charge sharing and early signal. Electron/positron support remains biggest coverage priority (4597/8897); no transport rerun necessary. Separate hadron-source model research later. No simulation code, frozen inputs or prior outputs modified in this documentation update.


### Mixed domain census and proposed per-anode response aggregation (2026-12-03)

User supplied read-only audit of all eleven blocked crossing moment CSVs. Frozen wires -3..3, radial range 15.000052364407615–523.4749596504998 um.

| Crossing suffix | Active wire range | Consecutive span | Unsupported wire clouds | Wire-blocked Q (%) |
|---|---|---:|---:|---:|
| 01459 | -8..0 | 9 | 153 | 44.0688380 |
| 01460 | -7..0 | 8 | 227 | 62.1761127 |
| 01632 | -7..0 | 8 | 407 | 42.6432499 |
| 03741 | 0..4 | 5 | 23 | 15.4855310 |
| 03745 | -5..0 | 6 | 188 | 58.2382325 |
| 04387 | -4..-1 | 4 | 1 | 2.29576374 |
| 06618 | -5..0 | 6 | 462 | 31.4098650 |
| 08394 | 0..4 | 5 | 129 | 14.0224509 |

Five wire cases fit seven consecutive anodes after recentering (not yet validated); three genuinely require 8–9, so simple whole-crossing recentering cannot recover them. Wire-blocked charge substantial; do not ignore. Radial cases 03462,06254,06891 share identical max r_eff=726.2627747263144 um, with 1,1,2 unsupported clouds respectively; charge fractions in percent 1.7983060891747903e-6, 4.12936985402833e-5, 1.1778452167445162e-6. This repeated exact value suggests reuse of a rare LUT record (not verified). Tiny fractions warrant a bounded diagnostic or inspection of originating LUT record, not unannounced clipping/omission; no new microscopic radius evidence. No recoveries executed.

User proposes computing response of all clouds around an anode jointly. Under fixed field, ion response linear in birth charge density; per-anode distribution or basis-coefficient tensor is natural, but one aggregate mean radius/time/D and angular moments generally not equivalent to individual K2A because kernel depends nonlinearly on these and their correlations. Inspected actual spatial-ablation/engine/kernel_eval.cc, s_kernel.py, s_green_table.py, and k2a-inline/K2AStripEvaluator.hh. Current kernel builds full cumulative Q(tau) for each (plane,cloud,strip) from 4 radial/log-r and D corners and 6 K2A basis rows, then linearly interpolates at shifted output edges. tau is nonuniform (zero + geometric). Physical strip windows shift per primary using charge-weighted D and base IDs; preserve exact windows and labels. Exact alternative: for each desired time edge accumulate sparse coefficients by physical wire, plane, physical strip, basis, radial node, D node, tau node, using current interpolation weights including time. Dot with existing kernel then difference edges; prompt separate. Algebraically exact to rounding for accepted input, no new physics kernel; memory/work tradeoff, not guaranteed faster. On a uniform compatible time grid one could convolve birth-time histograms with Green basis rows, but current log tau means simply rounding birth times to common bins is approximate. More economical first step: 100ns charge telescopes to cumulative Q(100-t_birth)-Q(-t_birth); evaluate only relevant time interpolation nodes, not whole tau vector or 150ns waveform. Full waveform alternative evaluate only two tau nodes per requested edge, then optimize accumulation. Domain checks unchanged, preserve per-primary physical strip union, time boundary semantics and signed angular coefficients. Also current header loops over full r.shifts for each cloud in domain check; replace by indexed lookup in a separate prototype. No speedup claimed until measured. Benchmark exact path first on 4286 accepted existing mixed moments, same rejection statuses for 11 blocked, all per-strip Q100 and leading strip/centroid; then full waveforms against unchanged evaluator. Include slow 5717-cloud proton. For anode-level compressed source, group by wire + longitudinal phase/strip window + birth-time bin + radial grid/basis; validate adaptive bins or low-rank factorization against exact K2A, particularly charge sharing, timing, heavy tails and later shaping. Can aggregate while drawing LUT records, preserving independent avalanche fluctuations; a per-particle/anode template indexed only by species/p/angle would require new training and risks losing correlations. Independent per-anode centered kernel patches could remove artificial whole-crossing wire span limits if interior periodic field/weighting and U/V D transforms validated against S0, preserve physical strip IDs and distinguish physical chamber edges; previous off-center KA differences mean translation is not assumed exact. No implementation or frozen model change yet; proposal only.


### Sparse evaluator and endpoint parity — actual WSL PASS (2026-12-03)

New isolated sparse time-node engine kernel_eval_sparse_time.cc (4554eab), indexed shift lookup K2AStripEvaluatorSparse.hh (3360306), common benchmark driver (842152c,10f9704), separate CMake targets (d366a56) and parity runner (2c8c36c,4a002b1) executed successfully on user's laptop, output `$R/k2a_sparse_parity_v1/summary.json` PASS_NUMERICAL_PARITY. Original frozen evaluator/kernel unchanged. Full mixed 4297 jobs (4286 accepted, 11 blocked); 37 selected long-window jobs including blocked controls.

| Comparison | Max absolute difference | Relative L2 | Reference evaluate s | Sparse evaluate s | Speedup | Reference subprocess wall s | Sparse subprocess wall s |
|---|---:|---:|---:|---:|---:|---:|---:|
| 150 ns ion+prompt waveform | 0 | 0 | 12.766574051 | 2.237933121 | 5.704627154 | 16.609267969 | 4.819317695 |
| Q100 endpoint ion only | 1.0231815394945443e-12 fC | 5.659498628198412e-16 | 12.766574051 | 0.521229866 | 24.493174478 | 16.609267969 | 1.562139564 |
| 7000 ns ion+prompt waveform (37 jobs) | 0 | 0 | 1.593167009 | 1.123981065 | 1.417432249 | 2.734507365 | 2.251556284 |

Short-window amortized evaluation time including rejected jobs divided by 4286 accepted: 2.979,0.522,0.122 ms respectively. Not total end-to-end crossing time. Endpoint acceleration applies to integrated ion charge only; a single time bin cannot substitute for a waveform in shaping/electronics. No change to physical model, no independent new S0 comparison needed for exact numerical parity on these tested inputs. Long-window parity limited to selected sample, not all crossings. Sparse now suitable as a candidate default after integration review; not yet switched in mixed production runner.

### Next isolated prototypes: bounded radial omission and exact anode aggregation — committed, not compiled/run

1. Charge-bounded radial omission: physical weighting potential 0<=phi_j<=1 implies omitted integrated physical positive-ion charge on any one strip over any interval is bounded by sum omitted birth charge. No general instantaneous-current, relative near-zero strip, shaped electronics, or harmonic K2A approximation-error bound. User asked about dropping clouds beyond radial cutoff; do NOT assume radius alone ensures weak response. Proposed both absolute 0.001 fC and relative 1e-6 of total birth charge. Previously observed radial outlier charge approximately 1,1,2 elementary ion charges for 03462,06254,06891, respectively. New K2AStripEvaluatorBounded.hh (837fe94), k2a_bounded_pilot.cc (e5fafc8), separate CMake target (a41f539). Default strict; explicit opt-in; recovery ONLY if sole blocking bit is R_EFF_ABOVE_GRID, both bounds satisfied, nonempty retained charge, all finite. Preserve original status/blocked charge, original primary shifts and group/absolute channel windows, skip only named radial clouds in kernel contraction; retain original cloud census. Report omitted charge, fraction, exact identities and radii, recovered strip Q100 and separate prompt approximation. Negative controls tighten absolute to 0.0001 fC or relative to 1e-9 and must refuse recovery. Pilot requires all 4286 original accepted unchanged exactly, three recovered, eight wire refusals remain; no production gate change. This is a controlled physical-source omission, not exact numerical recovery of omitted signals. Prompt approximation is also omitted for those clouds; physical ion bound does not certify electronics/prompt approximation.
2. Exact anode coefficient aggregation: kernel_eval_anode_accum.cc (a31b758), separate target k2a_benchmark_anode (0a8b31d), parity runner k2a_anode_parity.py (6985269,5fc9fc6). Within each existing (m_U,m_V) window group and plane, compute original log-r and D interpolation weights plus actual birth-shifted nonuniform tau interpolation weights at each requested output edge. Accumulate 6 signed basis coefficients into sparse (wire,r_node,D_node,tau_node) hash map BEFORE strip-offset subtraction. The same coefficient distribution serves all 11 physical strips in that group; contract with frozen K then difference consecutive cumulative edges. Separate prompt histogram keyed by time bin and spatial node; no time rounding or averaging of moments. Preserves same wire-domain guards and same per-primary window mapping. May be slower than sparse-time evaluation when few clouds or many time edges; measure, do not assume speedup. Benchmark all 4297 jobs endpoint and 150ns including status/channel parity, ion and prompt numerical allclose (rtol 1e-10 atol 1e-9 fC/ns), optional 37-job 7us parity, report extreme 5717-cloud proton timings separately. No wire recentering or independent anode-centered field translation implemented; next needs S0 validation. No frozen input or original evaluator modified.

WSL:
```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
PL="$REPO/test/mwpc-stage-c/cathode-ion-reference/primary-lut"
OPT="$R/k2a_sparse_build_v1"
cmake -S "$PL" -B "$OPT" -DCMAKE_BUILD_TYPE=Release -DPRIMARY_LUT_NO_ROOT=ON
cmake --build "$OPT" --target k2a_bounded_pilot k2a_benchmark_anode k2a_benchmark_sparse -j2
"$OPT/k2a_bounded_pilot" "$R/k2a_v2b_green_kernel_v2/kernel" "$R/mixed_fast_10000_v1/k2a_jobs.csv" "$R/k2a_bounded_pilot_v1"
"$V" "$P/k2a_anode_parity.py" --build "$OPT" --tag v1 --long
cat "$R/k2a_anode_parity_v1/summary.json"
```
All new prototypes uncompiled/unexecuted as of documentation; preserve outputs on failure, do not rerun microscopic/transport or overwrite prior parity. Timing results for aggregate and bounded recovery acceptance pending.


### Exact anode accumulation — observed WSL PASS (2026-12-03)

User supplied k2a_anode_parity_v1/summary.json PASS_ANODE_NUMERICAL_PARITY; same 4297 jobs (4286 accepted/11 refused), 37 selected long-window jobs. Manifest SHA256 39220a418f1b97c37b1fffcd656a020fc65a9b58a1992fb52509fbb8f1c900e8, sparse executable 8b9481c5f54bcadcf8e5800da8b4d8cb812b1e7f7e286583fcb2724a378b8a10, anode executable 5de9b3b4f80df07b19b531d8e63e33cab1e7f34bb7db8c83453d8d7c601bb9e7.

| Mode | Sparse eval s | Anode eval s | Speedup vs sparse | Sparse subprocess wall s | Anode subprocess wall s | Ion relative L2 | Prompt relative L2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| endpoint100 | 0.53007035 | 0.230151797 | 2.30313366 | 1.591905301 | 1.279638721 | 5.41904e-16 | 7.51741e-16 |
| waveform150 | 2.140865812 | 1.254365750 | 1.70673172 | 4.666435460 | 3.730986234 | 3.18877e-15 | 4.29239e-16 |
| waveform7000 | 1.110137220 | 1.228252946 | 0.90383436 | 2.237738385 | 2.316134100 | 5.72526e-14 | 3.98796e-16 |

Max abs ion discrepancies in fC/ns 9.76996e-15, 8.70415e-14, 4.11199e-13 respectively. Prompt max 9.99201e-16, 2.66454e-15, 2.66454e-15. Same strip/time labels/status/charge census verified. Endpoint output single-bin average current, prompt timing not suitable for shaping. Heavy proton 00005514: sparse/anode ms 14.159097/3.40346 endpoint, 51.744793/13.475109 150ns, 331.726235/287.997532 7us. Combined approximate original-to-anode evaluation acceleration across separate runs: 55.47x Q100 (original calculates 150ns waveform), 10.18x 150ns, 1.30x selected 7us. Heavy proton ~112x original 150ns evaluator to endpoint (different outputs); like-for-like 150ns ~28.35x across runs. No added physical approximation in these exact algorithms; not independent microscopic accuracy. Retain original, sparse and anode implementations. Candidate selection: anode for short-window charge/waveform, sparse for long general waveform until profiling establishes crossover. Neither production dispatch nor bounded radial recovery verified; user has not supplied bounded pilot result.

### Wire-centering audit — diagnostic committed, not executed

k2a_wire_translation_audit.py (04b4697) compares existing central vs off-center K2A basis tables on shared D domain. Frozen s_green_table.py defines U eta=D-A*u, V uses mirrored x; for u'=u-3k, D'_U=D_U-A*3k, D'_V=D_V+A*3k. Interpolate D on existing grid, preserve radius, theta, time. Compare all six basis cumulative-ion and prompt tables, report L2 and peak-normalized errors on overlapping D nodes. This tests translation hypothesis, not actual wide-event waveform or independent S0. Current frozen transport is nine-wire analytic field; grid mode explicitly restricts starts to k=-3..3, so cannot certify outer wires -8..-4 with it. Need independent wider physical field/weighting reference, edge checks, and actual crossing response comparison before enabling translated per-anode patches or recovering eight wire cases. Do not fold wire indices without D transform. Run `"$V" "$P/k2a_wire_translation_audit.py" --tag v1`; no simulation or frozen table change. Existing bounded pilot remains separate.

### User-directed large statistical and microscopic validation campaign before electronics

User requests after current stages 100,000 events, compare LUT+old/new K2A speed/accuracy, independent Heed+Garfield on ordinary and edge cases, optimize LUT if it becomes bottleneck, then electronics. Clarify unit in campaign plan: 100,000 full PbPb collision events (13-event measured 21.067 s/event implies ~24.4 days serial transport, ~83 million generated primaries and ~68 million crossing records if same multiplicity) differs from 100,000 generated particles (~120 PbPb events, ~42 min serial transport) or 100,000 chamber crossings (~146 PbPb events, ~51 min). Recommend 100k distinct native crossing records as initial response benchmark, with actual collision IDs preserved, additional larger full-event campaign only if requested. No new simulation started. Use fresh independent transport seeds and immutable source manifest; explicitly handle electron/positron ionization (~52% current crossings) and preserve zero/no-signal/blocked/omission statuses. Do not silently select only successful rows. Record geometry/configuration, station/chamber IDs, ancestry, source seeds, momentum, both angles, physical U/V channel labels. 
- Same primary/LUT moments -> original strict K2A vs sparse/anode on identical supported inputs. Compare per-strip signed currents and Q100/Q500/long waveform, prompt separate, leading strip, charge centroid, domain status, repeated timing and wall time, memory/I/O; recovered out-of-domain cases separate (old evaluator returns UNKNOWN). Use waveform for electronics-relevant validation, endpoint only for integrated-charge speed benchmark.
- Independent microscopic reference subset selected before inspecting comparison errors: random ordinary crossings stratified by species, momentum, station, incidence/phase; separate targeted rare high primary/charge, grazing, multiple-anode, high radius, near wire/strip and low-signal cases. Start ~100–200 ordinary and ~30–60 targeted crossings as budget-dependent proposals, ensure multiple independent draws where needed. Distinguish truly independent held-out sources from development stress cases. Matched primary conduction starts for LUT vs uncapped Garfield avalanche source; compare gain/collection/drift/moment and response distributions across seeds, not demand eventwise identical avalanche draws. Exact microscopic moments -> K2A vs individual-ion RKF/direct weighting S0 on matched ion populations, weighted birth reservoir convergence separately when full ion replay prohibitive. Full native species Heed+Garfield reference includes actual chord/entrance momentum assumption unless independent stepwise primary model developed. Independent Heed vs statistical primary source compare population and mark/gap/spatial/time distributions. Keep numerical equivalence tests separate from stochastic physics validation, report uncertainty/tails/failure rates, geometry and fixed-field/no-space-charge limitations.
- Profile source, LUT draw and moment assembly separately, K2A, parsing/serialization, startup, RAM and wall times on user's laptop. LUT may now dominate: measured prior 2.374 ms per successful crossing vs anode Q100 ~0.054 ms amortized. Optimize exact operations first (bulk conditional sampling, array-based moments, remove per-row pandas/CSV overhead, in-memory interfaces), preserve sampling correlations/seed provenance or statistically validate changed RNG sequence; then decide on approximate direct anode statistical model. No optimization speed claimed yet.
- Before electronics: resolve relevant domain/geometry/source failures, verify held-out response metrics and uncertainties, choose waveform implementation and time window, separate prompt electron approximation from microscopic electron response and obtain/calibrate VMM3a settings. No electronics acceptance implied by charge-only parity. Retain frozen models and original results. All steps proposed except observed parity and committed diagnostic above.


### Wire translation basis audit — observed WSL; event diagnostic committed

User ran k2a_wire_translation_audit.py v1 successfully. U/V and +/- wire basis discrepancies essentially symmetric. At |k|=1,2,3 respectively cumulative K0 relative L2 approximately 0.000665199,0.001777743,0.011232522; KA2 0.0013464–0.0013473,0.00622945–0.00622960,0.04718332–0.04718351. Correct D shifts ±0.3,0.6,0.9 mm. Differences may include finite nine-wire field effects and interpolation in D; basis errors alone neither prove physical waveform error nor support extrapolation to outer wires. No production translation enabled. Bounded pilot invocation returned ERROR refusing overwrite because v1 exists; actual acceptance not yet verified, inspect existing crossings.csv/omitted_clouds.csv instead of rerunning/deleting.

Next diagnostic K2AStripEvaluatorTranslated.hh (2073333), common driver macro (0db8a71), isolated target k2a_benchmark_translated (99808f6), k2a_wire_event_audit.py (58e406e). Original primary shifts and physical strip windows retained; only kernel query wire set to zero and D_U/local shifted by -0.3*k, D_V/local +0.3*k. Original strict wire and radius checks remain, translated D checked; no recovery of unsupported wires. Compare 4297 existing short-window jobs and 37 long-window controls against archived strict sparse waveforms, per-event ion/prompt L2, per-strip Q100/Q500/Q7000 max errors, leading changes, absolute centroid errors. Summarize by maximum |wire| and keep all new domain refusals. This is a diagnostic of translation on supported sources, not independent S0. Need wider field convergence/independent transport test to approve outer-wire use. Frozen exporter source is external FROZEN_DIR in spatial-ablation CMake, not present on current branch at expected p3_export_full_spectral_paths.cc; do not assume actual chamber edge behavior or modify frozen source. Candidate next: wider reference field with actual positions sufficiently far from edges, test convergence of central and off-center responses with appropriate strip weighting domain. No new transport or avalanche simulation needed for event audit. User WSL instructions: git pull; cmake --build "$OPT" --target k2a_benchmark_translated -j2 (reconfigure if target missing using previous PRIMARY_LUT_NO_ROOT=ON); "$V" "$P/k2a_wire_event_audit.py" --build "$OPT" --tag v1. Source committed, not yet compiled/executed. No production changes or speed claims.


### Central-anode event translation — observed WSL diagnostic (2026-12-03)

First build attempt failed because new CMake target was not configured; reconfigure PRIMARY_LUT_NO_ROOT=ON resolved it. Event audit v1 completed. 150ns: 4278 of 4286 originally accepted remain evaluable; eight newly blocked IDs 00000215,00001633,00004653,00005296,00006092,00006148,00008778,00008779. Inspect exact reason in event_metrics_150.csv (translated D bounds suspected). No unsupported-wire recovery enabled. Among compared events by maximum abs wire:
| |k|max | n | ion L2 median | p95 | max |
|---|---:|---:|---:|---:|---:|
| central | 0 | 2857 | 0 | 0 | 0 |
| | 1 | 1323 | 7.614843e-5 | 1.725247e-4 | 3.487848e-4 |
| | 2 | 89 | 3.483689e-4 | 1.116003e-3 | 1.298080e-3 |
| | 3 | 9 | 1.610408e-3 | 2.279721e-3 | 2.397181e-3 |
Max Q100 per-strip error normalized to reference peak U/V .002137517/.001974846; zero leading-strip changes in compared events. Max centroid discrepancy U/V .002425136/.002048608 strips, 4.123/3.483 um in strip coordinates (not reconstructed 2D resolution). Long-window 37 jobs: 26 strict accepted, 24 translated accepted, blocked 00001633,00005296; compared counts by |k|max 6,13,4,1; max ion L2 .0009714343, only one |k|=3 control. Translation promising but not exact; comparison to existing K2A, not independent microscopic reference. Eight new refusals and prior eight wire refusals separate. Keep original/sparse/anode strict paths as fallback on originally supported cases. No blind D extrapolation, strip truncation, or translated unsupported wires.

### Wider fixed-field convergence prototype — committed, unexecuted

Located original frozen RKF source in feature/p3-2100v-wire-aware-stereo-weighting-20261120, p3_export_full_spectral_paths.cc blob 038c0ddaa3a8ea150cad543d48211f9de08d4f85. Added isolated wire-convergence/wire_convergence.cc (eb7c1ed), CMakeLists.txt (2875282), summarize.py (b20e177). Reproduces gas ArCO2 70:30,293.15K,760Torr,2100V,30um diameter,3mm pitch,±3mm cathodes, zero B, mobility, RKF .005mm step and endpoint checks, varying only physical wire count 9,17,33,65 and corresponding sensor transverse extent. 1024 independent unit ion trajectories, radii 17,25,100,523um,16 azimuth midpoints, wires 0,±3 for 9/17 and additionally ±8 for 33/65. Record local u relative to birth wire, v, endpoint time on 0..7000ns 10ns grid with post-endpoint hold. Compare central fields at increasing widths and off-center vs central within each width; max/RMS path deviation and endpoint time differences. Diagnostic only: not an independently validated weighting response, not new microscopic avalanche LUT, not chamber-edge model; no approval of translated wide events until direct weighting and response check. Preserve old frozen source and kernel. Build with Garfield only, use exact archived mobility from original Green grid complete.txt (resolve via kernel.json green_axes.grid, verify existing file). User has not yet provided bounded pilot results. Next priorities unchanged: radial audit, transport convergence then independent weighting response, electron source, 100k crossing campaign and microscopic comparisons before electronics. 


### Wider fixed-field convergence — actual WSL COMPLETE (2026-12-03)

User supplied completed 1024 path transport and wire_convergence_v1/summary.json. Mobility /home/stanm/na6p/src/garfieldpp/Data/IonMobility_Ar+_Ar.txt, 36 values. 9/17/33/65 wires cumulative 192/384/704/1024 paths, samples through 7000 ns only (endpoint drift times independently recorded; can exceed this window).
| Central comparison | Max local path delta um | RMS um | Max endpoint delta ns | Max relative endpoint delta |
|---|---:|---:|---:|---:|
| 9 vs 17 | .037928010655 | .018148681196 | 8.848015329 | .000123848684 |
| 17 vs 33 | .002707138935 | .000179265646 | .049340891 | .000001116266 |
| 33 vs 65 | .002995515071 | .000179274475 | .052897246 | .000001087234 |
| 9 vs 65 | .037961722785 | .018155226906 | 8.850303740 | .000124029831 |
Within each width, worst +/-3 local trajectory difference in um: 9=24.73211956,17=.008000523,33=.005748297,65=.005748297; worst relative endpoint discrepancy .0572793711,.0000170504311,.0000010872352,.0000010872343, respectively. At +/-8, 33-wire max .00203384137 um,65-wire .00234642502 um; relative endpoint differences <=1.109e-6. Strong numerical evidence of periodic interior ion transport for sampled starts; 33-wire reference sufficient candidate for further testing vs 65; residual nm-scale differences may include RKF/sample interpolation, not proven numerical noise. 9-wire edge effect large, central nine-wire already close to wider field. No evidence of physical edge periodicity, full waveform/weighting convergence or electron avalanche gain convergence from this result alone. 

Next direct signal diagnostic wire-convergence/signal_audit.py (9793cc4): uses existing 1024 independent RKF trajectory samples, no new Garfield run, no Green interpolation. Hash-pin exact frozen spectral LUT via kernel.json and spectral weighting module via prior k2a_hadron_s0_reservoir_v1/summary.json provenance. Query in local anode coordinates at phase .37 mm for both U/V, +/-5 strip offsets, mirror v/u for V as frozen replay, equivalent D shifts for original physical wire. Compare direct cumulative weighting potential differences per unit ion charge, waveform L2 and peak-normalized per-strip integrated charge at 100/500/7000 ns, prompt start potential differences, by width and wire. Compare matched starts, 64 paths per combination. This only tests transport-induced signal differences under SAME translated frozen weighting model, not independent wide finite-chamber weighting, new K2A, or full electron/avalanche physics. Phase choice provisional; no acceptance gate. Run `"$V" "$WC/signal_audit.py" --tag v1` after git pull. If module relocated, supply --replay-dir with hash-identical source. Full result $R/wire_signal_convergence_v1/summary.json. Unexecuted/unvalidated source. Subsequent stage: generate converged central kernel and compare actual wide native cloud sources against direct weighting reference, address D window by preserving physical strip mapping, retain strict old kernel fallback. No new LUT2 or electronics change. User's 100k benchmark and held-out microscopic validation remain mandatory, and bounded radial pilot result not yet supplied.
