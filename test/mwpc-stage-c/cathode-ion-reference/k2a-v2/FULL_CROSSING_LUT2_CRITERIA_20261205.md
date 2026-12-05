# Full-crossing microscopic avalanche vs frozen LUT2 — predeclared criteria
**2026-12-05, Claude. Fixed before any microscopic output of this experiment exists.** `full_crossing_lut2_validation.py prepare` records the SHA-256 of this file in `plan.json`; `report` refuses to run if the file has changed. Any later change of criteria requires a new document, a new tag and a new prepare, and the old result stays reported. Nothing here is tuned to a result; no frozen model, LUT, kernel or dataset is modified.

Source of the design: INDEPENDENT_HADRON_DOWNSTREAM_REVIEW_20261205.md §4.

## 1. Question
At true Heed start positions of real native crossings, do fresh independent microscopic avalanches reproduce the frozen LUT2 (`lut_20261130T190842Z`) per-electron survival and charge distribution, cloud geometry, crossing birth charge and the crossing UV Q100 after the frozen central33 K2A?

## 2. What is and is not tested
Tested: LUT2 tabulation and 0.1 × 0.2 mm folded-cell pooling, quadrant folding, the K256 reservoir moments used in the LUT records, the historical arithmetic conventions and the cathode-surface (boundary-pinned Heed electron) region, all propagated to crossing level.

Not tested: the thermalised-start convention itself (both arms use 0.1 eV isotropic at w = t = 0, translated to the Heed w0 and t0), Heed (both arms use the same Heed electrons), space charge, finite chamber edges, Ar+ mobility, electronics. A PASS is a statement about LUT2 versus the LUT2 generator physics at these starts, not an experimental validation.

## 3. Samples and independence
- Starts: the existing direct-Heed replicate **r000** of selected crossings of the hadron native holdout (`muon_ionization_calibration_hadron_native_v1`) and the muon joint holdout (`muon_ionization_calibration_joint_v1`). The plan and Heed output hashes of both are checked. These crossings come from the 147-collision native bank; LUT2 was trained on the historical J/psi-campaign muon archive plus uniform synthetic extras, so the starts are not LUT2 training data.
- Selection (metadata only, never response): hash order `sha256("full-crossing-lut2-20261205|select|<source>|<panel_id>")` within length class. Quotas: hadron 40 ORDINARY / 20 SHORT / 20 LONG; muon 28 / 6 / 6. Not population weighted.
- Every retained Heed electron of a selected crossing is one microscopic job. Starts outside the executable's domain (|u| ≤ .15 cm, |v| < .3 cm, outside the 15 µm anode, evaluated with the executable's own double arithmetic) are excluded from both arms and counted.
- Seeds: `2000000001 + int(sha256("full-crossing-lut2-20261205|<electron id>")[:12],16) mod 2000000000`, i.e. in (2e9, 4e9]. All historical archive, LUT2 extras (rule `1 + (heed_seed + 104729 (i+1)) mod 2e9`), matched-start pilot and continuation seeds lie in [1, 2e9], so the new avalanches are disjoint from every previous avalanche by construction. Uniqueness within the experiment is enforced.

## 4. Arms
- **Microscopic (main):** `mwpc_matched_start_arithmetic_control_v1`, mode `both` = historical field geometry arithmetic (pitch .1·3.) and historical initialisation, the configuration that reproduced 12/12 historical avalanche counts. Ar/CO2 70/30, 293.15 K, 760 Torr, Magboltz on the fly (SetMaxElectronEnergy 200, Initialise(false), no gas file), Penning 0.57, 9 anodes 2100 V radius 15 µm, cathodes ±3 mm, no avalanche size limit, full-callback cloud moments (wire = nearest anode of the birth), 64-ion reservoir per cloud. Executable SHA-256 recorded at prepare and re-checked at run and report.
- **Microscopic arithmetic side arm (diagnostic, not a gate):** the first 1000 included electrons in hash order, mode `baseline` (literal .3 cm pitch, explicit pre-initialisation seed), same seeds.
- **LUT2:** for each electron the exact cell pool (`pool_start`/`pool_idx` after `fold_signs`) is its predictive distribution. Crossing birth: 2000 Monte-Carlo sums of independent pool draws. Crossing UV: 200 LUT2 draws per crossing through `moments_rows` and frozen central33 v2 (kernel id 44ffdfa7…), all prepared and evaluated **before** the microscopic run.
- **Moment convention for the microscopic arm at K2A:** exact full-callback cloud means (N, w, r_eff = exp⟨log r⟩, C1, S1, C2, S2, A), LUT2 T1 timing (every cloud of a primary at the primary's charge-weighted mean birth time), t_rms = 0, t_raw_rms = cloud time RMS, min_clearance = r_min − 15 µm. K2A reads only primary, wire, t, N, r_eff, D_U, D_V, C1, S1, C2, S2, A. Difference to LUT2: LUT2 moments come from the K256-per-primary inverse-inclusion reservoir; the microscopic moments are exact. This difference is part of what is tested.

## 5. Statistics
- Electron charge Q = Σ cloud N_fC (exact ion count × e in both arms). Discrete/atomic predictive (atom at Q = 0, finite pool): **randomized PIT** = F(Q−) + U·(F(Q) − F(Q−)), U ~ U(0,1) from a fixed stream; uniform under H0. Crossing birth and UV: rank PIT (r + U(t+1))/(n+1) against the exchangeable LUT2 draws.
- Zero-ion count: exact Poisson-binomial over the per-cell zero probabilities (reported, two-sided p).
- Crossing z = (micro − E_LUT)/SD_LUT; birth E and Var are exact sums of pool moments, UV from the 200 draws.
- KS against uniform with Stephens' asymptotic p.

## 6. Gates (tolerances are the `TOL` dictionary of the script)
Electron level, included electrons:
| Gate | Criterion |
|---|---|
| E_survival_all | \|p_zero,micro − mean p_zero,LUT\| ≤ 0.03 |
| E_survival_<stratum> | same, every stratum with ≥ 500 electrons: \|v0\| bins [0,1), [1,2), [2,2.6), [2.6, 3−10⁻³), cathode surface (3 − \|v0\| ≤ 10⁻³ mm); \|du0\| bins [0,.5), [.5,1), [1,1.5]; source hadron / muon |
| E_mean_charge | \|ΣQ_micro / ΣE_LUT[Q] − 1\| ≤ 0.05 |
| E_posmean_charge | conditional positive mean ratio within ±0.05 |
| E_pit_ks | KS p > 0.01 |
| E_offwire | charge fraction on dk ≠ 0 within ±0.01 absolute |
| E_reff | charge-weighted r_eff ratio within ±0.02 |
| E_A | charge-weighted folded A within ±0.05 absolute |
Crossing birth (B_) and crossing UV Q100 (U_): ratio of sums within ±0.05; mean z within ±0.2; var z in [0.8, 1.25]; KS p of the PIT > 0.01. A crossing enters the UV gates only if the microscopic K2A row is usable and ≥ 190 of its 200 LUT2 draws are usable; exclusions are counted, never imputed.

Descriptive only: C1 and delay charge-weighted means, the zero-count Poisson-binomial p, per-stratum PIT KS, the side arm, multi-wire avalanche count, and survival/charge by Magboltz table state (each shard process starts with the 200 eV tables and Magboltz rebuilds them to 400 eV inside the process once an electron exceeds 200 eV; the historical LUT2 chunks of 1000 electrons had the same in-process behaviour, so both arms are state mixtures).

## 7. Power and verdict rule (fixed now)
- **Null calibration at prepare:** every gate is evaluated on 200 pseudo-microscopic replicates in which the microscopic realisation is replaced by an independent LUT2 pool draw of the same electrons (electron and birth gates) and by a leave-one-out LUT2 draw (UV gates). A gate whose null pass rate is < 0.95 is **UNDERPOWERED**: it is reported with its value but does not enter the verdict.
- **Verdict:** PASS if every powered gate passes, otherwise FAIL, with the failing gates listed. If the joint null pass rate of the powered gates is < 0.90 the verdict carries the suffix `_LOW_SPECIFICITY`.
- **Completeness:** more than 0.5 % failed microscopic avalanches (ok = 0) makes the report refuse; failed avalanches are excluded from both arms and counted.
- **Cathode surface:** the matched-start audit already shows a reproducible survival excess at boundary-pinned starts (|v0| within 0.2 µm of a cathode). The verdict is on ALL electrons; the NON_SURFACE and SURFACE results are always reported. No post-hoc exclusion of the surface stratum.
- A FAIL does not trigger LUT2 retuning inside this experiment. Any LUT2 change would be a new versioned model with a new independent test.

## 8. Cost and outputs
About 120 crossings and of order 10⁴ electrons (exact count printed by prepare, with an estimate at 1.5 s per avalanche); 16 main shards + 2 side shards, run `--parallel N`. Prepare also writes ~24k moment files for the LUT2 arm. Output `$R/full_crossing_lut2_validation_<tag>/`: `plan.json`, `selection.csv`, `electrons.csv`, `jobs/`, `lut/{draws.csv,birth_mc.npz,batch.csv,moments/}`, `null_calibration.json`, `micro/<shard>/{status,clouds,reservoir}.csv`, `report_<rtag>/{summary.json,electrons.csv,crossings.csv,batch.csv}`. The microscopic reservoirs (64 ions per cloud) are kept for the later S0 vs central33 regression.
