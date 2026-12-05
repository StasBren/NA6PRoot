# Independent review before the PI presentation — 2026-12-05

Reviewer: Claude (independent of the runs; read-only on all frozen inputs). Sources read: `CURRENT_HANDOVER.md`,
`LARGE_MIXED_VALIDATION_20261203.md` (all sections through "PI presentation coordination"),
`../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md`, `../primary-lut/GEANT4_2M_DATASET_INDEX.md`, the
K2A source and the K2A textbook note. Numbers quoted below are copied from those documents or recomputed from numbers
printed there (stated where so). Nothing here was measured anew except where marked "computed here".

## 1. Status of the PI waveform analysis (977 archived muons, central33 v2)

| Item | State on 2026-12-05 |
|---|---|
| Driver `k2a_waveforms_central33`, `mip_chain_c33.py`, `pi_waveform_atlas_root.C`, runner | committed (239bc4c and this update), synthetic stub test passes |
| Pilot `$R/pi_c33_pilot_v1` | **no evidence of execution** (not in any document or chat) |
| Full run `$R/pi_c33_977_v1`, figures, pack | **no evidence of execution** |
| Acceptance of the 977 under central33 | **unknown**; the 48 frozen-K2A refusals (46 `R_EFF_ABOVE_GRID`, 2 `WIRE_NOT_IN_KERNEL`) are not assumed recovered |

So every PI figure now in the deck is still the frozen-K2A 929-muon chain.

**Update (same day, after the WSL run):** pilot PASS; full run 977/977 STRICT with zero omission; results and
measured numbers in `../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md` (Results). The deck now uses the 977. Commands: section 6 of
`../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md` (start with `run_mip_chain_c33.sh status`).

## 2. Statistical reasoning

**2.1 The matched-start pilot is an unexplained outlier, not merely "not replicated".** Pilot 51/192 zeros,
continuation 91/576, same 48 starts, same (new) generator. Computed here from those counts: Fisher exact p = 0.0012;
conditional on the 142 total zeros, P(pilot ≥ 51) = 8.6e-4 (pooled hypergeometric; stratifying by start would not
widen it materially). The geometry-arithmetic control explains why the *historical* and the *new* generator diverge
pointwise; it does **not** explain why two runs of the *same* new generator differ at the 3σ level. Because the pilot
counts reproduce exactly in fresh processes (12/12), the pilot outcomes are a deterministic function of the pilot seeds;
the remaining candidates are (a) a ~1-in-1000 fluctuation, (b) a property of the pilot seed derivation (e.g. repeats of
the same start sharing or overlapping random streams), (c) some other difference between the pilot and continuation job
files. A hint for (b), computed here from the printed per-start histogram (17/18/6/7/0 starts with 0/1/2/3/4 zeros):
dispersion index 1.36, χ² = 65 on 47 df, p = 0.04 against a common binomial; seven starts with 3 zeros of 4 where ≈2.6
are expected. Weak alone, but it points at within-start correlation in the pilot.
*Zero-cost check (no simulation):* compare the pilot and continuation seed rules and per-start dispersion using the
existing `jobs.csv`/`status.csv`; test pilot vs continuation per start (exact conditional test).

**2.2 The combined "18.5% vs 16.1%, upper tail 4%" should not be quoted as evidence of a residual excess.** It pools the
data that triggered the follow-up with the follow-up. The confirmatory sample is the continuation alone: 91 vs 92.7
expected, upper tail 0.59, i.e. no detectable excess. The "localised cathode-side excess" was chosen after looking at 12
bins with 64 runs each; treat it as a hypothesis for a fresh test, not a finding.

**2.3 The MUON_JOINT_V1 holdout cannot establish the ±5% targets it is judged against.** The all-panel UV Q100 interval
is [−1.5, +8.2]% and the ordinary one [−4.3, +5.9]%: both intervals extend beyond ±5%, so "targets met" rests on point
estimates of an under-powered test. If ±5% is the goal, state it as an equivalence test (two one-sided tests) and size
the next holdout for it. Use the holdout's own wording: compatible, not validated.

**2.4 Per-bin electron biases of 8–15% are mostly the reference, not necessarily the model.** Clusters ≥ 100 electrons
are ≈0.18% of clusters but ≈16% of electrons (audit numbers). A bg bin of 16 tracks × 30 replicas holds only ~20 such
clusters, so the Heed per-bin electron mean itself fluctuates by several percent from rare tails alone. Cluster-count
biases (≤ 2.5%) are the well-measured part. *Zero-cost check:* report per-bin bias for electrons in clusters below a
fixed size (e.g. < 50) separately from the tail, and give per-bin bootstrap intervals before reading the 15%.

**2.5 What the source validation does and does not show.** All source checks compare the empirical model with Heed;
Heed is the reference, not experimental truth. They matter for the *fast* chain only. The 977-muon PI plots use the
archived Heed + Garfield++ births directly and are unaffected by MUON_JOINT_V1, LUT2 or any of these biases.

## 3. Physical assumptions with the largest effect on the PI's five questions

1. **Ion mobility (questions 2, 3, 5).** The single-ion Green functions use `IonMobility_Ar+_Ar.txt` (Ar⁺ in pure Ar)
   for Ar/CO₂ 70:30 (documented in `../MUON_PLANE_WAVEFORM.md`, `../SINGLE_ION_2100_CONTROL.md`). In Ar/CO₂ the
   drifting ions are expected to be CO₂-based (cluster) ions with a different mobility; the difference can plausibly be
   tens of percent (literature value not re-checked here). For a field-independent mobility ratio r, every Green
   function obeys G_alt(τ) = G_ref(r τ), so all time-dependent fractions are rescaled in time: F_alt(t) = F_ref(r t).
   The "time to reach 30%" scales as 1/r. This is the largest uncertainty on question 5 and costs nothing to show as a
   band; it is not a reason to delay. A mixture-mobility kernel would be a new single-ion transport, to discuss first.
2. **Absolute gain (questions 1, 3, 4).** Absolute charges (fC) depend on the Magboltz cross-sections and the Penning
   transfer r = 0.57. A few-percent change of r or of the field changes the gain by tens of percent; nothing in the
   chain anchors the gain to a measured gain–voltage curve for this geometry. The 4% source debates are an order of
   magnitude below this. Present fractions and shapes as model results and absolute fC as model-dependent until
   anchored (literature or a lab measurement of gas gain for Ar/CO₂ 70:30, 30 µm wire, 3 mm pitch, 6 mm gap).
3. **Geant4 Edep is not an input to the signal chain.** Heed regenerates the primary ionisation from the track, so
   "Landau → Poisson + electrons → gain" in the PI's sense is Heed's energy-loss model, and Geant4 Edep is an
   independent estimate of the same physics. For thin gas layers Geant4's standard energy-loss fluctuation models are
   known to differ from photo-absorption-ionisation models; check which EM physics (PAI or standard) the 2M production
   used before overlaying the two. Report the ratio ΣEdep/ΣN_e (an effective W) rather than a fitted MPV comparison.
4. **7 µs window and ±5 strip windows.** At 7 µs the ions are still drifting (U+V ≈ 58% of the avalanche charge in the
   frozen chain), so "integrated charge per muon" is a function of the integration time, not a saturated total; the
   strip windows truncate the far tail. Both enter any "fraction" definition (see section 5).
5. **Prompt-electron step, fixed field, no space charge, interior wires only.** Correctly labelled in the deck; small
   for single muons (electron share ≈2.4% of the ion charge in the frozen chain).

## 4. Validation methodology

- **K2A against direct ion weighting** has been done on 5 development muons with the seven-wire kernel (waveform
  L2 ≤ 0.53%, Q100 ≤ 0.23%). Central33 has never been compared with direct weighting, and the cloud-moment
  compression error is unknown for wide, radial-tail and recovered clouds. For questions 2–5 this is the most relevant
  missing *algorithmic* validation. A direct-weighting replay of ~20 of the 977 muons (spanning charge, wire spread and
  the recovered ones) would close it; it uses existing ion reservoirs where they exist. Recommended for the thesis,
  not required for an internal progress talk if labelled.
- **Numerical vs physical checks are kept apart correctly** in the documents (sparse time and node accumulation are
  algebra; central33 translation and moments are approximations; coverage ≠ efficiency). Keep that separation on the
  slides.
- **The 93,158-crossing benchmark** is used correctly as performance and coverage only.

## 5. The "30–40%" — definitions the analysis now reports

`mip_chain_c33.py analyze` writes `root_inputs/fraction_definitions.csv` and the crossing times of 30% and 40% per
definition (`mip_chain.json`, key `fraction_threshold_times_ns`), figure 25:

| | Numerator | Denominator |
|---|---|---|
| D1 | U+V ion charge to t | avalanche ion charge (mean of per-muon ratios; earlier deck) |
| D2 | same | same, ratio of sums (charge-weighted) |
| D3 | one plane | avalanche ion charge |
| D4 | U+V ion + prompt electron | avalanche ion charge |
| D5 | U+V ion to t | U+V ion to 7 µs (share of the signal induced within the window) |

Frozen-chain values for orientation (929 muons, D1): 21.2% at 100 ns, 28.4% at 200 ns, 36.8% at 500 ns, 42.7% at
1 µs; 30% at ≈240 ns and 40% at ≈730 ns. Without the PI's definition no choice among D1–D5 is "the" 30–40%.

## 6. Is another experiment needed before showing the PI?

**No new simulation is required** for an internal progress presentation, provided that:
1. the 977-muon central33 replay is actually run (computation on existing births, already prepared) and only its
   measured acceptance is shown;
2. the no-avalanche topic is either dropped from the main deck or presented with 2.1–2.2 (pilot unexplained,
   continuation consistent, LUT unchanged);
3. the mobility and gain caveats of section 3 are on the slides that show times and absolute charges.

Zero-cost analyses worth doing first: 2.1 seed/dispersion audit (only if the no-avalanche topic is shown); the
mobility time-rescaling band for question 5. Worth discussing for the thesis, not before the talk: central33 vs direct
weighting on ~20 archived muons; a mixture-mobility single-ion kernel; anchoring the gain to a measurement.

## 7. Six-million-parent Geant4 bank

It adds one thing: a high-statistics Geant4 Edep reference (and a check that the 977 matched crossings are a fair
sub-sample: identity, Edep equality, eligibility). It adds nothing to the signal questions, because the signal chain
does not use Geant4 Edep and the 6M parents are not microscopic avalanches. Prepared as a read-only, optional step
(`pi_edep_2m_reference.py`, runner mode `edep2m`; same eligibility function as the original selector, single
streaming pass with SHA verification). Use it as a backup slide, labelled "Geant4 energy deposit, not Heed".

## 8. Recommended presentation structure (≈14 main slides + appendix)

**A. Direct microscopic chain, 977 archived muons (the PI's five questions)**
1. Chain and sample (977 non-sealed archived muons; what is microscopic, what is model).
2. Q1 energy loss and primary ionisation: Geant4 Edep (optional 2M reference), Heed electrons, effective W.
3. Q1 gain: ions per electron (zero fraction, mean, θ), ion charge per muon.
4. Q2 induced current (example muon, U and V).
5. Q3 integrated induced charge vs time (example) and its distribution at 100 ns, 500 ns, 7 µs.
6. Q4 CR-RC³ stand-in: waveform vs Tp and peak distribution (not VMM3a).
7. Q5 fraction vs time: definitions D1–D5, 30/40% times, mobility caveat.
8. Old vs new kernel: common population (model change) and expanded population (selection change), recovered muons.

**B. How the strip signal is computed (K2A)** — the three existing method slides: exact rearrangements (sparse time,
node accumulation) vs approximations (cloud moments, central33 translation, prompt step) vs numerical coverage.

**C. Fast statistical chain — separate validation, not used for A**
9. Fast chain and speed (93k benchmark: performance and coverage only).
10. Primary-ionisation emulator MUON_JOINT_V1 vs Heed on fresh native tracks (compatible within the stated intervals;
    not validated to ±5%).
11. Avalanche LUT2: matched-seed reproducibility closed pointwise; survival compatible in the confirmatory sample.

**D. Open issues and next steps** — mobility, gain anchoring, central33 vs direct weighting, VMM3a, hadrons.

**Appendix** — K2A derivations, V-plane figures, definitions, all numbers with sources.
