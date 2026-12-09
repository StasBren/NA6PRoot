# Independent detector-level review: accuracy budget, stopping rules and roadmap (Claude, 2026-12-09)

**Scope.** This is a read-only review. No frozen model, LUT, kernel, run or source was changed, and nothing was launched.

**Read:**
- `PROJECT_MANIFEST.md`.
- `CURRENT_HANDOVER.md`, through "P2b thin-layer diagnostic COMPLETE".
- The chronology, `LARGE_MIXED_VALIDATION_20261203.md`.
- `EXCLUSIVE_SOURCE_OWNERSHIP_DESIGN_20261209.md`.
- `NA60_VMM3A_READOUT_CONTRACT_20261202.md`.
- My previous reviews: `INDEPENDENT_ELECTRON_SOURCE_REVIEW_20261207.md`, `INDEPENDENT_P1_FACTORIAL_REVIEW_20261208.md`, the 12-05 reviews.

**Numbers used** are from those files. Back-of-envelope estimates are marked *(est.)*. They set the order of magnitude, not a gate.

## 0. Summary

1. **Stop microscopic arbitration of e± transport.**
   - P2b settles the one microscopic question that changes a detector observable at first order: the hit/no-hit probability in thin layers. Geant4 deposition gives 0.580 and discrete Heed (NewTrack) gives 0.573. Heed's continuous delta transport gives 0.150 and is wrong there.
   - Nothing that P1 and TrackDegrade left unresolved (tens of µm of lateral spread, roughly ±30% relative multiwire probability for 8–10 keV electrons) would change the architecture.
   - Carry it as a systematic envelope instead and check its effect once at event level (E1, §8).
2. **The hybrid architecture is justified, in its simplest form.** That is:
   - restricted Heed-calibrated empirical source for fast μ/h;
   - Geant4 deposits for every explicit e±;
   - labelled Geant4-deposit fallback for slow hadrons and ions;
   - a common LUT2 and K2A.

   Ownership by species and pre-step state needs no genealogy. A Geant4-only source would be adequate for e± and slow particles, but not for signal muons: angle-dependent resolution and timing depend on cluster statistics, which a single long Geant4 step does not contain (§2).
3. **Ownership is essential, not optional.**
   - Without it, up to about 7.9% of all gas Edep (P0b: 14.64 of 184.77 MeV) can be counted twice, in roughly 7% of fast-parent crossings *(est.)*. That lands exactly in the charge and position-residual tails.
   - The fix is cheap at T_c = 990 eV. Most of G3, all of G5 and G6 are not needed before integration (§6).
4. **The proposed targets mix calibratable scales with model errors.**
   - The absolute yield and absolute mean strip charge will be absorbed by the gain calibration. They need to be specified *relative between populations*.
   - The efficiency target of 1 pp per plane is too loose for multi-plane tracking.
   - The occupancy target of 5% is tighter than the upstream background flux is known.
   - Section 3 gives a stratified replacement.
5. **The largest detector-level uncertainties are not microscopic.** They are, in rough order:
   - absolute gain and its fluctuations, including Penning;
   - ion mobility and its effect on the shaped signal;
   - the electronics transfer function, threshold and noise;
   - geometry tolerances;
   - the upstream Pb–Pb background flux.

   The project now has a validated source-to-strip chain and **no electronics model and no comparison with prototype data**. Those, not more e± transport, are the next essential work.

## 1. Scientific implications of P1, P2 and P2b

**P2b (100 keV e⁻, about 0.1 mm of gas).**
- Geant4 and NewTrack agree on P(zero birth) to within 0.7 pp (CIs about ±3.5 pp). Heed's delta transport is 42 pp lower.
- Two different collision-statistics models agree, and a continuous-slowing-down model does not. That is the signature of missing straggling.
- **Implications:**
  - Heed's continuous delta transport must not be used as a reference for boundary, escape, skim or zero-probability questions, or for the thin-layer part of P0c.
  - Geant4's Urban fluctuation model plus binomial conversion gets the zero probability right at this node.
- **Two limits.** It is one node. The means differ: Geant4 1.58 [1.16, 2.17] against NewTrack 1.23 [0.98, 1.51]. So the upper tails are not shown to agree. For occupancy only P(0) matters at first order, which is the reason this is enough.

**P1 (Urban vs single scattering × Møller–Bhabha vs Penelope).**
- The scattering model changes the lateral RMS by 4–8 µm at 1–3 keV. That is irrelevant against a 1.7 mm strip pitch and an induced-charge width of about 2.4–2.5 mm.
- At 8–10 keV the multiwire probability varies by up to about 0.1–0.2 absolute between arms. Every factorial contrast includes zero.
- The stopping-power control (I = 189.6 eV) moves the multiwire probability in the expected direction (longer paths) by a similar amount.
- The placement audit removes midpoint placement as an explanation.

**P2 (TrackDegrade).**
- At 8–10 keV, Degrade sits on the *opposite* side of Geant4 from Heed. Multiwire probability at 10 keV:
  - Degrade 0.44;
  - Geant4 Urban 0.64, single scattering 0.61;
  - Heed 0.77.
- At 1 keV it is the widest of all models.
- The three-model envelope is about ±30% relative on multiwire probability for 8–10 keV electrons and tens of µm in RMS. That roughly matches the Geant4–Heed spread whose strip-level effect P0c measured: profile TV ≤ 1.05%, centroid differences ≤ 45 µm on 10 keV *background* deposits.
- Endpoint definitions differ (Degrade thermal endpoints against Geant4 Edep placement), and Degrade's keV elastic angular distributions are approximate. None of the three is truth.

**Is more microscopic work justified?** Only if a plausible result would change a detector observable beyond the budget in §3, or change the architecture. Neither holds:
- every candidate e± model goes into the same slot (Geant4 deposits);
- the measured spread is ≪ strip pitch, induction width and the resolution target.

Stop here. Propagate the envelope once (E1).

**Self-criticism.**
- My 12-07 review recommended P1 and P2 in sequence. P0c already indicated small strip-level sensitivity. The cheaper and decisive test was P2b plus an event-level propagation. The factorial and Degrade campaign were less decision-relevant than I framed them.
- My 12-08 estimate that a 1 mm (0.7 mm) range cut might convert to about 5 keV was wrong in practice. The native 990 eV is Geant4's default lower edge of the production-cut energy range. Geant4 prints this floor for gases with sub-mm to mm range cuts; the familiar output for G4_AIR at 0.7 mm also shows 990 eV.
  - Consequence: changing the *range* cut will not move T_c until the converted value exceeds the floor. A 1 vs 3 keV test needs an explicit energy setting; verify the printed value.

## 2. Production architecture (offline on Sasha's Geant4 files)

### 2.1 Is the hybrid justified? Could Geant4-only suffice?

**What each population needs:**

| Population | What matters at detector level | Source |
|---|---|---|
| Signal and background μ, fast hadrons (βγ 0.5–250) | Cluster count and cluster-size statistics along the chord: Landau width, **resolution versus incidence angle**, first-cluster arrival time, δ tails | Restricted Heed-calibrated empirical source (H_r). A long Geant4 step with Urban fluctuations gives the total loss but no cluster positions or counts. |
| e± of any origin | Real transport geometry (curl, escape, re-entry), thin-layer P(0) | Geant4 deposits (E), validated at first order by P2b |
| Slow p, d, α, ions, fragments | Heavily ionising and almost always above threshold. Matters for occupancy counts and cluster size, not cluster statistics. | Geant4 deposits / W fallback (G), labelled. **Do not build Heed sources for low βγ.** |
| Neutrals | Only through their charged secondaries | None |

**Why muons need cluster statistics (est.).**
- For a track inclined so that its projection along the strip coordinate is L ≈ 1 mm, the centroid spread from N_cl ≈ 16 clusters with Landau-distributed sizes is σ ≈ L/√(12·N_eff).
- N_eff is reduced by cluster-size fluctuations to roughly 5, giving σ ≈ 130 µm. That is the same size as the 100–200 µm target.
- This is the angle effect already visible in the PI strip-incidence slides. It is the one microscopic property that survives induction for signal muons. The H source reproduces it; Geant4-only does not.
- Keep the H source. It is already calibrated to a few percent and costs nothing at runtime (empirical library).

**Simplest consistent ownership.** Route each gas step by species and pre-step βγ: H_r, E, G or none. This needs **no parent/creator genealogy**, so it survives sparse upstream files. Genealogy-based schemes (for example, dropping daughters on the first visit) need parent IDs, creator processes and visit logic, and fail on re-entry. Reject them.

### 2.2 What upstream files must contain

**Minimum** for the hybrid:
- Per event: global event ID, absolute event time (needed for pile-up within the ~240 ns dead time and for summing currents across events), and geometry, version and configuration hashes.
- Metadata: Geant4 version, physics list, production cuts per couple (the T_c actually used) and the gas material definition.
- Per gas crossing for μ/h: track ID, PDG, entry and exit points, momentum at entry, time and chamber ID. The existing HitsMuonSpec already has this.
- Per gas step for e± (and for G-owned species):
  - track ID and PDG;
  - **pre-step and post-step position**;
  - pre-step kinetic energy;
  - total and non-ionising Edep;
  - global time;
  - chamber ID;
  - visit index, or enough to derive it.

  The existing `gasStepsMuonSpec` stores post-step points of positive-Edep steps only. The pre-step point cannot be recovered after a zero-Edep step. Ask for the pre-step point explicitly.

**For validation only** (small samples): parent ID, creator process, secondary births and the full per-track energy ledger (G1/G2).

**If only crossing-level e± information is delivered:**
- Fall back to chord placement for e±. P0a found 41% of single-visit e± positive steps more than 1 mm from the endpoint chord (32 MeV), so this mainly degrades background cluster size and occupancy shape.
- Quantify it in E1 as a separate variant before accepting it.
- Data volume for step-level e±: about 780 positive gas steps per mixed collision → roughly 50 kB per collision at about 60 B per step, roughly 50 GB per 10⁶ collisions *(est.)*. Affordable. Request step-level.

## 3. Error budget

### 3.1 Principles

1. **Three tiers.**
   - **A — correctness:** exact or numerical tolerance. Failure is a bug.
   - **B — calibratable scales:** gain, noise, threshold, yield per unit energy. The data will set these; the simulation needs the right *functional form* and correct *relative* scales between populations.
   - **C — modelling approximations:** propagated as systematics against detector-level tolerances.
2. **Allocation.** For each observable, the response-model share (ionisation + avalanche + induction) should be ≤ about 1/3 of the total tolerance. In quadrature it then adds about 5% to the total. The rest belongs to upstream physics or flux, electronics, alignment and reconstruction.
3. **Stratify.** A global average hides vulnerable classes. Use separate requirements for:
   - signal muons;
   - background charged tracks;
   - low-energy e± and γ-induced hits;
   - near-threshold or thin-layer crossings;
   - boundary and re-entry cases;
   - high-occupancy events.

### 3.2 Critique of the proposed targets

| Proposed | Assessment | Replacement |
|---|---|---|
| Mean primary yield 5% | Absolute yield is absorbed by the gain calibration (gain itself is uncertain at tens of %). What cannot be absorbed is a **population-dependent** error. | Relative yield per unit Edep between H_r, E and G ≤ 3%. Literature W kept within 5% only as a sanity check. |
| Mean strip charge 5% | Same: calibrated. | After a single global gain calibration: charge quantiles P5/P50/P95 within 10%, P99 within 20%. U/V charge-ratio mean within 2% and width within 10% (stereo matching uses it). |
| Charge width 10% | The width is dominated by Landau and Polya. What matters is the low tail (efficiency) and high tail (10-bit saturation, δ). | The quantiles above. |
| Position bias 10–20 µm | Reasonable, but the absolute bias is set by alignment and data-driven corrections. | The *in-cell S-curve amplitude* reproduced within 10 µm for the reference algorithm. No absolute bias claim. |
| Resolution 5–10% relative | Core: adequate *(est.: a 10% error on σ_x changes σ_M by about w²×10%, with w the position share of the mass resolution)*. Missing: tails and angle dependence. | Core σ per incidence-angle bin within 10%. **Tail fraction (\|r\| > 3σ) within 0.5 pp absolute.** |
| Efficiency 1 pp | **Too loose per plane.** With 8 planes required, 0.99⁸ = 0.923 against 0.98⁸ = 0.851, a 7 pp track-level difference. | Response-model-induced per-plane plateau uncertainty ≤ 0.2 pp. Turn-on position versus threshold within 5% in charge units. Track-level ≤ 1 pp. |
| Background occupancy 5% | Tighter than the upstream Pb–Pb flux is known (hadronic and neutron background, plausibly tens of %). | Response-induced occupancy and cluster multiplicity per crossing within 10%. Upstream flux uncertainty stated separately. |
| Two-track 1–2 pp | Fine as a curve. The headline should be a distance metric. | Separation distance at 50% efficiency within ±0.2 mm. Curve within 3 pp per distance bin. |

**Missing from the list:**
- Cluster size: mean strips per view within ±0.1 strip; P(≥5 strips) within 20%.
- Arrival time: offset within 2 ns after common t0; resolution within 15%. Both are electronics-dominated.
- Thin-layer P(0) for skimming and boundary e±: within 0.05 absolute.
- Dead-time and FIFO loss fraction within 20%.

### 3.3 Tier A (hard) gates

- Ownership census: every gas step has exactly one owner, and owned native Edep sums to the native total (≤ 10⁻⁶ relative).
- Per-track e± energy ledger, process-aware.
- Restricted-plus-explicit energy closure in expectation within 3% (§6).
- Geometry, strip mapping, current signs and units: unit tests.
- Event and time bookkeeping across chambers.
- Deterministic seeds.
- LUT2 and K2A numerical parity ≤ 10⁻⁶ against reference evaluators.

These are not negotiable and cost little.

### 3.4 Which microscopic effects survive to detector level

| Microscopic effect | Survives? | Why |
|---|---|---|
| e± lateral spread (µm to 0.1 mm), Urban / single scattering / Degrade | **No** for signal; marginal for background cluster shape | ≪ 2.4 mm induction width and 1.7 mm pitch. P0c: TV ≤ 1.05%. |
| 8–10 keV multiwire probability (±30% between models) | Weakly: background cluster size and centroid of background hits (≤ 45 µm) | P0c. Confirm once in E1 with thresholds. |
| Thin-layer P(0) | **Yes**, occupancy of skimming and boundary e± (a few % of e± crossings) | Binary hit/no-hit. Settled by P2b. |
| Cluster count and size statistics of μ/h | **Yes**: resolution versus angle, Landau tail, timing | §2.1. The H source has it. |
| δ-ray tail of fast parents above ~3–10 keV | **Yes**: resolution tails. P(T > 3 keV) ≈ 2.5%, P(T > 10 keV) ≈ 0.7% per 6 mm crossing *(est.)* | Rutherford rate is robust. A 10% range-model difference changes the tail by about 0.1 pp: negligible. |
| Double counting of above-cut δ | **Yes**: up to ~8% of gas Edep, in tails | Must fix (§6). |
| W and Fano | Only W, as a common scale | F ≈ 0.2 is negligible against Polya gain variance. |
| Heed's 189.6 eV I value | No | Heed's delta transport is not used in production. |
| Degrade Penning in the source | No | Avalanche Penning (gain) is the relevant knob and is calibrated. |

**Dominant non-microscopic terms:**
- **Gain scale and Polya shape.** The efficiency low tail is set by Polya θ, which LUT2 contains.
- **Ion-tail ballistic deficit** with 100–200 ns shaping (Ar⁺ mobility).
- **VMM transfer function, threshold, noise and cross-talk.**
- **Gap and wire geometry tolerances.** At this gas gain, a 50 µm gap change is plausibly a gain change of order 10% *(est.)*.
- **Upstream background flux.**

## 4. Stopping criteria

A component is **sufficiently validated** when all of S1–S4 hold, or S5 applies:

- **S1 — Correctness.** Its Tier-A gates pass.
- **S2 — Envelope.** For every credible alternative model, the propagated *detector-level* shift in each stratum that contributes ≥ 5% to an observable is:
  - < 1/3 of that observable's tolerance → **neglect** (keep the baseline, document);
  - between 1/3 and 1× the tolerance → **carry as a systematic** (baseline plus envelope variant);
  - \> 1× the tolerance → continue, preferably with data, not another model.
- **S3 — Decision relevance.** No remaining experiment has a plausible outcome that would change the baseline choice, the architecture or a budget verdict.
- **S4 — Statistical adequacy.** The confidence interval on the detector-level *shift* is narrower than the tolerance. If not, add statistics to the cheap downstream propagation, not to the microscopic model.
- **S5 — Data override.** Once prototype or test-beam data exist for an observable, model-against-model arbitration for that observable stops.

Agreement with Heed is not a criterion where Heed is not credible: delta transport, thin layers, low βγ.

**Application to current and remaining items**

| Item | Verdict |
|---|---|
| Further P1 (n512 factorial), more TrackDegrade, more Geant4 scattering models | **Abandon.** S3 fails: the outcome cannot change the E slot. Envelope goes into E1. |
| ESTAR retrieval, Heed runtime material dump | **Abandon.** Not used in production; expected effect about 1%. |
| G3 full spectral matching 1–10 keV, G6 genealogy census | **Abandon or reduce.** δ of 1–10 keV have range ≤ 2 mm and are mostly local. Only the expectation closure matters (§6). |
| G5 threshold invariance (1 vs 3 keV) | **Postpone.** One completeness check before a production freeze, with explicit energy cuts. |
| Low-βγ Heed sources for hadrons | **Abandon** in favour of the labelled G fallback. Check the relative yield per unit Edep (Tier B). |
| Muon source spatial tails / variance (open since 12-05) | **Postpone** unless E4/E5 show sensitivity. |
| S0 versus central33 on new domains (my item) | **Desirable**, small. Required only if a new geometry or collection domain is used. |
| Ownership core (G1, G2, expectation closure) | **Essential.** |
| E1 event-level envelope, electronics, prototype-data comparison | **Essential** (§8). |

## 5. Geant4 deposition as baseline

**Yes, for e± and slow charged particles.**
- The baseline is the native configuration (Urban msc, Møller–Bhabha, 990 eV, the native step limits), because Sasha's files will contain exactly that. Any alternative would require rerunning upstream Geant4, which is not the plan.
- Systematic variants applied in the response stage, without rerunning Geant4:
  - (a) lateral smear of e± deposits covering the Urban / single-scattering / Degrade spread at matched energy (scale ∝ residual range);
  - (b) ±3% relative yield per unit Edep for E and G against H_r;
  - (c) thin-layer P(0) ± 0.05 (via a binomial-F variation, or segment versus midpoint placement).
- The large Heed-delta-like (0.15) variant is *excluded*, because P2b falsifies it.

**Not for fast μ/h** (§2.1): keep H_r.

**One caveat.** If upstream production ever switches the gas to PAI, re-evaluate. Geant4 PAI plus cluster emulation might then replace H_r, which would be simpler, but only after the angle-dependent resolution test.

## 6. Exclusive ownership at T_c = 990 eV

**Physical consistency.** Yes. Splitting energy transfer at a production threshold is the condensed-history partition, and at 990 eV it is especially benign:
- sub-cut δ have CSDA range ≤ 0.056 mm, so treating H_r clusters as local is excellent;
- explicit δ above 990 eV are rare: 0.074 per 6 mm crossing *(est., β ≈ 1)*, so the extra Geant4 tracking cost is negligible.

**Accounting.**
- A Heed cluster carries ω = T + B (shell binding) plus relaxation. A Geant4 standard-model δ carries T. The binding energy of an above-cut collision sits inside Geant4's *restricted* continuous loss, which H_r steps ignore.
- Dropping Heed clusters with ω ≥ T_c therefore loses about B per above-cut collision. That is ≲ 0.07 × (0.25–3.2 keV) ≈ tens of eV per crossing against ~1.5 keV mean loss: about 1–2% of the mean, in the ~7% of crossings that have a δ anyway *(est.)*.
- The threshold mismatch band (T ∈ [990 − B, 990) dropped in Heed but never produced in Geant4) is comparable and local.
- **Decision rule.** Accept without correction if the expectation closure (restricted H energy/cm + Geant4 δ birth energy/cm against unrestricted H energy/cm) is within 3%. Otherwise add the dropped cluster's (ω − T) as a local deposit where Heed provides the shell, or use ω ≥ T_c + B_L.
- Do not build a process-resolved relaxation model for this.

**Simpler alternatives considered.**
- (i) Ignore double counting: rejected. It distorts the tails at the level of the budget.
- (ii) Genealogy-based daughter removal: rejected (§2.1).
- (iii) Unrestricted H with Geant4 δ suppressed: needs upstream changes.

The restricted source is also cheap to build. If the existing Heed cluster libraries store `energy_transfer_eV` (as the native mixed exporter does), restriction is a **filter plus a rate and mark refit on fresh tags**, not new Heed production. Verify that the calibration pools contain the transfer energy. If not, one regeneration is needed.

**Minimum validation before integrating the mixed response:**
1. G1 census on real native steps.
2. G2 ledger on simple isolated e⁻ tracks.
3. Reduced G3/G4 closure: isolated μ at βγ ≈ 3 and 30, the energy/cm closure above, plus the δ rate above 10 keV (Rutherford regime, within 10%).
4. One detector-level double-counting check: the E1 event-level chain run with and without explicit daughters of H-owned steps, on unrestricted H, to measure what the fix changes.

G5, G6 and spectrum-shape matching below 10 keV are not required.

## 7. Computational feasibility

**Current measurement** (mixed benchmark, 147 collisions): 3.80 s per collision. Of that, 97% is live Heed plus Python LUT and moment preparation with I/O, and K2A is 2.4%.

**Production (est.):**
- Live Heed is replaced by empirical libraries.
- Roughly 1.26 MeV of gas Edep per collision → about 4.4×10⁴ primary electrons per collision at W = 28.4 eV.
- Per-electron LUT2 draws plus K2A template accumulation, in compiled code, are of order 10–100 ms per collision.
- The suggested budget of 2.76 worker-s per event (10⁶ events in 24 h on 32 workers) leaves an order of magnitude of margin.

**So cost does not force physics simplifications**, provided nothing microscopic runs at production time. Precomputed libraries:
- restricted H_r cluster rates and marks versus βγ;
- LUT2 avalanche per cell;
- K2A kernel;
- optionally, K2A convolved with the provisional or measured electronics impulse per (wire, along-wire bin) — only the linear part.

**Safe statistical approximations, each needing a parity test:**
1. **Aggregate gain sampling.** For n same-cell electrons, draw the sum of Polya gains as a Gamma variate instead of n draws. Use it only for n ≥ n₀, and keep per-electron sampling below n₀ so the near-threshold tails stay exact. Gate: P1/P5/P50 of strip charge unchanged within statistics.
2. **Along-wire position binning** at ≤ 50 µm (≪ induction width). Gate: centroid shift ≤ 5 µm.
3. **Sparse active-strip and time-window evaluation.**

**What will dominate production runtime:** upstream file I/O and per-electron sampling. **What should not be there:** Garfield, Heed, Degrade, microscopic avalanches.

The architecture is not over-complicated once these are offline. The over-complication risk was in the *validation* programme, not the runtime design.

## 8. Roadmap and minimum experiments

Each step lists the decision it enables. Steps marked **E** are essential.

| # | Step | Enables | Needed for the goal? |
|---|---|---|---|
| **E0** | Upstream input contract with Sasha: example file, schema, fields from §2.2, statistics, hardware | Step-level against crossing-level E source; feasibility of event-time pile-up | **Yes.** It blocks the production design. Not an experiment. |
| **E1** | Event-level envelope propagation on the existing native mixed sample (a subset of the 147 collisions plus single-muon samples). Variants: baseline; e± lateral envelope; ±3% relative yield; P(0) ± 0.05; *with/without daughters of H-owned steps* (double-counting impact); crossing-level chord placement for e± (if E0 says crossings only). Chain: sources → LUT2 → K2A → **summed signed per-strip currents per event** → provisional CR-RC³ at 100/200 ns → threshold scan. Observables from §3.2, stratified. | Closes e± transport (S2) or flags a real effect. Sizes the ownership effect. Delivers the event-level summation code needed anyway. | **Yes.** It replaces further microscopic work. |
| **E2** | Ownership core: G1, G2, reduced closure (§6), restricted H_r library (filter and refit, fresh tags) | A mixed-particle source without double counting | **Yes.** |
| **E3** | Electronics: replace the provisional shaper with the measured or documented VMM3a impulse response, gain, noise and threshold; dead time and FIFO; channel map and multiplexing options | Threshold, efficiency, timing, occupancy and dead-time are only meaningful with it | **Yes.** Currently the largest uncalibrated piece. |
| **E4** | **Comparison with prototype test-beam data** (SRS prototypes 2023–2026 per the memo): charge spectra, cluster size, resolution versus angle, efficiency versus HV and threshold. Calibrate the Tier-B scales (gain, Polya θ, noise, threshold) here. | The *only* physical validation. Fixes the scales that dominate every budget. | **Yes.** The highest value not yet planned. Ask Sasha and the collaboration now; the prototype geometry differs (asymmetric gap), so use it through the geometry-revalidation contract. |
| **E5** | Detector performance in single-muon and Pb–Pb mixed events: per-plane efficiency, resolution core and tails versus angle, two-track curve, occupancy, dead-time losses. Stratified, with the E1 envelope as systematic. | Budget verdicts. Input to reconstruction and physics. | **Yes.** |
| E6 | Production implementation: compiled pipeline, aggregation (§7) with parity gates, scaling on 1/2/4/8 workers | Throughput | Yes, after E1–E3 fix the model. |
| D1 | G5 threshold invariance with explicit energy cuts | Completeness of the partition | Desirable, once, before a production freeze. |
| D2 | S0 versus central33 on new domains | Kernel validity for a changed geometry | Only if the geometry changes. |

**Mapping to your five milestones:**
1. Mixed-particle primary ionisation = E0 + E2 (+E1 ownership variant).
2. Event-level combined strip signals = E1 (the summation code) + E2.
3. Electronics and digitisation = E3, calibrated in E4.
4. Clustering, reconstruction and performance = E5.
5. Optimisation = E6.

None of these needs more microscopic e± transport.

## 9. Critical remarks on the process

1. **Event-level propagation should come before microscopic arbitration.** P0c was the right instinct and already indicated small effects. P1, P2 and the P0d stopping-power work cost about two days and changed no architectural decision. P2b was cheap and decisive, and could have come first. I share responsibility for that ordering.
2. **Heed was used as the reference for e±** in regimes where it is not credible. The handover now says so. Keep that rule.
3. **Absolute targets for calibratable scales** create work with no benefit. Specify relative and post-calibration quantities.
4. **The validation programme has no data in it yet.** Model-against-model agreement, however careful, cannot establish the absolute performance numbers that the detector design needs.
5. **The provenance and hash-gate discipline** is right for frozen artifacts and production. For throwaway sensitivity variants (E1), a lighter process — reproducible seeds and a recorded commit, without full sealing of every intermediate — would cut turnaround substantially without losing reproducibility.

---
*Estimates marked (est.) use the Bethe/Rutherford δ-ray rate N(T > T₀) = 0.1535·(Z/A)·ρ·x/(β²T₀) MeV with Z/A = 0.4664, ρ = 1.711 mg/cm³, x = 0.6 cm, plus figures quoted from the chronology. They are orders of magnitude, not gates.*
