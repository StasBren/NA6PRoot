# Independent review — hadron closeout, K2A refusals, downstream validation design, priorities — 2026-12-05

Reviewer: Claude, independent of the runs. Answers `CLAUDE_REVIEW_REQUEST_20261205.md`. The earlier review
`INDEPENDENT_REVIEW_20261205.md` is preserved unchanged.

**What was read:**
- `PROJECT_MANIFEST.md`, `CURRENT_HANDOVER.md`, `GEOMETRY_CHANGE_REVALIDATION_20261205.md`.
- `LARGE_MIXED_VALIDATION_20261203.md`, from the hadron coverage section to the end.
- Source code: `hadron_native_response_holdout.py`, `hadron_joint_closeout.py`, `hadron_joint_source.py` (geometry
  constants), `../primary-lut/K2AStripEvaluatorCentral33Bounded.hh`, `k2a_batch_central33_100ns.cc`,
  `../primary-lut/primary_lut.py`, `../primary-lut/fast10k_prepare.py`.

**Read-only inspection of the user's WSL outputs**, through the file connection:
- `$R/muon_ionization_calibration_hadron_native_v1/closeout_audit_v1/blocked_rows.csv`;
- the `response_audit_v1/moments/*.csv` files of the refused rows;
- the archived microscopic timing of `muon_0587`.

Nothing was rerun. Numbers marked *(computed here)* are arithmetic on printed results or on those files.

## 0. Verdict

Accepting HADRON_JOINT_V1 as an opt-in, coarse, supported-domain source is defensible. The reason given for it is
not.

- **The headline is the lucky end of the noise.** The +0.37% aggregate UV bias is mostly cancellation plus a
  favourable sampling fluctuation. The expectation-level bias is about **+3.2%** *(computed here)*, still inside ±5%.
- **Not all refusals are coverage problems.** Both K2A refusal types come from bookkeeping or policy:
  - a **0.02 mm gap** between the D table and the advertised |k| ≤ 8 domain, which is a real if small defect;
  - a **single-ion LUT2 entry** tripping the relative omission rule.
  Neither justifies a physics-motivated kernel extension.
- **The priority should change.** Hadron source accuracy at the few-percent level is not what limits
  geometry optimisation:
  - **e± make up about half of all gas crossings** in the native bank, and about 37% of them (about 17,000 crossings)
    have *no* response at all;
  - the rest use a straight-chord source that is not validated for electrons.
- **Next experiment:** the full-crossing LUT2 test is cheap (a few CPU-hours) and should run next, with the gates
  below. Strategic effort should move to e± and slow-proton coverage, gain and mobility anchoring, and an
  electronics model.

## 1. Findings ranked by scientific importance

| # | Finding | Type | Evidence | Action |
|---|---|---|---|---|
| 1 | About 49.6% of native gas crossings are e± (37,091 e⁻ + 9,083 e⁺ of 93,158). 16,815 e⁻ and 328 e⁺ crossings have no response. Together that is 17,143 of the 17,183 non-computed crossings (99.8%). | Coverage gap that dominates detector-level predictions | chronological doc, 93k benchmark section | Make e± source and response the main development line (§6). |
| 2 | Aggregate UV +0.366% = analytic +3.97% × sampling −2.73% × retention −1.24% × birth/e −0.11% × Q100/birth +0.60%. Expectation-level bias is **+3.19%**. | Misleading statistic, not a code bug | decomposition reproduces +0.366% exactly *(computed here)* | Report the expectation-level number; run the sampler-unbiasedness check (§2.2). |
| 3 | Central33 D table covers translated \|D′\| < 3.23 mm, but \|k\| = 8 needs up to 0.85 + 2.40 = 3.25 mm. Clouds on k = ±8 with residual > 0.83 mm are refused, so "\|k\| ≤ 8 supported" is not quite true. | Actual (small) domain defect | `K2AStripEvaluatorCentral33Bounded.hh` l.335–340; refused cloud on wire 8, translated \|D′\| = 3.235 mm *(computed here)* | Document as \|k\| ≤ 7 full, k = ±8 partial. Fix with one extra D node per side or by restricting k (§3). |
| 4 | Both `R_EFF_ABOVE_GRID` refusals are one LUT2 sample: a single ion (1.602×10⁻⁴ fC) at r_eff = 726.26 µm. It passes the absolute bound (≤ 0.001 fC) but fails the relative bound (2.4×10⁻⁶ and 1.4×10⁻⁶ > 10⁻⁶) because these crossings have little charge. | Policy artifact; charge-dependent "unknown" selection | moments of `crossing_00058235_r003_heed_a00`, `crossing_00084618_r006_heed_a00` | No radial extension. Decide on an absolute-only bound and census such LUT entries (§3). |
| 5 | Species, length and bg sub-results are dominated by Heed reference noise. With 30 draws per crossing, 1σ is about 11.5% for K⁻ (7 tracks), 15% for d (4) and 4.3% for short (51) *(computed here)*. The event bootstrap with 5–7 events undercovers. | Statistical uncertainty plus a misleading interval | closeout code: bootstrap suppressed only below 5 events | Raise the threshold to about 20 events; add Heed repeats (§2.3). |
| 6 | The variance deficit (UV −11.6%, retained e −18.8%) and P99 −5.9% are reported without uncertainty. | Uncertainty | `compare()` gives no interval for `variance_delta` | Event bootstrap of variance ratio and P95/P99 (§2.4). |
| 7 | Hard-coded geometry in the chain: evaluator `stereo_tan * 3. * c.wire` (wire pitch literal); `primary_lut.PITCH_WIRE_MM = 3.0` and LUT v range ±3.0; `fast10k_prepare` 0.1 and 1.7; wire radius `.015` in source scripts. | Geometry-change hazard (actual) | grep, §7 | Make these fingerprinted metadata with hard failures (§7). |
| 8 | The panel is stratified (80/51/32 ordinary/short/long), not population-weighted. The aggregate "all six targets met" depends on that mix, because short (+9.9% analytic) and ordinary (−0.25%) partly cancel. | Misleading aggregate | closeout strata | Reweight to the native eligible population; zero cost (§2.5). |

No finding requires a correction of already-reported numbers in the logs. Findings 2, 5, 6 and 8 change how
they should be stated.

## 2. Q1 — is the hadron validation sufficient?

### 2.1 What the closeout establishes

On 163 unit-charge native tracks (bg 0.5–250), the pooled-mark source reproduces direct Heed's crossing-averaged
cluster count, retained electrons, birth charge and UV Q100. This holds within a few percent, with a conditional
95% interval of about ±3.4% on UV. The muon-mark baseline is clearly worse: +6.5%, with an interval excluding zero.
That is a real result and supports the opt-in.

### 2.2 Cancellation: three separate effects, only one of which is the model

The response chain factorises. Q_UV = N_gen × retention × (birth per retained e) × (Q100 / birth). For HADRON_JOINT
against Heed the factors are as follows *(computed here from printed values; product reproduces +0.366%)*.

| Factor | Ratio to Heed | Origin |
|---|---:|---|
| Analytic generated e (rate × mean mark) | 1.0397 | model |
| Sampled / own expectation | 0.9727 | Monte Carlo fluctuation, or a sampler defect |
| Retention (gas and wire cuts) | 0.9876 | spatial template places 1.24% of electrons outside gas; Heed keeps 99.999% |
| Birth per retained e | 0.9989 | LUT2, common to both |
| Q100 / birth | 1.0060 | spatial or timing difference (template v-spread too narrow, see muon audit −42% v RMS) |

The second factor is the issue. The muon-mark arm shows +3.07% in the opposite direction. For about 4,890 draws
with RMS/mean about 1.18, the expected 1σ is about 1.7%. Both are therefore plausibly noise, but this was never
tested. Sampling noise of the model arm is avoidable, because the model is cheap.

**Predeclared sampler-unbiasedness check (minutes, no Heed, no K2A):**
- Draw 1,000 source realisations per holdout crossing for both statistical arms.
- Gate: aggregate generated-e sample/expectation within ±0.3%.
- Gate: every species and length stratum within 3 standard errors.
- Gate: the PMF tail beyond the largest training mark is never produced.

A failure would be an actual sampler bug, for example tail truncation or a resample rule. Until this passes,
quote the **expectation-level** UV bias, +3.2%, not +0.37%.

Retention and Q100/birth are physical template errors that partly compensate the rate × mark excess. They will
not compensate in the same way after a gas-gap or angle change. That makes them geometry-dependent biases, not
noise.

### 2.3 Strata: mostly reference noise, and the bootstrap undercovers

**Rough noise scale.** The Heed sample mean in each group is itself noisy. With per-crossing RMS/mean ≈ 1.18 and
30 draws per arm, 1σ of the Heed-vs-model difference is about 1.18·√(2/(30 n)). That gives:
- about 11.5% for K⁻ (n = 7);
- about 15% for d (n = 4);
- about 4.3% for short chords (n = 51).

This ignores real heterogeneity.

**K⁻ (−14.6%).** This is about 1.3σ of pure sampling noise. Among roughly 15 reported UV intervals, one
excluding zero is expected by chance.

**Physics.** Heed treats K⁺ and K⁻ at equal bg identically, apart from negligible charge-sign effects. A
species-specific defect for unit charge is therefore implausible. Any real K⁻ effect must come from that group's
bg, length or position composition.

**The right strata.** For unit-charge hadrons, stratify on bg, chord length, entry angle and phase, not species.
Species-level results test composition, not physics.

**Bootstrap.** A percentile event bootstrap with 5–7 clusters is known to undercover badly. Report intervals only
for at least about 20 events; otherwise give the raw per-crossing values.

**Short chords (+9.9% analytic e) are the one physically plausible signal.**
- Heed's finite-volume conduction count loses escaping δ electrons, and more so for short chords near boundaries.
- The model applies a uniform rate per mm with marks trained on full-gap tracks.
- At about 2σ this deserves a targeted test, not dismissal.

**Cheapest resolution.** Heed is about 6 ms per job (4,890 jobs in 30.5 s), so 300 Heed repeats per crossing
(48,900 jobs) take about 5 minutes of Heed time. The LUT2 and K2A stages are not needed for the source-level
question. Add 300 model draws to match. This cuts every stratum's noise by about √10 and removes the need to argue
about K⁻ or d.

### 2.4 Variance and tails

The variance metric is an equal-crossing mean of single-draw within-crossing variances, so it is dominated by the
highest-variance (long, low-bg) crossings. The direction is consistent with physics:
- retained-electron variance −18.8%;
- UV −11.6%;
- P99 543.7 vs 577.9 fC (−5.9%).

The template cuts drop far-travelling δ-electron daughters, which removes exactly the large-cluster tail.

Tails matter for occupancy and cluster size, not for mean charge. Required before any tail claim:
- event bootstrap intervals for the variance ratio and for P95/P99 ratios;
- the same intervals per length class.

### 2.5 Population weighting

The panel caps species and stratifies length, so its aggregate is not the native population's. From the 9,825
eligible crossings, compute inverse-selection weights per (species, bg bin, length class) and report the weighted
bias. This is read-only. If the weighted UV bias leaves ±5%, the opt-in recommendation must say so.

### 2.6 What is genuinely not validated

- Low-bg protons: 1,004 crossings, 9.0% of hadron crossings. At dE/dx ∝ 1/β², they likely carry a much larger
  share of hadron charge. The Geant4 Edep sum by bg class on the native bank gives that share at zero cost.
- Antiprotons and α in native form.
- Spatial and timing distributions beyond retention.
- Event-level fluctuations under the threshold of a real electronics chain.

**Conclusion for Q1:** the provisional opt-in is acceptable for coarse aggregate supported-domain response only
after three things:
1. the sampler-unbiasedness check;
2. population reweighting;
3. quoting the expectation-level bias.

Do not retune on this holdout.

## 3. Q2 — the three refused π⁺ crossings

From `blocked_rows.csv` and the refused rows' moments files:

| Crossing | Rows refused | Cause found |
|---|---|---|
| `crossing_00022653` (bg 0.645, L 24.0 mm, Δu 23.3 mm, starts at v = +0.40 mm inside the gas) | 18 of 180, in all three arms | **Table-edge gap.** Clouds reach k = 8. For HEED rep 28, one cloud on wire 8 (0.675 fC of 1,635 fC) has translated D′ = D − P·m − 0.3·8 at \|D′\| = 3.235 mm. The evaluator accepts \|D′\| < 3.23 mm (139 D nodes, ±11.73 mm, minus 5 strips × 1.7 mm). \|k\| = 8 needs up to 0.85 + 2.40 = 3.25 mm. Stochastic: only draws that put charge on k = 8 with residual > 0.83 mm are refused. `T_AFTER_WINDOW` is informational (`kInformational`), not blocking; latest cloud 67 ns. |
| `crossing_00084618` (bg 8.07, L 6.73 mm, ordinary) | 1 (HEED rep 6, LUT draw a00 only) | **Single-ion LUT2 sample:** one cloud with N = 1.602×10⁻⁴ fC (one ion), r_eff 726.26 µm, clearance 711.26 µm, `rows` 1. Charge 112 fC, so relative 1.4×10⁻⁶ > 10⁻⁶. |
| `crossing_00058235` (bg 8.99, L 1.67 mm, starts at v = +1.35 mm in the gas) | 1 (HEED rep 3, a00 only) | **The same LUT2 sample**: identical r_eff 726.2627747263 µm. Charge 66 fC, relative 2.4×10⁻⁶. LUT draw a01 of the same source is accepted. |

**Interpretation**

- None of the three is a physics coverage failure of the radial grid or the time window.
- **The k = ±8 gap is a real, if tiny, domain defect** in the extension. The advertised |k| ≤ 8 domain is
  complete for |k| ≤ 7 and partial for k = ±8. The muon regression `crossing_00036742` (Δu 29 mm, k up to about 10) is
  a separate, genuinely out-of-domain case.
- **The single-ion entry is physical but negligible:** one ionisation, probably Penning, about 0.7 mm from the
  wire, with no avalanche. The absolute bound (|ΔQ| ≤ q, since 0 ≤ φ ≤ 1) is already rigorous for it. The relative
  10⁻⁶ criterion makes it refuse only low-charge crossings and silently omit it in high-charge ones. That is a small
  charge-dependent selection into UNKNOWN.

**Cheap diagnostics before any extension:**
1. Census over LUT2 (read-only, seconds): the number of pool records with r_eff > 523 µm, their ion counts and
   cells, and the fraction of zero-survival records with 1–10 ions. This also fixes the survival definition in
   §4: report P(Q = 0) and P(Q < 0.01 fC) separately.
2. Census of k and translated |D′| over all prepared jobs of the 93k sample, from existing moments. This counts
   how many refusals the 0.02 mm gap causes and how much charge sits at |k| ≥ 8.
3. Decision after the census.
   - If k = ±8 matters, add one D node per side (±11.90 mm). The weighting solution's numerical domain must
     cover it, so the table needs a regenerated or extended node row.
   - Alternatively, restrict to |k| ≤ 7 explicitly.
   - Do not re-centre strip windows on the translated coordinate without proving it physically equivalent: it
     changes which 11 strips are evaluated.
4. Decision on the policy. The absolute-only omission bound (0.001 fC) is rigorous. Changing the frozen
   policy needs an explicit decision and a new tag; until then, record these as policy refusals, not
   coverage refusals.

## 4. Q3 — minimal convincing full-crossing microscopic avalanche vs LUT2 test

**Purpose.** Test LUT2 as a conditional generator of avalanche outcomes, given a thermalised electron start, on
realistic complete crossings. LUT2 is species-independent once the start is given, so the design needs
start-position and crossing diversity, not species diversity.

**Settled before any run**
- **Generator configuration.** Use exactly the LUT2 training configuration: historical geometry arithmetic,
  pitch 0.1 × 3.0 cm, Penning 0.57, 0.1 eV starts, uncapped `AvalancheMicroscopic`, the same gas table.
  - A predeclared side arm of 1,000 electrons uses the new arithmetic. It tests distribution equality of the two
    arithmetic variants (survival χ², charge Anderson–Darling). This closes the arithmetic question at
    distribution level.
- **Pilot discrepancy first (zero cost).** Run the seed and dispersion audit of the 192 pilot avalanches proposed
  in the earlier review:
  - seed-stream overlap;
  - build, binary and gas-table identity between pilot and continuation;
  - start order;
  - per-start overdispersion.
  If the pilot used a different build or table (the 200→400 eV gas-table rebuild is "not isolated"), that explains
  it, and the pilot is excluded from all pooling.
- **Sample.** 120 fresh native crossings, none used in any training, calibration or holdout panel.
  - Stratification: 40 muons and 80 unit-charge hadrons; bg bins as in the holdout; chord length
    (ordinary/short/long); entry phase across the cell (4 bins); 10 deliberately inclined multi-wire crossings with
    |k| up to 7.
  - One direct-Heed realisation per crossing, taking all retained conduction electrons as starts. That is about
    7,000 electrons.
  - The unit of independence is the electron avalanche given its start. Crossings are clusters for intervals.
- **Microscopic arm.** One independent avalanche per electron, with seeds from a documented hash of (crossing,
  electron, stream tag), disjoint from all previous streams.
  - Cost from measured timings: 1.48 s mean per avalanche gives about 2.9 CPU-hours, or about 25 minutes on 8 cores.
    The muon_0587 archive ran 39 electrons in 74 s.
  - Use the same 256-ion reservoir convention, so the same sample feeds §5.
- **LUT2 arm.** The exact per-start predictive distribution from the frozen pool records (the
  `matched_start_survival_audit.py` machinery), not resampling. Add 200 LUT draws per crossing for crossing-level
  distributions.

**Power.** These follow from the sample sizes.
- Electron level, 7,000 electrons: detects a survival difference of 2 percentage points at p = 0.161 (needs
  about 2,650) and a mean charge difference of about 3.5% (needs about 7,800 for 3%), each at 80% power, two-sided 5%.
- Crossing level: 120 standardised residuals.

**Observables, all predeclared**
1. **Survival.**
   - P(Q = 0) and P(Q < 0.01 fC) per electron against exact LUT probabilities.
   - Calibration: sum of predicted minus observed, and binned reliability in 5 start-position bins.
2. **Gain.** Mean and conditional-positive mean charge per electron, plus a PIT histogram of each microscopic
   charge under its start's LUT distribution. It should be uniform.
3. **Collecting wire.** Off-nominal-wire fraction, and the wire distribution for inclined crossings.
4. **Cloud moments.** r_eff, C1, S1, C2, S2 and A, with the differences of their means; birth delay and time RMS.
5. **Crossing level.**
   - Birth charge and UV Q100, both arms through the same central33 K2A.
   - Statistic: z_c = (micro − E_LUT) / SD_LUT per crossing; require mean(z) ≈ 0 and var(z) ≈ 1.
   - Aggregate ratio Σmicro / ΣE_LUT with a crossing bootstrap.

**Acceptance gates**, fixed now: 95% crossing-bootstrap intervals must lie within the following.
- Survival: |Δp| ≤ 3 percentage points overall and in each start-position bin with ≥ 500 electrons.
- Mean charge per electron: within ±5% overall. Conditional-positive charge: within ±5%.
- PIT: Kolmogorov–Smirnov p > 0.01.
- Crossing-level birth charge and UV Q100 ratio: within ±5%.
- mean(z): within ±0.2. var(z): within 0.8–1.25.
- Off-wire fraction: within ±1 percentage point. Mean r_eff: within ±2%. Mean A: within ±0.05.

**Decisions on failure**
- Fail on survival or gain: localise by start-position bin before any LUT change. A LUT change needs a fresh
  confirmation sample.
- Pass: LUT2 is validated as a conditional generator in this domain. That is still not experimental gain validation.

## 5. Q4 — direct ion transport (S0) vs K2A

**Reuse.**
- The 977 archived muons each carry a 256-ion birth reservoir per primary. The S0 machinery from
  `HADRON_STRESS` and `v2b_s0_*` already ran on 46 muons with the older 7-wire kernel: median L2 0.56%, max 0.84%,
  Q100 within 0.27%.
- The §4 microscopic sample adds reservoirs for hadron and inclined crossings.
- No new avalanche simulation is needed.

**What is missing.**
- Central33 itself (translation, |k| up to 7–8, extended D) against S0.
- Strip-level, rather than plane-level, signed charge on neighbours.
- Timing.
- 7 µs windows.
- The prompt-electron approximation.
- Spatial reconstruction quantities.

**Design.**
- Sample: 24 crossings, 12 archived muons and 12 from §4.
  - The muons include the 5 highest-charge, 3 with clouds at |k| ≥ 6 and 2 near shift ties.
  - The §4 crossings include 6 inclined multi-wire, 3 short and 3 low-bg crossings.
- Three evaluations per crossing, on the same ions:
  - (a) S0, direct RKF transport of the reservoir ions with the weighting potential (reference);
  - (b) K2A on moments computed from the same reservoir ions, which isolates compression and interpolation error;
  - (c) K2A on exact all-ion moments, where available. The difference (b) − (c) is reservoir sampling error.
- Separately, (a) at nominal mobility against (a) at mobility ×0.8 and ×1.2. This is not an accuracy test: it maps
  the physics sensitivity, which K2A vs S0 can never validate.
- Per physical strip (U and V, ±5 strips): signed Q100, Q500 and Q7000; current peak time; t10 and t50 of cumulative
  charge.
- Per plane: leading strip, charge-weighted centroid, RMS width, number of strips above 5% of the plane maximum,
  and the U/V-intersection position compared with the true crossing.

**Gates.**
- Plane Q100 and Q500 within 0.5%.
- Strips carrying ≥ 5% of the plane charge: |ΔQ100| ≤ 1% of that strip's charge or ≤ 0.02 fC.
- Waveform L2 ≤ 1%. Leading strip identical in 24/24.
- Centroid |Δ| ≤ 20 µm, about 1.2% of the strip pitch and well below the expected resolution.
- t50 within ±2 ns.
- Reservoir effect (b vs c): ≤ 0.3% on plane Q100.

**Expected outcome.** The earlier results make a pass likely. Treat this as a regression of central33, not a
research programme.

## 6. Q5 — research priorities

For geometry optimisation (station positions, chamber size), the decisive outputs are occupancy, hit multiplicity,
cluster size, efficiency and ghost rate on physical channels. Their uncertainty is dominated by the following,
in order:

1. **Coverage, not accuracy.**
   - e± are about half of all crossings and slow protons are about 9% of hadron crossings.
   - Both have no validated response: 17,183 crossings are UNKNOWN, and the computed e± use a muon-like
     straight-chord source.
   - A few-percent hadron mean bias is invisible next to that.
   - First step, read-only: tabulate unknown crossings and Geant4 Edep sums by species, momentum and station. That
     gives the share of hits and charge per category.
2. **Absolute gain and ion mobility.**
   - They set every fC value, threshold crossing and the time axis, so they control efficiency near threshold and
     pile-up in the integration window.
   - Mobility: a literature value for CO₂⁺ or cluster ions in Ar/CO₂ 70:30 is a day's work. Its effect is a time
     rescaling, already parameterised.
   - Gain: anchor to a published 70:30 gain curve at the same geometry, or to a lab measurement.
3. **Electronics model.**
   - VMM3a parameterised: gain, peaking time, threshold, noise, dead time.
   - Without it, occupancy and efficiency cannot be computed at all.
   - Geometry conclusions should be shown to be robust across a range of electronics settings.
4. **Downstream algorithm validation (§4, §5).**
   - Cheap (hours) and important for credibility, but expected to move results by a few percent.
   - Run §4 now in parallel, since it needs no new code paths beyond orchestration. Run §5 as regression.
5. **Further hadron mean-response tuning:** stop. Only the §2 checks remain.

**Parallelisable without duplication:**
- The §4 microscopic run and the gain and mobility literature anchoring.
- The read-only census in item 1 and the LUT2 and k census of §3.
- The electronics parameterisation, which is independent of all of the above.

## 7. Q6 — geometry-change dependency contract

The contract's structure is sound. Unsafe assumptions and gaps:

1. **Rigid station relocation is not "same local B" by default.**
   - Stations near the spectrometer magnet sit in a fringe field. Require the field map sampled at every chamber
     plane as a fingerprint.
   - Add a predeclared threshold below which the local drift Lorentz angle is negligible. Derive it from one
     Garfield run per B value.
2. **K2A and source are geometry-dependent in practice through angles.**
   - New positions change the angle and |k| distributions. K2A coverage at |k| ≥ 7 and the long-chord regression
     become live.
   - Change "K2A: R" to "R plus domain census" for relocation.
3. **Hard-coded constants (finding 7)** would silently survive a pitch, gap or strip change:
   - `3.` wire pitch in the central33 evaluator translation;
   - `PITCH_WIRE_MM = 3.0` and the ±3.0 mm LUT v range;
   - `0.1` and `1.7` in `fast10k_prepare`;
   - `.015` wire radius in the source cuts.
   Each must read fingerprinted metadata and fail hard on mismatch.
4. **Fingerprints must include code paths, not only parameters.** The historical-arithmetic finding shows that
   identical physical parameters with different float arithmetic give different per-seed outputs. Define two
   levels:
   - (a) a bitwise fingerprint: parameters, code and binary hashes, gas-table hash, arithmetic variant;
   - (b) a physics-equivalence class, established only by a passed distribution-level regression.
5. **Rate-dependent effects become geometry-dependent.**
   - Moving stations changes particle rates, so pile-up within the ion tail and space-charge gain loss change.
   - Space charge is excluded by choice. The contract should flag any layout whose occupancy exceeds a
     predeclared threshold as outside the model's validity.
6. **Minimal regression gates per derived artifact.** Run them only when a fingerprint changes.
   - Source: 3 bg × 2 angles × 500 Heed tracks; cluster rate and mark first and second moments within 2σ of the
     reference.
   - LUT2: 2,000 fixed starts × 1 avalanche; the §4 survival and gain gates.
   - K2A: 5 canonical clouds plus the 24-crossing S0 set; the §5 gates.
   - Frame: round-trip strip labels and native-to-local transform parity at 10⁻⁹ mm.
   - End to end: 200 native crossings; response distribution versus the previous version, allowing only changes
     explained by the changed dependency.
7. **Unnecessary recomputation to avoid.** Keep ion-path archives and weighting solutions as separate artifacts,
   so HV-only or strip-only changes recombine without new transport. The contract says this; the current
   artifacts do not yet store them separately.

## 8. Not done in this review

- No new runs.
- No recomputation of bootstrap intervals or variance intervals; only the arithmetic shown.
- No LUT2 census (the npz could not be read through the text connection).
- No inspection of the e± source code paths beyond the benchmark census.
- The pilot seed and dispersion audit remains to be run.
