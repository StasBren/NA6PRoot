# Independent review — electron primary-ionisation model (Claude, 2026-12-07)

Scope: the deposition-driven electron source candidate (standard Geant4 EM transport, N from Edep with W = 28.4 eV, binomial count law with F ≈ 0.2, positions from Edep-weighted step midpoints, frozen LUT2 + central33), its comparison with Heed `TransportDeltaElectron`, and the choice of the next model. Read-only review: no model, LUT, kernel, dataset or PI/S0 work changed.

Sources read for this review (actual code, not summaries):

- Repository: `pai-transport-benchmark/g4_pai_box.cc`, `electron-domain-probe/heed_delta_electron_probe.cc`, `sim/src/NA6PMWPCChamber.cxx`, `data/simcuts.dat`.
- Chronology entries from the native e± census (2026-12-05) through the exact wire diagnostic (2026-12-07).
- Installed sources on the user's WSL, read in place:
  - `garfieldpp/Heed/heed++/code/HeedDeltaElectron.{h,cpp}` and `HeedDeltaElectronCS.{h,cpp}`
  - `garfieldpp/Source/TrackHeed.cc`
  - `garfieldpp/Include/Garfield/TrackDegrade.hh` and `Source/TrackDegrade.cc`
  - `geant4-11.4.2/source/physics_lists/constructors/electromagnetic/src/G4EmStandardPhysics.cc`, `G4EmStandardPhysics_option4.cc`, `G4EmStandardPhysicsSS.cc` and `G4EmLivermorePhysics.cc`

Statements marked *(to verify)* are inferences I could not check against code or data.

---

## 1. Verdict

1. **The conversion step is sound; the transport is the open problem.**
   - Turning electronic energy deposited in the gas into ionisation electrons with W and a sub-Poisson count law is standard physics, and the data agree with it: every node where the electron is contained matches Heed in mean birth charge to better than 2%.
   - Every significant discrepancy is at a node where geometry decides the outcome: escape through a nearby boundary, or lateral reach into the next wire cell.
   - These are questions about *where and whether* energy is deposited. Neither W, Fano nor a smearing kernel can answer them.
2. **Heed `TransportDeltaElectron` is not a suitable referee for the discrepant regimes.** From the installed source:
   - It is a continuous-slowing-down transport with no energy-loss straggling and no secondary (knock-on) electrons.
   - It uses a Bethe-type stopping power with a crude mean excitation energy.
   - Its multiple scattering is grouped with approximations, and conduction electrons are placed on straight chords (§3).
   - Its disagreement with Geant4 is therefore model-versus-model. In one regime (60–100 keV, thin-layer escape) the physics argues that Heed is the less credible side (§3.3).
3. **The comparison has only two models, so it cannot decide which is wrong.** A third, independent transport is needed. Two are cheap and already installed:
   - Geant4 with single scattering, or with Goudsmit–Saunderson multiple scattering using error-free boundary stepping, run on the existing box (§5).
   - Garfield++ `TrackDegrade`, a collision-by-collision Degrade degradation (§6).
   - Neither is experimental validation. Together they separate a condensed-history artefact from a stopping-power or elastic-cross-section difference.
4. **I do not recommend transverse broadening as a correction** (§7). No sub-resolution process is large enough to justify 50–200 µm in Ar/CO₂ at 1 atm. A u-only kernel is anisotropic without a physical reason, and the width needed changes from node to node.
5. **Architecture: keep a single owner (Geant4) for every slow charged particle, and fix its gas-region EM physics if the arbitration says so.** An offline degradation library is justified only if accurate Geant4 settings prove too slow, and it brings ownership problems at the copper cathode (§8–9).
6. **Three zero-cost audits should come before any new physics** (§10, P0):
   - **Weighting:** how much native e± energy deposit falls in the discrepant configurations.
   - **Double counting:** whether native δ-rays born in the gas from Heed-modelled muons and hadrons are being simulated twice.
   - **Relevance:** whether the multiwire deficit matters for strip observables at all.

## 2. Numerical versus physical validation — classification of the six findings

| Finding | What it actually establishes | Kind |
|---|---|---|
| 1. STANDARD ≈ PAI ≈ PAIphoton vs Heed | PAI changes ionisation energy-loss fluctuations only. The `G4EmConfigurator` replaces `eIoni` above 110 eV; elastic transport is untouched. Equivalence is expected when the discrepancy is transport and the electrons stop. | Numerical (model sensitivity) |
| 2. Contained low-energy nodes agree | Edep = E_in by energy balance. Both codes use W ≈ 28.4 eV (Heed takes 28.38 eV and F = 0.215 from `MediumMagboltz`). Agreement shows the inputs are consistent and the µm-scale extents match. It says nothing about the true W/F of Ar/CO₂ 70:30. | Numerical consistency |
| 3. Near-cathode outward excess 20–34% (3–8 keV) | Two transports disagree on escape from 0.1–0.3 mm. Neither has a cathode material: the box world kills tracks, and Heed stops at the sensor area. The real chamber has 17 µm Cu on one gas face and FR4 on the other (`NA6PMWPCChamber.cxx`), so backscatter re-entry is missing from *both*. | Model-vs-model; physically incomplete for both |
| 4. 60–100 keV: equal means, very different variance and zero probability | A difference in thin-layer energy-loss statistics. Heed's delta transport has no straggling (§3.3). | Model defect in the reference |
| 5. Multiwire deficit at 8–10 keV, already present at source level | A difference in lateral reach of the primary path; consistent with a ~6–10% stopping-power/range difference *(to verify, §3.2)*. | Model-vs-model |
| 6. 50–200 µm u-spread recovers multiwire, mean preserved | A one-parameter knob can match one marginal. No physical identification. | Neither (sensitivity) |

Nothing in the electron programme so far is a physical validation. That needs either data (§11) or a reference whose physics is better established than both codes in this regime. Even Degrade and Geant4 single scattering are only better-founded models.

## 3. Heed `TransportDeltaElectron` as a reference (Question 3)

Facts from `HeedDeltaElectron.cpp` and `HeedDeltaElectronCS.cpp` (Smirnov, 2003), as installed.

### 3.1 Energy loss: continuous, without straggling or secondaries

- `physics_mrange` limits each step so that at most 10% of the energy is lost (minimum 50 eV). `physics_after_new_speed` then subtracts a deterministic `prange × dE/dx`.
- No knock-on electron is ever created: the `secondaries` vector is unused.
- The only randomness in yield is `PairProd::get_eloss` (the energy needed for the next pair, with W/F and an energy-dependent W under `USE_ADJUSTED_W`).
- A stopping delta ends with one extra conduction electron at its end point and no ion. This is the reason, read in the code, for the measured "electrons − ions = 1" at contained nodes.

### 3.2 Stopping power

- `eLoss` is a Bethe-type `e_cont_enloss` with **I_eff = 15.8 eV × Z̄**.
- With Z̄ ≈ 12.0 for Ar/CO₂ 70:30 (atoms Ar 0.7, C 0.3, O 0.6), I_eff ≈ 190 eV.
- Bragg additivity with Geant4/NIST element values (Ar 188, C 81, O 95 eV, weighted by Z/A) gives ≈ 147 eV *(my arithmetic; to verify by printing `G4Material::GetIonisation()->GetMeanExcitationEnergy()` and Heed's Z̄)*.
- In the non-relativistic Bethe logarithm ln(1.166 E/I) this makes Heed's dE/dx about 8% lower at 3 keV and 6% lower at 10 keV. Heed's deltas would therefore travel roughly 6–10% further.
- This alone predicts the direction of finding 5: more Heed electrons reach the next wire cell, which is 0.75 mm away for the u = 0.75 mm injection.
- Below the stopping-power maximum, `eLoss` is replaced by a linear extrapolation of eLoss·β. That is crude, but it only matters over the last tens of µm.

### 3.3 Fluctuations

- Because loss is continuous, Heed lays conduction electrons every ~W along the path. An outward 100 keV electron crossing 0.1 mm of gas therefore almost always yields its ~2–3 electrons.
- Physically, a 100 keV electron (βγ ≈ 0.66) makes about 40–50 primary ionising collisions per cm in Ar/CO₂ *(order of magnitude; Heed `NewTrack` can give the exact value)*. So 0.1 mm sees about 0.5 collisions, and P(0) ≈ e^−0.5 ≈ 0.6.
- The Geant4 candidate's zero-birth probability at 100 keV near exit is 0.58; Heed gives 0.15.
- **Here the reference is the defective side.** The same mechanism (no straggling, no δ) explains Heed's much lighter upper tails at 60–100 keV (top-5% share 8–9% against Geant4's 34–47%).
- *Test:* `TrackHeed::NewTrack` (cluster model) for a 100 keV electron (p = 0.335 MeV/c, inside the clean 0.3–100 MeV/c guard domain) on the same 0.1 mm chord. It directly gives P(no cluster).

### 3.4 Elastic scattering

- Tabulated atomic cross sections (`cbdel.dat`, `sruth = 2`).
- Small angles (< 20°) are grouped into an exponential-in-(1 − cos θ) multiple-scattering approximation. Large angles are sampled singly.
- This is a reasonable mixed scheme. However, the deflection is applied at the step end and conduction electrons are put on the straight pre-step chord ("this approximation ignores curvature").

### 3.5 Geometry

- Transport stops when the delta leaves the `HeedChamber` box, which is the sensor area.
- Conduction electrons are created only where `m_fm->inside()` holds.
- There is no wall material, so no backscatter.

### 3.6 Conclusion on Heed

Heed's delta transport was built to give realistic cluster sizes and extents for deltas from fast tracks, not escape probabilities from a 0.1 mm skin or thin-layer statistics. It is adequate as a cross-check for contained deltas above ~1 keV. It should not decide boundary, lateral-reach or thin-layer questions.

## 4. Geant4 transport near boundaries (Question 2)

Settings actually used in the box (`g4_pai_box.cc`):

- `G4EmStandardPhysics` (option 0) with `G4StepLimiterPhysics`.
- In the installed 11.4.2 source, e⁻ multiple scattering below 100 MeV is `G4UrbanMscModel` with the default step limitation; option 0 changes no msc parameters.
- e⁻ ionisation is Møller–Bhabha, with Urban fluctuations.
- Fluorescence off.
- The option-0 constructor does not set `MaxNIELEnergy`. Options 4 and Livermore set it to 1 MeV, so option 0 presumably has no nuclear stopping.
- Benchmark cuts: 0.05 mm maximum step, 0.01 mm range cut (100 eV), lowest electron energy 100 eV.
- The gas box is the world, so tracks are killed at the boundary.

Assessment of each candidate cause:

| Candidate cause | Assessment |
|---|---|
| Condensed-history / boundary-crossing artefact (Urban msc with safety-based stepping) | **Most likely Geant4-side contributor** for 3–8 keV outward nodes. Ranges are ~0.25 mm at 3 keV, ~0.55 mm at 5 keV and ~1.1 mm at 8 keV (from the empirical formula in `HeedDeltaElectronCS.cpp`), against 0.1–0.3 mm to the boundary. Escape is then decided within a few transport mean free paths, where Urban's sampled lateral displacement and boundary handling are least exact. The large sensitivity of the 10 keV near-exit ratio to step limit and cut (1.016 → 1.833 → 0.955, wide CIs) is the classic signature. Geant4 itself recommends Goudsmit–Saunderson with error-free stepping (option 4: `fUseSafetyPlus`, skin 3, range factor 0.08) or single scattering for backscatter/transmission-sensitive problems. |
| Low-energy elastic cross sections | Urban uses a parametrised model; option 4/Livermore use GS with Mott correction; the SS constructor uses `G4eDPWACoulombScatteringModel` (DPWA tables). Differences at 1–10 keV in Ar are plausible at the 10% level in angular spread *(to verify)*. |
| Stopping power (I value, no shell corrections in Møller–Bhabha) | Standard e⁻ ionisation is nominally intended above ~1 keV. Penelope (option 4 below 100 keV) and Livermore are designed down to ~100 eV. A different range explains lateral reach and escape together, so it must be separated from msc (§5 factorial). |
| Production threshold | Changing it moves δ-ray branching. Effects on mean escape were inside the wide CIs. It is not a first-order cause *(not isolated)*. |
| Terminal deposition (lowest-energy kill) | Ranges below 1 keV are ≲ 50 µm. The terminal-step deposits of 0.5–3 keV include continuous loss over a step of ≤ 0.05 mm. This cannot create mm-scale differences. |
| Fluorescence / Auger | Ar K-shell ionisation by keV electrons is a small fraction of the loss, so it is minor for the box. It *does* matter for low-energy photons converting in the gas (2.96 keV Ar K fluorescence, ~12% yield, which can escape the 6 mm gap). Option 0 has fluorescence off, so photon-conversion deposits in the native bank are biased high by up to ~3 keV per K-shell event *(size to verify)*. Enabling it in the gas region costs almost nothing. |

## 5. Which Geant4 configuration (Question 4) — actual applicable physics

From the installed constructors (11.4.2):

| Constructor | e⁻ msc (< 100 MeV) | e⁻ ionisation | Other relevant settings |
|---|---|---|---|
| `G4EmStandardPhysics` (opt0, current) | Urban | Møller–Bhabha | fluo off, no NIEL setting |
| `G4EmStandardPhysics_option4` | GS + Mott, `fUseSafetyPlus`, skin 3, RangeFactor 0.08 | **Penelope below 100 keV**, Møller–Bhabha above | min energy and lowest e⁻ 100 eV, fluo on, ICRU90, NIEL 1 MeV |
| `G4EmLivermorePhysics` | GS + Mott, same error-free stepping | Livermore below its limit *(not read in detail)* | same parameters as opt4 |
| `G4EmStandardPhysicsSS` | **none: single elastic scattering, DPWA (Mott) model** | Møller–Bhabha | lowest e⁻ 10 eV, Auger and PIXE on |

Recommendation:

- **Do not adopt any of these by fiat.** Run them as a 2 × 2 factorial on the existing box so that msc and stopping power are separated.
  - Elastic transport: {Urban, SS-DPWA}. Optionally a third level, GS with error-free stepping.
  - Ionisation: {Møller–Bhabha, Penelope}.
  - Keep cut, lowest energy, fluorescence and world identical across arms. Change one thing at a time.
- Geant4-DNA has no Ar/CO₂ models, so it is not an option here.
- For production, the winning settings can be confined to the gas region: regional EM physics through `G4EmParameters`, or explicit `G4EmConfigurator` as in the PAI v2 benchmark. The automatic regional activator already failed to register PAI here, so verify the effective model tables exactly as in the PAI v2 gate.

## 6. An independent microscopic reference already installed: `TrackDegrade`

`Garfield/TrackDegrade.hh` and `TrackDegrade.cc` wrap Biagi's Degrade:

- **Analog transport.** The protected `TransportDeltaElectron` does true collision-by-collision transport (null-collision method) of an electron and *all* its secondaries.
- **Physics content.** It uses the Degrade/Magboltz cross sections, with:
  - an ionisation energy split;
  - the Auger/fluorescence shell cascade (`EnableFullCascade`);
  - Penning transfer taken from the medium;
  - attachment.
- **Output.** Electrons are followed until they fall below `SetThresholdEnergy` (default 2 eV). The returned positions therefore include the sub-excitation travel that neither Heed nor Geant4 has.
- **Geometry.** `IsInside` stops an electron when it leaves the sensor area, the same finite-box escape as the Heed probe.

Caveats:

- `TransportDeltaElectron` is protected. A small derived class must expose it.
- `NewTrack` keeps the primary energy constant (`// TODO: ep = e1`), so it is for fast primaries only.
- `Initialise` builds the tables from the track's kinetic energy. Set it to ≥ the largest injection energy and check the energy grid covers the injections.
- No electric field (`// TODO`), which is acceptable here.
- Degrade's elastic angular distributions at keV are parametrised (`index` 1/2 anisotropy). It is independent of both codes, not exact.
- Penning in the source changes the effective W. Run it once with Penning off, to compare like with like, and once with the 0.57 avalanche setting.
- Its own W and F for Ar/CO₂ 70:30 are a useful physics cross-check of 28.4 eV and 0.2.
- Cost is unknown. Measure it first at 1 and 10 keV.

## 7. Spatial broadening (Question 5)

A broadening is physically justified only for transport that the source model does not resolve and that no downstream stage already contains. Candidates in this chain:

- **Sub-excitation (thermalisation) travel.** With 30% CO₂, vibrational losses thermalise quickly. The expected distance is micrometres to a few tens of micrometres *(to verify; Degrade gives it directly as 2 eV end-points minus deposit points)*. Too small for 50–200 µm.
- **Ranges of sub-cut secondaries** below 100 eV (benchmark) or 1 keV (native): ≲ 50 µm.
- **Intra-step lateral displacement** for steps ≤ 0.05 mm: ≲ 25 µm. It is large only if native steps are long (§9).
- **Drift diffusion:** already inside LUT2, because each microscopic avalanche starts at the source point. Any broadening meant to represent drift would be double counting.
- **Non-local ionisation by photons or Penning:** Ar resonance photons (11.6–11.8 eV) and the Ar metastables (11.55 eV) are below the CO₂ ionisation potential (13.77 eV). No long-range channel of the required size exists *(Penning distance parameter for Ar/CO₂ to check in the medium)*.

So a 50–200 µm u-only spread has no physical carrier. It also has three defects:

1. It is isotropic in nothing: a real spread would also act in v and in w. Spread in w changes strip widths; spread in v moves mass toward the cathodes.
2. Different nodes need different widths.
3. It is tuned to the reference under test.

If the arbitration (§10, P1–P2) shows that a better transport also produces more lateral reach, adopt that transport. If a real sub-resolution kernel is needed, derive it from Degrade as a conditional K(Δx | E, step length), applied only to unresolved components, and validate it on separate nodes.

## 8. Degradation library and Geant4-to-Heed handoff (Question 6)

A library only helps if its generator is more correct than Geant4. Today the only generator available is Heed, whose delta physics is the weaker one (§3). Build a library only after the arbitration names a better reference, and only if that reference is too slow to run inline.

If built, it must respect four constraints:

- **Exclusive ownership.** Geant4 stops each e⁻ below a hand-off energy E_h in the gas region. Everything below E_h belongs to the library, including escape.
- **Conditioning.** Realisations are conditioned on (E, direction relative to the nearer cathode, distance to it) and whole realisations are reused, so correlations are kept.
- **Escape and re-entry.** An escaping electron must go back to Geant4, because the 17 µm Cu face (high backscatter at keV) re-injects electrons into the gas. A gas-only library cannot do this, which pushes E_h down or forces a hybrid near the cathodes.
- **Positrons.** They cannot use it: annihilation, and Bhabha rather than Møller.

The cost of building it — tables in at least 3–4 dimensions, per geometry (the geometry contract applies), validated against held-out reference draws — is large compared with configuring Geant4's gas region.

## 9. A unified architecture for e±, slow hadrons and fast tracks (Question 7)

Route each Geant4 step in the gas to exactly one source model, decided by particle state at the pre-step point:

1. **Fast singly charged tracks** (βγ ≳ 0.5 and straight over the gap): keep the validated Heed-calibrated cluster sources (`MUON_JOINT_V1`, `HADRON_JOINT_V1`). Thin-layer cluster statistics are what Heed `NewTrack` does well and what Urban fluctuations do poorly.
   - The δ-rays produced by Geant4 in the gas from these tracks must then be excluded, or the cluster energies truncated at the Geant4 cut. Otherwise their ionisation is counted twice.
   - This is the "potential secondary double counting" caveat. It is now checkable, because `GetSecondMother` recovers the raw parent and `TParticle` keeps the vertex (P0 audit).
2. **Everything else** (e⁻ and e⁺ below the fast threshold, stopping or curling electrons, slow hadrons, recoils): use Geant4 step deposits.
   - N ~ the validated binomial with mean Edep_electronic / W_species(E).
   - Positions are distributed along the true step segments.
   - W is the same for e⁻ and e⁺. Annihilation photons stay with Geant4.
   - For protons, α and recoils, enable nuclear stopping (NIEL) in the gas region and use W_species(E), which rises at low velocity. This matters most for heavy recoils.
3. **Native implementability.** The box candidate used a 0.05 mm step limit and pre/post points.
   - The native bank stores only post-step positions of positive-Edep steps, with default stepping and the 0.7 mm (≈ 1 keV) cut, because the gas medium is absent from `simcuts.dat`.
   - The production source therefore needs inline instrumentation in `NA6PMuonSpec` (pre/post point, Edep, NIEL, species, kinetic energy) and a gas-region maximum step for e± only.
   - Cost: about 120 extra steps for a 6 mm gap at 0.05 mm, ≪ 20 s/event *(to measure)*.
4. **Photon conversions in the gas** follow route 2 automatically. Enable fluorescence and Auger emission in the gas region.

Cost argument:

- The native bank has ~314 e± crossings per Pb–Pb event (46,174 / 147); Geant4 takes ~20.4 s per event.
- Even 1–10 ms per e± crossing for accurate gas-region EM would add 0.3–3 s per event (1.5–15%).
- That is cheaper to build and to validate than a library, and it keeps one owner. All of this must be measured (§10, P3); it is not assumed.

## 10. Prioritised experiments (Question 8)

| P | Experiment | Value | Cost | Decision it informs |
|---|---|---|---|---|
| **P0a** | **Native weighting:** fraction of e± Edep (and of unknown-response Edep) in the discrepant classes — KE 2–10 keV within 0.3 mm of a cathode moving outward; 8–10 keV in the gap interior; ≥ 30 keV skimming a boundary. Use the existing identity v2 and spatial-audit outputs plus entrance momenta. | Decides whether the discrepancies matter at all | Read-only, minutes | Priority of everything below |
| **P0b** | **Double-counting audit:** native e± whose production vertex is inside the gas and whose parent is a muon or hadron handled by the Heed cluster source; their Edep share. | Can be a larger error than any 20% node discrepancy | Read-only | Ownership rule (§9.1) |
| **P0c** | **Strip-level relevance of the multiwire deficit:** rerun the existing off-grid moments through central33 with per-strip output. Compare U/V centroid, width and Q100 between arms. A wire offset moves the strip coordinate by only tan 0.1 × 3 mm / 1.7 mm ≈ 0.18 strip. | The figure of merit should be strips, not wires | No new transport; existing frozen chain | Whether to chase finding 5 |
| **P0d** | **Stopping-power and range table:** print Geant4 (opt0, opt4/Penelope) dE/dx and CSDA range for the actual material, Heed's eLoss and I_eff, and ESTAR (Ar + CO₂ Bragg) at 1–100 keV. | Tests the §3.2 range hypothesis without any Monte Carlo | Seconds | Expectations for P1 |
| **P1** | **Geant4 factorial on the existing box.** {Urban, SS-DPWA} × {Møller–Bhabha, Penelope}, optionally GS with error-free stepping; identical cuts, fluorescence and world. Nodes: 3 keV v = 2.9 out; 5 and 8 keV v = 2.7 out; 8 keV centre and mid-gap oblique; 10 keV parallel; 1 and 3 keV central controls. 512 per node; fresh seeds. Report escape fraction, Edep distribution, nearest-wire occupancy, and the u/v/w extents per event. Analyse with the existing exact LUT2 occupancy code. | Separates condensed-history from stopping power | Minutes of CPU (SS likely 10–100× opt0; measure) | Whether the Geant4 settings must change |
| **P2** | **`TrackDegrade` reference** on the same nodes. Derived class exposing `TransportDeltaElectron`; same sensor box; field-free; Penning off and 0.57; threshold 2 eV and ~12 eV. Validate contained W/F first, and measure cost at 1 and 10 keV. | Third independent transport; also gives thermalisation travel | Hours of development, unknown CPU | Arbitration (decision table below) |
| **P2b** | **Thin-layer check:** `TrackHeed::NewTrack` with a 100 keV electron on the 0.1 mm near-exit chord. Compare P(no cluster) with Geant4 (0.58) and Heed delta (0.15). | Confirms §3.3 | Seconds | Whether finding 4 is a Heed defect |
| **P3** | **Native-implementable candidate:** inline step instrumentation with gas-region step limit and EM settings from P1/P2. Run 10–20 full Pb–Pb events; record warm cost, RSS, Edep census and parity with the archived bank. | Production feasibility and cost | One development day; a few CPU-hours | Adoption |
| **P4** | **Degradation library** (only if P1–P3 fail on accuracy or cost). | — | Large | — |

**Decision rules for P1/P2**, fixed now, before seeing the results:

| Outcome | Interpretation | Action |
|---|---|---|
| SS ≈ GS ≈ Degrade ≠ Heed | Heed is the outlier | Keep Geant4 (with its correct msc if it differs from Urban). No broadening. |
| opt0 differs, but SS ≈ GS ≈ Degrade | Urban artefact | Switch gas-region e± msc; measure cost (P3). |
| All Geant4 variants agree but differ from Degrade ≈ Heed | Geant4 low-energy EM physics, not stepping | Consider Penelope/Livermore, then a Degrade library. |
| No two references agree | Modelling uncertainty | Report the downstream spread from P0c as a systematic. Do not choose by agreement with any single model. |

Statistics:

- Predeclare the observables listed above.
- Use event-level bootstrap with independent seeds.
- No selection of settings by best agreement on the panels already examined.
- Report family size alongside the pointwise intervals.

## 11. Physical (experimental) validation routes

Nothing above replaces data. The regimes in question are low-energy electrons near cathodes and lateral reach. Possible routes:

- **Fe-55 or X-ray scans of the actual chamber.** Collimated photons at known depth and angle produce photoelectrons and Auger electrons of 2–6 keV, exactly this regime. Observables: escape-peak fraction, spectrum shape near each cathode (Cu face versus FR4 face) and wire-pair sharing.
- **Published electron backscatter and transmission validation of Geant4 models** (e.g. Kim et al., IEEE TNS 62 (2015) 451 *(citation to verify)*). Useful for choosing msc settings, but it is not gas-specific.
- **A measured W for Ar/CO₂ 70:30, or a gain calibration against Fe-55.** This only absorbs the product W × gain. It does not test transport.

## 12. Assumptions challenged (summary)

- "Agreement with Heed at contained nodes validates the source": it validates the consistency of two inputs (W, F), not the physics.
- "Heed is the reference": for the discrepant regimes it is the weaker model on code grounds (no straggling, no δ, crude I_eff).
- "The box candidate is the production candidate": the native bank lacks the step information the box used (§9.3).
- "Multiwire probability is the right target": for a strip readout, the wire count enters strip observables only through the stereo tilt (~0.18 strip per wire). Measure strip-level impact first (P0c).
- "A broadening that matches occupancy is acceptable while it is called exploratory": no physical carrier exists (§7), so any such kernel would be fitted to one reference.
- "Near-cathode physics can be validated in a wall-less box": the real gap faces Cu on one side and FR4 on the other. Backscatter re-entry is absent from every reference used so far.

## 13. Not done in this review

- No new simulation or code.
- My arithmetic for the I values, ranges and collision counts is order-of-magnitude and flagged *(to verify)*.
- `G4LivermoreIonisationModel` limits, the regional EM UI names in 11.4.2 and the Degrade energy grid were not checked in source.
- Frozen LUT2, central33, the empirical sources, the native bank, the PI deck and the S0 regression work are untouched.
