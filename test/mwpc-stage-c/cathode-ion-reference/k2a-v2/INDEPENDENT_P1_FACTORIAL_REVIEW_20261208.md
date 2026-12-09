# Independent review: P0b–P0d results and the failed P1 factorial (Claude, 2026-12-08)

This review is read-only. I changed no frozen model, factorial source, run or output, and launched no simulation.

**Evidence base**
- The `URBAN_PEN/run.log` (2992 lines) and `process_time.json` of `$R/electron_factorial_pilot_v1`.
- The installed Geant4 11.4.2 sources under `~/na6p/src/geant4-11.4.2/source`:
  - `G4VEnergyLossProcess.cc`, `G4eIonisation.cc`;
  - `G4PenelopeIonisationModel.cc`, `G4PenelopeIonisationXSHandler.cc`, `G4PenelopeOscillatorManager.cc`;
  - `G4AtomicTransitionManager.cc`, `G4UAtomicDeexcitation.cc`;
  - `G4EmBuilder.cc`, `G4CoulombScattering.cc`, `G4eDPWACoulombScatteringModel.{hh,cc}`.
- The repository code `electron-factorial/g4_electron_factorial.cc`, `electron_factorial.py`, `heed_raw_stopping.py` and `heed_effective_stopping.py`.
- The sealed outputs `electron_stopping_table_v1` and `heed_effective_stopping_v1` (summary and comparison).
- The chronology entries for P0a–P1 in `LARGE_MIXED_VALIDATION_20261203.md`.

The Heed source facts (the mesh, the correction rule, interpolation, stepping) come from two places: my 2026-12-07 reading of the installed files and the source excerpts the user supplied (hash-checked by `heed_raw_stopping.py`). Both were re-confirmed against the installed files on 2026-12-09 (§8).

New file: `independent_heed_stopping_check.py`. It is a numpy-only re-derivation of the corrected Heed table, written separately from the two prior scripts. Its results are below. It reads only hash-sealed outputs, and it has not yet been run on WSL.

## 0. Verdicts

| Task | Verdict |
|---|---|
| 1. URBAN_PEN failure | **SIGSEGV (return code −11) at the first transported step.** `PenIoni` was registered with a **null fluctuation model**. Implementation bug in the driver; not physics, resources or data. |
| 2. Penelope registration | The model, its energy range and tables are correct apart from the null fluctuation pointer. **The Møller–Bhabha fallback above 100 keV is retained** (effective model table in the log). |
| 3. DPWA single scattering / arm isolation | Registration matches Geant4's own single-scattering constructor. Pure single scattering, with the scattering-power correction appropriate to condensed ionisation. The four arms differ only in the two intended code branches. No process is duplicated. |
| 4. `heed_effective_stopping.py` | **Reproduced independently to 2×10⁻¹³.** Material, mesh, interpolation and correction are consistent with the source description. The index convention of the correction is immaterial (≤1.3×10⁻⁵). Several interpretations need correcting (§4.3). |
| 5. Priority | (a) Fix P1 and finish the 4-arm pilot, plus one stopping-power control arm (minutes of CPU). (b) Design and test ownership next; its potential effect is larger than the transport question. (c) Then TrackDegrade as arbiter, targeted by the P1 outcome. |
| 6. Ownership | Exclusive per-step ownership by track type and pre-step state. The Heed fast-parent source is **restricted at the gas production threshold**; every explicit G4 e± is owned by the electron source on every step in every gas visit; there is a per-track energy ledger. Gates in §6.5. |

## 1. Task 1: actual cause of the URBAN_PEN failure

**Evidence**
- `process_time.json`: `returncode −11`, wall 0.474 s, user 0.303 s, peak RSS 169 MB. A negative code from `os.wait4` means the process was killed by a signal; 11 is SIGSEGV. This is not a timeout or out-of-memory.
- `run.log` shows that `PenIoni` was registered and the process inventory is `Transportation msc eIoni eBrem CoulombScat`.
- The effective e⁻ `eIoni` table shows the models were combined correctly:
  - `PenIoni : Emin= 0 eV Emax= 100 keV`
  - `MollerBhabha : Emin= 100 keV Emax= 100 TeV`
- All physics tables were built (up to the `triton hIoni` table).
- The last lines are the driver's own `BOX_VERSION`, `BOX_CUTS_EV gamma=100 electron=100 positron=100` and `BOX_RANGE_CUTS_MM 0.01`. No event output exists, and the three CSVs are 0 bytes.

The crash therefore happens at the first transported step, which is below 100 keV for every node.

**Mechanism (installed source)**
1. `g4_electron_factorial.cc` runs `ion->AddEmModel(0, p)` inside `ConstructProcess()`.
2. In `G4VEnergyLossProcess::AddEmModel` (lines 167–175), a null `fluc` is replaced by `fluctModel`: `afluc = (nullptr == fluc) ? fluctModel : fluc;`. The same pointer goes to `modelManager->AddEmModel(...)` and to `ptr->SetParticleChange(pParticleChange, afluc)`.
3. At `ConstructProcess` time, `eIoni`'s `fluctModel` is still **null**. `G4eIonisation::InitialiseEnergyLossProcess` creates the fluctuation model later, during `PreparePhysicsTable`, if none was set. It then attaches that model to the default Møller–Bhabha model only.
   - The log confirms the fluctuation type is Urban, and `UrbanFluc` instances are registered during table preparation.
4. `PenIoni` therefore keeps `GetModelOfFluctuations() == nullptr`.
5. `AlongStepDoIt` (lines 866–872) calls `currentModel->GetModelOfFluctuations()->SampleFluctuations(...)` with no null check when fluctuations are on for the gas couple. That dereference is the segfault on the first sub-100 keV step.
   - `GetDEDXDispersion` (line 1168) has the null check; `AlongStepDoIt` does not.

**Ruled out (checked in source)**
- Missing Penelope shell data when fluorescence is off. `G4PenelopeOscillatorManager::ReadElementData()` calls `G4AtomicTransitionManager::Instance()->Initialise()` itself, so `Shell()` lookups are safe even though `G4UAtomicDeexcitation::InitialiseForNewRun` initialises the manager only when fluorescence is active.
- A missing cross-section table for the gas couple. Tables are built per (material, cut), and the log shows them built.

**Correct fix** (for a new, versioned binary; the v1 source stays as is). This is what `G4EmStandardPhysics_option4` does:
```cpp
auto* fl = G4EmStandUtil::ModelOfFluctuations();   // type from G4EmParameters (log: Urban)
ion->SetFluctModel(fl);                            // before AddEmModel
ion->AddEmModel(0, p);                             // now inherits fl, or pass fl explicitly
```
Apply it in all arms. With `SetFluctModel` called first, `InitialiseEnergyLossProcess` finds a fluctuation model and gives the same model, of the same type, to Møller–Bhabha. The MB arms are then physically unchanged and should be **bit-identical** to v1 for the same seeds. That is a strong regression gate (§5).

**Recovery-protocol findings (`electron_factorial.py`)**
- Seeds are `sha256("P1|{tag}|{arm}|{node}|{rep}")`. **The tag is part of the seed.** A "fresh tag" recovery silently changes every seed, so neither the v1 URBAN_MB parity nor the planned v1 PEN/SS seeds can be reused.
  - Introduce a separate `--seed-namespace` (default = tag) and run v2 with namespace `pilot_v1`.
  - The job list must be identical; the collision-avoidance walk depends on job order and on the `used` set.
  - Then require byte-identical URBAN_MB `g4_*.csv` against v1.
  - Do not splice the v1 MB output into v2. Rerun all four arms and use v1 only as the parity reference.
  - Also add the v1 job seeds to the `used` set if a later panel needs disjointness from v1.
- `need(r["returncode"]==0, "transport failed "+arm)` hides the signal. Decode negative codes (`signal.Signals(-rc).name`) and print the last log lines in the error.

## 2. Task 2: Penelope registration and Møller–Bhabha fallback

- **Model precedence.** `AddEmModel(0, PenIoni)` with `SetHighEnergyLimit(0.1 MeV)` and the default MB model (order 1, added in `InitialiseEnergyLossProcess`) give the effective table `PenIoni 0–100 keV`, `MollerBhabha 100 keV–100 TeV`. The MB fallback is retained.
  - With primaries ≤ 10 keV, MB is never exercised by primaries in this pilot. It matters only for consistency with the native setting.
- **Tables.** `PenIoni`'s δ-production tables are built per couple and cut (tmax 0.1 MeV in the log). The 100 eV cut and 100 eV lowest energy are common to all arms.
- **Binding energy and deexcitation.** Penelope deposits the shell binding energy locally. With fluorescence off (OPT0 default, common to all arms), no Auger or fluorescence products are made, so the binding energy goes into local Edep. This is consistent between MB and PEN as far as local energy closure goes; it is not a fluorescence study.
- **Not an exact option-4 replica, by design.** The PEN arms keep OPT0's fluctuation type, msc parameters, step function and so on. This isolates the ionisation model, which is correct for a factorial. Do not compare the PEN arms numerically with the earlier OPT4 constructor tables.
- **I value.** Penelope builds its own oscillator model from its element database. Do not assume a `G4Material` I-value override reaches the PEN arms. Check the oscillator-table printout before using an I control with Penelope (§5).

## 3. Task 3: DPWA single scattering and arm isolation

- **Registration.**
  - `pm->RemoveProcess(msc)` and `pm->RemoveProcess(coulomb)` remove the Urban msc process and the standard `CoulombScat` (WentzelVI above 100 MeV).
  - `G4EmBuilder::ConstructElectronSSProcess(new G4eDPWACoulombScatteringModel(false, true), e-)` then registers one `G4CoulombScattering` with the DPWA model. The process is not combined with transportation; the log shows TransportationWithMsc Disabled.
  - `ismixed=false` gives pure single scattering. In non-mixed mode the polar-angle limit is π, and the low limit is max(MinKinEnergy, model low) = 100 eV. The DPWA DCS covers 10 eV–100 MeV.
- **Scattering-power correction (`isscpcor=true`).** This scales the elastic σ by a cut-dependent (1+1/Z)-type factor. It represents the angular deflection from sub-cut inelastic collisions. It is correct here because ionisation is condensed in both MB and PEN, and both models deflect the primary explicitly for above-cut δ.
  - The cut is identical in all arms, so the correction does not confound the ionisation factor.
  - It would double count only with event-by-event ionisation (not used here).
- **Arm differences.** The four arms share the constructor, cuts, `G4StepLimiterPhysics`, EM parameters, geometry, gun and output code. The only differences are the two branches `penelope` (one model added) and `single` (two processes removed, one added). There is one Coulomb process per arm and no duplicate `msc`.
  - Process-list order and indices differ in the SS arms, with no physical consequence.
  - In the SS arms there is no elastic scattering above 100 MeV (the DPWA limit). That is irrelevant for this box.
- **Seeds.** Seeds are independent per arm, so arm contrasts are between independent samples. That is valid but less efficient than common random numbers, which diverge after the first step anyway.
- **Still to check after the rerun.**
  - The SS-arm log shows no `msc` table preparation and an inventory of `Transportation eIoni eBrem CoulombScat`.
  - DPWA data files load (the `verify()` check for "DPWA").
  - The number of CoulombScat steps.
- **Disk check.** URBAN_MB gave 15,809 steps for 512 events, about 31 per electron. For keV electrons in this gas the elastic mean free path is roughly 1–3 µm. Expect **10–30×** more DETAIL rows in the SS arms. Run a 1-event-per-node smoke test per arm and extrapolate before the n = 64 pilot. Decide on DETAIL versus SUMMARY before any n = 512 run.

## 4. Task 4: independent check of `heed_effective_stopping.py`

### 4.1 Inputs

- **Material.** Atom-number-weighted Z̄ = 19.2/1.6 = 12 and Z/A = 0.4664009 mol/g, with Heed's GasDef weighting (molecule fraction × multiplicity). I_eff = 15.8 eV × Z̄ = 189.6 eV.
- **Density.** The Heed probes use `SetTemperature(293.15)`, `SetPressure(760)`, and the G4 box builds its gas from the same ideal-gas formula. The ideal-gas density agrees with the G4 value to 2×10⁻¹¹. Heed's own constants and atomic masses differ only at the 10⁻⁴ level.
- **Formula.** Berger–Seltzer unrestricted Møller stopping. My algebra uses the F⁻(τ, Δ=τ/2) closed form (written independently) and reproduces `heed_raw_stopping.py`. The density effect is zero below about 100 keV.
- **Mesh.** 200 geometric intervals from 2 eV to 200 keV (TrackHeed defaults; the probes do not override them), arithmetic centres. Interpolation is linear between centres with the interval index clamped to [0, q−2], and extrapolates. The script implements all of this.
- **Correction.** The most negative forward difference of β·S over the whole mesh (index 122) and a linear β·S continuation below the anchor at 2181.27 eV (centre 121). For the G4 I value the index is 117.
  - Moving the anchor to the segment start changes path lengths by ≤ 1.3×10⁻⁵, so the ±1 index ambiguity is immaterial.

### 4.2 Results (my code; matched material)

| E (keV) | Heed path / OPT0 CSDA | I-value part | mesh + correction + threshold part | Heed discrete stepping / continuous (upper bound) | ⇒ Heed path / OPT0 (upper bound) | molecular-Bragg I / G4 I |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.988 | 1.128 | 0.876 | 1.040 | 1.028 | 0.989 |
| 2 | 1.065 | 1.117 | 0.953 | 1.034 | 1.101 | 0.990 |
| 3 | 1.079 | 1.106 | 0.975 | 1.033 | 1.115 | 0.991 |
| 5 | 1.080 | 1.092 | 0.989 | 1.035 | 1.117 | 0.992 |
| 8 | 1.074 | 1.080 | 0.995 | 1.036 | 1.113 | 0.993 |
| 10 | 1.071 | 1.075 | 0.996 | 1.037 | 1.110 | 0.994 |
| 30 | 1.057 | 1.057 | 1.000 | 1.038 | 1.097 | 0.995 |
| 100 | 1.047 | 1.045 | 1.001 | 1.035 | 1.083 | 0.996 |

Notes on the columns:
- The I-value part is the corrected table at I = 189.6 divided by the corrected table at the G4 I = 146.48.
- The mesh + correction + threshold part is the corrected table at the G4 I divided by the G4 CSDA.
- Discrete stepping uses the starting-energy interpolant with loss cap max(0.1E, 50 eV).
- Agreement with the sealed `heed_integral_mm` is ≤ 1.6×10⁻¹³ relative. The low-energy correction raises S by +2.9% at 1 keV, +0.4% at 1.5 keV and ≤ 0.05% at 2 keV.

### 4.3 Which conclusions are justified

1. **Justified.** "Heed's raw law with the G4 I agrees with G4 to 10⁻⁶." It is the same Berger–Seltzer expression; this is an identity check, not a validation.
2. **Justified, with a correct attribution.** "7–8% longer continuous path at 3–10 keV." This is **entirely an I-value effect** (+7.5% to +10.6%). It is partly offset (−0.4% to −2.5%) by the mesh, the correction and G4's low-energy CSDA conventions. The corrected mesh itself is nearly neutral above 3 keV. It is not a mesh effect.
3. **Underestimated as a transport statement.** Heed's delta transport subtracts `step × S(E_start)`. Because S rises as E falls, each step is too long by about α·f/2 (f = 0.1 loss fraction, α ≈ 0.8). When the energy-loss cap limits every step, the actual Heed path is **+3.3–3.7%** longer than the continuous integral, giving **+10–12% versus G4 at 3–10 keV**. This is an upper bound; steps limited by elastic scattering reduce it. It should be confirmed from Heed itself (step dump or path tally), not assumed.
4. **Not interpretable.** The 1 keV ratio (0.988) and the 100–750 eV ratios (0.27–0.93) only compare different low-energy extrapolations and threshold conventions, as the chronology already notes.
5. **Physical conclusion.** Within Bethe theory, Heed's delta stopping is about 6–9% too low at 3–10 keV for this mixture, because 15.8·Z̄ = 190 eV exceeds the ICRU-based Bragg value (146 eV elemental, 143 eV molecular).
   - The ESTAR comparison is still worth recording. ESTAR uses the same Bethe expression with ICRU I values, so it is expected to sit about 1% below G4's range (molecular I) rather than near Heed. That is an expectation, not a substitute for retrieving the table.
   - Bethe itself is uncertain at the 5–10% level at 1–3 keV, so only the **relative** I-value difference is firm there.
   - This does **not** establish that range explains the multiwire deficit or escape. Path length is not projected range, and scattering controls both. P1 and the I-control arm below test it.
6. **Correction to my 2026-12-07 review §3.2.** I wrote that the low-energy replacement starts "below the stopping-power maximum" and only matters "over the last tens of µm". The anchor is in fact at **2.18 keV**, far above the stopping maximum. The practical conclusion stands, because the change in S is ≤ 3% above 1 keV and the path below 1 keV is 0.056 mm.

## 5. Task 5: priorities

1. **P1 recovery now** (minutes of CPU; URBAN_MB beam CPU was 0.31 s).
   - Build a v2 binary (new file) with the fluctuation fix, decoded-signal reporting and the seed namespace.
   - Run a 1-event-per-node smoke test for each arm (inventory, DPWA log, step counts, disk extrapolation).
   - Run the URBAN_MB v1-namespace parity rerun (byte-identical required).
   - Then run the full n = 64 four-arm pilot.
   - Add **one predeclared control outside the factorial: URBAN_MB with the gas I set to 189.6 eV** (`G4IonisParamMat::SetMeanExcitationEnergy` before the tables are built; check the printed I). This isolates stopping power from scattering.
     - If it moves G4 most of the way to Heed on multiwire occupancy and near-cathode escape, the I value is the main driver.
     - If the Urban/DPWA contrast dominates, scattering is.
     - Keep it a diagnostic only. It is not a candidate setting, and it is not valid for the PEN arms (§2).
2. **Ownership design and cheap ownership tests (§6) next, before TrackDegrade.**
   - P0b shows that 24.75% of currently uncomputed e± Edep (13.1% of all e± Edep) is from direct daughters of Heed-sourced fast parents.
   - P0c shows strip-profile shape differences of only ≤ 1.05% TV and centroid shifts of ≤ 45 µm. The transport question mainly changes yield on neighbouring wires.
   - A double counting of the size P0b allows would bias native energy and occupancy more than the residual transport differences do. Ownership is needed whatever transport model wins, and its gates need no Degrade.
3. **TrackDegrade after P1.**
   - It is the right independent arbiter for 1–10 keV range and lateral distributions in infinite gas: analog collisions, Magboltz cross sections, its own W/F.
   - It needs a derived class to expose the protected `TransportDeltaElectron` and a measured cost per event.
   - Target it where P1 shows that SS and Urban differ materially, first at 3 and 8 keV.
   - Its keV elastic angular parametrisation is approximate. It is a third model, not truth.
   - It cannot settle boundary questions without the cathode materials. Neither box has Cu or FR4.

## 6. Task 6: exclusive secondary-ownership scheme

### 6.1 Principle

This is the condensed-history partition Geant4 itself uses. Each gas step has exactly one owner, decided by the track's type and **pre-step** state. A fast parent's ionisation is split at the gas production threshold T_c:
- transfers **below** T_c are the parent's restricted Heed clusters;
- transfers **above** T_c exist only as explicit G4 δ tracks, which the electron source owns on every step, in every visit.

No genealogy, creator-process mapping or per-visit splicing between independent Heed and G4 realisations is needed. That splicing cannot conserve energy event by event, which is why I reject the "Heed owns the first visit" variants.

### 6.2 Owner function (one per gas step)

| Pre-step state | Owner | Content |
|---|---|---|
| μ±, π±, K±, p, d… with βγ in the calibrated Heed domain | **H_r** | Heed clusters on the step chord **with energy transfer < T_c**; drop clusters ≥ T_c. G4's own restricted Edep for the step is ignored. |
| e± (any explicit G4 electron or positron: above-cut δ, photo/Compton, conversion, decay) | **E** | Electron source on the G4 step: Edep → pairs with W/F along the step chord, at native step granularity. |
| Optional: fast e± with KE_pre ≥ E_H, if fast electrons are to stay on Heed | **H_r** | As above, with the same truncation. E_H must lie in Heed's validated electron domain. The switch is monotonic because KE only decreases. |
| Other charged particles outside the calibrated domain (slow p, α, nuclei) | **G** | Native Edep → pairs fallback, labelled. |
| Neutral particles | none | Their secondaries own the energy. |

T_c is the **actual** e⁻ production threshold of the gas couple in the native run, read from the G4 couple table, per particle (e⁻ for μ/h/e ionisation).
- The earlier review recorded a 0.7 mm default range cut, "≈ 1 keV". In this gas a 0.7 mm CSDA range corresponds to about 5 keV. The converter's value must therefore be **read from the couple table, not inferred**.
- I recommend an explicit gas-region threshold of about **1 keV** in a new native configuration. The number of δ above T per cm for a minimum-ionising parent is 1.22×10⁻⁴ MeV / T: 0.12 cm⁻¹ at 1 keV, or about 0.07 per 6 mm chamber crossing. The CPU cost is negligible.
- A 1 keV threshold confines Heed's box-bounded sub-cut δ to a range of ≤ 0.056 mm.

### 6.3 Escape and re-entry: no lost energy

- Every above-T_c δ is a G4 track through the real geometry (Cu, FR4, other gas volumes). Each gas step it takes is E-owned, so energy deposited on re-entry into the same gas or another chamber is counted per visit. Energy left in solids or leaving the world is a physical sink, recorded but not converted.
- **Per-track ledger** (G4 conservation, closes per track):

  T_birth = Σ_visits Edep_gas + Edep_non-gas + KE_out-of-world + Σ (T + binding) of its secondaries.

  The secondaries are E-owned tracks with their own ledgers.
- **Sub-T_c δ inside Heed.** These stop at the Heed box edge. Make the HeedChamber the **full gas volume of that chamber**, not a per-step box, so that only crossings into solids are cut. The energy cut off that way physically leaves the gas. The only unmodelled piece is backscatter re-entry of a sub-T_c δ from Cu, which is confined to ≤ R(T_c) ≈ 0.056 mm of the cathode at T_c = 1 keV. Gate G5 bounds it.
- **Export needed for accounting.** The native bank stores only post-step positions of positive-Edep steps. Add, per gas step: track ID, parent ID, particle, pre-step KE (cache the previous post-step KE per track; KE at creation for step 0), owner code, volume or chamber ID, visit index (incremented on each gas entry), Edep, pre- and post-step positions, and the summed kinetic plus binding energy of secondaries.

### 6.4 Implementation notes

- **Live TrackHeed.** Use `GetCluster(..., ec, extra)` and drop clusters with `ec ≥ T_c`. Heed's transfer includes binding energy; G4's δ T does not. Clusters with T in [T_c − B_shell, T_c) are therefore dropped too, with B ≈ 0.25 keV (Ar L) at a 1 keV cut. Keep T_c away from the Ar K edge at 3.2 keV, and measure the effect in G3.
- **LUT or empirical muon source.** It must be **rebuilt** (fresh tag) as a restricted source conditioned on transfers < T_c. The frozen unrestricted source stays unchanged for the historical comparison.
- **The decision is local to the step.** Whether a cluster belongs to a δ that later escapes never enters the decision, so the scheme stays exclusive under escape, re-entry and multiple chambers.
- **Rejected alternative:** "Heed emits δ, G4 transports them". This means running Heed with δ transport disabled, injecting Heed δ above T_low into G4 and killing G4 δ from H steps. It keeps Heed's spectrum but changes what the frozen Heed calibration represents, and it requires exact killing by parent step. Keep it as a fallback only if G3 fails.

### 6.5 Gates (in order; all on fresh tags, no frozen changes)

- **G1 Exclusivity.** Every gas step has exactly one owner code. Owned Edep sums to total gas Edep for every event, exactly.
- **G2 Ledger.** The per-track energy ledger closes to ≤ 10⁻⁹ relative for every e±, including multi-visit tracks. The visit count and per-visit Edep sum equal the track sum.
- **G3 Birth-spectrum overlap closure.** This runs on isolated Heed and G4 gas steps, so no native production is needed. For μ at three βγ values (e.g. 3, 30, 300), compare:
  - the rate per cm and the mean energy of Heed clusters with transfer ≥ T_c;
  - the rate and mean T of G4 δ above T_c.

  They should agree within statistics. Differences near shell edges are reported, not tuned.
- **G4 Restricted plus explicit equals unrestricted.** E[H_r energy per cm] + E[G4 δ birth energy per cm] = E[Heed unrestricted] (the calibrated quantity), within statistics.
- **G5 Threshold invariance.** Rerun a small native sample with T_c = 1 keV and T_c = 3 keV. Total and per-chamber ionisation, wire occupancy and strip charge must be invariant within statistics. This is the decisive test that the partition is complete, with no gap and no overlap. It also bounds the sub-cut backscatter loss.
- **G6 Census against P0b.** The energy removed from H by truncation, summed over the P0b fast-parent crossings, should match the G4-daughter birth energy in those crossings in expectation.
  - The 24.75% is therefore an upper estimate of double counting, not a measured overlap.
  - Daughter Edep in re-entry visits was never represented by Heed and is not overlap.

## 7. Errors and weak assumptions found

1. `ion->AddEmModel(0, p)` without a fluctuation model during `ConstructProcess` (the crash, §1).
2. The seed depends on the output tag, which blocks parity and reuse of planned seeds after a fresh-tag recovery (§1).
3. The return-code check hides the signal (§1).
4. The 7–8% CSDA difference is an I-value effect; it is not caused by the mesh or the correction (§4.3-2).
5. Heed's actual discrete path is likely up to +3.5% longer still (§4.3-3).
6. My own earlier statement on where the low-energy correction starts was wrong (§4.3-6).
7. The P0b 24.75% overlap is a genealogical upper estimate. Only the expectation-level closure (G3, G4, G6) measures true double counting.
8. The native gas production threshold of "≈ 1 keV" is not established and must be read from the couple table (§6.2).

## 8. Not verified here

- **Heed source re-read on 2026-12-09 (installed `HeedDeltaElectronCS.cpp`, `HeedDeltaElectron.cpp`).**
  - The correction loop computes `d` over segment (ne−1, ne) and sets `n_deriv_min = ne−1` on a strictly smaller value, so it takes the first minimum. It replaces `ne < n_deriv_min−1` with anchor `n_deriv_min−1` and slope `deriv_min`. This is exactly the convention in `heed_effective_stopping.py` (index 122, anchor centre 121).
  - `physics_mrange` takes `dedx` at the current energy and sets the step to min(max(0.1E, 50 eV)/dedx, the low-angle multiple-scattering length q·λ_low, a sampled high-angle free path). `physics_after_new_speed` subtracts `min(step × dedx(E_start), E)`. So §4.3-3 holds: the energy cap is one of three step limits, and the +3.3–3.7% figure is an upper bound reached only when the cap binds.
  - Elastic scattering uses `ek_restr = max(E, 500 eV)`.
- Not yet checked: the actual runtime Heed material dump, the actual ESTAR table, the actual native couple table, and the actual SS-arm behaviour (not run).
- `independent_heed_stopping_check.py` was tested here against the numbers in the sealed `comparison.csv`, transcribed from the user's WSL output. It still needs a WSL run against the real hash-sealed files:
  ```bash
  "$V" "$P/independent_heed_stopping_check.py"   # writes $R/independent_heed_stopping_check_v1, refuses overwrite
  ```
