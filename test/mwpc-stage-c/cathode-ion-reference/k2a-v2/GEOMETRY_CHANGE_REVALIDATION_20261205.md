# Geometry-change dependency and revalidation contract
**2026-12-05 — research workflow, not a claim of geometry-independent validation.**

## Purpose
Do not rebuild the entire simulation after a station or chamber optimization. Preserve local physics, numerical algorithms, original samples, provenance and validation evidence separately. A new detector layout needs new detector-level predictions even when local response tables can be reused. No automatic geometry transfer is certified by this document.

## Present reference configuration
Ar/CO2 70:30, 293.15 K, 760 Torr; 2100 V anodes, 30 um diameter, 3 mm wire pitch, symmetric 3+3 mm gas gap, no field wires, Penning 0.57, zero magnetic field for the local reference. Ideal periodic/interior wire model, finite numerical domains; 1.7 mm strip pitch and stereo tan=0.1 in current mapping/kernel. Existing native layout 298 chambers, six stations, MS0 entrance wire phase 1.5 mm, others 0. These are reference research values, not a declaration of final experiment geometry. The present local response uses fixed fields, independent thermalized-electron avalanches and linear Shockley–Ramo superposition, no space charge. Finite chamber ends/edge fields, electronics and local nonzero magnetic field are not validated by this reference.

## Dependency graph
1. Global layout, material, magnet field, beam/generator and transport configuration -> native crossings, particle identities, time, entrance/exit momentum, path and energy deposition.
2. Primary collisions -> rate per length lambda_a(bg); gas identity/density, species/charge/speed, collision model and its validity range. Mark PMF: Heed conduction population n_original, not a bare collision multiplicity or Geant4 Edep divided by W. It also depends on secondary/delta transport, Heed volume, boundary and counting rules, energy cutoffs and chord definition. Same total gas volume alone is not sufficient if its shape or gas gap changes.
3. Placement/retention -> sampled cluster centers, correlated electron offset templates, primary times, gas/anode cuts. Depends on source volume, directions, phase, physical boundaries, gas and delta transport. Historical template anisotropy and tail deficit remain.
4. Thermalized-electron avalanche -> LUT2 of survival, gain, timing, collecting-wire offset, cloud birth moments. Depends on actual local E/B field, wire positions/radii/voltages/gaps, gas density/composition/Penning, transport tables, initial electron convention, avalanche settings. Interior approximation excludes finite ends/edges. It does not depend on primary particle species once the same thermalized electron start is specified, within fixed-field independence.
5. Positive ion transport -> physical RKF paths, mobility and ion species assumptions. Depends on actual E/B as modeled, gas and mobility, geometry and electrode voltages, initial ion coordinates; no weighting field dependence in fixed field. Current Ar+ mobility is a physical approximation in mixed gas.
6. Weighting potential -> strip geometry, dielectric/ground/electrode boundaries, wire geometry and cathode gaps; solve with unit test electrode, others zero. Independent of physical HV magnitude for unchanged linear electrostatic geometry/materials, not independent of geometry. K2A Green tables combine physical ion transport and weighting potential, angular basis, grid and interpolation. Prompt step separate approximate electron contribution. Numerical algorithms (sparse evaluation, histogram accumulation, bounded omission with stated charge proof) reusable; numerical parity and domain evidence applies to particular tables and tests.
7. Frame and physical strips -> local axes, entrance wire phase, wire/strip pitch and stereo, chamber identifiers and finite valid strips. Hard-coded assumptions in fast10k_prepare.geometry, primary_lut.moments_rows and K2A evaluator must not silently survive a dimension change. A new frame map needs parity against native coordinate transforms and strip labels. Central33 translation uses interior periodicity, not a finite physical chamber.
8. Electronics -> actual per-strip waveforms, capacitance/coupling/noise, shaping, gain, threshold, digitization, mapping/multiplex, dead time and hit buffers. Current CR-RC^3 is provisional, not calibrated VMM3a.
9. Reconstruction -> occupancy and overlap on physical channels, efficiency, resolution, SHR/DHR, ghost combinations, tracking and physics selection; global and local geometry and electronics. Must redo detector-level studies for each relevant layout.

## Change impact matrix
R = reuse only after checking identical dependencies/domain; C = targeted check or extension; N = new outputs or regenerate affected physics tables. Reuse prior evidence, do not relabel historical sample as new geometry.

| Change | Native transport | Rate/marks | Spatial starts | Avalanche LUT | Ion paths | Weighting / K2A tables | Mapping / electronics | Detector metrics |
|---|---|---|---|---|---|---|---|---|
| Rigid station relocation, same local gas, electrodes and B | N | R | R/C angle and position coverage | R | R | R | C identifiers/time/channel map | N |
| Rotation of chamber | N | R | C local direction/phase | R only if local E/B unchanged | R under same fields | R local geometry | C axes/labels | N |
| Transverse chamber footprint or wire length, same local cell | N | R/C finite Heed volume | C edges/end effects | R interior/C edges | R interior/C edges | R interior/C finite boundaries and strip ends | N/C strip count, routing/capacitance | N |
| Gas gap (5 vs 6 mm), wire pitch/radius, field wires | N | C compare rate/marks and boundary effects | N/C | N | N | N | C/N | N |
| Physical HV only, same geometry | C transport unchanged if irrelevant to G4 | R/C source convention | R/C | N | N | weighting R; response kernel N | C | N |
| Strip width/pitch/stereo/pattern only | C if material/physical field unchanged | R | R/C | R only after physical-field check | R only after physical-field check | N; weighting and response | N | N |
| Gas mixture, pressure, temperature | C/N if transport material changes | N | N | N | N | weighting R if dielectric/geometry unchanged; kernel N | C/N | N |
| Penning or electron transport model | R if native physics unchanged | C if Heed model unchanged; do not assume Penning applies to bare Heed collisions | C | N | C if ion transport unchanged | C if ion kernel unchanged | C | N |
| Ion mobility model only | R | R | R | R if avalanche not coupled | N | weighting R; ion kernel N | C | N |
| Local magnetic field changed | N/C native field map | C source trajectory/delta transport | C/N | N/C | C/N depending transport model | C/N physical trajectories | C | N |
| Electronics settings/multiplex only | R | R | R | R | R | R waveform tables if physical field same | N | N |
| Generator/beam energy/absorber changes | N | R within calibrated species/bg domain | C new angles/phase/chords | R within start domain | R | R/C domain | C rates and time windows | N |

N does not imply repeating unrelated training. For example, a new weighting solution can reuse identical physical ion paths; a voltage change can reuse identical weighting potentials. A new K2A time window can reuse physical path archive if time coverage sufficient, while requiring new table/evaluator tests.

## Minimal migration procedure for a new geometry version
- Freeze original geometry tag, source commit, executable and raw-bank hashes. Record new explicit geometry and physical conditions, diff vs reference. Separate global placement/material/magnetic map from local gas, electrode, source and electronics configurations.
- New versioned native transport/export when global geometry changes; retain zero-hit parent/event census, composite event/chunk/hit identities, local transform parity, actual local B and entrance/exit kinematics. Never reinterpret old native hits as hits of moved stations.
- Run coverage census on new species/bg/path/angle/phase/edge/kinetic loss and source/evaluator domains. Unsupported or blocked remains UNKNOWN, not zero. Report newly populated regimes, not just aggregate coverage.
- Where dependency changes are plausible but not established, run small matched Heed tests at same particle, speed, phase and chord (normal/inclined, near gas boundary and extreme long tracks), compare cluster count/rate, mark first and second moments, tail and retained population, offsets and timing. Keep training/test separate. No assumption that same gas volume preserves escaped delta populations.
- For new physical E/B or wire/gap geometry: solve fields and compare field/drift/collection/gain against reference where applicable; validate microscopic single-electron starts (survival/gain/cloud/timing) and direct whole-crossing reference; regenerate only affected LUT/path components. Preserve existing numerical accelerators.
- For weighting or field changes: generate affected Green tables with new metadata, test potential boundary conditions, Shockley–Ramo charge integrals, spatial/time interpolation, direct ion transport, strip charge/leading strip/centroid/time windows, sparse vs dense numerical parity, domain and omission bounds. Exercise long-chord regression crossing_00036742 and high-ionization stress cases where applicable; new equivalent synthetic cases if old geometry incompatible.
- Re-run independent native response holdout (same model vs reference in newly relevant strata), waveform/electronics and physical-channel overlap/reconstruction as needed. Old stratified source comparison is not population-weighted occupancy.
- Make dependency fingerprints explicit in each derived manifest: gas composition/T/P, Heed version/database and source volume/cuts, E/B maps, local electrodes and dimensions, transport/Penning/mobility, LUT/table/grid/algorithm and frame/mapping versions, electronics configuration, native bank, code/binary hashes, RNG and parent artifacts. A missing fingerprint is a blocker for automatic reuse. Present manifests already hash many files but do NOT implement complete automatic invalidation; this contract is the design for future metadata/gates. 
- Record decision per artifact: unchanged dependency reuse; targeted regression pass; rebuild; blocked/unknown. Never overwrite frozen data, never silently clip or extrapolate. Distinguish committed, executed, numerical validation, independent physical simulation and experimental calibration.

## Existing reusable evidence and executable recipes
- CURRENT_HANDOVER.md and LARGE_MIXED_VALIDATION_20261203.md: exact chronological results, command lines and artifacts.
- Muon: muon_ionization_calibration_scan.py, muon_rate_candidate.py, muon_multiplicity_audit.py, muon_spatial_template_audit.py, muon_directional_template_audit.py, muon_joint_source.py, muon_joint_holdout.py, muon_joint_response_holdout.py, muon_joint_closeout.py. MUON_JOINT_V1 separate, provisional; domain [.5,250], coarse response, not uniform 5% equivalence.
- Hadrons: hadron_heed_domain_scan.py, hadron_native_coverage.py, hadron_heed_calibration.py, hadron_pooled_mark_comparison.py. 60400 clean calibration/test tracks. Common charge-squared rate provisionally supported; low-bg warned region not valid; electron/positron separate.
- Avalanche: primary-lut/LUT2 and matched_start_pilot.py, matched_start_survival_audit.py, historical arithmetic controls. Independent full-crossing microscopic validation still required.
- Ion/K2A: WIDE_CENTRAL_KERNEL_20261203.md, HADRON_STRESS_20261203.md, central33 kernel v2 and sparse/anode/bounded parity; reference direct RKF/reservoir checks. Geometry-dependent physical tables separate from reusable evaluators.
- PI: ../primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md and GEANT4_2M_DATASET_INDEX.md; distinct microscopic archived waveform selection and 6M-parent native bank. Retain old data for regression, not new-layout predictions.
- Readout: NA60_VMM3A_READOUT_CONTRACT_20261202.md. Full electronics/reconstruction not yet validated.

This is a proposed dependency and validation policy agreed for research continuity; future changes should update it rather than restart the project. No production code changed by this document.
