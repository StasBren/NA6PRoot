# NA60+ MWPC 2100 V simulation — methods, validation, and reproducibility

**Research notebook / thesis-methods draft, 2 December 2026.** This is a documentation snapshot, **not** a publication-ready validation claim. It reconstructs the method from the committed source and existing design documentation on branch **dev/primary-lut-2100v-20261129** (code reviewed through original branch head **f47472a**, plus dashboard addition **1df3d95**), and labels the numerical results that were supplied by the researcher separately. Rerun the relevant read-only reports before copying numbers into a thesis.

**Scope:** Geant4 gas crossings, Heed ionization, Garfield++ avalanche, K256 ion-birth archival sampling, detailed cathode reference (S0), ion-cloud compression, K2A fast cathode response, empirical primary LUT, statistical ionization replacement, waveform visualization, and future six-station/geometry studies. No sealed events are analyzed by this document.

## 1. Objective and distinctions

The scientific goal is a reliable and computationally affordable response model for the six NA60+ muon tracking stations, supporting studies of strip charge, position/timing reconstruction, double-hit separation, acceptance, and geometry/operating-point optimization. A central requirement is that geometry, gas, voltage, readout, and electronics can change **without rewriting the simulation architecture**. Physics-dependent tables must be regenerated when their validity domains change.

There are **four different chains**; they must not be confused:

1. **Microscopic archive:** Geant4 muon gas segment → Heed ionization → Garfield++ microscopic electron transport and avalanche → positive-ion birth records.
2. **Detailed cathode reference S0:** archived ion births → detailed ion transport in the specified field plus electrode weighting-potential response → cathode U/V strip current (plus specified prompt electron term).
3. **K2A validation:** the **same** microscopic birth sample → compact cloud moments → compiled K2A kernels → U/V strip current. Comparison 3 versus 2 tests the *cathode-response approximation*, not avalanche replacement.
4. **Fully accelerated proposal:** Geant4 gas segment → Poisson cluster model and empirical electron multiplicity/offsets → primary-outcome LUT → compact moments → K2A → electronics/digitization (future integration).

A favorable K2A-versus-S0 result is **not** a validation of the primary LUT, the fast Heed replacement, the absolute response of the physical chamber, or the final VMM readout.

## 2. Reference detector configuration: numerically simulated versus as built

The current **numerical** 2100 V reference uses:

| Input | Value / assumption | Why it matters |
|---|---|---|
| Anodes | Nine-wire local analytic patch; 3 mm pitch; 30 µm wire diameter (radius 15 µm) | Garfield field, start-wire/cloud assignment |
| Cathodes | Nominal planes at v = ±3 mm; 6 mm gap | Heed gas cut, electric field, drift |
| Field wires | None in the chosen numerical model | Electric-field solution |
| Anode HV | 2100 V | Gain, drift time, avalanche spatial distribution |
| Gas | Ar/CO₂ = 70/30, 293.15 K, 760 Torr | Ionization, gas transport |
| Penning transfer | Ar transfer probability r = 0.57 | Avalanche multiplication |
| Magnetic field | B = 0 | Drift and trajectories |
| U/V cathode strips | Ideal contiguous pitch 1.7 mm; opposite stereo slopes ±0.1 | Weighting field and readout coordinates |
| K2A readout window | ±5 strips relative to recentered strip, 10 ns bins, 7000 ns | Response domain and waveform sampling |
| Front-end in PI plots | CR–RC³ **stand-in**, not measured VMM response | Shaped peak interpretation |

**Important:** the committed signal-campaign note explicitly warns that this numerical field model is **not identical** to the documented as-built Prototype-3 (4 mm pitch, asymmetric 2+4 mm gaps and 1800 V). Never call the 2100 V calculation an experimentally validated replica of that hardware.

Within the station mapping, station 0 has a 1.5 mm anode-lattice phase while stations 1–5 have 0 mm phase in this nominal pitch convention. The physical/global anode identifier, Garfield patch wire, and U/V strip identifiers are different coordinate systems.

Sources: [2100 V campaign note](../SIGNAL40_2100V_CAMPAIGN_20261122.md), [archive description](../README.md), [geometry-study design](../geometry-study/GEOMETRY_STUDY_DESIGN.md).

## 3. Geant4 sampling and primary ionization

**Latest PI energy-loss comparison procedure:** [PI_LANDAU_MATCH_20261202.md](PI_LANDAU_MATCH_20261202.md) documents the already-committed frozen 1000-crossing source CSV and exact Geant4-to-Garfield event matching, with no new ROOT scan or physics execution.

**Dataset source-of-truth:** see [GEANT4_2M_DATASET_INDEX.md](GEANT4_2M_DATASET_INDEX.md) for exact WSL paths, previously verified 120 native exports, the already exported edep_eV column, and the existing deterministic selector. No ROOT schema rediscovery is necessary for the initial PI histogram.

A large Geant4 production was described by the researcher as approximately **2×10^6 generated parents per channel** for the J/ψ, φ, and ω channels. The exact ROOT-file paths, event filters, number of *accepted gas crossings*, and generator weights must be recorded from the original campaign manifest: 6 million generated parents are **not** 6 million usable MWPC crossings.

**Local campaign locations recorded in an earlier WSL session (not inspected in this documentation pass):** the modern 2-million-parent campaign was reported under **~/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_geant4_2m_parent_campaign_v1/**, with chunk files such as **jpsi/chunk0040/MCKine.root**. Related exports were reported at **pi_six_geometry_2m_native_exports_v1/**, with separate hit-validation and timing run directories. Before the PI energy-loss plot, verify these paths and inspect the actual ROOT tree names, gas-hit energy-loss branch, status and matching crossing identifiers. The earlier 200,000-parent-per-channel geometry campaign is a *different dataset* and must not be silently substituted.

The per-crossing metadata exported into the microscopic archive includes gas-entry/exit coordinates, station/detector/channel, momentum, track direction, gas path length, and an energy-deposition field (edep_eV). Comparing the simulated dE/dx or gas E_dep with downstream signals requires a **well-defined crossing selection**, common path-length convention, and treatment of secondary-electron energy escape. Geant4's locally deposited energy is not automatically equal to Heed's collision-energy transfer.

In the microscopic reference, TrackHeed produces clusters and electrons for the actual Geant4 muon segment and momentum. The frozen generator:

- initializes the Heed source in an ionizable, wire-free gas volume;
- keeps clusters in the accepted Geant4 chord window, including those that yield zero kept electrons;
- discards electrons outside the cathode planes (|v| ≥ 3 mm);
- passes each retained electron's position and creation time to the microscopic Garfield++ avalanche, using 0.1 eV isotropic starts (as specified in the source);
- derives a deterministic Garfield seed from the event seed and primary index.

Heed's **cluster count at fixed length and momentum** is approximately Poisson, while cluster electron multiplicity is heavy-tailed. The electron count per crossing and the deposited-energy distribution can be Landau-like, but **a Landau fit to a primary-electron histogram is not a measurement of dE/dx**.

The statistical ionization substitute is implemented in [ionization.py](ionization.py):

\[
N_{\mathrm{cl}}\sim\operatorname{Poisson}(\lambda(\beta\gamma)L), \qquad
n_{\mathrm{cluster}}\sim P_{\mathrm{train}}(n_{\mathrm{original}}).
\]

Clusters are placed along the gas chord. Electron offsets come from whole, fully kept training clusters of matching size when available; documented size-fallbacks are used otherwise. The final |v| < 3 mm cut follows the frozen generation convention. The model fits λ by βγ bins from **training events only**, but its electron-size law is currently pooled across the sample. The model must be validated for muon momentum and, especially, for different hadronic particle species.

Source: [ionization.py](ionization.py), [frozen microscopic generator](../../../mwpc-avalanche/phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx).

## 4. Microscopic avalanche and archived ion births

Each retained Heed electron undergoes Garfield++ microscopic electron transport, attachment and avalanche multiplication in the actual simulated wire field. The frozen reference disables Garfield's artificial avalanche-size limit. Its stored outcomes include the true ion-birth count and collected-electron endpoints, including zero-ion outcomes.

The weighted **K256** ion archive is a *uniform reservoir sample without replacement* per primary, not an imposed gain cap. If a primary produced N exact positive-ion births, it stores n = min(N,256) sampled births. Each stored birth has

\[
p_{\mathrm{incl}}=n/N,\qquad w_{\mathrm{inv}}=N/n
\]

for N>0. Weighted moment sums can therefore estimate the complete ion-birth distribution; total ion count N is retained exactly. The reservoir sampling uses an independent random-number stream, so it should not change microscopic Garfield outcomes. Check exact census and source hashes before any physics comparison.

Archive units and frames: ion positions are stored in Garfield's local (u_patch, v_absolute, w_relative) coordinates in **cm**, birth times in **ns**; outputs generally use mm, µm, ns and fC. The local nine-anode patch is translated into chamber coordinates for the strip calculation. Ion-birth positions/times describe the formation of charge near the wire, **not the subsequent µs-scale ion drift**.

The archive reader enforces an exact primary census and refuses events with failed primaries. A 2026-11-30 read-only scan reported 980 non-sealed slots, 51,623 primaries, and two starts inside a 15 µm anode; the original archive had three unusable slots for distinct causes. This is a measured **selection/geometry issue** and must remain in the provenance. The 20 sealed slots are excluded before reading event content.

Sources: [archive format](../README.md), [CathodeIonArchive.hh](../CathodeIonArchive.hh), [Plane2100Archive.hh](../Plane2100Archive.hh), [anode_scan.py](anode_scan.py).

## 5. Compact ion-cloud moments (the interface)

A cloud is identified by **(Heed primary index, collecting anode wire)**, with wire assignment

\[
k=\mathrm{rint}(u_{\mathrm{patch,mm}}/3).
\]

A primary may create **zero, one, or several clouds**. Each cloud has total charge \(Q=\sum_i w_i e\), a time, an effective radius, longitudinal coordinates, and angular moments. The exact schema is

primary, wire, t_ns, t_rms_ns, N_fC, r_eff_um, D_U_mm, D_V_mm, C1, S1, C2, S2, A, min_clearance_um, base_U, base_V, t_raw_rms_ns, rows.

The weighted quantities include

\[
r_{\mathrm{eff}}=\exp\left(\frac{\sum_i w_i\log r_i}{\sum_i w_i}\right),
\quad
C_n=\langle\cos n\theta\rangle_w,\quad
S_n=\langle\sin n\theta\rangle_w,\quad
A=\langle\operatorname{sign}(\sin\theta)\rangle_w.
\]

Thus the "effective radius" is a **geometric weighted mean radius**, not an RMS cloud width. The raw RMS creation-time spread is stored separately as t_raw_rms_ns.

The **T1** convention collapses all birth times of each primary to that primary's weighted mean ion-birth time. Accordingly t_rms_ns of the T1-collapsed cloud is nominally zero while t_raw_rms_ns preserves its microscopic formation-time dispersion. Do not confuse the ps-scale birth spread with the ns-scale electron drift delay or the µs-scale ion signal.

The two longitudinal strip coordinates, D_U and D_V, incorporate the physical w position, stereo slope, patch shift, strip pitch and the event's base strip indices. They are not interchangeable with primary start coordinates.

Production integration: [k2a-inline/MomentAccumulator.hh](../k2a-inline/MomentAccumulator.hh) accumulates moments directly from **full** Garfield ion-creation callbacks in memory, avoiding ROOT/CSV intermediates. Offline [BirthMoments.hh](../spatial-ablation/BirthMoments.hh) constructs the comparable moments from K256 archive births, and [PrimaryRecords.hh](PrimaryRecords.hh) additionally relates each avalanche to its initial electron.

This in-memory interface is essential for later geometry scans: the physics generator and readout evaluator should share a structured event rather than exchange ad hoc files.

## 6. Detailed S0 and the K2A cathode-response model

**S0** denotes the detailed reference signal from the selected birth population, ion trajectories and the chamber's strip weighting potential. The response follows Shockley–Ramo:

\[
i_s(t)=-q\,\mathbf{v}(t)\cdot\mathbf{E}_{w,s}(\mathbf{x}(t)),
\qquad
\Delta Q_s=-q[\phi_{w,s}(\mathbf{x}_f)-\phi_{w,s}(\mathbf{x}_i)]
\]

with the sign depending on the current convention. The slow motion of positive ions away from the anode explains the rapid early current and long signal tail. A Fourier/spectral strip-weighting reference and detailed ion paths are used in the S-ladder rather than assuming a universal cylindrical-counter charge fraction.

To accelerate the response, a single-ion **Green table** is tabulated against collecting wire, radius, birth azimuth, longitudinal strip offset D, side and elapsed time. The **K2A** approximation replaces the full azimuthal distribution within each cloud by \(C_1,S_1,C_2,S_2\) plus the hemisphere asymmetry \(A\). Its waveform is a linear sum of precomputed basis kernels. Schematically,

\[
I_s(t)=\sum_{\mathrm{clouds}\ c}Q_c\{
K_{0,c}+C_{1,c}K_{c1,c}+S_{1,c}K_{s1,c}
+C_{2,c}K_{c2,c}+S_{2,c}K_{s2,c}
+\beta_c K_{A,c}\}(t-t_c).
\]

The coefficient β is chosen to restore the actual hemisphere asymmetry while retaining the first two harmonics. The omitted higher angular modes and effective-radius compression are approximation errors to be quantified relative to S0.

The frozen kernel **r14t72edge5** consists of numeric kernel arrays and metadata, identified by SHA256 of their component files and carrying transport/weighting identities. The compiled [K2AStripEvaluator.hh](../k2a-inline/K2AStripEvaluator.hh) reads it **once per process**, interpolates radius and strip offset, recenters cloud groups by primary to absolute strip labels, and accumulates per-strip U and V waveforms. It also includes the documented approximate prompt-electron step at the primary's T1 birth time. Typical configured output: 10 ns bins through 7 µs, ±5 strips around each recentered group.

The current evaluator is strict: if **any cloud is outside its wire/radius/D/time domain**, it returns an event-level blocking status instead of clipping or silently dropping the cloud. This is valid for strict scientific benchmarking but limits production coverage.

Sources: [S-ladder formulation](../spatial-ablation/README.md), [s_kernel.py](../spatial-ablation/s_kernel.py), [compiled K2A interface](../k2a-inline/README.md), [K2AStripEvaluator.hh](../k2a-inline/K2AStripEvaluator.hh), [frozen criteria](../k2a-campaign/sealed/SEALED_ACCEPTANCE_CRITERIA.md).

## 7. Primary avalanche LUT

The primary LUT substitutes a **complete archived avalanche outcome**, conditional on the initial electron's position, for a fresh microscopic Garfield++ run. Each outcome contains (i) zero/survival, (ii) collecting wire relative to start, (iii) longitudinal displacement and drift delay, (iv) charge, effective radius and angular moments, and (v) possibly several clouds. Sampling the full record preserves the **joint** avalanche-observable correlations.

Offline extraction [primary_lut_extract.cc](primary_lut_extract.cc) writes event-level primary records, exact-equivalence K2A moments, frame and Geant4 metadata. [identity_check.py](identity_check.py) requires complete matching to the known preflight inventory and byte-identical extracted moments. Oracle generation must recreate every source event's moments without substituting any sampled outcomes.

The main LUT grid is **0.1 mm × 0.2 mm** in the initial displacement from the nearest anode and v. By default positions are folded across u and v symmetry planes, with the corresponding sign changes in angular observables and relative wire index. This yields 15×15 folded cells; no-fold is a useful symmetry test. Sparse pools expand to neighboring cells until they reach the specified minimum record count. An optional **k-nearest-neighbor** selector uses the actual folded start point and chooses uniformly among k nearby full records, including across cell boundaries.

Additional dedicated 2100 V Garfield simulations were produced with a seeded copy of the frozen generator that changes **only the source of initial electrons**, not gas, field, Penning physics or avalanche algorithm. It places starts approximately uniformly in folded cells with random quadrants, w=t=0 and a deterministic seed sequence. A copy-difference verifier checks this separation. Failed starts inside the anode were excluded, original attempts retained, and repair index/seed remappings journaled.

**Researcher-reported numbers (not independently regenerated here):**
- 186 completed extra-electron chunks; **185,825 valid additional electron starts**, after removal of 11 invalid inside-wire starts.
- The augmented **LUT2** comprised **224,989** records, with median own-record coverage rising from 164 to about 1000 per cell (minimum 77 to 989) and zero pooled cells.
- Same outer train/held-out generator-event split as LUT1, with **202 development held-out events**; extras were added to training only; oracle identity passed.
- Cell-draw LUT2 worsened the *event-averaged* same-Heed-cluster delay-difference RMS relative to microscopic truth (3.772 ns versus 3.245 ns), although cloud-level univariate KS flags disappeared. This points to positional conditioning/correlations, not a reason to discard the archived microphysics.
- Reported cloud \(r_{\rm eff}\) spread: about 6.72 µm for LUT2 versus 3.80 µm in microscopic truth; charge-weighted tail relevance and cause are not yet resolved.
- Event-level asymmetry differences are suggestive in paired comparisons but should be analyzed via the joint charge–A correlation, not by comparing plain per-cloud A means alone.

The kNN option, a **training-derived inner validation split**, tune-k, validate-knn and diagnose commands already exist in the repository. Their real-data reports and the selected k must be retrieved before asserting that the LUT problems have been fixed. The 202 events have been inspected repeatedly and should be called a **development** holdout rather than a fresh final test.

Sources: [primary LUT README](README.md), [PrimaryRecords.hh](PrimaryRecords.hh), [extra_electrons.py](extra_electrons.py), [check_seeded_generator_diff.py](check_seeded_generator_diff.py), [primary_lut.py](primary_lut.py).

## 8. K2A domain coverage, validation sample separation and signal plots

**Input-source distinction:** the 1000 Geant4 muons used for this microscopic 2100 V archive were selected from a separate earlier 30k-source frozen wire-truth dataset, according to p3_wiretruth_1000_selection.json. The 2M/channel Geant4 campaign is another larger population, not the exact parent campaign of these 1000 Garfield events. See [PI_LANDAU_MATCH_20261202.md](PI_LANDAU_MATCH_20261202.md) for the exact matching procedure; ROOT/ATLAS-style output is now preferred over the legacy HTML viewer.



Do not merge these populations:

- **192-event frozen K2A validation statistics:** the pre-existing S0-versus-K2A signal-stage result. Its criteria and numerical claims must be quoted from the actual frozen report and original slide; this notebook does not recompute them.
- **20 sealed φ/ω slots:** separate, never to be inspected for model selection; criteria were frozen independently beforehand.
- **202-event primary-LUT development holdout:** separate generator-event-grouped comparison, previously inspected many times.
- **977 non-sealed microscopic events in the PI mip-chain study:** 929 were usable by K2A; 46 were blocked by radial-grid domain, two by unsupported anode. These 929 form a *selected* subset.
- **185,825 extra seeded electrons:** additional training statistics, not independent Geant4 muons and not a validation population.

For the PI plots, the 929 K2A-usable sample gave approximately 48.82 primary electrons per muon (Landau-like fitted MPV 26.65), 281.6 fC mean avalanche ion charge (fitted MPV 148.6 fC), 16.8% zero-ion primary outcomes and mean gain 35,959 ions per primary including zeros (43,232 conditional on nonzero). The positive gain distribution was summarized by a moment-fit Pólya θ ≈ 0.334. At 100 ns nominal CR–RC³ shaping, the summed-plane peak's fitted MPV was about **17.2 fC-equivalent**, not 17.2 fC of initial avalanche charge.

**fC-equivalent definition:** the stand-in filter is normalized so that an **instantaneous input charge of 1 fC** produces a peak of 1 fC-equivalent. A slow real current carrying e.g. hundreds of fC induces a smaller peak in this normalization, dependent on shaping time. It is **not** collected charge, absolute VMM voltage, threshold, or electronics calibration.

The PI's 30–40% expectation depends on the integration window and which cathodes are summed. For these K2A results, the **ion-induced** charge at 100 ns was about 10.6% of avalanche-ion charge per plane (21.2% for U+V); at 500 ns about 18.4% per plane (36.8% for U+V); and at 7 µs about 29.5% per plane (58.5% U+V). These are **finite-window induced-charge ratios**, not physical charge-collection efficiencies.

The 48 blocked muons are **not random**: prior inspection of the supplied event-level CSV found mean ion charge ~736.6 fC for blocked versus ~281.6 fC for usable; the all-event mean was ~304.0 fC. Thus the K2A-domain selection suppresses the upper tail of the displayed strip-response distributions. Full-population primary gain distributions and K2A-usable-only signal distributions must be explicitly distinguished.

The PI's intended "Landau propagation" sanity check should juxtapose **the Geant4 gas-energy-deposition histogram**, Heed primary counts, microscopic avalanche charge and induced strip response **for compatible event selections**. A heavy tail remaining visible downstream is expected, but identical fitted Landau parameters are not a necessary physical prediction: the cascade includes compound primary statistics, gain fluctuations, finite-strip weighting, shaping and K2A-domain selection.

Sources: [primary_lut.py mip-chain implementation](primary_lut.py), user-provided **mip_chain.json**, **mip_events.csv**, **electron_gain.csv**, and plots, [frozen K2A criteria](../k2a-campaign/sealed/SEALED_ACCEPTANCE_CRITERIA.md).

## 9. Six-station performance: measured quantities versus projections

The existing benchmark times Poisson/empirical primary generation, LUT-to-moments, and compiled K2A separately; K2A reports warm evaluation, cold first evaluation, kernel verification/loading and process wall time. **A production process should load each valid LUT/kernel once**, avoiding a subprocess and CSV per muon.

From the researcher's observed benchmark (one-station, usable subset):

| Fast draw | Usable tested stations | Median per station | Bootstrap/resampled six identical stations, median | Simulated six-station p10–p90 |
|---|---:|---:|---:|---:|
| Cell | 95 | 5.357 ms | 34.648 ms | 28.132–89.237 ms |
| kNN k=20 | 97 | 6.130 ms | 41.119 ms | 33.423–90.457 ms |

**Crucial:** six-station times are a **Monte Carlo resampling of measured one-station costs**, not actual timings of six detector stations. The station populations and detector workloads may differ; these figures omit upstream Geant4 and downstream electronics, and use only model-domain-accepted events. Earlier ratios comparing Garfield to fast-chain work mixed different machines; they should not be presented as one-machine production throughput measurements.

For reproducibility, record original bench_events.csv, bench.json, commit, host CPU/RAM, compiler/Python versions, evaluation flags, cached-kernel policy, chosen k, number of events and selection statuses. A benchmark on the final intended machine and an in-memory six-station implementation is required for a reliable production estimate.

## 10. Validation gates and statistical hygiene

1. **Archive integrity:** fixed source hashes; non-sealed inventory; ion-count census; K256 inclusion weights; unsuccessful primary/outside-gas diagnostics.
2. **Extractor identity:** every expected non-sealed archive event accounted for; no missing moments; extracted moments byte-identical to prior K2A reference.
3. **LUT oracle:** one-for-one exact reproduction when replaying extracted outcomes; this checks code/interface, **not** predictive accuracy.
4. **No leakage:** outer split by Geant4 **generator event**, not archive slot. Extra seeded electrons only in training; ionization distribution fitted only on training archive Heed.
5. **Sampler selection:** select k or other hyperparameters using a separate **inner split of training generator events**. Repeatedly viewed 202-event holdout is now developmental.
6. **Physics validation of LUT alone:** real archived Heed starts → LUT → moments versus real Garfield moments, including means, tails, paired residuals, charge–angular correlations, same-cluster timing and multiwire outcomes. Keep K2A off at this stage.
7. **Ionization replacement:** independently compare cluster rate versus βγ, multiplicity, primary count, rare tail and electron gas-cut effects. The earlier fast-point chain produced ~50.1 kept electrons per event versus ~56.97 true, an unresolved ~12% deficit.
8. **K2A against S0:** identical microscopic input births, no domain clipping, no change to frozen acceptance criteria. The frozen 192-event result remains historical; new wide-domain proposals need **new versioned criteria and validation** on non-sealed data.
9. **End-to-end:** only after the upstream differences are understood, compare signal charge, U/V ratio, hit multiplicities, timing, leading-strip identity, centroid and eventually electronics/threshold hits.

**Do not use p-values alone** to declare physical equivalence. Report sizes of effects, uncertainty at the **generator-event grouping level**, number of events, diagnostic multiple comparisons, and physically relevant charge-weighted errors. Most importantly, interpret blocked events as **model-domain failures**, not as detector inefficiency.

## 11. Outstanding limitations and next research programme

**K2A extension (high priority):**
- The existing frozen model refuses an entire event for one out-of-domain cloud. Investigate a **new versioned, audited negligible-charge rule**, with a bound on the omitted *waveform and hit-level* contribution, not simply on total charge.
- Generalize absolute-strip response for **arbitrary interior wires and many clouds**, preserving the correct local field and weighting geometry. A test translation of K0 was accurate, but angular/hemisphere KA had early-time differences of roughly 7–16%; an unvalidated translation of KA is unacceptable.
- Stress-test multiwire high-angle tracks, large ionization, boundary positions and high occupancy against S0 on **non-sealed** examples. A large angle alone does not justify linearity outside the validated ion space-charge regime.
- Preserve all numerical failure and input-domain diagnostics. Fringe and physical chamber edges can be a separately documented future domain.

**Primary LUT and ionization:**
- Evaluate existing kNN and diagnose reports before generating fresh avalanches.
- Quantify position-conditioned delay versus stochastic residual, same-Heed-cluster timing and kNN record reuse.
- Analyze joint charge–asymmetry and effective-radius tail conditionally on start position, cloud charge and multiplicity; **do not clip the tail silently**.
- Test records-per-cell sensitivity by **subsampling existing** extra records (e.g. 100/250/500/1000), with matched inner training validation; a new expensive campaign is only justified by demonstrated phase-space holes.
- Independently fix the unresolved empirical Heed retained-electron deficit; do not retune the avalanche LUT to compensate for an upstream error.
- Hadrons require a new validated primary-ionization domain; possible high local ionization and space charge limit the independent-avalanche assumption.

**Readout and experimental validation:**
- The frozen K2A kernel covers **finite 7 µs** output, not the full eventual ion drift.
- The CR–RC³ figures are a stand-in. Actual VMM transfer function, gain, noise, baseline recovery, thresholds and time-walk should be characterized separately.
- Ultimately compare to physical chamber measurements for absolute gain, gas-dependent ion mobility, charge partition, strip cross-talk, hit timing and spatial resolution.

## 12. Configuration dependency and future geometry scans

Use an explicit versioned detector configuration, an input-data manifest, immutable model/table IDs and automated compatibility checks. Define at least:

- Geant4 geometry and gas-chord selection; primary species/kinematics;
- Heed gas composition, thermodynamic state, ionization settings;
- Garfield anode pitch/radius, number of wires, gaps, voltage, field wires, gas, Penning and B;
- K2A ion transport/Green table, kernel basis/radial/wire/D/time coverage, U/V strip pitch and stereo angle;
- electronics response, time bins, thresholds and digitization.

**Dependency rules (current idealization):**

| Changed input | Must review / regenerate |
|---|---|
| Geant4 incident spectrum only | Usually rerun incident tracks and ionization; use existing avalanche LUT only if kinematic/start domain is covered |
| Primary particle species | Revalidate ionization law and high-dE/dx effects; same K2A may be usable within linear and geometry domain |
| Wire pitch/radius, gas gap, field wires, voltage, gas or B | Electric field, drift/avalanches and primary LUT; ion transport and Green/K2A may also change |
| Only ideal contiguous-strip stereo slope/pitch, all strips same DC potential | Recompute weighting and strip K2A, strip frame; in the idealized model ion transport can be reused, subject to explicit compatibility checks |
| Only electronics shaping/threshold | Recompute downstream electronics; no new Garfield or birth moments needed; pre-shaped kernels would need regeneration |
| More interior anodes, same periodic geometry | Validate extendibility/translation and domain support; do not assume angular-basis translation equivalence |
| Fringes/edges | Separate physical field/weighting treatment and validation |

The repository already contains [geometry-study/GEOMETRY_STUDY_DESIGN.md](../geometry-study/GEOMETRY_STUDY_DESIGN.md) and overlay configuration tooling, but that study is explicitly marked **paused**, with only synthetic tests for its alternative stereo geometry. Do not call those alternatives validated against real muons.

## 13. Interactive, read-only per-muon strip viewer

[na60_strip_dashboard.py](na60_strip_dashboard.py) reads existing K2A U/V output:

- replay/waveforms.csv — ion-induced current in fC/ns by absolute strip label;
- prompt/prompt_waveforms.csv — approximate prompt-electron current on matching time bins.

The viewer sums ion/electron components, integrates currents as \(Q_s(t)=\sum_{b\le t}I_{s,b}\Delta t\), shows individual major strips and full-plane sums, and animates U/V charge accumulation with a time slider. It creates a self-contained HTML using Plotly; it **does not** run K2A, Garfield, Geant4, or electronics. A synthetic-waveform smoke test passed; first evaluation against real stored K2A files is still to be confirmed.

On WSL, after a clean fast-forward pull, from repository root:

~~~bash
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
python3 -c "import numpy, pandas, plotly"
python3 "$P/na60_strip_dashboard.py" \
  --runs-root "$HOME/na6p/primary_lut_2100_runs" \
  --event muon_0587 \
  --out "$HOME/na6p/primary_lut_2100_runs/strip_dashboard_muon_0587.html"
explorer.exe "$(wslpath -w "$HOME/na6p/primary_lut_2100_runs/strip_dashboard_muon_0587.html")"
~~~

For an explicit event evaluation, use **--eval-dir /absolute/path/to/existing/k2a/muon_NNNN**. The output HTML must be outside the source evaluation tree and must not preexist.

## 14. Provenance files to archive for the MSc thesis

Save a read-only snapshot or checksummed copy of:

- this methods note, repository URL, exact checkout commit, source tree and compiler/environment versions;
- Geant4 generator/ROOT manifest (2×10⁶ per channel claim to verify), acceptance selection, event weights and edep branch definition;
- K256 archive inventory, SHA256SUMS, selection CSV and non-sealed exclusion list (do not open sealed content);
- K2A kernel_id, transport_id, weighting_id, full axes.json, frozen acceptance-criteria hash and 192-event result location;
- LUT1/LUT2 lut.json, coverage.csv, training and development event lists, ionization.npz and source archive/extras input hashes;
- identity/oracle gates, ionization, validate, validate-fast, tune-k, validate-knn and diagnose reports;
- benchmark **bench_events.csv** and **bench.json**, host information, cache/load modes;
- PI figures, **mip_chain.json**, **mip_events.csv**, gain data, and K2A input/outputs for example muons;
- eventual S0-versus-K2A high-angle/large-cloud stress validation and separately versioned expanded-domain criteria.

Do not save only plots: the statistical population, software version, units, selection and original numeric data are needed for reproducibility.

## 14a. Follow-up implementation on 2026-12-02: 10k, batch K2A, and numerical diagnostics

The original 2M-parent-per-channel Geant4 production includes a manifest-verified 10k-per-channel **eligible gas crossing** selection. The earlier 10k genuine Heed+Garfield++ run was **1800 V**, not 2100 V, and cannot be used as a reference for the present 2100 V ion-birth LUT or kernel.

A new **preliminary fast-model**, versioned and separate from the 929-muon microscopic 2100 V truth, has been prepared in source code:

- [fast10k_prepare.py](fast10k_prepare.py) transforms the frozen 10k Geant4 selection into Poisson+empirical Heed primaries and complete 2100 V LUT avalanche outcomes. It reconstructs the frozen wire-phase and U/V strip frame and writes moment CSVs plus event/crossing ID provenance. It refuses an unpassed LUT oracle.
- [fast10k_frame_gate.py](fast10k_frame_gate.py) compares its geometry mapping with the original 2100 V nonsealed archived event+frame files, including collecting-anode patch shift and strip-base integer rounding.
- [k2a_batch_100ns.cc](k2a_batch_100ns.cc) evaluates existing K2A with the same frozen kernel **loaded once** and a shortened 150 ns waveform, reporting the first 100 ns of U/V ion charge, strict numerical-domain flags and blocked charge. No new kernel or response physics is implemented by this acceleration.
- [k2a_batch_gate.py](k2a_batch_gate.py) validates the new batch output against original 7 µs K2A outputs on a named nonsealed set, in U/V charge and accepted/blocked status, before any large-sample use.
- [fast10k_report.py](fast10k_report.py) records numerical population selection, charge/primary/cloud census, mean/RMS and blocked reasons.
- [pi_fast10k_root.C](pi_fast10k_root.C) creates the mean-scaled Geant4 versus fast-chain K2A ion-only U+V charge-at-100ns comparison in ROOT with a **preliminary prediction label**, PNG and ROOT histograms only.
- [k2a_domain_audit.py](k2a_domain_audit.py) identifies actual wire/radial blocking clouds from unchanged nonsealed 2100 V moments; their charge and multiplicity are diagnosed without clipping or rescuing events.
- [lut_subsample_audit.py](lut_subsample_audit.py) resamples existing LUT2 training *primary records*, not independent clouds, to quantify sampling precision at 100/250/500/1000 records per folded start cell. This does not validate microscopic predictive accuracy.

**Validation status updated 2026-12-02:** the geometry/frame mapping passed 977/977 nonsealed microscopic events. The corrected 150 ns K2A batch computation passed strict first-100 ns parity against the original 7 µs K2A computation for 30 usable and 8 blocked nonsealed events; the maximum U/V charge difference was 1.4210854715202004e-13 fC. The LUT training-density audit, fast 100-muon pilot and full 10k model prediction remain pending and must not be treated as validated physics. No sealed event, frozen source, kernel, validation criteria or prior physics results have been changed.

Detailed run commands and gating rationale are at [FAST10K_2100V_PLAN.md](FAST10K_2100V_PLAN.md).

## 14b. K2A-v2 implementation checkpoint (2 December 2026; validation pending)

With LUT2 provisionally fixed and the 10,000-muon preliminary fast-model study complete (9,549 domain-accepted, 451 rejected), K2A development has moved into a NEW separate source component: [k2a-v2/README.md](../k2a-v2/README.md).

**Research v2a:** the new C++ [K2AV2.hh](../k2a-v2/K2AV2.hh) wraps the frozen original K2AStrip evaluator, retaining its kernels and numerical integration. Existing accepted events are returned with identical waveform data. A disabled-by-default **experimental radius-omission proposal** can selectively omit out-of-grid-radius clouds if all blocking reasons are radius-only, missing positive-ion birth charge / Qtotal <= 1e-5, and a conditional ideal-weighting-potential U+V integrated-charge bound 2Qmissing <= 0.01 fC. Original full-cloud primary U/V integer strip shifts are maintained; any altered computed strip shift rejects the proposal. Unsupported wires and all other out-of-domain clouds always reject it. The proposal is specifically labelled NOT PHYSICS VALIDATED. Neither near-threshold waveform timing nor per-strip current error is bounded by the integrated-charge criterion.

A standalone C++ regression test and nonsealed 977-event reference replay enforce bitwise original waveform identity on the v1-accepted sample, original blocking counts, and 100ns charge agreement with the archived 7us reference. **These new v2 tests have NOT YET been compiled/run in WSL at this checkpoint.** The complete independent original 38-event K2A short-window parity and 977-event frame/geometry gates remain passed.

**Research v2b:** [wire_inventory.py](../k2a-v2/wire_inventory.py) provides a read-only collecting-wire occupancy census on the original 977 nonsealed microscopic and the completed 10,000 preliminary fast muons. Source-level capability already supports multiple cloud groups and an arbitrary kernel wire axis, so full-event generalization requires physically validated wider **S0/Green** kernels, not new particle-specific summation loops. The local nine-wire patch is not automatically equivalent to an infinite periodic chamber. Wires ±2, ±3 and an extended radius grid require fresh independent S0 tests, including angular KA closure, individual-strip U/V waveforms, charge sharing, timing/threshold, and inclined/multiple-anode events before production approval.

The existing K2A-v1 accepted/blocked counts and exact 2100V LUT remain frozen; the new versions are deliberately separate and nonoverwriting.

## 14c. K2A-v2a replay PASSED and physical K2A-v2b seven-wire development started

**User-run WSL results, 2 December 2026:** the separate K2A-v2a C++ tests and the complete 977-event read-only replay PASSED. All 929 originally domain-usable nonsealed muon events retained their exact original signals, with maximum first-100ns U/V charge difference of **2.27374e-13 fC**. With the default fail-closed policy 48 events remained blocked. With explicitly enabled, unvalidated radius-only omission criteria (out-of-grid charge fraction ≤1e-5 and conditional two-plane integrated-charge bound ≤0.01 fC), **46 events passed the experimental proposal**, zero computed integer U/V strip-shift changes occurred and **two events with substantive out-of-kernel anode charge remained blocked**. These 46 are not established S0-validated detector predictions; the original 929/977 production acceptance remains in force.

A new read-only wire census of *existing* 977 original microscopic and 10,000 J/ψ fast-model muons found **2 microscopic and 29 fast events with any collecting wire outside ±1, none outside ±3**. Wire-cloud occurrence counts for the fast source: -2:130, -1:27042, 0:377496, +1:24911, +2:4877, +3:1365. This is a muon-specific sample; not a general high-angle hadron/multi-track domain bound. The original radius grid (15.0001–135.246 um) excluded 48 microscopic and 449 fast-model cloud rows, with cloud-level counts distinct from blocked-event counts.

**K2A-v2b implementation stage:** the code now contains [v2b_grid_plan.py](../k2a-v2/v2b_grid_plan.py), [run_v2b.sh](../k2a-v2/run_v2b.sh), [v2b_kernel_audit.py](../k2a-v2/v2b_kernel_audit.py), and [v2b_waveform_compare.py](../k2a-v2/v2b_waveform_compare.py). Source committed, not yet WSL-run as of this checkpoint. The new procedure plans −3..+3 wires and expanded physical radial nodes using the existing 977, 10k and prepared nonsealed S0 true-ion starts while **preserving all original r/D/theta/tau kernel axes** for overlap regression. After a reviewed memory/disk plan, the existing frozen P3 single-ion RKF transport generator and spectral weighting LUT will create a separate seven-wire Green table. Every old K2A basis row on its exact original wire/radius nodes must reproduce the old kernel within a stated numerical tolerance. The full individual-ion Green response is then tested for closure against an independent S0 replay, before comparing the seven-wire K2A harmonic/moment response versus the same S0 (signed per-strip U/V waveform, 100/500ns charge and spatial charge sharing). Shaped thresholds and timing, additional incident angles and strong-ionization effects remain later gates. This is a **physics implementation and test pathway**, not a claim that a new general kernel already passed S0.

Exact reproducibility commands, fail-closed source/geometry requirements and standalone runner status appear in [k2a-v2/README.md](../k2a-v2/README.md).

## 14d. Seven-wire K2A completed 10k domain census; real-ion outlier S0 gate designed

**Actual WSL runs, 2 December 2026:** The new 2100 V ±3-wire, 23-radial-node Green/K2A kernel has a **0–7000ns S0 prefix comparison** on five nonsealed development muons. Ion-by-ion Green versus S0 had maximum relative waveform L2 0.00304344 and maximum plane-integrated 100ns charge error 0.012605 fC. Cloud-moment K2A versus S0 had maximum relative waveform L2 0.00530723 and maximum 100ns charge error 0.148925 fC; maximum 100ns relative plane-charge error 0.2268%, maximum 500ns error 0.03859%, centroid displacement 4.6714e-05 strip units, **zero** leading-strip changes. **All five tested references had 0 ion births outside the old three-wire/14-radius physical domain.** Therefore these accuracies do not establish new-domain physics correctness.

The new physical seven-wire kernel was then run on the EXACT unchanged 977 archived nonsealed and 10,000 preliminary fast-model muons, with 150ns evaluated and charge integrated 0–100ns. Numerically accepted **977/977** (vs frozen 929/977) and **10,000/10,000** (vs 9,549/10,000). Original accepted event charge is preserved to max 2.6118e-08 fC (U+V, 977) and 5.11432e-08 fC (U+V, 10k); new coverage is 46/422 radius-only, 2/21 wire-only, plus 8 mixed fast cases. Of the 46 previous experimental tiny-radius omission proposals, all 46 now have a full seven-wire K2A signal; the first-100ns U+V differences (new full minus omission) had mean +1.87122e-06 fC and maximum +4.20912e-06 fC. This is **two numerical approximations**, not direct S0 validation. Previously accepted matched fast-muon evaluator runtimes: **2.2651ms original vs 2.3999ms new (5.95% slower)** on 9549 common events, but independent batch conditions, so an interleaved benchmark remains desirable. Fast sample uses empirical Heed/primary LUT2, not 10k new Garfield avalanches.

An independent physical **new-domain S0** source-based validation is now prepared in [k2a-v2/run_v2b_target_s0.sh](../k2a-v2/run_v2b_target_s0.sh), with two exact **nonsealed** 2100 V original archived wire-outlier muons: `muon_0599` and `muon_0664`. It reuses ROOT avalanche ion-birth records and the frozen full RKF ion transport / weighting replay; no new Garfield avalanches or sealed holdout access. It keeps `S0_raw` with original microscopic ion timing separate from `S0_cloud` (same ion spatial paths and charges, aligned to original K2A **per (primary,wire)** cloud birth time), preventing temporal collapse from being misinterpreted as a spatial approximation error. It checks exact original ion-cloud moments and full individual-ion new-grid coverage before computing G closure; if an individual ion lies outside the new Green grid, no G extrapolation is attempted. **This targeted source code has NOT YET been run.**

**Front-end basis:** 2025 `SPSC-P-373.pdf` §2.4.6 explicitly specifies a **64-channel VMM3a continuous threshold mode**, 10-bit shaped peak and 8-bit arrival time plus 12-bit clock stamp, 40MHz clock, ≈240ns channel dead time, four-deep channel FIFOs and ROC→MRU→DAQ aggregation. The August 2026 `New_chamber_design(1).pdf` memo favors **two-sided** MuTr strip readout at candidate width 1.7mm, but readout geometry/multiplex choices remain subject to discussion. The proposal **does not provide a final calibrated VMM transfer function, gain, noise or threshold**, so the current CR-RC³ shaping sensitivity is expressly provisional; no threshold efficiency is inferred. Detailed [electronics source contract](../k2a-v2/NA60_VMM3A_READOUT_CONTRACT_20261202.md).

## 15. Possible thesis-methods wording (requires results citations)

> Charged-particle crossings of the chamber gas were obtained from the Geant4 detector simulation. Primary ionization was generated with TrackHeed, while the subsequent transport and multiplication of individual electrons were simulated with Garfield++ in an analytic multi-wire electric field. The simulation recorded both the exact number of positive-ion creation events and a reproducibly weighted subset of their positions and times. The ion births associated with each initial electron and collecting anode were compressed into charge, timing, position and angular moments. This representation provided a common interface between the microscopic avalanche simulation and a precomputed cathode-response model.
>
> The accelerated cathode-response model (K2A) evaluates the induced U/V strip currents by applying a compact angular-moment expansion to precomputed ion-response kernels. It was assessed against the detailed S0 ion-transport and weighting-potential calculation using matched microscopic inputs. Independently, an empirical primary-electron lookup table was constructed from archived Garfield++ outcomes and additional single-electron runs. The table predicts a complete joint avalanche outcome conditional on the primary electron's starting position, and therefore preserves correlations among gain, timing, collecting wire and spatial moments within each sampled record. A further statistical approximation generates Heed-like primary clusters and electron multiplicities from training-data distributions. Each approximation is assessed independently before testing the combined chain.
>
> These methods are developed for the specified numerical 2100 V chamber configuration. The approximation's domain, sampling uncertainty, numerical failure modes, and distinctions from the as-built detector and actual front-end electronics are recorded explicitly. Future geometry studies will reuse the same stage interfaces while regenerating only those physics and weighting tables invalidated by a change of configuration.

### Primary repository references

- [Primary-LUT method, commands and limitations](README.md)
- [Original signal-campaign scope and provenance](../SIGNAL40_2100V_CAMPAIGN_20261122.md)
- [Ion-birth archive and K256 scheme](../README.md)
- [K2A S-ladder derivation](../spatial-ablation/README.md)
- [In-memory moments and compiled readout](../k2a-inline/README.md)
- [Frozen model acceptance criteria](../k2a-campaign/sealed/SEALED_ACCEPTANCE_CRITERIA.md)
- [Separate geometry-study design and scope](../geometry-study/GEOMETRY_STUDY_DESIGN.md)

**Rule for thesis claims:** repository code proves **what was implemented**; named test reports prove **what passed**; real archive data prove **numerical simulation results**; and only comparison with measured detector data establishes **experimental agreement**. Never substitute one for another.
