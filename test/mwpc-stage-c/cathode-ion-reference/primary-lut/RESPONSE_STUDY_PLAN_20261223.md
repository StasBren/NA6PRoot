# Basic MWPC response study: inventory, feasibility and plan (2026-12-23)

Branch `dev/claude-mwpc-response-study-20261223` (from `dev/claude-cluster-shape-20261223`). Nothing merged, no
frozen branch, kernel, LUT or run touched. Configuration throughout: 2100 V, Ar/CO2 70:30, Heed → frozen LUT2 →
frozen central33 K2A (kernel id `44ffdfa7…`), 0–7 µs at 10 ns, no electronics/noise/threshold unless stated.

## 1. What the existing data contain (read from the runs, not assumed)

| Run | Content | Per crossing |
|---|---|---|
| `strip_incidence_v2/native` | 35,806 Geant4 muon crossings (35,802 accepted by K2A), real angle/position/momentum mix | truth (`extract/*.event.json`, `*.frame.json`: entry/exit points, angles, momentum), Heed primaries and clusters (`heed/primaries.csv`, `heed/clusters.csv`: electrons and energy transfer per cluster → delta electrons), avalanche clouds (`moments/*.moments.csv`: anode, charge `N_fC`, hemisphere asymmetry `A`), strip currents (`run/waveforms.f32`: **ion and prompt-electron currents stored separately**, per strip, 10 ns bins, 0–7 µs) |
| `strip_incidence_v2/scan` | 9,450 controlled 10 GeV/c muons: \|θw\| ∈ {0,5,10,15,20,30,45}° × θu ∈ {0,±5,±10,±20,±30}°, 150 per point, d uniform in the wire cell, w uniform in the strip pitch | same files |
| `vmm3a_replay_v1`, `vmm3a_performance_v1` | VMM3a replay of the **977 microscopic (Garfield++) muons** with K2A | a different sample from the fast-chain runs above |

Cloud asymmetry `A` = charge-weighted ⟨sign sin θ⟩ around the anode, +1 = upper (U) side (k2a presentation
sources); fraction of avalanche charge above the anode plane = Σ N (1 + A)/2 / Σ N.

## 2. Feasibility, study by study

| Study | Data | Status |
|---|---|---|
| 1 Individual muons | scan (controlled classes) + native (unusual event) | **existing data** — `mwpc_response.py study1` |
| 3 Strips needed | native, paired lead ± n | **existing data** — `study3` |
| 3b Wider-window convergence | needs strips beyond the K2A window | **not possible with the frozen kernel** (see §3) |
| 4 U/V correlation and asymmetry | native | **existing data** — `study4` |
| 6 Cluster width | native | **existing data** — `study6` (window truncation tested down from the full window only) |
| 7 Profile vs integration time | native + scan, charges at 25…7000 ns already in the extract | **existing data** — next script |
| 5 Electron vs ion currents | native waveforms (separate) | **existing data, with a limit**: the electron part in K2A is an approximate step — the whole prompt-electron charge of a cloud is put in the 10 ns bin of the avalanche time. Its integral is meaningful; its time shape (≈ 1 ns) is not resolved. The ion current has full time structure on the 10 ns grid. "25 ns" means the first 2 bins (0–20 ns) everywhere in these runs. |
| 2 Scan across one strip pitch | needs fixed (w, u) positions | **new controlled simulation** (§4) |
| 8 Threshold study / VMM3a | idealised part from the extract; VMM3a part from the existing replay (different sample) | after 1–7 |

## 3. The window limit (affects 3b and the RMS-width question in 6)

The K2A window is "strips under the track's ionisation ± 5" (11 strips for a normal track, up to 63). It cannot
simply be widened: the kernel's D table spans ±11.73 mm (±6.9 strips), and the evaluator requires every cloud's
strip-relative D ± `half_strips` strips to lie inside it after the stereo translation of its anode (up to
0.1 × 3 mm × 8 = 2.4 mm). With anodes out to ±8, `half_strips = 5` is already the maximum; for anodes within ±2 it
would allow 6. A real convergence test therefore needs a **new kernel with a wider D table**, built from the same
weighting LUT (`p3_spectral_weighting_lut_v1.npz`) if that LUT extends further, and checked to reproduce the
frozen kernel exactly on the common strips. That is a new model component, not a re-run, so it waits for a
decision. Decision 2026-12-23: keep the window as it is and estimate the loss.

Estimate (100 ns, from the measured mean profile of the 28,539 11-strip windows, cluster_shape_v1): the strip-to-strip
ratio of the tail is 0.342, 0.329, 0.326 for offsets 2→3, 3→4, 4→5, i.e. a steady exponential, as expected for the
weighting potential of a strip between grounded planes (∝ exp(−π x / s)). Extrapolating it beyond the window:
**0.33 % of the plane charge is outside an 11-strip window (0.31–0.36 % depending on where the track sits in its
strip)**. Conservative bound: if the far tail decays only at the slowest two-plane rate (s = 6 mm, ratio 0.41 per
strip) the loss is 0.45–0.49 %; the 3 mm half-gap rate (ratio 0.17) would give 0.13–0.19 %. Wider windows (tilted
tracks, 60 % of the planes) lose less. The loss itself is negligible.
Its effect on the centroid is a model prediction to be tested: the missing tail is asymmetric when the track is off
the window centre, pulling the centroid towards the window centre by up to ≈ 0.010 strip (sawtooth with the strip
period). In w that is ≤ 17 µm (rms 7 µm); in u = 8.5 (V − U) mm it is up to ≈ ±0.17 mm (rms 0.07 mm) when the U and V
phases differ, and cancels when they coincide (as at d = 0 in the study-2 scan, where it doubles in w instead).
Study 2 measures this bias directly.

## 4. New simulation for study 2 (approved 2026-12-23; `strip_pitch_scan.py prepare`, then the unchanged stages)

Proposal: vertical 10 GeV/c muons, u on an anode (u = 102 mm, anode 34, chosen so that 0.1 u / 1.7 mm is an integer
and the U and V strip centres coincide in w), w from −0.85 to +0.85 mm in 0.05 mm steps (35 positions) × 2,000
muons; plus 5 positions × 2,000 at d = 0.75 mm and at d = 1.25 mm to test the stereo/cell dependence.
Total 90,000 crossings through the unchanged `strip_incidence_scan.py` stages (prepare → heed → moments →
waveforms), as a new `prepare` mode only.

Cost, scaled from the native run (35,825 crossings: Heed 234 s, moments 124 s, K2A 224 s; 2.40 GB waveforms):
about **25 min** of CPU and **≈ 6.0 GB** of disk (plus ≈ 0.7 GB of Heed tables). Statistical precision: with
σ68(w) ≈ 0.11 mm, 2,000 muons give the mean bias at a position to ≈ 3 µm.

## 5. Execution order

1. `extract` (one pass, ≈ 10 min, ≈ 60 MB) → studies 1, 3, 4, 6 (minutes each).
2. Review the figures; then study 7 and study 5 scripts on the same extract/waveforms.
3. Study 2 production once disk and time are approved; 3b once the kernel question is decided.
4. Study 8.

Report, CSV/JSON results, figures (PDF + 300 dpi PNG, ATLAS style via `atlas_style.py`) and slides follow the
review of each block.
