# NA60+ angular sensitivity replay (Claude, 29 December 2026)

**Verdict.** Spreading 20 % of every avalanche's ions evenly around the wire changes u by 56 um RMS at 200 ns, against a spread of 590 um. The u spread grows by 22 um (3.7 %) after the parallax is refitted. With a cell-position correction learned on other crossings the cost is 3.4 um (0.8 %). w is unaffected (below 1 um RMS). The parallax height falls by 19 %, so a parallax calibration from the unmodified LUT would leave a slope-dependent bias. All numbers: simulation, completed runs.

## Data and closure
- 977 non-sealed muons, archive `overnight_2100_weighted_k256_v1` (Garfield++, 2100 V, K256). 42,878 clouds, 42,765 with 256 sampled births, median own SD 14.182 deg, 5-95 % 11.39-17.85. All 10,954,114 raw births read; recomputed C1, S1, C2, S2, A agree with the archived moments to 5e-14.
- 35,806 native muon crossings, `strip_incidence_v2/native` (Heed, LUT2 avalanches; 1,488,127 clouds). 35,802 usable, 35,576 cross the whole gap, 35,147 have |theta_w| < 45 deg (used). Several crossings can come from one muon, so bootstrap errors (by crossing) may be slightly small.
- Frozen kernel 44ffdfa7..., evaluator unchanged. Baseline against the archived charges at 100, 200, 500 ns: same acceptance, largest relative difference 4e-15 in both sets. No sealed muon was copied or read.

## Method
The frozen response uses N, r_eff, D_U, D_V, t and C1, S1, C2, S2, A = <sign(sin theta)>. Uniform fraction f: all five angular numbers times (1-f), exact. Broadening: convolution factors exp(-s^2/2), exp(-2s^2), s^2 = target^2 - own^2, per cloud; clouds already wider unchanged (20 deg: 1.2 %; 35 deg: none). For 977 muons A was also computed from the raw births; positions were identical to the approximation at the printed precision. Charge, wire, radius, w and time unchanged. Angular structure beyond the second harmonic enters only through A (frozen K2A approximation).
Reconstruction: all-strip centroid of ion + prompt-electron charge; u = 8.5 (V-U), w = 0.85 (U+V) mm per strip. No noise, threshold, shaping or gain change. Instantaneous redistribution, not delayed feedback.

## 200 ns, 35,147 crossings (um)
| Scenario | RMS shift u | SD u, calibration kept | SD u, parallax refitted on other half | + cell correction refitted | + cell correction kept from baseline | v_eff U / V |
|---|---:|---:|---:|---:|---:|---:|
| baseline | - | 589.5 | 589.6 | 414.8 | 414.7 | +99.8 / -73.7 |
| Gaussian 14 deg | 1.6 | 589.0 | 589.0 | 414.8 | 414.8 | +100.3 / -74.2 |
| 20 deg | 7.2 | 592.4 | 592.3 | 415.0 | 415.1 | +97.7 / -71.6 |
| 35 deg | 39.1 | 605.7 | 604.9 | 416.6 | 423.5 | +88.0 / -61.9 |
| 5 % uniform | 13.9 | 595.0 | 594.9 | 415.1 | 415.7 | +95.6 / -69.5 |
| 10 % | 27.8 | 600.8 | 600.4 | 415.8 | 418.9 | +91.4 / -65.3 |
| 20 % | 55.6 | 613.0 | 611.6 | 418.2 | 433.2 | +83.1 / -56.9 |
| 30 % | 83.4 | 626.3 | 623.2 | 422.7 | 459.2 | +74.7 / -48.5 |

Paired errors on the SD changes: 0.3 um (20 % uniform, first two), 0.3 and 1.0 (cell correction). 977 muons, 20 %: RMS shift 43.9, SD 618.6 -> 642.6.

## 20 % uniform at 200 ns, by angle along the wires
| abs(theta_w) deg | n | mean shift along the slope | RMS shift | left after refitting the slope |
|---|---:|---:|---:|---:|
| 0-2 | 5577 | 2 | 31 | 31 |
| 2-5 | 7091 | 10 | 32 | 31 |
| 5-10 | 9095 | 22 | 39 | 33 |
| 10-20 | 9196 | 42 | 58 | 39 |
| 20-30 | 3010 | 74 | 91 | 52 |
| 30-45 | 1178 | 124 | 148 | 78 |

## Time, 20 % uniform
| t | RMS shift | SD u baseline -> changed (refitted) | with cell correction refitted | v_eff U / V |
|---|---:|---:|---:|---:|
| 100 ns | 43.5 | 616.5 -> 635.3 | 418.1 -> 426.6 | 80.8 / -55.0 -> 67.8 / -42.0 |
| 200 ns | 55.6 | 589.6 -> 611.6 | 414.8 -> 418.2 | 99.8 / -73.7 -> 83.1 / -56.9 |
| 500 ns | 77.7 | 552.1 -> 578.2 | 418.6 -> 416.0 | 133.6 / -107.5 -> 110.1 / -83.9 |

## Reading
- Calibratable: slope change (parallax), and most of the growth of the u spread, through the in-cell correction. If the old corrections are kept, 20 % costs 18 um (4.4 %) in the corrected spread.
- Extra event-to-event spread that remains: the corrected SD is 3.4 um larger at 200 ns and 8.5 um larger at 100 ns.
- The pilot's 40 um for single clouds is close to the muon result; its 301 um for tilted two-cloud examples is not representative.
- The u spread is dominated by the 3 mm wire spacing, which is why ion angles matter so little.

## Open points
- Baseline v_eff is not symmetric: U +99.8, V -73.7 um (common part +13 um) for the native crossings, and +189 / +63 um (common part about +126 um) for the 977 muons. The cause was not investigated (statistics, truth offset or slope definition). It is present in the baseline as well, so it largely cancels in the paired shifts, but do not use these absolute v_eff values as a calibration.
- The paired per-event CSV requested in START_HERE.md is not delivered: the folder on the user's computer was read-only.

## Not covered
VMM shaping, noise, thresholds, finite-size clusters (3- and 5-strip centroids are in summary.csv; they need their own correction before interpretation), delayed or displaced feedback, ion repulsion, efficiency.

## Reproduce
`run_replay.py DATA WORK BINARY load|raw|scen ...|pack`, `analyse_replay.py WORK`, `errors_replay.py WORK`; bootstrap and split seeds 7 and 20261229. DATA can be ~/na6p. The run took about 5 minutes on 4 cores. Per-event results (`results.npz`) and `summary.csv` were made on the user's computer and are not in this package.
