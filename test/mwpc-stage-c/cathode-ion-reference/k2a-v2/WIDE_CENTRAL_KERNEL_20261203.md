# Wide central-anode kernel development — 2026-12-03

Continuation of HADRON_STRESS_20261203.md.

## Direct signal convergence — actual WSL COMPLETE

All 1024 previously saved independent RKF paths evaluated using frozen spectral weighting, local phase .37 mm, +/-5 strip offsets, unit ion charge, 10 ns bins. Maximum relative waveform L2 per starting condition:

| Central comparison | 100 ns | 500 ns | 7000 ns |
|---|---:|---:|---:|
| 9 vs 17 | .00179185875 | .00195192353 | .00167414169 |
| 17 vs 33 | .00179702623 | .00194950576 | .00167410605 |
| 33 vs 65 | .00179760297 | .00194986749 | .00167514173 |
| 9 vs 65 | .00213434721 | .00195544063 | .00167715472 |

Worst +/-3 in 9 wires .0339061,.0325196,.0273167; in 17 wires .00179841,.00194997,.00167487; in 33 wires .00213983,.00195658,.00167514. At +/-8 in 33 wires .00179731,.00194985,.00167514; 65 wires .00179703,.00194951,.00167411. Maximum discrepancy plateaus around .2% despite nanometre trajectory convergence; numerical floor plausible but not isolated. Tests transport-induced differences under same translated weighting model; no independent finite-chamber weighting, K2A or avalanche validation. Supports 33-wire central interior candidate and tested translation through +/-8, not arbitrary unvalidated distance or physical edges.

## New separate central33 build — committed, unexecuted

wire-convergence/central_grid.cc (91f3366), CMake target (f10934e), build_central.py (88a3814). Uses tested 33-wire Transport class, exports full RKF vertices (not sampled 10ns paths). Original 23 radii, theta midpoint grid, tau axis; same mobility, frozen spectral weighting table and prior S0 module hashes. Same float32 single-ion Green rounding and seven angular basis rows (K2A uses six). Stream one radius at a time rather than writing full Green table. Widen D provisionally to +/-11.56 mm at original grid spacing; check actual maximum local u against spectral LUT phase limit +/-12 mm. Separate output, no frozen model modifications, no evaluator change or recovered crossings yet.

```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
cmake -S "$WC" -B "$WB" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL"
cmake --build "$WB" --target central_grid -j2
"$V" "$WC/build_central.py" --grid-bin "$WB/central_grid" --mobility "$MOBILITY" --tag v1
cat "$R/k2a_central33_v1/summary.json"
```

Output status BUILT_NOT_VALIDATED. Inspect transport.log if generator fails. New code not yet compiled/run. Next compare new kernel on existing moments, preserve original physical strip windows, inspect required D range of eight original wire refusals and eight new translated-D refusals, then independent direct weighting reference for actual wide sources. No silent extrapolation or strip truncation. Bounded radial pilot still needs output inspection. Electron/positron source, 100k benchmark, independent Heed/Garfield comparisons and LUT profiling remain prior to electronics. 


## Central33 build — actual WSL COMPLETE, not validated

User supplied k2a_central33_v1/summary.json BUILT_NOT_VALIDATED: 1656 full RKF paths, 2080478 vertices, D endpoints +/-11.56 mm, max local |u|=1.4623068606179817 mm, phase upper bound 11.7062306861 < 12 mm, K shape [7,2,1,23,137,200], float32 K ~33.66 MiB. 72 azimuth midpoints. K SHA256 4609f0a84749e4411d434f99dd7af46876928e3c771006bc509ebb9a5159dc33; KPHI0 29407e62190acaefc8cea7e7e8da5f619c76d9b4c4a614aa99cc2240b5271624; kernel.json 41f0433621e964c1bd90cade994f9f1f32b49f4aaec665c4ed2787e4cf9bfd2b; grid executable 6fb8bf3f35b6772c33bbc5c79a31ff5124a517c683e5b3f906b789ef4d1d168d; mobility f8611465d0a7157c698851c13bd9e5a1aad9366ffd0b3b7f780e53251a526cbe; spectral module 1bf2701a5c97a3732421b71faf8c7094a602c6e4868c92a2231d894974f77d31; spectral table 52624ebf8e9fd243e0a250937c40dd2f8c4fbd3cbc13a0c0458c187573d572e0. Files on user's WSL, no rerun needed.

## Central33 crossing audit — committed, not compiled/run

K2AStripEvaluatorCentral33.hh (40a6dd2), driver macro (3e02cdd), CMake target k2a_benchmark_central33 (a6284b8) links exact anode accumulation backend. Verify singleton wire 0 and physical_wire_count=33. Translate D_U by -0.3*k and D_V by +0.3*k after original per-primary strip shifts, preserve physical U/V window labels. Restrict patch-relative wire indices to [-8,8] because wider-field signal test sampled +/-8, +/-3; this is a candidate interior domain, not validation of finite chamber edges. Strict D, radius, finite/time checks remain; no radius omission, no recentering of physical strip windows, no extrapolation. If the widened D grid is insufficient, inspect actual blocked charges and required D before redesigning strip windows. Keep old frozen kernel as fallback.

central_event_audit.py (38340c0) verifies central kernel file hashes, compares all 4297 existing moments at 150ns to old sparse output (4286 old accepted/11 old refused), and long 7us controls (union of prior 37 and eight translated-D refusals and all 11 prior domain refusals, deduplicated). For both: same birth-charge census, physical channel/time labels, independent reconstruction of original strip windows; per-event ion/prompt L2, signed integrated Q100/Q500/Q7000 differences, peak-normalized max strip error, leading strip and centroid discrepancy; results by max abs wire. Separate outcomes COMPARED, RECOVERED_NOT_VALIDATED, NEWLY_BLOCKED, STILL_BLOCKED. No claim of accuracy for newly recovered crossings without independent direct-weighting reference. Compare timings as exploratory only (different model/backend; short old archived timing). New output $R/k2a_central33_event_audit_v1/summary.json status DIAGNOSTIC_ONLY. Source committed, WSL not compiled/run yet. No frozen data changed.

```bash
git pull --ff-only origin dev/primary-lut-2100v-20261129
PL="$REPO/test/mwpc-stage-c/cathode-ion-reference/primary-lut"
OPT="$R/k2a_sparse_build_v1"
cmake -S "$PL" -B "$OPT" -DCMAKE_BUILD_TYPE=Release -DPRIMARY_LUT_NO_ROOT=ON
cmake --build "$OPT" --target k2a_benchmark_central33 k2a_benchmark_sparse -j2
"$V" "$WC/central_event_audit.py" --build "$OPT" --tag v1
```

Next direct-weighting checks for actual wider-field sources (full microscopic birth records where available, matched effective cloud quadrature as a separate diagnostic if needed), radial pilot inspection, electron/positron source, 100k benchmark and held-out microscopic validation. No physical-model acceptance claimed. 
