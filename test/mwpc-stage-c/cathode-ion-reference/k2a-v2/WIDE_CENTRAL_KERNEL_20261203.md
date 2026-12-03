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
