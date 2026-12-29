# ALICE review and Okuno return (Claude, 29 December 2026)

Labels: **[run]** computed here, **[data]** read from a paper, **[inference]**, **[open]**.

## Verdict
1. **The measured tails need far more ions on the pad side of the wire than the microscopic simulation makes.** [run] Our cloud puts about 1 % of the ions on the lower half. The 5-8 us level needs about 8-10 % (lowest voltages) to 26-29 % (1460 / 1750 V) extra ions on the pad side.
2. **The tail does not measure the width of the avalanche core.** [run] One wide Gaussian and "unchanged narrow core + ions spread all around the wire" fit the full curves equally well (RMS 0.111 vs 0.121 inner, 0.094 vs 0.091 outer; units: peak = 100).
3. **The quadrature subtraction is not the cause of the discrepancy.** [run] It uses a slightly wrong reference, which makes Fig. 7 about 5-7 deg too small, not too large.
4. **A constant baseline offset does not rescue the narrow cloud** (RMS 0.38 / 0.33). [run] The rise with voltage also cannot come from a linear electronics response at fixed pulse shape. [inference]
5. NA60+: 15 deg remains the best value for the avalanche **core** in Ar/CO2 70:30. Whether there is an additional photon-driven population is **[open]**.

## Independent forward model [run]
`pulse.cc`, `fwd.py`, `full.py`. Same cell as probe.cc (gate -100 V, drift boundary assumed), ions from 1.3 wire radii, constant Ne+ mobility, whole-plane and approximate finite-pad weighting, Gaussian response, 5-9 % spread of drift times standing in for wire-position errors. With the textbook 4.1 cm2/Vs the earliest pad and cathode arrivals at 1460 V are 11.6 and 19 us. The curves show about 11 and 20 us after the peak. Nothing was tuned for this.

| Fig. 2 curve | Total Gaussian SD, our full fit | Published Fig. 6 | Isotropic share in the alternative |
|---|---:|---:|---:|
| IROC 1300 / 1350 / 1400 / 1430 / 1460 | 56 / 56 / 64 / 72 / 80 | 60 / 62 / 72 / 80 / 90 | 22 / 24 / 34 / 46 / 54 % |
| OROC 1500 / 1550 / 1650 / 1700 / 1750 | 54 / 56 / 64 / 70 / 90 | 62 / 64 / 72 / 78 / 102 | 16 / 20 / 30 / 40 / 62 % |

Our Gaussian is centred on the drift direction, so it is a **total** width. Agreement within about 6-12 deg suggests that Fig. 6 is also a total width, although section 3.2 says the Gaussian is applied "for each electron arriving". [inference] Extra ions concentrated on the pad side fit somewhat less well (0.171 / 0.122).

Fit limits: response FWHM (0.2 us) and the mobility (3.6) sit at the edge of the scanned grid. Real pad response, ALTRO response, track timing and CO2/N2 ions are missing. No fit uncertainties. The absolute shares depend on the response: at 5-8 us with 0.5 us response and a finite pad they are 21-31 % (inner).

## Challenges to ALICE_report.md
- **Subtraction.** GPT's own numbers give the answer. At 1400 V: pooled 33.85, entry at 100 um 22.80, so sqrt(33.85^2 - 22.80^2) = 25.0, the true own width (24.75 median, 25.5 ion-weighted). At 1650 V: 23.9 (true 24.8 / 25.6). With the surface hit (35.16) the result is imaginary, because the primary keeps scattering while it multiplies. The published 35-38 deg is a surface-type reference. Replacing it by about 23 turns the inner Fig. 7 values 49 / 51 / 62 / 71 / 82.5 into about 55 / 58 / 68 / 77 / 87.
- **"Negative throughout the window" is correct but not a missing-signal effect alone.** It follows from the 1 % lower-half share. The report used 5-8 us after ion creation; Fig. 2 has the peak at 1.5 us, so the matching time is 3.5-6.5 us. The sign is unchanged.
- **Mobility 3 cm2/Vs** in probe.cc gives late arrivals. 3.6-4.1 matches the measured times.
- The digitised 5-8 us means are confirmed from the vector paths to 0.02.
- Pulses were selected "within a certain pulse-height range" (p. 927). If that range was the same at all voltages, the total charge was similar and the rise follows gain per electron, not total charge. That argues against space charge. Whether it was the same is not stated.
- Own ALICE cell: my first version had the cathode wires above the anode wires. Corrected (Fig. 3 shows them half a pitch apart): own SD 24.1 / 24.6, centroid scatter 21.3 / 19.4, all ions 32.9 / 32.0 deg at 1300 / 1460 V. Independent agreement with GPT's 33-35.

## Schindler
Section 3.3.2 (p. 56) calls 33-37 deg the standard deviation of the ion starting points. Per-avalanche or pooled, centring, number of avalanches and gain: not stated in the text I could read. Both our pooled values (32-35) match; both own values (24-25) do not. Most likely pooled. **[inference]**

## Hypothesis for the pad-side ions: photon feedback [open]
Schindler quotes n = n0/(1 - beta n0) with beta = 2e-5 for this gas. For the paper's gains 5,000-11,000 that is 10-22 % of extra ionisation from secondary avalanches, rising with gain. The pad-side share needed is 8-29 %. Same order and trend. An isotropic share (16-62 %) would be too large by 2-3. Electrons released near or on the pads would arrive on the pad side; this has not been simulated.

## Next tests, in order
1. **Existing gain curves.** A feedback share beta*G must also bend the gain curve upwards: 1/(1 - beta G). Prediction: if Ar/CO2 70:30 at G = 80,000 had a 20 % photon share, the gain would exceed the exponential trend by about 25 % there. No bend means no such halo.
2. **Direct test in a double-sided NA60+ cell:** electrons from one side only, ion arrival on both cathodes for tens of us. Narrow core: far side about 1 % or less, constant with voltage. Halo: several per cent, rising with voltage.
3. ALICE forward model with the real pad, ALTRO response, timing and ion species, fitted jointly for core width and halo share. Prediction: the core width stays undetermined, the halo share does not vanish.

## Quantities that may be compared
| Quantity | Simulation | Experiment |
|---|---|---|
| Own width of one avalanche | 24-25 (ALICE), 14-15 (NA60+), 17 (Okuno gas) | none found |
| All ions about the drift direction | 32-35 (ALICE) | Fig. 6: 60-130, model dependent |
| Share of ions on the far side | about 1 % (ALICE) | not published; 8-29 % by our fit |
| Whole X-ray or alpha event at the cathode | Okuno table | Okuno Figs. 5, 7, 8, 11 |

## Confidence in the NA60+ width
- Core 14-18 deg: good. It would change if a cool-gas measurement at low gain disagreed by more than about 20 %, or if Ar/CO2 cross sections changed diffusion strongly at high field.
- No sizeable halo: low to moderate. It would change with an upward bend in the gain curve or far-side ions rising with voltage.

## Okuno results
Counter: 25.4 um wire unless stated, 760 Torr and 293.15 K assumed, grid 36 wires at 13 mm / 0.5 kV, synthetic point source at 10 mm, 0.1 eV electrons. Not modelled: X-ray beam width, photoelectron range, alpha track, electronics. Resolution: paper's 20 deg added or removed in quadrature. Charge: true = 2 x collected in 1 us (paper, p. 161), not simulated. FWHM: Gaussian fit to the 5 deg histogram. Widths with repulsion are per event of 227 electrons, two events per setting. Low-gain widths are pooled over avalanches. Values in `okuno_results.csv`.
Garfield++ source 0.3 series, commit not recorded in the copy. Magboltz version: not recorded here. Branch `dev/claude-photon-avalanche-20261227`, README sections 6f-6n, commits dc2e2b5 (benchmark), 16351e0 (repulsion), 6f06fd3 (Fig. 5a), 6379672 (alpha and pure CH4).
