# Do photons spread a single-electron avalanche around the anode wire? (2026-12-27)

Branch `dev/claude-photon-avalanche-20261227`. Phases I–IV of the investigation, plus a first intermediate sample
(Phase V). LUT2, the frozen generator, the kernels and the sealed sets were not touched.

**Status:** pilot reproduced exactly, here and on WSL (27 Dec, PASS, commit `7d2e8d6`, Garfield++ `22147af`, ROOT 6.36.06);
missing ions closed; four broad events explained; model D run. **Rebuild decision open: preliminary gain data disagree with every model (section 6c).**

## 1. Findings

| | Finding | Kind |
|---|---|---|
| 1 | All 144 pilot trials reproduce exactly (electrons, ions, photon tracks, callbacks; seed by seed). | numerical check |
| 2 | The 88 ions without a position are the 88 CO2 photoionisations. Garfield++ does not call the ionisation callback for them. They are in `GetIons()` and in `SetUserHandlePhoton`. | established from source and run |
| 3 | There is a second photon channel that the callback does report but cannot distinguish: Ar reabsorbs a resonance photon elsewhere and then ionises CO2 by Penning transfer. 10,153 such pairs in the pilot, but only 50 lie more than 10 µm from the emission point (plus 42 of the 88 photoionisations). | simulation |
| 4 | All four broad events are separate clouds started by one to three single photons. Without those branches their SD is 12–17°. | simulation |
| 5 | No absorbed photon crosses the wire or leaves the gas (62,715 checked independently of Garfield++). The width is not a tunnelling artefact in this Garfield++ version. | numerical check |
| 6 | The concentration of broad events at the cell boundary was chance: in the independent sample 3 of 62 avalanches at 1.45 mm exceed 20° and none exceed 30°. | simulation |
| 7 | Models B and C overestimate Penning transfer: effective probability 0.83–0.84, measured 0.57–0.62. Their gain is 2.2–2.5 times that of A. | simulation against published data |
| 8 | Without Ar reabsorption, 14 of 14 multiplying avalanches run away (stopped at 1e6 electrons). The photon result depends critically on the resonance-line model. | simulation |

![one event](figures/event_57206.png)

*Seed 57206. Left: wire cross-section, ion births, primary and photon-born electron paths, photons. A 14.3 eV photon
flies 158 µm, ionises CO2 at 126 µm from the wire axis, and that electron makes its own full avalanche 1.2 ns later.*

## 2. The four broad events

"Own" ions are counted for the branch itself, not for later branches it starts. Colours: blue-grey direct avalanche,
red started by CO2 photoionisation, orange started by a reabsorbed Ar photon.

| Seed | SD, all ions | SD, direct only | Main photon branches (energy, displacement, own ions) |
|---|---|---|---|
| 57206 | 51.2° | 14.8° | photoionisation 14.3 eV, 158 µm, 37 % |
| 54179 | 42.1° | 17.1° | photoionisation 14.3 eV, 210 µm, 36 %; reabsorbed 14.1 eV, 40 µm, 2 % |
| 67296 | 38.0° | 11.9° | reabsorbed 14.3 eV, 66 µm, 12 %, whose avalanche emits a 14.3 eV photon: photoionisation, 94 µm, 34 % |
| 61242 | 30.9° | 14.7° | reabsorbed 14.1 eV, 71 µm, 7 %; reabsorbed 14.3 eV, 35 µm, 1 % |

The distribution does not broaden continuously: it splits into clouds, each about as narrow as an ordinary avalanche.
Why one photon is enough: an electron released roughly 60 µm or more from the wire axis still has most of the
multiplication ahead of it, so it can build an avalanche comparable to the first. Photons absorbed within 10–20 µm of
the wire (the majority) give a few ions and no visible effect.

61242 also shows why counting only the missing 88 ions would mislead: its second cloud contains no photoionisation.

## 3. Independent sample (new seeds, |u| = 0–1.45 mm, |v| = 0.25, 1.5, 2.75 mm, both signs of v)

![sample](figures/campaign.png)

| | A (LUT2 physics) | B explicit de-excitation | C = B + photons |
|---|---|---|---|
| Avalanches / with ≥ 256 ions | 288 / 248 | 216 / 188 | 432 / 367 |
| Mean ions, zeros included | 38,800 ± 2,100 | 85,300 ± 6,100 | 97,000 ± 5,200 |
| Median angular SD | 14.4° | 14.4° | 15.0° |
| SD > 20° | 2.0 % (5) | 1.1 % (2) | 13.9 % (51) |
| SD > 30° / > 45° / > 60° | 0 / 0 / 0 | 0 / 0 / 0 | 4.4 % (16) / 0.3 % (1) / 0 |
| \|A\| > 0.9 | 56 % | 53 % | 46 % |
| Charge on the side opposite to the electron | 17.4 ± 1.7 % | 19.9 ± 2.4 % | 19.1 ± 1.8 % |
| Charge in photon-born branches | 0 | 0 | 8.7 % |

- Same avalanche size, 30,000–100,000 ions: SD > 20° in 2 of 135 (A) and 14 of 149 (C). Photons matter at fixed size too.
- In C the share with SD > 20° grows with size: 0 of 63 below 30,000 ions, 19 of 46 above 200,000. Part of C's effect
  therefore comes from its too-high gain.
- The opposite-side charge does not differ between models within the statistical error. It is dominated by the direction in
  which the electron arrives, as the earlier LUT2 study found.
- Bootstrap errors; events are independent. Angular widths need ≥ 256 ions; the charge fractions use every event.

## 4. What the measurements say

Widths below are not all the same quantity. For a Gaussian, FWHM = 2.355 SD, so our 14.4° is about 34° FWHM.

| Source | Conditions | Width | Population |
|---|---|---|---|
| Fischer et al. (1978), as cited by Groh | Ar/CH4 90/10, 25.4 µm wire, gain 1e4 | 50 ± 10° FWHM | measured; number of electrons not recovered from the text |
| Okuno et al. (1978) | several gases, 12.7–127 µm wires, 55Fe and 241Am | below 100° FWHM up to 2e6 electrons | many primary electrons; 20° instrumental width |
| Groh et al. (1990), simulation | Ar/CH4 90/10, 1013 hPa, **20 µm** wire, gain about 1e4 | 47° FWHM; smaller on a 50 µm wire | one partial avalanche, no photons |
| Matoba et al., as cited by Groh | Ar and Ar/CO2, 25 µm wire | 30–40° FWHM | simulated avalanche |
| This work, model A | Ar/CO2 70/30, 30 µm wire, gain 4e4 | about 34° FWHM equivalent | one primary electron |

- Our width is within the range of comparable single-avalanche simulations. We found **no measurement** for one
  electron in Ar/CO2 70/30 on a 30 µm wire.
- Okuno et al. attribute the width to diffusion in the proportional region, and to UV photons for X-ray clusters at high
  gain; for 55Fe the spread followed 1/[CH4]. For alpha tracks they attribute the extra width to space charge.
  So Sasha's mechanism is real and measured, at avalanche charges well above that of one of our electrons (4e4), and it
  weakens with more quencher.
- One electron: 4e4 ions. A muon's cluster or an X-ray puts more charge on the same wire segment, where photons
  and space charge add up. Neither is covered by a single-electron study.

## 5. Garfield++ audit (installed commit `22147afd2b8e5f9778eb1ce74fa54876f3d50caf`, clone of 23 Sep 2026)

1. **States:** 44 Ar levels from Magboltz (4s, 4p, 3d, 5s, higher, one lumped "HIGH") plus dimer and excimer. No CO2 states.
2. **Emitters:** Ar only. Excited CO2, CO and CO2+ emission is absent; so is the Ar2* continuum (the excimer is a dead end).
3. **Energies:** resonance lines 11.6–15.4 eV; 0.5–1.9 eV between excited states. The 4s lines (11.62, 11.83 eV)
   are the most frequent but below the CO2 threshold; only lines from 13.86 eV up can ionise CO2.
4. **Absorption:** tabulated CO2 cross-section and ionisation yield, plus Ar resonance lines (Voigt).
5. **Photoionisation for Ar/CO2 is implemented.** Mean free path in 30 % CO2: 18 µm (13.86 eV), 38 µm (14.15 eV),
   54 µm (14.30 eV), about 95 µm (14.7–15.0 eV), i.e. 1 to 6 wire radii. Values in `gas_tables.txt`; tables not
   checked here against the original measurements.
6. **CO2 quenching** is implemented: measured rates for 4s and 4p; Watanabe–Katsuura for resonance levels and hard-sphere rates
   for the other 3d/5s. The Penning share is an empirical (yield)^0.4. The source marks two inputs as guesses:
   collisional transfer to 4p, and Hornbeck–Molnar ionisation ("seems high, to be checked").
7. **Excited atoms do not move;** energy moves only by photon. Local Penning distance is zero.
8. **Yes, explicit de-excitation includes its own Penning and associative ionisation.**
9. The fitted 0.57 comes from gain curves, with photon feedback fitted separately as over-exponential growth. Short-range
   photon ionisation within the avalanche cannot be separated by that method and may be partly absorbed in 0.57 (inference).
10. **Double counting** would mean the same Ar excitation ionising twice. The collision routine prevents it: if both
    switches are set, explicit de-excitation is used and the 0.57 is ignored. The risk is therefore a misleading label:
    `EnablePenningTransfer` after `EnableDeexcitation` prints that de-excitation is switched off, but it stays on.
    The pilot sets only one of the two per model, so it is safe.
11. **Electrode photoemission is absent** (a callback exists). In the pilot every escaping photon above 4.5 eV (984) ended on
    the anode and none reached a cathode, so cathode feedback should be negligible at 30 % CO2. An electron from the
    anode surface is pulled straight back.
12. **Limitations:** the header says photon transport "has not been tested thoroughly". If the data files are not found,
    de-excitation is switched off with only a warning (this happened here once; the new code refuses to start).
    Radiation trapping is **on by default**, so model C has always included it.
13. **The callback misses photoionisation.** It also reports a multiply charged ion once (0.04 % extra electrons).
14. **Wire crossing is tested** for absorbed photons. Older versions (a March 2026 mirror) test only the end point and would let
    photons through the wire. Remaining flaw: a photon that leaves the chamber is recorded up to the outer
    boundary even if the wire is in the way (1,998 records). Harmless here, wrong if used for cathode photoemission.
15. **Boundaries** (planes, drift area) are respected for photons that interact.

## 6. Model D: photons at the measured Penning strength, and the decision

Model C with each Penning electron kept with probability 0.677 = 0.57/0.842, so that all Penning and photoionisation
together give 0.57 per Ar excitation above the CO2 threshold (counted directly: 0.570). Photon emission is unchanged;
two variants scale the CO2-ionising photons by 2 and 0.5. Nothing was tuned to a width.

![model D](figures/model_d.png)

*Left: width of single avalanches. Middle: avalanche size; the gains now agree approximately. Right: for each avalanche, how much
its up/down asymmetry A changes when the photon-born ions are removed. Same event, so no statistical noise between models.*

| | A (LUT2) | D, yield × 0.5 | **D** | D, yield × 2 |
|---|---|---|---|---|
| Avalanches / with ≥ 256 ions | 288 / 248 | 216 / 184 | 432 / 364 | 216 / 185 |
| Mean ions | 38,800 ± 2,100 | 35,900 ± 2,300 | 34,000 ± 1,700 | 38,400 ± 2,800 |
| Median angular SD | 14.4° | 14.8° | 14.5° | 14.7° |
| SD > 20° | 5 (2.0 %) | 5 (2.7 %) | 19 (5.2 %) | 18 (9.7 %) |
| SD > 30° | 0 | 0 | 6 (1.6 %) | 4 (2.2 %) |
| Charge in photon-born branches | 0 | 1.2 ± 0.6 % | 3.9 ± 0.9 % | 6.5 ± 1.2 % |
| Extra charge on the opposite side due to photons (points) | 0 | −0.1 ± 0.2 | +0.5 ± 0.4 | +0.4 ± 0.4 |
| Avalanches whose A changes by more than 0.1 | 0 | 2 (1.1 %) | 10 (2.7 %) | 10 (5.4 %) |

**Reading.** At a realistic gain about 1 avalanche in 60 is much wider than LUT2 predicts, sometimes by a lot (one reached 68°).
Photon-born charge is about 4 % (1–6 % over the yield variants). The average shift of charge to the other side of the wire plane is below about
1.5 % of the charge in every variant (two standard errors) and compatible with zero.

**Decision at this stage (reopened in 6c): keep LUT2 and quote the photon effect as a systematic uncertainty.** This holds for avalanches from single
electrons, which is what LUT2 stores. It does not yet cover several electrons of one muon arriving on the same piece of wire (section 7).

*Void run.* A first model D sample was discarded: a shadowed variable set the keep probability to 0 instead of 0.677. It was noticed because
the gain was ten times too low. The program now checks the kept fraction and stops on a mismatch.

Next: K256 against full clouds for the split avalanches (Phase VI), and the effect on A_UV and reconstructed u with real
muons through the chain (Phase VII).

## 6b. Is the photon model itself believable? (literature check, 28 Dec)

| Ingredient | Independent source | Verdict |
|---|---|---|
| Avalanche photons widen the avalanche; quencher limits it | Okuno 1978 (measured), Hilke & Riegler 2020 | established |
| CO2 absorption at 14.3 eV | Nakata 1965 data: about 29 Mb, Garfield++ 24.5 Mb; range 47 against 54 µm | agrees within about 15 % |
| Same, low-resolution data | Chan 1993 (dipole e,e): higher, 30 Mb at 84.5 nm against 14 Mb | resolution-smeared; would shorten the range |
| Number of 13.9-15.4 eV photons per avalanche in Ar/CO2 | none found | **not verified** |
| De-excitation rates | Schindler thesis (CERN-THESIS-2012-208, ch. 5): parameters tuned to 5-20 % CO2 transfer data, solution stated not to be unique, first-principles prediction stated not to be possible with the data then available | **weak**; the installed version gives 0.83, not the measured 0.57 |
| Separate clouds from one electron | no measurement found | **prediction, not an observation** |

So the mechanism and its range are supported; its rate, and hence "1 in 60", is a model estimate. Proposed test: simulate the
published Ar/CH4 90/10, 25.4 µm wire measurements (width against avalanche charge and CH4 fraction) with the same code.

## 6c. Preliminary measured gain (28 Dec): decision of section 6 reopened

![gain](figures/gain_vs_hv.png)

| Voltage | Measured (preliminary, no errors, conditions not recorded here) | A | B | C |
|---|---|---|---|---|
| 1950 V | 28,000 | 12,800 ± 1,000 | 21,700 ± 1,600 | 22,200 ± 2,100 |
| 2000 V | 70,000 | 20,600 ± 1,700 | 38,900 ± 3,400 | 39,900 ± 3,300 |
| 2050 V | 130,000 | 23,900 ± 1,900 | 58,900 ± 4,500 | 54,100 ± 5,400 |
| Voltage that doubles the gain | 45 V | 97 ± 8 V | 76 ± 6 V | 73 ± 5 V |

- If the points hold and refer to this cell, A is too low by 2-5 and B/C by 1.3-2.4, and every model rises too slowly.
- The table extrapolates to about 240,000-280,000 at 2100 V, not 80,000.
- Hypothesis, not a result: G_total = G/(1 - beta G) on top of B gives the same beta, about 1.0e-5, at all three voltages, so stronger
  feedback than in model C could explain both level and slope. Opposite 30 % calibration errors at the two ends would also explain the slope.
- LUT2 is kept as the historical reference; whether to rebuild waits for the confirmed gain.

## 6d. Prototype 3 geometry (28 Dec)

`NA60_GEOM=p3`: 4 mm pitch, back plane at -4 mm, readout plane at +2 mm, 9 wires; 24 uniformly spaced start positions, 144 electrons per point.

| Mean ions | 1700 V | 1800 V | 1900 V |
|---|---|---|---|
| A | 6,700 +- 700 | 19,300 +- 1,600 | 52,100 +- 4,800 |
| Stage A of tb2026-prototype3 (same physics, Heed muons) | 7,600 | 19,300 | 49,700 |
| B | 17,700 +- 1,400 | 42,800 +- 3,700 | 135,200 +- 13,100 |
| C | 16,500 +- 1,500 | 46,300 +- 3,800 | 119,900 +- 11,600 |

Against the August 2026 run log (values kept out of git), Stage B2 peak charges scaled to each model: at 1850-1900 V on chamber 0 the
measured peak is 2.7-4.0 times A and 1.0-1.7 times B/C. Below about 1800 V the measured peak is lifted by the channel threshold and cannot be used
without simulating the threshold. B and C cannot be told apart by gain. Gas density (pressure, temperature) and the ADC scale remain
unmeasured; lower gas density also raises the gain (corrected in 6i: 6.5 % lower density gives a factor 1.6, not 2-3).
The section 6c table (28,000 / 70,000 / 130,000) is not from these runs: the run log stops at 1950 V.

## 6e. More literature, and how to use the beam-test file (28 Dec)

- Blum, Riegler, Rolandi, sec. 4.3 and Fig. 4.6 (Okuno et al. 1979): 55Fe (about 227 electrons), Ar/CH4 90/10, 25 um wire: 100 deg FWHM for a total charge
  below 1e6 electrons, rising steeply above a few 1e6; less quencher broadens earlier. The axis is the TOTAL charge on that piece of wire, not the gain per electron.
- Schindler's thesis, sec. 3.3.2 (ALICE neon mixture): microscopic tracking 33-37 deg, values fitted to measured ion signals 50-120 deg, growing with gain;
  the author suggests photon-mediated transfer as the likely cause.
- Our width and direction scatter together give about 20 deg (47 deg FWHM) per start position, below both measurements. Sizes of electron cloud, gas and wire differ,
  so this is a warning, not yet a contradiction. Section 6 covers one electron at a time and cannot answer it. Benchmark needed: 227 electrons, Ar/CH4 90/10, 25 um.
- Beam-test files: `clusters_detector` stores every x-y combination within 200 ns; in Run 96 at most 10 % can be true. Use unambiguous pairs
  (`beamtest/clean_pairs.C`) and drop strips at ADC 1023 before comparing asymmetries or charge spectra.

## 6f. Benchmark against Okuno et al. (report BNL-25258), 28 Dec

`okuno_benchmark_20261228/`: Ar/CH4 90/10, 29.2 mm counter with grid, electrons tracked from 10 mm, no space charge. Points read from the published figures.
- Low gain (diffusion): simulated FWHM 93/79/67/46 deg for 12.7/25.4/50.8/127 um wires, measured 110/95/75/57. Right trend, 11-19 % too narrow.
- 55Fe, 25.4 um: measured width (20 deg resolution removed) grows 92 -> 122 -> 169 deg for gains 7,000 -> 43,000 -> 130,000.
  Simulation: A and B flat at 65-71 deg; C (photons) 71 -> 75 -> 80 deg for gains 21,000 -> 66,000 -> 255,000.
  Garfield++ photons therefore explain only a small part of the growth. Candidates: missing space charge, underestimated photon effect. Not separated yet.
- Gain at 1800/1900/2000 V: measured 7,000/17,600/43,000 (if true charge = 2 x collected, as the paper states); A is 2.3-2.4 x too low, B and C 3-6 x too high.
  Assumed grid wire 25 or 100 um instead of 50 changes A by +25/-29 %; Penning 0.4 instead of 0.22 gives 8,800 at 1800 V. Width unaffected by either.
- The authors conclude: diffusion dominates at normal gain; UV photons at high gain for X-rays and minimum ionising particles; space charge for alphas.

## 6g. Charge repulsion (space charge), 29 Dec

`space_charge_20261229/`: all electrons of an event tracked together (Garfield++ microscopic) with the 3D field of all free electrons and ions
recomputed after every step; then the ion cloud is drifted to the grid (13 mm) in its own field. Penning electrons kept with probability 0.69 to match the measured GAIN; no width was tuned.
- Okuno 55Fe, FWHM: at the wire 58-73 deg at all gains; at the grid 78-82 (1800 V), 85-94 (1900 V), 109-116 deg (2000 V); measured 92/102/122.
  The measured growth is therefore mostly repulsion during the 1.5 ms ion drift. About 10-15 % is still missing, the same as in the low-gain diffusion test (6f).
- Photons add only a few degrees there.
- NA60+ cell, 2100 V, single-electron avalanches (150 per case), ion drift to r = 125 um (200 ns): median SD 14.5 -> 15.3 deg (mean gain 38,000), 15.3 -> 16.9 deg (105,000);
  up to about +3.5 deg for avalanches above 2e5 ions. Gain changes by 1-2 % (within statistics).
- Checks: field solver against exact shell solution < 0.1 %; 20 ps vs 5 ps step 61.7 vs 63.6 deg; drift with zero charge leaves the angle unchanged; 200 vs 400 drift steps 77.8 vs 77.9.
- Limits: 2100 V in the Okuno counter is unstable (ion field cancels the wire field) and excluded; ion diffusion neglected; 2 events per point;
  in the NA60+ cell several electrons of one cluster arriving close together are not tested; field is K/r near one wire.
- Void and not included: first runs with a wrong ion weighting (single ions of weight 1e4) and fixed-step runs at 2000 V and above.

## 6h. Whole muons at 200 ns with repulsion, 29 Dec

`muon_lib.cc`, `na60_muon.cc`, `muan.py` in `space_charge_20261229/`: 10 GeV perpendicular muons (Heed), all electrons reaching one wire (about 40) avalanche together
with the full 3D field; every ion is followed with and without repulsion from the same birth point. Cathode plane charge from thin-wire weighting potentials (checked against the single-ion table: 0.1671/0.1279 vs 0.1673/0.1281).
- Charge on both cathodes at 200 ns: mean change -0.02 % (gain 35,000, 30 muons), -0.09 % (90,000, 18 muons); largest -0.30 %. At 100 ns: -0.2 %, -0.4 %.
- Upper-lower asymmetry shrinks by 3 % / 7 % of its value; centre along the wire moves < 0.03 um; spread along the wire +1 % / +3 %.
- Gain with/without repulsion: 1.02 +- 0.04 and 0.99 +- 0.05.
- NOT covered: 2 of 20 high-gain muons became unstable at about 1e7 ions and are missing, so the densest events at high gain are untested;
  inclined muons; individual strips; second-cloud photon events are included but too rare to judge.

## 6i. Gain settings under CERN gas conditions, 29 Dec

`gain_conditions_20261229/`: `NA60_P`, `NA60_T`, `NA60_RPEN` added to the audit program. ASSUMED conditions of the beam test: 723 Torr, 25 C (altitude; not measured).
- Density alone (Penning 0.57): gain x 1.6 at the same voltage. The rest of the difference to the beam test needs a stronger transfer or another charge calibration.
- Penning 0.80 without de-excitation or photons reproduces the three highest chamber-0 points in Prototype 3 geometry within 3-8 % (values kept out of git).
  This is an EFFECTIVE value: it also absorbs the ADC scale, pressure and pickup fraction. Published fits for this mixture give 0.57-0.61.
- Design cell, 723 Torr, 25 C, smoothed mean gain:

| Penning | 1800 | 1850 | 1900 | 1950 | 2000 | 2050 | 2100 V |
|---|---|---|---|---|---|---|---|
| 0.57 | 4,800 | 7,300 | 11,000 | 16,400 | 24,600 | 36,900 | 55,100 |
| 0.80 | 9,300 | 14,200 | 21,700 | 33,600 | 52,500 | 83,000 | 132,600 |

- Median SD of one avalanche: 14.0-15.1 deg at every point; no dependence on gain without photons.
- Same wire field: Prototype 3 at V corresponds to the design cell at 1.130 V, so 1875-1925 V corresponds to 2119-2176 V.
- Full de-excitation with photons: 153,000 at 2100 V (design), 217,000 at 1900 V (Prototype 3).

## 6j. Why our spread is smaller than Okuno's, 29 Dec

Same counter (25.4 um wire, start at 10 mm), only the gas changed (`okuno_benchmark_20261228/co2_test/`, 475 electrons, 2300 V, gain 17,700, no photons, no repulsion):
Ar/CO2 70:30 gives 47 deg FWHM (one avalanche SD 15.2, landing scatter SD 11.7); Ar/CH4 90/10 gives 67-69 deg (17.1 and 21-22).
So the gas explains most of the difference in width at the wire; the rest of the published 122 deg at 2000 V comes mainly from repulsion during the ion drift (6g).

## 7. Not done / open

- Section 3.1 of the request (angular tables of the 977-muon archive) was not re-derived; it needs the ROOT archive.
- `NA60_photon_audit_v2.py`, `NA60_wire_tests.pdf` and `NA60_photon_pilot_results.pdf` were not available to this review.
- Space charge, and photons from many electrons of one muon, are not simulated.
- The samples of sections 3 and 6 were run in a cloud workspace from the installed source with the same compiler version. The pilot is
  confirmed on WSL; `run_model_d.sh` repeats section 6 there.
- The resonance-line profile was not varied, only the photon yield.

## 8. Reproduce on WSL (about 5–10 min, 40 MB, new output directory)

```bash
cd "$HOME/na6p/src/NA6PRoot-response-study"
git fetch origin dev/claude-photon-avalanche-20261227
git worktree add --track -b dev/claude-photon-avalanche-20261227 "$HOME/na6p/src/NA6PRoot-photon-avalanche" origin/dev/claude-photon-avalanche-20261227
bash "$HOME/na6p/src/NA6PRoot-photon-avalanche/test/mwpc-stage-c/cathode-ion-reference/photon-avalanche/run_photon_audit.sh"
```

Expected last lines: three rows with "0 differences from the archive", then `PASS`.

| File | Purpose |
|---|---|
| `photon_ancestry.cc` | instrumented probe: full census, ancestry, geometry check, dumps |
| `run_photon_audit.sh`, `check_against_pilot.py` | pilot rerun and exact comparison |
| `run_model_d.sh`, `model_d_analysis.py`, `model_d_20261227/` | model D: rerun, analysis, per-event results |
| `event_display.py`, `campaign_analysis.py` | figures |
| `gas_tables.cc`, `gas_tables.txt` | cross-sections and de-excitation table as implemented |
| `pilot_gn65afh1/`, `campaign_20261227/` | per-event results (sample seed bases: A 31000000, B 21000000, C 11000000 + chunk × 72648; 2 per position per chunk) |

## 9. Sources

- Fischer, Okuno, Walenta, IEEE TNS 25 (1978) 794: https://www.osti.gov/servlets/purl/5228598
- Okuno, Fischer, Radeka, Walenta (1978), BNL-25258: https://www.osti.gov/servlets/purl/6512594 (read from a poor scan; plotted values not extracted)
- Groh, Schenuit, Spitzer, NIM A 293 (1990) 537: https://www-library.desy.de/preparch/desy/postpr/1990/desy90-023.pdf
- Şahin, Kowalski, Veenhof, NIM A 768 (2014) 104: https://doi.org/10.1016/j.nima.2014.09.061 (0.57 and 0.61–0.62 evaluated here from its two fits)
- Garfield++ forum thread: https://root-forum.cern.ch/t/avalanche-photons-in-garfield/65003

## 6k. Width of one single-electron avalanche: definitions and an ALICE-gas check (2026-12-29)

Folder `single_electron_width_20261229/`. Own width = circular SD of the ion birth angles about the centroid of that one avalanche. No ion repulsion.

- No direct measurement of a single-electron own width was found in the literature. Existing data are many-electron or inferred through a waveform fit.
- Okuno counter (simulation, 1900 V): own SD 17 deg, landing scatter 23 deg, 227 electrons together 28 deg. The sum saturates above about 20 electrons.
- Okuno data stay 45-53 deg FWHM (in quadrature) above the simulation, including ion repulsion at 1800-2000 V. If ALL of that were assigned to the
  single avalanche its SD would be 26-27 deg instead of 15-17. This is a bound under that assumption, not a measurement.
- ALICE-like cell (Ne/CO2/N2 85.7/9.5/4.8, 20 um wire, `alice_ne.cc`, no gating grid, 1000-2000 electrons per setting): own SD 24.1-24.6 deg for
  mean gains 1,400-7,200, no dependence on voltage. Penning 0 / 0.57 / 0.8 at 1460 V: 23.4 / 24.5 / 25.0 deg. About the first-ionisation direction: 26-27 deg.
  Schindler (thesis 2012, p. 56) quotes 33-37 deg from microscopic simulation, definition not stated; Rossegger & Riegler infer 50-120 deg from cosmic-muon ion tails, rising with gain.
  Neither our simulation nor Schindler's reproduces that rise. OPEN: missing physics (photon-mediated Penning transfer is Schindler's hypothesis) or the inference method.
- Not checked: the full text of Rossegger & Riegler, GlueX (Pentchev), Charpak 1978. Landing scatter in the ALICE-like cell (79 deg, starts uniform across the cell) is NOT comparable with their 35-40 deg.

`okuno_animation_20261229/`: animation of one simulated 55Fe event in the Okuno counter (1900 V, 227 electrons, seeds 900000000 + 1009 i, model A, no repulsion, no photons).
`gen.cc` makes the event, `prep.py` the page data (unzip `event.json.gz` next to `index.html`, serve over http). This event: own SD 17.5, landing 20.6, all ions 27.9 deg.

Electron angles about the wire centre at 5 wire radii (63.5 um; `cross.cc`, one electron per primary, 4000 primaries, 3866 crossing): SD 24.1 +- 0.3 deg; the animated event 21.5 +- 1.1 (220 of 227).
On the way in: 3.4 / 6.8 / 9.9 / 13.6 / 18.5 deg at 5 / 2 / 1 / 0.5 / 0.2 mm. Multiplication has already started there: 6.3 electrons cross per starting electron (mean).

## 6l. Diffusion off, gas comparison, Okuno Fig. 5(a), ion paths (2026-12-29)

Folder `diffusion_and_repulsion_20261229/`. Pages: `okuno_animation_20261229/` (now with drift diffusion on/off) and `page/` (ion repulsion; unzip the json files, serve over http).

- Drift diffusion off (10 mm to 0.2 mm; full tracking below), Okuno 1900 V, 1162 avalanches, no repulsion: all ions SD 21.9 +- 0.2 deg (51 FWHM) instead of 28 (64-69 FWHM); own SD unchanged at 17.
- Okuno Fig. 5(a), 10 % CH4, read off the plot, same collected charge, our 20 deg resolution added: 81/89/112 deg against 94/105/129 at 1800/1900/2000 V (ratio 0.85-0.87; two events per setting).
- SD of electron angles at 0.2 mm, same field and wire: Ar/CO2 70:30 8.9 +- 0.2, Ar/CH4 70:30 15.5 +- 0.4, Ar/CH4 90:10 18.5 +- 0.2 deg (tracked). From Magboltz DT, integral DT^2/r^2 dr: 9.5 / 14.9 / 18.1 deg.
  At 5 wire radii: 15.0 / 20.9 / 24.1 deg. In Ar/CO2 12 % of the electrons did not reach 5 radii (2 % and 3 % in the others).
- Ion paths: the sideways shift is ~0 in the middle of the cloud and largest at 40-60 deg from it (about 4 / 10 / 19 deg at 1800/1900/2000 V), smaller again for the few ions farther out.

## 6m. How well is the single-avalanche SD in Ar/CO2 70:30 known? (2026-12-29)

Folder `sd_confidence_20261229/`. 30 um wire, 2100 V field of the design cell, start at 1 mm, avalanches with >= 256 ions, median own SD.

- Reference 14.4 +- 0.15 deg. Isotropic scattering 14.2, flat / Green-Sawada energy sharing 14.0 / 14.3, Penning 0: 13.3, Penning 0.80 at 723 Torr / 25 C: 14.6, 1800 V: 13.9. Photons (model C, section 6j runs): 15.4 +- 0.4 with a tail (13 of 95 above 25 deg).
- New benchmark: Okuno Fig. 11, 241Am at very low gain (photons and repulsion negligible), pure CH4, wire 12.7 / 25.4 / 127 um: simulated 67 / 54 / 29.5 deg FWHM; measured 77 / 61 / 33 raw, 74 / 58 / 26 after removing 20 deg.
  Ar/CH4 90:10, 12.7 / 25.4 / 50.8 / 127 um: simulated 93 / 79 / 67 / 46; measured 109 / 93 / 72 / 53 (resolution removed). Simulation/measurement 0.85-0.93 and 0.90-1.12; error bars about 8 deg. This tests whole events, not one avalanche.
- arXiv 2611.26308 (GridPix, Ar/CO2 70:30, 500 V/cm): best-fit transverse D is 0.88 of Magboltz, partly degenerate with other smearing. Low field only.
- Working value: 15 deg, judged range 14-18 deg (about 35 deg FWHM), without ion repulsion. The range is a judgement, not a statistical interval. OPEN: the photon tail in Ar/CO2 is not tested by any data found.

## 6n. ALICE ion tails: independent review (2026-12-29)

Folder `alice_review_20261229/` (`ALICE_review_Claude.md`). CORRECTION to 6k: `alice_ne.cc` had the cathode wires directly above the anode wires. With the published half-pitch offset (`alice_ne2.cc`) the centroid scatter is 19-21 deg (not 79) and all ions 32-33 deg; the own SD is unchanged (24.1-24.6).

- Forward model of the measured pulses reproduces the published total width (54-90 against 60-102 deg). A narrow core plus ions spread all around the wire fits equally well, so the tail does not measure the core width.
- The narrow simulated cloud alone does not fit, nor with a constant offset. Extra ions on the pad side are needed, rising with voltage.
- Charpak et al. 1978, Fig. 11 (100 um wire, Ar/iC4H10/methylal, 3.7 kV, near the streamer transition): 35 deg SD after removing the 24 deg strip width, primaries per event not stated. `charpak.cc` at lower fields (gain 420 / 3570, no repulsion): 11-12 deg. Not a like-for-like comparison.

## 6o. Do wider avalanches or a uniform ion halo change the reconstructed position? (2026-12-29)

Folder `angular_replay_20261229/` (`ANGULAR_REPLAY_RESULTS.md`). 977 archived muons and 35,147 native crossings, frozen central33 kernel; baseline closure 4e-15.
20 % of the ions spread evenly, 200 ns: u shifts by 56 um RMS (spread 590 um), spread +22 um after refitting the parallax, +3 um with a refitted cell correction; parallax height -19 %; w unchanged. Own SD 20 deg: 7 um. LUT2 unchanged.

## 6p. Cluster size against threshold, and the beam-test chamber with its real pads (2026-12-29)

Folder `cluster_threshold_20261229/`. Design cell, 200 ns: 4.6 / 3.2 / 2.2 strips at 1 / 2 / 3 % of the anode charge; U and V both found in at least 99 % of crossings up to 3.5 %, 95 % up to 4 %.
Prototype 3: one coordinate has 2.4 mm strip pitch and tan alpha 0.6, not 1.2 mm and 0.3. Comparison with Run 96 is not in git.

## 6q. Summary presentation (2026-12-30)

A 25-slide summary of sections 1-6p was made as a private slide deck (not in git, because it shows measured Run 96 values). No new simulation.
Two values were rechecked from the raw tables while making it:
- Okuno counter, 25.4 um wire, same gain of about 20,000 (Ar/CH4 90:10 at 2000 V, Ar/CO2 70:30 at 2300 V): own SD 17.2 / 15.2 deg (median), charge-weighted landing scatter 22.3 / 11.7 deg.
- Seed 57206: first cloud SD 14.8 deg, photon-born ions 14.9 deg, all ions 51.2 deg.
