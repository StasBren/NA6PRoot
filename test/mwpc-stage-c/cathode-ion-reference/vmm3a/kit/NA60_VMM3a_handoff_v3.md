# VMM3a response for the NA60+/DiCE MWPC

Implementation brief for Claude • revised for the central33 binary archive • 22 December 2026

**First task.** Use **200 ns**, **3 mV/fC**, and three separate discriminator settings of **40, 60 and 80 mV**. Replay muon_0587 and the updated 977-event K2A archive through CR-RC³ and the nominal three-pole VMM model, holding all detector inputs fixed. Save unthresholded channel peaks first. Apply each threshold to the same events.

**Working geometry.** Use 3 mm of gas on each side of the anode plane, 3 mm anode pitch and two instrumented cathodes. The stereo angles relative to the perpendicular to the wires have tangent ±0.1. Preserve the current U/V sign convention. The archived study used 1.7 mm strip pitch, 30 µm wires, +2100 V and Ar/CO₂ 70:30. Check these against each run manifest before comparing. Keep this readout independent of the historical single-sided prototype.

## Start here — correct archive for the 977 muons

Use the WSL run folder `~/na6p/primary_lut_2100_runs/pi_c33_977_v1/run/`. This path comes from the [project run report](https://github.com/StasBren/NA6PRoot/blob/a1b1c41f7ffe677da7e5aca60f533da2a337d6de/test/mwpc-stage-c/cathode-ion-reference/primary-lut/PI_CENTRAL33_977_WAVEFORMS_20261204.md). Check its present location with the commands below. The report records 977 STRICT events, zero omitted charge and about 64.6 MB of binary data. **The standard pi_c33_977_v1_send.tar.gz deliberately excludes waveforms.f32.** The kit contains code and the older regression CSV only.

The three replay inputs are `run.json`, `events.csv` and `waveforms.f32`. The repository's [mip_chain_c33.py](https://github.com/StasBren/NA6PRoot/blob/a1b1c41f7ffe677da7e5aca60f533da2a337d6de/test/mwpc-stage-c/cathode-ion-reference/primary-lut/mip_chain_c33.py) implements Run.waves and additionally reads clouds_flagged.csv. Use that reader in the repository or the supplied stand-alone adapter. Do not look for per-event CSV pairs in the updated archive. Each record at wf_offset stores dense U/V ion currents followed by sparse prompt-electron contributions. Add each prompt contribution once, accumulating duplicate indices. Values are fC/ns. Use 700 bins of 10 ns. For saved integrals the 25 ns label actually covers the first two bins, through 20 ns. This convention has no effect on the direct waveform replay.

From the unpacked kit in WSL, with Python 3.10+ and NumPy, run these commands. The tests work without the archive. The remaining commands read the WSL files in place. Use a fresh output directory.

~~~bash
python3 vmm_reference.py --test
python3 central33_replay.py --test
R="$HOME/na6p/primary_lut_2100_runs/pi_c33_977_v1/run"
ls -lh "$R"/{run.json,events.csv,waveforms.f32}
python3 central33_replay.py --check --run "$R"
out=$(mktemp -d)
echo "$out"
python3 central33_replay.py --event muon_0587 --step 0.25 --run "$R" > "$out/example.csv"
python3 central33_replay.py --all --run "$R" > "$out/paired_200ns.csv"
~~~

If the directory is missing, locate `waveforms.f32` under `~/na6p/primary_lut_2100_runs` and validate its parent with `--check --run PATH`. Compare the updated control with the adjacent `analysis/mip_events.csv` where available. Keep the bundled older `mip_events.csv` separate. The binary check compares the ID set, kernel ID, run completion, class, omission, file offsets, strip labels and integrated currents. It does not require the old 48 rejected events to be absent. All 977 are required here.

The adapter prints counts to stderr and paired per-plane values to stdout, using the original 0–7000 ns mesh and 200 ns by default. Compare peak amplitudes on a 1 ns mesh first and repeat at 0.25 ns where needed. The readout diagnostic assumes one channel per strip, positive pulse polarity, nominal 3 mV/fC, no noise and no coincidence window. The threshold definition is provisional. Save unthresholded outputs independent of it. Keep the implementation in a new development branch with WSL commands for review. No merge.

## Beam-test settings and simulation checks

The electronics colleague confirmed 200 ns and reported the three thresholds at nominal gain 3 mV/fC. The wider gain range of roughly 1–16 mV/fC was recalled tentatively. No measured transfer function, calibrated gain or measured efficiency is available. The settings come from the beam tests. This simulation uses the double-sided geometry above. Record the actual chamber, HV, gas and mapping separately before comparing with data.

**Assumption to confirm.** Treat each voltage as the magnitude of the discriminator excursion from the channel baseline in the signal direction. Confirm whether it refers to the effective threshold after trimming. If it denotes an absolute voltage or software code, use the measured baseline and conversion before applying a cut. For the nominal linear gain, divide this excursion by 3 mV/fC to get an equivalent peak input charge. The VMM operates on individual channels, so leave the plane sum out of the discriminator decision.

| Setting | Equivalent peak | U passes | V passes | Either passes | Both pass |
|---:|---:|---:|---:|---:|---:|
| 40 mV | 13.33 fC | 256 | 259 | 277 | 238 (25.6%) |
| 60 mV | 20.00 fC | 105 | 102 | 116 | 91 (9.8%) |
| 80 mV | 26.67 fC | 53 | 51 | 58 | 46 (5.0%) |

**Regression check only.** These are counts out of 929 usable events in the older `mip_events.csv`. Select `k2a_usable=True`. For each plane compare 3 times its stored `tp200_lead_peak_fC` against the threshold in mV. Require the two cuts in the same event for “both”. This calculation uses the saved leading strip in each plane, CR-RC³ shaping and no noise, time coincidence or neighbour logic. It gives no measured detector efficiency. The pooled median of the two planes' recorded leading-strip peaks is 9.36 fC-equivalent, or 28.1 mV. Do not rescale strip amplitudes by the estimated change in the plane sum.

**Example to reproduce.** For muon_0587 the stored leading U and V peaks correspond to 27.0 and 28.1 mV, while the plane sums correspond to 92.4 and 96.3 mV. Applying the discriminator to the plane sums would give the opposite outcome at all three settings.

**Production comparison.** For each run and each threshold, find the largest signal-direction excursion over all mapped channels per plane. Record above-threshold, forced-neighbour, and masked status separately. First report U, V, either and both over the same full set of valid events, with no timing cut. Then apply timing and reconstruction selections separately. Keep failed simulations in the accounting. Inspect per-channel analog spectra, cluster size and centroid residuals before and after cuts. Leave absolute gas gain and electronics gain as separate parameters. Do not tune either to an assumed efficiency. A triggered-only data sample can help compare conditional spectra but needs an independent track denominator for absolute efficiency.

## 1. Expected effect and current evidence

The **100 ns** study below is a secondary control. On the older 929-event sample, replacing the CR-RC³ shape alone raised the estimated mean plane peak from about 11.6% to about 12% of the avalanche ion charge. The shift is about **+0.4 percentage points**, or **+3.7% relative**. This is a simulation estimate for a linear front end. The actual response of a populated hybrid remains unverified.

For event e and plane p, form the signed sum of all strip currents including prompt electrons, shape it, take its peak, and divide the resulting fC-equivalent value by that event's avalanche ion charge. Average these ratios equally over events and both planes. These percentages describe a pulse height relative to a charge calibration. They do not measure the fraction of ions that have arrived at a cathode.

| Nominal peaking time | Saved CR-RC³ | Coarse CR-RC³ | Coarse VMM | Relative change on coarse inputs | Change with target peak withheld, two fits |
|---:|---:|---:|---:|---:|---:|
| 25 ns | 6.231% | 6.106% | 6.456% | +5.73% | +7.50%, +7.81% |
| 50 ns | 8.890% | 8.632% | 9.104% | +5.46% | +4.83%, +4.90% |
| 100 ns | 11.581% | 11.384% | 11.800% | +3.65% | +3.74%, +3.75% |
| 200 ns | 14.290% | 14.111% | 14.518% | +2.88% | +2.89%, +3.04% |

**Evidence and limits.** The saved file `mip_events.csv` has 977 rows, of which 929 have usable K2A results. I used these 929 events and 1,858 plane records. The updated slide deck reports 977 successful events with a revised kernel. The missing 48 in the older calculation include high-charge events, so recover them for gain and saturation studies. The following calculations use summaries because the original 10 ns strip waveforms were unavailable here. These earlier interpolation estimates are superseded by direct replay once the binary is available.

- **Coarse calculation.** Difference the cumulative ion and electron charges at 0, 25, 50, 100, 200, 500, 1,000, 2,000, 5,000 and 7,000 ns. Use constant signed current in each interval and a 1 ns peak search for both filters. Compare the two filters on identical inputs. Coarsening alone lowers the CR-RC³ result by 1.25–2.90% relative. Moving only the first interior edge to 20 or 30 ns as a timing stress test gives +4.94 to +6.53% at 25 ns and +3.50 to +3.81% at 100 ns.
- **Withheld peak check.** For each target setting separately, leave out its saved CR-RC³ peak and time. Fit the first 500 ns in 10 ns signed bins using cumulative charges at 50, 100, 200 and 500 ns, the other three CR-RC³ peaks, and approximate zero derivatives at their times. Use first- or second-difference smoothing. Keep the same coarser tail. For first-difference smoothing the median absolute relative error in predicting the withheld CR-RC³ peak is 6.66%, 0.43%, 0.11% and 0.05% in increasing peaking-time order. At 100 ns the corresponding VMM estimate is 12.027% versus 11.592% for the predicted control.
- These fits reuse the same events. Their spread tests sensitivity to missing information and is not a confidence interval. The 25 ns result especially needs the original waveform and finer-bin convergence tests. No strip-level efficiency or resolution follows from these plane sums.
- **Single-event check.** For muon_0587 U at 100 ns, the saved control is 25.131 fC-equivalent. Coarse reconstruction gives 24.759 for CR-RC³ and 25.636 for VMM. The difference between the latter two isolates shape on the same coarse input. Never use 25.636 as a required value for the original waveform.

## 2. Linear front end

The VMM3a user guide describes a third-order delayed dissipative feedback shaper. The corresponding idealized pole structure, up to gain, is [1–3]

$$
H(s) \propto \frac{1}{(s+p)[(s+r)^2+\omega^2]}.
$$

For poles at $-p$ and $-r\pm i\omega$, partial fractions give the real residue $1/[(p-r)^2+\omega^2]$ and complex residue $1/[2i\omega(p-r+i\omega)]$ plus its conjugate. Inverse transformation gives a real exponential plus a damped sine and cosine. The reference uses the rounded residues and poles together from ATLAS [2] to make numerical comparisons reproducible.

Set $x=1.5t/T_p$. For $t\ge0$ use

$$
f(x)=1.584 e^{-1.263x}+ e^{-1.149x}
[-1.584\cos(0.786x)+0.230\sin(0.786x)].
$$

$$
h(t)=f(x)/0.16824815448009262,\qquad h(t<0)=0.
$$

- The positive sine sign follows from the imaginary part of the residue being −0.115. This matters for the rise time. The ATLAS implementation uses 0.786. A 2024 presentation [3] quotes 0.789. Keep the ATLAS coefficient set together.
- The maximum is at $x=1.48361257733$, hence $t_{max}=0.98907505T_p$. The optional `matched` variant sets $x=1.48361257733 t/T_p$ to align the impulse peak exactly. With the coarse inputs it changes the 100 ns comparison from +3.65% to +4.02%. Do not silently mix the two time scales.
- Use unit **peak** calibration. A delta injection of 1 fC produces a peak of 1 fC-equivalent or G mV for gain G in mV/fC. The normalized VMM area is 1.617914 times the nominal peaking time. The reference CR-RC³ area is 1.487818 times that time. The extra weight on a slow current explains why the VMM estimate can rise even at fixed impulse gain.
- **Omit the ATLAS Micromegas factor** min(1, Tp / 150 ns). That model approximates ion flow for its detector. K2A already supplies the time-dependent ion current. Applying both would count the finite ion drift twice. Also omit the ATLAS absolute prefactor when using unit peak and a separately calibrated G.

For each electronics channel k, sum all connected signed currents before applying the front end. With a fixed readout polarity $s_k=\pm1$, use

$$
V_k(t)-B_k=s_k G_k\int I_k(u)h(t-u)\,du+n_k(t).
$$

Here B is the baseline, n the filtered noise, I in fC/ns, t in ns and V in mV. In the linear comparison use G=1, B=0 and zero noise. Retain the polarity convention that makes the reference signal positive. Never rectify individual bins or strips.

**Exact integration for current bins.** For input bin charge $q_j=I_j(b_j-a_j)$, use $F(t)=\int_0^t h(u)du$ for positive t and zero otherwise. Sum

$$
y(t)=\sum_j q_j\frac{F(t-a_j)-F(t-b_j)}{b_j-a_j}.
$$

In F replace every term $A e^{\lambda x}$ by $A\,\mathrm{expm1}(\lambda x)/\lambda$ and multiply by $T_p/(1.5 f_{max})$ for nominal scaling. This avoids impulses at bin centers. For the control, $h_0(t)=(t/T_p)^3\exp[3(1-t/T_p)]$ for positive time. Zero-pad any FFT equivalent. A finer output mesh cannot recover sub-bin input timing.

## 3. Implementation order

1. **Reproduce the existing chain.** Use the binary archive above and its signed U/V strip labels. Match the saved central33 analog control before digitization. The older dashboard CSV layout belongs to a different run.
2. **Separate three observables.** Report peak of the plane sum, largest strip peak, and sum of individual accepted strip peaks separately. The first is for the legacy comparison. Electronics measures the individual channels. A sum of maxima can exceed the maximum of the sum. Keep global maxima for old plots and the first qualifying local peak after a crossing for detector hits.
3. **Apply the nominal filter.** Start at 200 ns and scan 25, 50 and 100 ns as controls on identical events. Search at 1 ns, then 0.25 ns for convergence. Extend output beyond the final bin and flag peaks near the input boundary. For production, precompute convolution weights per grid and peaking time or use one real and one complex exponential recurrence. Keep the reference implementation independent.
4. **Add the channel mapping.** Use the actual cathode-to-connector-to-chip map. For multiplexing sum the connected currents before thresholding and propagate their input capacitance. Neighbour logic follows electronics channels. Verify physical strip adjacency, cross-chip connections and U/V boundaries before using it in reconstruction.
5. **Add calibration and discriminator logic.** Preserve both analog and digitized records. Apply baseline, polarity, gain, noise, threshold and trim, then peak capture and timing. Tag forced neighbours separately. Calibrate PDO versus injected charge and TDO versus phase. Track saturation and reset explicitly.
6. **Validate the experiment observables.** For each plane compare hit efficiency, cluster size, centroid residuals, U/V asymmetry and time walk versus charge, wire offset and track angle. Pair events by ID for both filters. Report missing events, medians, tails, overflow and dead-time losses. Bootstrap by muon with both planes together if quoting sampling errors. Treat sub-bin timing, mobility, gain, calibration and model choice as separate systematics.

## 4. Hardware parameters and what to measure

The proposal specifies continuous operation, 40 MHz clock, 10-bit amplitude, 8-bit fine time, a 12-bit clock tag, four buffered records per channel and an approximate 240 ns dead time [4]. The following are chip capabilities or proposed studies. No run-specific register dump was identified.

| Control | Model or measurement |
|---|---|
| Gain | Available 0.5, 1, 3, 4.5, 6, 9, 12 and 16 mV/fC. Use 3 mV/fC for the beam-test comparison. Treat other settings as sensitivity tests with their own thresholds. Tag all outputs with the actual nominal setting and fitted slope. |
| Pulse polarity and coupling | Confirm input polarity, coupling, protection network and strip capacitance on each side. Fit a separate response if the board alters the pulse. |
| Threshold | 10-bit global threshold DAC and 5-bit per-channel trim. Convert thresholds relative to each baseline with measured slopes. A DAC code alone gives no threshold in fC. |
| Noise | Measure random-trigger or analog baseline traces with the chamber connected and acquisition on. Fit RMS, temporal correlation and common-mode covariance by board. Convert ENC to fC with 0.0001602176634 fC per electron. Keep the reported voltage thresholds fixed during the main noise scan. For sensitivity only try 500, 1,000 and 2,000 electrons RMS with 4, 5 and 6 sigma thresholds. Avoid independent noise draws on each arbitrarily fine time sample. |
| Timing | Record threshold or peak timing (`srat`), TAC range 60, 100, 350 or 650 ns and actual clock phase. In threshold mode interpolate the first valid rising crossing. In peak mode time the captured peak. The fine ramp stops at the relevant next clock edge. Calibrate its direction, slope, offsets and rollover. A 25 ns clock period is not a 25 ns timing resolution. |
| Neighbours | Test `sng` off and on, including below-threshold adjacent channels. Verify whether neighbour records survive downstream filtering. Compare cluster edges and centroid bias. |
| Tail and recovery | Record `stlc` (mild cancellation), `sbip` (bipolar shaping), `srec` (large-charge recovery) and `stgc` (extreme-charge compensation). The guide gives `stlc` precedence over `sbip`. Do not infer two known filter constants from the phrase “mild or strong”. |
| Dead time | Compare a simple proposal-level 240 ns veto with a calibrated busy interval. In continuous mode the nominal 10-bit conversion takes about 200 ns **from the peak**. Reset normally waits for both converters. Include configured conversion times, rearming and clock phase. Do not add 240 ns on top of the conversion latency. |
| Dynamic range | Determine the linear region and plateau with charge injection at each gain. Fit PDO offset, slope and residuals. A 10-bit code space does not specify full-scale fC. Flag analog compression, ADC clipping and late recovery separately. Deep saturation can shift or lose the peak [5]. |

**Single-channel scale.** At 200 ns the old leading-strip 99th percentile is 55.19 fC-equivalent, about 165.6 mV at nominal gain 3. Check the upper tail again after recovering all 977 events. Use a measured pulser calibration before assigning an ADC saturation point.

**Tail suppression and baseline restoration.** Initially use the nominal linear response with no extra cancellation or recovery parameters. It includes the small undershoot implied by the rounded poles. For each actual setting record baseline-subtracted analog monitor pulses at multiple injected charges, representative capacitances, both cathode chains and all four peaking times. Record the source pulse width and account for test capacitance and monitor bandwidth. Compare peak time, width, normalized late tail, undershoot and time within one measured baseline RMS. Vary delay and charge ratio for a second pulse, including a long detector-like current [5]. A fast test pulse alone misses the MWPC ion tail. If normalized traces collapse, convolve with the measured kernel in place of the nominal one. If recovery depends on amplitude or history, characterize it separately with paired pulses. Keep the raw K2A tail intact.

**Calibration wishlist.** Proceed with the nominal run now. For future validation look for the SRS/VMM configuration export plus firmware version, maps, baseline and threshold scans, test-pulse amplitude and delay scans, measured injected charge, strip capacitance or a representative loaded board, and paired-pulse recovery data. The exact board transfer function and operating point cannot be determined from the geometry.

## 5. Tests and deliverables for Claude

Run with Python 3.10+ and NumPy. For large matrix calculations a single BLAS thread usually suffices. Do not use Python's optimization flag for the self-tests.

~~~sh
python vmm_reference.py --test
python vmm_reference.py --summary mip_events.csv
python central33_replay.py --test
~~~

The summary command reproduces the historical sensitivity table including the alternative 20 ns boundary. The legacy --event mode in vmm_reference.py expects per-event CSV files. Use central33_replay.py for the updated binary.

| Check | Expected result |
|---|---|
| Causality and delta injection | Zero before t=0. A 1 fC impulse has a 1 fC-equivalent peak at 0.98907505 Tp for nominal VMM. |
| Nominal response samples | At t/Tp = 0.25, 0.5, 1, 2, 3 obtain 0.26591435, 0.66637520, 0.99986310, 0.45601941, 0.07839760. |
| Exact bins | Split any constant bin in half with equal charge halves. The result is unchanged. Signed-bin analytic results must agree with independent quadrature to 2 × 10⁻¹¹ fC on the included inputs. |
| CSV integration | Test a negative strip ID, a prompt-only strip and both cathodes. Verify summed signals before taking maxima. Fail on a time-axis mismatch. |
| Legacy control | On matching archived waveforms, muon_0587 U peaks should round to 13.98, 19.52, 25.13, 30.80 fC-equivalent and V to 14.46, 20.16, 26.04, 32.08. Diagnose kernel, window and mesh differences before applying any correction. |
| Production equivalence | Suggested numerical target on a shared mesh is relative peak error below 10⁻⁵ or absolute error below 10⁻⁶ fC for tiny pulses. Investigate a timing shift above one mesh interval, except for tied maxima. |
| Sampling | Compare 10, 5, 2 and 1 ns **regenerated** inputs on the same avalanches where available. Separately compare 1 and 0.25 ns output meshes. Test threshold and peak times, especially at 25 ns. |
| Channel logic | Sweep a pulse through threshold, then a masked neighbour, a chip boundary, ADC compression and two pulses across the reset interval. Test clock rollover and buffer overflow separately. |

Return the configuration and input hashes, test log, one paired event table, one summary by peaking time, and overlays for the plane sum and leading strip of muon_0587. Include a separate loss breakdown for noise, threshold, saturation, dead time and buffering. State which effects are measured, assumed or disabled.

## Sources

1. G. Iakovidis, [VMM3a User Guide, ATL-MUON-PUB-2022-002](https://cds.cern.ch/record/2807691/files/ATL-MUON-PUB-2022-002.pdf), introduction, register tables 5–6, §7.2. Hardware controls and continuous acquisition.
2. ATLAS, [VMM_Shaper.cxx](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d3/d0c/VMM__Shaper_8cxx_source.html), source lines 11–61. Nominal coefficients, phase convention and Micromegas ion-flow approximation.
3. G. Iakovidis, [2024 MPGD electronics lecture](https://indico.cern.ch/event/1413681/contributions/5998161/attachments/2880730/5046799/2024_06_19_MPGDElectronics_Iakovidis.pdf), “The VMM Shaper”. Partial fractions and pulse response. See also [VMM3a, an ASIC for tracking detectors](https://cds.cern.ch/record/2693463/files/ATL-MUON-PROC-2019-009.pdf), §2.
4. NA60+/DiCE, [SPSC-P-373](https://cds.cern.ch/record/2932302), §2.4.6, pp. 48–50. Proposal parameters.
5. [A detector-emulation method for realistic readout-electronics tests](https://arxiv.org/abs/2104.11012), especially Fig. 5. VMM3a sTGC measurements illustrate saturation and rearming mechanisms. Their numerical efficiencies are detector-specific.
6. [VMM3a hybrid noise measurements](https://indico.cern.ch/event/911950/contributions/3912259/attachments/2061282/3465378/rd51talk_EmorfiliTerzimpasoglou.pdf). ENC methodology and the dependence on operating conditions.
7. Project sources in the heavy ion lab folder include `One muon through the 2100 V MWPC updated.pptx` (slides 2, 7–14 and 34–36), `mip_events.csv` (older sample, row 570 for muon_0587), `mip_example_muon_0587.pdf` and `na60_strip_dashboard.py` (input schema). The filter comparisons use simulated data.
8. Beam-test settings supplied by the electronics colleague and relayed on 22 December 2026. Gain and threshold values are nominal.
