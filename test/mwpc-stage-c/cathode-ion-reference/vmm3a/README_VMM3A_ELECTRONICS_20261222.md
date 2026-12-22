# Electronics operating points: noise, thresholds, saturation, neighbours, peaking time — 2026-12-22

Branch `dev/claude-vmm3a-performance-20261222` (continues the Stage B–E work; nothing merged, no earlier output
overwritten). Inputs unchanged: the 977 accepted central33 muons (`pi_c33_977_v1/run`), the event extract, the
validated linear VMM3a response, the double-sided 3+3 mm geometry. No other shaper model is used.

Main question: can the chamber reach high both-plane acceptance and good spatial resolution with realistic VMM3a
settings, and how strongly does that depend on gas gain, noise, neighbour recording and saturation? Every number
produced here is a simulated acceptance or residual. None is a measured efficiency, and no hardware setting is
recommended without calibration.

Files:
- `vmm_electronics_c33.py` provides `scan`, `noise`, `binning`, `veff`, `summary` and `selftest`.
- `strip_capacitance.py` is the 2D field solve. Its result is in `results/strip_capacitance_20261222.json`.

## 1. External references

| quantity | value | source |
|---|---|---|
| gains | 0.5, 1, 3, 4.5, 6, 9, 12, 16 mV/fC | VMM3a papers, NSW specification |
| peaking times | 25, 50, 100, 200 ns | same |
| baseline | stabilised, band-gap referenced at 160 mV | Iakovidis et al., *The VMM3a ASIC* (IEEE TNS) |
| threshold DAC | 10-bit global, absolute output: 0.793 mV/count + 18.1 mV; 5-bit per-channel trim in ~1 mV steps | same |
| output maximum | test pulses measured up to the chip maximum of 1200 mV; 10-bit ADC (ENOB ≈ 8) | Terzimpasoglou, arXiv:2206.09968; Iakovidis et al. |
| ENC, bench | ≈ 300 e + 8 e/pF (16 mV/fC, 200 ns); ≈ 400 e + 8 e/pF (6 mV/fC); +250 e for 30 pF at 16 mV/fC; ~16 % spread between chips | arXiv:2206.09968 |
| ENC, in a system | ≈ 1000 e with no detector attached (3 mV/fC, 200 ns, HYDRA TPC) | arXiv:2606.22607 |
| ENC, requirement | ≈ 3000 e at 200 pF and 200 ns; ≈ 6250 e at 200 pF and 25 ns | ATLAS NSW electronics specification |
| neighbour logic (`sng`) | forces a measurement on the first-order neighbours of a triggered channel, independent of their threshold; can extend to adjacent chips through bidirectional I/O | VMM3a user guide and IEEE paper |
| dead time | ≥ 200 ns after a peak; ≈ 250 ns with the 10-bit ADC | NSW specification, IEEE paper |
| beam telescope | 9 mV/fC, 200 ns, threshold ≈ 10 000 e (1.6 fC); neighbour logic helps only at low gain and worsens resolution at high gain | arXiv:2402.03899 |
| MPGD beam tests | 3 mV/fC, 200 ns, thresholds ≈ 10 / 30 mV, i.e. (2–6)·10⁴ e, about 10× the oscilloscope noise; ADC saturation at 1023 counts at high gain | arXiv:2511.00929 |

The CDS copy of 2402.03899 and the MPGD-HCAL slides could not be fetched from here. The arXiv copy of 2402.03899 was
used instead. The ENC-versus-capacitance slides (Terzimpasoglou, RD51 2021) give their values only as plots, so the
numbers above come from the thesis text.

The threshold DAC output is absolute, not relative to the baseline. The beam-test values of 40/60/80 mV are
therefore still interpreted provisionally as excursions above baseline, as requested. Their real definition and
gain dependence remain to be confirmed.

**Saturation limit used:** 1200 mV − 160 mV = **1040 mV above baseline**, with 800 mV as a reduced-linearity
sensitivity case. In input charge this is A_sat = V_sat / G_el (≈ 347 / 116 / 65 fC at 3 / 9 / 16 mV/fC). The
limit is labelled as derived, not measured for our configuration.

## 2. Strip capacitance (field solve)

`strip_capacitance.py` solves the 2D cross-section across the strips using finite volumes on a non-uniform grid
with layered dielectrics. All other strips are held at 0 V, because front-end inputs are virtual grounds. The
geometry comes from the repository: 1.7 mm pitch, 3 mm to the wires, 6 mm to the opposite cathode, 0.8 mm FR4 board,
6 mm honeycomb and a 0.15 mm skin.

Validation and convergence:
- Parallel-plate check: the solver agrees with the formula to 0.003 %.
- Mesh 10 → 5 µm: −0.6 %.
- 15 → 25 strips: +0.02 %.
- Far boundary 60 → 120 mm: −0.01 %.
- FR4 permittivity 4.0 / 4.8: −7 % / +7 %.

The repository does **not** fix the interstrip gap (the response model uses width = pitch) or whether there is a
ground plane behind the readout board (the Geant4 model has none). Both are therefore scanned.

C_total (pF/m), wire grid as its equivalent plane:

| gap | no back plane | back plane on the readout board (hypothetical) |
|---|---|---|
| 0.1 mm | 123 | 167 |
| 0.2 mm | 100 | 144 |
| 0.3 mm | 88 | 131 |
| 0.5 mm | 72 | 113 |

- Without a back plane, ≈ 90 % of the load is interstrip capacitance (44.6 pF/m to each neighbour at a 0.2 mm gap).
- The wire grid changes the result by < 0.5 %, whether it is modelled as a solid plane, an equivalent plane or not
  at all.
- Strip length: the repository does not say which chamber dimension the strips run along. The gas region is
  51.2 × 66.6 cm, plus the narrow MS0 at 30.7 cm. Detector capacitance:

| gap | MS0 (30.7 cm) | 51.2 cm | 66.6 cm |
|---|---|---|---|
| 0.2 mm, no back plane | 31 pF | 52 pF | 67 pF |
| 0.2 mm, with back plane | 44 pF | 74 pF | 96 pF |
| full range | | 22–111 pF | |

- Not computed, because no layout exists: routing on the 6.8 cm electronics extension (≈ 5–15 pF), connector, hybrid
  protection network and VMM input (≈ 3–10 pF). The hybrid's 470 pF protection capacitor is known to distort ENC
  versus C at large C.

**Total input capacitance:** about 40–130 pF, with a central estimate of 70–90 pF.

ENC model used for scaling (an assumption, stated in every output): ENC = 400 e + 8 e/pF × C × √(200 ns / Tp).
The intercept is taken as independent of Tp, and the C term scales like white series noise. It respects the NSW
requirement (e.g. 200 pF: 2000 e at 200 ns ≤ 3000 e; 4925 e at 25 ns ≤ 6250 e).

| C | 200 ns | 100 ns | 50 ns | 25 ns |
|---|---|---|---|---|
| 60 pF | 880 e | 1080 e | 1360 e | 1760 e |
| 100 pF | 1200 e | 1530 e | 2000 e | 2660 e |

The 1000 e and 2000 e benchmarks therefore bracket a quiet bench at our capacitance and a system with some excess
noise.

## 3. Noise model (`scan`, `noise`)

- **Intrinsic noise.** White Gaussian current filtered by the VMM3a response on the 1 ns grid. It is *not*
  independent per sample. Two independent sources are combined:
  - parallel (charge-current) noise, shaped by h(t);
  - series (voltage) noise, shaped by dh/dt.
  - The series fraction of the variance defaults to 0.8 (series noise dominates at 70–90 pF); 0 and 1 are
    sensitivity cases. The output rms equals ENC × 1.602·10⁻⁴ fC in the unit-peak calibration.
- **Common mode.** A fraction ρ of the variance is shared by all channels of a plane (same realisation). Default 0;
  sensitivity run at 0.3.
- **Baseline dispersion.** A static Gaussian offset per channel and realisation, in fC of input charge. Default 0;
  sensitivity run at 0.2 fC (≈ the 1 mV trim step at 3–6 mV/fC).
- **External pickup.** Not modelled, because no measured spectrum exists. Common mode stands in for its coherent
  part.
- **Realisations.** 10 per muon. The seed is SHA-256(seed | event | Tp), so runs are reproducible. One unit-noise
  draw per event is scaled for every gas gain and ENC (common random numbers, so differences between scenarios are
  smooth). Convergence is reported as first-half against second-half acceptance.
- **Noise-only windows (`noise`).** 1000 traces of 20 µs per peaking time and series fraction. Gates check unit rms,
  autocorrelation against the analytic kernel autocorrelation, and the upward crossing rate against Rice,
  ν = ν₀ exp(−θ²/2σ²). The accidental rate per channel and the expected accidental hits per plane in the association
  window follow from these.

## 4. Hits, thresholds, gas gain

- **Hit (VMM-like).** Inside the association window, the first local maximum of signal + noise that reaches the
  threshold: a first crossing followed by the peak finder. Its value is the recorded amplitude. The window covers
  every noiseless lead peak (data-driven: max lead peak time + Tp/2).
- **Genuine hit.** A hit within ±2 strips of the noiseless lead strip. Other hits are accidental and counted
  separately.
- **Thresholds.** These are physical input charge θ (fC), kept separate from the native-gain-equivalent θ/scale.
  Families:

| family | values |
|---|---|
| A (beam-test settings) | 40/60/80 mV at 3 mV/fC |
| B (physical charge) | 0.5–10 fC, plus finer points near the transition |
| C (noise-relative) | 4, 5, 6 σ |
| exploratory | 10/15/20/30 mV at every gain |

- **Gas gain.** 35 959 (native), 50k, 60k, 70k, 80k, with A_scaled = A_native·G/G_native (event-by-event
  fluctuations kept; a sensitivity approximation only). Noise and physical thresholds apply to the scaled signal.

## 5. Saturation, neighbours

- **Saturation.** Recorded amplitudes are clipped at V_sat/G_el for every gain and both V_sat values. The scan
  reports the change in u and w, the centroid bias and the cluster-charge ratio. `summary/amplitudes_mV.csv` gives
  the lead-strip median, P90, P95, P99 and maximum in mV for every gain, with the fractions of events and channels
  above the limit.
- **Modes, all non-recursive.**

| mode | strips recorded | amplitude |
|---|---|---|
| `ind` | triggered strips | peak finder |
| `ind_global` | triggered strips | maximum over the whole window (bias check) |
| `nb_gated` | + immediate geometric neighbours | the neighbour's maximum within ±Tp/2 of the triggering strip's peak time |
| `nb_global` | + immediate geometric neighbours | maximum over the whole window (the optimistic choice to be checked) |
| `nb_chip` | as `nb_gated` | no neighbour across a 64-channel chip boundary, random strip-to-channel offset per event |

  `nb_chip` is the case without inter-chip neighbour links. The real strip-to-channel mapping is unknown.
- **Reported per mode:**
  - acceptance;
  - clusters per plane, multi-cluster fraction, recorded channels per muon;
  - noise-only neighbours (forced and recorded where the noiseless signal is below σ);
  - σ68, RMS, bias and 3σ68 tails for u and w, with event-bootstrap errors;
  - the same statistics on identical subsets (events and realisations accepted in every mode).

## 6. Peaking time and input binning

- `scan --tp 25,50,100,200` repeats the analysis at fixed ENC (1000, 2000 e) and with ENC from the capacitance model
  (C = 50, 100, 150 pF).
- `binning` bounds the effect of the archive's 10 ns bin-averaged currents. The default (piecewise-constant current)
  is compared with:
  - all charge at the bin centre;
  - piecewise-linear current;
  - each bin's charge at an independent random time inside the bin (5 draws).
- Output-mesh convergence (0.25 against 1 ns) cannot test this, as noted in the review.

## 7. v_eff sign closure (`veff`)

From the existing `micro977/per_event.csv` (unthresholded VMM peaks), run here before the WSL commands:

| fit | result |
|---|---|
| reported, through the origin | U +0.295 ± 0.032 mm, V +0.164 ± 0.031 mm |
| with a free intercept | identical (intercepts 0.004 ± 0.004 strips) |
| **difference mode** (V−U)/2 against dw/dv | **−0.065 ± 0.009 mm**; robust: −0.064 (5σ68 clip), −0.057 (3σ68), −0.061 (\|dw/dv\| < 0.35), −0.065 (Theil–Sen) |
| **common mode** (U+V)/2 against dw/dv | **+0.230 ± 0.030 mm** least squares; robust: +0.047 ± 0.021 (5σ68 clip), +0.006 ± 0.018 (3σ68), +0.009 ± 0.044 (\|dw/dv\| < 0.35), +0.046 (Theil–Sen) |
| u-tilt terms | consistent with zero (± 0.15–0.5 mm, unconstrained with tan = 0.1) |

- The difference mode is the expected opposite-sign parallax. It reproduces the earlier 0.066 mm (100 ns
  integrated charge).
- The per-plane values decompose exactly: U = common + difference = 0.230 + 0.065 = 0.295; V = 0.230 − 0.065 = 0.165.
- The common-mode least-squares value is carried by 77 muons with |common residual| > 3σ68. Their mean charge is
  710 fC against 269 fC for the rest, i.e. δ-electron events. Without them the common slope is consistent with zero.
- The steep-slope bins drive it (slope > 0: 0.49 ± 0.04 mm; slope < 0: 0.02 ± 0.06 mm).

**Conclusion.** Both per-plane slopes are positive because a non-robust common-mode term from δ-electron tails is
added to the genuine opposite-sign parallax.

The WSL run adds two decisive checks from the extract (`*.moments.csv`, `*.primaries.csv`):
- it splits each residual into "where the avalanches are" (charge-weighted D_U/D_V) and "induction";
- it tests whether the outliers have a forward-shifted charge-weighted ⟨v⟩ of the ionisation, as forward-emitted
  δ electrons would give.

Centroid bias against strip phase (S-curve) is written to `centroid_bias_vs_phase.csv`.

## 8. Commands (WSL)

See the chat message for the ready-to-paste block. The outputs go under
`~/na6p/primary_lut_2100_runs/vmm3a_electronics_v1/`; every subcommand refuses a non-empty output directory.

## 9. Gates

**scan:**
- native gas gain from the extract equals 35 959.09;
- the association window covers every noiseless lead peak;
- noiseless counts reproduce 299/302/319/282, 131/126/140/117, 72/66/74/64;
- noiseless genuine both = both lead strips above threshold;
- acceptance falls with threshold in every configuration;
- neighbours never change noiseless acceptance;
- exit code 1 on any failure.

**noise:** unit rms, Rice rate at 3σ, autocorrelation.

**selftest:** records/first-hit logic, cluster ties, gated against global neighbours, chip boundaries, noise
generator (three series fractions, common mode), threshold bookkeeping, the ENC model, end-to-end scan / noise /
binning / summary on a synthetic sample, refusal to overwrite.

## 10. Assumptions and open uncertainties

1. Threshold definition (absolute DAC, provisionally read as above-baseline) and its gain dependence: to be
   confirmed with the electronics colleague.
2. ENC: benchmark scenarios. The capacitance model ENC = 400 + 8·C·√(200/Tp) is a scaling assumption. The real
   system ENC (grounding, pickup, hybrid protection) must be measured.
3. Strip capacitance:
   - The interstrip gap, a possible back plane and the strip direction are not fixed in the repository.
   - Routing and front-end contributions are ranges, not computed.
4. Saturation limit 1040 mV above baseline (800 mV as a sensitivity case). The non-linear range and the ADC
   equalisation are not modelled.
5. Noise spectrum: the series/parallel mix is assumed (0.8 series, scanned 0–1). There is no 1/f component and no
   measured spectrum. Pickup is represented only by common mode.
6. Gas-gain rescaling is linear: no space charge, saturation or change of avalanche shape.
7. Neighbours:
   - gated amplitude = the neighbour's maximum within ±Tp/2 of the trigger peak (a model of the forced peak finder);
   - the real strip-to-channel mapping and the inter-chip links are unknown.
8. Not simulated: timing, dead time, buffers, multiplexing, ADC quantisation, two-track separation. These were
   deferred as requested.
9. Statistics: 977 independent muons. Near 99 % the 68 % Wilson interval is about ±0.4 %. Ten noise realisations do
   not add independent muons.
