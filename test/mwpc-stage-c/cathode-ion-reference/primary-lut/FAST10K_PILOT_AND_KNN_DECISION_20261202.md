# 2100 V fast 100-muon pilot and training-only kNN selection

**Status 2026-12-02:** source numerical values below come from user-executed WSL reports, not a new scientific run by this document. The fast-model remains preliminary; the actual 2100 V microscopic reference is the earlier separate 977/929 K2A-eligible sample. Sealed events remain untouched. Only mean/RMS diagnostics are presented to the PI (no medians).

## 100 muon pilot — real Geant4 crossings, statistical ionization, LUT2, K2A

Files: `$HOME/na6p/primary_lut_2100_runs/fast10k_pilot100_v1` and `fast10k_pilot100_report_v1/report.md`. Validated 2100 V LUT2 at `lut_20261130T190842Z`, 224,989 primary-outcome records; pre-existing original 2M generated-parent J/psi Geant4 selected-crossings input. NOT real Garfield 10k at 2100 V.

| Observable | Mean | Event RMS | N |
|---|---:|---:|---:|
| Geant4 gas energy deposition, full 100 | 1.3042 keV | 0.86968 keV | 100 |
| Geant4 deposited energy, accepted | 1.3176 keV | 0.87661 keV | 97 |
| Fast empirical-Heed retained primary electrons | 50.87 | 50.502 | 100 |
| LUT total avalanche-ion charge, all | 300.08 fC | 299.66 fC | 100 |
| LUT avalanche-ion charge, accepted | 294.23 fC | 299.68 fC | 97 |
| K2A U+V ion-only accumulated 0-100 ns, accepted | 63.198 fC | 68.576 fC | 97 |
| Mean K2A blocked ion charge among 3 rejected | 0.00016022 fC | (reported 0) | 3 |

Acceptance is 97/100. Three K2A rejections were `R_EFF_ABOVE_GRID`; blocked charge is extremely small. **Do not interpret numerical-domain acceptance as detector efficiency.** Ratio of ensemble means `<QUV(100)>/<Qaval>` among the accepted is 63.198/294.23 = **21.48%**, near the true microscopic accepted sample's 21.23%, but this does not independently validate the LUT/ionization stages.

**Shape warning:** accepted Geant4 energy-loss relative RMS = 0.87661/1.3176 = **0.665**, while accepted K2A U+V(100 ns) relative RMS = 68.576/63.198 = **1.085**. The fast cathode-charge distribution is much broader in this 97-event sample. Do not dismiss this as the 100 ns charge scaling; it may stem from independent Geant4 vs empirical-Heed ionization fluctuations, avalanche statistics or selection and needs the full 10k shape test and stage-by-stage comparisons. The two energy-loss simulations for one selected muon are independent stochastic realizations, not paired event-level Edep conservation.

## Physical interpretation: energy-loss straggling versus induced-charge fluctuations

The PI's energy-loss shape comparison must **not** be interpreted as a requirement for equal distributions. Geant4 thin-gas deposited energy has energy-transfer straggling (often approximately Landau/Vavilov-like, with geometry and cuts affecting the actual shape). The independent empirical-Heed generator first samples a Poisson number of clusters, then cluster electron multiplicities and positions. The LUT supplies stochastic complete avalanche ion births per retained primary. K2A applies an approximately deterministic, geometry- and time-dependent induced response.

Schematically,

```
Q_UV(100 ns) = e * sum_over_clusters_i sum_over_primary_electrons_j
                   [G_ij * f_ij(100 ns)].
```

At fixed N the sum of gain contributions corresponds to convolution of conditional avalanche distributions; Poisson-distributed N produces a compound mixture, not a simple convolution of three unrelated distributions. The positions/times and gain may be correlated. K2A itself does not multiply electron gains randomly: for an existing fixed cloud realization it evaluates the induced ion signal.

For the pilot, the nonidentical populations must be explicitly labeled: Geant4 Edep 100-event RMS/mean = 0.86968/1.3042 = 0.667, fast primary N all-100 RMS/mean = 50.502/50.87 = 0.993, LUT ion Q all-100 RMS/mean = 299.66/300.08 = 0.999, accepted K2A Q100 97-event RMS/mean = 68.576/63.198 = 1.085. The change in relative widths is **not an automatic model failure**, and a constant charge-fraction factor ~21% does not explain a shape change. Most of the width is already present **before** K2A. Recompute all four statistics on the **same 97 accepted** (and eventually full 10k accepted) muons before formal stage-variance attribution, using [fast10k_variance_audit.py](fast10k_variance_audit.py).

**Correct validation target:** distributions from the **independent full microscopic Heed+Garfield++(2100 V)+K2A** reference, reweighted/matched for source spectrum, gas path, angle and station when the underlying Geant4 sample differs. The Geant4 Edep and modelled primary ionization in this fast chain are **independent stochastic energy-loss realizations**; per-muon event-by-event correlation of those two is not a validity requirement. Compare means, RMS, high-charge tails and conditional shapes, not an exact Landau-function identity or eventwise charge-vs-Geant4-Edep correlation.

## Independent predeclared kNN selection on inner 133-event tuning sample

`$HOME/na6p/primary_lut_2100_runs/tune_k_20261130T202418Z/select_k.json`

| Draw | pooled same-cluster timing-difference z | event A bias z | conditional timing residual RMS [ns] | same-record fraction | cloud KS max/critical |
|---|---:|---:|---:|---:|---:|
| cell | -0.662 | -1.399 | 5.251 | 0.000140 | 0.827 |
| kNN 20 | -1.902 | -2.234 | 4.498 | 0.002578 | 0.977 |
| kNN 50 | -2.771 | -1.759 | 4.123 | 0.001358 | 0.814 |
| kNN 100 | -1.907 | -2.398 | 4.391 | 0.000860 | 0.794 |

The **prespecified tuning rule selected cell sampling**, prioritizing absence of cloud-level KS screening failure and smallest absolute pooled timing-difference z, with a smoothness tie-break. Conditional timing residual is improved in all kNN settings, but that is an auxiliary metric and cannot overturn the preregistered rule after seeing the same validation data.

**Sample-definition caution:** the inner 133-muon study reports true `r_eff` RMS about 9.76 um and cell-generated RMS 7.64 um; a separate earlier development sample reported a different radius-RMS discrepancy. Such tail-dominated RMS values are not interchangeable across samples, conditioning and radius cutoff rules. The kNN(100) radius RMS 4.42 um is substantially below true 9.76 um on this inner split; none provides uniform validation of the rare-radius tail. The probability weighted by charge for r_eff>30 um is extremely small and must be assessed separately from raw cloud-count RMS.

## Near-term decision

- Keep **cell sampling** and the existing full LUT2 as the 10k baseline. The density audit's n=1000 exactly/full-cell zero RMS is a finite-population-census artifact, not evidence of zero predictive error.
- Compare the 10k Geant4 Edep and K2A 100ns ion charge **on the same accepted events and each scaled by its own arithmetic mean**, with all blocked events reported. Save PNG + ROOT histogram, not PDF or HTML.
- Investigate the fast model's relative width through staged variance decomposition (Geant4 Edep → fast primary count → LUT avalanche charge → 100ns K2A), conditioned on chord length, muon momentum, station, incidence angle, and zero-ion events. Do not use eventwise Geant4–Heed Edep correlation as a validation target: their ionizations are independent realizations.
- Develop conditional-position LUT sampling with independent training-only selection and preserve complete primary-outcome joint charge/radius/timing/angular moments. The current cell-versus-kNN result does not justify replacing the cell control model.
- K2A-v2a radius-only numerical outliers and K2A-v2b unsupported multiwires are separate physics work packages. [k2a_radius_charge_budget.py](k2a_radius_charge_budget.py) calculates a conservative *total integrated ion-charge* error budget but does not correct, clip, rescue or validate any event. S0/extended-radius response and waveform error checks remain required.

## Versioned commands

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"

# No new physics is generated in check mode:
bash "$P/run_fast10k_full.sh" check
# Proceed only after PASS:
bash "$P/run_fast10k_full.sh" run
bash "$P/run_fast10k_full.sh" plot

explorer.exe "$(wslpath -w "$R/fast10k_jpsi_report_v1")"
explorer.exe "$(wslpath -w "$R/fast10k_jpsi_plots_v1/fast10k_geant4_vs_K2A_100ns.png")"

# Separate read-only K2A-v2a feasibility study:
python3 "$P/k2a_radius_charge_budget.py" \
  --audit "$R/k2a_domain_audit_v1" \
  --out "$R/k2a_radius_budget_v1"
explorer.exe "$(wslpath -w "$R/k2a_radius_budget_v1/budget.md")"
~~~

This study does not extend K2A's kernel or solve the LUT physics discrepancies yet. It provides a controlled, reproducible next experiment without wasting new Garfield runs.
