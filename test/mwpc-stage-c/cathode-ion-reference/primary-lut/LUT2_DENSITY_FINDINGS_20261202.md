# LUT2 records-per-cell study — interpretation (2026-12-02)

## Exact source and scope

- Validated augmented **2100 V** LUT: `/home/stanm/na6p/primary_lut_2100_runs/lut_20261130T190842Z` (224,989 full primary-outcome records across 225 cells, including 185,825 additional single-electron Garfield records; source oracle PASS).
- Existing non-destructive output: `/home/stanm/na6p/primary_lut_2100_runs/lut2_density100_250_500_1000_v1/sampling_precision.csv`.
- Program: [lut_subsample_audit.py](lut_subsample_audit.py), 30 repeated **without-replacement** subsamples from each complete cell. All clouds belonging to one primary are retained jointly in the estimator. No held-out or sealed events sampled.
- These data quantify how well smaller random subsamples **reproduce the existing LUT population statistics**, **not** absolute predictive accuracy relative to independent Garfield++ simulations.

## Mean across cells of sampling RMS over the repeated subsamples

| Statistic | 100/cell | 250/cell | 500/cell | 1000/cell |
|---|---:|---:|---:|---:|
| Mean avalanche-ion charge per primary [fC] | 0.553131 | 0.318569 | 0.184021 | about 0 |
| Fraction of primaries producing zero ions | 0.0345481 | 0.0201351 | 0.0115323 | about 0 |
| Charge-weighted effective radius [um] | 0.0223576 | 0.0130502 | 0.0074868 | about 0 |
| Fraction of ion charge from cloud radii above 40 um | 6.00688e-8 | 3.43945e-8 | 2.00767e-8 | about 0 |

224 cells have at least 1000 available records. Their 1000-without-replacement draw is the **full cell census**, with no sampling variation; its RMS close to zero is **not** proof of predictive convergence. The other cell is consistent with 989 records (224*1000+989=224989); verify full-cell counts directly in the `lut.npz` record metadata before treating this arithmetic as a census assertion.

For a finite cell with population variance (denominator N), an n-record sample without replacement has variance

```
Var(sample mean) = population variance * (N-n) / [n * (N-1)].
```

For N=1000, expected RMS ratios relative to n=100 are 0.57735 for n=250, 0.33333 for n=500, and 0 for n=1000. Observed charge ratios are 0.57594 and 0.33269; zero-fraction and radius ratios agree similarly. Thus the results mostly verify ordinary finite-population subsampling behavior and show no surprising density effect.

**Do not interpret zero RMS for the 1000-record census as zero error compared with true Garfield++.** The existing record population may itself have spatial sampling bias or missing correlations.

## Decision

Do **not** regenerate Garfield++ or cut LUT2 to 100–500 records/cell to fix the earlier residuals. Additional records reduce finite-sample noise, but do not solve positional aliasing, the excessively broad `r_eff` tail, event-level charge–asymmetry correlations or the approx. 12% deficit in *fast primary ionization counts*.

Next, inspect genuine (not synthetic selftest) `tune_k_20261130T202418Z/select_k.json`, its `diag_20/50/100` and `vf_20/50/100` reports. Prefer an independently trained conditional-position sampler preserving complete joint cloud outcomes, with a **training-only** selection criterion. Then run the already-defined 202-event development/holdout comparison (timing, charge, radius tails, and charge-A) and keep 20 sealed events unopened.

Separately the 100-muon fast chain is cleared for pilot by *numerical* gates only: geometry 977/977 and K2A 100 ns (30 usable + 8 blocked, max |ΔQ| = 1.4210854715202004e-13 fC). Its 10k comparison remains preliminary pending complete ionization/LUT physics validation.
