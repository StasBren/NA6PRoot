# Handoff for Claude | Prototype 3, August 2026

Read [the local README](README.md) before running anything. This is the first gain
study for the asymmetric test chamber. It is separate from the 977-muon central33
archive. Leave that geometry, the archived currents and the VMM3a analysis intact.
Continue on a development branch. Do not merge or publish private lab documents.

## Source context

The user has supplied the August run log and two beam-test presentations separately.
Ask for no additional material to run Stage A. For supporting context use the private
design note, Table 1 and §§2.4, 3.4 and 6, and the mechanical assembly drawing 5382.04.
The design note associates the rectangular 2026 chamber with Prototype 3. The user
has accepted the following working assumptions pending confirmation.

* Both boards are Prototype 3 variants, chamber 0 silver and chamber 1 new.
  A grounding change is a hypothesis. Simulate one common active gas geometry.
* The pickup side is 2 mm away. Both coordinate patterns occupy this side.
  The 4 mm side is the opposite cathode. No Gerber or exact pixel map is available.
* The beam-log settings are per run. Read the baseline-relative threshold column.
  A 200 ns peaking time comes from the colleague. The gain setting is nominal.
  Keep the VMM transfer, ADC calibration, masks, neighbour logic, cluster-time rule,
  ENC and physical meaning of the gain-estimator factor two unconfirmed.
* The slide spectra reflect fiducial cuts and threshold selection. The fitted missing
  Landau tail and a rate plateau are indirect indicators. No external track denominator
  was supplied. Avoid equating these to simulated U/V acceptance.

## First checkpoint

1. Record git revision, compiler, Garfield++ version, gas and seeds. Run the pilot.
   Inspect the per-primary arrays, field checks, endpoint breakdown, discarded starts,
   callback vs Garfield ion counts, warnings and timing. Fix or explain discrepancies.
2. Run the 11-voltage paired scan after pilot checks. Report the sample size,
   event-level uncertainty and high-charge tails. Check convergence against wire
   count, seed statistics and gas parameters. Treat 20 tracks as exploratory.
3. Use the private workbook importer. Inspect both chambers separately, and compare
   settings at matched voltage and matched nominal charge cuts. Preserve run labels,
   masks and discharge caveats. The workbook MPVs and later presentation fits may
   differ. Report which version you used. Do not tune gain to close a discrepancy.
4. Return a plot, exact commands, status and caveats. Distinguish checks that ran
   from proposed checks. No physics result was available at the initial handoff.

## Subsequent work, outside Stage A

* Compute prompt and ion-induced currents for both continuous planes with the new
  geometry, then the visible fraction after VMM3a shaping. Investigate the provisional
  charge-to-gain conversion. Never import weighting kernels from the symmetric case.
* If needed, model the pixel pattern from the drawing as an approximation. Validate
  geometry and strip connectivity before any channel-level claim. The two coordinate
  indices in the run log do not imply two physical pickup cathodes.
* Apply a clearly specified ADC, saturation, noise, threshold and clustering model
  before comparing cluster MPVs. A separate closure test can compare the fitted
  Landau missing fraction against known simulated losses. Keep the design-optimisation
  work on the symmetric chamber independent of that exercise.
