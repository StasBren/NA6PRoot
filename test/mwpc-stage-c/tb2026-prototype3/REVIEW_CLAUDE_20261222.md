# Independent review of the Prototype 3 Stage A gain scan | 22 Dec 2026

Reviewed: GPT commit `e2be14d` on `dev/tb2026-prototype3-gain-20261222`.
Changes: branch `dev/claude-tb2026-prototype3-review-20261222`. Nothing merged.
The 3+3 mm design simulation, its archives and the VMM3a work are untouched.

**Status.** Code reviewed against the Garfield++ headers installed in WSL
(source `~/na6p/src/garfieldpp`, master `22147afd`). The C++ compiles without
warnings (`-Wall -Wextra`) against stub headers with the same signatures. It has
**not yet been built against the real Garfield++ or run**: that needs the WSL
commands in the README. No Prototype 3 simulation result exists yet.

## Geometry (checked against the drawings and the design note)

| Item | Code | Source |
| --- | --- | --- |
| Gap | wires at 0, cathodes at −4 and +2 mm | Table 1 "2+4"; drawing 5382.04 frames of 4 mm (06_frame ch) and 2 mm (05/08 frames) |
| Pickup side | +2 mm plane | note §3.3: wires moved closer to the readout cathode in a single-side scheme; card frame 08 is the 2 mm frame |
| Pitch, wire | 4 mm, 30 µm | Table 1 |
| Gas | Ar/CO₂ 70:30 | note §2.1 |
| Pattern | not used in Stage A | 1.2 × 2 mm pixels, tan α 0.3, both families on one cathode |

Both chambers are simulated with the same gas geometry (working assumption).
The PCB stack and extra grounding layer (note §6) are not modelled: irrelevant
for gas gain, relevant for Stage B signals.

## Findings

**1. Garfield++ API.** Every call exists with the signature used: `AddWire`,
`AddPlaneY`, `SetPeriodicityX`, the 8-argument `ElectricField`, `TrackHeed::GetCluster`
(7 arguments) and `GetElectron`, `AvalancheMicroscopic::AvalancheElectron`,
`GetAvalancheSize`, `GetElectronEndpoint`, `SetUserHandleIonisation` (called for
ionisations *and* Penning transfers in this version). `EnablePenningTransfer` after
`Initialise` matches the earlier production program, whose Penning ON/OFF pilot
gave a ×6.2 gain ratio, so the order works in this Garfield version.
In this master, `AvalancheElectron` returns false when any electron fails
(status −2 or −3); the program stops on that, as before. Status −7 = attached.

**2. Field and boundary conditions.** Correct in sign and placement. Added to
`--check`: the surface field of the central wire of the 21-wire cell is compared with
an infinite periodic grid (must agree to 0.2 %) and with the grid capacitance
K = π l/s − ln(2πa/s), l = 2 d₁d₂/(d₁+d₂) (must agree to 1 %). K = 5.842 for
Prototype 3 and 6.602 for the design cell; an independent image-series solution
gives 5.841. Surface field: 205 kV/cm at 1800 V, 223 kV/cm at 1950 V
(design cell: 212 kV/cm at 2100 V). `field_check.csv` lists E from 1 to 100 wire radii.

**3. An independent prediction before running.** Near the wire E = λ/(2πε₀r) with
λ = V/K, so the avalanche field of Prototype 3 at V equals that of the design cell at
V × 6.602/5.842 = 1.130 V (same gas density). The earlier design-geometry scans
(`reference_design_geometry_gain.csv`, 5–20 muons) then predict, for Prototype 3 at
760 Torr and 293.15 K: ≈7 k at 1681 V, 16 k at 1770 V, 36 k at 1858 V, 54 k at 1903 V,
85 k at 1947 V. The new Garfield scan should reproduce this within its statistics.
A failure points to the field set-up, not the gas physics.

**4. Heed.** One field-independent gas box, delta transport on, 20 GeV/c µ⁻ at
normal incidence, start 1 µm inside the back plane, primaries reused at every HV
(paired design). Electrons outside the gas or inside wire metal are counted and
excluded. Fine for a controlled MIP benchmark. The beam-test chamber saw secondaries
from a 2 cm Pb target in a 150 AGeV Pb beam, not 20 GeV muons. Added
`--primaries FIRST COUNT`: Heed-only statistics with the same set-up (one TrackHeed
object, so the tracks are statistically equivalent to, not bit-identical with, the
gain runs' tracks for the same seed).

**5. Penning transfer.** r = 0.57, λ = 0, carried over from the design model.
It is an assumption with a large lever arm (ON/OFF = ×6). Recommend r = 0.45 and
0.70 variants as a sensitivity band, never as a fit.

**6. Ion counting.** Callback births vs Garfield `ni` are compared per seed and the
number of disagreements is reported in `summary.csv`. Correct as written.

**7. Electron end points.** Was: attached, within 1.5 radii of a wire, other.
Now also: on a cathode plane (`plane` column). A transport failure stops the run.
`endpoints = collected + attached + plane + other` is checked.

**8. Seeds.** Heed seed = track key. Avalanche seed = 1 + (key + 104729(i+1) +
1000003 HV) mod 2·10⁹. No collision among 88 000 seeds (20 keys × 400 primaries ×
11 HV) or with the Heed seeds. Reproducible for identical binary, Garfield and command.
Avalanches at different HV use independent seeds, so neighbouring-HV ratios carry
full avalanche variance; the HV points share only the primaries.

**9. Statistics.** The per-HV gain is a ratio estimator with the muon as the unit,
SE from the delta method; correct. With 20 muons the per-muon gain is heavy-tailed:
added p99 and maximum births per seed, the fraction of seeds above 10× the mean, the
muon-level CV and median. Treat 20 muons as exploratory; check with a bootstrap and
a second seed block before quoting.

**10. Run-log importer.** Failed on the real workbook: Excel stores `run` and `HV`
as floats (`88.0`), so no run was read. Fixed, with a test using the real cell types.
All 38 populated MPVs are now read; every cached `Gain` matches the formula. The
logged chamber current is kept; ranges that Excel stored as dates (`5-25`) are restored.

**11. The experimental gain formula.** From the cell formula:
`Gain = MPV × $V$4 × $V$5 / $V$3 × 2 / G_el`, with V3 = 50 (primary pairs),
V4 = 0.8 mV/ADC count, V5 = 6240 e/fC. The factor 2 is explicit. Its possible meanings,
and what each implies:

* *Cathode share.* With a symmetric chamber each cathode receives half the ion charge,
  so ×2 restores the total. **Corrected after the Stage B1 pilot:** the share is not the
  field-line fraction d_far/(d₁+d₂) = 2/3 that I first wrote. Each avalanche stays on the
  side of the wire its electron came from and its ions return to that side's cathode, so the
  2 mm readout cathode finally receives the charge of avalanches from the 2 mm gap (about 1/3
  on average, 0.83 in the pilot track). Within the VMM3a shaping time both cathodes see
  similar early signals, so the shaped fraction depends much less on the side. Stage B1/B2
  quantifies both.
* *Mean vs most probable ionisation.* 50 is close to the **mean** number of electrons a
  MIP leaves in 6 mm of Ar/CO₂ (design sample: mean 52.8, median 38). The MPV of the
  charge spectrum belongs with the most probable ionisation, which is much lower. If
  that is ≈ 25, the ×2 is this correction. `--primaries` measures it.
* *Not accounted for in either reading.* The VMM3a peak (200 ns) sees only the early
  part of the slow ion signal; for the design cell the strip peaks held ≈ 30 % of the
  avalanche charge. For Prototype 3 this needs Stage B. Also the threshold (charge
  below threshold is missing from the cluster), the ADC scale (0.8 mV/count is
  unconfirmed) and the unknown pixel-area fraction of each coordinate family.

So the logged gain ≈ true gain × 2 × f_peak × f_cluster × (N_mp/50) × c_ADC, where f_peak is
the shaped readout fraction (cathode share and ballistic deficit together, Stage B1).
Heed gives N_mp = 36 (mean 56, median 45) for 20 GeV/c muons in the 6 mm gap. The run-log numbers are therefore an index of
relative gain, not an absolute gas gain.

**12. Gas density, a leading systematic.** In the avalanche region the gain depends on
λ/N (N = gas density) to good approximation. The simulation uses 760 Torr and
293.15 K. At the CERN site (~440 m) the pressure is typically ~965 hPa (724 Torr);
with 25 °C in the hall N is ~6 % lower, equivalent to ~+6 % in HV, i.e. roughly a
factor 2–3 in gain near 1800 V. 1 % in N ≈ 20 % in gain. The measured pressure and
temperature during each run are needed; `--pressure`/`--temperature` take them as
inputs. Nothing is fitted.

**13. Chamber current.** The log records 50–300 (header: nA) on chamber 0 during the
analysed runs and 0–50 on chamber 1; the notes mention µA-level currents on other days.
If the HV feeds the wires through a series resistor, the wire voltage is lower than
the set value by I × R. The resistor value is not in the log.

**14. Run-log consistency.** On chamber 0 at 1900 V, 3 and 6 mV/fC agree within 2 %;
below 1875 V the higher-gain series fall 20–60 % short; on chamber 1 the 6 mV/fC series
is a constant 41–46 % below 3 mV/fC at the same threshold in fC. At 1700–1750 V the
MPV sits near the threshold (Katia's own caveat), which flattens the low-HV gains.

## Not done here (by design)

No pixel weighting field, no signal, no VMM3a shaping for Prototype 3 (Stage B).
No fit of gas parameters to the run log. No claim of absolute gain agreement.

## Results, 23 Dec 2026 (760 Torr, 293.15 K, Penning 0.57, Ar+ in Ar mobility)

**Stage A**, two seed blocks (20 + 12 muons, 1687 avalanches per HV): ion gain 3.2k (1600 V),
7.6k (1700), 19.3k (1800), 30.3k (1850), 49.7k (1900), 63.0k (1925), 78.8k (1950), doubling
every ~75 V. The blocks agree within 0.1–2.5 σ; block A sits lower because one δ-electron track
put 218 primaries into the 4 mm gap, where the gain is ~0.75× that of the 2 mm gap. The quoted
standard errors treat avalanches of one muon as independent in side and are therefore optimistic.
Wire-charge scaling of the earlier design-cell scans reproduces these gains to 0.91–1.08.

**Stage B1**, 10 muons × 1700/1800/1900 V, prompt electrons + 500 RKF ions per avalanche:
* Avalanches are one-sided. Ions from 2 mm-gap avalanches end on the readout plane (94–96 %),
  those from 4 mm-gap avalanches on the back plane (89–91 %). The final readout charge is
  0.36–0.41 of the avalanche charge (33 % of primaries are in the 2 mm gap).
* Readout + back + anode final charges sum to zero to 1e-13 of the avalanche charge.
* VMM3a peak / avalanche charge on the readout plane, almost independent of HV and of the gap:
  0.095 (25 ns), 0.135 (50 ns), 0.175 (100 ns), 0.213 ± 0.004 (200 ns); 2 mm-gap avalanches
  0.23, 4 mm-gap 0.205 at 200 ns. Prompt electrons alone: 0.017–0.019. Peak at ~292 ns for Tp 200.
  Peaks of individual avalanches add to the track peak within 0.3 %.

**Stage B2**, MIP peak from 20 000 Heed tracks, the Stage A per-gap gains and the B1 per-gap
fractions (whole readout plane, no pixel threshold losses): 9.4 fC-eq at 1700 V, 21.6 at 1800,
36.4 at 1850, 57.5 at 1900, 72.2 at 1925. Applied to this simulated spectrum the run-log formula
(×0.8×6240/50×2) returns 0.28–0.31 of the true simulated gain.

**Comparison with the run log** (kept out of git): the logged cluster-charge MPVs, converted with
0.8 mV/count and the nominal VMM gain, are 3–4× the simulated MIP peak at high HV on chamber 0
(all electronics gains) and on chamber 1 at 6 mV/fC, ~5.5–6× on chamber 1 at 3 mV/fC, and up to
~10× at 1700 V, where the simulated MIP peak lies below the 11–13 fC channel thresholds, so the
logged spectra there can only be the upper part of the distribution. Above ~1825 V the measured
HV dependence follows the simulated one. The overall 3–4× is not explained by anything inside the
simulation chain that was varied; open inputs are gas density (pressure, temperature), the ADC
scale and actual VMM gain, ion mobility (CO2+ variant pending), Penning rate, track angles and the
particle mix. Nothing has been tuned.
