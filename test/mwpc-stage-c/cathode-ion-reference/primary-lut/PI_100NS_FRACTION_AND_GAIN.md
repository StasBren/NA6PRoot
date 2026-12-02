# PI 100 ns charge-fraction question and effective muon gain

**Working note 2026-12-02.** Existing 2100 V microscopic Garfield / Heed and K2A results are evaluated read-only. No new detector simulation. The first nine NA60+ ROOT/ATLAS-style PNGs were run and inspected. The v3 corrections to legends, mean-only normalization and mean/RMS annotations await a fresh ROOT execution.

## The 100 ns percentage needs an explicit definition

Let Qaval be the total microscopic avalanche positive-ion birth charge from Garfield++. Let QU^ion(t), QV^ion(t) be the finite-time **ion-induced cathode charge summed across all strips** of each plane.

    f_UV^ion(t) = [QU^ion(t) + QV^ion(t)] / Qaval.

This is **not** the number of ions collected, not the anode signal, not the full eventual cathode-integrated charge, and not the shaped amplifier output. Adding the prompt-electron contribution changes the early integrated charge. The mean **of event-wise ratios** and **ratio of ensemble means** need not be identical.

Existing MIP-chain sample (929 K2A-usable muons) reported about **21.2% at 100 ns**, **28.4% at 200 ns**, **36.8% at 500 ns**, and **42.7% at 1000 ns** (U+V ion-only, event-wise mean). The matched analysis independently confirms that 103.666 fC / 281.633 fC = 36.81% at 500 ns (ratio of ensemble means). The new ROOT timeline calculates the event-wise arithmetic mean and RMS spread at 100, 200, 500 and 1000 ns.

**Alternative denominator to clarify with the PI:** the earlier 7 µs K2A window gave about 58.5% of avalanche charge on U+V (ion only). Therefore the 100 ns ion signal (21.2% of avalanche charge) is **about 36% of the U+V ion signal already accumulated by 7 µs**. This is NOT 36% of the eventual full cathode signal: the 7 µs window is itself truncated. It demonstrates why a remembered '30–40%' can describe a different normalization without implying the model is wrong.

## Published comparison (do not force agreement)

**Gaseous Detectors** (Particle Physics Reference Library, 2020), §4.2.4, https://link.springer.com/chapter/10.1007/978-3-030-35318-6_4, describes a different **cylindrical proportional counter** with 10 µm anode radius, 2.5 mm effective cathode radius, and Ar/CH4 (90:10). Its worked estimate yields about 25% ion-induced charge in 20 ns and around 30% **effective fast-shaped signal including electron contribution** in 20 ns. This is *not* a prediction of 30% on both segmented MWPC cathode planes in 100 ns, in Ar/CO2, with 3 mm wire pitch and ±3 mm cathode gaps.

**Gaseous Tracking Detectors** (2025), https://link.springer.com/chapter/10.1007/978-3-031-67336-8_4, discusses measured pulse development and drift-time dependence on incident angle and electron-collection region, which must not be conflated with a fixed 100 ns cathode charge integral.

Therefore, a PI recollection of 30–40% at 100 ns is a hypothesis requiring a clear electrode/time/shaping/normalization definition. **Do not tune K2A to match it in the absence of the same measured observable.**

## Effective ion gain per muon — Gaussian diagnostic

The total avalanche **charge per muon** remains broad and Landau-like because the number of Heed primary electrons fluctuates. To examine the central-limit-theorem expectation for an average avalanche gain per event, define

    G_mu^ion = Qaval[fC] / (N_Heed × 1.602176634e-4 fC)

for crossings with N_Heed > 0.

The precise name is **mean positive-ion production per retained Heed primary electron**. It is not necessarily the mean number of collected avalanche electrons per primary because attachment and loss can make ion births differ from collected electron endpoints.

The review Gaseous Detectors, §4.2.3.4, states that summing many independent avalanche outcomes gives a Gaussian approximation when the number of primaries is sufficiently large. A sample with variable N_Heed, starting positions and avalanche regimes need not be exactly Gaussian even after division by N_Heed.

ROOT plot **08_effective_ion_gain_per_muon.png** includes **all matched nonsealed events with N>0 (977 total possible)**, including K2A-blocked events because the microscopic gain exists upstream of K2A. The subset N_Heed >= 20 is also plotted, with a Gaussian fitted only to the central ±1.5σ region. The ROOT log reports the underlying mean, RMS, CV, skewness, excess kurtosis, and central Gaussian fit status. In the earlier inspected v2 result: for 901 muons with at least 20 primaries, mean ion yield 35,948, RMS 5,750 ions per primary, CV 0.160, skewness +0.309, excess kurtosis +0.536; central-fit χ²/ndf ~0.69. The Gaussian is an approximate central description, not an exact full-tail law. Do not claim agreement without inspecting the shape and tails.

ROOT plot **09_UV_ion_fraction_100_to_1000ns.png** plots the mean event fraction and event RMS error bars, across the 929 K2A-usable muons at t = 100, 200, 500, 1000 ns. This is **ion-only**, prior to the real electronics.

## Additional plot: Geant4 versus K2A, 100 ns (mean-normalized)

The new **10_geant4_vs_k2a_100ns_mean_normalized.png** provides a direct two-curve ATLAS-style comparison on the **same 929 nonsealed K2A-usable muon crossings**:
- black: Geant4 gas deposited energy, in keV before normalization;
- green: K2A U+V **ion-only** charge accumulated during the first 100 ns, in fC before normalization.

Each event's value is divided by the **arithmetic mean of its own observable**, so the horizontal axis is dimensionless, and both histograms are normalized as probability densities to the original full population (including entries outside the displayed 0-8 range). This is a shape comparison, **not** an assertion that K2A's 100 ns cathode signal equals Geant4 deposited energy. The two energy-loss simulations (Geant4 and Heed) are independent realizations of the same incident gas crossing.

Both histograms, including overflow, are retained in histograms.root. This plot supplements the existing four-stage, 500 ns comparison; it does not modify prior files.

**Use a new v4 directory.**
~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git status --short
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"
bash "$P/run_pi_landau_atlas_root.sh" check "$R/pi_landau_root_v4"
bash "$P/run_pi_landau_atlas_root.sh" run   "$R/pi_landau_root_v4"
explorer.exe "$(wslpath -w "$R/pi_landau_root_v4/10_geant4_vs_k2a_100ns_mean_normalized.png")"
explorer.exe "$(wslpath -w "$R/pi_landau_root_v4")"
tail -n 16 "$R/pi_landau_root_v4/root_plot.log"
~~~

## Run new version without overwriting historical ROOT outputs

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git status --short
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"

bash "$P/run_pi_landau_atlas_root.sh" check "$R/pi_landau_root_v3"
bash "$P/run_pi_landau_atlas_root.sh" run "$R/pi_landau_root_v3"

explorer.exe "$(wslpath -w "$R/pi_landau_root_v3")"
explorer.exe "$(wslpath -w "$R/pi_landau_root_v3/08_effective_ion_gain_per_muon.png")"
explorer.exe "$(wslpath -w "$R/pi_landau_root_v3/09_UV_ion_fraction_100_to_1000ns.png")"
tail -n 26 "$R/pi_landau_root_v3/root_plot.log"
~~~

New v3 produces nine PNGs, histograms.root, and root_plot.log; **no PDF**. It reads the previously generated pi_landau_numeric_v1/matched_events.csv (with exact Geant4 crossing IDs); it does not rerun Heed, Garfield, K2A or open sealed events. The existing pi_landau_root_v1 results remain unchanged.

After reviewing the corrected v3 graphics, prepare the request to the presentation-focused chat. The nine plots represent finite-window K2A, not measured VMM outputs. Only then resume the K2A domain extension and primary-LUT correction.
