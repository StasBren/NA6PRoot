# NA60+/DiCE muon cathode readout: source-grounded electronics contract
**2026-12-02.** Descriptive implementation specification, **not** a calibrated VMM3a emulator.

## Primary-source evidence

**2025 collaboration proposal `SPSC-P-373.pdf`, §2.4.3 and §2.4.6 (printed pp. 42–43 and 48–50; PDF pp. 47–48, 53–55).**

- The MS chambers use MWPCs with a two-coordinate cathode-strip readout; first four tracking stations aim at 100–200 µm across the magnetic field, with strip-charge analysis averaging about three strips per particle per direction. The baseline electronic readout is **VMM3a**.
- Readout is in **Continuous Mode**. Each VMM ASIC has **64 independent input channels**, with per-channel discriminator and pulse shaping. Signals exceeding discriminator threshold have **shaped peak** digitized to **10 bits** and **arrival time** to **8 bits**, with a **12-bit global-clock counter** attached to each hit.
- The **global clock is 40 MHz** (25 ns cycle). The proposal quotes approximately **240 ns dead time per channel** and a **four-deep FIFO per channel**. Each VMM has nominal **12 MHz maximum hit output rate**. None of these values is an event-wise MWPC efficiency or input threshold.
- Two VMMs per front-end mezzanine; proposal architecture connects four mezzanines/eight VMMs (512 channels, 256 in each direction) to one on-chamber ROC FPGA. ROC aggregates and zero suppresses, and off-detector MRU/SoM forwards data; hits in the same nominal 25 ns clock window may share a packet. Global timing/start-of-spill and ROC timestamp aggregation are distinct from the fine 8-bit measured arrival time.
- The proposal mentions induced **strip charges of order pC**; this is a design scale, **not a calibrated threshold**. Front-end shaping is said to make the measured peak proportional to pulse charge; its precise impulse response is **not specified** by the proposal.

**2026-08-30 design memo `New_chamber_design(1).pdf`, A. Milov, §§2–6.**

- The new memo discusses prototypes tested in 2023–2026 and recommends the **simpler two-sided strip readout** as the more appropriate current option (following complications of interlaced single-sided prototypes). This is **later than** the 2025 proposal and is still a *discussion document*, not a fixed production layout.
- For MuTr MS0–MS3, candidate readout width **1.7 mm**, two-sided strips and horizontal anode wires; for stations farther downstream, coarser MuID readout is considered. One-to-one and **1→2 multiplexing** are cost/occupancy alternatives (especially MS2/MS3); the decision is **not finalized**.
- Prototypes have used **SRS** test cards; those experimental readouts are **not** proof of final VMM3a gain/threshold/peaking settings. Prototype-3 has changed cathode pattern and asymmetric gap. A 2.5+2.5 mm versus 3+3 mm geometry is *discussed*, not a calibration of the frozen present 3+3 mm S0 geometry.
- The memo stresses single-hit/double-hit resolution, occupancy and charge-amplitude asymmetry between U/V views. These are detector-level quantities, not just summed current.

## Where the frozen current research currently stands

The existing K2A response is **signed U/V induced current** in fC/ns on a 10 ns grid with separately available **ion** and **approximate instantaneous avalanche-electron step** components. The ion term is a direct Shockley–Ramo calculation from physical ion paths. The electron step is a **charge-integral approximation**: real avalanche electron drift time and primary electron drift current are not archived.

The timing-ablation `t_shaped_compare.py` implements a **provisional**, unit-peak CR–RC³ impulse, by default at **Tp = 100 and 200 ns**, with numerical upsampling to 1 ns and thresholds given as fractions of each S0 control's leading-strip amplitude. This is **NOT** the VMM3a measured transfer function or a measured discriminator calibration. In particular, 1 ns interpolation is not evidence of 1 ns VMM time resolution. `mip_chain.json` explicitly makes this distinction.

## Proposed swappable electronics interface after S0 spatial/temporal validation

```text
S0_raw or S0_cloud / K2A-v2b:
 signed U and V ion currents i_strip(t), each with absolute strip identity
 + independent approximate prompt electron contribution (tagged as such)
        ↓
 strip capacitance, coupling/crosstalk, readout sign, input charge calibration
        ↓
 measured VMM3a impulse response (or explicitly PROVISIONAL stand-in)
 + electronics gain and dynamic range + per-channel noise (configurable)
        ↓
 discriminator: physical threshold in charge/voltage, trigger crossing,
 peak capture, time walk, time-over-threshold if enabled/verified
        ↓
 digitized peak (10 bits), arrival time (8 bits), 40 MHz clock/12-bit tag
        ↓
 dead-time & per-channel FIFO (nominal 240 ns / 4), ROC packet/throughput
        ↓
 strip hits → U/V clustering and stereo position / ambiguity resolution
 ```

**Parameters requiring actual settings or measurement:** VMM charge gain/transfer function, shaping/peaking time selected in configuration, baseline restoration, input current polarity, signal integration and VMM response to long ion tails, channel capacitance and noise/ENC, comparator threshold per channel, ADC ranges and nonlinear saturation, 8-bit fine-time conversion/calibration, trigger latency/time walk, cross talk, and selected mapping/multiplexing. Do not infer or hardcode any of them from the 10-bit/8-bit field widths alone.

**Simulation gates, in order:**

1. Archive identical microscopic sources; independently validate S0 and K2A-v2b **on new collecting-wire/radius domains** in both raw timing and cloud-time-aligned timing. Compare signed strip waveform, 100/500ns charge, 7 µs current L2, U/V centroid and leading strips. Electron steps are a separate approximation.
2. With the existing **provisional** shaper, compare S0/K2A **peak**, **peak time**, leading-edge time, cluster membership, stereo position and **fraction-of-S0** discriminator sensitivity across Tp = 100, 200 ns; flag that these are *illustrative*, not VMM settings.
3. Replace shaper with a documented **measured VMM3a response** or independently verified model; set explicit gain/threshold/noise and channel map. Recompute threshold-hit flips, time walk and charge-sharing errors. Keep readout input strips and geometrical changes versioned.
4. Study detector-level multi-hit occupancy/deadtime/FIFO loss and reconstruction in GEANT4/fast-chain samples **with overlapping tracks**, not merely independent 10,000-muon single-track responses.

**Do not** assign a hit-efficiency percentage from current K2A *domain acceptance*, which is 100% only on the two tested muon datasets. The intended high-rate Pb–Pb MS environment requires additional tests.

## References retained in project

- `/mnt/data/SPSC-P-373.pdf` / `Study of hard and electromagnetic processes at SPS energy.pdf` — collaboration proposal, cited sections.
- `/mnt/data/New_chamber_design(1).pdf` — August 2026 design discussion, not final approved VMM configuration.
- `../timing-ablation/t_shaped_compare.py` and `/mnt/data/mip_chain.json` — existing explicit **provisional** shaper assumptions.
