# Historical avalanche configuration, conventions and sample independence — verified from source
**2026-12-05, Claude.** Read from the committed sources and the WSL run directories (read-only). "Verified" means read in the code or the files named, not re-executed. Open items are listed at the end.

## 1. Generators and executables
| Role | Source (test/mwpc-avalanche/) | Notes |
|---|---|---|
| LUT2 archive (39,164 records) | `phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx`, sha256 `1436a715…f5874f` | Frozen 2100 V generator, TrackHeed primaries of 977 historical J/psi-campaign muon crossings (775 training events), K256 weighted archive |
| LUT2 extras (185,825 records) | `…_seeded_primaries_v1.cxx` (sha256 prefix `84c05010…`) | Copy of the frozen generator; only change: primaries read from SEEDS.csv (`extra_electrons.py`), uniform per folded cell, random quadrant mirroring, w = t = 0 |
| Matched-start pilot + continuation | `phaseB_matched_start_avalanche_v1.cxx` (`8bebc51f…`); binary `$MB/mwpc_matched_start_avalanche_v1` | Literal 0.3 cm pitch, explicit pre-init seed 202612040, 64-ion reservoir per cloud |
| Arithmetic control | `phaseB_matched_start_arithmetic_control_v1.cxx` (`71b27f50…`); binary `$MB/mwpc_matched_start_arithmetic_control_v1` | Identical to the pilot except: mode `geometry`/`both` uses pitch `.1*3.` and half-width `4.5*pitch`; mode `init`/`both` omits the pre-init seed; status adds attached/other non-collected endpoint counts. Mode `both` reproduced 12/12 historical avalanche counts |

## 2. Physics configuration (identical in all four, verified line by line)
Ar/CO2 70/30, 293.15 K, 760 Torr; `SetMaxElectronEnergy(200.)`, `Initialise(false)`: Magboltz tables computed on the fly, **no gas file** is read or written; `EnablePenningTransfer(0.57, 0., "ar")` (log warns that the table has no ionisation rates — expected for microscopic tracking). ComponentAnalyticField: 9 anodes at k·pitch, radius 0.0015 cm (diameter .003), 2100 V; cathode planes at y = ±0.3 cm, 0 V; no field wires; B = 0. AvalancheMicroscopic with `DisableAvalancheSizeLimit()`. Start: 0.1 eV, isotropic direction (Heed's returned energy/direction are not used, as documented in the generator). Ion births by `SetUserHandleIonisation` callback, cloud wire k = rint(u/pitch).

All sources set 200 eV. The "200→400 eV rebuild" is a **runtime** event, not a build: when an electron exceeds the table range, MediumMagboltz rebuilds its tables to 400 eV inside the running process ("Increasing energy range to 400 eV … Reset collision list … Increasing null-collision rate by 5%"), and every later avalanche of that process uses the rebuilt tables. Logs: the 192-avalanche pilot never rebuilt (all at the initial 200 eV tables); the 576-avalanche continuation rebuilt after sample 340 (s028_r07), so samples 1–340 are initial-state and 341–576 rebuilt-state. Reading the continuation log: 51/340 zeros before vs 40/236 after the rebuild; pilot s000–s027 has 28/112 zeros vs 51/336 in the continuation for the same starts at the same initial table state. The rebuild therefore does not explain the pilot excess; `matched_start_seed_dispersion_audit.py` performs the formal state-matched exact test. Historical LUT2 chunks (1000 electrons per process) and full-crossing shards have the same in-process behaviour.

## 3. Arithmetic conventions
- Historical: p = `.1*geom.pitchMm` = `.1*3.` (= 0.30000000000000004 in double), sensor half-width `(half+.5)·p` = 4.5p, field area ±maxU. Starts at the Heed electron's own (u, v, w, t) in the 9-wire patch; LUT2 keeps starts with nearest wire |k0| ≤ 1 (879 primaries excluded) and tabulates du relative to k0, i.e. it assumes translation invariance between wires −1, 0, +1 of the finite 9-wire patch and in w and t.
- Pilot: literal `.3`, half-width 1.35 cm (= 4.5·.3), starts translated to wire 0, w = t = 0.
- Arithmetic control `both`: historical pitch arithmetic and initialisation with the pilot's translated starts.

## 4. Reservoir and moment formats
- LUT2 records: K256 inverse-inclusion reservoir **per Heed primary** (all births kept when ≤ 256, weight = total / 256 otherwise); per-cloud moments by `spatial-ablation/BirthMoments.hh`: q = Σ weight·e, r_eff = exp⟨log r⟩ (geometric mean, not RMS), C1, S1, C2, S2, A = ⟨sign sin θ⟩, **T1 timing** (all births of a primary at its weight-mean time, so t_rms = 0 and t_raw_rms keeps the spread), min_clearance = r_min(sample) − 15 µm. The primary total charge is exact; a split over several wires would be sampled, but `lut.json` reports **0 multi-wire records**. No per-record provenance (`rec_extra` absent).
- Pilot and control: exact full-callback cloud means and 64-ion reservoir **per cloud** (`birth_weight = n/64`), cloud time RMS untouched (no T1). The full-crossing experiment converts these to the LUT2 schema (T1, t_rms = 0) before K2A; K2A reads only primary, wire, t, N, r_eff, D_U, D_V, C1, S1, C2, S2, A.

## 5. Seeds and sample independence
- Historical archive and extras: Garfield seed per primary `1 + (heed_seed + 104729·(i+1)) mod 2e9` (source line 452–453), extras heed_seed = 1e9 + 50000·chunk; reservoir RNG seeded separately and never consumes the Garfield stream.
- Pilot: `1 + int(sha256("matched-start-202612040|"+id)[:12],16) mod 2e9`; continuation: prefix `matched-start-survival-202612041|`. Historical and arithmetic controls are deliberate same-seed replays of pilot avalanches (reproducibility checks, not independent samples).
- All of the above lie in [1, 2e9]. The full-crossing experiment uses (2e9, 4e9] and is therefore disjoint from every earlier avalanche by construction; TRandom3 accepts 32-bit seeds.
- Starts of the full-crossing experiment come from Heed runs of the hadron native and muon joint holdouts (147-collision native bank, `mwpc_heed_native_reference_trace_v1`), not from the J/psi-campaign archive used to train LUT2.

## 6. Verification status and open items
- `matched_start_seed_dispersion_audit.py` records executable and library hashes against the output times, recomputes every seed and repeats the exact tests (to be run on WSL; numbers in the chronology once executed).
- The matched-start plans did not record the executable SHA-256; the audit records the current file and its mtime relative to the outputs. The full-crossing experiment records and re-checks the executable hash at prepare, run and report.
- Translation invariance between wire 0 and wires ±1 of the 9-wire patch is assumed by LUT2 and by every matched-start run; it is not separately tested here.
- No source or document in the repository identifies the historical preflight `input.csv` heed seeds individually; disjointness relies on the seed-range argument of §5, not on an enumeration.
