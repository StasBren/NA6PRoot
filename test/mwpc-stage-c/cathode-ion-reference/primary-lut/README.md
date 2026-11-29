# 2100 V primary LUT for K2A

Goal: replace the Garfield++ microscopic avalanche (up to 256 stored ions per primary, then the ten numbers) by one
table draw per Heed primary electron. K2A itself is unchanged: the LUT produces the same moments CSV that
`k2a_strip_eval` already reads.

```
Heed primary (u, v, w, t0)
  -> start cell (du0 = u - 3 k0, v0) around its nearest wire k0
  -> draw one archived 2100 V outcome of a primary that started in that cell:
       survived?  dk (collecting wire - k0)  dw  delay  N  r_eff  C1 S1 C2 S2 A   (+ min_clearance, t_rms, rows)
  -> cloud: wire = k0 + dk, w = w0 + dw, t = t0 + delay, D_U / D_V in the event's strip frame
  -> K2A (unchanged)
```

Status: **tools and synthetic tests only.** Nothing here has been run on the real archives yet, and no physics claim
is made. The frozen kernel, frozen criteria, frozen sources and sealed events are not touched.

## Why records, not fitted distributions

Each archived primary is one joint sample of electron transport + avalanche given its start point. Drawing a whole
record keeps every correlation (gain with cloud width, collecting wire with time and direction) without modelling it.
Ion-less primaries (attachment) are records with no cloud, so survival comes out right automatically. A primary whose
avalanche reaches two wires gives a record with two clouds.

## Files

| File | What it does |
|---|---|
| `PrimaryRecords.hh` | pure C++: (primaries, ion births, frame) -> one row per (primary, cloud). All cloud quantities come from `BirthMoments::Compute` **unchanged**; adds k0, du0, v0, dk, dw, delay, and checks the strip-frame reconstruction of D_U/D_V to 1e-9 mm and the per-primary census |
| `primary_lut_extract.cc` | ROOT front end, batch, read-only. Frozen `Plane2100Archive.hh` reader, same frame branches and coordinate check as `p3_birth_moments.cc`. Refuses any sealed slot before opening anything. Writes `EVENT.primaries.csv`, `EVENT.moments.csv` (identity check), `EVENT.frame.json`, `EVENT.event.json` |
| `primary_lut.py build` | train/holdout split (20 % by hash of the event id, or an explicit list), start-cell grid, mirror folding, pooling of sparse cells, `lut.npz` + `lut.json` + `coverage.csv` |
| `primary_lut.py generate` | moments CSVs for events from their primaries' start points; `--replicas`; `--oracle` uses each primary's own record (must reproduce the true file) |
| `primary_lut.py validate` | held-out events: cloud-level and event-level distributions, generated vs true |
| `primary_lut.py strips` | strip observables from `k2a_strip_eval` outputs (plane charge, lead-strip fraction, strips above 5 % of lead, U/V ratio) |
| `run_primary_lut.sh` | WSL runner for all steps |
| `tests/` | `primary_records_t0.cc` (C++ unit), `test_primary_lut_synthetic.py` (toy world), `test_primary_lut_stub.sh` (whole chain on stub archives) |

## Design choices (all switchable)

* **Grid**: LUT500-like cells of 0.1 mm (u) × 0.2 mm (v) around the start wire.
* **Folding** (default on): the cell is mirror-symmetric in u about the start wire and in v about the wire plane
  (interior wires, B = 0). Records are stored in the quadrant du0 ≥ 0, v0 ≥ 0, giving 15 × 15 cells with four times the
  statistics. Mirror in u: C1 → −C1, S2 → −S2, dk → −dk. Mirror in v: S1 → −S1, S2 → −S2, A → −A. dw, delay, N,
  r_eff are unchanged. `--no-fold` keeps the full 30 × 30 grid, to test the assumption on data.
* **Sparse cells**: a cell with fewer than `--min-records` (20) records draws from the neighbouring cells within the
  smallest square ring that reaches 20. The radius used per cell is in `coverage.csv`.
* **Training wires**: only primaries whose start wire is |k0| ≤ 1 enter the LUT (`--max-start-wire`), because the
  outer wires of the 9-wire cell feel its edge. The records are relative to k0, so generation works for any wire;
  K2A refuses clouds outside its kernel as before.
* **Holdout**: 20 % of the non-sealed events, chosen by a hash of the event id (reproducible), never used to build.
  `generate` refuses training events unless `--oracle` or `--allow-train`.

## Tests run here (synthetic, stub Garfield++/ROOT: not physics)

`bash run_primary_lut.sh selftest WORK` runs `tests/test_primary_lut_stub.sh`:
* A: `PrimaryRecords.hh` unit test (14 checks: rows, zero-ion primary, two-wire primary, dw, delay, census refusal,
  moments identical to `BirthMoments::Compute`).
* B–C: stub archives from the frozen generator source. The extractor refuses a list with a sealed slot (no output
  directory created). Its `EVENT.moments.csv` is byte-identical to `p3_birth_moments`. The zero-ion primary is kept.
* D: `build` → `generate --oracle` reproduces `p3_birth_moments` to ≤ 1e-9.
* E: the unchanged `k2a_strip_eval` (toy kernel) gives the same status and identical waveforms on true and
  oracle-generated moments.
* F: toy-world test (24 checks): oracle identity (7e-14), folding signs in all four quadrants, held-out means of N,
  charge, cloud count, S1, A and C1, folded vs unfolded agreement, refusals.

## Running on the archives (WSL)

Read-only, light: the extraction reads each archive once (about 20 ms per event, like `p3_birth_moments --batch`).
Use the K2A campaign preflight directory `PF` (it holds `inventory/events_nonsealed.txt` and `moments_nonsealed/`).
If this branch is checked out in a different worktree from the validated S-ladder run, set
`MWPC_K2A_REFERENCE_RUN` to that run (needed only for the `k2a` step).

```bash
R=test/mwpc-stage-c/cathode-ion-reference/primary-lut/run_primary_lut.sh
bash $R selftest /tmp/primary_lut_selftest_$(date +%s)
bash $R prepare
bash $R extract  "$PF"                    # prints EXTRACT=...
bash $R identity "$PF" "$EXTRACT"         # gate 1: extracted moments == preflight moments, byte for byte
bash $R build    "$EXTRACT"               # prints LUT=...; look at LUT/coverage.csv and the build line
bash $R oracle   "$LUT" "$EXTRACT"        # gate 2: records + frame reproduce every true moments file
bash $R validate "$LUT" "$EXTRACT" 5      # held-out comparison, 5 replicas; prints GEN=... and REPORT=...
bash $R k2a      "$LUT" "$EXTRACT" "$GEN" 40   # unchanged K2A on true and generated moments of 40 held-out events
```

What to send back: `LUT/lut.json`, `LUT/coverage.csv`, `REPORT/comparison.csv`, `REPORT/validate.json`, and
`K2A/strips.json`.

## Speed comparison: Geant4 + Garfield++ vs Geant4 + primary LUT

```bash
bash $R bench "$LUT" "$EXTRACT" 40        # prints BENCH=...; bench.png, bench.json, bench_events.csv
```

Per held-out muon (Geant4 is identical in both chains and left out):

| Chain | Stage | Where the time comes from |
|---|---|---|
| today | Heed primaries | campaign's own `*_muon_timing.csv` (`heed_wall_seconds`) |
| today | Garfield++ microscopic avalanche (+ archive output) | same file (`garfield_and_output_wall_seconds`) |
| today | ions → ten numbers | extraction `batch.json` (read + moments, as `p3_birth_moments`) |
| today | K2A signal | unchanged `k2a_strip_eval` on the true moments (warm median of `--repeat`) |
| fast | Poisson clusters (Heed surrogate) | timed here: N_cl ~ Poisson(λ L) along the Geant4 gas segment, electrons per cluster from the empirical table |
| fast | primary LUT → ten numbers | timed here (Python prototype, single thread) |
| fast | K2A signal | unchanged `k2a_strip_eval` on the generated moments |

The cluster model is taken from the same archives (`build` stores it in `lut.json` / `heed_cluster_sizes.npy`):
λ = clusters with at least one primary / summed Geant4 segment length, and the electrons-per-cluster table = primaries
per Heed cluster of the training events. So the fast primaries are statistically the real Heed primaries of these
muons, not an external library. The bench also checks the frame: the archived Heed primaries must lie on the Geant4
segment in the frame the fast generator uses (median distance printed; the stub test requires < 0.05 mm).
The fast stages are a Python prototype; a C++ port would be faster still. The Garfield++ times are wall seconds of the
campaign machine, the fast times wall seconds of the machine running the bench.

## What this does not do yet

* **Track context.** Draws are independent per primary given its start cell. V0 found residual correlations between
  primaries of one muon. If the event-level spreads (`A_event`, `frac_off_main_wire`, `t_spread_ns`) come out too
  narrow, the records must be conditioned on the track (angle, cluster) as well.
* **Position inside a cell.** A record keeps the cloud direction of its own start point. The cells are small, but a
  smooth correction of the direction to the new start point (or nearest-neighbour draws) is the obvious next step if
  the direction distributions show it.
* **Validity domain.** Only the conditions of the archives: 2100 V, B = 0, Ar/CO2 70:30, interior wires, muons.
  Hadrons, other voltages or geometry need new archives (or a 2100 V LUT500 transport run plus avalanche samples).
* **Speed.** Generation is a table draw per primary. The K2A evaluation itself is unchanged (per-cloud evaluation);
  merging clouds per wire and time bin and pre-shaped kernels are separate steps.
