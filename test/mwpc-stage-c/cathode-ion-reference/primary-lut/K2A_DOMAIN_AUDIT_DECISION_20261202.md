# K2A-v2 decision record: domain failures in 977 real 2100 V muons

**Status 2026-12-02:** exact read-only K2A audit completed on WSL; 100 ns batch numerical parity PASSED on 38 previously processed nonsealed events (30 usable, 8 blocked; maximum U/V 100 ns charge discrepancy 1.4210854715202004e-13 fC). No sealed events touched. K2A frozen physics, kernels and acceptance criteria unchanged.

## Reproducible frozen input paths

- MIP: /home/stanm/na6p/primary_lut_2100_runs/mip_chain_20261201T175528Z/mip_events.csv
- Extract: /home/stanm/na6p/primary_lut_2100_runs/extract_20261129T205739Z/events
- Kernel: /home/stanm/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5
- LUT2: /home/stanm/na6p/primary_lut_2100_runs/lut_20261130T190842Z (224989 primary records, +185825 extras, oracle PASS)
- Domain audit: /home/stanm/na6p/primary_lut_2100_runs/k2a_domain_audit_v1/audit.json
- Geometry parity: /home/stanm/na6p/primary_lut_2100_runs/fast10k_frame_gate_v1/frame_gate.json (977/977 pass across stations 0–5)

## Measured K2A domain limitations

| Metric | Value |
|---|---:|
| Existing nonsealed muons | 977 |
| Usable | 929 |
| Blocked | 48 (4.91%) |
| Blocked events labeled R_EFF_ABOVE_GRID | 46 |
| Blocked events labeled WIRE_NOT_IN_KERNEL | 2 |
| Invalid radius clouds | 48 |
| Unsupported-wire cloud rows | 749 |
| Supported wire offsets | -1,0,+1 |
| r_eff lookup range | 15.0001–135.246 um |
| Blocked events with total invalid-cloud charge fraction <=1e-6 | 39 of 48 |
| Blocked events with invalid-charge fraction <=1e-5 | **46 of 48** |
| Mean event ion charge: accepted | 281.633 fC |
| Mean event ion charge: blocked | 736.612 fC |
| Maximum invalid-charge fraction in blocked events | 78.1% |

Cloud-level reason counts are NOT blocked-event counts. Two multiwire blocked muons, muon_0664 and muon_0599, contain many wire +2/+3 clouds, individually with tens of fC. They cannot be dropped.

### Proposed K2A-v2a: tiny-radius-cloud treatment, only after bounding error

The 46 radius-only rejected events have total out-of-domain avalanche charge fraction <1e-5 and are potential candidates for a **physically demonstrated** negligible-response bound, not immediate acceptance. First generate a separate reference for the r_eff>135.246 um domain and compare per-strip waveforms, 100 ns integrated charge, lead-strip peak and hit/threshold outcomes. Define absolute and relative error tolerances *before* deciding whether to omit a small charge. No radial clamping or silent loss.

### Proposed K2A-v2b: genuine extended interior wires

The two blocked high-angle/multiwire muons require additional validated wire kernels, starting with offsets ±2,±3 and wider combinations. Compare S0 to K2A-v2 over 1/2/3/5/8 active anodes, relevant incidence-angle bins and charge/cloud-count bins. Do not merely translate the full K2A basis: K0 translation was promising but early KA discrepancies were previously seen. Exclude chamber fringe behavior separately. Large hadron avalanches can have upstream space-charge/nonlinear gain effects; additive K2A readout does not fix those.

### Batch numerical parity runtime issue

The first C++ parity run failed because Python CSV CRLF line endings did not match the original C++ header parser; the original WSL log confirmed the header mismatch. The corrected program was compiled and passed K2A batch gate v2 (30 accepted and 8 blocked nonsealed muons). The original failure log is retained at:

/home/stanm/na6p/primary_lut_2100_runs/k2a_batch_gate_v1/batch.log

Do not rerun into that output directory. Rebuild unchanged-target K2A batch and use k2a_batch_gate_v2. Require matching U and V charge at 100 ns with existing 7 us K2A data for previously listed nonsealed events before initiating 10k.

## Updated WSL commands

~~~bash
cd ~/na6p/src/NA6PRoot-primary-lut-2100
git fetch origin
git merge --ff-only origin/dev/primary-lut-2100v-20261129
P=test/mwpc-stage-c/cathode-ion-reference/primary-lut
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
LUT="$R/lut_20261130T190842Z"
MIP="$R/mip_chain_20261201T175528Z/mip_events.csv"
EXTRACT="$R/extract_20261129T205739Z/events"
KERNEL="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"

cat "$R/k2a_batch_gate_v1/batch.log"
"$V" "$P/lut_subsample_audit.py" --lut "$LUT" \
  --out "$R/lut2_density100_250_500_1000_v1"
cmake --build "$R/fast10k_batch_build_v1" --target k2a_batch_100ns -j2
BATCH="$R/fast10k_batch_build_v1/k2a_batch_100ns"
python3 "$P/k2a_batch_gate.py" --mip-events "$MIP" --extract "$EXTRACT" \
  --kernel "$KERNEL" --batch-bin "$BATCH" --out "$R/k2a_batch_gate_v2"

explorer.exe "$(wslpath -w "$R/k2a_batch_gate_v2")"
explorer.exe "$(wslpath -w "$R/lut2_density100_250_500_1000_v1")"
~~~

**Interpretation boundary:** numerical domain recovery ≠ physically validated detector response. This work does not yet constitute a 10,000-event genuine Garfield++ study at 2100 V.
