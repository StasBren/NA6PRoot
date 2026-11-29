#!/usr/bin/env bash
# SYNTHETIC end-to-end test of the primary-LUT chain on STUB archives (stub Garfield++/ROOT from k2a-inline/tests/stubs:
# NOT physics). Needs only g++ and python3 (numpy, pandas).
#   bash test_primary_lut_stub.sh WORKDIR        (WORKDIR must not exist)
# A  PrimaryRecords.hh unit test (primary_records_t0)
# B  stub archives from the FROZEN generator source (weighted K256, full) and one with a zero-ion primary from the
#    K2A-inline source without K2A options (byte-identical archive to the frozen one, k2a-inline test C)
# C  primary_lut_extract: a list containing a sealed slot is refused before anything is opened (no OUTDIR);
#    the extracted EVENT.moments.csv is byte-identical to p3_birth_moments on the same archive; zero-ion primary kept
# D  primary_lut.py build (explicit holdout list) -> generate --oracle reproduces p3_birth_moments numerically (1e-9);
#    random generation for the held-out event runs
# E  the UNCHANGED compiled K2A evaluator (toy kernel) on p3 moments and on oracle-generated moments: same exit status,
#    and identical waveforms when usable (<= 1e-9 relative)
# G  bench v2: Geant4 segment in event.json, ionisation model in the LUT, three chains (synthetic S0 outcome), strict JSON,
#    counts, missing Garfield++ timing counted, frame check enforced, no-usable-event refusal
# H  ionisation report (archive vs historical calibration, lambda vs beta*gamma, displacements)
# I  validate-fast: complete fast chain vs held-out archives incl. K2A domain charge fractions
# J  ionisation model statistical test (test_ionization_synthetic.py)
# F  python synthetic test (test_primary_lut_synthetic.py)
set -Eeuo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"; CIR="$(cd "$HERE/.." && pwd)"
AV="$(cd "$CIR/../../mwpc-avalanche" && pwd)"; ST="$CIR/k2a-inline/tests/stubs"; ENG="$CIR/spatial-ablation/engine"
W="${1:?usage: test_primary_lut_stub.sh WORKDIR}"; [[ ! -e "$W" ]] || { echo "WORKDIR exists" >&2; exit 2; }
mkdir -p "$W/bin"; W="$(cd "$W" && pwd)"; B="$W/bin"; cd "$W"
ok(){ echo "PASS $*"; }
die(){ echo "FAIL $*" >&2; exit 1; }
CXX="${CXX:-g++}"; F="-std=c++17 -O2"

# A
$CXX $F -Wall -Wextra -I"$HERE" -I"$CIR/spatial-ablation" -o "$B/t0" "$HERE/tests/primary_records_t0.cc"
"$B/t0" > A.log || die "A unit test ($(tail -3 A.log))"
ok "A PrimaryRecords unit test ($(grep -c '^PASS' A.log) checks)"

# B
$CXX $F -I"$ST" -o "$B/frozen_stub" "$AV/phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx" 2>/dev/null
$CXX $F -I"$ST" -o "$B/inline_stub" "$AV/phaseB_native_muon_p3_noFW_penning057_k2a_inline_v1.cxx" 2>/dev/null
$CXX $F -I"$ST" -I"$CIR" -I"$CIR/spatial-ablation" -o "$B/p3_birth_moments" "$CIR/spatial-ablation/p3_birth_moments.cc"
$CXX $F -Wall -Wextra -I"$ST" -I"$CIR" -I"$CIR/spatial-ablation" -I"$HERE" -o "$B/primary_lut_extract" "$HERE/primary_lut_extract.cc" 2> build_extract.log \
  || die "B extractor build ($(grep -m3 error build_extract.log))"
SEL="$CIR/../p3_wiretruth_1000_selection.csv"
for r in 1 2 3 4; do awk -v r=$((r+1)) 'NR==1||NR==r' "$SEL" > "input$r.csv"; done   # four different generator events
mkdir -p arch/muon_0001 arch/muon_0002 arch/muon_0003 arch/muon_0004 arch/muon_0005
"$B/frozen_stub" --cathode-ion-reference input1.csv arch/muon_0001/m 2100 0 weighted 256 arch/muon_0001/ion_births.root > arch/1.log 2>&1
"$B/frozen_stub" --cathode-ion-reference input2.csv arch/muon_0002/m 2100 0 full 0 arch/muon_0002/ion_births.root > arch/2.log 2>&1
"$B/frozen_stub" --cathode-ion-reference input4.csv arch/muon_0004/m 2100 0 weighted 256 arch/muon_0004/ion_births.root > arch/4.log 2>&1
# muon_0005: the SAME crossing as muon_0001 (same generator event): must stay on the same side of the split
"$B/frozen_stub" --cathode-ion-reference input1.csv arch/muon_0005/m 2100 0 weighted 256 arch/muon_0005/ion_births.root > arch/5.log 2>&1
K2A_STUB_ZERO_PRIMARY=1 "$B/inline_stub" --cathode-ion-reference input3.csv arch/muon_0003/m 2100 0 weighted 256 arch/muon_0003/ion_births.root \
  --max-heed-primaries 3 > arch/3.log 2>&1
for s in 1 2 3 4 5; do [[ -s arch/muon_000$s/ion_births.root ]] || die "B stub archive $s ($(tail -2 arch/$s.log))"; done
ok "B three stub archives (weighted K256, full, zero-ion primary)"

# C
printf "index,channel\n7,phi\n" > sealed.csv
printf "muon_0001 %s\nmuon_0007 %s\n" "$W/arch/muon_0001/ion_births.root" "$W/arch/muon_0001/ion_births.root" > list_sealed.txt
if "$B/primary_lut_extract" --batch list_sealed.txt ex_bad --sealed sealed.csv > C0.log 2>&1; then die "C sealed slot accepted"; fi
grep -q "REFUSED: muon_0007" C0.log && [[ ! -e ex_bad ]] || die "C sealed refusal message / no output dir"
ok "C sealed slot in the list refused before any output"
: > list.txt; for s in 1 2 3 4 5; do echo "muon_000$s $W/arch/muon_000$s/ion_births.root" >> list.txt; done
"$B/primary_lut_extract" --batch list.txt ex --sealed sealed.csv > C1.log 2>&1 || die "C extract ($(tail -3 C1.log))"
if "$B/primary_lut_extract" --batch list.txt ex --sealed sealed.csv > C2.log 2>&1; then die "C existing OUTDIR accepted"; fi
for s in 1 2 3 4 5; do
  "$B/p3_birth_moments" "arch/muon_000$s/ion_births.root" "ref_000$s.csv" > /dev/null
  cmp -s "ref_000$s.csv" "ex/muon_000$s.moments.csv" || die "C moments of muon_000$s differ from p3_birth_moments"
done
ok "C extracted moments byte-identical to p3_birth_moments (5 archives); existing OUTDIR refused"
python3 - "$W" <<'EOF' || die "C zero-ion primary row"
import sys, pandas as pd, json
w = sys.argv[1]
d = pd.read_csv(f"{w}/ex/muon_0003.primaries.csv")
e = json.load(open(f"{w}/ex/muon_0003.event.json"))
z = d[d.n_clouds == 0]
assert len(z) == e["n_primaries_zero_ions"] >= 1 and (z.n_exact == 0).all(), (len(z), e)
assert d.primary.nunique() == e["n_primaries"], (d.primary.nunique(), e["n_primaries"])
EOF
ok "C zero-ion primary kept as an n_clouds = 0 record; every primary present"

# D
PL="$HERE/primary_lut.py"
echo muon_0005 > holdout_leak.txt          # muon_0005 is the same generator event as muon_0001 (training): leakage
if python3 "$PL" build ex lut_leak --holdout-list holdout_leak.txt --min-records 1 > D0.log 2>&1; then die "D leaking split accepted"; fi
grep -q "splits generator events" D0.log || die "D leakage message ($(tail -2 D0.log))"
printf "muon_0003\nmuon_0004\n" > holdout.txt   # 0003: truncated pilot archive, 0004: full
python3 "$PL" build ex lut --holdout-list holdout.txt --min-records 1 > D1.log || die "D build ($(tail -2 D1.log))"
python3 "$PL" generate lut ex oracle --events all --oracle > D2.log || die "D oracle"
python3 - "$W" <<'EOF' || die "D oracle != p3_birth_moments"
import sys, numpy as np, pandas as pd
w = sys.argv[1]
for s in (1, 2, 3, 4, 5):
    t = pd.read_csv(f"{w}/ref_000{s}.csv"); g = pd.read_csv(f"{w}/oracle/muon_000{s}.moments.csv")
    assert list(t.columns) == list(g.columns) and len(t) == len(g), s
    d = np.max(np.abs(t.to_numpy(float) - g.to_numpy(float)) / np.maximum(1, np.abs(t.to_numpy(float))))
    assert d < 1e-9, (s, d)
EOF
python3 "$PL" generate lut ex gen --seed 3 > D3.log || die "D random generation ($(tail -2 D3.log))"
ok "D split by generator event (leaking holdout refused); oracle == p3_birth_moments (5 events, <= 1e-9); random generation"

# E
$CXX -O3 -std=c++17 -o "$B/k2a_strip_eval" "$CIR/k2a-inline/k2a_strip_eval.cc" "$ENG/kernel_eval.cc"
python3 "$CIR/k2a-inline/tests/make_toy_kernel.py" toy > /dev/null
for s in 1 2 3 4 5; do
  set +e
  "$B/k2a_strip_eval" --kernel toy/kern --no-verify --moments "ref_000$s.csv" --out "evt_$s" > "E_t$s.log" 2>&1; rt=$?
  "$B/k2a_strip_eval" --kernel toy/kern --no-verify --moments "oracle/muon_000$s.moments.csv" --out "evo_$s" > "E_o$s.log" 2>&1; ro=$?
  set -e
  [[ $rt == "$ro" ]] || die "E muon_000$s: exit $rt (true) vs $ro (oracle)"
  if [[ $rt == 0 ]]; then
    python3 - "evt_$s" "evo_$s" <<'EOF' || die "E waveforms differ for muon_000$s"
import sys, numpy as np
for sub in ("replay/waveforms.csv", "prompt/prompt_waveforms.csv"):
    a = np.loadtxt(f"{sys.argv[1]}/{sub}", delimiter=",", skiprows=1); b = np.loadtxt(f"{sys.argv[2]}/{sub}", delimiter=",", skiprows=1)
    assert open(f"{sys.argv[1]}/{sub}").readline() == open(f"{sys.argv[2]}/{sub}").readline()
    assert a.shape == b.shape and np.max(np.abs(a - b)) <= 1e-9 * max(1, np.max(np.abs(a)))
EOF
  fi
  echo "  muon_000$s: evaluator exit $rt on both"
done
ok "E unchanged K2A evaluator: same status and waveforms on true and oracle-generated moments"

# G  bench v2
python3 - "$W" <<'PYG' || die "G event.json segment / ionisation model"
import sys, json
w = sys.argv[1]
e = json.load(open(f"{w}/ex/muon_0001.event.json"))
assert all(isinstance(e[k], float) for k in ("u_in_mm", "v_in_mm", "w_in_mm", "u_out_mm", "v_out_mm", "w_out_mm")), e
m = json.load(open(f"{w}/lut/lut.json"))
c = m["ionization"]
assert c and c["lambda_global_per_mm"] > 0 and c["events"] >= 1 and m["split"]["unit"].startswith("generator event"), c
PYG
mkdir -p s0/muons/muon_0001                 # SYNTHETIC S0 outcome (format of k2a_validation_muon.py), timing value made up
echo '{"label": "SYNTHETIC", "runtime": {"S0": {"total_T1_single_pass": 12.5, "total_T0_single_pass": 11.0}, "K2A": {}}}' \
  > s0/muons/muon_0001/outcome.json
python3 "$PL" bench lut ex bench --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --events 5 --repeat 2 --k2a-repeat 2 \
  --s0-outcomes s0 > G.log 2>&1 || die "G bench ($(tail -3 G.log))"
python3 - "$W" <<'PYG' || die "G bench output"
import sys, json
w = sys.argv[1]
b = json.load(open(f"{w}/bench/bench.json"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
c = b["counts"]
assert c["attempted"] == 3 and c["garfield_timing_missing"] == 0 and c["with_s0_measurement"] == 1, c   # holdout 0003, 0004 + S0 0001
sp = b["paired_speedups"]
k1 = [k for k in sp if k.startswith("chain1")][0]
assert sp[k1]["events"] == 1 and sp[k1]["median_of_paired_ratios"] > 0, sp
assert b["frame_check"]["failed_events"] == [] and b["frame_check"]["median_mm"] < 0.05, b["frame_check"]
assert set(b["chains"]) == {"1", "2", "3"} and "Geant4 EXCLUDED" in b["scope"]
PYG
mkdir -p s0b/muons/muon_0004             # S0 time present but no Garfield++ timing: must not form a chain-1 pair
echo '{"runtime": {"S0": {"total_T1_single_pass": 9.0}, "K2A": {}}}' > s0b/muons/muon_0004/outcome.json
mv arch/muon_0004/m_muon_timing.csv arch/muon_0004/m_muon_timing.csv.hidden      # one event without Garfield++ timing
python3 "$PL" bench lut ex bench_missing --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --events 5 --repeat 1 --k2a-repeat 1 \
  --s0-outcomes s0b > G2.log 2>&1 || die "G bench with missing timing ($(tail -3 G2.log))"
mv arch/muon_0004/m_muon_timing.csv.hidden arch/muon_0004/m_muon_timing.csv
python3 - "$W" <<'PYG' || die "G missing Garfield++ timing not counted"
import sys, json
b = json.load(open(f"{sys.argv[1]}/bench_missing/bench.json"))
assert b["counts"]["garfield_timing_missing"] == 1 and b["counts"]["with_s0_measurement"] == 0, b["counts"]
PYG
if python3 "$PL" bench lut ex bench_frame --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --events 5 --repeat 1 --k2a-repeat 1 \
     --frame-tol-mm 0 > G3.log 2>&1; then die "G frame-check failure not enforced"; fi
grep -q "FRAME CHECK FAILED" G3.log && [[ -s bench_frame/bench.json ]] || die "G frame-check message ($(tail -2 G3.log))"
cp -r ex ex_noseg && python3 - "$W/ex_noseg" <<'PYG'
import sys, json, glob
for f in glob.glob(f"{sys.argv[1]}/*.event.json"):
    e = json.load(open(f)); e["u_out_mm"] = None; json.dump(e, open(f, "w"))
PYG
if python3 "$PL" bench lut ex_noseg bench_none --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --events 5 > G4.log 2>&1; then
  die "G no-usable-event case accepted"; fi
grep -q "no usable event" G4.log || die "G no-usable message ($(tail -2 G4.log))"
ok "G bench: three chains, strict JSON, counts (attempted, missing timing, S0 pairs), frame check enforced, no-usable refused"

# H  ionisation report
python3 "$PL" ionization lut ex ion --bootstrap 50 > H.log 2>&1 || die "H ionization ($(tail -3 H.log))"
python3 - "$W" <<'PYG' || die "H ionization report"
import sys, json
r = json.load(open(f"{sys.argv[1]}/ion/ionization_report.json"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
assert r["archive_all"]["value"]["clusters"] > 0 and len(r["compare_all_vs_historical_20k"]) >= 12, r.keys()
assert r["displacement_from_cluster_point"]["electrons"] > 0 and "lambda_vs_beta_gamma" in r
PYG
ok "H ionisation report: archive vs historical table, lambda vs beta*gamma, displacements, strict JSON"

# I  complete fast chain validation
python3 "$PL" validate-fast lut ex vfast --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --replicas 2 --bootstrap 50 > I.log 2>&1 \
  || die "I validate-fast ($(tail -3 I.log))"
python3 - "$W" <<'PYG' || die "I validate-fast output"
import sys, json
r = json.load(open(f"{sys.argv[1]}/vfast/validate_fast.json"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
assert set(r["comparisons"]) == {"fast_empirical", "fast_point", "lut_real_heed"}, r["comparisons"].keys()
assert set(r["domain"]) >= {"true", "fast_empirical", "fast_point", "lut_real_heed"}
d = r["domain"]["true"]
assert all(k in d for k in ("r_eff_outside_radial_grid_charge_fraction", "unsupported_anode_charge_fraction",
                            "strip_offset_outside_table_charge_fraction", "time_outside_window_charge_fraction")), d
q = {x["quantity"] for x in r["comparisons"]["fast_empirical"]}
assert {"clusters_per_mm", "electrons_kept", "zero_ion_fraction", "UV_ratio", "m_wires_hit"} <= q, q
assert r["frame_check"]["failed_events"] == []
assert r["events_used"] == 1 and "muon_0003" in r["skipped"] and r["skipped"]["muon_0003"].startswith("truncated"), r["skipped"]
PYG
ok "I validate-fast: complete fast chain (empirical and point clusters) and LUT-alone vs held-out archives; domain charge by reason"
python3 "$PL" validate-fast lut ex vfast_ion --no-k2a --replicas 2 --bootstrap 50 > I2.log 2>&1 || die "I validate-fast --no-k2a ($(tail -3 I2.log))"
[[ ! -e vfast_ion/k2a ]] || die "I --no-k2a ran the evaluator"
python3 - "$W" <<'PYG' || die "I validate-fast --no-k2a output"
import sys, json
r = json.load(open(f"{sys.argv[1]}/vfast_ion/validate_fast.json"), parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
assert r["kernel"] is None and r["k2a_usable_fraction"]["true"] is None and r["domain"]["true"]["k2a"] == "not run"
q = {x["quantity"] for x in r["comparisons"]["fast_empirical"]}
assert {"clusters_per_mm", "electrons_kept", "zero_ion_fraction", "m_wires_hit", "m_charge_fC"} <= q, q
assert "UV_ratio" not in q, "strip observables without K2A"
PYG
ok "I validate-fast --no-k2a: ion-cloud-level fast chain without kernel or evaluator"

# J
python3 "$HERE/tests/test_ionization_synthetic.py" > J.log 2>&1 || die "J ionisation model ($(grep FAIL J.log | head -3))"
ok "J ionisation model: lambda per beta*gamma, K pmf, dispersion, gas-boundary losses, templates, strict JSON ($(grep -c '^PASS' J.log) checks)"

# F
python3 "$HERE/tests/test_primary_lut_synthetic.py" "$W/py" > F.log 2>&1 || die "F python synthetic ($(grep FAIL F.log | head -3))"
ok "F python synthetic test ($(grep -c '^PASS' F.log) checks)"
echo "PASS primary-LUT stub chain (stub Garfield/ROOT, NOT physics); work dir $W"
