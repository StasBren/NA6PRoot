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
# K  stage-1 wrapper (run_stage1_lut_only.sh) and runner gates: fail-fast, identity completeness, no K2A
# L  extra electrons (seeded generator copy, plan, smoke, run, resume, failure, extraction + check, compare, build --extra)
# M  kNN record draw, diagnose, inner split / tune-k (training-only choice of k), validate-knn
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

# K  stage-1 wrapper + runner gates on the stub archives: fail-fast, completeness, no K2A
mkdir -p pf/inventory pf/moments_nonsealed/chunk_000 sel
cp list.txt pf/inventory/events_nonsealed.txt; cp sealed.csv sel/sealed_validation20.csv
printf '{"pass": true, "selection": "%s", "n_sealed": 1, "archive": "%s", "problems": []}\n' "$W/sel" "$W/arch" > pf/inventory/inventory_check.json
for s in 1 2 3 4 5; do cp "ref_000$s.csv" "pf/moments_nonsealed/chunk_000/muon_000$s.moments.csv"; done
cp -r pf pf_miss; rm pf_miss/moments_nonsealed/chunk_000/muon_0004.moments.csv
cp -r pf pf_diff; sed -i '2s/[0-9]$/7/' pf_diff/moments_nonsealed/chunk_000/muon_0002.moments.csv
cmp -s pf/moments_nonsealed/chunk_000/muon_0002.moments.csv pf_diff/moments_nonsealed/chunk_000/muon_0002.moments.csv && die "K test setup"
cp -r pf pf_dup; mkdir pf_dup/moments_nonsealed/chunk_001; cp pf/moments_nonsealed/chunk_000/muon_0001.moments.csv pf_dup/moments_nonsealed/chunk_001/
cp -r pf pf_fail; echo "muon_0006 $W/arch_bad/muon_0006/ion_births.root" >> pf_fail/inventory/events_nonsealed.txt
mkdir -p arch_bad/muon_0006; head -c 4096 /dev/urandom > arch_bad/muon_0006/ion_births.root   # present but unreadable
cp ref_0001.csv pf_fail/moments_nonsealed/chunk_000/muon_0006.moments.csv
S1(){ local st="$1"; shift; env MWPC_SIGNAL40_OUTPUT="$W/sel" MWPC_PRIMARY_LUT_OUT="$W/kout_$(basename "$st" .env)" \
  MWPC_PRIMARY_LUT_BUILD="$B" MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 bash "$HERE/run_stage1_lut_only.sh" "$st" "$@"; }
RUNR(){ env MWPC_SIGNAL40_OUTPUT="$W/sel" MWPC_PRIMARY_LUT_OUT="$W/kout_direct" MWPC_PRIMARY_LUT_BUILD="$B" \
  MWPC_K2A_REFERENCE_RUN=/nonexistent bash "$HERE/run_primary_lut.sh" "$@"; }
has(){ grep -q "^$2=" "$1"; }
# stage 0 / init: a selection other than the preflight's is refused, the recorded one is found without exporting it
mkdir -p sel_other; cp sealed.csv sel_other/sealed_validation20.csv
if env MWPC_SIGNAL40_OUTPUT="$W/sel_other" MWPC_PRIMARY_LUT_OUT="$W/kout_other" MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 \
   bash "$HERE/run_stage1_lut_only.sh" st_other.env init pf > K_other.log 2>&1; then die "K init with a foreign selection"; fi
[[ ! -e st_other.env ]] && grep -q "is the one the preflight used" K_other.log || die "K foreign selection message / STATE created"
env -u MWPC_SIGNAL40_OUTPUT MWPC_PRIMARY_LUT_OUT="$W/kout_rec" MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 \
  bash "$HERE/run_stage1_lut_only.sh" st_rec.env init pf > K_rec.log 2>&1 || die "K init from recorded selection ($(tail -3 K_rec.log))"
grep -q "^SELECTION=$W/sel$" st_rec.env || die "K recorded selection not used"
python3 "$HERE/stage0_check.py" pf > K_s0.log 2>&1 || die "K stage0_check ($(tail -3 K_s0.log))"
# failures: each stops with non-zero exit and records nothing
for v in miss dup; do                       # stage 0 inside init already sees missing / duplicated references
  if S1 "st_$v.env" init "pf_$v" > "K_$v.log" 2>&1; then die "K init accepted pf_$v"; fi
  [[ ! -e "st_$v.env" ]] && grep -q "STAGE 0 FAIL" "K_$v.log" || die "K pf_$v: STATE created or no stage-0 message"
done
S1 st_diff.env init pf_diff > K_diff.log 2>&1 || die "K init pf_diff ($(tail -3 K_diff.log))"
S1 st_diff.env extract >> K_diff.log 2>&1 || die "K extract pf_diff"
if S1 st_diff.env identity >> K_diff.log 2>&1; then die "K identity passed with a changed reference"; fi
if has st_diff.env IDENTITY; then die "K identity recorded for pf_diff"; fi
if S1 st_diff.env build >> K_diff.log 2>&1; then die "K build ran without identity"; fi
python3 - "$W" <<'PYG' || die "K identity report (changed reference)"
import sys, json, glob
r = json.load(open(glob.glob(f"{sys.argv[1]}/kout_st_diff/extract_*/identity.json")[0]))
assert not r["pass"] and r["problems"] == {"moments_differ": ["muon_0002"]}, r["problems"]
PYG
S1 st_fail.env init pf_fail > K_fail.log 2>&1 || die "K init pf_fail ($(tail -3 K_fail.log))"
if S1 st_fail.env extract >> K_fail.log 2>&1; then die "K extraction with a failed event passed"; fi
if has st_fail.env EXTRACT; then die "K partial extraction recorded"; fi
grep -q "EXTRACT not set" K_fail.log || die "K extraction failure message"
# the complete stage 1, with gates checked directly on the runner on the way
S1 st_ok.env init pf > K_ok.log 2>&1
S1 st_ok.env extract >> K_ok.log 2>&1 || die "K extract ($(tail -3 K_ok.log))"
if S1 st_ok.env extract >> K_ok.log 2>&1; then die "K extract re-run accepted"; fi
EXK="$(sed -n 's/^EXTRACT=//p' st_ok.env)"
if RUNR build "$EXK" --holdout-list holdout.txt --min-records 1 > K_direct.log 2>&1; then die "K runner build without gate 1"; fi
# identity itself (runner, same extraction): missing and duplicated references fail; failed reports are kept aside
for v in miss dup; do
  if RUNR identity "pf_$v" "$EXK" > "K_id_$v.log" 2>&1; then die "K runner identity passed with pf_$v"; fi
done
python3 - "$EXK" <<'PYG' || die "K identity reports (missing / duplicated)"
import sys, json, glob, os
d = os.path.dirname(sys.argv[1])
reps = [json.load(open(f)) for f in sorted(glob.glob(f"{d}/identity.json*"))]
probs = [r["problems"] for r in reps]
assert len(reps) == 2 and not any(r["pass"] for r in reps), probs
assert {"reference_missing": ["muon_0004"]} in probs, probs
assert any(list(p) == ["reference_duplicated"] and len(p["reference_duplicated"]) == 1 for p in probs), probs
PYG
S1 st_ok.env identity >> K_ok.log 2>&1 || die "K identity ($(tail -3 K_ok.log))"
if S1 st_ok.env identity >> K_ok.log 2>&1; then die "K passed identity re-run accepted"; fi
S1 st_ok.env build --holdout-list "$W/holdout.txt" --min-records 1 >> K_ok.log 2>&1 || die "K build ($(tail -3 K_ok.log))"
LUTK="$(sed -n 's/^LUT=//p' st_ok.env)"
if RUNR validate "$LUTK" "$EXK" 2 > K_direct2.log 2>&1; then die "K runner validate without gate 2"; fi
if S1 st_ok.env validate 2 >> K_ok.log 2>&1; then die "K wrapper validate without oracle"; fi
S1 st_ok.env oracle >> K_ok.log 2>&1 || die "K oracle ($(tail -3 K_ok.log))"
S1 st_ok.env ionization >> K_ok.log 2>&1 || die "K ionization ($(tail -3 K_ok.log))"
S1 st_ok.env validate 2 >> K_ok.log 2>&1 || die "K validate ($(tail -3 K_ok.log))"
S1 st_ok.env validate-fast-ion 0 2 >> K_ok.log 2>&1 || die "K validate-fast-ion ($(tail -3 K_ok.log))"
for k in EXTRACT IDENTITY LUT ORACLE ION GEN REPORT VFASTION; do has st_ok.env $k || die "K state lacks $k"; done
[[ -z "$(ls -d kout_st_ok/*/k2a 2>/dev/null)" ]] || die "K stage 1 ran K2A"
python3 - "$W" <<'PYG' || die "K gate reports"
import sys, json
w = sys.argv[1]
st = dict(l.strip().split("=", 1) for l in open(f"{w}/st_ok.env") if "=" in l and not l.startswith("#"))
i = json.load(open(st["IDENTITY"])); o = json.load(open(st["ORACLE"]))
assert i["pass"] and i["byte_identical"] == i["inventory_events"] == 5 and not i["problems"], i
assert o["pass"] and o["events"] == 5 and not o["missing"] and not o["differ"], o
PYG
ok "K stage 1 wrapper: missing/differing/duplicated references and a failed extraction stop with nothing recorded; gates 1-2 enforced by wrapper and runner; complete stage 1 without K2A"

# L  extra electrons: seeded copy of the frozen generator (diff check, equivalence), plan, smoke, run, resume, failure
python3 "$HERE/check_seeded_generator_diff.py" --report L_diff.json > L_diff.log || die "L seeded diff check ($(tail -2 L_diff.log))"
SEEDSRC="$AV/phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx"
{ cat "$SEEDSRC"; echo "int gSeedPathTampered = 0;"; } > seeded_tampered.cxx
if python3 "$HERE/check_seeded_generator_diff.py" --seeded seeded_tampered.cxx > L_diff_bad.log 2>&1; then die "L tampered copy accepted"; fi
$CXX $F -I"$ST" -o "$B/mwpc_p3_noFW_penning057_seeded_primaries_v1" "$SEEDSRC" 2> L_build.log || die "L seeded build ($(grep -m2 error L_build.log))"
printf 'source_sha256 phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx %s\n' "$(sha256sum "$SEEDSRC" | cut -d' ' -f1)" > "$B/primary_lut_build_info.txt"
# equivalence: the frozen run's own Heed primaries as seeds -> identical records, per-seed table and ion reservoir
python3 - arch/muon_0001/m_heed_primaries.csv L_seeds_0001.csv <<'PYG'
import sys, csv
r = list(csv.DictReader(open(sys.argv[1])))
with open(sys.argv[2], "w") as f:
    f.write("seed_index,cluster_index,u_rel_cm,v_abs_cm,w_rel_cm,t_ns\n")
    for i, x in enumerate(r):
        assert int(x["primary_index"]) == i
        f.write(f"{i},{x['cluster_index']},{x['u_rel_cm']},{x['v_abs_cm']},{x['w_rel_cm']},{x['t_ns']}\n")
PYG
mkdir -p L_eq
"$B/mwpc_p3_noFW_penning057_seeded_primaries_v1" --seeded-cathode-ion-reference input1.csv L_eq/m 2100 0 weighted 256 L_eq/ion_births.root \
  L_seeds_0001.csv > L_eq/physics.log 2>&1 || die "L seeded run ($(tail -2 L_eq/physics.log))"
grep -q "^SEEDED_PRIMARIES=" L_eq/physics.log || die "L seeded mode not announced"
echo "muon_0001 $W/L_eq/ion_births.root" > L_eq_list.txt
"$B/primary_lut_extract" --batch L_eq_list.txt L_eq_ex --sealed sealed.csv > L_eq_ex.log 2>&1 || die "L extract seeded"
for f in primaries.csv moments.csv frame.json event.json; do cmp -s "L_eq_ex/muon_0001.$f" "ex/muon_0001.$f" || die "L seeded $f differs from the frozen run"; done
cmp -s L_eq/m_seed.csv arch/muon_0001/m_seed.csv && cmp -s L_eq/m_ion_birth_sample.csv arch/muon_0001/m_ion_birth_sample.csv \
  || die "L per-seed table / ion reservoir differ from the frozen run"
XE(){ env MWPC_PRIMARY_LUT_BUILD="$B" MWPC_PRIMARY_LUT_OUT="$W/xout" MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 bash "$HERE/run_extra_electrons.sh" "$@"; }
XE plan lut 3 100 > L_plan.log 2>&1 || die "L plan ($(tail -2 L_plan.log))"
PLANX="$(sed -n 's/^PLAN=//p' L_plan.log)"; [[ -s "$PLANX/plan.json" ]] || die "L no plan"
if XE run "$PLANX" 2 > L_run0.log 2>&1; then die "L run without smoke accepted"; fi
XE smoke "$PLANX" > L_smoke.log 2>&1 || die "L smoke ($(tail -3 L_smoke.log))"
XE run "$PLANX" 2 > L_run1.log 2>&1 || die "L run ($(tail -3 L_run1.log))"
grep -q "PASS all" L_run1.log || die "L run did not finish all chunks"
XE run "$PLANX" 2 > L_run2.log 2>&1 && grep -q "already DONE" L_run2.log || die "L rerun of a finished plan"
XE status "$PLANX" > L_status.log 2>&1 || die "L status"
C1="$(ls -d "$PLANX"/chunks/c* | sed -n 2p)"; rm "$C1/DONE"; cp "$C1/seeds.csv" L_seeds_backup.csv; sed -i '1s/.*/bad,header/' "$C1/seeds.csv"
if XE run "$PLANX" 2 > L_run3a.log 2>&1 || ! grep -q "changed since planning" L_run3a.log; then die "L seed file changed after planning not refused"; fi
cp "$PLANX/plan.json" L_plan_backup.json
python3 - "$PLANX" "$C1" <<'PYG'
import hashlib, json, os, sys
plan, c1 = sys.argv[1], sys.argv[2]; p = json.load(open(f"{plan}/plan.json"))
for c in p["chunks"]:
    if os.path.realpath(f"{plan}/{c['dir']}") == os.path.realpath(c1):
        c["seeds_sha256"] = hashlib.sha256(open(f"{c1}/seeds.csv", "rb").read()).hexdigest()
json.dump(p, open(f"{plan}/plan.json", "w"), indent=1)
PYG
if XE run "$PLANX" 2 > L_run3.log 2>&1; then die "L failing chunk not reported"; fi
ls -d "$C1"/failed_* > /dev/null 2>&1 && [[ ! -e "$C1/DONE" ]] || die "L failed attempt not kept / DONE written"
cp L_seeds_backup.csv "$C1/seeds.csv"; cp L_plan_backup.json "$PLANX/plan.json"
XE run "$PLANX" 2 > L_run4.log 2>&1 && grep -q "PASS all" L_run4.log || die "L resume after a fixed chunk ($(tail -2 L_run4.log))"
# no planned start inside the 30 um anode
python3 - "$PLANX" <<'PYG' || die "L plan places an electron inside the anode"
import glob, sys, numpy as np, pandas as pd
q = pd.concat(pd.read_csv(f) for f in glob.glob(f"{sys.argv[1]}/chunks/c*/placement.csv"))
assert (np.hypot(q.u_mm, q.v_mm) >= 0.0155).all()
PYG
# repair: a chunk with an unsuccessful primary is re-planned without it and re-run (here: injected, outside the anode)
python3 - "$PLANX" <<'PYG'
import pandas as pd, sys
f = f"{sys.argv[1]}/chunks/c0000/out/m_seed.csv"; d = pd.read_csv(f, dtype=str); d.loc[d.primary_index == "1", "successful"] = "0"
d.to_csv(f, index=False)
PYG
NE0="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["electrons"])' "$PLANX/plan.json")"
XE repair "$PLANX" --dry-run > L_rep0.log 2>&1 || true; grep -q "1 elsewhere" L_rep0.log || die "L repair dry run ($(tail -2 L_rep0.log))"
if XE repair "$PLANX" > L_rep1.log 2>&1; then die "L failure outside the anode repaired without --allow-other"; fi
XE repair "$PLANX" --allow-other > L_rep2.log 2>&1 || die "L repair ($(tail -2 L_rep2.log))"
[[ ! -e "$PLANX/chunks/c0000/DONE" ]] && ls -d "$PLANX"/chunks/c0000/out_failed_* > /dev/null && [[ -s "$PLANX/repairs.json" ]] || die "L repair bookkeeping"
XE run "$PLANX" 2 > L_run5.log 2>&1 && grep -q "PASS all" L_run5.log || die "L run after repair ($(tail -2 L_run5.log))"
python3 -c 'import json,sys; p=json.load(open(sys.argv[1])); assert p["electrons"] == int(sys.argv[2]) - 1, (p["electrons"], sys.argv[2])' "$PLANX/plan.json" "$NE0" \
  || die "L plan electrons after repair"
ls "$PLANX"/repair_mapping_*.csv > /dev/null 2>&1 && [[ ! -e "$PLANX/repair.pending.json" ]] || die "L repair mapping / journal"
python3 - "$PLANX" <<'PYG' || die "L repair mapping / recount content"
import glob, json, sys, pandas as pd
plan = sys.argv[1]; p = json.load(open(f"{plan}/plan.json")); m = pd.read_csv(glob.glob(f"{plan}/repair_mapping_*.csv")[0])
assert (m.new_seed_index == -1).sum() == 1 and "cells_below_target" in p
c0 = next(c for c in p["chunks"] if c["dir"] == "chunks/c0000")
r = m[m.new_seed_index >= 0]; assert (r.new_garfield_seed == 1 + (c0["heed_seed"] + 104729 * (r.new_seed_index + 1)) % 2000000000).all()
cells = pd.read_csv(f"{plan}/cells.csv"); assert cells.extra.sum() == p["electrons"], (cells.extra.sum(), p["electrons"])
PYG
XE recount "$PLANX" > L_recount.log 2>&1 && grep -q "PASS recount" L_recount.log || die "L recount ($(tail -2 L_recount.log))"
echo '{}' > "$PLANX/repair.pending.json"
if XE run "$PLANX" 2 > L_run6.log 2>&1; then die "L run with an unresolved repair journal"; fi
rm "$PLANX/repair.pending.json"
# read-only anode scan of the (stub) archive: none in the real stub archives; an injected one is found
python3 "$HERE/anode_scan.py" pf L_anode.json > L_anode.log 2>&1 || die "L anode scan ($(tail -2 L_anode.log))"
python3 -c 'import json,sys; j=json.load(open(sys.argv[1])); assert j["slots_scanned"] >= 5 and j["slots_with_unsuccessful"] == 0, j' L_anode.json \
  || die "L anode scan content"
cp -r arch arch_anode; cp -r pf pf_anode
sed -i "s#\"archive\": \"$W/arch\"#\"archive\": \"$W/arch_anode\"#" pf_anode/inventory/inventory_check.json
python3 - arch_anode/muon_0002/m_seed.csv <<'PYG'
import pandas as pd, sys
d = pd.read_csv(sys.argv[1], dtype=str); d.loc[d.primary_index == "0", ["seed_u_mm", "seed_v_mm", "successful"]] = ["3.004", "0.003", "0"]
d.to_csv(sys.argv[1], index=False)
PYG
python3 "$HERE/anode_scan.py" pf_anode L_anode2.json > L_anode2.log 2>&1 || die "L anode scan 2"
python3 -c 'import json,sys; j=json.load(open(sys.argv[1])); assert j["slots_with_unsuccessful_inside_anode_only"] == 1 and j["affected_slots"][0]["slot"] == "muon_0002", j["affected_slots"]' L_anode2.json \
  || die "L anode scan: injected start inside the anode not found"
XS(){ env MWPC_SIGNAL40_OUTPUT="$W/sel" MWPC_PRIMARY_LUT_BUILD="$B" MWPC_PRIMARY_LUT_OUT="$W/xout" MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 bash "$HERE/run_extra_electrons.sh" "$@"; }
# extraction through the runner + check gate (one record per planned electron at its planned start)
XS extract "$PLANX" > L_ex.log 2>&1 || die "L extract extra ($(tail -3 L_ex.log))"
LEX="$(sed -n 's/^EXTRA_EXTRACT=//p' L_ex.log)"; [[ -d "$LEX" ]] || die "L no EXTRA_EXTRACT"
python3 - "$PLANX" "$LEX" <<'PYG' || die "L extra records vs plan"
import json, sys, numpy as np, pandas as pd
plan, ex = sys.argv[1], sys.argv[2]
p = json.load(open(f"{plan}/plan.json")); n = 0
for c in p["chunks"]:
    r = pd.read_csv(f"{ex}/{c['extract_id']}.primaries.csv").drop_duplicates("primary").sort_values("primary")
    q = pd.read_csv(f"{plan}/{c['dir']}/placement.csv")
    assert len(r) == len(q) == c["electrons"] and (r.k0 == 0).all()
    assert np.allclose(r.u0_mm, q.u_mm, atol=1e-9, rtol=0) and np.allclose(r.v0_mm, q.v_mm, atol=1e-9, rtol=0)
    n += len(r)
assert n == p["electrons"], (n, p["electrons"])
j = json.load(open(f"{ex}/../extra_check.json")); assert j["pass"] is True and j["records"] == n, j
PYG
# the check refuses a placement that does not match the records, and an output changed after the run
cp -r "$PLANX" L_plan_bad; python3 - L_plan_bad <<'PYG'
import pandas as pd, sys
f = f"{sys.argv[1]}/chunks/c0000/placement.csv"; q = pd.read_csv(f); q.loc[0, "u_mm"] += 0.01; q.to_csv(f, index=False)
PYG
if python3 "$HERE/extra_electrons.py" check L_plan_bad "$LEX" L_bad_check.json > L_bad.log 2>&1; then die "L wrong placement accepted"; fi
cp -r "$PLANX" L_plan_bad2; echo x >> L_plan_bad2/chunks/c0000/out/physics.log
if python3 "$HERE/extra_electrons.py" check L_plan_bad2 "$LEX" L_bad_check2.json > L_bad2.log 2>&1; then die "L changed output accepted"; fi
# comparison with the plan LUT's archive training records (runs; verdict written)
XS compare "$PLANX" "$LEX" "$W/ex" > L_cmp.log 2>&1 || die "L compare ($(tail -3 L_cmp.log))"
CMP="$(sed -n 's/^COMPARE=//p' L_cmp.log)"
python3 -c 'import json,sys; j=json.load(open(sys.argv[1])); assert j["verdict"] in ("CONSISTENT","DIFFERENT") and j["extra_records"] > 0 and j["archive_records"] > 0' \
  "$CMP/compare.json" || die "L compare report"
# build with the extra records: they join training only; split, holdout and archive records unchanged; oracle unchanged
python3 "$PL" build ex lut_x --holdout-list holdout.txt --min-records 1 --extra "$LEX" > L_build.log 2>&1 || die "L build --extra ($(tail -2 L_build.log))"
python3 - lut lut_x "$LEX" <<'PYG' || die "L build --extra content"
import json, sys, numpy as np
from pathlib import Path
a, b, ex = (Path(x) for x in sys.argv[1:])
ja, jb = json.loads((a / "lut.json").read_text()), json.loads((b / "lut.json").read_text())
nx = sum(1 for f in ex.glob("extra_*.primaries.csv") for _ in [0])
assert jb["records_archive"] == ja["records"], (jb["records_archive"], ja["records"])
assert jb["records_extra"] > 0 and jb["records"] == ja["records"] + jb["records_extra"]
assert (a / "holdout_events.txt").read_text() == (b / "holdout_events.txt").read_text()
assert (a / "train_events.txt").read_text() == (b / "train_events.txt").read_text()
assert len((b / "extra_events.txt").read_text().split()) == nx == jb["extra"]["events"]
assert jb["split"] == ja["split"] and jb["inputs_sha256"] == ja["inputs_sha256"]
PYG
if python3 "$PL" build ex lut_xx --holdout-list holdout.txt --min-records 1 --extra ex > L_build2.log 2>&1; then die "L --extra = archive extraction accepted"; fi
python3 "$PL" generate lut_x ex oracle_x --events all --oracle > L_or.log || die "L oracle with extra LUT"
python3 "$PL" same-split lut lut_x L_same.json > L_same.log 2>&1 || die "L same-split ($(tail -2 L_same.log))"
cp -r lut_x lut_y; echo muon_0009 >> lut_y/holdout_events.txt
if python3 "$PL" same-split lut lut_y L_same2.json > L_same2.log 2>&1; then die "L same-split accepted a different holdout"; fi
for f in oracle/*.moments.csv; do cmp -s "$f" "oracle_x/$(basename "$f")" || die "L oracle differs with the extra LUT"; done
ok "L extra electrons: seeded copy differs from the frozen generator only in marked blocks (tampering refused) and reproduces a frozen run exactly from its own Heed primaries; plan, smoke gate, parallel run, resume, failure kept; runner extraction + check gate (wrong placement / changed output refused), repair (journal, index/seed mapping, recount), anode scan, comparison report, build --extra (training only, split and archive records unchanged, oracle unchanged)"

# M  kNN draw (position-conditioned record draw), diagnostics, training-only choice of k (inner split), runner steps
python3 "$HERE/tests/test_knn_synthetic.py" > M0.log 2>&1 || die "M kNN unit test ($(grep FAIL M0.log | head -3))"
if python3 "$PL" generate lut_x ex M_g1 --draw knn > M_e1.log 2>&1; then die "M --draw knn without --k accepted"; fi
if python3 "$PL" generate lut_x ex M_g2 --k 5 > M_e2.log 2>&1; then die "M --k with the cell draw accepted"; fi
python3 "$PL" generate lut_x ex M_g3 --draw knn --k 4 --replicas 2 > M_g3.log 2>&1 || die "M generate knn ($(tail -2 M_g3.log))"
python3 -c 'import json,sys; d=json.load(open(sys.argv[1]))["draw"]; assert d["draw"]=="knn" and d["k"]==4 and d["knn_queries"]>0, d' M_g3/generate.json \
  || die "M generate.json draw info"
if python3 "$PL" build ex M_bx --holdout-list holdout.txt --exclude-list holdout.txt --min-records 1 > M_e3.log 2>&1; then die "M excluded = held out accepted"; fi
echo muon_0099 > M_unknown.txt
if python3 "$PL" build ex M_bx2 --holdout-list holdout.txt --exclude-list M_unknown.txt --min-records 1 > M_e4.log 2>&1; then die "M unknown excluded event accepted"; fi
python3 "$PL" bench lut_x ex M_bench --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --events 5 --repeat 1 --k2a-repeat 1 \
  --draw knn --k 3 > M_bench.log 2>&1 || die "M bench knn ($(tail -3 M_bench.log))"
python3 -c 'import json,sys; d=json.load(open(sys.argv[1]))["draw"]; assert d["draw"]=="knn" and d["k"]==3 and d["knn_queries"]>0, d' M_bench/bench.json \
  || die "M bench.json draw info"
python3 "$PL" validate-fast lut_x ex M_vf_cell --no-k2a --replicas 2 --bootstrap 50 > M_vf.log 2>&1 || die "M validate-fast cell ($(tail -3 M_vf.log))"
RUNR identity pf "$W/ex" > M_id.log 2>&1 || die "M identity of ex ($(tail -3 M_id.log))"
RUNR oracle "$W/lut_x" "$W/ex" > M_or.log 2>&1 || die "M runner oracle lut_x ($(tail -3 M_or.log))"
RUNR diagnose "$W/lut_x" "$W/ex" "$W/M_vf_cell" > M_dg.log 2>&1 || die "M runner diagnose ($(tail -3 M_dg.log))"
grep -q "^DIAG=" M_dg.log && grep -q "## 1. Delay on the LUT records" M_dg.log || die "M diagnose output"
cp -r vfast_ion M_old; rm -f M_old/pairs.csv.gz        # an output from before pairs.csv.gz: pairs rebuilt from moments
python3 "$PL" diagnose lut ex M_old M_dg_old --bootstrap 50 > M_dg_old.log 2>&1 || die "M diagnose of an older output ($(tail -3 M_dg_old.log))"
grep -q "source moments (older output" M_dg_old.log || die "M older output: pairs not rebuilt from moments"
export MWPC_TUNE_FRACTION=0.5 MWPC_TUNE_SALT=d        # the stub has 3 training events: a split with both sides
RUNR tune-k "$W/lut_x" "$W/ex" 2 3 5 > M_tk.log 2>&1 || die "M runner tune-k ($(tail -5 M_tk.log))"
unset MWPC_TUNE_FRACTION MWPC_TUNE_SALT
TK="$(sed -n 's/^TUNEK=\([^ ]*\).*/\1/p' M_tk.log)"; [[ -d "$TK" ]] || die "M no TUNEK"
python3 - "$TK" "$W/lut_x" <<'PYG' || die "M tune-k content"
import json, sys
from pathlib import Path
tk, lut = Path(sys.argv[1]), Path(sys.argv[2])
inner = (tk / "inner_validation.txt").read_text().split()
outer = (lut / "holdout_events.txt").read_text().split()
train = (lut / "train_events.txt").read_text().split()
il = tk / "inner_lut"
assert set(inner) <= set(train) and not set(inner) & set(outer)
assert (il / "holdout_events.txt").read_text().split() == sorted(inner)
assert not set((il / "train_events.txt").read_text().split()) & (set(outer) | set(inner))
assert sorted((il / "excluded_events.txt").read_text().split()) == sorted(outer)
ji, jo = json.loads((il / "lut.json").read_text()), json.loads((lut / "lut.json").read_text())
assert ji["grid"] == jo["grid"] and ji["extra"]["extract"] == jo["extra"]["extract"] and ji["records_extra"] == jo["records_extra"]
s = json.loads((tk / "select_k.json").read_text(), parse_constant=lambda c: 1 / 0)
assert len(s["rows"]) == 3 and s["chosen"]["draw"] in ("cell", "knn") and s["rule"]
for k in ("cell", "3", "5"):
    v = json.loads((tk / f"vf_{k}" / "validate_fast.json").read_text())
    assert set(v["comparisons"]) == {"lut_real_heed"}, v["comparisons"].keys()
    assert v["draw"]["draw"] == ("cell" if k == "cell" else "knn") and (k == "cell" or v["draw"]["k"] == int(k))
PYG
RUNR validate-knn "$W/lut_x" "$W/ex" 3 0 2 > M_vk.log 2>&1 || die "M runner validate-knn ($(tail -5 M_vk.log))"
VK="$(sed -n 's/^VKNN=\([^ ]*\).*/\1/p' M_vk.log)"; [[ -d "$VK" ]] || die "M no VKNN"
for f in M_vf_cell/moments/*/*.moments.csv; do                  # the cell draw: same seed, same LUT -> same draws
  cmp -s "$f" "$VK/vf_cell/${f#M_vf_cell/}" || die "M cell draw not reproducible ($f)"
done
python3 - "$VK" "$HERE" <<'PYG' || die "M validate-knn content"
import json, sys, pandas as pd
vk = sys.argv[1]
t = json.load(open(f"{vk}/table.json"), parse_constant=lambda c: 1 / 0)
assert [r["draw"] for r in t["rows"]] == ["cell", "knn"] and t["rows"][1]["k"] == 3 and "chosen" not in t
sys.path.insert(0, sys.argv[2]); import primary_lut as pl
p = pl.read_pairs(f"{vk}/vf_3/pairs.csv.gz")
assert {"true", "lut_real_heed", "fast_empirical", "fast_point"} <= set(p.variant), set(p.variant)
assert p[p.variant == "true"].same_record.isna().all() and p[p.variant != "true"].same_record.notna().all()
assert (p.d_uv_mm >= 0).all() and (p.d_mm >= p.d_uv_mm - 1e-12).all()
d = json.load(open(f"{vk}/diag_3/diagnose.json"), parse_constant=lambda c: 1 / 0)
assert d["draw"]["draw"] == "knn" and d["same_cluster_pairs"]["source"] == "pairs.csv.gz"
assert {"A", "S1"} == set(d["event_asymmetry"]) and d["records_delay_decomposition"]["record_source"] == "stored"
PYG
RUNR landau "$W/ex" > M_ld.log 2>&1 || die "M runner landau ($(tail -3 M_ld.log))"
LD="$(sed -n 's/^LANDAU=\([^ ]*\).*/\1/p' M_ld.log)"; [[ -s "$LD/landau.json" && -s "$LD/crossings.csv" ]] || die "M landau output"
python3 - "$LD" "$HERE" <<'PYG' || die "M landau content"
import json, sys, numpy as np
sys.path.insert(0, sys.argv[2]); import primary_lut as pl
r = json.load(open(f"{sys.argv[1]}/landau.json"), parse_constant=lambda c: 1 / 0)
assert r["crossings"] > 0 and r["samples"]["all"]["landau_xi"] > 0
l = np.linspace(-4, 4, 801); f = pl.landau_phi(l)
assert abs(f.max() - 0.1805) < 1e-3 and abs(l[f.argmax()] + 0.2228) < 0.02          # standard Landau: peak at -0.2228
PYG
try_png() { python3 -c 'import matplotlib' 2>/dev/null || return 0; [[ -s "$LD/landau.png" && -s "$LD/landau.pdf" ]]; }
try_png || die "M landau figure"
python3 "$PL" mip-chain ex M_mip --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern > M_mip.log 2>&1 || die "M mip-chain ($(tail -3 M_mip.log))"
python3 - M_mip "$HERE" <<'PYG' || die "M mip-chain content"
import json, sys, numpy as np, pandas as pd
sys.path.insert(0, sys.argv[2]); import primary_lut as pl
r = json.load(open(f"{sys.argv[1]}/mip_chain.json"), parse_constant=lambda c: 1 / 0)
d = pd.read_csv(f"{sys.argv[1]}/mip_events.csv")
assert r["usable"] == len(d[d.k2a_usable == True]) > 0 and set(r["landau"]) >= {"electrons", "ion_charge_fC", "U_sum_peak_fC"}
u = d[d.k2a_usable == True]
assert (u.U_ion_fC_t7000 >= u.U_ion_fC_t100 - 1e-12).all() and np.allclose(u.U_ion_fC_t7000, u.U_ion_total_fC)
for tp in (25, 50, 100, 200):                      # shaper: a 2 fC box (10 ns) -> peak ~2 fC, exact vs the step response
    cur = np.zeros((1, 700)); cur[0, 3] = 0.2
    t, y = pl.shape_binned(cur, 10.0, tp)
    tf = np.arange(0.1, 3000, 0.1); yb = 0.2 * (pl.crrc_step(tf - 30, tp) - pl.crrc_step(tf - 40, tp))
    assert abs(y.max() - yb.max()) < 2e-3 * yb.max() and 1.9 < yb.max() <= 2.0, (tp, y.max(), yb.max())
PYG
if python3 -c 'import matplotlib' 2>/dev/null; then ls M_mip/mip_chain_distributions.png M_mip/mip_ion_fraction.png M_mip/mip_example_*.png > /dev/null || die "M mip-chain figures"; fi
ok "M kNN draw: exact neighbours (unit test), argument checks, generate/validate-fast/bench draw option, cell draw reproducible; build --exclude-list (refusals), inner split + inner LUT (outer held-out excluded, same options), tune-k selection on training data only, validate-knn side by side, diagnose (incl. older outputs without pairs.csv.gz); landau figure; mip-chain (K2A toy kernel, shaper exactness)"

# J
python3 "$HERE/tests/test_ionization_synthetic.py" > J.log 2>&1 || die "J ionisation model ($(grep FAIL J.log | head -3))"
ok "J ionisation model: lambda per beta*gamma, K pmf, dispersion, gas-boundary losses, templates, strict JSON ($(grep -c '^PASS' J.log) checks)"

# F
python3 "$HERE/tests/test_primary_lut_synthetic.py" "$W/py" > F.log 2>&1 || die "F python synthetic ($(grep FAIL F.log | head -3))"
ok "F python synthetic test ($(grep -c '^PASS' F.log) checks)"
echo "PASS primary-LUT stub chain (stub Garfield/ROOT, NOT physics); work dir $W"
