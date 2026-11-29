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
# G  bench: Geant4 segment endpoints in event.json, Poisson cluster model in the LUT, timing table, frame check (the
#    archived Heed primaries lie on the Geant4 segment in the frame the fast generator uses)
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
awk 'NR==1||NR==2' "$CIR/../p3_wiretruth_1000_selection.csv" > input.csv
mkdir -p arch/muon_0001 arch/muon_0002 arch/muon_0003
"$B/frozen_stub" --cathode-ion-reference input.csv arch/muon_0001/m 2100 0 weighted 256 arch/muon_0001/ion_births.root > arch/1.log 2>&1
"$B/frozen_stub" --cathode-ion-reference input.csv arch/muon_0002/m 2100 0 full 0 arch/muon_0002/ion_births.root > arch/2.log 2>&1
K2A_STUB_ZERO_PRIMARY=1 "$B/inline_stub" --cathode-ion-reference input.csv arch/muon_0003/m 2100 0 weighted 256 arch/muon_0003/ion_births.root \
  --max-heed-primaries 3 > arch/3.log 2>&1
for s in 1 2 3; do [[ -s arch/muon_000$s/ion_births.root ]] || die "B stub archive $s ($(tail -2 arch/$s.log))"; done
ok "B three stub archives (weighted K256, full, zero-ion primary)"

# C
printf "index,channel\n7,phi\n" > sealed.csv
printf "muon_0001 %s\nmuon_0007 %s\n" "$W/arch/muon_0001/ion_births.root" "$W/arch/muon_0001/ion_births.root" > list_sealed.txt
if "$B/primary_lut_extract" --batch list_sealed.txt ex_bad --sealed sealed.csv > C0.log 2>&1; then die "C sealed slot accepted"; fi
grep -q "REFUSED: muon_0007" C0.log && [[ ! -e ex_bad ]] || die "C sealed refusal message / no output dir"
ok "C sealed slot in the list refused before any output"
: > list.txt; for s in 1 2 3; do echo "muon_000$s $W/arch/muon_000$s/ion_births.root" >> list.txt; done
"$B/primary_lut_extract" --batch list.txt ex --sealed sealed.csv > C1.log 2>&1 || die "C extract ($(tail -3 C1.log))"
if "$B/primary_lut_extract" --batch list.txt ex --sealed sealed.csv > C2.log 2>&1; then die "C existing OUTDIR accepted"; fi
for s in 1 2 3; do
  "$B/p3_birth_moments" "arch/muon_000$s/ion_births.root" "ref_000$s.csv" > /dev/null
  cmp -s "ref_000$s.csv" "ex/muon_000$s.moments.csv" || die "C moments of muon_000$s differ from p3_birth_moments"
done
ok "C extracted moments byte-identical to p3_birth_moments (3 archives); existing OUTDIR refused"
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
echo muon_0003 > holdout.txt
python3 "$PL" build ex lut --holdout-list holdout.txt --min-records 1 > D1.log || die "D build ($(tail -2 D1.log))"
python3 "$PL" generate lut ex oracle --events all --oracle > D2.log || die "D oracle"
python3 - "$W" <<'EOF' || die "D oracle != p3_birth_moments"
import sys, numpy as np, pandas as pd
w = sys.argv[1]
for s in (1, 2, 3):
    t = pd.read_csv(f"{w}/ref_000{s}.csv"); g = pd.read_csv(f"{w}/oracle/muon_000{s}.moments.csv")
    assert list(t.columns) == list(g.columns) and len(t) == len(g), s
    d = np.max(np.abs(t.to_numpy(float) - g.to_numpy(float)) / np.maximum(1, np.abs(t.to_numpy(float))))
    assert d < 1e-9, (s, d)
EOF
python3 "$PL" generate lut ex gen --seed 3 > D3.log || die "D random generation ($(tail -2 D3.log))"
ok "D oracle generation == p3_birth_moments (3 events, <= 1e-9); random generation of the held-out event"

# E
$CXX -O3 -std=c++17 -o "$B/k2a_strip_eval" "$CIR/k2a-inline/k2a_strip_eval.cc" "$ENG/kernel_eval.cc"
python3 "$CIR/k2a-inline/tests/make_toy_kernel.py" toy > /dev/null
for s in 1 2 3; do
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

# G
python3 - "$W" <<'PYG' || die "G event.json lacks the Geant4 segment / cluster model missing"
import sys, json
w = sys.argv[1]
e = json.load(open(f"{w}/ex/muon_0001.event.json"))
assert all(isinstance(e[k], float) for k in ("u_in_mm", "v_in_mm", "w_in_mm", "u_out_mm", "v_out_mm", "w_out_mm")), e
c = json.load(open(f"{w}/lut/lut.json"))["cluster_model"]
assert c and c["lambda_per_mm"] > 0 and c["mean_electrons_per_cluster"] >= 1, c
PYG
python3 "$PL" bench lut ex bench --k2a-bin "$B/k2a_strip_eval" --kernel toy/kern --events 5 --repeat 3 --k2a-repeat 3 > G.log \
  || die "G bench ($(tail -3 G.log))"
python3 - "$W" <<'PYG' || die "G bench output / frame check"
import sys, json
b = json.load(open(f"{sys.argv[1]}/bench/bench.json"))
assert b["events_both_usable"] >= 1 and b["median_s"]["chain_fast_total"] > 0, b
assert b["heed_primary_to_segment_median_mm"] < 0.05, b["heed_primary_to_segment_median_mm"]
PYG
ok "G bench: Geant4 segment in event.json, cluster model in the LUT, timing table; Heed primaries on the segment in the LUT frame"

# F
python3 "$HERE/tests/test_primary_lut_synthetic.py" "$W/py" > F.log 2>&1 || die "F python synthetic ($(grep FAIL F.log | head -3))"
ok "F python synthetic test ($(grep -c '^PASS' F.log) checks)"
echo "PASS primary-LUT stub chain (stub Garfield/ROOT, NOT physics); work dir $W"
