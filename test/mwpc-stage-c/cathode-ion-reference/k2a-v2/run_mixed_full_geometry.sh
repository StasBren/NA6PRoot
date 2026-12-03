#!/usr/bin/env bash
# Mixed 40 AGeV cocktail, native full geometry, preserve all crossing identities.
# Target is approximate generated primary hadrons + signal daughter muons.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd -P)"
REPO="$(cd "$HERE/../../../.." && pwd -P)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
MODE="${1:-plan}"
TAG="${2:-v1}"
TARGET="${3:-10000}"
[[ $# -le 3 && "$MODE" =~ ^(plan|run|export|summarize)$ && "$TAG" =~ ^v[0-9]+$ && "$TARGET" =~ ^[0-9]+$ ]] || {
 echo "Usage: bash $0 plan|run|export|summarize v1 10000" >&2; exit 2; }
[[ "$TARGET" == 10000 || "$TARGET" == 100000 ]] || { echo "Use target 10000 or 100000" >&2; exit 2; }
D="$R/mixed_full_geometry_${TARGET}_$TAG"
SMOKE="$R/k2a_v2b_real_hadron_bg_v1"
GEN="$REPO/test/genDimuonBgEvent.C+(1,\"Jpsi\",0.,5.,0.,6.,true)"
HOOK="$REPO/test/mwpc-dimuon-validation/mwpcDimuonHooks.C+"
export NA6P_STAGEC_REQUIRE_ROOT_HADD=1
source "$REPO/test/mwpc-stage-c/activate_pi_stagec_env.sh"
find_bank() {
  local d="$1"
  for bank in "$d" "$d/raw_workers/worker000"; do
    if [[ -s "$bank/MCKine.root" && -s "$bank/HitsMuonSpec.root" && -s "$bank/geometry.root" ]]; then
       printf '%s\n' "$bank";return
    fi
  done
  echo "STOP missing matched native ROOT bank: $d" >&2;return 2
}
census() {
  root -l -b -q "$HERE/mixed_particle_census.C+(\"$1/MCKine.root\",\"$2\")"
  [[ -s "$2" ]]
}
if [[ "$MODE" == plan ]];then
  [[ ! -e "$D" ]] || { echo "STOP output exists $D" >&2;exit 2; }
  BANK="$(find_bank "$SMOKE")"
  mkdir "$D"
  census "$BANK" "$D/smoke_census.csv" > "$D/census.log" 2>&1 || { tail -n 50 "$D/census.log";exit 2; }
  "$V" - "$D" "$TARGET" <<'PY'
import csv,json,math,pathlib,sys
d=pathlib.Path(sys.argv[1]);target=int(sys.argv[2])
x=list(csv.DictReader((d/"smoke_census.csv").open()))
assert len(x)==10 and [int(r["event"]) for r in x]==list(range(10))
h=sum(int(r["primary_hadrons"]) for r in x);m=sum(int(r["signal_muons"]) for r in x)
assert h>0 and m>0
n=math.ceil(target/((h+m)/10))
assert 1<=n<=10000
p=dict(target=target,smoke_events=10,smoke_primary_hadrons=h,smoke_signal_muons=m,
       events_to_generate=n,expected_primary_hadrons=h*n/10,expected_signal_muons=m*n/10,
       seed=202612037 if target==10000 else 202612038,
       note="approximate target; Poisson generator multiplicities; not rate calibrated")
(d/"plan.json").write_text(json.dumps(p,indent=2)+"\n")
print(json.dumps(p,indent=2))
PY
  exit 0
fi
[[ -s "$D/plan.json" ]] || { echo "STOP run plan first" >&2;exit 2; }
read -r N SEED < <("$V" - "$D/plan.json" "$TARGET" <<'PY'
import json,sys
p=json.load(open(sys.argv[1]));assert p["target"]==int(sys.argv[2])
print(p["events_to_generate"],p["seed"])
PY
)
OUT="$D/transport"
if [[ "$MODE" == run ]];then
  [[ ! -e "$OUT" ]] || { echo "STOP output exists $OUT" >&2;exit 2; }
  mkdir "$OUT"
  sha256sum "$REPO/test/genDimuonBgEvent.C" "$REPO/test/mwpc-dimuon-validation/mwpcDimuonHooks.C" \
    "$(command -v na6psim)" "$(command -v na6psim_parallel)" "$NA6P_STAGEC_INSTALL_PREFIX/lib/libsimLib.so" > "$D/source_sha256.txt"
  export NA6P_MWPC_STORE_GAS_STEPS=1
  export NA6P_MWPC_STORE_REFERENCE_PLANES=1
  echo "Running $N complete mixed events in native geometry (not $TARGET events)"
  TIMEFORMAT=%R
  { time { (cd "$REPO";na6psim_parallel --workers 1 --keep-worker-output -n "$N" -r "$SEED" -g "$GEN" -u "$HOOK" \
      --doDigitization false --configKeyValues "beam.energyPerNucleon=40;keyval.output_dir=$OUT") > "$D/transport.log" 2>&1; }; } 2> "$D/transport_seconds.txt" || {
      tail -n 80 "$D/transport.log";exit 2; }
  echo "Native transport wall seconds: $(cat "$D/transport_seconds.txt")"
  find_bank "$OUT" > "$D/native_bank.txt"
  echo "PASS transport process and matched ROOT files; run export next"
  exit 0
fi
[[ ! -e "$D/transport_summary.json" ]] || { echo "STOP summary already exists" >&2; exit 2; }
if [[ "$MODE" == export ]]; then
[[ -s "$D/native_bank.txt" && ! -e "$D/crossings.csv" && ! -e "$D/generated_census.csv" ]] || {
  echo "STOP missing completed transport or previous export exists" >&2;exit 2; }
BANK="$(cat "$D/native_bank.txt")"
census "$BANK" "$D/generated_census.csv" > "$D/export_census.log" 2>&1 || { tail -n 50 "$D/export_census.log";exit 2; }
MACRO="$REPO/test/mwpc-stage-c/export_c_geant_muon_crossings.C"
# Despite its historical name, exporter iterates ALL MuonSpec hits with matching PDG truth.
root -l -b -q "$MACRO+(\"$BANK/HitsMuonSpec.root\",\"$BANK/geometry.root\",\"$D/crossings.csv\",\"$BANK/MCKine.root\")" > "$D/export.log" 2>&1 || { tail -n 50 "$D/export.log";exit 2; }
fi
[[ -s "$D/native_bank.txt" && -s "$D/crossings.csv" && -s "$D/generated_census.csv" && -s "$D/export.log" && -s "$D/export_census.log" ]] || { echo "STOP missing completed export inputs" >&2; exit 2; }
grep -q 'GEANT MWPC crossing export COMPLETE' "$D/export.log"
grep -q 'CENSUS events=' "$D/export_census.log"
"$V" - "$D" "$N" <<'PY'
import csv,json,pathlib,sys,collections,hashlib,re,math
d=pathlib.Path(sys.argv[1]);n=int(sys.argv[2])
g=list(csv.DictReader((d/"generated_census.csv").open()))
assert len(g)==n and [int(r["event"]) for r in g]==list(range(n))
h=sum(int(r["primary_hadrons"]) for r in g);m=sum(int(r["signal_muons"]) for r in g)
seen=set();tracks=set();stations=collections.defaultdict(lambda:dict(hits=0,detectors=set(),tracks=set(),pdg=collections.Counter()))
with (d/"crossings.csv").open() as f:
 for x in csv.DictReader(f):
  ev,hit,track,st,det,pdg=(int(x[k]) for k in ("event","hit_index","track_id","station","det_id","pdg"))
  assert 0<=ev<n and 0<=st<=5 and (ev,hit) not in seen and track>=0 and pdg!=0
  seen.add((ev,hit));tracks.add((ev,track))
  s=stations[st];s["hits"]+=1;s["detectors"].add(det);s["tracks"].add((ev,track));s["pdg"][pdg]+=1
assert seen
result=dict(events=n,generated_primary_hadrons=h,generated_signal_muons=m,generated_total=h+m,
            gas_crossings=len(seen),unique_gas_tracks=len(tracks),stations={})
for st in range(6):
 s=stations[st];result["stations"][st]=dict(crossings=s["hits"],chambers_hit=sorted(s["detectors"]),
                                          unique_gas_tracks=len(s["tracks"]),pdg_crossings=dict(s["pdg"]))
clock=d/"transport_seconds.txt"
raw=clock.read_text().strip() if clock.is_file() else ""
timing_source=None
if re.fullmatch(r"\d+(?:\.\d+)?",raw):
    timing_source="transport_seconds.txt"
elif not raw:
    # Recover the historical Bash redirection bug only from a terminal
    # numeric timing line immediately following successful worker retention.
    lines=[x.strip() for x in (d/"transport.log").read_text().splitlines() if x.strip()]
    if len(lines)>=2 and lines[-2].startswith("kept worker output:") and re.fullmatch(r"\d+(?:\.\d+)?",lines[-1]):
        raw=lines[-1]
        timing_source="transport.log terminal timing line (recovered)"
else:
    raise ValueError("Malformed transport_seconds.txt; inspect original logs")
result["transport_timing_source"]=timing_source
if timing_source:
    elapsed=float(raw)
    assert math.isfinite(elapsed) and elapsed>=0
    result["transport_wall_seconds"]=elapsed
    result["transport_amortized_ms_per_generated_particle"]=1000*elapsed/(h+m)
    result["transport_amortized_ms_per_collision_event"]=1000*elapsed/n
else:
    result["transport_wall_seconds"]=None
    result["transport_amortized_ms_per_generated_particle"]=None
    result["transport_amortized_ms_per_collision_event"]=None
result["transport_timing_note"]="Whole run wall time, including startup and ROOT output; not individual particle transport latency."
result["crossings_sha256"]=hashlib.sha256((d/"crossings.csv").read_bytes()).hexdigest()
(d/"transport_summary.json").write_text(json.dumps(result,indent=2)+"\n")
print("Generated primary hadrons",h,"signal muons",m,"total",h+m)
print("Transport wall seconds",result["transport_wall_seconds"],"amortized ms per generated particle",result["transport_amortized_ms_per_generated_particle"])
print("Native gas crossings",len(seen),"distinct gas-reaching tracks",len(tracks))
for st,s in result["stations"].items():
 print("MS"+str(st), "crossings",s["crossings"],"chambers",len(s["chambers_hit"]),"PDG",s["pdg_crossings"])
PY
echo "PASS full native all-species crossing export; zero-hit events preserved in ROOT"
