#!/usr/bin/env bash
# Mixed 40 AGeV cocktail, native full geometry, preserve all crossing identities.
# Target is approximate NATIVE GAS CROSSINGS, not generated particles or collision events.
# All complete collisions retained; never trim to target crossing count.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd -P)"
REPO="$(cd "$HERE/../../../.." && pwd -P)"
R="$HOME/na6p/primary_lut_2100_runs"
V="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
MODE="${1:-plan}"
TAG="${2:-v1}"
TARGET="${3:-100000}"
[[ $# -le 3 && "$MODE" =~ ^(plan|run|export|summarize)$ && "$TAG" =~ ^v[0-9]+$ && "$TARGET" =~ ^[0-9]+$ ]] || {
 echo "Usage: bash $0 plan|run|export|summarize v1 100000" >&2; exit 2; }
[[ "$TARGET" == 100000 ]] || { echo "This campaign targets approximately 100000 native crossings" >&2; exit 2; }
D="$R/mixed_crossings_${TARGET}_$TAG"
PILOT="$R/mixed_full_geometry_10000_v1"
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
  "$V" - "$D" "$TARGET" "$PILOT" <<'PY'
import json,math,pathlib,sys,hashlib
d=pathlib.Path(sys.argv[1]);target=int(sys.argv[2]);pilot=pathlib.Path(sys.argv[3])
q=json.loads((pilot/"transport_summary.json").read_text())
assert q["events"]==13 and q["gas_crossings"]==8897 and q["generated_total"]==10819
assert hashlib.sha256((pilot/"crossings.csv").read_bytes()).hexdigest()==q["crossings_sha256"]
rate=q["gas_crossings"]/q["events"]
n=math.ceil(target/rate)
p=dict(target=target,target_kind="native_gas_crossings_approximate",
       pilot_events=q["events"],pilot_crossings=q["gas_crossings"],
       pilot_crossings_sha256=q["crossings_sha256"],
       events_to_generate=n,expected_crossings=rate*n,
       expected_generated_particles=q["generated_total"]*n/q["events"],
       seed=202612038,
       note="Complete native collision events; no thinning or truncation; actual count fluctuates; not rate calibrated")
d.mkdir()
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
  echo "Running $N complete mixed events for approximately $TARGET native crossings"
  TIMEFORMAT=%R
  { time (cd "$REPO";na6psim_parallel --workers 1 --keep-worker-output -n "$N" -r "$SEED" -g "$GEN" -u "$HOOK" \
      --doDigitization false --configKeyValues "beam.energyPerNucleon=40;keyval.output_dir=$OUT") > "$D/transport.log" 2>&1; } 2> "$D/transport_seconds.txt" || {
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
plan=json.loads((d/"plan.json").read_text())
result=dict(events=n,target_kind=plan["target_kind"],target_crossings=plan["target"],seed=plan["seed"],generated_primary_hadrons=h,generated_signal_muons=m,generated_total=h+m,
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
