#!/usr/bin/env bash
# Extra single-electron Garfield++ runs for the 2100 V primary LUT (see README "Extra electrons").
# The seeded generator is the frozen 2100 V generator with ONE change (check_seeded_generator_diff.py): the primary
# electrons come from a seed list instead of TrackHeed. Writes only below $MWPC_PRIMARY_LUT_OUT; reads the LUT.
#
#   bash run_extra_electrons.sh plan LUT [TARGET [CHUNK]]   placement plan (default 1000 per folded cell, 1000 per chunk)
#   bash run_extra_electrons.sh smoke PLAN                  5 electrons: wall time, max memory, disk per electron, records
#   bash run_extra_electrons.sh run PLAN JOBS               every chunk not yet DONE, JOBS in parallel, nice 10; resumable
#   bash run_extra_electrons.sh status PLAN                 done / failed / running chunks, estimated time left
#   bash run_extra_electrons.sh repair PLAN [--dry-run]     chunks with a failed start (inside the anode) re-planned
#                                                           without those electrons; then 'run PLAN JOBS' again
#   bash run_extra_electrons.sh recount PLAN                cells.csv / coverage and the repair index+seed mapping
#                                                           from the current placement files (no outputs changed)
#   bash run_extra_electrons.sh extract PLAN                all chunks DONE -> primary_lut_extract (new dir in PLAN) ->
#                                                           check gate (extra_check.json): one record per planned
#                                                           electron at its planned start, outputs intact
#   bash run_extra_electrons.sh compare PLAN EXTRA_EXTRACT ARCHIVE_EXTRACT   extras vs the plan LUT's archive training
#                                                           records, per folded cell + folding test (review report)
# Environment: MWPC_PRIMARY_LUT_BUILD (build dir, default ./build), MWPC_PRIMARY_LUT_OUT (output root),
#   MWPC_PRIMARY_LUT_ALLOW_DIRTY=1 (stub test only)
set -Eeuo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../../../.." && pwd)"
if [[ -f "$HOME/na6p/env.sh" ]]; then set +u; source "$HOME/na6p/env.sh"; set -u; fi
if [[ -f "$HOME/na6p/install/garfieldpp/share/Garfield/setupGarfield.sh" ]]; then
  set +u; source "$HOME/na6p/install/garfieldpp/share/Garfield/setupGarfield.sh"; set -u
fi
umask 077
BUILD="${MWPC_PRIMARY_LUT_BUILD:-$HERE/build}"
OUT="${MWPC_PRIMARY_LUT_OUT:-$REPO/test_runs/mwpc_stage_c/primary_lut_2100}"
BIN="$BUILD/mwpc_p3_noFW_penning057_seeded_primaries_v1"
SRC="$(cd "$HERE/../../../mwpc-avalanche" && pwd)/phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx"
fail(){ echo "EXTRA ELECTRONS FAILED: $*" >&2; exit 2; }
stamp(){ date -u +%Y%m%dT%H%M%SZ; }
jget(){ python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))[sys.argv[2]])' "$1" "$2"; }

# the binary must be built from the committed, diff-checked seeded source of this checkout
binary_ok(){
  [[ -x "$BIN" ]] || fail "no $BIN: run 'bash run_primary_lut.sh prepare' first"
  python3 "$HERE/check_seeded_generator_diff.py" > /dev/null || fail "seeded generator diff check failed (python3 check_seeded_generator_diff.py)"
  local want have
  want="$(sha256sum "$SRC" | cut -d' ' -f1)"
  have="$(sed -n 's/^source_sha256 phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx //p' "$BUILD/primary_lut_build_info.txt" 2>/dev/null || true)"
  [[ "$want" == "$have" ]] || fail "binary was built from another seeded source (rebuild: bash run_primary_lut.sh prepare)"
  if [[ "${MWPC_PRIMARY_LUT_ALLOW_DIRTY:-0}" != 1 ]]; then
    git -C "$HERE" diff --quiet HEAD -- "$HERE" "$SRC" || fail "uncommitted changes to tracked files"
  fi
}
seeded(){ # input seeds prefix root -> runs the generator (nice 10), stdout+stderr to the caller
  nice -n 10 "$BIN" --seeded-cathode-ion-reference "$1" "$3" 2100 0 weighted 256 "$4" "$2"
}
checked_out(){ # DIR SEEDS: the generator output is complete for this seed list
  local t="$1" e; e=$(( $(wc -l < "$2") - 1 ))
  grep -q '^SEEDED_PRIMARIES=' "$t/physics.log" && grep -q '^PASS CATHODE_ION_ARCHIVE_ROOT=' "$t/physics.log" \
    && [[ -s "$t/ion_births.root" && -s "$t/m_seed.csv" ]] && [[ $(( $(wc -l < "$t/m_seed.csv") - 1 )) == "$e" ]]
}

case "${1:-}" in
  plan)
    LUT="${2:?usage: plan LUT [TARGET [CHUNK]]}"; T="${3:-1000}"; C="${4:-1000}"
    D="$OUT/extra_plan_$(stamp)"; mkdir -p "$OUT"
    python3 "$HERE/extra_electrons.py" plan "$LUT" "$D" --target "$T" --chunk "$C" ;;
  smoke)
    PLAN="${2:?usage: smoke PLAN}"; [[ -s "$PLAN/plan.json" ]] || fail "no $PLAN/plan.json"; binary_ok
    D="$PLAN/smoke_$(stamp)"; mkdir -p "$D/out"
    head -n 6 "$PLAN/chunks/c0000/seeds.csv" > "$D/seeds.csv"
    t0=$(date +%s.%N)
    set +e
    python3 - "$D/rss_kb" -- "$BIN" --seeded-cathode-ion-reference "$PLAN/chunks/c0000/input.csv" "$D/out/m" 2100 0 weighted 256 \
      "$D/out/ion_births.root" "$D/seeds.csv" > "$D/out/physics.log" 2>&1 <<'PY'
import resource, subprocess, sys
i = sys.argv.index("--"); r = subprocess.run(sys.argv[i + 1:])
open(sys.argv[1], "w").write(str(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) + "\n"); sys.exit(r.returncode)
PY
    rc=$?; set -e
    t1=$(date +%s.%N)
    [[ $rc == 0 ]] && checked_out "$D/out" "$D/seeds.csv" || fail "smoke run (exit $rc): see $D/out/physics.log"
    gzip -n "$D/out/m_ion_birth_sample.csv"
    printf 'extra_smoke_000000 %s\n' "$D/out/ion_births.root" > "$D/list.txt"; printf 'index\n-1\n' > "$D/sealed_none.csv"
    "$BUILD/primary_lut_extract" --batch "$D/list.txt" "$D/extract" --sealed "$D/sealed_none.csv" > "$D/extract.log" 2>&1 \
      || fail "smoke extraction: see $D/extract.log"
    python3 - "$D" "$t0" "$t1" <<'PY' || fail "smoke records"
import json, os, sys, pandas as pd
d, t0, t1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
p = pd.read_csv(f"{d}/extract/extra_smoke_000000.primaries.csv").drop_duplicates("primary").sort_values("primary")
s = pd.read_csv(f"{d}/seeds.csv")
assert len(p) == len(s) == 5 and (p.k0 == 0).all(), (len(p), sorted(p.k0.unique()))
assert (abs(p.u0_mm.to_numpy() - 10 * s.u_rel_cm.to_numpy()) < 1e-9).all() and (abs(p.v0_mm.to_numpy() - 10 * s.v_abs_cm.to_numpy()) < 1e-9).all()
size = sum(os.path.getsize(os.path.join(d, "out", f)) for f in os.listdir(f"{d}/out"))
rss = int(open(f"{d}/rss_kb").read()) * 1024
r = {"pass": True, "electrons": 5, "wall_s": t1 - t0, "wall_s_per_electron": (t1 - t0) / 5, "max_rss_bytes": rss,
     "disk_bytes_per_electron": size / 5, "records_k0": 0, "dir": d}
json.dump(r, open(f"{os.path.dirname(d)}/smoke.json", "w"), indent=1)
print(f"PASS smoke: {r['wall_s_per_electron']:.2f} s per electron (incl. start-up), max memory {rss / 2**20:.0f} MiB, "
      f"disk {size / 5 / 1e3:.0f} kB per electron; 5 records on wire 0 at the planned start points")
PY
    echo "SMOKE=$PLAN/smoke.json" ;;
  run)
    PLAN="${2:?usage: run PLAN JOBS}"; J="${3:?usage: run PLAN JOBS}"
    [[ "$J" =~ ^[0-9]+$ && "$J" -ge 1 ]] || fail "JOBS must be a positive integer"
    [[ -s "$PLAN/plan.json" ]] || fail "no $PLAN/plan.json"; binary_ok
    [[ -s "$PLAN/smoke.json" && "$(jget "$PLAN/smoke.json" pass)" == True ]] || fail "run 'smoke PLAN' first"
    [[ ! -e "$PLAN/repair.pending.json" ]] || fail "an interrupted repair left $PLAN/repair.pending.json: resolve it first"
    python3 - "$PLAN" <<'PY' || fail "seed files do not match plan.json (see above)"
import hashlib, json, os, sys
plan = sys.argv[1]; p = json.load(open(f"{plan}/plan.json")); bad = []
h = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
for c in p["chunks"]:
    d = f"{plan}/{c['dir']}"
    if not os.path.exists(f"{d}/DONE") and (h(f"{d}/seeds.csv") != c["seeds_sha256"] or h(f"{d}/input.csv") != c["input_sha256"]):
        bad.append(c["dir"])
if bad:
    print("seed / input files changed since planning:", bad[:10]); sys.exit(1)
PY
    exec 9> "$PLAN/run.lock"; flock -n 9 || fail "another run of this plan is active"
    mapfile -t TODO < <(for d in "$PLAN"/chunks/c*; do [[ -e "$d/DONE" ]] || echo "chunks/$(basename "$d")"; done)
    N="$(ls -d "$PLAN"/chunks/c* | wc -l)"
    [[ ${#TODO[@]} -gt 0 ]] || { echo "PASS all $N chunks already DONE"; exit 0; }
    python3 - "$PLAN" "$J" "${#TODO[@]}" <<'PY' || fail "resources (see above)"
import json, os, shutil, sys
plan, J, todo = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
s = json.load(open(f"{plan}/smoke.json")); p = json.load(open(f"{plan}/plan.json"))
avail = int([l.split()[1] for l in open("/proc/meminfo") if l.startswith("MemAvailable:")][0]) * 1024
need_mem = J * s["max_rss_bytes"] * 1.3
remaining_e = todo * p["chunk_size"]
need_disk = 1.5 * s["disk_bytes_per_electron"] * remaining_e
free = shutil.disk_usage(plan).free
cores = os.cpu_count()
hours = s["wall_s_per_electron"] * remaining_e / J / 3600
print(f"resources: {J} jobs x {s['max_rss_bytes'] / 2**20:.0f} MiB (x1.3) = {need_mem / 2**30:.1f} GiB of {avail / 2**30:.1f} GiB available; "
      f"disk {need_disk / 2**30:.1f} GiB needed (x1.5) of {free / 2**30:.1f} GiB free; {cores} logical CPUs; "
      f"{todo} chunks / {remaining_e} electrons -> about {hours:.1f} h at the smoke rate")
ok = need_mem <= avail and need_disk <= free and J <= cores
if not ok:
    print("REFUSED: not enough memory, disk or CPUs for this JOBS"); sys.exit(1)
PY
    L="$PLAN/run_$(stamp).log"
    { echo "commit $(git -C "$HERE" rev-parse HEAD)"; echo "binary_sha256 $(sha256sum "$BIN" | cut -d' ' -f1)";
      echo "source_sha256 $(sha256sum "$SRC" | cut -d' ' -f1)"; echo "jobs $J"; echo "chunks_todo ${#TODO[@]} of $N";
      echo "start_utc $(stamp)"; } > "$L"
    echo "running ${#TODO[@]} of $N chunks with $J jobs (log $L); safe to interrupt: rerun 'run' to resume"
    set +e
    printf '%s\n' "${TODO[@]}" | xargs -P "$J" -n 1 bash "$0" _chunk "$PLAN" 2>&1 | tee -a "$L"
    set -e
    done_n="$(ls "$PLAN"/chunks/c*/DONE 2>/dev/null | wc -l)"
    echo "end_utc $(stamp) done $done_n of $N" >> "$L"
    if [[ "$done_n" == "$N" ]]; then echo "PASS all $N chunks DONE"; echo "EXTRA_PLAN=$PLAN"
    else fail "$done_n of $N chunks DONE; failed chunks: $(ls -d "$PLAN"/chunks/c*/failed_* 2>/dev/null | wc -l) attempts (rerun 'run' to retry)"; fi ;;
  _chunk)   # internal: one chunk, called by run via xargs
    PLAN="$2"; d="$PLAN/$3"
    [[ -e "$d/DONE" ]] && exit 0
    rm -rf "$d/run.tmp"; [[ -e "$d/out" ]] && rm -rf "$d/out"    # incomplete earlier attempt of OUR output
    t="$d/run.tmp"; mkdir -p "$t"; s=$(date +%s)
    set +e; seeded "$d/input.csv" "$d/seeds.csv" "$t/m" "$t/ion_births.root" > "$t/physics.log" 2>&1; rc=$?; set -e
    if [[ $rc == 0 ]] && checked_out "$t" "$d/seeds.csv"; then
      gzip -n "$t/m_ion_birth_sample.csv"; echo $(( $(date +%s) - s )) > "$t/wall_s"
      (cd "$t" && sha256sum -- * > SHA256SUMS)
      mv "$t" "$d/out"; stamp > "$d/DONE"
      echo "$(stamp) chunk $3 DONE in $(cat "$d/out/wall_s") s"
    else
      f="$d/failed_$(stamp)_$$"; mv "$t" "$f"; echo "$(stamp) chunk $3 FAILED (exit $rc): $f/physics.log"; exit 1
    fi ;;
  status)
    PLAN="${2:?usage: status PLAN}"
    python3 - "$PLAN" <<'PY'
import glob, json, os, sys
plan = sys.argv[1]; p = json.load(open(f"{plan}/plan.json"))
ch = sorted(glob.glob(f"{plan}/chunks/c*")); done = [c for c in ch if os.path.exists(f"{c}/DONE")]
running = [c for c in ch if os.path.isdir(f"{c}/run.tmp") and c not in done]
failed = [c for c in ch if glob.glob(f"{c}/failed_*") and c not in done]
walls = [int(open(f"{c}/out/wall_s").read()) for c in done]
logs = sorted(glob.glob(f"{plan}/run_*.log")); jobs = 1
if logs:
    for l in open(logs[-1]):
        if l.startswith("jobs "): jobs = int(l.split()[1])
left = len(ch) - len(done)
eta = (sum(walls) / len(walls)) * left / jobs / 3600 if walls else None
size = {os.path.join(plan, c["dir"]): c["electrons"] for c in p["chunks"]}
print(f"chunks {len(ch)}: DONE {len(done)}, running {len(running)}, with failed attempts and not done {len(failed)}; "
      f"electrons done {sum(size[c] for c in done)} of {p['electrons']}")
if walls:
    print(f"chunk wall time: mean {sum(walls) / len(walls) / 60:.1f} min ({sum(walls) / len(walls) / p['chunk_size']:.2f} s per electron); "
          f"about {eta:.1f} h left with {jobs} jobs")
PY
    ;;
  recount)
    PLAN="$(cd "${2:?usage: recount PLAN}" && pwd)"
    exec 9> "$PLAN/run.lock"; flock -n 9 || fail "a run of this plan is active"
    python3 "$HERE/extra_electrons.py" recount "$PLAN" ;;
  repair)
    PLAN="$(cd "${2:?usage: repair PLAN [--dry-run]}" && pwd)"; shift 2
    exec 9> "$PLAN/run.lock"; flock -n 9 || fail "a run of this plan is active"
    python3 "$HERE/extra_electrons.py" repair "$PLAN" "$@" ;;
  extract)
    PLAN="$(cd "${2:?usage: extract PLAN}" && pwd)"; [[ -s "$PLAN/plan.json" ]] || fail "no $PLAN/plan.json"
    [[ -x "$BUILD/primary_lut_extract" ]] || fail "no $BUILD/primary_lut_extract: run 'bash run_primary_lut.sh prepare' first"
    SELECTION="${MWPC_SIGNAL40_OUTPUT:-$HOME/NA6PRoot-signal40-2100/test_runs/mwpc_stage_c/phase_space_2100_signal40_v1}"
    SEALED="$SELECTION/sealed_validation20.csv"; [[ -s "$SEALED" ]] || fail "missing sealed list $SEALED"
    N="$(ls -d "$PLAN"/chunks/c* | wc -l)"; ND="$(ls "$PLAN"/chunks/c*/DONE 2>/dev/null | wc -l)"
    [[ "$N" == "$ND" ]] || fail "$ND of $N chunks DONE: finish the run first"
    [[ ! -e "$PLAN/repair.pending.json" ]] || fail "an interrupted repair left $PLAN/repair.pending.json: resolve it first"
    D="$PLAN/extract_$(stamp)"; [[ ! -e "$D" ]] || fail "$D exists"; mkdir -p "$D"
    python3 - "$PLAN" > "$D/list.txt" <<'PY' || fail "list"
import json, sys
p = json.load(open(f"{sys.argv[1]}/plan.json"))
for c in p["chunks"]:
    print(c["extract_id"], f"{sys.argv[1]}/{c['dir']}/out/ion_births.root")
PY
    { echo "commit $(git -C "$HERE" rev-parse HEAD)"; echo "date_utc $(stamp)"; sha256sum "$PLAN/plan.json" "$SEALED"; } > "$D/provenance.txt"
    set +e; nice -n 10 "$BUILD/primary_lut_extract" --batch "$D/list.txt" "$D/events" --sealed "$SEALED" > "$D/extract.log" 2>&1
    rc=$?; set -e; tail -2 "$D/extract.log"
    [[ $rc == 0 ]] || fail "extractor exit $rc (see $D/extract.log; a failed primary: run 'repair PLAN'); EXTRA_EXTRACT not set"
    python3 "$HERE/extra_electrons.py" check "$PLAN" "$D/events" "$D/extra_check.json" \
      || fail "check (details in $D/extra_check.json); EXTRA_EXTRACT not set"
    echo "EXTRA_EXTRACT=$D/events" ;;
  compare)
    PLAN="$(cd "${2:?usage: compare PLAN EXTRA_EXTRACT ARCHIVE_EXTRACT}" && pwd)"; XE="$(cd "${3:?}" && pwd)"; AE="$(cd "${4:?}" && pwd)"
    python3 - "$(dirname "$XE")/extra_check.json" "$XE" <<'PY' || fail "check gate of $XE not passed (run 'extract PLAN')"
import json, os, sys
j = json.load(open(sys.argv[1])); assert j["pass"] is True and os.path.realpath(j["extract"]) == os.path.realpath(sys.argv[2])
PY
    D="$(dirname "$XE")/compare_$(stamp)"
    nice -n 10 python3 "$HERE/extra_electrons.py" compare "$PLAN" "$XE" "$AE" "$D" ;;
  *) sed -n 2,22p "$0"; exit 2 ;;
esac
