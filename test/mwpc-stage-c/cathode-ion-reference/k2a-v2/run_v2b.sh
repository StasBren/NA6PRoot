#!/usr/bin/env bash
# K2A-v2b seven-wire Green/kernel RESEARCH, isolated from original S0/K2A.
#   bash run_v2b.sh plan v1   (no physics)
#   bash run_v2b.sh check v1  (runtime libs / exact frozen dependencies; NO output)
#   bash run_v2b.sh build v1  (frozen P3 Green transport + S0 comparison)
#   bash run_v2b.sh resume v2 (ONLY after Green paths completed and before Green table creation)
#   bash run_v2b.sh report v2 (ONLY compare existing S0/G/K2A waveform files)
# Every output is versioned, never overwritten. Kernel build is NOT approval.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
CIR="$(cd "$HERE/.." && pwd)"
SA="$CIR/spatial-ablation"
R="$HOME/na6p/primary_lut_2100_runs"
PY="$HOME/na6p/venvs/mwpc-viz-isolated/bin/python"
MICRO="$R/mip_chain_20261201T175528Z/mip_events.csv"
EXTRACT="$R/extract_20261129T205739Z/events"
F="$R/fast10k_jpsi_full_v1"
OLD="$HOME/na6p/wt-validation/test_runs/mwpc_stage_c/s_ladder_2100/run_20261124_124740/kernel_r14t72edge5"
S0="$(dirname "$OLD")"
mode="plan"
tag="v1"
if [[ "$#" -ge 1 ]];then mode="$1";fi
if [[ "$#" -ge 2 ]];then tag="$2";fi
[[ "$mode" == plan || "$mode" == check || "$mode" == build || "$mode" == resume || "$mode" == report ]] || { echo "Usage: bash $0 plan|check|build|resume|report v1" >&2; exit 2; }
[[ "$tag" =~ ^v[0-9]+$ ]] || { echo "Bad version tag $tag" >&2;exit 2; }
PL="$R/k2a_v2b_grid_plan_$tag"
OUT="$R/k2a_v2b_green_kernel_$tag"
for p in "$PY" "$MICRO" "$F/events.csv" "$OLD/kernel.json" "$SA/s_green_table.py" "$SA/s_kernel.py"; do
 [[ -f "$p" ]] || { echo "STOP missing $p" >&2;exit 2; }
done
[[ -d "$EXTRACT" && -d "$F/moments" ]] || { echo "STOP missing previous moments" >&2;exit 2; }

# REPORT-ONLY recovery: both the physical seven-wire Green table and the
# K2A waveforms already exist after a formatter/comparator failure. We must
# NOT re-run RKF, Green weighting or harmonic-kernel construction.
if [[ "$mode" == report ]];then
 [[ -d "$OUT/S0_comparison" && -f "$OUT/kernel_regression/kernel_overlap.json" &&
    -f "$OUT/green/axes.json" && -f "$OUT/kernel/kernel.json" ]] || {
   echo "STOP cannot compare: complete existing Green/kernel/regression data are missing" >&2
   exit 2
 }
 [[ ! -e "$OUT/S0_green_closure_report" && ! -e "$OUT/S0_k2a_waveform_report" ]] || {
   echo "STOP report output already exists; refusing overwrite" >&2;exit 2
 }
 "$PY" - "$OUT" <<'PY'
import json,pathlib,sys
out=pathlib.Path(sys.argv[1])
overlap=json.loads((out/"kernel_regression/kernel_overlap.json").read_text())
if overlap["status"]!="PASS_NUMERICAL_OVERLAP":
    raise SystemExit("STOP old/new K2A kernel overlap was not passed")
cases=sorted((out/"S0_comparison").glob("muon_*"))
if len(cases)!=5:
    raise SystemExit("STOP need exactly 5 previously prepared S0 cases")
for case in cases:
    if len(list(case.glob("G_v2b_*/replay/waveforms.csv")))!=1 or len(
        list(case.glob("K2Akern_v2b_*/replay/waveforms.csv")))!=1:
        raise SystemExit("STOP missing or duplicate Green/K2A waveform for "+case.name)
print("PASS prior kernel regression and 5 complete read-only S0 waveform pairs")
PY
 # Check BOTH comparison variants fully before creating either report
 # folder. This prevents a later K2A mismatch from stranding a G report.
 "$PY" "$HERE/v2b_waveform_compare.py" --s0-run "$S0" \
   --prediction "$OUT/S0_comparison" --variant G --out "$OUT/S0_green_closure_report" --check-only
 "$PY" "$HERE/v2b_waveform_compare.py" --s0-run "$S0" \
   --prediction "$OUT/S0_comparison" --variant K2Akern --out "$OUT/S0_k2a_waveform_report" --check-only
 "$PY" "$HERE/v2b_waveform_compare.py" --s0-run "$S0" \
   --prediction "$OUT/S0_comparison" --variant G --out "$OUT/S0_green_closure_report"
 "$PY" "$HERE/v2b_waveform_compare.py" --s0-run "$S0" \
   --prediction "$OUT/S0_comparison" --variant K2Akern --out "$OUT/S0_k2a_waveform_report"
 cat "$OUT/S0_green_closure_report/waveform_comparison.md"
 cat "$OUT/S0_k2a_waveform_report/waveform_comparison.md"
 echo "PASS reports generated from existing files only; physics validity NOT established"
 exit 0
fi

if [[ "$mode" == plan ]];then
 [[ -d "$S0" ]] || { echo "STOP existing S0 development source missing: $S0" >&2;exit 2; }
 nS0=0
 for d in "$S0"/muon_*;do
   [[ -f "$d/T1_export/complete.txt" && -f "$d/T1_export/ions.csv" &&
      -f "$d/T1_export/vertices.f64" && -f "$d/cloud_moments.csv" &&
      -f "$d/S0/replay/waveforms.csv" ]] || continue
   nS0=$((nS0+1))
 done
 [[ "$nS0" -ge 1 ]] || {
   echo "STOP no complete nonsealed S0 development case with ion exports and cloud moments" >&2
   exit 2
 }
 echo "PASS frozen S0 prepared development cases: $nS0"
 [[ ! -e "$PL" ]] || { echo "STOP plan already exists: $PL" >&2;exit 2; }
 "$PY" "$HERE/v2b_grid_plan.py" --kernel "$OLD" --mip-events "$MICRO" \
  --extract "$EXTRACT" --fast-events "$F/events.csv" \
  --fast-moments "$F/moments" --s0-run "$S0" --out "$PL"
 cat "$PL/grid_plan.md"
 echo "Review the plan and finite patch/Green table cost BEFORE build."
 exit 0
fi

[[ -f "$PL/grid_plan.json" && -f "$PL/wires.txt" && -f "$PL/radii.txt" ]] || {
 echo "STOP missing preflight; first run: bash $0 plan $tag" >&2;exit 2;
}
# Build-only output check happens AFTER dependency checks so 'check' can
# inspect a failed v1 installation without touching or overwriting it.
if [[ -f "$HOME/t_ladder_deps.env" ]];then source "$HOME/t_ladder_deps.env";fi
# Source the existing ROOT runtime if root-config is not already available.
# This does not change the physical ion or weighting model.
if ! command -v root-config >/dev/null 2>&1; then
  ROOT_ENV="$HOME/na6p/install/root/bin/thisroot.sh"
  [[ -f "$ROOT_ENV" ]] || { echo "STOP ROOT environment missing: $ROOT_ENV" >&2; exit 2; }
  source "$ROOT_ENV"
fi
# Optionally provide the exact installed Garfield++ lib directory with
# MWPC_GARFIELD_LIB_DIR or an already configured GARFIELD_HOME.
# Never silently select an arbitrary different Garfield++ install.
if [[ -n "${MWPC_GARFIELD_LIB_DIR:-}" ]];then
  GF_LIB="$MWPC_GARFIELD_LIB_DIR"
  [[ -f "$GF_LIB/libHeed.so" ]] || {
    echo "STOP MWPC_GARFIELD_LIB_DIR does not contain libHeed.so: $GF_LIB" >&2; exit 2;
  }
  export LD_LIBRARY_PATH="$GF_LIB:${LD_LIBRARY_PATH:-}"
elif [[ -n "${GARFIELD_HOME:-}" ]];then
  for GF_LIB in "$GARFIELD_HOME/lib" "$GARFIELD_HOME/lib64" \
                "$GARFIELD_HOME/build/lib" "$GARFIELD_HOME/build"; do
    if [[ -f "$GF_LIB/libHeed.so" ]];then
      export LD_LIBRARY_PATH="$GF_LIB:${LD_LIBRARY_PATH:-}"
      break
    fi
  done
fi
set +u
if [[ -z "$MWPC_GREEN_BIN" ]];then MWPC_GREEN_BIN="$HOME/na6p/build-spatial/p3_green_grid_paths";fi
if [[ -z "$MWPC_ION_MOBILITY" || -z "$MWPC_SPECTRAL_LUT" || -z "$MWPC_NUMW_DIR" ]];then
 echo "STOP missing MWPC_ION_MOBILITY, MWPC_SPECTRAL_LUT or MWPC_NUMW_DIR; load frozen T-ladder environment" >&2
 exit 2
fi
set -u
for p in "$MWPC_GREEN_BIN" "$MWPC_ION_MOBILITY" "$MWPC_SPECTRAL_LUT" \
         "$MWPC_NUMW_DIR/p3_replay_full_spectral_muon.py";do
 [[ -f "$p" ]] || { echo "STOP missing frozen transport/weighting input $p" >&2;exit 2; }
done
[[ -x "$MWPC_GREEN_BIN" ]] || { echo "STOP frozen Green binary is not executable" >&2;exit 2; }
command -v ldd >/dev/null 2>&1 || {
 echo "STOP ldd is required for shared-library preflight" >&2;exit 2;
}
# IMPORTANT: check ALL transitively required libraries before creating $OUT.
# An ELF binary can exist but still fail on libHeed.so/libGarfield.so/ROOT.
LD_REPORT="$(ldd "$MWPC_GREEN_BIN" 2>&1)" || {
 echo "$LD_REPORT" >&2
 echo "STOP ldd could not inspect the frozen Green executable" >&2;exit 2;
}
MISSING_LIBS="$(printf '%s\n' "$LD_REPORT" | grep 'not found' || true)"
if [[ -n "$MISSING_LIBS" ]];then
  echo "STOP frozen Green executable has unresolved runtime libraries:" >&2
  echo "$MISSING_LIBS" >&2
  echo "Find the matching Garfield++ installation with:" >&2
  echo "  find \"\$HOME/na6p\" \"\$HOME\" -name libHeed.so -print 2>/dev/null" >&2
  echo "Then export MWPC_GARFIELD_LIB_DIR=/ACTUAL/DIRECTORY/CONTAINING/libHeed.so" >&2
  echo "The same frozen Garfield++ installation used to build p3_green_grid_paths is required." >&2
  exit 2
fi
# Confirm this is the *frozen transport* executable rather than a
# similarly named or stale program; a no-argument call is non-destructive.
USAGE="$("$MWPC_GREEN_BIN" 2>&1 || true)"
if [[ "$USAGE" != *"usage: p3_green_grid_paths"* ]];then
  echo "$USAGE" >&2
  echo "STOP frozen Green binary did not report expected usage" >&2;exit 2;
fi
echo "PASS frozen Green executable runtime dependencies; no missing shared libraries"
# The frozen numerical-weighting module imports scipy.special.k0. A successful
# C++ runtime check does not establish Python dependencies, and an import error
# must never occur AFTER creating the several-GiB Green-path output.
"$PY" - "$MWPC_NUMW_DIR" <<'PY'
import importlib,sys
try:
    import numpy, scipy
    from scipy.special import k0
    sys.path.insert(0,sys.argv[1])
    importlib.import_module("p3_replay_full_spectral_muon")
    importlib.import_module("p3_spectral_weighting_lut")
except Exception as exc:
    raise SystemExit("STOP weighting-table Python preflight: "+str(exc)+
        "\nCheck/install SciPy in the RUNNER interpreter, e.g. "+
        "$HOME/na6p/venvs/mwpc-viz-isolated/bin/python -m pip install scipy")
print("PASS weighting Python imports: numpy",numpy.__version__,
      "scipy",scipy.__version__)
PY
if [[ "$mode" == check ]];then
  echo "PASS K2A-v2b runtime preflight only; no outputs created"
  exit 0
fi
if [[ "$mode" == build ]]; then
  [[ ! -e "$OUT" ]] || { echo "STOP versioned Green output exists: $OUT" >&2;exit 2; }
else
  [[ -d "$OUT" ]] || { echo "STOP resume requires previous failed output dir: $OUT" >&2;exit 2; }
  [[ -f "$OUT/green_paths/complete.txt" && -f "$OUT/green_paths/grid.csv" &&
     -f "$OUT/green_paths/ions.csv" && -f "$OUT/green_paths/vertices.f64" &&
     -f "$OUT/green_paths.log" && -f "$OUT/source_provenance.txt" ]] || {
    echo "STOP cannot resume incomplete or unverified Green transport" >&2;exit 2;
  }
  [[ ! -e "$OUT/green" && ! -e "$OUT/kernel" && ! -e "$OUT/kernel_regression" &&
     ! -e "$OUT/S0_comparison" ]] || {
    echo "STOP resume would overwrite an existing Green/kernel/physics product" >&2;exit 2;
  }
  (cd / && sha256sum -c --status "$OUT/source_provenance.txt") || {
    echo "STOP Green output provenance differs from current binary/mobility/LUT/plan" >&2;exit 2;
  }
  grep -q '^PASS green grid' "$OUT/green_paths.log" || {
    echo "STOP previous Green transport did not print PASS" >&2;exit 2;
  }
  "$PY" - "$OUT/green_paths" "$PL/grid_plan.json" <<'PY'
import csv,json,pathlib,sys
d=pathlib.Path(sys.argv[1]);plan=json.loads(pathlib.Path(sys.argv[2]).read_text())
seal=dict(line.strip().split("=",1) for line in (d/"complete.txt").read_text().splitlines() if "=" in line)
with (d/"grid.csv").open(newline="") as h: g=list(csv.DictReader(h))
with (d/"ions.csv").open(newline="") as h: ions=list(csv.DictReader(h))
want=plan["estimated"]["Green_ion_path_count"]
if int(seal["rows"])!=want or len(g)!=want or len(ions)!=want:
    raise SystemExit("STOP previous Green transport row census does not match plan")
if (d/"vertices.f64").stat().st_size!=int(seal["vertices"])*40:
    raise SystemExit("STOP Green transport vertices size does not match seal")
ws=sorted({int(x["wire"]) for x in g})
rs=sorted({float(x["r_um"]) for x in g})
if ws!=plan["grid"]["wires"] or len(rs)!=len(plan["grid"]["r_um"]):
    raise SystemExit("STOP previous Green grid axes mismatch")
if any(abs(a-b)>1e-10 for a,b in zip(rs,plan["grid"]["r_um"])):
    raise SystemExit("STOP previous Green grid radius nodes differ")
print("PASS resume Green path seal:",want,"ion starts,",
      int(seal["vertices"]),"vertices; original output preserved")
PY
fi
"$PY" - "$PL/grid_plan.json" "$OLD" "$MICRO" "$F/events.csv" "$R" <<'PY'
import hashlib,json,pathlib,shutil,sys
plan=pathlib.Path(sys.argv[1]);old=pathlib.Path(sys.argv[2])
micro=pathlib.Path(sys.argv[3]);fast=pathlib.Path(sys.argv[4])
root=pathlib.Path(sys.argv[5]);p=json.loads(plan.read_text())
def sha(path):
 h=hashlib.sha256()
 with path.open("rb") as f:
  for c in iter(lambda:f.read(1048576),b""):h.update(c)
 return h.hexdigest()
assert p["original_kernel_json_sha256"]==sha(old/"kernel.json"),"STOP frozen kernel changed"
assert p["source_sha256"]["mip"]==sha(micro),"STOP micro source changed"
assert p["source_sha256"]["fast"]==sha(fast),"STOP fast source changed"
assert p["grid"]["wires"]==list(range(-3,4)),"STOP unexpected wires"
gib=p["estimated"]["total_G_plus_K_PHI0_GiB"]
if gib>16:raise SystemExit(f"STOP proposed G+K uses >16GiB ({gib:.3g} GiB)")
free=shutil.disk_usage(root).free/2**30
if free<gib*1.5+2:
 raise SystemExit(f"STOP only {free:.3g} GiB free; need >{gib*1.5+2:.3g} GiB")
print("PASS source/hash/space preflight; new Green+K estimated GiB",gib)
PY
if [[ "$mode" == build ]];then
  mkdir "$OUT"
  {
   sha256sum "$MWPC_GREEN_BIN" "$MWPC_ION_MOBILITY" "$MWPC_SPECTRAL_LUT"
   sha256sum "$PL/grid_plan.json" "$OLD/K.npy" "$OLD/KPHI0.npy" "$OLD/kernel.json"
  } > "$OUT/source_provenance.txt"
fi
"$PY" - "$OUT" <<'PY'
import json,pathlib,sys,numpy,scipy
p=pathlib.Path(sys.argv[1])/"python_environment.json"
if not p.exists():
    p.write_text(json.dumps({"python":sys.version,"numpy":numpy.__version__,
        "scipy":scipy.__version__},indent=2)+"\n")
PY
W="$(cat "$PL/wires.txt")"; RU="$(cat "$PL/radii.txt")"
read -r DMAX NTAU TAUMAX < <("$PY" - "$PL/grid_plan.json" <<'PY'
import json,sys
g=json.load(open(sys.argv[1]))["grid"]
print(repr(g["D_max_mm"]),g["n_tau"],repr(g["tau_max_ns"]))
PY
)
if [[ "$mode" == build ]];then
  echo "BUILD physical frozen 2100V paths on seven wires"
  "$MWPC_GREEN_BIN" "$MWPC_ION_MOBILITY" "$OUT/green_paths" \
   --wires "$W" --r-um "$RU" --ntheta 72 > "$OUT/green_paths.log" 2>&1 || {
   tail -n 50 "$OUT/green_paths.log" >&2;exit 2;
  }
  grep -q '^PASS green grid' "$OUT/green_paths.log" || {
   echo "STOP Green paths were not successfully generated" >&2;exit 2;
  }
else
  echo "RESUME existing sealed Green ion paths (NO repeated RKF trajectories)"
fi
echo "BUILD Green weighting table (unchanged spectral LUT)"
"$PY" "$SA/s_green_table.py" "$MWPC_SPECTRAL_LUT" "$OUT/green_paths" \
 "$OUT/green" --replay-dir "$MWPC_NUMW_DIR" --d-max-mm "$DMAX" \
 --d-sub 10 --tau-max-ns "$TAUMAX" --ntau "$NTAU" > "$OUT/green.log" 2>&1 || {
 tail -n 50 "$OUT/green.log" >&2;exit 2;
}
echo "BUILD K0/Kc/Ks/KA compact harmonic kernel"
"$PY" "$SA/s_kernel.py" build "$OUT/green" "$OUT/kernel" \
 > "$OUT/kernel.log" 2>&1 || { tail -n 50 "$OUT/kernel.log" >&2;exit 2; }
echo "TEST exact original-grid numeric overlap"
"$PY" "$HERE/v2b_kernel_audit.py" --original "$OLD" \
 --extended "$OUT/kernel" --out "$OUT/kernel_regression"
echo "DESCRIPTIVE PHYSICS: match nonsealed S0 development muons"
mkdir "$OUT/S0_comparison"
n=0
for d in "$S0"/muon_*;do
 [[ -d "$d" && -f "$d/cloud_moments.csv" && -f "$d/S0/replay/waveforms.csv" ]] || continue
 name="$(basename "$d")"
 mkdir "$OUT/S0_comparison/$name"
 echo "S0 GREEN closure for $name: full-ion original drift versus seven-wire interpolation"
 "$PY" "$SA/s_synthesize.py" "$OUT/green" "$d/T1_export" \
  "$d/S0/replay/waveforms.csv" "$OUT/S0_comparison/$name" \
  --variants G --suffix "_v2b_$tag" \
  > "$OUT/S0_comparison/$name/green_closure.log" 2>&1 || {
  tail -n 50 "$OUT/S0_comparison/$name/green_closure.log" >&2;exit 2;
 }
 echo "S0 K2A approximation on exact same $name ion-cloud moments"
 "$PY" "$SA/s_kernel.py" apply "$OUT/kernel" "$d/cloud_moments.csv" \
  "$d/S0/replay/waveforms.csv" "$OUT/S0_comparison/$name" \
  --model K2A --suffix "_v2b_$tag" --repeat 1 \
  > "$OUT/S0_comparison/$name/apply.log" 2>&1 || {
  tail -n 50 "$OUT/S0_comparison/$name/apply.log" >&2;exit 2;
 }
 n=$((n+1))
done
[[ "$n" -ge 1 ]] || { echo "STOP no prepared nonsealed S0 comparison" >&2;exit 2; }
"$PY" "$HERE/v2b_waveform_compare.py" --s0-run "$S0" \
 --prediction "$OUT/S0_comparison" --variant G --out "$OUT/S0_green_closure_report"
"$PY" "$HERE/v2b_waveform_compare.py" --s0-run "$S0" \
 --prediction "$OUT/S0_comparison" --variant K2Akern --out "$OUT/S0_k2a_waveform_report"
cat "$OUT/S0_green_closure_report/waveform_comparison.md"
cat "$OUT/S0_k2a_waveform_report/waveform_comparison.md"
echo "RESEARCH CHECKPOINT ONLY. New Green transport closure and K2A approximation need independent physics acceptance."
echo "New files: $OUT"
