#!/usr/bin/env bash
# PI chain on the 977 archived microscopic muons with the central33 v2 K2A kernel (bounded omission, anode
# accumulation), full 0-7000 ns waveforms at 10 ns. Replays the EXISTING Garfield++ cloud moments only: no Geant4, Heed,
# Garfield++ or LUT2; the 20 sealed events are never listed. Every stage writes a NEW directory and refuses to overwrite.
#
#   bash run_mip_chain_c33.sh check   inputs, kernel id, frozen chain, tools (no output)
#   bash run_mip_chain_c33.sh build   NO_ROOT build of k2a_waveforms_central33 + k2a_batch_central33_100ns
#   bash run_mip_chain_c33.sh pilot   ~16 muons: parity with the frozen chain and with the 100 ns batch tool
#   bash run_mip_chain_c33.sh full    all 977 (requires a passed pilot): waveforms, analysis, Geant4 match
#   bash run_mip_chain_c33.sh status  what already exists (run this FIRST; never overwrites anything)
#   bash run_mip_chain_c33.sh edep2m  OPTIONAL read-only 2M-parent Geant4 Edep reference (streams the 34 GB exports)
#   bash run_mip_chain_c33.sh root    ROOT figures 01-10 (pi_landau_atlas_root.C) and 11-26 (pi_waveform_atlas_root.C);
#                                     figure 26 adds the 2M reference curve if edep2m has been run
#   bash run_mip_chain_c33.sh replot v1 r2   redraw the same analysis into root_figures_r2 (macro-only changes)
#   bash run_mip_chain_c33.sh pack    small tarball of the results to send back (no waveforms.f32)
# Optional second argument: version tag (default v1).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../../../.." && pwd)"
MODE="${1:-check}"; TAG="${2:-v1}"
[[ "$TAG" =~ ^v[0-9]+$ ]] || { echo "STOP invalid tag $TAG" >&2; exit 2; }
R="$HOME/na6p/primary_lut_2100_runs"
KERNEL="$R/k2a_central33_v2/kernel"
KERNEL_ID="44ffdfa79e026c9b737b27d036e9374ad05af82b1d3fd4d8553aaba8a4087a97"
FROZEN="$R/mip_chain_20261201T175528Z"
EXTRACT="$R/extract_20261129T205739Z/events"
SEVEN="$R/k2a_v2b_micro_v1/batch.csv"
EXPORTS="$HOME/na6p/src/NA6PRoot-mwpc/test_runs/mwpc_stage_c/pi_six_geometry_2m_native_exports_v1"
EDEP2M="$R/pi_edep_2m_v1"
BUILD="$R/pi_c33_build_$TAG"
PILOT="$R/pi_c33_pilot_$TAG"
FULL="$R/pi_c33_977_$TAG"
PY="$HERE/mip_chain_c33.py"
stop(){ echo "STOP $*" >&2; exit 1; }
fresh(){ [[ ! -e "$1" ]] || stop "output exists, refusing overwrite: $1"; }
now(){ date +%s.%N; }

check_inputs(){
  for f in "$KERNEL/kernel.json" "$KERNEL/K.npy" "$KERNEL/KPHI0.npy" "$FROZEN/mip_events.csv" "$FROZEN/mip_chain.json" "$PY" \
           "$HERE/pi_landau_match.py" "$HERE/pi_landau_atlas_root.C" "$HERE/pi_waveform_atlas_root.C"; do
    [[ -f "$f" ]] || stop "missing input $f"
  done
  [[ -d "$EXTRACT" ]] || stop "missing extract $EXTRACT"
  python3 - "$KERNEL" "$KERNEL_ID" "$FROZEN" "$EXTRACT" <<'PY' || stop "input check"
import hashlib, json, sys, pathlib
import pandas as pd
k, kid, frozen, extract = sys.argv[1], sys.argv[2], pathlib.Path(sys.argv[3]), pathlib.Path(sys.argv[4]).resolve()
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
got = hashlib.sha256("".join(sha(f"{k}/{f}") for f in ("K.npy", "KPHI0.npy", "kernel.json")).encode()).hexdigest()
if got != kid: raise SystemExit(f"STOP kernel id {got} != expected {kid}")
m = json.load(open(f"{k}/kernel.json"))
g = m["green_axes"]
if g["wires"] != [0] or g.get("physical_wire_count") != 33: raise SystemExit("STOP not the central33 kernel")
fe = pathlib.Path(json.load(open(frozen / "mip_chain.json"))["extract"]).resolve()
if fe != extract: raise SystemExit(f"STOP frozen chain extract {fe} != {extract}")
d = pd.read_csv(frozen / "mip_events.csv", dtype={"event": str}, keep_default_na=False)
acc = d.k2a_usable.astype(str).str.lower() == "true"
if len(d) != 977 or acc.sum() != 929: raise SystemExit(f"STOP frozen chain has {len(d)} muons, {acc.sum()} accepted")
miss = [e for e in d.event if not (extract / f"{e}.moments.csv").is_file() or not (extract / f"{e}.primaries.csv").is_file()]
if miss: raise SystemExit(f"STOP {len(miss)} muons without moments/primaries, e.g. {miss[:3]}")
print(f"PASS kernel id {got}; central33 (wires [0], physical 33); frozen chain 977 muons / 929 accepted; "
      f"moments + primaries present for all 977; statuses of the 48 blocked: {d[~acc].k2a_status.value_counts().to_dict()}")
PY
  [[ -f "$SEVEN" ]] && echo "seven-wire v2b 100 ns table: $SEVEN" || echo "seven-wire v2b table absent ($SEVEN): comparison skipped"
}
tools(){ [[ -x "$BUILD/k2a_waveforms_central33" && -x "$BUILD/k2a_batch_central33_100ns" ]] || stop "run '$0 build $TAG' first"; }

case "$MODE" in
check)
  check_inputs
  command -v cmake >/dev/null || stop "cmake missing"
  echo "build: $BUILD"; echo "pilot: $PILOT"; echo "full:  $FULL"
  echo "CHECK ONLY: nothing written" ;;
build)
  fresh "$BUILD"
  cmake -S "$HERE" -B "$BUILD" -DPRIMARY_LUT_NO_ROOT=ON -DCMAKE_BUILD_TYPE=Release > "$R/pi_c33_build_$TAG.cmake.log" 2>&1 \
    || { tail -20 "$R/pi_c33_build_$TAG.cmake.log"; stop "cmake configure"; }
  cmake --build "$BUILD" --target k2a_waveforms_central33 k2a_batch_central33_100ns -j2 >> "$R/pi_c33_build_$TAG.cmake.log" 2>&1 \
    || { tail -20 "$R/pi_c33_build_$TAG.cmake.log"; stop "build"; }
  git -C "$REPO" rev-parse HEAD > "$BUILD/source_commit.txt"
  echo "PASS build: $BUILD (source $(cat "$BUILD/source_commit.txt"))" ;;
pilot)
  check_inputs; tools; fresh "$PILOT"; mkdir -p "$PILOT"
  python3 "$PY" manifest "$FROZEN/mip_events.csv" "$EXTRACT" "$PILOT/jobs.csv" --pilot 8 8 | tee "$PILOT/manifest.log"
  t0=$(now)
  "$BUILD/k2a_waveforms_central33" --kernel "$KERNEL" --kernel-id "$KERNEL_ID" --manifest "$PILOT/jobs.csv" \
     --out "$PILOT/run" 2>&1 | tee "$PILOT/waveforms.log"
  t1=$(now)
  "$BUILD/k2a_batch_central33_100ns" --kernel "$KERNEL" --kernel-id "$KERNEL_ID" --manifest "$PILOT/jobs.csv" \
     --out "$PILOT/batch100.csv" 2>&1 | tee "$PILOT/batch100.log"
  python3 "$PY" pilot "$PILOT/run" "$EXTRACT" "$FROZEN" "$PILOT/report" --batch100 "$PILOT/batch100.csv" 2>&1 | tee "$PILOT/pilot.log"
  python3 -c "import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))['pass'] else 1)" "$PILOT/report/pilot_report.json" \
    || stop "pilot did not pass"
  echo "{\"waveforms_wall_s\": $(python3 -c "print($t1-$t0)"), \"disk_bytes\": $(du -sb "$PILOT" | cut -f1)}" > "$PILOT/timing.json"
  echo "PASS pilot: $PILOT (send $PILOT/report/pilot_report.json and $PILOT/pilot.log)" ;;
full)
  check_inputs; tools
  [[ -f "$PILOT/report/pilot_report.json" ]] || stop "run the pilot first"
  python3 -c "import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))['pass'] else 1)" "$PILOT/report/pilot_report.json" \
    || stop "pilot not passed"
  fresh "$FULL"; mkdir -p "$FULL"
  df -B1 --output=avail "$R" | tail -1 > "$FULL/disk_free_before_bytes.txt"
  python3 "$PY" manifest "$FROZEN/mip_events.csv" "$EXTRACT" "$FULL/jobs.csv" | tee "$FULL/manifest.log"
  t0=$(now)
  if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$FULL/waveforms.time.txt" "$BUILD/k2a_waveforms_central33" --kernel "$KERNEL" --kernel-id "$KERNEL_ID" \
      --manifest "$FULL/jobs.csv" --out "$FULL/run" 2>&1 | tee "$FULL/waveforms.log"
  else
    "$BUILD/k2a_waveforms_central33" --kernel "$KERNEL" --kernel-id "$KERNEL_ID" --manifest "$FULL/jobs.csv" \
      --out "$FULL/run" 2>&1 | tee "$FULL/waveforms.log"
  fi
  t1=$(now)
  SEVEN_ARG=(); [[ -f "$SEVEN" ]] && SEVEN_ARG=(--seven-wire "$SEVEN")
  python3 "$PY" analyze "$FULL/run" "$EXTRACT" "$FROZEN" "$FULL/analysis" "${SEVEN_ARG[@]}" 2>&1 | tee "$FULL/analysis.log"
  t2=$(now)
  python3 "$HERE/pi_landau_match.py" --no-plots --mip-events "$FULL/analysis/mip_events.csv" --out "$FULL/match" 2>&1 \
    | tee "$FULL/match.log"
  t3=$(now)
  python3 - "$FULL" "$t0" "$t1" "$t2" "$t3" <<'PY'
import json, sys, pathlib, subprocess
d = pathlib.Path(sys.argv[1]); t0, t1, t2, t3 = map(float, sys.argv[2:])
du = lambda p: int(subprocess.check_output(["du", "-sb", str(p)]).split()[0])
run = json.load(open(d / "run" / "run.json"))
out = {"wall_s": {"k2a_waveforms_central33": t1 - t0, "analyze": t2 - t1, "geant4_match": t3 - t2},
       "driver_timing_s": run["timing_s"], "disk_bytes": {p: du(d / p) for p in ("run", "analysis", "match")},
       "waveforms_f32_bytes": (d / "run" / "waveforms.f32").stat().st_size}
tf = d / "waveforms.time.txt"
if tf.exists():
    for line in tf.read_text().splitlines():
        if "Maximum resident set size" in line:
            out["k2a_waveforms_central33_max_rss_kB"] = int(line.split(":")[1])
json.dump(out, open(d / "timing_disk.json", "w"), indent=1)
print(json.dumps(out, indent=1))
PY
  echo "PASS full: $FULL" ;;
status)
  for d in "$BUILD" "$PILOT" "$PILOT/report/pilot_report.json" "$FULL" "$FULL/run/run.json" "$FULL/analysis/mip_chain.json" \
           "$FULL/match/matched_events.csv" "$FULL/root_figures" "$R/pi_c33_977_${TAG}_send.tar.gz" "$EDEP2M/summary.json"; do
    if [[ -e "$d" ]]; then echo "EXISTS   $d"; else echo "absent   $d"; fi
  done
  if [[ -f "$PILOT/report/pilot_report.json" ]]; then
    python3 -c "import json,sys; r=json.load(open(sys.argv[1])); print('pilot pass:', r['pass'], '| classes:', r['class_counts'])" "$PILOT/report/pilot_report.json"
  fi
  if [[ -f "$FULL/run/run.json" ]]; then
    python3 -c "import json,sys; r=json.load(open(sys.argv[1])); print('full run complete:', r.get('complete'), '| classes:', r['class_counts'], '| blocking:', r['blocking_status_counts'])" "$FULL/run/run.json"
  fi
  echo "STATUS ONLY: nothing written" ;;
edep2m)
  fresh "$EDEP2M"; fresh "$EDEP2M.logs"
  [[ -d "$EXPORTS/jpsi" && -d "$EXPORTS/phi" && -d "$EXPORTS/omega" ]] || stop "2M exports not found under $EXPORTS"
  mkdir -p "$EDEP2M.logs"
  t0=$(now)
  python3 "$HERE/pi_edep_2m_reference.py" --export-root "$EXPORTS" --out "$EDEP2M" --jobs 4 2>&1 | tee "$EDEP2M.logs/edep2m.log"
  echo "wall_s $(python3 -c "print($(now)-$t0)")" | tee -a "$EDEP2M.logs/edep2m.log"
  echo "PASS edep2m: $EDEP2M" ;;
root)
  [[ -f "$FULL/analysis/mip_chain.json" && -f "$FULL/match/matched_events.csv" ]] || stop "run '$0 full $TAG' first"
  fresh "$FULL/root_figures"
  bash "$HERE/run_pi_landau_atlas_root.sh" run "$FULL/root_figures" "$FULL/match"
  if ! command -v root >/dev/null 2>&1; then source "$HOME/na6p/install/root/bin/thisroot.sh"; fi
  E2M=""; [[ -f "$EDEP2M/summary.json" ]] && E2M="$EDEP2M"
  root -l -b -q "$HERE/pi_waveform_atlas_root.C(\"$FULL/analysis\",\"$FULL/root_figures\",\"$FULL/match\",\"$E2M\")" \
    > "$FULL/root_figures/waveform_plot.log" 2>&1 \
    || { cat "$FULL/root_figures/waveform_plot.log"; stop "waveform figures"; }
  tail -3 "$FULL/root_figures/waveform_plot.log"
  ls "$FULL/root_figures"
  echo "PASS root figures: $FULL/root_figures" ;;
replot)
  # redraw all figures from the SAME analysis into a new folder (after macro-only changes); earlier figures kept
  DEST="$FULL/root_figures_${3:-r2}"
  [[ -f "$FULL/analysis/mip_chain.json" && -f "$FULL/match/matched_events.csv" ]] || stop "run '$0 full $TAG' first"
  fresh "$DEST"
  bash "$HERE/run_pi_landau_atlas_root.sh" run "$DEST" "$FULL/match"
  if ! command -v root >/dev/null 2>&1; then source "$HOME/na6p/install/root/bin/thisroot.sh"; fi
  E2M=""; [[ -f "$EDEP2M/summary.json" ]] && E2M="$EDEP2M"
  root -l -b -q "$HERE/pi_waveform_atlas_root.C(\"$FULL/analysis\",\"$DEST\",\"$FULL/match\",\"$E2M\")" \
    > "$DEST/waveform_plot.log" 2>&1 || { cat "$DEST/waveform_plot.log"; stop "waveform figures"; }
  tail -2 "$DEST/waveform_plot.log"
  echo "PASS replot: $DEST" ;;
pack)
  [[ -d "$FULL/root_figures" ]] || stop "run '$0 root $TAG' first"
  OUT="$R/pi_c33_977_${TAG}_send.tar.gz"; fresh "$OUT"
  tar -czf "$OUT" -C "$R" \
    "pi_c33_pilot_$TAG/report" "pi_c33_pilot_$TAG/pilot.log" "pi_c33_pilot_$TAG/timing.json" \
    "pi_c33_977_$TAG/run/run.json" "pi_c33_977_$TAG/run/events.csv" "pi_c33_977_$TAG/run/clouds_flagged.csv" \
    "pi_c33_977_$TAG/analysis" "pi_c33_977_$TAG/match/summary.json" "pi_c33_977_$TAG/match/matched_events.csv" \
    "pi_c33_977_$TAG/root_figures" "pi_c33_977_$TAG/timing_disk.json" \
    $(cd "$R" && ls "pi_c33_977_$TAG"/*.log "pi_c33_977_$TAG"/*.txt 2>/dev/null) \
    $(cd "$R" && ls -d pi_edep_2m_v1/summary.json pi_edep_2m_v1/histograms.csv pi_edep_2m_v1/census.csv pi_edep_2m_v1.logs 2>/dev/null)
  ls -l "$OUT"
  echo "Send this file: $OUT"
  printf '  explorer.exe "$(wslpath -w "%s")"\n' "$R" ;;
*) echo "Usage: bash $0 status|check|build|pilot|full|edep2m|root|replot|pack [v1] [r2]" >&2; exit 2 ;;
esac
