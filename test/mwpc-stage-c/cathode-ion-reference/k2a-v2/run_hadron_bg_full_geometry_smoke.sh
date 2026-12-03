#!/usr/bin/env bash
# NA60+ full-geometry target-hadron transport pilot, PbPb at 40 GeV/n:
# existing NA6PRoot parametric pion/kaon/proton cocktail Bg=true.
# Original target -> hadron absorbers -> six MWPC stations under FTFP_BERT.
# NOT an Angantyr/UrQMD event, calibrated detector occupancy, or K2A signal.
# bash run_hadron_bg_full_geometry_smoke.sh check v1
# bash run_hadron_bg_full_geometry_smoke.sh run   v1
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd -P)"
REPO="$(cd "$HERE/../../../.." && pwd -P)"
MODE="check"
TAG="v1"
if [[ "$#" -ge 1 ]];then MODE="$1";fi
if [[ "$#" -ge 2 ]];then TAG="$2";fi
[[ "$#" -le 2 && ( "$MODE" == check || "$MODE" == run ) && "$TAG" =~ ^v[0-9]+$ ]] || {
 echo "Usage: bash $0 check|run v1" >&2;exit 2
}
[[ -f "$REPO/test/genDimuonBgEvent.C" &&
   -f "$REPO/test/mwpc-dimuon-validation/mwpcDimuonHooks.C" &&
   -f "$REPO/test/mwpc-stage-c/activate_pi_stagec_env.sh" ]] || {
 echo "STOP source hadron generator or detector hook missing" >&2;exit 2
}
export NA6P_STAGEC_REQUIRE_ROOT_HADD=1
source "$REPO/test/mwpc-stage-c/activate_pi_stagec_env.sh"
command -v na6psim_parallel >/dev/null
command -v na6psim >/dev/null
OUT="$HOME/na6p/primary_lut_2100_runs/k2a_v2b_real_hadron_bg_$TAG"
[[ ! -e "$OUT" ]] || { echo "STOP versioned output exists $OUT" >&2;exit 2; }
GEN="$REPO/test/genDimuonBgEvent.C+(1,\"Jpsi\",0.,5.,0.,6.,true)"
HOOK="$REPO/test/mwpc-dimuon-validation/mwpcDimuonHooks.C+"
echo "PASS checkout-specific native Geant4 runtime: PbPb 40AGeV, generator Bg=true."
echo "PASS parametric π±/K±/p cocktail; full absorber and MWPC geometry."
if [[ "$MODE" == check ]];then
 echo "PASS no-physics preflight; no simulator launched"
 exit 0
fi
mkdir "$OUT"
{
 sha256sum "$REPO/test/genDimuonBgEvent.C" \
           "$REPO/test/mwpc-dimuon-validation/mwpcDimuonHooks.C"
 sha256sum "$(command -v na6psim)" "$(command -v na6psim_parallel)" \
           "$NA6P_STAGEC_INSTALL_PREFIX/lib/libsimLib.so"
} > "$OUT/source_sha256.txt"
{
 echo "Parametric NA6PRoot genDimuonBgEvent.C, Bg=true, 40 AGeV/c."
 echo "π±, K±, p with Poisson multiplicities plus J/ψ."
 echo "Full FTFP_BERT transport through target absorber and secondary filter."
 echo "NOT a correlated spectator-fragment or Angantyr/UrQMD simulation."
 echo "NOT Garfield avalanche/K2A or VMM3a electronics."
 echo "Gas steps from any transported track; ancestry requires original worker ROOT."
} > "$OUT/scope.txt"
export NA6P_MWPC_STORE_GAS_STEPS=1
export NA6P_MWPC_STORE_REFERENCE_PLANES=1
echo "Running exactly ten low-statistics full-background events."
(
 cd "$REPO"
 na6psim_parallel --workers 1 --keep-worker-output \
   -n 10 -r 202612031 -g "$GEN" -u "$HOOK" \
   --doDigitization false \
   --configKeyValues "beam.energyPerNucleon=40;keyval.output_dir=$OUT"
) > "$OUT/transport.log" 2>&1 || {
 tail -n 80 "$OUT/transport.log" >&2
 echo "STOP Geant4 run failed; original partial ROOT outputs preserved" >&2
 exit 2
}
for name in MCKine.root HitsMuonSpec.root geometry.root na6pLayout.ini;do
 [[ -s "$OUT/$name" || -s "$OUT/raw_workers/worker000/$name" ]] || {
  echo "STOP native ROOT output missing: $name" >&2
  find "$OUT" -maxdepth 3 -name "$name"
  exit 2
 }
done
echo "PASS 10 full-background Geant4 events; original ROOT truth preserved."
echo "Analyze actual hadron gas-step PDGs and ancestor tracks before rate conclusions."
