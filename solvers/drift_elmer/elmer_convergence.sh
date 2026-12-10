#!/bin/bash
# Elmer mesh-convergence scan: vary ONE Gmsh parameter at a time.
# Run from the directory containing rpc.geo, make_sif.py, rpcparams.py.
#
# Examples:
#   PARAM=hGas  ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.15 0.10 0.075 0.05
#   PARAM=hEdge ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.20 0.15 0.10 0.075 0.05
#   PARAM=pad   ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 6 8 10 12
#
# hEdge refines the pickup-strip perimeter in mode=1 (weighting mesh).
# edgeDistMin/edgeDistMax in rpc.geo set the width of the refined band.
# hEdge does not change the mode=0 drift mesh.

set -euo pipefail
if [[ $# -lt 3 ]]; then
  echo "Usage: PARAM=<hGas|hGlass|hPick|hCentral|hEdge|pad> $0 RPCGrid.hh RPCGeom.hh value [value ...]" >&2
  exit 2
fi

GRID=$(readlink -f "$1"); GEOM=$(readlink -f "$2"); shift 2
PARAM=${PARAM:-hGas}
STEP1=$(readlink -f "${STEP1:-./step1_drift_elmer}")
STEP2=$(readlink -f "${STEP2:-./step2_weighting_elmer}")
SRC=$PWD
export PERF_LOG=${PERF_LOG:-$SRC/perf_log.csv}
TIMED="$SRC/timed.sh"
[[ -x "$TIMED" ]] || TIMED="bash $SRC/timed.sh"

for f in "$GRID" "$GEOM" "$STEP1" "$STEP2" "$SRC/rpc.geo" "$SRC/make_sif.py" "$SRC/rpcparams.py"; do
  [[ -e "$f" ]] || { echo "ERROR: required file not found: $f" >&2; exit 1; }
done
case "$PARAM" in hGas|hGlass|hPick|hCentral|hEdge|pad) ;; *) echo "Unsupported PARAM=$PARAM" >&2; exit 2 ;; esac

eval "$(python3 "$SRC/rpcparams.py" "$GRID" "$GEOM" --flags)"

for V in "$@"; do
  D="$SRC/conv_elmer/${PARAM}_${V}"
  rm -rf "$D"; mkdir -p "$D"
  cp "$SRC/rpc.geo" "$SRC/make_sif.py" "$SRC/rpcparams.py" "$D/"
  cd "$D"

  # Baseline values. The final -setnumber for PARAM overrides its baseline.
  OPT=(-setnumber hGas 0.10
       -setnumber hGlass 0.15
       -setnumber hPick 0.25
       -setnumber hCentral 0.05
       -setnumber hEdge 0.10
       -setnumber pad 8
       -setnumber useCentral "$CS"
       -order 2 -format msh2 -v 3)
  OPT+=(-setnumber "$PARAM" "$V")

  if [[ -x "$SRC/timed.sh" ]]; then RUN_TIMED=("$SRC/timed.sh"); else RUN_TIMED=(bash "$SRC/timed.sh"); fi
  "${RUN_TIMED[@]}" "gmsh_drift_${PARAM}${V}" \
    gmsh -3 rpc.geo -setnumber mode 0 "${OPT[@]}" -o drift.msh
  "${RUN_TIMED[@]}" "gmsh_weight_${PARAM}${V}" \
    gmsh -3 rpc.geo -setnumber mode 1 -setnumber wGraphite "$WG" \
      -setnumber wHoneycomb "$WH" "${OPT[@]}" -o weight.msh

  ElmerGrid 14 2 drift.msh -removeunused -out mesh_drift >/dev/null
  ElmerGrid 14 2 weight.msh -removeunused -out mesh_weight >/dev/null
  python3 make_sif.py "$GRID" "$GEOM" >/dev/null

  "${RUN_TIMED[@]}" "elmer_drift_${PARAM}${V}" ElmerSolver drift.sif >solve_drift.log 2>&1
  mv mesh_drift/drift.result .
  "${RUN_TIMED[@]}" "elmer_top2_${PARAM}${V}" ElmerSolver weight_TopStrip2.sif >solve_w.log 2>&1
  mv mesh_weight/weight_TopStrip2.result .

  RPC_ELMER_DIR="$PWD" RPC_PREFIX="Elmer_${PARAM}${V}" "$STEP1" >step1.log 2>&1
  RPC_ELMER_DIR="$PWD" RPC_PREFIX="Elmer_${PARAM}${V}" "$STEP2" top 2 >step2.log 2>&1

  echo "done ${PARAM} = ${V}"
  cd "$SRC"
done

echo
echo "Drift-map comparison:"
printf 'python3 convergence_study.py --kind drift --param %s --values' "$PARAM"
printf ' %s' "$@"
printf ' --files'
for V in "$@"; do printf ' conv_elmer/%s_%s/Elmer_%s%s_drift_field_XYZ.dat' "$PARAM" "$V" "$PARAM" "$V"; done
printf '\n\nWeighting-map comparison (TopStrip2):\n'
printf 'python3 convergence_study.py --kind weighting --plane top --strip 2 --param %s --values' "$PARAM"
printf ' %s' "$@"
printf ' --files'
for V in "$@"; do printf ' conv_elmer/%s_%s/Elmer_%s%s_weighting_top_strip2_XYZ.dat' "$PARAM" "$V" "$PARAM" "$V"; done
printf '\n'
