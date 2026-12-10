#!/bin/bash
# Elmer, ONE case:  elmer/run_case.sh <id> <n> <width> <gap> <hEdge> [prod|refine]
#
#   prod   : production mesh, top strips 1..centre solved, the rest by symmetry
#            -> cases/elmer/case_<id>/Elmer_weighting_{top,bottom}_strip<k>_XYZ.dat
#   refine : mesh check, centre strip only, strip-edge/end bands x E_REF_FACTOR, gas E_REF_HGAS_W
#            -> cases/elmer/case_<id>/refine/Elmer_weighting_top_strip<c>_XYZ.dat
#
# Same structure as nebem/run_case.sh. Stages leave .done_* markers; rerunning skips them.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$ROOT/config.env"
ID=${1:?id}; N=${2:?n}; W=${3:?width}; G=${4:?gap}; HE=${5:?hEdge}; MODE=${6:-prod}
C=$(( (N + 1) / 2 ))
CASE="$ROOT/cases/elmer/case_$ID"
D="$CASE"; [[ "$MODE" == refine ]] && D="$CASE/refine"
export PERF_LOG="$ROOT/cases/elmer/perf_log.csv" ELMER_LIN
mkdir -p "$D"; cd "$D"
chmod -R u+w . 2>/dev/null || true   # files copied read-only must be replaceable on a rerun
log() { echo "[$(date '+%F %T')] elmer $ID $MODE: $*"; }
: "${GARFIELD_INSTALL:?set GARFIELD_INSTALL in config.env}"
command -v root-config >/dev/null || { log "root-config not found: source ROOT first"; exit 1; }

if [[ "$MODE" == refine ]]; then
  HE_R=$("$PYTHON" -c "print(round($HE*$E_REF_FACTOR,4))")
  MESH=(HGAS_W="$E_REF_HGAS_W" HGLASS="$E_HGLASS" HPICK="$E_HPICK" HCENTRAL="$E_HCENTRAL" HEDGE="$HE_R" HEND="$HE_R" PAD="$E_PAD" ORDER="$E_ORDER")
  SOLVE=centre
  # refined meshes (~5M nodes) overflow ILU2; ILU0 fits (make_sif.py), with more iterations allowed
  export ELMER_PRECOND=${E_REF_PRECOND:-ILU0} ELMER_MAXIT=${E_REF_MAXIT:-100000}
else
  MESH=(HGAS_W="$E_HGAS_W" HGLASS="$E_HGLASS" HPICK="$E_HPICK" HCENTRAL="$E_HCENTRAL" HEDGE="$HE" HEND="$E_HEND" PAD="$E_PAD" ORDER="$E_ORDER")
  SOLVE=half
fi

# ---- 1. inputs: scripts + headers for this layout ------------------------------------------
if [[ ! -f .done_inputs ]]; then
  cp "$ROOT"/elmer/{rpc.geo,make_sif.py,rpcparams.py,run_all.sh,mesh_report.py,step2_weighting_elmer.cc} .
  cp "$ROOT/common/symmetrize_maps.py" .
  cp "$ROOT/inputs/RPCGrid.hh" RPCGrid.hh
  "$PYTHON" "$ROOT/common/cases.py" patch "$ROOT/inputs/RPCGeom.hh" RPCGeom.hh "$N" "$W" "$G"
  echo "Elmer $MODE: ${MESH[*]}" > mesh_settings.txt
  touch .done_inputs
fi
# solver-file generator always current (a failed run keeps its folder; the new settings must reach it)
rm -f make_sif.py && cp "$ROOT/elmer/make_sif.py" . && chmod u+w make_sif.py   # replace even a read-only copy

# ---- 2. mesh + solves (elmer/run_all.sh, weighting only) -------------------
if [[ ! -f .done_solve ]]; then
  log "mesh + ElmerSolver (${MESH[*]}, SOLVE=$SOLVE)"
  env "${MESH[@]}" WEIGHT_ONLY=1 SOLVE=$SOLVE bash "$ROOT/common/timed.sh" "elmer_${ID}_$MODE" \
      ./run_all.sh RPCGrid.hh RPCGeom.hh > run.log 2>&1 || { log "FAILED, see $D/run.log"; exit 1; }
  "$PYTHON" mesh_report.py weight.msh 2>/dev/null | tail -8 > mesh_report.txt || true
  touch .done_solve
fi

# ---- 3. sample on the common grid (Garfield ComponentElmer), compiled for this header ----------
if [[ ! -f .done_export ]]; then
  g++ -O2 -std=c++17 step2_weighting_elmer.cc -o step2 -I. -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
      -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > build.log 2>&1 \
      || { log "step2 build failed, see $D/build.log"; exit 1; }
  if [[ "$MODE" == refine ]]; then KS=$C; else KS=$(seq 1 "$C"); fi
  for K in $KS; do RPC_ELMER_DIR=. RPC_PREFIX=Elmer ./step2 top "$K" >> run.log 2>&1; done
  touch .done_export
fi

# ---- 4. symmetry: missing top strips (mirror) and the bottom plane (rotation) -------------------
if [[ "$MODE" == prod && ! -f .done_sym ]]; then
  "$PYTHON" symmetrize_maps.py --dir . --prefix Elmer --n "$N" --force >> run.log 2>&1
  touch .done_sym
fi

# ---- 5. quality check of the centre strip (identical for both solvers) --------------------------
R=$("$PYTHON" "$ROOT/common/symcheck.py" "Elmer_weighting_top_strip${C}_XYZ.dat" --tol "$SYM_TOL" --vmin "$VW_MIN" --vmax "$VW_MAX") && OK=PASS || OK=FAIL
echo "Elmer $MODE centre strip $C: mirror_t mirror_s Vw_min Vw_max score = $R  $OK" > symcheck.txt
log "symmetry check: $R $OK"
[[ $OK == FAIL ]] && touch .sym_warning
log "done"
