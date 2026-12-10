#!/bin/bash
# ComponentParallelPlate, ONE case:  paraplate/run_case.sh <id> <n> <width> <gap> <hEdge-unused> [prod]
#
# paraplate/rpc_para.cc, compiled against this case's RPCGeom.hh and the COMMON RPCGrid.hh
# (epsGraphiteWt = 1, as for Elmer and neBEM). It writes, on the common
# grid, the drift map and the weighting maps of ALL top and bottom strips directly (analytic model,
# ~2000 evaluations per strip), so no symmetry completion is needed.
#   -> cases/paraplate/case_<id>/ParaPlate_{drift_field,weighting_{top,bottom}_strip<k>}_XYZ.dat
# The model has infinite plates and infinitely long strips: no side frame, no central spacer, no strip
# ends, and a grounded plane instead of strips on the opposite side. There is no mesh, so no refine run.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$ROOT/config.env"
ID=${1:?id}; N=${2:?n}; W=${3:?width}; G=${4:?gap}; MODE=${6:-prod}
[[ "$MODE" == prod ]] || { echo "paraplate: no refine step (analytic model)"; exit 0; }
C=$(( (N + 1) / 2 ))
D="$ROOT/cases/paraplate/case_$ID"
export PERF_LOG="$ROOT/cases/paraplate/perf_log.csv"
mkdir -p "$D"; cd "$D"
log() { echo "[$(date '+%F %T')] paraplate $ID: $*"; }
: "${GARFIELD_INSTALL:?set GARFIELD_INSTALL in config.env}"
command -v root-config >/dev/null || { log "root-config not found: source ROOT first"; exit 1; }

if [[ ! -f .done_inputs ]]; then
  cp "$ROOT/paraplate/rpc_para.cc" .
  cp "$ROOT/inputs/RPCGrid.hh" RPCGrid.hh
  "$PYTHON" "$ROOT/common/cases.py" patch "$ROOT/inputs/RPCGeom.hh" RPCGeom.hh "$N" "$W" "$G"
  echo "ParaPlate: ComponentParallelPlate (analytic, infinite plates/strips), epsGraphiteWt from inputs/RPCGrid.hh" > mesh_settings.txt
  touch .done_inputs
fi
if [[ ! -x rpc_para ]]; then
  g++ -O2 -std=c++17 rpc_para.cc -o rpc_para -I. -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
      -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > build.log 2>&1 \
      || { log "build failed, see $D/build.log"; exit 1; }
fi
if [[ ! -f .done_maps ]]; then
  log "maps for $N strips"
  RPC_PREFIX=ParaPlate bash "$ROOT/common/timed.sh" "paraplate_$ID" ./rpc_para > run.log 2>&1 || { log "FAILED, see $D/run.log"; exit 1; }
  [[ -f "ParaPlate_weighting_top_strip${N}_XYZ.dat" ]] || { log "strip maps missing (watchdog timeout?), see $D/run.log"; exit 1; }
  touch .done_maps .done_sym
fi
R=$("$PYTHON" "$ROOT/common/symcheck.py" "ParaPlate_weighting_top_strip${C}_XYZ.dat" --tol "$SYM_TOL" --vmin "$VW_MIN" --vmax "$VW_MAX") && OK=PASS || OK=FAIL
echo "ParaPlate centre strip $C: mirror_t mirror_s Vw_min Vw_max score = $R  $OK" > symcheck.txt
[[ $OK == FAIL ]] && touch .sym_warning || true
log "done ($R $OK)"
