#!/bin/bash
# neBEM, ONE case:  nebem/run_case.sh <id> <n> <width> <gap> <hEdge-unused> [prod|refine]
#
#   prod   : element size = first size in N_ELEM_LIST whose centre-strip map passes the
#            symmetry check; top strips 1..centre at that size, the rest by symmetry
#            -> cases/nebem/case_<id>/neBEM_weighting_{top,bottom}_strip<k>_XYZ.dat
#   refine : mesh check, centre strip only, first passing size in N_REFINE_LIST
#            -> cases/nebem/case_<id>/refine/neBEM_weighting_top_strip<c>_XYZ.dat
#
# Same structure as elmer/run_case.sh. Stages leave .done_* markers; rerunning skips them.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$ROOT/config.env"
ID=${1:?id}; N=${2:?n}; W=${3:?width}; G=${4:?gap}; MODE=${6:-prod}
C=$(( (N + 1) / 2 ))
CASE="$ROOT/cases/nebem/case_$ID"
D="$CASE"; LIST="$N_ELEM_LIST"
[[ "$MODE" == refine ]] && { D="$CASE/refine"; LIST="$N_REFINE_LIST"; }
export PERF_LOG="$ROOT/cases/nebem/perf_log.csv" RPC_THREADS="$N_THREADS"
# optional per-run element limits (RPC_NMIN/RPC_NMAX); their solves go to solve_e<size>_n<min>-<max>/
NT=""
if [[ -n "$RPC_NMIN" && -n "$RPC_NMAX" ]]; then export RPC_NMIN RPC_NMAX; NT="_n${RPC_NMIN}-${RPC_NMAX}"; else unset RPC_NMIN RPC_NMAX; fi
EMAP="$ROOT/cases/elmer/case_$ID/Elmer_weighting_top_strip${C}_XYZ.dat"   # Elmer reference, if solved
[[ -n "$RPC_GAS_FILE" ]] && export RPC_GAS_FILE || unset RPC_GAS_FILE
mkdir -p "$D"; cd "$D"
log() { echo "[$(date '+%F %T')] nebem $ID $MODE: $*"; }
: "${GARFIELD_INSTALL:?set GARFIELD_INSTALL in config.env}"
command -v root-config >/dev/null || { log "root-config not found: source ROOT first"; exit 1; }

# ---- 1. inputs: solver + headers for this layout --------------------------------------------
if [[ ! -f .done_inputs ]]; then
  cp "$ROOT/nebem/step2_weighting.cc" "$ROOT/common/symmetrize_maps.py" .
  cp "$ROOT/inputs/RPCGrid.hh" RPCGrid.hh
  "$PYTHON" "$ROOT/common/cases.py" patch "$ROOT/inputs/RPCGeom.hh" RPCGeom.hh "$N" "$W" "$G"
  touch .done_inputs
fi

# ---- 2. compile for this header (same build line as the Elmer sampler) ---------------------------
if [[ ! -x step2 ]]; then
  g++ -O2 -std=c++17 step2_weighting.cc -o step2 -I. -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
      -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > build.log 2>&1 \
      || { log "build failed, see $D/build.log"; exit 1; }
fi

solve() {   # solve <elem> <strip> in solve_e<elem>/
  local e=$1 k=$2 sd="solve_e$1$NT"; mkdir -p "$sd"
  if [[ ! -f "$sd/.done_strip_$k" ]]; then
    log "neBEM top strip $k, RPC_ELEM $e${NT:+ (elements per edge ${RPC_NMIN}-${RPC_NMAX})}, threads $N_THREADS"
    ( cd "$sd" && RPC_ELEM="$e" bash "$ROOT/common/timed.sh" "nebem_${ID}_${MODE}_e${e}_top$k" ../step2 top "$k" > "step2_top$k.log" 2>&1 ) \
      || { log "neBEM failed, see $D/$sd/step2_top$k.log"; return 1; }
    touch "$sd/.done_strip_$k"
  fi
}

# ---- 3. element size: centre strip, first size that passes the common symmetry check --------------
SEL=elem_selected.txt; [[ -n "$NT" ]] && SEL="elem_selected$NT.txt"
if [[ ! -f $SEL ]]; then
  best=""; bestScore=""; ok=0; touch symcheck.txt; rm -f .sym_warning
  for e in $LIST; do
    solve "$e" "$C"
    if res=$("$PYTHON" "$ROOT/common/symcheck.py" "solve_e$e$NT/neBEM_weighting_top_strip${C}_XYZ.dat" \
               --tol "$SYM_TOL" --vmin "$VW_MIN" --vmax "$VW_MAX"); then ok=1; else ok=0; fi
    # comparison with Elmer (informational; a pass condition only if NEBEM_ELMER_TOL [%] is set)
    eres="no Elmer map"
    if [[ -f "$EMAP" ]]; then
      if eres=$("$PYTHON" "$ROOT/common/elmer_check.py" "solve_e$e$NT/neBEM_weighting_top_strip${C}_XYZ.dat" "$EMAP" "$W" "$G" \
                 ${NEBEM_ELMER_TOL:+--tol "$NEBEM_ELMER_TOL"}); then :; else [[ -n "${NEBEM_ELMER_TOL:-}" ]] && ok=0; fi
    fi
    echo "neBEM $MODE RPC_ELEM $e$NT centre strip $C: mirror_t mirror_s Vw_min Vw_max score = $res | vs Elmer dW centre edge gap [%] rms = $eres  $([[ $ok == 1 ]] && echo PASS || echo FAIL)" >> symcheck.txt
    log "RPC_ELEM $e$NT: $res | vs Elmer $eres $([[ $ok == 1 ]] && echo PASS || echo fail)"
    score=$(echo "$res" | awk '{print $5}')
    if [[ -z "$bestScore" ]] || awk "BEGIN{exit !($score < $bestScore)}"; then best=$e; bestScore=$score; fi
    [[ $ok == 1 ]] && { best=$e; break; }
  done
  [[ $ok == 1 ]] || { log "WARNING: no size passed; using the least asymmetric one ($best)"; touch .sym_warning; }
  echo "$best" > $SEL
fi
E=$(cat $SEL)
echo "$E$NT" > mesh_used.txt   # what ./run.sh status shows
echo "neBEM $MODE: RPC_ELEM=$E${NT:+ RPC_NMIN=$RPC_NMIN RPC_NMAX=$RPC_NMAX}$([[ -f .sym_warning ]] && echo ' (no size passed the checks)')" > mesh_settings.txt

# ---- 4. remaining independent strips at that size -------------------------------------------------
if [[ "$MODE" == refine ]]; then KS=$C; else KS=$(seq 1 "$C"); fi
for K in $KS; do
  solve "$E" "$K"
  ln -sf "solve_e$E$NT/neBEM_weighting_top_strip${K}_XYZ.dat" "neBEM_weighting_top_strip${K}_XYZ.dat"
done

# ---- 5. symmetry: missing top strips (mirror) and the bottom plane (rotation) -------------------
if [[ "$MODE" == prod && "$(cat .done_sym 2>/dev/null)" != "$E$NT" ]]; then   # redone if the mesh changed
  "$PYTHON" symmetrize_maps.py --dir . --prefix neBEM --n "$N" --force > symmetrize.log 2>&1
  echo "$E$NT" > .done_sym
  # every solved strip against Elmer (the selection above only checks the centre strip)
  if [[ -d "$ROOT/cases/elmer/case_$ID" ]]; then
    for ((K = 1; K <= C; K++)); do
      ef="$ROOT/cases/elmer/case_$ID/Elmer_weighting_top_strip${K}_XYZ.dat"
      [[ -f "$ef" ]] && echo "neBEM $MODE $E$NT top strip $K vs Elmer: $("$PYTHON" "$ROOT/common/elmer_check.py" "solve_e$E$NT/neBEM_weighting_top_strip${K}_XYZ.dat" "$ef" "$W" "$G" --maponly)" >> symcheck.txt
    done
  fi
fi
log "done (RPC_ELEM $E$NT)"
