#!/bin/bash
# =============================================================================
# Parallel Elmer / neBEM / ComponentParallelPlate strip-layout study: one entry point.
#
#   ./run.sh setup                            check tools, case table, test-build the samplers
#   ./run.sh elmer run    [ID ...]            Elmer production (top strips 1..centre + symmetry)
#   ./run.sh elmer refine [ID ...]            Elmer mesh check (centre strip, finer mesh)
#   ./run.sh nebem run    [ID ...]            neBEM production (symmetric element size + symmetry)
#   ./run.sh nebem refine [ID ...]            neBEM mesh check (centre strip, smaller elements)
#   ./run.sh paraplate run [ID ...]           ComponentParallelPlate (analytic, all strips, no mesh)
#   ./run.sh <method> complete [ID ...]       cases copied by hand into cases/<method>/<ID>/: rename,
#                                             find the solved maps (also in solve_e<size>/), mirror the
#                                             missing top strips, rotate the bottom strips, check
#   ./run.sh <method> import <dir> [ID ...]   the same, maps linked from <dir>/<ID>/ or <dir>/case_<ID>/
#   ./run.sh status                           what exists for each case and method
#   ./run.sh analyze                          common analysis -> results/{elmer,nebem,paraplate}
#   ./run.sh compare                          neBEM and ParaPlate vs Elmer -> results/compare
#   ./run.sh signals seedtest                 check that a fixed seed reproduces Garfield + Heed
#   ./run.sh signals <method> [paired|stat|both] [ID ...]
#                                             step3 events: paired = SIG_PAIRED_N events with the same seeds
#                                             for every method; stat = SIG_STAT_N events, no seed fixed
#   ./run.sh signals compare [ID ...]         event tables, paired + statistical comparison
#   ./run.sh clean <method> <ID ...>          delete cases/<method>/case_<ID>
#
# Settings: config.env (override inline, e.g. JOBS=2 ./run.sh nebem run V04). Cases: cases.csv.
# =============================================================================
set -euo pipefail
# numbers are written and read with a decimal point, whatever the system language (e.g. "2,8" in some locales)
export LC_NUMERIC=C
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cd "$ROOT"
source "$ROOT/config.env"
export CASES_FILE="$ROOT/${CASES_FILE#$ROOT/}" SYM_TOL VW_MIN VW_MAX
mkdir -p cases/elmer cases/nebem cases/paraplate results
declare -A PRE=([elmer]=Elmer [nebem]=neBEM [paraplate]=ParaPlate)

cases_list() { "$PYTHON" common/cases.py list "$@"; }    # "id n w g hEdge"

need() { command -v "$1" >/dev/null 2>&1 || { echo "MISSING: $1 ($2)"; return 1; }; }

cmd_setup() {
  local ok=1
  need "$PYTHON" "Python 3" || ok=0
  "$PYTHON" -c "import numpy, matplotlib" 2>/dev/null || { echo "MISSING: numpy, matplotlib (pip install --user numpy matplotlib)"; ok=0; }
  need g++ "C++17 compiler" || ok=0
  need root-config "ROOT: source <root>/bin/thisroot.sh" || ok=0
  [[ -n "$GARFIELD_INSTALL" && -d "$GARFIELD_INSTALL/include/Garfield" ]] \
    || { echo "MISSING: GARFIELD_INSTALL (set it in config.env; must contain include/Garfield and lib/libGarfield)"; ok=0; }
  need gmsh "Elmer side only" || echo "  (gmsh is needed only for './run.sh elmer run|refine')"
  need ElmerGrid "Elmer side only" || true
  need ElmerSolver "Elmer side only" || true
  "$PYTHON" common/cases.py table || ok=0
  [[ $ok == 1 ]] || { echo "Fix the items above, then rerun ./run.sh setup"; exit 1; }
  local T; T=$(mktemp -d)
  cp inputs/RPCGrid.hh "$T/"; "$PYTHON" common/cases.py patch inputs/RPCGeom.hh "$T/RPCGeom.hh" 3 2.8 0.2
  for s in nebem/step2_weighting.cc elmer/step2_weighting_elmer.cc paraplate/rpc_para.cc; do
    cp "$s" "$T/"
    g++ -O2 -std=c++17 "$T/$(basename "$s")" -o "$T/test" -I"$T" -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
        -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > "$T/build.log" 2>&1 \
      && echo "OK: $s builds" || { echo "FAILED: $s, see $T/build.log"; exit 1; }
  done
  rm -rf "$T"
  echo "Setup OK. Next: ./run.sh nebem complete   (hand-copied neBEM cases)   or   ./run.sh nebem run V01"
}

run_solver() {   # run_solver <elmer|nebem|paraplate> <prod|refine> [IDs]
  local s=$1 mode=$2; shift 2
  local lines; lines=$(cases_list "$@"); [[ -n "$lines" ]] || { echo "no matching cases"; exit 1; }
  echo "$s $mode: $(echo "$lines" | wc -l) case(s), JOBS=$JOBS. Logs: cases/$s/<ID>.$mode.log"
  echo "$lines" | sed "s/\$/ $mode/" | xargs -P "$JOBS" -L 1 bash -c \
    'bash "$0/$1/run_case.sh" "$2" "$3" "$4" "$5" "$6" "$7" > "$0/cases/$1/$2.$7.log" 2>&1 && echo "done   $1 $2 $7" || echo "FAILED $1 $2 $7 (see cases/$1/$2.$7.log)"' \
    "$ROOT" "$s"
  cmd_status "$@"
}

cmd_complete() {   # cmd_complete <method> [--source DIR] [IDs]
  local m=$1; shift
  "$PYTHON" common/complete_cases.py --method "$m" "$@"
}

cmd_import() {   # cmd_import <method> <dir> [IDs]
  local m=$1; local src=${2:?usage: ./run.sh $1 import <dir with <ID>/ or case_<ID>/> [IDs]}; shift 2
  src=$(cd "$src" && pwd)
  if [[ $m == elmer ]]; then   # record the production mesh before completing
    while read -r id n w g he; do
      local s="$src/case_$id"; [[ -d $s ]] || s="$src/$id"; [[ -d $s ]] || continue
      mkdir -p "cases/elmer/case_$id"
      [[ -f cases/elmer/case_$id/mesh_settings.txt ]] || echo "Elmer prod (imported from $s): HGAS_W=0.10 HGLASS=0.10 HPICK=0.30 HCENTRAL=0.05 HEDGE=$he HEND=0 PAD=8 ORDER=2 (rpc_strip_study_kit production env)" > "cases/elmer/case_$id/mesh_settings.txt"
    done < <(cases_list "$@")
  fi
  cmd_complete "$m" --source "$src" "$@"
}

cmd_status() {
  printf '%-4s %-3s %-6s %-6s | %-20s %-7s | %-28s %-14s | %-14s\n' ID N width gap "Elmer prod" refine "neBEM prod" "neBEM refine" "ParaPlate"
  while read -r id n w g he; do
    local c=$(( (n + 1) / 2 )) ep="-" er="-" np="-" nr="-" pp="-" d
    d=cases/elmer/case_$id
    if [[ -f $d/Elmer_weighting_top_strip${c}_XYZ.dat ]]; then
      ep="hEdge $he $(grep -q PASS $d/symcheck.txt 2>/dev/null && echo sym-ok || echo sym-?)"
      [[ -f $d/Elmer_weighting_bottom_strip1_XYZ.dat ]] && ep+=" all" || ep+=" half"
    fi
    [[ -f $d/refine/Elmer_weighting_top_strip${c}_XYZ.dat ]] && er="done" || true
    d=cases/nebem/case_$id
    if [[ -f $d/elem_selected.txt || -f $d/mesh_used.txt ]]; then
      np="RPC_ELEM $(cat $d/mesh_used.txt 2>/dev/null || cat $d/elem_selected.txt)$([[ -f $d/.sym_warning ]] && echo ' NOT-SYM' || true)"
      [[ -f $d/neBEM_weighting_bottom_strip1_XYZ.dat ]] && np+=" all" || np+=" half"
    elif [[ -d cases/nebem/$id ]]; then np="copied: ./run.sh nebem complete"; fi
    [[ -f $d/refine/elem_selected.txt || -f $d/refine/mesh_used.txt ]] && nr="RPC_ELEM $(cat $d/refine/mesh_used.txt 2>/dev/null || cat $d/refine/elem_selected.txt)" || true
    d=cases/paraplate/case_$id
    [[ -f $d/ParaPlate_weighting_bottom_strip1_XYZ.dat ]] && pp="all strips" || true
    printf '%-4s %-3s %-6.3f %-6.3f | %-20s %-7s | %-28s %-14s | %-14s\n' "$id" "$n" "$w" "$g" "$ep" "$er" "$np" "$nr" "$pp"
  done < <(cases_list)
  echo "('all' = top and bottom maps of every strip exist, as step3 needs; 'half' = run '<method> complete')"
}

cmd_analyze() {
  local m dm
  for m in elmer nebem paraplate; do
    ls cases/$m/case_*/RPCGeom.hh >/dev/null 2>&1 || continue
    dm=$DRIFT_MAP_ELMER; [[ $m == nebem && -n "$DRIFT_MAP_NEBEM" ]] && dm=$DRIFT_MAP_NEBEM
    [[ $m == paraplate ]] && dm=${DRIFT_MAP_PARAPLATE:-$DRIFT_MAP_ELMER}
    "$PYTHON" common/analyze_cases.py --cases cases/$m --prefix "${PRE[$m]}" --out results/$m \
        ${dm:+--drift "$dm"} ${ALPHA_PROXY:+--alpha $ALPHA_PROXY} || true
  done
}

cmd_compare() { "$PYTHON" common/compare_solvers.py --root "$ROOT"; }

case "${1:-help}" in
  setup)   cmd_setup ;;
  elmer|nebem|paraplate)
    s=$1; a=${2:-}; shift 2 || true
    case "$a" in
      run)      run_solver "$s" prod "$@" ;;
      refine)   [[ $s != paraplate ]] || { echo "paraplate has no mesh: no refine step"; exit 1; }; run_solver "$s" refine "$@" ;;
      complete) cmd_complete "$s" "$@"; cmd_status ;;
      import)   cmd_import "$s" "$@"; cmd_status ;;
      *) echo "usage: ./run.sh $s run|refine|complete|import [...]"; exit 1 ;;
    esac ;;
  status)  cmd_status ;;
  analyze) cmd_analyze ;;
  compare) cmd_compare ;;
  signals) shift; bash signals/run_signals.sh "$@" ;;
  clean)   s=${2:?method}; shift 2; for id in "$@"; do rm -rf "cases/$s/case_$id" cases/$s/$id.*.log; echo "removed cases/$s/case_$id"; done ;;
  *) sed -n '2,27p' "$0" | sed 's/^# \{0,1\}//' ;;
esac
