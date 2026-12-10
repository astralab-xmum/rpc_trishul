#!/bin/bash
# =====================================================================================================
# Systematic neBEM study with a conforming ("aligned") geometry and no honeycomb
#
# Why: neBEM cuts every pair of touching coplanar faces into common pieces and then meshes each piece on
# its own. With the original tiling the faces on the two sides of the 20 um graphite layer (glass cut at
# the spacer lines, mylar cut at the strip edges) get different element grids, and the honeycomb faces
# contain the strip faces (faces with holes: TraceOverlap warnings). alignedTiling = true builds every
# layer from one grid of cells, so all touching faces are identical and all stacked faces share one
# element grid. The physical geometry is unchanged (checked by audit/same_geometry.py).
#
# Nothing existing is overwritten: solves go to cases/nebem_v2/<variant>/case_<ID>/solve_e<e>/,
# production maps to cases/nebem2/case_<ID>/ (a fourth "method" for the signal scripts).
#
#   bash nebem/run_v2.sh audit                 geometry audit of all layouts (no Garfield needed, ~1 min)
#   bash nebem/run_v2.sh diag                  3 test solves (~1.5 h): V04 e=0.30 and V02 e=0.275 aligned,
#                                              V04 e=0.30 aligned WITH honeycomb
#   bash nebem/run_v2.sh conv  [IDs]           neBEM's own meshing (target size e), centre strip, sizes V2_E_LIST
#   bash nebem/run_v2.sh ladder [IDs]          SYSTEMATIC convergence: uniform mesh, all in-plane elements <= h (one element
#                                              per cell of the aligned grid), h = w/m (m elements across the strip),
#                                              centre strip, per-layout lists H_OF below (V2_H_LIST overrides), ~26 h
#   bash nebem/run_v2.sh fine  [IDs]           finer sizes V2_E_FINE, only where the predicted memory fits
#   bash nebem/run_v2.sh prod  [IDs]           all independent strips at the production size -> cases/nebem2/
#   bash nebem/run_v2.sh signals [IDs]         paired-seed events with the v2 maps (same seeds as the other solvers)
#   bash nebem/run_v2.sh compare [IDs]         paired comparison -> results/compare/signals_nebem2/,
#                                              average signals -> results/avg_signals_nebem2/
#   bash nebem/run_v2.sh summary               table of every solve -> cases/nebem_v2/summary.txt
#   bash nebem/run_v2.sh recompute             re-evaluate every finished solve (metrics, warnings) -> solves.csv
#   bash nebem/run_v2.sh drift [h ...]         drift field, aligned uniform mesh (default h = 0.50 ... 0.24)
#   bash nebem/run_v2.sh all   [IDs]           audit diag conv prod  (then signals, compare)
#
# Every step skips work that is already done, so any command can be stopped and rerun.
# Settings (environment): V2_IDS, V2_E_LIST, V2_E_FINE, V2_H_LIST, V2_PROD_E, V2_PROD_EMIN, V2_MEM_FRAC, V2_NO_MEMGUARD,
# V2_FORCE, N_THREADS.
# Log: cases/nebem_v2/run.log (everything is appended; nothing needs to be redirected).
# =====================================================================================================
set -uo pipefail
export LC_ALL=C   # decimal point in all printed numbers (the shell locale may use a comma)
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$ROOT"; source "$ROOT/config.env"
if ! command -v root-config >/dev/null; then
  for f in "$HOME/Products/root/root_install/bin/thisroot.sh" "$HOME/Products/root/bin/thisroot.sh"; do
    [[ -f "$f" ]] && { set +u; source "$f"; set -u; break; }
  done
fi
GARFIELD_INSTALL=${GARFIELD_INSTALL:-$HOME/Products/garfieldpp/install}
[[ -f "$GARFIELD_INSTALL/share/Garfield/setupGarfield.sh" ]] && { set +u; source "$GARFIELD_INSTALL/share/Garfield/setupGarfield.sh"; set -u; }
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"

V2=$ROOT/cases/nebem_v2; mkdir -p "$V2"
LOG=$V2/run.log; CSV=$V2/solves.csv
IDS_DEFAULT=${V2_IDS:-"V01 V02 V04 V06 V07 V08"}
E_LIST=${V2_E_LIST:-"0.35 0.325 0.30 0.275 0.25"}
E_FINE=${V2_E_FINE:-"0.20"}
# Uniform-mesh ladders: h = w / m, i.e. exactly m elements across the strip (m in brackets), coarse to fine.
# Predicted elements / memory of the finest step: V01 22k / 15 GB, V02 25k / 19 GB, V04 27k / 23 GB,
# V06 30k / 27 GB (skipped by the memory guard unless > 32 GB are free), V07 26k / 21 GB, V08 27k / 23 GB.
declare -A H_OF=(
  [V01]="0.560000 0.466667 0.400000 0.350000 0.280000 0.233333"   # m = 5 6 7 8 10 12
  [V02]="0.520000 0.433333 0.371429 0.325000 0.260000 0.216667"   # m = 5 6 7 8 10 12
  [V04]="0.533333 0.400000 0.320000 0.266667 0.228571 0.200000"   # m = 3 4 5 6 7 8
  [V06]="0.500000 0.333333 0.250000 0.200000"                     # m = 2 3 4 5
  [V07]="0.700000 0.350000 0.233333"                              # m = 1 2 3
  [V08]="0.800000 0.400000 0.266667 0.200000"                     # m = 1 2 3 4
)
PROD_EMIN=${V2_PROD_EMIN:-0.25}          # production size: finest stable size >= this (unless V2_PROD_E is set)
MEM_FRAC=${V2_MEM_FRAC:-0.85}            # run a solve only if its predicted memory < MEM_FRAC * MemAvailable
THREADS=${N_THREADS:-4}
PHASE=${1:-help}; shift || true
IDS=${*:-$IDS_DEFAULT}

say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG" >&2; }
HEADER="variant,id,e,strip,elements,wall_s,maxrss_kB,overlap_fail,edge_touch,L2,Linf,band,d_centre,d_edge,d_gap,vmin,vmax,vmaxE,mirror,class,ref"
[[ -f "$CSV" ]] || echo "$HEADER" > "$CSV"

layout() {   # layout <ID> -> "n w g"
  "$PYTHON" "$ROOT/common/cases.py" list "$1" | awk '{print $2, $3, $4}'
}

need_garfield() {
  command -v root-config >/dev/null || { say "ROOT not found: source thisroot.sh"; exit 1; }
  [[ -d "$GARFIELD_INSTALL/include/Garfield" ]] || { say "Garfield++ not found in $GARFIELD_INSTALL"; exit 1; }
  grep -q "constexpr bool alignedTiling" "$ROOT/inputs/RPCGeom.hh" || { say "inputs/RPCGeom.hh has no alignedTiling switch (copy the v2 header)"; exit 1; }
  return 0
}

# build <variant> <ID> : compile step2 for one layout and geometry variant; prints the case dir
build() {
  local v=$1 id=$2 d="$V2/$1/case_$2" n w g
  read -r n w g <<< "$(layout "$id")"
  [[ -n "$n" ]] || { say "unknown layout $id"; return 1; }
  mkdir -p "$d"
  if [[ ! -x "$d/step2" ]]; then
    cp "$ROOT/nebem/step2_weighting.cc" "$d/"; cp "$ROOT/inputs/RPCGrid.hh" "$d/"
    "$PYTHON" "$ROOT/common/cases.py" patch "$ROOT/inputs/RPCGeom.hh" "$d/RPCGeom.hh" "$n" "$w" "$g" || return 1
    case $v in *nohc*) sed -i 's/constexpr bool weightingIncludeHoneycomb *= *true;/constexpr bool weightingIncludeHoneycomb = false;/' "$d/RPCGeom.hh" ;; esac
    case $v in aligned*) sed -i 's/constexpr bool alignedTiling *= *false;/constexpr bool alignedTiling = true;/' "$d/RPCGeom.hh" ;; esac
    # *_cell variants need the RPC_CELL option of the header
    case $v in *_cell) grep -q 'getenv("RPC_CELL")' "$d/RPCGeom.hh" || { say "inputs/RPCGeom.hh has no RPC_CELL option"; return 1; } ;; esac
    # the switches must really be set as the variant name says
    local hc=true al=false; [[ $v == *nohc* ]] && hc=false; [[ $v == aligned* ]] && al=true
    grep -q "weightingIncludeHoneycomb = $hc;" "$d/RPCGeom.hh" && grep -q "alignedTiling = $al;" "$d/RPCGeom.hh" \
      || { say "switches not set in $d/RPCGeom.hh"; return 1; }
    g++ -O2 -std=c++17 "$d/step2_weighting.cc" -o "$d/step2" -I"$d" -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
        -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > "$d/build.log" 2>&1 \
      || { say "build failed: $d/build.log"; return 1; }
  fi
  echo "$d"
}

secs() { awk -F: '{ if (NF == 3) print $1 * 3600 + $2 * 60 + $3; else print $1 * 60 + $2 }' <<< "$1"; }

# predicted memory (kB) of a solve at size e from the finest finished solve of the same variant and layout
predict_kb() {   # predict_kb <variant> <ID> <e>
  awk -F, -v v="$1" -v id="$2" -v e="$3" 'NR > 1 && $1 == v && $2 == id && $7 > 0 && ($3 < best || best == "") { best = $3; kb = $7 }
      END { if (best == "") print 0; else printf "%.0f\n", kb * (best / e) ^ 4.1 }' "$CSV"
}
mem_avail_kb() { awk '/MemAvailable/ {print $2}' /proc/meminfo; }

# solve <variant> <ID> <e> <strip>  (strip 1-based, top plane); appends one line to solves.csv
solve() {
  local v=$1 id=$2 e=$3 k=$4 d n w g C sd map
  d=$(build "$v" "$id") || return 1
  read -r n w g <<< "$(layout "$id")"; C=$(( (n + 1) / 2 ))
  sd="$d/solve_e$e"; map="$sd/neBEM_weighting_top_strip${k}_XYZ.dat"
  mkdir -p "$sd"
  if [[ ! -f "$sd/.done_strip_$k" ]]; then
    local pred avail; pred=$(predict_kb "$v" "$id" "$e"); avail=$(mem_avail_kb)
    # V2_NO_MEMGUARD=1: run anyway (the h^-4.1 prediction overestimates on the uniform ladders; check the
    # element count with audit/count_elements.py: memory ~ 33 bytes x N^2)
    if [[ -z "${V2_NO_MEMGUARD:-}" ]] && (( pred > 0 )) && awk "BEGIN{exit !($pred > $MEM_FRAC * $avail)}"; then
      say "SKIP $v $id e=$e strip $k: predicted $((pred / 1048576)) GB > ${MEM_FRAC} x available $((avail / 1048576)) GB"
      return 2
    fi
    local pm=""; (( pred > 0 )) && pm=", predicted $((pred / 1048576)) GB"
    say "solve $v $id e=$e top strip $k (threads $THREADS$pm)"
    local cell=0; [[ $v == *_cell ]] && cell=$e     # uniform mesh: cells <= h and neBEM target size h
    ( cd "$sd" && /usr/bin/time -v env RPC_ELEM="$e" RPC_CELL="$cell" RPC_THREADS="$THREADS" "$d/step2" top "$k" \
        > "step2_top$k.log" 2> "time_top$k.log" )
    if [[ ! -s "$map" ]]; then say "  FAILED (no map): $sd/step2_top$k.log"; return 1; fi
    touch "$sd/.done_strip_$k"
  fi
  # one line per (variant, id, e, strip) in the table
  grep -q "^$v,$id,$e,$k," "$CSV" && return 0
  record "$v" "$id" "$e" "$k"
}

# record <variant> <ID> <e> <strip>: evaluate one finished solve and append it to solves.csv
record() {
  local v=$1 id=$2 e=$3 k=$4 n w g sd map nel ovl edg wall rss met emap ref
  read -r n w g <<< "$(layout "$id")"
  sd="$V2/$v/case_$id/solve_e$e"; map="$sd/neBEM_weighting_top_strip${k}_XYZ.dat"
  [[ -s "$map" ]] || return 1
  nel=$(grep -o "Final number of elements: [0-9]*" "$sd/step2_top$k.log" | tail -1 | awk '{print $NF}')
  [[ -n "$nel" ]] || nel=$(grep -oi "number of elements[^0-9]*[0-9]*" "$sd/step2_top$k.log" | tail -1 | grep -o "[0-9]*$")
  # Garfield writes warnings to stderr, i.e. to time_top<k>.log. "Both 2+ and 2- return on 1" is printed
  # for pieces that only share an edge (nothing to store); every other TraceOverlap message is a failure.
  edg=$(cat "$sd/step2_top$k.log" "$sd/time_top$k.log" | grep -c "Both 2+ and 2- return on 1" || true)
  ovl=$(cat "$sd/step2_top$k.log" "$sd/time_top$k.log" | grep "TraceOverlap\|EliminateOverlaps" | grep -vc "Both 2+ and 2- return on 1" || true)
  wall=$(secs "$(grep "Elapsed (wall" "$sd/time_top$k.log" | awk '{print $NF}')")
  rss=$(grep "Maximum resident" "$sd/time_top$k.log" | awk '{print $NF}')
  # reference: refined Elmer (centre strip), else production Elmer
  emap="$ROOT/cases/elmer/case_$id/refine/Elmer_weighting_top_strip${k}_XYZ.dat"; ref=refined
  [[ -f "$emap" ]] || { emap="$ROOT/cases/elmer/case_$id/Elmer_weighting_top_strip${k}_XYZ.dat"; ref=production; }
  if [[ -f "$emap" ]]; then
    met=$("$PYTHON" "$ROOT/common/nebem_metrics.py" "$map" "$emap" "$n" "$w" "$g" "$k" 2>/dev/null || echo "class=metrics-failed")
  else
    met="class=no-elmer-map"; ref=none
  fi
  val() { sed -n "s/.*\b$1=\([^ ]*\).*/\1/p" <<< "$met"; }
  echo "$v,$id,$e,$k,${nel:-},${wall:-},${rss:-},$ovl,$edg,$(val L2),$(val Linf),$(val band),$(val d_centre),$(val d_edge),$(val d_gap),$(val vmin),$(val vmax),$(val vmaxE),$(val mirror),$(val class),$ref" >> "$CSV"
  say "  $v $id e=$e strip $k: elements ${nel:-?}, $(( ${wall%.*} / 60 )) min, $(( ${rss:-0} / 1048576 )) GB, overlap failures $ovl (edge-only $edg), ref $ref | $met"
}

phase_audit() {
  local out="$V2/audit.txt"; : > "$out"
  for id in $IDS; do
    read -r n w g <<< "$(layout "$id")"
    for e in 0.30 0.25; do
      bash "$ROOT/audit/run_audit.sh" "$id" "$n" "$w" "$g" "$e" orig_hc orig_nohc aligned_nohc aligned_hc >> "$out" 2>&1
    done
  done
  say "audit -> $out"; grep -E "^==|contacts" "$out" | paste - - | awk '{$1=$1; print}' | cut -c1-160
}

phase_diag() {
  need_garfield
  solve aligned_nohc V04 0.30 3
  solve aligned_nohc V02 0.275 2
  solve aligned_hc   V04 0.30 3
  say "diag done: compare with the earlier nohc runs (cases/nebem_nohc/summary.txt):"
  grep -E "^aligned_(nohc|hc),V0[24]," "$CSV" | tee -a "$LOG"
}

phase_conv() {
  need_garfield
  for id in $IDS; do
    read -r n w g <<< "$(layout "$id")"; C=$(( (n + 1) / 2 ))
    for e in $E_LIST; do solve aligned_nohc "$id" "$e" "$C"; done
  done
}

phase_ladder() {
  need_garfield
  for id in $IDS; do
    read -r n w g <<< "$(layout "$id")"; C=$(( (n + 1) / 2 ))
    for h in ${V2_H_LIST:-${H_OF[$id]:-}}; do solve aligned_nohc_cell "$id" "$h" "$C"; [[ $? == 1 ]] && break; done
  done
}

phase_fine() {
  need_garfield
  for id in $IDS; do
    read -r n w g <<< "$(layout "$id")"; C=$(( (n + 1) / 2 ))
    for e in $E_FINE; do solve aligned_nohc "$id" "$e" "$C" || break; done
  done
}

# Production: uniform mesh (aligned_nohc_cell), one size per layout, chosen from the ladder by a fixed rule
# (cases/nebem_v2/ladder_analysis.txt, errors against refined Elmer):
#   1. the cheapest mesh with an rms error of dVw on the glass surfaces <= 0.5 % of the plateau;
#   2. if no mesh reaches it, the plateau mesh: the coarsest one after which a further refinement changes the
#      error by < 0.05 percentage points (V06: 0.05 cm sliver at the strip edge; V07: surface ripple).
PROD_VARIANT=${V2_PROD_VARIANT:-aligned_nohc_cell}
declare -A P_OF=(
  [V01]=0.280000   # rule 1: 15k elements, 42 min/strip, 7 GB: 0.40 % (surface), 0.15 % (mid-gap)
  [V02]=0.216667   # rule 1: 25k, 170 min, 18 GB: 0.29 / 0.10 %  (h = 0.26: 0.66 %, 2 elements in the gap)
  [V04]=0.266667   # rule 1: 16k, 51 min, 8 GB: 0.45 / 0.12 %
  [V06]=0.333333   # rule 2: 17k, 58 min, 9 GB: 0.87 / 0.27 %  (h = 0.25: 0.87 %)
  [V07]=0.233334   # rule 2: 20k, 84 min, 12 GB: 0.61 / 0.09 %  (h = 0.2333 with 4 elements: 0.61 %)
  [V08]=0.200000   # rule 1: 27k, 232 min, 22 GB: 0.35 / 0.20 %
)

prod_size() {   # production size of a layout: V2_PROD_E, else P_OF
  local id=$1
  [[ -n "${V2_PROD_E:-}" ]] && { echo "$V2_PROD_E"; return; }
  echo "${P_OF[$id]:-}"
}

phase_prod() {
  need_garfield
  local v=$PROD_VARIANT
  for id in $IDS; do
    read -r n w g <<< "$(layout "$id")"; C=$(( (n + 1) / 2 ))
    local E; E=$(prod_size "$id")
    [[ -n "$E" ]] || { say "prod $id: no production size (set V2_PROD_E)"; continue; }
    say "prod $id: $v, size $E, top strips 1..$C (the centre strip is reused from the ladder)"
    local ok=1
    for ((k = 1; k <= C; k++)); do solve "$v" "$id" "$E" "$k" || ok=0; done
    (( ok )) || { say "prod $id: a strip failed, maps not assembled"; continue; }
    # every strip must pass the bounds (and, for the centre strip, the mirror) test
    local bad; bad=$(awk -F, -v v="$v" -v id="$id" -v e="$E" '$1 == v && $2 == id && $3 == e && $20 == "broken" {printf "%s ", $4}' "$CSV")
    if [[ -n "$bad" && -z "${V2_FORCE:-}" ]]; then
      say "prod $id: strip(s) $bad broken at e=$E; maps not assembled (another size: V2_PROD_E=<e>; keep anyway: V2_FORCE=1)"; continue
    fi
    local src="$V2/$v/case_$id" dst="$ROOT/cases/nebem2/case_$id"
    mkdir -p "$dst"; cp "$src/RPCGeom.hh" "$src/RPCGrid.hh" "$dst/"
    for ((k = 1; k <= C; k++)); do ln -sf "$src/solve_e$E/neBEM_weighting_top_strip${k}_XYZ.dat" "$dst/neBEM_weighting_top_strip${k}_XYZ.dat"; done
    if [[ "$(cat "$dst/.done_sym" 2>/dev/null)" != "$v $E" ]]; then
      "$PYTHON" "$ROOT/common/symmetrize_maps.py" --dir "$dst" --prefix neBEM --n "$n" --force > "$dst/symmetrize.log" 2>&1 \
        || { say "prod $id: symmetrize failed ($dst/symmetrize.log)"; continue; }
      echo "$v $E" > "$dst/.done_sym"
    fi
    echo "$v RPC_ELEM=$E RPC_CELL=$([[ $v == *_cell ]] && echo "$E" || echo 0) (nebem/run_v2.sh)" > "$dst/mesh_used.txt"
    say "prod $id: maps in $dst"
  done
}

phase_signals() {
  bash "$ROOT/signals/run_signals.sh" nebem2 paired $IDS 2>&1 | tee -a "$LOG"
}

phase_compare() {
  NEBEM_SIG_DIR=nebem2 bash "$ROOT/signals/run_signals.sh" compare $IDS 2>&1 | tail -5 | tee -a "$LOG"
  NEBEM_SIG_DIR=nebem2 "$PYTHON" "$ROOT/common/avg_signals.py" $IDS 2>&1 | tail -3 | tee -a "$LOG"
}

phase_recompute() {
  # rebuild solves.csv from the solve folders (current metric definitions and warning counts)
  [[ -f "$CSV" ]] && mv "$CSV" "$CSV.$(date +%Y%m%d_%H%M%S)"
  echo "$HEADER" > "$CSV"
  local f sd v id e k
  while IFS= read -r -d '' f; do
    sd=$(dirname "$f"); k=$(basename "$f" .log); k=${k#step2_top}
    e=$(basename "$sd"); e=${e#solve_e}
    id=$(basename "$(dirname "$sd")"); id=${id#case_}
    v=$(basename "$(dirname "$(dirname "$sd")")")
    record "$v" "$id" "$e" "$k" && say "  recomputed $v $id e=$e strip $k"
  done < <(find "$V2" -path "*/solve_e*/step2_top*.log" -print0 | sort -z)
  phase_summary > /dev/null
}

# drift field with the aligned geometry (layout-independent physics; built with layout V04)
phase_drift() {
  need_garfield
  local list=${*:-"0.50 0.42 0.36 0.31 0.27 0.24"} id=V04 v=aligned_nohc_cell d n w g e sd
  d="$V2/drift/$v"; mkdir -p "$d"
  read -r n w g <<< "$(layout "$id")"
  if [[ ! -x "$d/step1" ]]; then
    cp "$ROOT/nebem/step1_drift.cc" "$ROOT/inputs/RPCGrid.hh" "$d/"
    "$PYTHON" "$ROOT/common/cases.py" patch "$ROOT/inputs/RPCGeom.hh" "$d/RPCGeom.hh" "$n" "$w" "$g" || return 1
    sed -i 's/constexpr bool alignedTiling *= *false;/constexpr bool alignedTiling = true;/' "$d/RPCGeom.hh"
    grep -q "alignedTiling = true;" "$d/RPCGeom.hh" || { say "drift: switch not set"; return 1; }
    g++ -O2 -std=c++17 "$d/step1_drift.cc" -o "$d/step1" -I"$d" -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
        -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > "$d/build.log" 2>&1 \
      || { say "drift build failed: $d/build.log"; return 1; }
  fi
  for e in $list; do
    sd="$d/solve_e$e"; mkdir -p "$sd"
    [[ -s "$sd/neBEM_drift_field_XYZ.dat" && -f "$sd/.done" ]] && continue
    say "drift $v e=$e (threads $THREADS)"
    ( cd "$sd" && /usr/bin/time -v env RPC_ELEM="$e" RPC_CELL="$e" RPC_THREADS="$THREADS" "$d/step1" > step1.log 2> time.log )
    if [[ -s "$sd/neBEM_drift_field_XYZ.dat" ]]; then
      touch "$sd/.done"
      say "  drift e=$e: $(grep -o "Final number of elements: [0-9]*" "$sd/step1.log" | tail -1), $(grep "difference" "$sd/step1.log" | head -1 | xargs), $(grep "Elapsed (wall" "$sd/time.log" | awk '{print $NF}'), $(( $(grep "Maximum resident" "$sd/time.log" | awk '{print $NF}') / 1048576 )) GB"
    else
      say "  drift e=$e FAILED: $sd/step1.log"
    fi
  done
}

phase_summary() {
  local out="$V2/summary.txt"
  {
    echo "# neBEM v2 study: every solve (centre strip unless noted); errors in % vs refined Elmer (ref column)"
    printf "%-13s %-4s %-6s %-2s %7s %7s %6s %4s %5s %7s %7s %10s %7s %7s %10s  %-8s %s\n" variant id e k elements min GB ovl edge L2 Linf vmin vmax vmaxE mirror class ref
    tail -n +2 "$CSV" | sort -t, -k1,1 -k2,2 -k3,3r -k4,4n | awk -F, '{printf "%-13s %-4s %-6s %-2s %7s %7.1f %6.1f %4s %5s %7s %7s %10s %7s %7s %10s  %-8s %s\n",
        $1, $2, $3, $4, $5, $6 / 60, $7 / 1048576, $8, $9, $10, $11, $16, $17, $18, $19, $20, $21}'
  } > "$out"
  cat "$out"
}

case $PHASE in
  audit) phase_audit ;;
  diag) phase_diag ;;
  conv) phase_conv ;;
  fine) phase_fine ;;
  ladder) phase_ladder ;;
  prod) phase_prod ;;
  signals) phase_signals ;;
  compare) phase_compare ;;
  summary) phase_summary ;;
  recompute) phase_recompute ;;
  drift) phase_drift "$@" ;;
  all) phase_audit; phase_diag; phase_conv; phase_prod; phase_summary ;;
  *) sed -n 2,30p "$0"; exit 1 ;;
esac
