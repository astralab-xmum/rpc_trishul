#!/bin/bash
# =====================================================================================================
# Elmer mesh-convergence ladder (3D), centre top strip: discretisation error of the reference.
#
# Every mesh size of the production mesh is scaled by one factor s (gas, glass, pickup region, central
# spacer, strip-edge and strip-end bands), so the levels are geometrically similar meshes:
#   hGas = 0.10 s, hEdge = hEnd = 0.07 s, hGlass = 0.10 s, hPick = 0.30 s, hCentral = 0.05 s, order 2,
#   CG + ILU(0) to a relative residual of 1e-9 (as the refined runs).
# Default s = 1.4 1.0 0.7 0.5 (coarse, production-like, refined-like, finest).
#
#   bash elmer/run_ladder.sh [IDs]            default IDs: V01 V04 V07
#   -> cases/elmer_ladder/case_<ID>/s<s>/Elmer_weighting_top_strip<c>_XYZ.dat
#   -> ladder.csv: per level the wall time and peak memory of every phase, measured separately with
#      /usr/bin/time: gmsh (mesh), ElmerGrid (conversion), ElmerSolver (one strip), Garfield export (sampling
#      on the common grid), plus nodes, tetrahedra and CG iterations. A full production map set needs one mesh
#      and conversion plus one solve and one export per independent strip.
#   ELADDER_OUT=<dir> writes to another folder (e.g. a clean, timed rerun while nothing else is running).
#
# Runs alongside the neBEM production: before each level it waits until enough memory is free
# (needed GB per level: ELADDER_NEED, default "1.4:4 1.0:7 0.7:14 0.5:26"), polling every 5 min.
# A level that fails (e.g. gmsh or Elmer out of memory) is logged and the next layout continues.
# Every finished step leaves a .done_* marker; rerunning skips it.
# =====================================================================================================
set -uo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
source "$ROOT/config.env"
export LC_ALL=C
if ! command -v root-config >/dev/null; then
  for f in "$HOME/Products/root/root_install/bin/thisroot.sh" "$HOME/Products/root/bin/thisroot.sh"; do
    [[ -f "$f" ]] && { set +u; source "$f"; set -u; break; }
  done
fi
GARFIELD_INSTALL=${GARFIELD_INSTALL:-$HOME/Products/garfieldpp/install}
export LD_LIBRARY_PATH="$GARFIELD_INSTALL/lib:${LD_LIBRARY_PATH:-}"

IDS=${*:-"V01 V04 V07"}
SCALES=${ELADDER_S:-"1.4 1.0 0.7 0.5"}
NEED=${ELADDER_NEED:-"1.4:4 1.0:7 0.7:14 0.5:26"}
OUT=${ELADDER_OUT:-$ROOT/cases/elmer_ladder}; [[ $OUT == /* ]] || OUT=$ROOT/$OUT; mkdir -p "$OUT"
LOG=$OUT/run.log; CSV=$OUT/ladder.csv
[[ -f "$CSV" ]] || echo "id,s,hgas,hedge,nodes,tets,gmsh_s,gmsh_GB,grid_s,grid_GB,solve_s,solve_GB,cg_iter,export_s,export_GB,total_s,status" > "$CSV"
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG" >&2; }
need_gb() { local s=$1 kv; for kv in $NEED; do [[ ${kv%%:*} == "$s" ]] && { echo "${kv#*:}"; return; }; done; echo 8; }
avail_gb() { awk '/MemAvailable/ {printf "%d", $2 / 1048576}' /proc/meminfo; }
layout() { "$PYTHON" "$ROOT/common/cases.py" list "$1" | awk '{print $2, $3, $4}'; }
f() { awk -v a="$1" -v b="$2" 'BEGIN{printf "%.4f", a * b}'; }
tv() { /usr/bin/time -f "%e %M" -o "$1" "${@:2}"; }   # wall s, peak kB

for id in $IDS; do
  read -r n w g <<< "$(layout "$id")"; [[ -n "$n" ]] || { say "unknown layout $id"; continue; }
  C=$(( (n + 1) / 2 ))
  for s in $SCALES; do
    d="$OUT/case_$id/s$s"; mkdir -p "$d"; cd "$d" || continue
    [[ -f .done_export ]] && { cd "$ROOT"; continue; }
    hg=$(f 0.10 "$s"); he=$(f 0.07 "$s")
    # ---- wait for memory ----
    ng=$(need_gb "$s")
    while (( $(avail_gb) < ng )); do say "$id s=$s: waiting for $ng GB free ($(avail_gb) GB now)"; sleep 300; done
    # ---- inputs ----
    if [[ ! -f .done_inputs ]]; then
      cp "$ROOT"/elmer/{rpc.geo,make_sif.py,rpcparams.py,run_all.sh,mesh_report.py,step2_weighting_elmer.cc} .
      cp "$ROOT/inputs/RPCGrid.hh" RPCGrid.hh
      "$PYTHON" "$ROOT/common/cases.py" patch "$ROOT/inputs/RPCGeom.hh" RPCGeom.hh "$n" "$w" "$g"
      touch .done_inputs
    fi
    MESH=(HGAS_W="$hg" HGLASS="$(f 0.10 "$s")" HPICK="$(f 0.30 "$s")" HCENTRAL="$(f 0.05 "$s")" HEDGE="$he" HEND="$he" PAD="$E_PAD" ORDER="$E_ORDER")
    echo "Elmer ladder s=$s: ${MESH[*]}" > mesh_settings.txt
    # ---- mesh, conversion, solve: each phase timed separately (same commands as run_all.sh) ----
    if [[ ! -f .done_solve ]]; then
      say "$id s=$s: mesh + solve (${MESH[*]}), $(avail_gb) GB free"
      export ELMER_PRECOND=ILU0 ELMER_MAXIT=100000 ELMER_LIN
      export "${MESH[@]}"
      { python3 rpcparams.py RPCGrid.hh RPCGeom.hh && eval "$(python3 rpcparams.py RPCGrid.hh RPCGeom.hh --flags)"; } > run.log 2>&1 \
        || { say "$id s=$s: rpcparams failed ($d/run.log)"; cd "$ROOT"; continue; }
      COMMON="-setnumber hGlass $HGLASS -setnumber hPick $HPICK -setnumber hCentral $HCENTRAL -setnumber hEdge $HEDGE -setnumber hEnd $HEND -setnumber useCentral ${CS_OVERRIDE:-$CS} -setnumber nStrips $NS -setnumber stripWidth $SW -setnumber stripGap $SG -setnumber pad $PAD -order $ORDER -format msh2 -v 3"
      rm -f weight.msh; rm -rf mesh_weight
      tv t_gmsh.txt gmsh -3 rpc.geo -setnumber mode 1 -setnumber hGas "$HGAS_W" -setnumber wGraphite "$WG" -setnumber wHoneycomb "$WH" $COMMON -o weight.msh > gmsh.log 2>&1
      [[ -s weight.msh ]] || { say "$id s=$s: gmsh FAILED ($d/gmsh.log)"; echo "$id,$s,$hg,$he,,,,,,,,,,,,,gmsh-failed" >> "$CSV"; cd "$ROOT"; continue; }
      tv t_grid.txt ElmerGrid 14 2 weight.msh -removeunused -out mesh_weight > grid.log 2>&1
      [[ -s mesh_weight/mesh.elements ]] || { say "$id s=$s: ElmerGrid FAILED ($d/grid.log)"; echo "$id,$s,$hg,$he,,,,,,,,,,,,,grid-failed" >> "$CSV"; cd "$ROOT"; continue; }
      python3 make_sif.py RPCGrid.hh RPCGeom.hh >> run.log 2>&1
      tv t_solve.txt ElmerSolver "weight_TopStrip$C.sif" > solve.log 2>&1
      [[ -s mesh_weight/weight_TopStrip$C.result ]] && mv "mesh_weight/weight_TopStrip$C.result" .
      if [[ ! -s weight_TopStrip$C.result ]]; then
        say "$id s=$s: ElmerSolver FAILED, see $d/solve.log"
        echo "$id,$s,$hg,$he,,,,,,,,,,,,,solve-failed" >> "$CSV"; cd "$ROOT"; continue
      fi
      "$PYTHON" mesh_report.py weight.msh 2>/dev/null | tail -8 > mesh_report.txt || true
      touch .done_solve
    fi
    # ---- export on the common grid ----
    # Garfield's ComponentElmer reads mesh.elements into a 100-character line buffer; with > 1e7 nodes a
    # second-order tetrahedron line ("id body 510 n1 ... n10") is longer than that and the read stops. The
    # element number (first column) is not used by Garfield, so it is replaced by 0 (the Elmer solution is
    # already written; ElmerSolver does not read this file again). Original kept as mesh.elements.orig.
    if [[ ! -f mesh_weight/mesh.elements.orig ]] && awk 'length($0) > 98 {f = 1; exit} END {exit !f}' mesh_weight/mesh.elements; then
      cp mesh_weight/mesh.elements mesh_weight/mesh.elements.orig
      awk '{$1 = "0"; print}' mesh_weight/mesh.elements.orig > mesh_weight/mesh.elements
      say "$id s=$s: element lines shortened for Garfield (> 98 characters)"
    fi
    g++ -O2 -std=c++17 step2_weighting_elmer.cc -o step2 -I. -I"$GARFIELD_INSTALL/include" $(root-config --cflags --libs) \
        -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib" > build.log 2>&1 \
      || { say "$id s=$s: step2 build failed ($d/build.log)"; cd "$ROOT"; continue; }
    tv t_export.txt env RPC_ELMER_DIR=. RPC_PREFIX=Elmer ./step2 top "$C" > export.log 2>&1
    if [[ ! -s Elmer_weighting_top_strip${C}_XYZ.dat ]]; then say "$id s=$s: export failed ($d/export.log)"; cd "$ROOT"; continue; fi
    touch .done_export
    # ---- record ----
    nodes=$(grep -o "Read [0-9]* nodes" export.log | head -1 | awk '{print $2}')
    tets=$(grep -o "and [0-9]* elements" export.log | head -1 | awk '{print $2}')
    rd() { if [[ -f $1 ]]; then awk '{printf "%s %.2f", $1, $2 / 1048576}' "$1"; else echo "- -"; fi; }   # wall s, peak GB
    read -r gs gg <<< "$(rd t_gmsh.txt)"; read -r rs rg <<< "$(rd t_grid.txt)"
    read -r ss sg <<< "$(rd t_solve.txt)"; read -r es eg <<< "$(rd t_export.txt)"
    it=$(grep -E '^ +[0-9]+ +[0-9.]+E[-+][0-9]+ *$' solve.log 2>/dev/null | tail -1 | awk '{print $1}')
    tot=$(awk -v a="$gs" -v b="$rs" -v c="$ss" -v d="$es" 'BEGIN{printf "%.1f", a + b + c + d}')
    echo "$id,$s,$hg,$he,$nodes,$tets,$gs,$gg,$rs,$rg,$ss,$sg,${it:-},$es,$eg,$tot,ok" >> "$CSV"
    say "$id s=$s: $nodes nodes, $tets tets | gmsh ${gs} s ${gg} GB | ElmerGrid ${rs} s ${rg} GB | ElmerSolver ${ss} s ${sg} GB ${it:-?} it | export ${es} s ${eg} GB"
    rm -f weight.msh   # the Elmer mesh (mesh_weight/) and the result are kept; the gmsh file is large and not needed
    cd "$ROOT"
  done
done
say "ladder finished: $CSV"
