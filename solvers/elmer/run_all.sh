#!/bin/bash
# Mesh + Elmer solves (drift + all weighting strips).  Usage:
#   ./run_all.sh /path/to/RPCGrid.hh /path/to/RPCGeom.hh
# Optional environment:
#   ORDER=1|2        gmsh element order (default 2: Garfield ComponentElmer needs 10-node tets)
#   HGAS_D, HGAS_W   gas mesh size [cm] for the drift (default 0.07) / weighting (default 0.10) meshes
#   HGLASS, HPICK    glass / pickup-region mesh size [cm] (default 0.10 / 0.30)
#   SOLVE=all|half|centre   every strip (default) | only the top strips 1..ceil(n/2) (rest by symmetry, see symmetrize_maps.py)
#                    | only the centre top strip (mesh checks)
#   WEIGHT_ONLY=1    skip the drift mesh/solve (strip-layout scans: the drift field does not depend on the strips)
#   PAD              air padding around the stack [cm] (default 8)
set -e
GRID=${1:?usage: run_all.sh RPCGrid.hh RPCGeom.hh}
GEOM=${2:?usage: run_all.sh RPCGrid.hh RPCGeom.hh}

python3 rpcparams.py "$GRID" "$GEOM"            # aborts if rpc.geo disagrees with the headers
eval "$(python3 rpcparams.py "$GRID" "$GEOM" --flags)"   # -> WG, WH, CS (useCentralSpacer), NS, SW, SG (strip layout)
CS=${CS_OVERRIDE:-$CS}
ORDER=${ORDER:-2}
COMMON="-setnumber hGlass ${HGLASS:-0.10} -setnumber hPick ${HPICK:-0.30} -setnumber hCentral ${HCENTRAL:-0.05} -setnumber hEdge ${HEDGE:-0.07} -setnumber hEnd ${HEND:-0} -setnumber useCentral $CS -setnumber nStrips $NS -setnumber stripWidth $SW -setnumber stripGap $SG -setnumber pad ${PAD:-8} -order $ORDER -format msh2 -v 3"

rm -f drift.msh weight.msh     # never reuse a stale mesh (gmsh exits with status 0 when rpc.geo rejects the settings)
if [ -z "$WEIGHT_ONLY" ]; then gmsh -3 rpc.geo -setnumber mode 0 -setnumber hGas ${HGAS_D:-0.07} $COMMON -o drift.msh; fi
gmsh -3 rpc.geo -setnumber mode 1 -setnumber hGas ${HGAS_W:-0.1} \
     -setnumber wGraphite $WG -setnumber wHoneycomb $WH $COMMON -o weight.msh
{ [ -n "$WEIGHT_ONLY" ] || [ -s drift.msh ]; } && [ -s weight.msh ] || { echo "ERROR: meshing failed (see the gmsh message above, e.g. strip pattern too wide)"; exit 1; }

[ -n "$WEIGHT_ONLY" ] || ElmerGrid 14 2 drift.msh  -removeunused -out mesh_drift
ElmerGrid 14 2 weight.msh -removeunused -out mesh_weight

python3 make_sif.py "$GRID" "$GEOM"

if [ -z "$WEIGHT_ONLY" ]; then
  ElmerSolver drift.sif
  mv mesh_drift/drift.result .
  python3 check_drift.py "$GRID" "$GEOM"
fi
# SOLVE=all  : every strip of both planes (default)
# SOLVE=half : only the top strips 1..ceil(n/2); the others follow from the detector symmetry (symmetrize_maps.py): strip k and n+1-k are mirror
#              images, and bottom strip k is top strip k rotated by 90 deg with y -> -y. This needs ceil(n/2) instead of 2n solves.
HALF=$(( (NS + 1) / 2 ))
for k in $(seq 1 $NS); do
  for plane in Top Bottom; do
    if [ "${SOLVE:-all}" = "half" ] && { [ $plane = Bottom ] || [ $k -gt $HALF ]; }; then continue; fi
    if [ "${SOLVE:-all}" = "centre" ] && { [ $plane = Bottom ] || [ $k -ne $HALF ]; }; then continue; fi   # mesh-check runs: centre strip only
    lab=${plane}Strip$k
    ElmerSolver weight_$lab.sif
    mv mesh_weight/weight_$lab.result .
  done
done
echo "Elmer part done. Now run step1_drift_elmer and step2_weighting_elmer (see README.md)."
