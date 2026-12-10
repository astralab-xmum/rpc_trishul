#!/bin/bash
# audit/run_audit.sh <ID> <n> <w> <g> <e> [variants...]   variants: orig_hc orig_nohc aligned_nohc aligned_hc
set -euo pipefail
# needs g++ and python3 only: Garfield is replaced by the recording stub in audit/stub
HERE=$(cd "$(dirname "$0")" && pwd); INP=${INP:-$HERE/../inputs}
ID=$1 N=$2 W=$3 G=$4 E=$5; shift 5; VARS=${*:-"orig_hc orig_nohc aligned_nohc aligned_hc"}
T=$(mktemp -d)
for v in $VARS; do
  d=$T/$v; mkdir -p $d; cp "$INP/RPCGrid.hh" $d/
  src=$INP/RPCGeom.hh; [[ $v == orig_* && -f $INP/RPCGeom.hh.orig ]] && src=$INP/RPCGeom.hh.orig
  python3 "$HERE/../common/cases.py" patch "$src" $d/RPCGeom.hh $N $W $G
  [[ $v == *_nohc ]] && sed -i 's/constexpr bool weightingIncludeHoneycomb *= *true;/constexpr bool weightingIncludeHoneycomb = false;/' $d/RPCGeom.hh
  [[ $v == aligned_* ]] && sed -i 's/constexpr bool alignedTiling *= *false;/constexpr bool alignedTiling = true;/' $d/RPCGeom.hh
  g++ -O1 -std=c++17 "$HERE/dump.cc" -I$d -I"$HERE/stub" -o $d/dump && (cd $d && ./dump g)
  python3 "$HERE/geom_audit.py" $d/g_wt.txt $E --name "$ID $v weighting"
  [[ $v == orig_hc || $v == aligned_nohc ]] && python3 "$HERE/geom_audit.py" $d/g_drift.txt $E --name "$ID $v drift"
done
rm -rf $T
