#!/bin/bash
# One step3 event (called by run_signals.sh through xargs; one line of the job list per call):
#   run_event.sh <method> <ID> <position> <mode> <seed> <out dir> <map dir> <n strips> <pitch> <x0> <z0>
# mode paired: RPC_SEED=<seed> (same seed for every method)
# mode stat:   RPC_SEED unset -> Garfield's OS-seeded engine; <seed> is "-" (nothing fixed)
#   (or the same 11 fields as one TAB-separated argument)
# Writes <out dir>/status.txt:  ok|fail  exit=<code>  seed=<seed>  reason=<last ERROR line or signal>
set -u
if [[ $# -eq 1 ]]; then   # one TAB-separated job line (run_signals.sh): paths may contain spaces
  IFS=$'\t' read -r M ID P MODE SEED O MD N PITCH X0 Z0 <<< "$1"
else
  M=$1 ID=$2 P=$3 MODE=$4 SEED=$5 O=$6 MD=$7 N=$8 PITCH=$9 X0=${10} Z0=${11}
fi
[[ -n "${Z0:-}" && "$N" =~ ^[0-9]+$ ]] || { echo "fail run_event.sh: bad job line: $*"; exit 0; }
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
mkdir -p "$O"
if [[ -f "$O/status.txt" ]] && grep -q "^ok" "$O/status.txt"; then exit 0; fi
rm -f "$O"/*
(
  cd "$O" || exit 99
  [[ $MODE == paired ]] && export RPC_SEED=$SEED || unset RPC_SEED
  RPC_NSTRIPS=$N RPC_PITCH=$PITCH exec "$ROOT/signals/build/step3" --maps "$MD" --plane "${SIG_PLANE:-top}" \
      --x0 "$X0" --z0 "$Z0" ${SIG_EXTRA:-} > run.log 2>&1 < /dev/null
)
rc=$?
if [[ $rc == 0 && -f "$O/mip_signal_hybrid_ions.dat" ]]; then
  st=ok; why=-
else
  st=fail
  why=$(grep -h "ERROR\|FAILED\|terminate\|what()" "$O/run.log" 2>/dev/null | tail -1 | tr -s ' \t' ' ' | cut -c1-160)
  (( rc > 128 )) && why="signal $((rc - 128)) (crash) ${why}"
  [[ -n "$why" ]] || why="exit code $rc, no ERROR line in run.log"
  # keep the log, drop partial waveform files
  rm -f "$O"/mip_signal_hybrid_ions*.dat
  # one example log per method / case / position / reason:
  # results/failed_logs/<method>_<ID>_<position>_<reason>.log
  FL=$ROOT/results/failed_logs; mkdir -p "$FL"
  tag=$(echo "$why" | tr -c 'A-Za-z0-9' '_' | tr -s '_' | cut -c1-40)
  f="$FL/${M}_${ID}_${P}_${tag}.log"
  [[ -e "$f" ]] || cp "$O/run.log" "$f" 2>/dev/null || true
fi
printf '%s exit=%s seed=%s method=%s case=%s position=%s mode=%s reason=%s\n' "$st" "$rc" "$SEED" "$M" "$ID" "$P" "$MODE" "$why" > "$O/status.txt"
rm -f "$O"/*.pdf "$O"/*.root 2>/dev/null
echo "$st $M $ID $P $MODE ${SEED} ${why/#-/}"
