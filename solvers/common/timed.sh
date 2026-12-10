#!/bin/bash
# Run a command and append wall time [s] and peak memory [MB] to perf_log.csv.
#   ./timed.sh LABEL command [args...]       e.g.  ./timed.sh elmer_drift_solve ElmerSolver drift.sif
LABEL=$1; shift
LOG=${PERF_LOG:-perf_log.csv}
[ -f "$LOG" ] || echo "label,wall_s,max_rss_MB,command" > "$LOG"
if [ -x /usr/bin/time ]; then
  /usr/bin/time -f "%e %M" -o /tmp/timed.$$ "$@"; RC=$?
  read W M < /tmp/timed.$$; rm -f /tmp/timed.$$
  echo "$LABEL,$W,$(awk "BEGIN{printf \"%.0f\", $M/1024}"),\"$*\"" >> "$LOG"
else
  S=$(date +%s.%N); "$@"; RC=$?; E=$(date +%s.%N)
  echo "$LABEL,$(awk "BEGIN{printf \"%.2f\", $E-$S}"),NA,\"$*\"" >> "$LOG"
fi
exit $RC
