#!/bin/bash
# Induced signals with step3 (patched copy, see patch_step3.py) for the three weighting-field methods.
#
#   ./run.sh signals seedtest                          check that a fixed seed reproduces Garfield + Heed
#   ./run.sh signals <method> [paired|stat|both] [ID ...]
#        method = elmer | nebem | paraplate
#        paired: SIG_PAIRED_N events per position, seeds SIG_SEED_BASE + 1000*position + k, IDENTICAL for
#                every method -> same primary ionisation (and, with SIG_DRIFT=elmer, the same avalanche)
#        stat:   SIG_STAT_N events per position, no seed fixed (Garfield's OS-seeded engine) -> independent
#                samples for the comparison of average signal properties
#   ./run.sh signals <method> repeat [ID ...]         the first SIG_REPEAT_N (10) paired seeds again with the SAME
#                                                      method: checks that step3 itself is reproducible
#   ./run.sh signals compare [ID ...]                  event tables, paired comparison (+ the statistical events
#                                                      when SIG_USE_STAT=yes; they are kept on disk either way)
#
# Events: cases/<method>/case_<ID>/signals/<position>/{paired/s<seed>,stat/e<k>}/   (SIG_DRIFT=elmer;
#         SIG_DRIFT=own: signals_drift-own/<position>/...)  (status.txt, run.log,
# primaries.txt, mip_signal_hybrid_ions_<electrode>.dat). Done events are skipped, so every command can be
# rerun or extended (raise SIG_PAIRED_N / SIG_STAT_N and run again). JOBS events run at once.
#
# Positions (SIG_POSITIONS; x0 across the strips, z0 along them, Z0 = SIG_Z0):
#   centre (0, Z0)  strip_edge (w/2, Z0)  gap_centre (w/2+g/2, Z0)  next_centre (pitch, Z0)
#   outer_centre (c_N, Z0)  near_boundary (4.15, Z0)  strip_end (0, 4.15)
#   spacer_edge (0, a+0.10)  spacer_near (0, a+0.30)   a = half-width of the central spacer (0.55 cm):
#   on the centre strip, 1 mm and 3 mm from the spacer face, along the strip
#   uniform_x (U(0, pitch/2), Z0): x0 drawn from the seed (same x0 for every method), centre strip to gap centre;
#            SIG_UNIFORM_N events (default 200), for position resolution / response curves
#
# SIG_OUT (default "signals"): name of the event folder in each case, so a new campaign can be written
#   next to the existing events without touching them (e.g. SIG_OUT=signals_v3).
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$ROOT"; source config.env
# defaults, so an older config.env still works
: "${SIG_PAIRED_N:=50}" "${SIG_STAT_N:=300}" "${SIG_SEED_BASE:=1000}" "${SIG_DRIFT:=elmer}" "${SIG_Z0:=2.25}"
: "${SIG_OUT:=signals}" "${SIG_UNIFORM_N:=200}" "${SIG_PLANE:=top}" "${SIG_CLUSTER_THR:=0.10}" "${SIG_QTHR_FC:=0}" "${SIG_SEED_API:=}" "${SIG_EXTRA:=}" "${SIG_POSITIONS:=}"
: "${DRIFT_MAP_PARAPLATE:=}" "${RPC_GAS_FILE:=}" "${RPC_ION_FILE:=}" "${JOBS:=1}"
export CASES_FILE="$ROOT/${CASES_FILE#$ROOT/}"
WHAT=${1:?usage: ./run.sh signals seedtest|elmer|nebem|paraplate|compare [paired|stat|both] [IDs]}; shift
ALLPOS="centre strip_edge gap_centre next_centre outer_centre near_boundary strip_end spacer_edge spacer_near uniform_x"
POSITIONS=${SIG_POSITIONS:-$ALLPOS}
declare -A PRE=([elmer]=Elmer [nebem]=neBEM [nebem2]=neBEM [paraplate]=ParaPlate)   # nebem2: aligned neBEM study (nebem/run_v2.sh)
B=signals/build; mkdir -p $B
GFLAGS=(-I"$ROOT/signals" -I"$GARFIELD_INSTALL/include")
GLIBS=($(root-config --cflags --libs 2>/dev/null || true) -L"$GARFIELD_INSTALL/lib" -lGarfield -Wl,-rpath,"$GARFIELD_INSTALL/lib")
# newer Garfield builds put the random-number engine in its own library (libGarfieldRandom): link it too
for _l in "$GARFIELD_INSTALL"/lib/libGarfieldRandom.so "$GARFIELD_INSTALL"/lib64/libGarfieldRandom.so; do
  [[ -e $_l ]] && GLIBS+=(-L"$(dirname "$_l")" -lGarfieldRandom -Wl,-rpath,"$(dirname "$_l")")
done

pos_index() { local i=0 p; for p in $ALLPOS; do [[ $p == "$1" ]] && { echo $i; return; }; i=$((i + 1)); done; echo "unknown position $1" >&2; exit 1; }
pos_xz() {   # pos_xz <name> <n> <w> <g> <case dir> [seed] -> "x0 z0"   (seed: uniform_x only)
  "$PYTHON" - "$1" "$2" "$3" "$4" "$5" "$SIG_Z0" "${6:-0}" <<'PY'
import os, random, re, sys
name, n, w, g, d, z0 = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5], float(sys.argv[6])
seed = int(sys.argv[7])
p = w + g
a = 0.55                                   # half-width of the central spacer (buttonWidth / 2 in RPCGeom.hh)
try:
    a = 0.5 * float(re.search(r"buttonWidth\s*=\s*([0-9.eE+-]+)", open(os.path.join(d, "RPCGeom.hh")).read()).group(1))
except Exception:
    pass
P = {"centre": (0, z0), "strip_edge": (w / 2, z0), "gap_centre": (w / 2 + g / 2, z0), "next_centre": (p, z0),
     "outer_centre": ((n - 1) / 2 * p, z0), "near_boundary": (4.15, z0), "strip_end": (0, 4.15),
     "spacer_edge": (0, a + 0.10), "spacer_near": (0, a + 0.30)}.get(name)
if name == "uniform_x":                     # same x0 for a given seed in every method (paired)
    P = (random.Random(seed).uniform(0.0, p / 2), z0)
print(f"{P[0]:.6f} {P[1]:.6f}")
PY
}

# ---------------------------------------------------------------- seed test (also run before every build)
seedtest() {
  : "${GARFIELD_INSTALL:?set GARFIELD_INSTALL in config.env}"
  local api out1 out2 out3
  for api in ${SIG_SEED_API:-1 2 3 4}; do
    g++ -O1 -std=c++17 -DRPC_SEED_API=$api signals/seedtest.cc -o $B/seedtest "${GFLAGS[@]}" "${GLIBS[@]}" \
        > $B/seedtest_build_$api.log 2>&1 || { echo "seed API $api: build failed: $(grep -m1 -E "error|undefined" $B/seedtest_build_$api.log | cut -c1-150)"; continue; }
    out1=$(cd $B && ./seedtest 4242 2>/dev/null </dev/null | grep -v "^api") || true
    out2=$(cd $B && ./seedtest 4242 2>/dev/null </dev/null | grep -v "^api") || true
    out3=$(cd $B && ./seedtest 4243 2>/dev/null </dev/null | grep -v "^api") || true
    if [[ -n "$out1" && "$out1" == "$out2" && "$out1" != "$out3" ]]; then
      echo $api > $B/seed_api
      echo "seed API $api: OK ($(cd $B && ./seedtest 1 2>/dev/null </dev/null | head -1 | cut -d' ' -f2-)); same seed -> same uniform numbers and Heed clusters"
      { echo "seed 4242, run 1:"; echo "$out1" | head -4; echo "seed 4242, run 2:"; echo "$out2" | head -4; echo "seed 4243:"; echo "$out3" | head -4; } > $B/seedtest.txt
      return 0
    fi
    echo "seed API $api: compiles but is NOT reproducible across processes (see signals/build/seedtest.txt)"
    { echo "API $api"; echo "$out1" | head -4; echo "--"; echo "$out2" | head -4; } >> $B/seedtest.txt
  done
  echo "No seeding call reproduces Heed with this Garfield: paired events cannot be identical."; return 1
}
if [[ "$WHAT" == seedtest ]]; then rm -f $B/seed_api; seedtest; exit $?; fi

# ---------------------------------------------------------------- compare
if [[ "$WHAT" == compare ]]; then
  ids=$("$PYTHON" common/cases.py list "$@" | awk '{print $1}' | paste -sd' ')
  exec "$PYTHON" signals/compare_events.py --root "$ROOT" --ids $ids --positions $POSITIONS \
       --drift "$SIG_DRIFT" --plane "${SIG_PLANE:-top}" --threshold "${SIG_CLUSTER_THR:-0.10}" --qthr "${SIG_QTHR_FC:-0}" --use-stat "${SIG_USE_STAT:-no}"
fi

# ---------------------------------------------------------------- run events
[[ -n "${PRE[$WHAT]:-}" ]] || { echo "method must be elmer, nebem, nebem2 or paraplate (or seedtest, compare)"; exit 1; }
MODE=paired; [[ "${1:-}" =~ ^(paired|stat|both|repeat)$ ]] && { MODE=$1; shift; }
P_=${PRE[$WHAT]}
case "$SIG_DRIFT:$WHAT" in
  own:elmer) DM=$DRIFT_MAP_ELMER ;;
  own:nebem|own:nebem2) DM=$DRIFT_MAP_NEBEM ;;
  own:paraplate) DM=${DRIFT_MAP_PARAPLATE:-} ;;
  elmer:*) DM=$DRIFT_MAP_ELMER ;;
  *) echo "SIG_DRIFT must be own or elmer"; exit 1 ;;
esac
: "${GARFIELD_INSTALL:?set GARFIELD_INSTALL}"
[[ -f $B/seed_api ]] || seedtest || { [[ $MODE == stat ]] || exit 1; }
API=$(cat $B/seed_api 2>/dev/null || echo 1)
if [[ ! -x $B/step3 || inputs/step3.cc -nt $B/step3 || signals/patch_step3.py -nt $B/step3 || signals/rpc_seed.hh -nt $B/step3 \
      || "$(cat $B/step3_api 2>/dev/null)" != "$API" ]]; then
  "$PYTHON" signals/patch_step3.py inputs/step3.cc $B/step3_parallel.cc
  g++ -O2 -std=c++17 -DRPC_SEED_API=$API $B/step3_parallel.cc -o $B/step3 "${GFLAGS[@]}" "${GLIBS[@]}" > $B/build.log 2>&1 \
    || { echo "step3 build failed: $B/build.log"; exit 1; }
  echo "$API" > $B/step3_api
fi
export RPC_BATCH=1 RPC_MAP_PREFIX=$P_ SIG_PLANE=${SIG_PLANE:-top} SIG_EXTRA=${SIG_EXTRA:-}
[[ -n "$RPC_GAS_FILE" ]] && export RPC_GAS_FILE; [[ -n "$RPC_ION_FILE" ]] && export RPC_ION_FILE

JOBLIST=$(mktemp); trap 'rm -f "$JOBLIST"' EXIT
mapfile -t CASES < <("$PYTHON" common/cases.py list "$@")
for line in "${CASES[@]}"; do
  read -r id n w g he <<< "$line"
  D=$ROOT/cases/$WHAT/case_$id
  [[ -f "$D/${P_}_weighting_top_strip${n}_XYZ.dat" && -f "$D/${P_}_weighting_bottom_strip1_XYZ.dat" ]] \
    || { echo "skip $id: maps incomplete (./run.sh $WHAT complete $id)"; continue; }
  # map folder for step3: links to the weighting maps + the drift map chosen by SIG_DRIFT
  if [[ "$WHAT" == paraplate && "$SIG_DRIFT" == own && -z "$DM" ]]; then
    DMF=$D/ParaPlate_drift_field_XYZ.dat
    [[ -f "$DMF" ]] || { echo "skip $id: no ParaPlate drift map"; continue; }
  else
    [[ -n "$DM" && -f "$DM" ]] || { echo "Set the drift map for $WHAT (SIG_DRIFT=$SIG_DRIFT) in config.env"; exit 1; }
    DMF=$DM
  fi
  MD=$D/signals/maps_drift-$SIG_DRIFT
  if [[ ! -d $MD ]]; then
    mkdir -p "$MD"
    for f in "$D"/${P_}_weighting_*_XYZ.dat; do ln -s "$(readlink -f "$f")" "$MD/"; done
    ln -s "$(readlink -f "$DMF")" "$MD/${P_}_drift_field_XYZ.dat"
  fi
  echo "$SIG_DRIFT $(readlink -f "$DMF")" > "$D/signals/drift_used.txt"
  # events: signals/<position>/... with the default SIG_DRIFT=elmer, signals_drift-own/<position>/... otherwise
  SIGDIR=$SIG_OUT; [[ $SIG_DRIFT == elmer ]] || SIGDIR=${SIG_OUT}_drift-$SIG_DRIFT
  pitch=$(awk "BEGIN{print $w+$g}")
  for P in $POSITIONS; do
    read -r X0 Z0 <<< "$(pos_xz $P $n $w $g "$D")"
    ip=$(pos_index $P)
    NP=$SIG_PAIRED_N; [[ $P == uniform_x ]] && NP=$SIG_UNIFORM_N
    if [[ $MODE == paired || $MODE == both ]]; then
      for k in $(seq 1 "$NP"); do
        S=$((SIG_SEED_BASE + 1000 * ip + k))
        [[ $P == uniform_x ]] && read -r X0 Z0 <<< "$(pos_xz $P $n $w $g "$D" $S)"
        printf '%s\t' "$WHAT" "$id" "$P" paired "$S" "$D/$SIGDIR/$P/paired/s$S" "$MD" "$n" "$pitch" "$X0"; printf '%s\n' "$Z0"
      done >> "$JOBLIST"
    fi
    if [[ $MODE == repeat ]]; then   # the paired seeds once more, same method: is step3 reproducible?
      for k in $(seq 1 "${SIG_REPEAT_N:-10}"); do
        S=$((SIG_SEED_BASE + 1000 * ip + k))
        printf '%s\t' "$WHAT" "$id" "$P" paired "$S" "$D/$SIGDIR/$P/repeat/s$S" "$MD" "$n" "$pitch" "$X0"; printf '%s\n' "$Z0"
      done >> "$JOBLIST"
    fi
    if [[ $MODE == stat || $MODE == both ]]; then
      for k in $(seq 1 "$SIG_STAT_N"); do
        printf '%s\t' "$WHAT" "$id" "$P" stat - "$D/$SIGDIR/$P/stat/e$k" "$MD" "$n" "$pitch" "$X0"; printf '%s\n' "$Z0"
      done >> "$JOBLIST"
    fi
  done
done
NJ=$(wc -l < "$JOBLIST")
[[ $NJ -gt 0 ]] || { echo "nothing to run"; exit 0; }
echo "$WHAT: $NJ events ($MODE; done ones are skipped), JOBS=$JOBS, SIG_DRIFT=$SIG_DRIFT, seed API $API"
# one job per line, fields separated by TABs (paths may contain spaces)
xargs -P "$JOBS" -d '\n' -n 1 bash signals/run_event.sh < "$JOBLIST" | awk '
  {print; n[$1]++} END {printf "finished: %d ok, %d failed (reasons: status.txt in each event folder; summary: ./run.sh signals compare)\n", n["ok"], n["fail"]}'
