#!/bin/bash
#
# Regression test for SPECK.
#
#   regress/run_regress.sh [--update] [--debug] [--rtol X] [case ...]
#
#   (no option)  run every case in regress/cases/ and compare the final state
#                (rst_*.dat) with the reference in regress/ref/<case>/
#   --update     overwrite the reference with the result of this run
#                (do this only when a change in the results is intended)
#   --debug      use SPECK_debug.exe (runtime checks + floating-point traps).
#                Compared with the same reference at a looser tolerance (1e-4),
#                because -O0 and -O2 results differ at round-off level and the
#                difference grows to ~1e-7 within these runs. About 7x slower.
#   --rtol X     relative tolerance for the comparison (default 1e-6)
#
# Each case runs in regress/work/<case>/ (not tracked by git).
#
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
UPDATE=0; DEBUG=0; EXE=SPECK.exe; MAKEARG=""; RTOL=1e-6; CASES=()
while [ $# -gt 0 ]; do
  case "$1" in
    --update) UPDATE=1 ;;
    --debug)  DEBUG=1; EXE=SPECK_debug.exe; MAKEARG="debug"; RTOL=1e-4 ;;
    --rtol)   shift; RTOL=$1 ;;
    -h|--help) sed -n '2,19p' "$0"; exit 0 ;;
    *) CASES+=("$1") ;;
  esac
  shift
done

(cd "$ROOT" && make $MAKEARG > "$HERE/make.log" 2>&1) || { echo "build failed, see regress/make.log"; exit 2; }
rm -f "$HERE/make.log"

if [ ${#CASES[@]} -eq 0 ]; then
  for f in "$HERE"/cases/*.nml; do CASES+=("$(basename "$f" .nml)"); done
fi

nfail=0
for c in "${CASES[@]}"; do
  tmpl="$HERE/cases/$c.nml"
  [ -f "$tmpl" ] || { echo "[$c] no such case"; nfail=$((nfail+1)); continue; }
  if grep -q "Venus/Ion/" "$tmpl" && [ ! -d "$ROOT/data/Venus/Ion" ]; then
    echo "[$c] SKIP (data/Venus/Ion not found)"; continue
  fi
  work="$HERE/work/$c"
  rm -rf "$work"; mkdir -p "$work/init"
  # restart cases start from the reference final state of 01_cold
  if grep -q "@RSTDIR@" "$tmpl"; then
    ls "$HERE"/ref/01_cold/rst_*.dat.gz > /dev/null 2>&1 || { echo "[$c] FAIL (no reference for 01_cold to restart from)"; nfail=$((nfail+1)); continue; }
    for g in "$HERE"/ref/01_cold/rst_*.dat.gz; do gunzip -c "$g" > "$work/init/$(basename "$g" .gz)"; done
  fi
  sed -e "s|@DATADIR@|$ROOT/data|g" -e "s|@RSTDIR@|./init/|g" "$tmpl" > "$work/config.nml"
  t0=$SECONDS
  (cd "$work" && "$ROOT/$EXE" > LOG 2>&1)
  rc=$?
  if [ $rc -ne 0 ]; then
    echo "[$c] FAIL (run aborted with status $rc, see regress/work/$c/LOG)"; tail -5 "$work/LOG"; nfail=$((nfail+1)); continue
  fi
  if [ $UPDATE -eq 1 ]; then
    python3 "$HERE/compare.py" --check-only "$work" || { echo "[$c] FAIL (reference not updated)"; nfail=$((nfail+1)); continue; }
    rm -rf "$HERE/ref/$c"; mkdir -p "$HERE/ref/$c"
    for f in "$work"/rst_*.dat; do gzip -n -c "$f" > "$HERE/ref/$c/$(basename "$f").gz"; done
    echo "[$c] reference updated ($((SECONDS-t0)) s)"
  else
    if python3 "$HERE/compare.py" --rtol "$RTOL" "$work" "$HERE/ref/$c"; then
      echo "[$c] PASS ($((SECONDS-t0)) s)"
    else
      echo "[$c] FAIL"; nfail=$((nfail+1))
    fi
  fi
done

if [ $nfail -eq 0 ]; then echo "regression: all OK"; else echo "regression: $nfail case(s) failed"; fi
exit $nfail
