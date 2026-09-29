#!/bin/bash
# @kind: tool
# Neutral-expectation area: data/neutral/introns.json -> results/neutral/*.json. Bash 3.2 compatible.
# Python 3 standard library only. Offline. Exits non-zero if any stage fails.
# (extract_introns.py and window_provenance.py need the genome windows / whole genomes and are NOT run here.)
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
export PYTHONDONTWRITEBYTECODE=1
export NEUTRAL_INTRONS="${NEUTRAL_INTRONS:-$ROOT/data/neutral/introns.json}"
export NEUTRAL_RESULTS_DIR="${NEUTRAL_RESULTS_DIR:-$ROOT/results/neutral}"
mkdir -p "$NEUTRAL_RESULTS_DIR" || exit 1
fail=0; ran=0

stage() {  # stage <name> <command...>
  name="$1"; shift
  ran=$((ran+1))
  echo "== $name"
  if "$@"; then :; else echo "FAIL stage=$name" >&2; fail=$((fail+1)); fi
}

if [ ! -s "$NEUTRAL_INTRONS" ]; then
  echo "missing input: $NEUTRAL_INTRONS"; echo "GUARD_SUMMARY stage=neutral_run stages=0 fail=1"; exit 1
fi
stage verify_introns "$PY" "$HERE/verify_introns.py"
stage neutral        "$PY" "$HERE/neutral.py"
stage check_values   "$PY" "$HERE/check_values.py"

echo "GUARD_SUMMARY stage=neutral_run stages=$ran fail=$fail"
if [ "$ran" -eq 0 ] || [ "$fail" -ne 0 ]; then exit 1; fi
exit 0
