#!/bin/bash
# @kind: tool
# Anchors area (main text 5.4-5.5): data/anchors -> results/anchors.
# Bash 3.2 compatible. Python 3 standard library only. No network. Exits non-zero if any stage fails.
# The whole-genome steps (miniprot, slice extraction) are not run here: see docs/anchors.md.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
export PYTHONDONTWRITEBYTECODE=1
export ANCHORS_DATA_DIR="${ANCHORS_DATA_DIR:-$ROOT/data/anchors}"
export ANCHORS_RESULTS_DIR="${ANCHORS_RESULTS_DIR:-$ROOT/results/anchors}"
mkdir -p "$ANCHORS_RESULTS_DIR"
fail=0; ran=0

stage() {  # stage <name> <command...>
  name="$1"; shift
  ran=$((ran+1))
  echo "== $name"
  if "$@"; then :; else echo "FAIL stage=$name" >&2; fail=$((fail+1)); fi
}

nslice=$(ls "$ANCHORS_DATA_DIR"/slices/*.fa.gz 2>/dev/null | wc -l | tr -d ' ')
ngff=$(ls "$ANCHORS_DATA_DIR"/miniprot/*.gff 2>/dev/null | wc -l | tr -d ' ')
echo "GUARD_SUMMARY stage=anchors_inputs gff=$ngff slices=$nslice"
[ "$ngff" -gt 0 ] && [ "$nslice" -gt 0 ] || { echo "no inputs" >&2; exit 1; }

stage verify_slices           "$PY" "$HERE/verify_slices.py"
stage audit_downstream_anchor "$PY" "$HERE/audit_downstream_anchor.py"
stage locate_cassette         "$PY" "$HERE/locate_cassette.py"
stage summarize_audit         "$PY" "$HERE/summarize_audit.py"
stage corefree_rescan         "$PY" "$HERE/corefree_rescan.py"
stage compare_reference       "$PY" "$HERE/compare_reference.py"
stage check_manuscript        "$PY" "$HERE/check_manuscript_values.py"

echo "GUARD_SUMMARY stage=anchors_run stages=$ran fail=$fail"
if [ "$ran" -eq 0 ] || [ "$fail" -ne 0 ]; then exit 1; fi
exit 0
