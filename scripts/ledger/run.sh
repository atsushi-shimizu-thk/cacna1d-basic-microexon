#!/bin/bash
# @kind: tool
# Ledger area: data/ledger -> results/ledger. Bash 3.2 compatible. Python 3 standard library only.
# Exits non-zero if any stage fails.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
export PYTHONDONTWRITEBYTECODE=1
DATA="${LEDGER_DATA_DIR:-$ROOT/data/ledger}"
OUT="${LEDGER_RESULTS_DIR:-$ROOT/results/ledger}"
export LEDGER_DATA_DIR="$DATA" LEDGER_RESULTS_DIR="$OUT"
mkdir -p "$OUT"
fail=0; ran=0

stage() {  # stage <name> <command...>
  name="$1"; shift
  ran=$((ran+1))
  echo "== $name"
  if "$@"; then :; else echo "FAIL stage=$name" >&2; fail=$((fail+1)); fi
}

stage build_ledger52      "$PY" "$HERE/build_ledger52.py"
stage ledger52_identical  cmp "$OUT/ledger52.tsv" "$DATA/ledger52.tsv"
[ "$fail" -eq 0 ] && echo "GUARD_SUMMARY stage=ledger52_identical rebuilt=results/ledger/ledger52.tsv committed=data/ledger/ledger52.tsv fail=0"
stage paper_numbers52     "$PY" "$HERE/paper_numbers52.py"
stage make_table_s1       "$PY" "$HERE/make_table_s1.py"
stage branch_opportunity  "$PY" "$HERE/branch_opportunity.py" --panel 52
stage sankoff52_selftest  "$PY" "$HERE/sankoff52.py" --selftest
stage sankoff52          "$PY" "$HERE/sankoff52.py"
stage floor              "$PY" "$HERE/floor.py"
stage rejected_charge     "$PY" "$HERE/rejected_charge.py"
stage table1              "$PY" "$HERE/table1.py"
stage stop_codons         "$PY" "$HERE/stop_codons.py"
stage check_manuscript    "$PY" "$HERE/check_manuscript_values.py"

echo "GUARD_SUMMARY stage=ledger_run stages=$ran fail=$fail"
if [ "$ran" -eq 0 ] || [ "$fail" -ne 0 ]; then exit 1; fi
exit 0
