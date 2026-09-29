#!/usr/bin/env bash
# @kind: hook
# Re-run every offline stage of the repository (no network) in dependency order.
# Exits non-zero if any area fails. Bash 3.2 compatible.
set -u
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
fail=0; run=0
for area in ledger junctions paralogs anchors neutral figures structure; do
  run=$((run+1))
  echo "=== ${area} ==="
  if bash "scripts/${area}/run.sh"; then echo "--- ${area}: ok"; else echo "--- ${area}: FAILED"; fail=$((fail+1)); fi
done
"${PYTHON:-python3}" tools/scrub_check.py || fail=$((fail+1))
echo "GUARD_SUMMARY stage=run_offline areas=${run} fail=${fail}"
[ "$fail" -eq 0 ]
