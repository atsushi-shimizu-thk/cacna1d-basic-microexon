#!/usr/bin/env bash
# @kind: tool  rerun area: offline check (default) or full re-run of the November 2026 re-analyses
# Usage (from anywhere):
#   bash rerun/run.sh            # = check: offline, Python 3 standard library only, a few seconds
#   bash rerun/run.sh full       # all stages 10-90 (needs the conda environment of 00_setup_env.sh;
#                                # stages 15/40/50 contact NCBI and TimeTree unless their answers are in cache/)
# check: (1) every shipped file of rerun/ matches MANIFEST.tsv (md5);
#        (2) stages 30 (HyPhy table), 60 (TimeTree ages, dated tree) and 80 (parsimony vs likelihood table)
#            are re-run in a temporary copy from the stored HyPhy JSON, TimeTree answers and Mk outputs,
#            and their outputs must be byte-identical to results/run/.
# Bash 3.2 compatible.
set -u
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-python3}"
mode="${1:-check}"
if [ "$mode" = "full" ]; then
  fail=0; n=0
  for s in $(ls -1 steps/*.sh steps/*.py | LC_ALL=C sort); do
    n=$((n+1)); echo "=== ${s} ==="
    case "$s" in *.sh) bash "$s";; *.py) "$PY" "$s";; esac; rc=$?
    if [ "$rc" -ne 0 ] && [ "$rc" -ne 64 ]; then echo "--- ${s}: FAILED (rc=${rc})"; fail=$((fail+1)); break; fi
  done
  echo "GUARD_SUMMARY stage=rerun_full steps=${n} fail=${fail}"; [ "$fail" -eq 0 ]; exit $?
fi
[ "$mode" = "check" ] || { echo "usage: bash rerun/run.sh [check|full]"; exit 2; }
fail=0
"$PY" - <<'PYEOF' || fail=$((fail+1))
import hashlib, os, sys
bad = n = 0
for ln in open("MANIFEST.tsv"):
    if ln.startswith("path\t"): continue
    p, md5, size = ln.rstrip("\n").split("\t")[:3]; n += 1
    if not os.path.exists(p): print("missing:", p); bad += 1; continue
    if hashlib.md5(open(p, "rb").read()).hexdigest() != md5: print("md5 differs:", p); bad += 1
print("GUARD_SUMMARY stage=rerun_manifest files=%d fail=%d" % (n, bad)); sys.exit(1 if bad or n == 0 else 0)
PYEOF
tmp="$(mktemp -d 2>/dev/null || mktemp -d -t rerun)"
cp -R steps lib inputs cache results "$tmp"/ 2>/dev/null; mkdir -p "$tmp/logs"; cp logs/hyphy_*.run.log "$tmp/logs/"
outs="hyphy_table.tsv hyphy_table.md relax_replicates.tsv tree52_timetree.nwk tree52_unit.nwk node_ages.tsv age_reversals.tsv decision_table.tsv decision_table.md"
for f in $outs; do rm -f "$tmp/results/run/$f"; done
for s in 30_hyphy_table.py 60_timetree_ages.py 80_decision.py; do
  ( cd "$tmp" && "$PY" "steps/$s" > "logs/check_$s.log" 2>&1 ) || { echo "stage $s failed (see $tmp/logs/check_$s.log)"; fail=$((fail+1)); }
done
# The regenerated tables quote the md5 of the HyPhy JSON files. Those files were archived with machine paths
# removed (SCRUB.tsv), so each shipped md5 is mapped back to the md5 as run before the byte comparison.
same=$("$PY" - "$tmp" $outs <<'PYEOF'
import sys
tmp, outs = sys.argv[1], sys.argv[2:]
m = {}
for ln in open("SCRUB.tsv"):
    c = ln.rstrip("\n").split("\t")
    if c[0] != "path" and len(c[1]) == 32: m[c[2]] = c[1]
same = 0
for f in outs:
    a = open("results/run/" + f).read(); b = open(tmp + "/results/run/" + f).read()
    for k, v in m.items(): b = b.replace(k, v)
    if a == b: same += 1
    else: sys.stderr.write("differs: results/run/%s\n" % f)
print(same)
PYEOF
)
fail=$((fail + 9 - ${same:-0}))
echo "GUARD_SUMMARY stage=rerun_check regenerated=9 identical=${same} fail=${fail}"
[ "$fail" -eq 0 ] && rm -rf "$tmp"
[ "$fail" -eq 0 ]
