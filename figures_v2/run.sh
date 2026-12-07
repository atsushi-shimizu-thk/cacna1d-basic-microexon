#!/usr/bin/env bash
# @kind: hook  figures_v2: regenerate the five scripted figures of the resubmitted manuscript and compare them
# Usage: bash figures_v2/run.sh      (Python 3 standard library only; a few seconds)
# Regenerates Fig. 1 and Figs. S1-S4 as SVG from the stored inputs into a temporary folder and compares each with
# the submitted SVG in figures_v2/svg/ (md5 in figures_v2/MANIFEST.tsv), then checks that no text leaves the canvas.
# Fig. 2 is drawn by scripts/structure/make_fig2.py of version 1 (PyMOL); see docs/figures_v2.md.
# Bash 3.2 compatible.
set -u
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-python3}"
export TREE52="rerun/results/run/tree52_timetree.nwk" DECISION="rerun/results/run/decision_table.tsv"
tmp="$(mktemp -d 2>/dev/null || mktemp -d -t figs)"
fail=0; n=0
for f in Fig1 FigS1 FigS2 FigS3 FigS4; do
  n=$((n+1)); s="figures_v2/scripts/make_$(echo "$f" | sed 's/^F/f/')_v1.py"
  if ! "$PY" "$s" "$tmp/$f.svg" > "$tmp/$f.log" 2>&1; then echo "failed: $s (see $tmp/$f.log)"; fail=$((fail+1)); continue; fi
  if cmp -s "$tmp/$f.svg" "figures_v2/svg/$f.svg"; then echo "identical: $f.svg"; else echo "differs: $f.svg"; fail=$((fail+1)); fi
done
"$PY" - <<'PYEOF' || fail=$((fail+1))
import hashlib, sys
bad = n = 0
for ln in open("figures_v2/MANIFEST.tsv"):
    if ln.startswith("path\t"): continue
    p, md5 = ln.split("\t")[:2]; n += 1
    try:
        if hashlib.md5(open(p, "rb").read()).hexdigest() != md5: print("md5 differs:", p); bad += 1
    except FileNotFoundError: print("missing:", p); bad += 1
print("GUARD_SUMMARY stage=figures_v2_manifest files=%d fail=%d" % (n, bad)); sys.exit(1 if bad or n == 0 else 0)
PYEOF
"$PY" figures_v2/scripts/check_text_fit.py "$tmp"/*.svg || fail=$((fail+1))
echo "GUARD_SUMMARY stage=figures_v2 figures=${n} fail=${fail}"
[ "$fail" -eq 0 ] && rm -rf "$tmp"
[ "$fail" -eq 0 ]
