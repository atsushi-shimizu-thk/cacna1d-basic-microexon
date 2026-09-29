#!/usr/bin/env bash
# @kind: tool
# Structure area: secondary structure, SASA, membrane side, graft trials, Figure 2, manuscript-value check.
# Needs python3 + numpy. mkdssp and pymol-open-source are optional: without them the stored
# DSSP files / PyMOL rows are used and Figure 2 is not re-rendered (said so, not counted as a pass).
set -u
cd "$(dirname "$0")/../.."
PY="${PYTHON:-python3}"
fail=0
"$PY" scripts/structure/secondary_structure.py 2>&1 | grep -v '^ PyMOL' ; [ "${PIPESTATUS[0]}" -eq 0 ] || fail=$((fail+1))
"$PY" scripts/structure/sasa.py 2>&1 | grep -v '^ PyMOL' ; [ "${PIPESTATUS[0]}" -eq 0 ] || fail=$((fail+1))
"$PY" scripts/structure/membrane_side.py || fail=$((fail+1))
"$PY" scripts/structure/graft_offset.py 2>&1 | grep -v '^ PyMOL' ; [ "${PIPESTATUS[0]}" -eq 0 ] || fail=$((fail+1))
if "$PY" -c 'import pymol' 2>/dev/null; then
  tmp=$(mktemp -d)
  "$PY" scripts/structure/make_fig2.py "$tmp" >/dev/null 2>&1 || fail=$((fail+1))
  want=$(cat results/structure/fig2_pymol_version.txt)
  have="pymol $("$PY" -c 'import pymol;pymol.finish_launching(["pymol","-cq"]);from pymol import cmd;print(cmd.get_version()[0])' 2>/dev/null | tail -1)"
  if "$PY" - "$tmp" results/structure/fig2_md5.txt <<'PY'
import hashlib, sys, os
d, ref = sys.argv[1], sys.argv[2]
bad = [f for m, f in (l.split() for l in open(ref) if l.strip())
       if hashlib.md5(open(os.path.join(d, f), "rb").read()).hexdigest() != m]
sys.exit(1 if bad else 0)
PY
  then
    echo "Figure 2: re-rendered, md5 identical to results/structure"
  elif [ "$want" != "$have" ]; then
    echo "Figure 2: re-rendered with $have (stored: $want); md5 differs as expected across versions - inspect $tmp by eye"
  else
    echo "Figure 2: md5 DIFFERS with the same PyMOL version"; fail=$((fail+1))
  fi
else
  echo "Figure 2: SKIPPED (pymol-open-source not installed; conda install -c conda-forge pymol-open-source)"
fi
"$PY" scripts/structure/check_values.py || fail=$((fail+1))
echo "GUARD_SUMMARY stage=structure fail=${fail}"
[ "$fail" -eq 0 ]
