#!/bin/bash
# @kind: tool
# Figures area: data -> results/figures/*.svg (Figure 1, Figure 3, Supplementary Figures 1-4).
# Inputs : data/ledger/ledger52.tsv, data/ledger/dna_ledger52.tsv, data/paralogs/paralog_final.tsv,
#          results/junctions/tissue_table.json (run the junctions area first; or set TISSUE_JSON)
# Checks : each SVG is compared with data/figures/reference_svg_md5.tsv (the delivered SVGs);
#          set FIG_CHECK_MD5=0 to skip. Set MAKE_PDF=1 to also write PDFs (needs cairosvg).
# Bash 3.2 compatible. Exits non-zero on any failure.
set -u
export PYTHONDONTWRITEBYTECODE=1
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
OUTDIR="${FIG_OUT_DIR:-$REPO/results/figures}"
PY="${PYTHON:-python3}"
mkdir -p "$OUTDIR" || exit 1

fail=0; run=0
for f in "$REPO/data/ledger/ledger52.tsv" "$REPO/data/ledger/dna_ledger52.tsv" \
         "$REPO/data/paralogs/paralog_final.tsv" "${TISSUE_JSON:-$REPO/results/junctions/tissue_table.json}"; do
  if [ ! -s "$f" ]; then echo "missing input: $f"; fail=$((fail+1)); fi
done
if [ "$fail" -gt 0 ]; then
  echo "GUARD_SUMMARY stage=figures_inputs run=0 fail=$fail total=4"; exit 1
fi

gen() {  # gen <script> <output svg>
  echo "== $1"
  if "$PY" "$HERE/$1" "$OUTDIR/$2"; then
    if [ -s "$OUTDIR/$2" ]; then run=$((run+1)); else echo "empty output: $2"; fail=$((fail+1)); fi
  else
    echo "FAILED: $1"; fail=$((fail+1))
  fi
}
gen make_fig1_paper.py   Figure1_microexon_alignment.svg
gen make_fig3_model.py   Figure3_model.svg
gen make_dna_fig.py      SupFigure1_dna_alignment.svg
gen make_supfig2_tree.py SupFigure2_cetartiodactyl_tree.svg
gen make_paralog_fig.py  SupFigure3_teleost_paralogy.svg
gen make_supfig4_bars.py SupFigure4_human_tissue_rates.svg
echo "GUARD_SUMMARY stage=figures_generate run=$run fail=$fail total=6"
if [ "$fail" -gt 0 ] || [ "$run" -eq 0 ]; then exit 1; fi

# every text element must end inside its canvas (added 2026-09-29 after a clipped subtitle in Sup Fig 3)
"$PY" "$HERE/check_text_fit.py" "$OUTDIR"/*.svg || exit 1

if [ "${FIG_CHECK_MD5:-1}" = "1" ]; then
  "$PY" - "$OUTDIR" "$REPO/data/figures/reference_svg_md5.tsv" <<'PYEOF' || exit 1
import csv, hashlib, os, sys
out, ref = sys.argv[1], sys.argv[2]
ok = bad = 0
for r in csv.DictReader(open(ref, encoding="utf-8"), delimiter="\t"):
    p = os.path.join(out, r["file"])
    got = hashlib.md5(open(p, "rb").read()).hexdigest() if os.path.exists(p) else "missing"
    same = got == r["md5"]
    print("%-40s %s %s" % (r["file"], got, "identical" if same else "DIFFERS from reference " + r["md5"]))
    ok += same; bad += (not same)
print("GUARD_SUMMARY stage=figures_md5 run=%d fail=%d total=%d" % (ok, bad, ok + bad))
sys.exit(1 if (bad or ok == 0) else 0)
PYEOF
fi

if [ "${MAKE_PDF:-0}" = "1" ]; then
  "$PY" "$HERE/svg_to_pdf.py" "$OUTDIR" "$OUTDIR/pdf" || exit 1
fi
exit 0
