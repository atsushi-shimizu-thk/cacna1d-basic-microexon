#!/bin/bash
# @kind: tool
# Junctions area: human and mouse splice-junction counting at the CACNA1D / Cacna1d cassette.
# Order: human detect -> tissue table (Table 2) -> PSI -> mouse detect (30 nt, then 29-31 nt)
#        -> committable slim copies -> manuscript numbers.
# Inputs : data/junctions/   Outputs: results/junctions/  (full detector outputs in
#          results/junctions/full/, git-ignored because of size)
# Python 3 standard library only. Bash 3.2 compatible. Exits non-zero on any failure.
set -eu
set -o pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
D="${JX_DATA:-$ROOT/data/junctions}"
R="${JX_RESULTS:-$ROOT/results/junctions}"
F="$R/full"
mkdir -p "$R" "$F"
export JX_DATA="$D" JX_RESULTS="$R" JX_FULL="$F" PYTHONDONTWRITEBYTECODE=1

stage() { # name, then command
  name="$1"; shift
  echo "==== $name"
  if ! "$@"; then echo "GUARD_SUMMARY stage=$name fail=1"; echo "FAILED: $name" >&2; exit 1; fi
}
need() { # file must exist and be non-empty
  if [ ! -s "$1" ]; then echo "GUARD_SUMMARY stage=check fail=1 missing=$1"; exit 1; fi
}

for f in jx_gtexv2.tsv.gz jx_srav3h.tsv.gz jx_srav1m.tsv.gz samples_gtexv2.tsv.gz \
         hg38_chr3_CACNA1D_slice.fa.gz mm39_chr14_Cacna1d_slice.fa.gz; do need "$D/$f"; done

# 1. human detector (GTEx v2 + SRAv3h, hg38 chr3), defaults = 30 nt, consensus IFVDQKERTL
stage human_detect "$PY" "$HERE/detect.py" --jx "$D/jx_gtexv2.tsv.gz" "$D/jx_srav3h.tsv.gz" \
      --chrom "$D/hg38_chr3_CACNA1D_slice.fa.gz" --out "$F/human_detect.json"
need "$F/human_detect.json"
stage human_slim "$PY" "$HERE/slim_detect.py" "$F/human_detect.json" "$R/human_detect.json"

# 2. Table 2 (tissue table) + its five self-checks
stage tissue_selftest "$PY" "$HERE/tissue_table.py" --selftest
echo "==== tissue_table"
"$PY" "$HERE/tissue_table.py" > "$R/tissue_table.json.tmp" || { echo "GUARD_SUMMARY stage=tissue_table fail=1"; exit 1; }
mv "$R/tissue_table.json.tmp" "$R/tissue_table.json"
need "$R/tissue_table.json"
"$PY" -c 'import json,sys; d=json.load(open(sys.argv[1])); n=len(d["rows"]); print("GUARD_SUMMARY stage=tissue_table run=%d fail=0 tissues=%d distinct_samples=%d" % (n, d["n_tissues"], d["samples_distinct"])); sys.exit(0 if n else 1)' "$R/tissue_table.json"

# 3. PSI (human)
stage psi "$PY" "$HERE/psi.py" --jx "$D/jx_gtexv2.tsv.gz" "$D/jx_srav3h.tsv.gz" --out "$R/psi.json"
need "$R/psi.json"

# 4. mouse (SRAv1M only; mm39 chr14). Same 30-nt detector with its defaults, then 29-31 nt rescan.
stage mouse_detect_30nt "$PY" "$HERE/detect.py" --jx "$D/jx_srav1m.tsv.gz" \
      --chrom "$D/mm39_chr14_Cacna1d_slice.fa.gz" --out "$F/mouse_detect_30nt.json"
need "$F/mouse_detect_30nt.json"
stage mouse_slim "$PY" "$HERE/slim_detect.py" "$F/mouse_detect_30nt.json" "$R/mouse_detect_30nt.json"
stage mouse_detect_29to31nt "$PY" "$HERE/mouse_detect.py" --jx "$D/jx_srav1m.tsv.gz" \
      --chrom "$D/mm39_chr14_Cacna1d_slice.fa.gz" --out "$R/mouse_detect_29to31nt.json"
need "$R/mouse_detect_29to31nt.json"

# 5. manuscript numbers (calibration as exons and pairs, PSI with per-junction reads)
stage report_numbers "$PY" "$HERE/report_numbers.py"
need "$R/numbers.json"
# 5b. human locus facts on the hg38 slice (coordinates, sequence, the G- and H-type exons)
stage check_locus "$PY" "$HERE/check_locus.py"
# 6. destructive tests on perturbed copies of the real inputs (main 2.5, 5.8)
stage destructive_tests "$PY" "$HERE/destructive_tests.py"
need "$R/destructive_tests.json"
echo "==== junctions: all stages passed"
