#!/bin/bash
# @kind: tool
# Paralogs area: data/paralogs -> results/paralogs. Bash 3.2 compatible. Python 3 standard library only.
# Runs offline from the shipped slices, miniprot GFFs and NCBI Gene records; exits non-zero if any stage fails.
# (make_slices.py build/verify/regions need the whole genomes and are NOT run here.)
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
export PYTHONDONTWRITEBYTECODE=1
DATA="${PARALOGS_DATA_DIR:-$ROOT/data/paralogs}"
OUT="${PARALOGS_RESULTS_DIR:-$ROOT/results/paralogs}"
export PARALOGS_DATA_DIR="$DATA" PARALOGS_RESULTS_DIR="$OUT"
mkdir -p "$OUT"
fail=0; ran=0

stage() {  # stage <name> <command...>
  name="$1"; shift
  ran=$((ran+1))
  echo "== $name"
  if "$@"; then :; else echo "FAIL stage=$name" >&2; fail=$((fail+1)); fi
}

md5of() { if command -v md5sum >/dev/null 2>&1; then md5sum < "$1" | cut -c1-32; else md5 -q "$1"; fi; }

same_as_original() {  # compare each output with the md5 of the original step's output
  n=0; bad=0
  while IFS="$(printf '\t')" read -r f ref rest; do
    [ "$f" = "file" ] && continue
    n=$((n+1)); got="$(md5of "$OUT/$f")"
    if [ "$got" = "$ref" ]; then echo "  identical  $f  $got"; else echo "  DIFFERENT  $f  $got (original $ref)"; bad=$((bad+1)); fi
  done < "$DATA/reference_outputs_md5.tsv"
  echo "GUARD_SUMMARY stage=same_as_original run=$n fail=$bad"
  [ "$n" -gt 0 ] && [ "$bad" -eq 0 ]
}

stage check_slices        "$PY" "$HERE/make_slices.py" check
stage paralog_cassette    "$PY" "$HERE/paralog_cassette.py"
for sp in Danio_rerio Oncorhynchus_mykiss Oryzias_latipes; do
  stage "resolve_db_$sp"  "$PY" "$HERE/resolve_db_from_gff.py" "$sp"
done
stage scan_region         "$PY" "$HERE/scan_region.py"
stage same_as_original    same_as_original
stage assign_paralogs     "$PY" "$HERE/assign_paralogs.py"
stage check_values        "$PY" "$HERE/check_values.py"

echo "GUARD_SUMMARY stage=paralogs_run stages=$ran fail=$fail"
if [ "$ran" -eq 0 ] || [ "$fail" -ne 0 ]; then exit 1; fi
exit 0
