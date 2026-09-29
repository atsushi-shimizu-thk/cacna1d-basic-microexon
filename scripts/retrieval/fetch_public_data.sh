#!/bin/bash
# @kind: tool
# Re-download the public inputs of this repository from their sources (NOT run by reproduce/run_offline.sh).
# The shipped inputs under data/ are what every number was computed from; md5 of the originals are in
# data/*/MANIFEST.tsv and data/structure/SOURCES.tsv. Public records change (a re-download of MonDom5,
# GCF_000002295.2, on 2026-09-29 returned a compressed file 2.9% larger than on 2026-09-04), so a fresh
# download is expected to differ in bytes; compare sequences, not files.
# Usage: bash scripts/retrieval/fetch_public_data.sh <out_dir> [genomes|junctions|structures|all]
# Needs: curl; for genomes, NCBI datasets (https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/).
# Bash 3.2 compatible.
set -u
OUT="${1:?usage: fetch_public_data.sh <out_dir> [genomes|junctions|structures|all]}"; WHAT="${2:-all}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
mkdir -p "$OUT"; fail=0; n=0
get() { # url, file
  n=$((n+1)); curl -sS -L --fail --retry 2 --max-time 7200 -o "$2" "$1" || { echo "FAILED: $1"; fail=$((fail+1)); }
}
if [ "$WHAT" = "structures" ] || [ "$WHAT" = "all" ]; then
  mkdir -p "$OUT/structure"
  for id in 7UHF 7UHG 8E59 8E5A; do get "https://files.rcsb.org/download/${id}.cif" "$OUT/structure/${id}.cif"; done
fi
if [ "$WHAT" = "junctions" ] || [ "$WHAT" = "all" ]; then
  mkdir -p "$OUT/junctions"; S="https://snaptron.cs.jhu.edu"
  get "$S/gtexv2/snaptron?regions=CACNA1D" "$OUT/junctions/jx_gtexv2.tsv"
  get "$S/srav3h/snaptron?regions=CACNA1D" "$OUT/junctions/jx_srav3h.tsv"
  get "$S/srav1m/snaptron?regions=Cacna1d" "$OUT/junctions/jx_srav1m.tsv"
  get "$S/gtexv2/samples?all=1"            "$OUT/junctions/samples_gtexv2.tsv"
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr3.fa.gz" "$OUT/junctions/hg38_chr3.fa.gz"
  get "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/chromosomes/chr14.fa.gz" "$OUT/junctions/mm39_chr14.fa.gz"
  echo "locus slices: python3 scripts/junctions/make_slices.py (see docs/junctions.md)"
fi
if [ "$WHAT" = "genomes" ] || [ "$WHAT" = "all" ]; then
  mkdir -p "$OUT/genomes"
  command -v datasets >/dev/null 2>&1 || { echo "NCBI datasets not found; genomes skipped"; fail=$((fail+1)); }
  if command -v datasets >/dev/null 2>&1; then
    # accession column of Table S1; GCA_/GCF_ assemblies through datasets, the rest listed for manual retrieval
    tail -n +2 "$ROOT/data/ledger/table_s1_source.tsv" | cut -f5 | sort -u | while IFS= read -r acc; do
      case "$acc" in
        GCA_*|GCF_*) n=$((n+1)); datasets download genome accession "$acc" --include genome,seq-report \
                        --filename "$OUT/genomes/${acc}.zip" >/dev/null 2>&1 || echo "FAILED: $acc" ;;
        MF959522.1) curl -sS -L --fail -o "$OUT/genomes/MF959522.1.fa" \
                        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MF959522.1&rettype=fasta&retmode=text" \
                        || echo "FAILED: $acc" ;;
        *) echo "manual: $acc (WGS project; https://www.ncbi.nlm.nih.gov/Traces/wgs/${acc})" ;;
      esac
    done
  fi
fi
echo "GUARD_SUMMARY stage=fetch_public_data requested=$n fail=$fail"
[ "$fail" -eq 0 ]
