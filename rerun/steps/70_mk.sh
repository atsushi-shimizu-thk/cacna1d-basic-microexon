#!/usr/bin/env bash
# @kind: tool  step 70: Mk fits and marginal ancestral states (R phytools). Not reduced in --dry (it is light).
cd "$(dirname "$0")/.." || exit 1
if [ "${DRY:-0}" = "1" ]; then OUT="results/dry"; else OUT="results/run"; fi
TT="${OUT}/tree52_timetree.nwk"; [ -s "${TT}" ] || TT="NA"
if [ ! -s "${OUT}/tree52_unit.nwk" ]; then
  echo "FAIL ${OUT}/tree52_unit.nwk missing (step 60 writes it)"
  echo "GUARD_SUMMARY stage=70_mk run=0 skip=0 fail=1 na=0 total=1"; exit 1
fi
Rscript lib/mk.R inputs/ledger52.tsv "${OUT}/mk" "${TT}" "${OUT}/tree52_unit.nwk"
