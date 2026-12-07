#!/usr/bin/env bash
# @kind: tool  step 90 (R7): correlated evolution of net charge > 0 and electroreception (corHMM: M0, M0h, M1, M2;
# parametric bootstrap under the best independent model; stochastic maps). Rules: README section 4c.
# --dry: same path, 20 simulations and 10 maps, and prints the estimated time of the full run.
# Results go to a new folder named by a fingerprint of the code and inputs; an earlier result is never overwritten.
# In the real run, a finished folder with the same fingerprint is reused (exit 64 = kept).
cd "$(dirname "$0")/.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [ "${DRY:-0}" = "1" ]; then OUT="results/dry"; MODE="dry"; else OUT="results/run"; MODE="run"; fi
TT="${OUT}/tree52_timetree.nwk"
if [ ! -s "${TT}" ]; then
  echo "FAIL ${TT} missing (step 60 writes it)"
  echo "GUARD_SUMMARY stage=90_pagel run=0 skip=0 fail=1 na=0 total=1"; exit 1
fi
if ! Rscript -e 'suppressPackageStartupMessages(library(corHMM))' >/dev/null 2>&1; then
  echo "FAIL R package corHMM is not installed in this environment -> run once: bash 00_setup_env.sh"
  echo "GUARD_SUMMARY stage=90_pagel run=0 skip=0 fail=1 na=0 total=1"; exit 1
fi
FP=$(python3 -c 'import hashlib,sys,os
h=hashlib.md5()
for p in sys.argv[1:4]: h.update(open(p,"rb").read())
for k in ("R7_NSIM","R7_NMAP","R7_NSTART"): h.update((k+"="+os.environ.get(k,"")+";").encode())
h.update(sys.argv[4].encode()); print(h.hexdigest()[:12])' lib/pagel.R inputs/ledger52.tsv "${TT}" "${MODE}")
BASE="${OUT}/r7"; mkdir -p "${BASE}"
STAMP=$(date +%Y%m%d_%H%M%S)
if [ "${MODE}" = "run" ] && [ -f "${BASE}/${FP}/DONE" ]; then
  echo "kept: ${BASE}/${FP} was made from the same code and inputs (DONE $(cat "${BASE}/${FP}/DONE"))"
  echo "GUARD_SUMMARY stage=90_pagel run=0 skip=1 fail=0 na=0 total=1"; exit 64
fi
if [ "${MODE}" = "dry" ]; then DEST="${BASE}/dry_${STAMP}_${FP}"; else DEST="${BASE}/${FP}"; fi
if [ -d "${DEST}" ]; then mv "${DEST}" "${DEST}_unfinished_${STAMP}"; echo "an unfinished earlier attempt was moved to ${DEST}_unfinished_${STAMP}"; fi
echo "output: ${DEST}"
Rscript lib/pagel.R inputs/ledger52.tsv "${DEST}" "${TT}" "${MODE}"
rc=$?
if [ "${rc}" -eq 0 ]; then date '+%Y-%m-%d %H:%M:%S' > "${DEST}/DONE"; printf '%s\n' "${DEST}" > "${BASE}/LATEST_${MODE}.txt"; fi
exit "${rc}"
