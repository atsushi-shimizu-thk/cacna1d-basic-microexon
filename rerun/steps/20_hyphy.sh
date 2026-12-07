#!/usr/bin/env bash
# @kind: tool  HyPhy rerun (aBSREL x2, BUSTED, RELAX x10) on the 15-taxon alignment with the fixed species topology
# Options are the same as steps 40/45 of August (none added). Branch lengths are estimated by HyPhy.
# --dry: the same 4 commands on codons 1-300 of the same alignment.
# bash 3.2 compatible. ASCII only.
cd "$(dirname "$0")/.." || exit 1
GUARD_LABEL="20_hyphy"; . ./_guard.sh
: "${HYPHY_EXPECT:=2.5.101}"
if [ "${DRY:-0}" = "1" ]; then OUT="results/dry"; else OUT="results/run"; fi
H="${OUT}/hyphy"; LAB="${H}/labeled"; mkdir -p "${H}" logs
HY="$(bash lib/hyphy_bin.sh)" || { echo "FAIL hyphy binary not found (env cacna1dre or platyec)"; guard_count fail; guard_summary; exit 1; }
VER="$("${HY}" --version 2>&1 | grep -i 'HYPHY' | head -1)"
echo "hyphy binary : ${HY}"
echo "hyphy version: ${VER}"
case "${VER}" in
  *"${HYPHY_EXPECT}"*) echo "version check: OK (expected ${HYPHY_EXPECT})" ;;
  *) if [ "${ALLOW_HYPHY_VERSION_MISMATCH:-0}" = "1" ]; then
       echo "version check: MISMATCH (expected ${HYPHY_EXPECT}) -- allowed by ALLOW_HYPHY_VERSION_MISMATCH=1 (test only)"
     else
       echo "FAIL version check: expected HyPhy ${HYPHY_EXPECT}. Nothing was run."; guard_count fail; guard_summary; exit 1
     fi ;;
esac

ALN="inputs/CACNA1D_NT.hyphy.fna"
if [ "${DRY:-0}" = "1" ]; then
  python3 - "${ALN}" "${H}/aln_dry_codons1-300.fna" <<'PY' || { echo "FAIL could not cut the dry alignment"; guard_count fail; guard_summary; exit 1; }
import sys, os
h=None; out=[]; buf=[]
def flush():
    if h is not None: out.append(">%s\n%s\n" % (h, "".join(buf)[:900]))
for ln in open(sys.argv[1]):
    ln=ln.strip()
    if ln.startswith(">"):
        flush(); h=ln[1:]; buf=[]
    elif ln: buf.append(ln)
flush(); txt="".join(out)
if not (os.path.exists(sys.argv[2]) and open(sys.argv[2]).read()==txt):   # unchanged file is left alone (its mtime is an input)
    open(sys.argv[2],"w").write(txt)
PY
  ALN="${H}/aln_dry_codons1-300.fna"
fi
for k in FG CONF RELAX; do
  [ -s "${LAB}/CACNA1D.${k}.nwk" ] || { echo "FAIL labelled tree missing: ${LAB}/CACNA1D.${k}.nwk (step 10 writes it)"; guard_count fail; guard_summary; exit 1; }
done

CMDLOG="${H}/commands.txt"; : > "${CMDLOG}.new"
TOLTSV="${H}/numerical_tolerance.tsv"; printf 'analysis\tENV_TOLERATE_NUMERICAL_ERRORS_used\tlargest_reported_difference\n' > "${TOLTSV}.new"
run_one(){  # $1=name  $2=method  $3=tree  $4=option name (--branches|--test)  $5=tag
  name="$1"; method="$2"; tree="$3"; optn="$4"; tag="$5"
  json="${H}/CACNA1D.${name}.json"; log="logs/hyphy_${name}.$( [ "${DRY:-0}" = "1" ] && echo dry || echo run ).log"
  echo "\"${HY}\" ${method} --alignment ${ALN} --tree ${tree} ${optn} ${tag} --output ${json}" >> "${CMDLOG}.new"
  if need_recompute "${json}" "${ALN}" "${tree}"; then
    echo "run  ${name} ($(guard_reason))  start $(date '+%H:%M:%S')"
    rm -f "${json}" "${log}.attempt1"
    tol="no"
    "${HY}" "${method}" --alignment "${ALN}" --tree "${tree}" "${optn}" "${tag}" --output "${json}" > "${log}" 2>&1
    rc=$?
    # Rule 10 (README section 4, written before the real run): only when HyPhy stops with its own numerical
    # self-check ("Internal error in ComputeBranchCache ... TOLERATE_NUMERICAL_ERRORS"), the same command is run
    # once more with ENV="TOLERATE_NUMERICAL_ERRORS=1;" (HyPhy's documented remedy). Nothing else changes.
    if [ "${rc}" -ne 0 ] && grep -q "Internal error in ComputeBranchCache" "${log}" && grep -q "TOLERATE_NUMERICAL_ERRORS" "${log}"; then
      echo "     ${name}: HyPhy stopped at its numerical self-check; running once more with ENV=TOLERATE_NUMERICAL_ERRORS=1;"
      grep -o "reversible model cached likelihood = *[-0-9.eE+]*, directly computed likelihood = *[-0-9.eE+]*" "${log}" | head -1 | sed 's/^/     first attempt: /'
      mv "${log}" "${log}.attempt1"; rm -f "${json}"; tol="yes"
      echo "\"${HY}\" ENV=\"TOLERATE_NUMERICAL_ERRORS=1;\" ${method} --alignment ${ALN} --tree ${tree} ${optn} ${tag} --output ${json}   # second attempt of ${name}" >> "${CMDLOG}.new"
      "${HY}" ENV="TOLERATE_NUMERICAL_ERRORS=1;" "${method}" --alignment "${ALN}" --tree "${tree}" "${optn}" "${tag}" --output "${json}" > "${log}" 2>&1
      rc=$?
    fi
    if [ "${rc}" -eq 0 ] && [ -s "${json}" ] && python3 -c "import json,sys; json.load(open(sys.argv[1]))" "${json}" 2>/dev/null; then
      # largest relative difference between cached and directly computed likelihood reported in the log(s)
      rel="$(cat "${log}" "${log}.attempt1" 2>/dev/null | python3 lib/numdiff.py)"
      printf '%s\t%s\t%s\n' "${name}" "${tol}" "${rel}" >> "${TOLTSV}.new"
      case "${rel}" in
        TOO_LARGE*) echo "FAIL ${name}: numerical difference above the bound of rule 10 (${rel}); the JSON is kept as ${json}.rejected"
                    mv "${json}" "${json}.rejected"; guard_count fail; return ;;
      esac
      GUARD_PARAMS="${method} ${optn} ${tag} hyphy=${VER} tolerate_numerical_errors=${tol}" write_provenance "${json}" "${ALN}" "${tree}"
      echo "ok   ${name}  end $(date '+%H:%M:%S')  (ENV=TOLERATE_NUMERICAL_ERRORS used: ${tol}; ${rel})"; guard_count run
    else
      echo "FAIL ${name} (rc=${rc}); last lines of ${log}:"; tail -8 "${log}" | sed 's/^/     /'
      rm -f "${json}"; guard_count fail
    fi
  else
    echo "keep ${name} (up to date)"; guard_count skip
    grep "^${name}	" "${TOLTSV}" >> "${TOLTSV}.new" 2>/dev/null
  fi
}
run_one aBSREL_FG   aBSREL "${LAB}/CACNA1D.FG.nwk"    --branches Foreground
run_one aBSREL_CONF aBSREL "${LAB}/CACNA1D.CONF.nwk"  --branches Foreground
run_one BUSTED      BUSTED "${LAB}/CACNA1D.FG.nwk"    --branches Foreground
# RELAX: N independent runs of the same command (README rule 11, written 2026-11-19 before these runs).
# RELAX starts from a random point (defaults grid-size 250, starting-points 1) and two single runs on 2026-11-19
# gave different K. Every run is kept under its own name; nothing is overwritten.
NREP="${RELAX_NREP:-10}"; [ "${DRY:-0}" = "1" ] && NREP=2      # RELAX_NREP is for tests only; the rule is 10
if [ -s "${H}/CACNA1D.RELAX.json" ]; then        # the single run made before rule 11: kept, renamed, not counted
  mv "${H}/CACNA1D.RELAX.json" "${H}/CACNA1D.RELAX_single_run_before_rule11.json"
  [ -e "${H}/CACNA1D.RELAX.json.provenance" ] && mv "${H}/CACNA1D.RELAX.json.provenance" "${H}/CACNA1D.RELAX_single_run_before_rule11.json.provenance"
  echo "kept the earlier single RELAX run as CACNA1D.RELAX_single_run_before_rule11.json"
fi
i=1
while [ "${i}" -le "${NREP}" ]; do
  r="$(printf 'r%02d' "${i}")"
  run_one "RELAX_${r}" RELAX "${LAB}/CACNA1D.RELAX.nwk" --test Test
  i=$((i+1))
done
echo "${NREP}" > "${H}/relax_n_replicates.txt"
mv "${CMDLOG}.new" "${CMDLOG}"; mv "${TOLTSV}.new" "${TOLTSV}"
echo "hyphy_version	${VER}" > "${H}/hyphy_version.txt"
echo "--- command lines ---"; cat "${CMDLOG}"
GUARD_ALLOW_ALL_SKIP=1 guard_summary
