#!/usr/bin/env bash
# @kind: tool  one-time setup of the conda environment "cacna1dre" (run once, before run_all.sh --dry)
# Contents: HyPhy 2.5.101 (pinned), R + phytools + ape, numpy, scipy, NCBI datasets CLI. Channels: conda-forge, bioconda.
# Since 2026-11-22 also corHMM 2.8 (step 90, R7) and its dependencies; see below.
# If HyPhy 2.5.101 cannot be installed together with R, the environment is made without HyPhy and step 20 uses the
# HyPhy of environment "platyec" (step 20 stops unless that binary reports 2.5.101).
# bash 3.2 compatible. ASCII only.
ENV_NAME="cacna1dre"
if ! command -v conda >/dev/null 2>&1; then echo "NG: conda is not on PATH"; exit 1; fi
CONDA_BASE="$(conda info --base 2>/dev/null)"
if [ -z "${CONDA_BASE}" ] || [ ! -f "${CONDA_BASE}/etc/profile.d/conda.sh" ]; then echo "NG: conda.sh not found (conda info --base = '${CONDA_BASE}')"; exit 1; fi
. "${CONDA_BASE}/etc/profile.d/conda.sh"
SOLVER="conda"; command -v mamba >/dev/null 2>&1 && SOLVER="mamba"
COMMON="r-base r-phytools r-ape numpy scipy python=3.12 ncbi-datasets-cli"
if conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  echo "environment ${ENV_NAME} already exists (not changed)"
else
  echo "creating ${ENV_NAME} with ${SOLVER} (HyPhy 2.5.101 + R/phytools) ..."
  if ! "${SOLVER}" create -y -n "${ENV_NAME}" -c conda-forge -c bioconda hyphy=2.5.101 ${COMMON}; then
    echo "** could not install hyphy=2.5.101 together with R; making the environment without HyPhy **"
    "${SOLVER}" env remove -y -n "${ENV_NAME}" >/dev/null 2>&1
    if ! "${SOLVER}" create -y -n "${ENV_NAME}" -c conda-forge -c bioconda ${COMMON}; then
      echo "NG: could not create ${ENV_NAME}"; exit 1
    fi
  fi
fi
conda activate "${ENV_NAME}" || { echo "NG: conda activate ${ENV_NAME} failed"; exit 1; }
# ---- R7 (2026-11-22): corHMM 2.8 for step 90. corHMM is not on conda-forge/bioconda; it is pure R (no compiler),
# so its dependencies come from conda-forge with --freeze-installed (nothing already installed may change) and
# corHMM itself from the CRAN source tarball of version 2.8. Skipped when corHMM 2.8 is already installed.
if Rscript -e 'quit(status = as.integer(!(requireNamespace("corHMM", quietly = TRUE) && as.character(packageVersion("corHMM")) == "2.8")))' >/dev/null 2>&1; then
  echo "corHMM 2.8 already installed (not changed)"
else
  BEFORE="$(Rscript -e 'cat(R.version.string, as.character(packageVersion("phytools")), as.character(packageVersion("ape")))' 2>/dev/null)"
  echo "installing the dependencies of corHMM into ${ENV_NAME} (installed packages are frozen) ..."
  if ! conda install -y -n "${ENV_NAME}" --freeze-installed -c conda-forge r-gensa r-nloptr r-rmpfr r-igraph r-phangorn r-viridis r-expm r-numderiv r-corpcor r-mass r-nnet; then
    echo "NG: could not add the corHMM dependencies without changing installed packages (send these lines to the author)"; exit 1
  fi
  AFTER="$(Rscript -e 'cat(R.version.string, as.character(packageVersion("phytools")), as.character(packageVersion("ape")))' 2>/dev/null)"
  if [ "${BEFORE}" != "${AFTER}" ]; then echo "NG: R/phytools/ape changed: '${BEFORE}' -> '${AFTER}' (send these lines to the author)"; exit 1; fi
  echo "installing corHMM 2.8 from the CRAN source tarball ..."
  Rscript -e 'u <- c("https://cloud.r-project.org/src/contrib/corHMM_2.8.tar.gz", "https://cloud.r-project.org/src/contrib/Archive/corHMM/corHMM_2.8.tar.gz"); f <- tempfile(fileext = ".tar.gz"); ok <- FALSE
for (x in u) { r <- try(download.file(x, f, quiet = TRUE, mode = "wb"), silent = TRUE); if (!inherits(r, "try-error") && file.exists(f) && file.size(f) > 10000) { ok <- TRUE; cat("downloaded", x, "
"); break } }
if (!ok) stop("could not download corHMM_2.8.tar.gz from CRAN")
install.packages(f, repos = NULL, type = "source")
if (as.character(packageVersion("corHMM")) != "2.8") stop("corHMM is not 2.8 after installation")' || { echo "NG: corHMM 2.8 could not be installed (send these lines to the author)"; exit 1; }
fi
echo "---- versions in ${ENV_NAME} ----"
ng=0
HY="$(bash "$(dirname "$0")/lib/hyphy_bin.sh")" && echo "hyphy    : ${HY} : $("${HY}" --version 2>&1 | grep -i hyphy | head -1)" || { echo "hyphy    : NOT FOUND (neither in ${ENV_NAME} nor in platyec)"; ng=1; }
Rscript -e 'cat("R        :", R.version.string, "\n"); cat("phytools :", as.character(packageVersion("phytools")), "\n"); cat("ape      :", as.character(packageVersion("ape")), "\n"); cat("corHMM   :", as.character(packageVersion("corHMM")), "\n")' || ng=1
python3 -c 'import sys,numpy,scipy; print("python   :", sys.version.split()[0]); print("numpy    :", numpy.__version__); print("scipy    :", scipy.__version__)' || ng=1
datasets --version || ng=1
if [ "${ng}" -eq 0 ]; then echo "SETUP OK"; else echo "SETUP NG (send the lines above to the author)"; exit 1; fi
