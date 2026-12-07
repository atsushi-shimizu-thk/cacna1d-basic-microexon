# @kind: tool  config for cacna1d_jme2_rerun (ASCII only: macOS bash 3.2)
PKG_NAME="cacna1d_jme2_rerun (HyPhy rerun + Mk ancestral states + R7 correlated evolution)"
CONDA_ENV="${CONDA_ENV-cacna1dre}"
REQUIRED_TOOLS="${REQUIRED_TOOLS-python3 Rscript datasets}"
REQUIRED_INPUTS="inputs/CACNA1D_NT.hyphy.fna inputs/tree52.nwk inputs/ledger52.tsv inputs/sankoff52.json inputs/fixed15.nwk inputs/expected_md5.tsv inputs/taxon_aliases.tsv inputs/timetree_substitutes.tsv"
DROPBOX_OUT=""   # archived copy: outputs stay in results/
DRY_LIMIT=3
export PYTHONDONTWRITEBYTECODE=1
