# @kind: tool
"""Repo-relative default paths for the ledger area (override with env vars)."""
import os

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DATA = os.environ.get("LEDGER_DATA_DIR", os.path.join(ROOT, "data", "ledger"))
RESULTS = os.environ.get("LEDGER_RESULTS_DIR", os.path.join(ROOT, "results", "ledger"))
# Ledger read by the downstream scripts (the committed 52-taxon ledger; run.sh first
# checks that build_ledger52.py rebuilds it byte-identically).
LEDGER52 = os.environ.get("LEDGER52", os.path.join(DATA, "ledger52.tsv"))
# The fixed 52-leaf panel topology, shared by branch_opportunity.py and sankoff52.py.
TREE52 = os.environ.get("LEDGER_TREE52", os.path.join(DATA, "tree52.nwk"))


def read_tree52(path=None):
    """Return the Newick string of the panel tree (file content without its final newline)."""
    with open(path or TREE52, encoding="ascii") as fh:
        t = fh.read()
    return t[:-1] if t.endswith("\n") else t


def data(name):
    return os.path.join(DATA, name)


def result(name):
    os.makedirs(RESULTS, exist_ok=True)
    return os.path.join(RESULTS, name)
