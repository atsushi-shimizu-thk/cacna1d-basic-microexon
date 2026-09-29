#!/usr/bin/env python3
# @kind: tool
"""Repo-relative paths and small I/O helpers for the paralogs area.

DATA    data/paralogs     (override: PARALOGS_DATA_DIR)
RESULTS results/paralogs  (override: PARALOGS_RESULTS_DIR)
"""
import gzip, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.environ.get("PARALOGS_DATA_DIR", os.path.join(REPO, "data", "paralogs"))
RESULTS = os.environ.get("PARALOGS_RESULTS_DIR", os.path.join(REPO, "results", "paralogs"))
sys.path.insert(0, os.path.join(REPO, "scripts", "common"))

GFF_DIR = os.path.join(DATA, "miniprot_gff")          # miniprot outputs on the three whole genomes
ANNOT_DIR = os.path.join(DATA, "refseq_gene_lines")   # cacna1da/db gene lines of the RefSeq GFF3
REGION_DIR = os.path.join(DATA, "ncbi_gene_regions")  # NCBI Gene sequence downloads (datasets gene)
SLICE_DIR = os.path.join(DATA, "slices")              # genome slices (see make_slices.py)

PIGEON = "IFVRKKERWL"   # reference decapeptide used only to rank candidate windows


def readfa(path):
    """(name, sequence) for every record of a FASTA (plain or .gz); name = first word of the header."""
    op = gzip.open if path.endswith(".gz") else open
    name = None; buf = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None: yield name, "".join(buf)
                name = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip())
    if name is not None: yield name, "".join(buf)


def read_headers(path):
    """Full header lines (without '>') of a FASTA (plain or .gz)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return [ln[1:].rstrip("\n") for ln in fh if ln.startswith(">")]


class SliceStore(object):
    """Genome slices written by make_slices.py. Header:
       >CONTIG offset=<0-based> start=<1-based> end=<1-based incl.> length=<bp> assembly=<acc> chromosome=<name>
    get(contig, st, en) returns genome[st-1:en] (1-based, inclusive), exactly as a slice of the
    whole contig would; it raises if [st, en] is not inside one shipped slice, so a slice that is
    too small can never pass silently."""

    def __init__(self, path):
        self.path = path; self.rec = {}; self.chrom = {}
        heads = read_headers(path)
        seqs = list(readfa(path))
        if len(heads) != len(seqs): raise ValueError("bad slice file %s" % path)
        for h, (name, seq) in zip(heads, seqs):
            kv = dict(re.findall(r"(\w+)=(\S+)", h))
            st = int(kv["start"]); en = int(kv["end"])
            if len(seq) != en - st + 1 or int(kv["offset"]) != st - 1:
                raise ValueError("slice length/offset mismatch: %s" % h)
            self.rec.setdefault(name, []).append((st, en, seq))
            self.chrom[name] = kv.get("chromosome", "")

    def covers(self, contig, st, en):
        return any(a <= st and en <= b for a, b, _ in self.rec.get(contig, []))

    def get(self, contig, st, en):
        for a, b, s in self.rec.get(contig, []):
            if a <= st and en <= b:
                return s[st - a:en - a + 1]
        raise KeyError("no shipped slice covers %s:%d-%d (%s)" % (contig, st, en, self.path))
