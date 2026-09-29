#!/usr/bin/env python3
# @kind: tool
"""Shared helpers for the junctions area.

- Guard, cfg, tr, rc, CODON, COMP: the subset of the original package helper module used by
  psi.py and mouse_detect.py (logic unchanged; cfg reads environment variables with the
  defaults that the original package config file held, instead of parsing that file).
- OffsetSeq / load_slice: read a locus slice FASTA (made by make_slices.py) and index it with
  ABSOLUTE 0-based chromosome coordinates, exactly as the original code indexed the whole
  chromosome string. Any access outside the slice raises, so a slice that is too small
  cannot silently change a result.
- repo paths (REPO, DATA, RES, FULL).
"""
import os, sys, gzip, re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", ".."))
DATA = os.environ.get("JX_DATA", os.path.join(REPO, "data", "junctions"))
RES = os.environ.get("JX_RESULTS", os.path.join(REPO, "results", "junctions"))
FULL = os.environ.get("JX_FULL", os.path.join(RES, "full"))
DRY = os.environ.get("DRY", "0") == "1"


def cfg(name, default=None, cast=str):
    v = os.environ.get(name)
    if v is None or v == "":
        if default is None: sys.exit("missing setting %s" % name)
        return default
    return cast(v)


class Guard:
    def __init__(self, label): self.label = label; self.run = 0; self.skip = 0; self.fail = 0; self.na = 0

    def summary(self):
        total = self.run + self.skip + self.fail + self.na
        print()
        print("GUARD_SUMMARY stage=%s run=%d skip=%d fail=%d na=%d total=%d"
              % (self.label, self.run, self.skip, self.fail, self.na, total))
        if self.fail > 0: print("FAIL: %d failures." % self.fail); return 1
        if total == 0: print("FAIL: nothing processed."); return 1
        return 0


CODON = {}; _b = 'TCAG'; _aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for _i, _c1 in enumerate(_b):
    for _j, _c2 in enumerate(_b):
        for _k, _c3 in enumerate(_b): CODON[_c1 + _c2 + _c3] = _aa[_i * 16 + _j * 4 + _k]
COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]
def tr(s): return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


class OffsetSeq:
    """Upper-cased slice of one chromosome, indexed by absolute 0-based coordinates."""
    def __init__(self, name, offset, seq):
        self.name = name; self.offset = offset; self.seq = seq

    def __len__(self): return len(self.seq)

    def __bool__(self): return len(self.seq) > 0

    def __getitem__(self, k):
        if not isinstance(k, slice) or k.step not in (None, 1):
            raise TypeError("OffsetSeq supports seq[start:stop] only")
        a = k.start; b = k.stop
        if a is None or b is None or a < self.offset or b > self.offset + len(self.seq) or a < 0:
            raise IndexError("coordinates %s-%s outside the shipped slice %s:%d-%d"
                             % (a, b, self.name, self.offset, self.offset + len(self.seq)))
        return self.seq[a - self.offset:b - self.offset]


def load_slice(path):
    """Return (chrom_name, OffsetSeq) for a slice FASTA written by make_slices.py."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        head = fh.readline()
        if not head.startswith(">"): sys.exit("FAIL not a FASTA slice: %s" % path)
        m = re.search(r"offset=(\d+)", head)
        if not m: sys.exit("FAIL slice header lacks offset=: %s" % path)
        name = head[1:].split()[0]
        seq = "".join(l.strip() for l in fh if not l.startswith(">")).upper()
    return name, OffsetSeq(name, int(m.group(1)), seq)


def comp_name(path, prefix="jx_"):
    """jx_gtexv2.tsv(.gz) -> gtexv2 (the original took basename[3:-4] of jx_*.tsv)."""
    b = os.path.basename(path)
    for suf in (".tsv.gz", ".tsv"):
        if b.endswith(suf): b = b[:-len(suf)]; break
    return b[len(prefix):] if b.startswith(prefix) else b
