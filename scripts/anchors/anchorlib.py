# @kind: tool
# -*- coding: utf-8 -*-
"""Shared helpers for the anchors area (section 5.5 of the manuscript).

Ported from the original analysis packages (T7 `_audit/audit_downstream_anchor.py`,
R2 `lib/_common.py`, R2 `lib/_scan.py`). The sequence logic is unchanged; the only
difference is where sequence comes from: the originals streamed whole genome
assemblies, this repository reads per-taxon slices (`data/anchors/slices/`) through
`read_contigs()`, which returns objects that index like the full contig string and
raise if a read falls outside the shipped slice.
"""
import gzip, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DATA = os.environ.get("ANCHORS_DATA_DIR") or os.path.join(ROOT, "data", "anchors")
RESULTS = os.environ.get("ANCHORS_RESULTS_DIR") or os.path.join(ROOT, "results", "anchors")
GFF_DIR = os.path.join(DATA, "miniprot")
SLICE_DIR = os.path.join(DATA, "slices")

LEFT = 1262      # human insertion point = residues 1262/1263 (config HUMAN_INSERT_LEFT)
MAXI = 60000     # config MAX_INTRON

# ---- codon table, translation, reverse complement (identical in T7 and R2) ----
CODON = {}
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, c1 in enumerate(_B):
    for j, c2 in enumerate(_B):
        for k, c3 in enumerate(_B):
            CODON[c1 + c2 + c3] = _AA[i * 16 + j * 4 + k]
COMP = str.maketrans("ACGTN", "TGCAN")
def tr(s): return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
def rc(s): return s.translate(COMP)[::-1]
def charge(p): return sum(1 for c in p if c in "KR") - sum(1 for c in p if c in "DE")


def parse_gff(path):
    """miniprot GFF -> {mRNA id: {contig, strand, parts[(start,end,qstart,qend)], score}}."""
    mrnas = {}; cur = None
    for ln in open(path):
        if ln.startswith("#") or not ln.strip(): continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9: continue
        if f[2] == "mRNA":
            m = re.search(r'ID=([^;]+)', f[8]); cur = m.group(1) if m else None
            if cur: mrnas[cur] = {"contig": f[0], "strand": f[6], "parts": [],
                                  "score": float(f[5]) if f[5] not in (".", "") else 0.0}
        elif f[2] == "CDS" and cur:
            m = re.search(r'Target=\S+\s+(\d+)\s+(\d+)', f[8])
            qs, qe = (int(m.group(1)), int(m.group(2))) if m else (None, None)
            mrnas[cur]["parts"].append((int(f[3]), int(f[4]), qs, qe))
    return mrnas


def loci_of(mrnas):
    """A-C intervals by the bracket rule of T7 30_bracket_scan.py (same order).
    Also keeps the genomic start of the downstream exon (cstart)."""
    loci = []; seen = []
    for rid, m in sorted(mrnas.items(), key=lambda kv: -kv[1]["score"]):
        parts = sorted(m["parts"], key=lambda x: x[0], reverse=(m["strand"] == "-"))
        for i in range(len(parts) - 1):
            a = parts[i]; c = parts[i + 1]
            if a[2] is None or c[2] is None: continue
            if not (a[3] == LEFT and c[2] == LEFT + 1): continue
            if m["strand"] == "+": lo, hi, cstart = a[1], c[0] - 1, c[0]
            else:                  lo, hi, cstart = c[1], a[0] - 1, c[1]
            key = (m["contig"], lo, hi)
            if key not in seen:
                seen.append(key)
                loci.append(dict(rid=rid, contig=m["contig"], strand=m["strand"], lo=lo, hi=hi,
                                 cstart=cstart, score=m["score"],
                                 exonA=(a[0], a[1]), exonC=(c[0], c[1])))
            break
    return loci


# ---- genome table (label -> source package, accession, genome file) ----
def genome_table():
    out = {}
    for i, ln in enumerate(open(os.path.join(DATA, "genomes.tsv"), encoding="utf-8")):
        if i == 0 or not ln.strip(): continue
        f = ln.rstrip("\n").split("\t")
        out[f[0]] = dict(label=f[0], species=f[1], source=f[2], accession=f[3],
                         genome_file=f[4], genome_bytes=f[5])
    return out


# ---- slices ----
class SliceSeq(object):
    """Stands in for one full contig string. Holds one or more (start0, seq) segments
    (0-based start, upper-case sequence). s[a:b] returns exactly what the full contig
    string would return, provided [a,b) lies inside one segment (or is clipped by the
    contig end, as Python slicing would be); anything else raises."""
    def __init__(self, name, contig_length):
        self.name = name; self.L = contig_length; self.segs = []
    def add(self, start0, seq): self.segs.append((start0, seq))
    def __len__(self): return self.L
    def __getitem__(self, k):
        if not isinstance(k, slice) or k.step not in (None, 1):
            raise TypeError("SliceSeq supports s[a:b] only")
        a = 0 if k.start is None else k.start
        b = self.L if k.stop is None else k.stop
        if a < 0 or b < 0:
            raise IndexError("negative index on %s (%s:%s)" % (self.name, a, b))
        a2, b2 = min(a, self.L), min(b, self.L)
        if b2 <= a2: return ""
        for s0, seq in self.segs:
            if s0 <= a2 and b2 <= s0 + len(seq):
                return seq[a2 - s0:b2 - s0]
        raise IndexError("read %s:%d-%d falls outside the shipped slice" % (self.name, a2 + 1, b2))


def slice_path(label): return os.path.join(SLICE_DIR, label + ".fa.gz")


def read_contigs(label, needed):
    """Replacement for the original read_contigs(genome_path, needed): returns
    {contig: SliceSeq} for the requested contigs that are present in the slice file."""
    needed = set(needed); out = {}
    name = None; buf = []; hdr = None
    def flush():
        if hdr is None: return
        c, s0, L = hdr
        if c in needed:
            out.setdefault(c, SliceSeq(c, L)).add(s0, "".join(buf).upper())
    with gzip.open(slice_path(label), "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                flush(); buf = []
                t = line[1:].split()
                kv = dict(x.split("=", 1) for x in t[1:])
                hdr = (t[0], int(kv["start"]) - 1, int(kv["contig_length"]))
            else:
                buf.append(line.strip())
        flush()
    return out


def read_contigs_genome(path, needed):
    """Original whole-assembly reader (T7 audit version, with early stop). Used only by
    make_slices.py to cross-check the streamed slices."""
    needed = set(needed); op = gzip.open if path.endswith(".gz") else open
    out = {}; name = None; keep = False; buf = []
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if keep and name is not None: out[name] = "".join(buf)
                name = line[1:].split()[0]; keep = (name in needed); buf = []
                if len(out) == len(needed) and not keep: break
            elif keep: buf.append(line.strip())
        if keep and name is not None: out[name] = "".join(buf)
    return out


class Guard(object):
    """GUARD_SUMMARY line in the format of the original packages."""
    def __init__(self, label): self.label = label; self.run = 0; self.skip = 0; self.fail = 0; self.na = 0
    def summary(self):
        total = self.run + self.skip + self.fail + self.na
        print("GUARD_SUMMARY stage=%s run=%d skip=%d fail=%d na=%d total=%d"
              % (self.label, self.run, self.skip, self.fail, self.na, total))
        if self.fail > 0: return 1
        if total == 0 or self.run == 0: return 1
        return 0
