#!/usr/bin/env python3
# @kind: tool
"""Extract, from the first-pass window FASTAs, the single anchored interval per taxon
that rejected_charge.py scans, and store it as a small derived input.

This reproduces the interval choice of the original first-pass scan exactly:
  - window directories v2_<Genus>_<species>_w, in sorted order; FASTAs *.fa in sorted
    (lexicographic) order; strand '+' then '-' (reverse complement);
  - upstream anchor  LK[VLIM]IAFKP[KRMQ], downstream anchor [GH]YF[SGACT]DA[WF], each found
    in the three forward frames of the strand;
  - the first (upstream, downstream) pair, in that iteration order, with the downstream
    anchor starting after the upstream anchor ends and at most 20,000 nt away;
  - the interval is s[end_of_upstream_anchor : start_of_downstream_anchor] on that strand.
One interval per taxon; a taxon with no pair contributes nothing.

The window FASTAs (~200 MB for the 28 first-pass taxa) are not shipped. Usage:
  extract_first_pass_intervals.py WINDOW_DIR [OUT_PREFIX]
WINDOW_DIR contains only the v2_*_w directories of the first pass (28 taxa).
Writes OUT_PREFIX.fa.gz (deterministic gzip, mtime=0) and OUT_PREFIX.tsv (manifest).
Default OUT_PREFIX = data/ledger/first_pass_intervals.
"""
import re, sys, glob, os, gzip, hashlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA

CODON={};_b='TCAG';_aa='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,c1 in enumerate(_b):
    for j,c2 in enumerate(_b):
        for k,c3 in enumerate(_b): CODON[c1+c2+c3]=_aa[i*16+j*4+k]
COMP=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(COMP)[::-1]
tr=lambda s:''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
UP=re.compile(r'LK[VLIM]IAFKP[KRMQ]'); DN=re.compile(r'[GH]YF[SGACT]DA[WF]')


def first_interval(d):
    """Return (fasta_basename, strand, start, end, interval) or None - same loop as the original."""
    for fa in sorted(glob.glob(os.path.join(d,"*.fa"))):
        L=open(fa).read().split('\n'); seq=''.join(x.strip() for x in L[1:]).upper()
        for st,s in (('+',seq),('-',rc(seq))):
            Us=[(f+3*m.start(),f+3*m.end()) for f in range(3) for m in UP.finditer(tr(s[f:]))]
            Ds=[(f+3*m.start(),f+3*m.end()) for f in range(3) for m in DN.finditer(tr(s[f:]))]
            for u in Us:
                for dd in Ds:
                    if dd[0]<=u[1] or dd[0]-u[1]>20000: continue
                    return os.path.basename(fa), st, u[1], dd[0], s[u[1]:dd[0]]
    return None


def main():
    if len(sys.argv) < 2:
        print(__doc__, file=sys.stderr); sys.exit(2)
    wdir = sys.argv[1]
    prefix = sys.argv[2] if len(sys.argv) > 2 else os.path.join(DATA, "first_pass_intervals")
    dirs = sorted(glob.glob(os.path.join(wdir, "v2_*_w")))
    fa_lines, man = [], ["species\twindow_dir\tfasta\tstrand\tstart\tend\tlength\tmd5"]
    n_int = 0
    for d in dirs:
        base = os.path.basename(d)
        sp = base[3:-2]
        r = first_interval(d)
        if r is None:
            man.append("\t".join([sp.replace("_", " "), base, "-", "-", "-", "-", "0", "-"]))
            continue
        fa, st, a, b, iv = r
        n_int += 1
        fa_lines.append(">%s fasta=%s strand=%s start=%d end=%d len=%d" % (sp, fa, st, a, b, len(iv)))
        for i in range(0, len(iv), 80): fa_lines.append(iv[i:i+80])
        man.append("\t".join([sp.replace("_", " "), base, fa, st, str(a), str(b), str(len(iv)),
                              hashlib.md5(iv.encode()).hexdigest()]))
    raw = ("\n".join(fa_lines) + "\n").encode()
    with open(prefix + ".fa.gz", "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0) as gz: gz.write(raw)
    with open(prefix + ".tsv", "w", encoding="utf-8") as fh: fh.write("\n".join(man) + "\n")
    print("GUARD_SUMMARY stage=extract_first_pass_intervals dirs=%d intervals=%d no_interval=%d "
          "fa_md5_uncompressed=%s fail=%d" % (len(dirs), n_int, len(dirs) - n_int,
          hashlib.md5(raw).hexdigest(), 0 if n_int else 1))
    sys.exit(0 if n_int else 1)


if __name__ == "__main__":
    main()
