#!/usr/bin/env python3
# @kind: tool
"""Build (or verify) the CACNA1D / Cacna1d locus slice of a UCSC chromosome FASTA.

The detectors only read chromosome sequence at coordinates that lie between junction
coordinates of the compilations, so shipping the span [min(start), max(end)] over all
junction rows of that chromosome is sufficient (the loader in jxlib.py raises if a
coordinate outside the slice is ever requested, so a too-small slice cannot pass silently).

This script is NOT run by run.sh: it needs the full chromosome (e.g. UCSC hg38 chr3.fa.gz,
mm39 chr14.fa.gz), which is not shipped. It documents how the slice files were made.

  build : make_slices.py build  --fa chr3.fa.gz --chrom chr3 --assembly hg38 \
              --jx jx_gtexv2.tsv[.gz] jx_srav3h.tsv[.gz] --out slice.fa.gz
  verify: make_slices.py verify --fa chr3.fa.gz --slice slice.fa.gz
"""
import argparse, gzip, re, sys, hashlib

def read_fa(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        head = None; seq = []
        for ln in fh:
            if ln.startswith(">"):
                if head is not None: break      # single-record files only
                head = ln[1:].strip(); continue
            seq.append(ln.strip())
    return head, "".join(seq)                   # case preserved (the loaders upper-case)

def jx_span(paths, chrom):
    """Same column detection as the detectors: first field matching chr[0-9XYM]+."""
    lo = None; hi = None; n = 0
    for p in paths:
        op = gzip.open if p.endswith(".gz") else open
        with op(p, "rt", errors="replace") as fh:
            for ln in fh:
                if not ln.strip(): continue
                f = ln.rstrip("\n").split("\t"); ci = None
                for i, v in enumerate(f):
                    if re.fullmatch(r"chr[0-9XYM]+", v): ci = i; break
                if ci is None or ci + 2 >= len(f) or f[ci] != chrom: continue
                try: st = int(f[ci + 1]); en = int(f[ci + 2])
                except ValueError: continue
                if en <= st: continue
                lo = st if lo is None else min(lo, st); hi = en if hi is None else max(hi, en); n += 1
    return lo, hi, n

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["build", "verify"])
    ap.add_argument("--fa", required=True); ap.add_argument("--chrom")
    ap.add_argument("--assembly", default=""); ap.add_argument("--jx", nargs="*", default=[])
    ap.add_argument("--out"); ap.add_argument("--slice")
    a = ap.parse_args()
    head, full = read_fa(a.fa)
    if a.mode == "build":
        lo, hi, n = jx_span(a.jx, a.chrom)
        if not n: sys.exit("FAIL no junction rows on %s" % a.chrom)
        off = lo - 1                            # 0-based offset of the first base (1-based position lo)
        s = full[off:hi]
        with gzip.GzipFile(a.out, "wb", mtime=0) as fh:
            fh.write((">%s offset=%d start=%d end=%d length=%d assembly=%s\n"
                      % (a.chrom, off, lo, hi, len(s), a.assembly)).encode())
            for i in range(0, len(s), 60): fh.write((s[i:i + 60] + "\n").encode())
        print("slice %s:%d-%d (%d bp) from %d junction rows -> %s" % (a.chrom, lo, hi, len(s), n, a.out))
        print("GUARD_SUMMARY stage=make_slices run=1 fail=0")
    else:
        sh, s = read_fa(a.slice)
        off = int(re.search(r"offset=(\d+)", sh).group(1))
        ok = full[off:off + len(s)] == s and sh.split()[0] == head.split()[0]
        print("slice %s offset=%d length=%d identical_to_full=%s md5=%s"
              % (sh.split()[0], off, len(s), ok, hashlib.md5(s.encode()).hexdigest()))
        print("GUARD_SUMMARY stage=verify_slice run=1 fail=%d" % (0 if ok else 1))
        sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
