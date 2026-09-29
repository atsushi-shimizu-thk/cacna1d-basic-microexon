#!/usr/bin/env python3
# @kind: hook
# -*- coding: utf-8 -*-
"""Check every shipped slice against data/anchors/slices.tsv: same regions, same length,
same md5 (sequence as stored in the assembly, case preserved), and every bracket locus of
every shipped GFF covered by a slice region (interval + both anchor exons + 24 nt of exon C).
Taxa listed in genomes.tsv whose slice is absent are reported as PENDING."""
import glob, gzip, hashlib, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import DATA, GFF_DIR, SLICE_DIR, genome_table, parse_gff, loci_of, slice_path


def main():
    man = {}
    for i, ln in enumerate(open(os.path.join(DATA, "slices.tsv"))):
        if i == 0 or not ln.strip(): continue
        f = ln.rstrip("\n").split("\t")
        man.setdefault(f[0], []).append((f[3], int(f[4]), int(f[5]), int(f[6]), int(f[7]), f[8]))
    ok = fail = pend = 0
    for lab in sorted(genome_table()):
        loci = loci_of(parse_gff(os.path.join(GFF_DIR, lab + ".gff")))
        if not loci: continue
        if not os.path.exists(slice_path(lab)):
            print("  PENDING %s (no slice shipped)" % lab); pend += 1; continue
        got = []; hdr = None; buf = []
        with gzip.open(slice_path(lab), "rt") as fh:
            for line in list(fh) + [">"]:
                if line.startswith(">"):
                    if hdr:
                        s = "".join(buf)
                        got.append((hdr[0], hdr[1], hdr[2], hdr[3], len(s), hashlib.md5(s.encode()).hexdigest()))
                    t = line[1:].split(); buf = []
                    if t:
                        kv = dict(x.split("=", 1) for x in t[1:])
                        hdr = (t[0], int(kv["contig_length"]), int(kv["start"]), int(kv["end"]))
                else:
                    buf.append(line.strip())
        good = sorted(got) == sorted(man.get(lab, [])) and all(r[4] == r[3] - r[2] + 1 for r in got)
        for x in loci:
            c = x["cstart"]; r24 = (c, c + 23) if x["strand"] == "+" else (c - 23, c)
            need = (min(x["lo"], x["exonA"][0], x["exonC"][0], r24[0]), max(x["hi"], x["exonA"][1], x["exonC"][1], r24[1]))
            if not any(r[0] == x["contig"] and r[2] <= max(1, need[0]) and min(need[1], r[1]) <= r[3] for r in got):
                good = False
        if good: ok += 1
        else: fail += 1; print("  FAIL %s" % lab)
    print("GUARD_SUMMARY stage=verify_slices ok=%d pending=%d fail=%d" % (ok, pend, fail))
    return 1 if (fail or ok == 0) else 0


if __name__ == "__main__":
    sys.exit(main())
