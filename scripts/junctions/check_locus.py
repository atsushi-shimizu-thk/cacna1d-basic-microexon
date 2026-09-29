#!/usr/bin/env python3
# @kind: hook
"""Human locus facts printed in the manuscript, checked on the hg38 slice (main 2.3 Coordinates; 2.4).
  - chr3:53,754,915-53,754,944 (+) reads ATCTTTGTGGACCAAAAAGAAAGGACATTT and encodes IFVDQKERTF
  - the downstream G-type exon (GYFSDAWN) starts at 53,761,998, the H-type exon (HYFTDAWN) at 53,762,551:
    "a homologous H-type exon lies about 550 bp further downstream" (553 bp)
Exon starts are the ends+1 of junctions observed in the shipped SRAv3h table (53754945-53761997 and
53754945-53762550). Standard library only."""
import os, sys, gzip
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jxlib
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
name, seq = jxlib.load_slice(os.path.join(ROOT, "data", "junctions", "hg38_chr3_CACNA1D_slice.fa.gz"))
fail = n = 0
def chk(label, want, got):
    global fail, n
    n += 1; ok = want == got; fail += (not ok)
    print("%-4s %-60s printed %-32s computed %s" % ("ok" if ok else "FAIL", label, want, got))
cas = seq[53754915 - 1:53754944].upper()
chk("2.3 cassette sequence chr3:53,754,915-53,754,944 (+)", "ATCTTTGTGGACCAAAAAGAAAGGACATTT", cas)
chk("2.3 cassette translation", "IFVDQKERTF", jxlib.tr(cas))
ends = set()
with gzip.open(os.path.join(ROOT, "data", "junctions", "jx_srav3h.tsv.gz"), "rt") as fh:
    for ln in fh:
        f = ln.split("\t")
        if len(f) > 5 and f[2] == "chr3" and f[3] == "53754945": ends.add(int(f[4]) + 1)
g, h = 53761998, 53762551
chk("junctions from the cassette reach both exons", "True", str(g in ends and h in ends))
chk("G-type exon at 53,761,998", "GYFSDAWN", jxlib.tr(seq[g - 1:g - 1 + 24].upper()))
chk("H-type exon at 53,762,551", "HYFTDAWN", jxlib.tr(seq[h - 1:h - 1 + 24].upper()))
chk("2.4 H-type exon 'about 550 bp further downstream'", "550", str(int(round((h - g) / 50.0) * 50)) )
print("  (exact distance between the two exon starts: %d bp)" % (h - g))
# 5.7 / Sup Note 1 (final text): "the Mus cassette type is itself in the scoring set of the 29-31-nt detector, so a
# genuinely used cassette scores 10/10, and it passes the placental consensus of the 30-nt detector exactly at the
# threshold (8/10)". Mus cassette from the ledger; scoring set from the 29-31-nt output; placental consensus =
# detect.py default (TGT_CONSENSUS, as set in the mouse run).
import json, re, csv
mus = [r["insert"] for r in csv.DictReader(open(os.path.join(ROOT, "data", "ledger", "ledger52.tsv")), delimiter="\t")
       if r["species"] == "Mus musculus"][0]
cons = json.load(open(os.path.join(ROOT, "results", "junctions", "mouse_detect_29to31nt.json")))["consensus"]
plac = re.search(r'TGT_CONSENSUS", "(\w+)"', open(os.path.join(ROOT, "scripts", "junctions", "detect.py")).read()).group(1)
m = lambda a, b: sum(x == y for x, y in zip(a, b))
chk("5.7 Mus cassette in the 29-31-nt scoring set: 10/10", "10", str(max(m(mus, c) for c in cons)))
chk("5.7 Mus cassette vs placental consensus %s: 8/10 (= threshold)" % plac, "8", str(m(mus, plac)))
print("GUARD_SUMMARY stage=check_locus checked=%d fail=%d" % (n, fail))
sys.exit(1 if fail or not n else 0)
