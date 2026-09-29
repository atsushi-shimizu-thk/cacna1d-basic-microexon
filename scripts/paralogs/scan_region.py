#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Scan the per-paralog gene-region sequences downloaded from NCBI Gene (datasets download gene symbol
# cacna1da / cacna1db; see docs/paralogs.md, retrieval steps) for the cassette. Each file holds
# single-locus records, so both strands and all three frames are searched for the S2-S3 anchor pair and
# the inter-anchor interval is tested for a conserved-core cassette (net charge not required).
#   This first pass resolved cacna1da in Danio, Oryzias and Oncorhynchus but found no anchor pair in the
#   cacna1db regions of Danio and Oryzias; those were then resolved with resolve_db_from_gff.py.
#
# Input : data/paralogs/ncbi_gene_regions/<Species>__<symbol>.fna.gz
# Output: results/paralogs/paralog_cassette_fetched.tsv   (same format as the original step)
# Logic is unchanged from the original step; only paths (gzipped inputs) and messages differ.
import os, sys, re, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import REGION_DIR, RESULTS, PIGEON, readfa
from seqtools import tr, rc, charge
UP = re.compile(r'[VLIMK][VLIM]?IA[FY]KP'); DN = re.compile(r'[GH]YF[SGACT]DA[WF]')
def cands(seq):
    out = []
    for m in re.finditer('(?=AG)', seq):
        i = m.start()+2
        if i+32 > len(seq) or seq[i+30:i+32] != 'GT': continue
        w = seq[i:i+30]
        if 'N' in w: continue
        p = tr(w)
        if '*' in p: continue
        out.append((sum(a==b for a,b in zip(p,PIGEON)), p, w))
    out.sort(reverse=True); return out
def core_cassette(aa): return len(aa)==10 and aa[2]=='V' and aa[5] in 'KR' and aa[7] in 'KR'  # conserved core (net not required)
def scan(seqs):
    best=None
    for _,seq0 in seqs:
        for strand in ("+","-"):
            s = seq0.upper() if strand=="+" else rc(seq0.upper())
            ups=[];dns=[]
            for f in range(3):
                p=tr(s[f:])
                ups+=[(f+3*m.start(),f+3*m.end()) for m in UP.finditer(p)]
                dns+=[(f+3*m.start(),f+3*m.end()) for m in DN.finditer(p)]
            for u in ups:
                cd=[d for d in dns if 0<d[0]-u[1]<=60000]
                if not cd: continue
                d=min(cd,key=lambda d:d[0]); inter=s[u[1]:d[0]]; c=cands(inter)
                hit=next((x for x in c if core_cassette(x[1])),None)
                rec={"ilen":len(inter),"cands":len(c),"cassette":hit[1] if hit else None,
                     "dna":hit[2] if hit else None,"top":c[0][1] if c else None}
                if best is None or rec["ilen"]<best["ilen"]: best=rec
    return best
if __name__ == "__main__":
    files = sorted(glob.glob(os.path.join(REGION_DIR,"*.fna.gz")))
    if not files: print("FAIL no region FASTA in", REGION_DIR); sys.exit(1)
    os.makedirs(RESULTS, exist_ok=True)
    out = os.path.join(RESULTS, "paralog_cassette_fetched.tsv")
    with open(out,"w") as w:
        w.write("species\tparalog\tstate\tcassette_aa\tnet\tinter_nt\n")
        for f in files:
            base=os.path.basename(f)[:-len(".fna.gz")]; sp,sym=base.rsplit("__",1)
            b=scan(list(readfa(f)))
            if b is None: print("%-26s %-9s NA_no_anchor"%(sp,sym)); w.write("%s\t%s\tNA\t\t\t\n"%(sp,sym)); continue
            if b["cassette"]:
                print("%-26s %-9s cassette+  %s (net %+d)  inter-anchor %dnt"%(sp,sym,b["cassette"],charge(b["cassette"]),b["ilen"]))
                w.write("%s\t%s\tcassette+\t%s\t%+d\t%d\n"%(sp,sym,b["cassette"],charge(b["cassette"]),b["ilen"]))
            else:
                print("%-26s %-9s cassette-  no charged cassette  inter-anchor %dnt/candidates %d"%(sp,sym,b["ilen"],b["cands"]))
                w.write("%s\t%s\tcassette-\t\t\t%d\n"%(sp,sym,b["ilen"]))
    print("-> results/paralogs/paralog_cassette_fetched.tsv")
    print("GUARD_SUMMARY stage=scan_region run=%d fail=0" % len(files))
