#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Teleost cacna1d paralogs (Ts3R: cacna1da / cacna1db) where BOTH paralogs are annotated
# (Electrophorus electricus, Ictalurus punctatus): cassette present or absent per paralog.
#   The locus of each paralog is read from the RefSeq annotation (gene=cacna1da / gene=cacna1db),
#   so paralog identity is fixed by the annotation and never confused with other Cav genes.
#   Inside the gene, the S2-S3 anchor pair (upstream exon ...IA[FY]KP, downstream exon [GH]YF...) is
#   located and the inter-anchor intron is searched for an AG-(30 nt, no stop)-GT charged cassette.
#
# Inputs : data/paralogs/refseq_gene_lines/<assembly>.gff   (gene lines of the RefSeq GFF3)
#          data/paralogs/slices/<Species>.fa.gz             (the gene intervals, see make_slices.py)
# Outputs: results/paralogs/paralog_cassette.tsv            (same format as the original step)
#          results/paralogs/paralog_cassette_detail.tsv     (additive: coordinates and inter-anchor length,
#                                                            which the original printed to stdout only)
# Logic is unchanged from the original step; only input access (slices instead of whole genomes),
# paths and printed messages differ.
import os, sys, re, gzip
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import ANNOT_DIR, SLICE_DIR, RESULTS, PIGEON, SliceStore
from seqtools import tr, rc, charge

UP = re.compile(r'[VLIMK][VLIM]?IA[FY]KP')   # left of the insertion point (tail of exon A; IA[FY]KP, IAYKP in Electrophorus)
DN = re.compile(r'[GH]YF[SGACT]DA[WF]')     # right of the insertion point (head of exon C)

def gene_coords(gff, symbols):
    """gene lines with gene=<symbol> -> (symbol)->(contig,start,end,strand). First match only."""
    want = {s: None for s in symbols}
    op = gzip.open if gff.endswith(".gz") else open
    with op(gff, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene": continue
            m = re.search(r'gene=([^;]+)', f[8])
            if not m: continue
            g = m.group(1)
            if g in want and want[g] is None:
                want[g] = (f[0], int(f[3]), int(f[4]), f[6])
    return want

def cands(seq):
    out = []
    for m in re.finditer('(?=AG)', seq):
        i = m.start() + 2
        if i + 32 > len(seq) or seq[i+30:i+32] != 'GT': continue
        w = seq[i:i+30]
        if 'N' in w: continue
        p = tr(w)
        if '*' in p: continue
        out.append((sum(a == b for a, b in zip(p, PIGEON)), p, w, i))
    out.sort(reverse=True)
    return out

def is_charged_cassette(aa):
    """Conserved rule for the teleost cacna1da cassette: pos3=V, pos6=K, pos8=R and net >= +1."""
    return len(aa) == 10 and aa[2] == 'V' and aa[5] == 'K' and aa[7] == 'R' and charge(aa) >= 1

def scan_gene(geneseq, strand):
    """Find the S2-S3 anchor pair in the gene sequence (given on the + strand). Anchors A and C lie in
       different exons, so their reading frames in genomic coordinates can differ: UP and DN are
       collected independently in all three frames."""
    s = geneseq if strand == "+" else rc(geneseq)
    ups = []; dns = []
    for f in range(3):
        p = tr(s[f:])
        ups += [(f + 3*m.start(), f + 3*m.end()) for m in UP.finditer(p)]   # anchor A (nt coords, ends ...KP)
        dns += [(f + 3*m.start(), f + 3*m.end()) for m in DN.finditer(p)]   # anchor C (starts GYF...)
    best = None
    for u in ups:
        # for each anchor A take the nearest downstream anchor C = the pair spanning one intron
        cand_d = [d for d in dns if 0 < d[0] - u[1] <= 60000]
        if not cand_d: continue
        d = min(cand_d, key=lambda d: d[0])
        inter = s[u[1]:d[0]]                              # inter-anchor genomic sequence (intron +/- cassette)
        c = cands(inter)
        hit = next((x for x in c if is_charged_cassette(x[1])), None)
        rec = {"ilen": len(inter), "cands": len(c),
               "cassette": hit[1] if hit else None, "dna": hit[2] if hit else None,
               "top": c[0][1] if c else None}
        # keep the shortest inter-anchor span (= the true adjacent S2-S3 pair)
        if best is None or rec["ilen"] < best["ilen"]:
            best = rec
    return best

def analyze(species, store, gff, symbols=("cacna1da", "cacna1db"), detail=None):
    print("== %s ==" % species)
    gc = gene_coords(gff, symbols)
    res = []
    for sym in symbols:
        c = gc.get(sym)
        if not c:
            print("  %-9s : gene not in annotation" % sym); res.append((species, sym, "NA", "", "")); continue
        contig, st, en, strand = c
        if not store.covers(contig, st, en):
            print("  %-9s : contig %s not available" % (sym, contig)); res.append((species, sym, "NA", "", "")); continue
        geneseq = store.get(contig, st, en).upper()
        b = scan_gene(geneseq, strand)
        if b is None:
            print("  %-9s : no S2-S3 anchor pair (atypical gene structure)" % sym)
            res.append((species, sym, "NA_no_anchor", "", "")); continue
        if b["cassette"]:
            state = "cassette+"; aa = b["cassette"]; net = "%+d" % charge(aa)
            print("  %-9s : %s  cassette=%s (net %s)  inter-anchor %d nt / AG..GT candidates %d"
                  % (sym, state, aa, net, b["ilen"], b["cands"]))
            res.append((species, sym, state, aa, net + " / " + (b["dna"] or "")))
        else:
            state = "cassette-"
            print("  %-9s : %s  no charged cassette  inter-anchor %d nt / AG..GT candidates %d (best %s)"
                  % (sym, state, b["ilen"], b["cands"], b["top"] or "-"))
            res.append((species, sym, state, "", ""))
        if detail is not None:
            detail.append((species, sym, contig, st, en, strand, state, b["cassette"] or "",
                           ("%+d" % charge(b["cassette"])) if b["cassette"] else "", b["ilen"], b["cands"]))
    return res

JOBS = [
    ("Electrophorus electricus", "Electrophorus_electricus.fa.gz", "GCF_041902795.1_ASM4190279v1.gene_lines.gff"),
    ("Ictalurus punctatus", "Ictalurus_punctatus.fa.gz", "GCF_001660625.3_Coco_2.0.gene_lines.gff"),
]

if __name__ == "__main__":
    os.makedirs(RESULTS, exist_ok=True)
    allres = []; detail = []
    for sp, sl, gff in JOBS:
        allres += analyze(sp, SliceStore(os.path.join(SLICE_DIR, sl)), os.path.join(ANNOT_DIR, gff), detail=detail)
    out = os.path.join(RESULTS, "paralog_cassette.tsv")
    with open(out, "w") as w:
        w.write("species\tparalog\tstate\tcassette_aa\tnet_dna\n")
        for r in allres: w.write("\t".join(map(str, r)) + "\n")
    out2 = os.path.join(RESULTS, "paralog_cassette_detail.tsv")
    with open(out2, "w") as w:
        w.write("species\tparalog\tcontig\tgene_start\tgene_end\tstrand\tstate\tcassette_aa\tnet\tinter_anchor_nt\tn_candidates\n")
        for r in detail: w.write("\t".join(map(str, r)) + "\n")
    n_na = sum(1 for r in allres if r[2].startswith("NA"))
    print("-> results/paralogs/paralog_cassette.tsv, paralog_cassette_detail.tsv")
    print("GUARD_SUMMARY stage=paralog_cassette run=%d fail=%d" % (len(allres), n_na))
    sys.exit(1 if (n_na or not allres) else 0)
