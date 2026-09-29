#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Species where the paralogs are not both resolvable from the annotation (Danio rerio, Oryzias latipes,
# Oncorhynchus mykiss): read the miniprot GFF of human CACNA1D (Q01668) placed on the whole genome,
# find in every placement the CDS pair that spans the insertion point (human residues 1262/1263),
# and test whether the inter-anchor interval carries a cassette.
#   The bracket is lenient (CDS consecutive in query coordinates, CDS end within +/-6 of 1262) so that it
#   survives a +/-1 residue shift of miniprot CDS boundaries when the microexon is skipped.
#   Placements are collapsed by (contig, start // 100000) and ranked by miniprot mRNA score.
#
# Inputs : data/paralogs/miniprot_gff/<Species>.gff   (miniprot 0.18-r281 output, see docs/paralogs.md)
#          data/paralogs/slices/<Species>.fa.gz       (inter-anchor intervals + flank, see make_slices.py)
# Outputs: results/paralogs/paralog_db_resolved_<Species>.tsv   (same format as the original step)
#          results/paralogs/paralog_db_detail_<Species>.tsv     (additive: score, end, strand, miniprot ID)
# Usage  : resolve_db_from_gff.py [Species]   (one species; without argument all three, written to
#          paralog_db_resolved.tsv as in the original)
# Logic is unchanged from the original step; only sequence access, paths and messages differ.
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import GFF_DIR, SLICE_DIR, RESULTS, SliceStore
from seqtools import tr, rc

LEFT = 1262; PIGEON = "IFVRKKERWL"
SPECIES = ["Danio_rerio", "Oncorhynchus_mykiss", "Oryzias_latipes"]   # order of the original FNA dict

def parse(path):
    mrnas = {}; cur = None
    for ln in open(path):
        if ln.startswith("#") or not ln.strip(): continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9: continue
        if f[2] == "mRNA":
            cur = re.search(r'ID=([^;]+)', f[8]).group(1)
            mrnas[cur] = {"contig": f[0], "strand": f[6], "parts": [], "score": float(f[5]) if f[5] != "." else 0.0,
                          "start": int(f[3]), "end": int(f[4])}
        elif f[2] == "CDS" and cur:
            m = re.search(r'Target=\S+\s+(\d+)\s+(\d+)', f[8])
            qs, qe = (int(m.group(1)), int(m.group(2))) if m else (None, None)
            mrnas[cur]["parts"].append((int(f[3]), int(f[4]), qs, qe))
    return mrnas

def bracket(m, tol=6):
    """Sort CDS by query start; return the adjacent pair with query-consecutive ends (qe, qe+1)
       and qe within +/-tol of 1262."""
    ps = [p for p in m["parts"] if p[2] is not None]
    ps = sorted(ps, key=lambda x: x[2])  # by query start
    for i in range(len(ps) - 1):
        a = ps[i]; c = ps[i + 1]
        if a[3] is None or c[2] is None: continue
        if abs(a[3] - LEFT) <= tol and c[2] == a[3] + 1:
            # genomic inter-anchor interval (intron +/- microexon)
            if m["strand"] == "+": lo, hi = a[1], c[0] - 1
            else:                  lo, hi = c[1], a[0] - 1
            if hi - lo + 1 > 0: return m["contig"], m["strand"], lo, hi, a[3]
    return None

def cands(seq):
    out = []
    for mt in re.finditer('(?=AG)', seq):
        i = mt.start() + 2
        if i + 32 > len(seq) or seq[i+30:i+32] != 'GT': continue
        w = seq[i:i+30]
        if 'N' in w: continue
        p = tr(w)
        if '*' in p: continue
        out.append((sum(x == y for x, y in zip(p, PIGEON)), p, w))
    out.sort(reverse=True); return out

def core(aa): return len(aa) == 10 and aa[2] == 'V' and aa[5] in 'KR' and aa[7] in 'KR'
def net(aa): return sum(1 for c in aa if c in "KR") - sum(1 for c in aa if c in "DE")

def bracket_loci(mrnas):
    """Placements with a bracket, collapsed by (contig, lo // 100000), in score order.
       Returns [(rank, mRNA ID, score, (contig, strand, lo, hi, qeA))]."""
    loci = []
    for rid, m in sorted(mrnas.items(), key=lambda kv: -kv[1]["score"]):
        b = bracket(m)
        if b: loci.append((rid, m["score"], b))
    seen = set(); rank = 0; out = []
    for rid, score, b in loci:
        key = (b[0], b[2] // 100000)
        if key in seen: continue
        seen.add(key); rank += 1
        out.append((rank, rid, score, b))
    return loci, out

def run_species(sp, res, detail):
    gff = os.path.join(GFF_DIR, sp + ".gff")
    print("==", sp, "==")
    if not os.path.exists(gff): print("  GFF missing:", gff); return False
    mrnas = parse(gff)
    loci, ranked = bracket_loci(mrnas)
    print("  mRNA=%d  placements with bracket=%d" % (len(mrnas), len(loci)))
    if not loci:
        for rid, m in sorted(mrnas.items(), key=lambda kv: -kv[1]["score"])[:3]:
            qs = [p[2] for p in m["parts"] if p[2]]; qe = [p[3] for p in m["parts"] if p[3]]
            print("    diagnostic score%.0f %s q=%s..%s parts=%d" % (m["score"], m["contig"][:14], min(qs) if qs else "-", max(qe) if qe else "-", len(m["parts"])))
        return True
    store = SliceStore(os.path.join(SLICE_DIR, sp + ".fa.gz"))
    for rank, rid, score, (contig, strand, lo, hi, qeA) in ranked:
        ilen = hi - lo + 1
        if ilen < 0 or ilen > 200000 or not store.covers(contig, lo, hi):
            print("  locus%d %s score%.0f abnormal interval length %d (or not covered by a shipped slice)" % (rank, contig[:14], score, ilen)); continue
        intron = store.get(contig, lo, hi).upper()
        if strand == "-": intron = rc(intron)
        c = cands(intron); hit = next((x for x in c if core(x[1])), None)
        m = mrnas[rid]
        if hit:
            aa = hit[1]; print("  locus%d %-13s %10d-%-10d score%.0f  cassette+  %s (net %+d)  inter-anchor %dnt" % (rank, contig[:13], lo, hi, score, aa, net(aa), ilen))
            res.append((sp, "locus%d" % rank, contig, lo, "cassette+", aa, "%+d" % net(aa), ilen))
        else:
            print("  locus%d %-13s %10d-%-10d score%.0f  cassette-  no cassette  inter-anchor %dnt" % (rank, contig[:13], lo, hi, score, ilen))
            res.append((sp, "locus%d" % rank, contig, lo, "cassette-", "", "", ilen))
        detail.append((sp, "locus%d" % rank, rid, "%.0f" % score, contig, strand, lo, hi, ilen, qeA,
                       m["start"], m["end"], res[-1][4], res[-1][5], res[-1][6]))
    return True

if __name__ == "__main__":
    ONLY = sys.argv[1] if len(sys.argv) > 1 else None
    os.makedirs(RESULTS, exist_ok=True)
    res = []; detail = []; ok = True
    for sp in SPECIES:
        if ONLY and sp != ONLY: continue
        ok = run_species(sp, res, detail) and ok
    suf = "_" + ONLY if ONLY else ""
    out = os.path.join(RESULTS, "paralog_db_resolved%s.tsv" % suf)
    with open(out, "w") as w:
        w.write("species\tlocus\tcontig\tstart\tstate\tcassette_aa\tnet\tinter_nt\n")
        for r in res: w.write("\t".join(map(str, r)) + "\n")
    with open(os.path.join(RESULTS, "paralog_db_detail%s.tsv" % suf), "w") as w:
        w.write("species\tlocus\tminiprot_id\tscore\tcontig\tstrand\tstart\tend\tinter_nt\tquery_end_A\tmrna_start\tmrna_end\tstate\tcassette_aa\tnet\n")
        for r in detail: w.write("\t".join(map(str, r)) + "\n")
    print("-> results/paralogs/paralog_db_resolved%s.tsv" % suf)
    print("GUARD_SUMMARY stage=resolve_db%s run=%d fail=%d" % (suf, len(res), 0 if ok else 1))
    sys.exit(0 if (ok and res) else 1)
