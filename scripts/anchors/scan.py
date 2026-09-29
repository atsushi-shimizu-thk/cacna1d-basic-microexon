# @kind: tool
# -*- coding: utf-8 -*-
"""Bracket scan helpers used by corefree_rescan.py. Port of R2 `lib/_scan.py`
(functions used by step 50 only; null_ge and read_contigs are not needed here - the
slice reader in anchorlib.py replaces read_contigs)."""
import re
from anchorlib import tr, rc

PIGEON = "IFVRKKERWL"   # reference for the similarity score (pigeon). Calls use the null test, not this score.


def all_windows(seq):
    """Every in-frame AG(30 nt)GT window of the A-C interval (NOT filtered by the core).
    Returns [(sim_to_pigeon, aa10, next6, pos, dna30)] sorted by similarity, descending."""
    out = []
    for m in re.finditer('(?=AG)', seq):
        i = m.start() + 2
        if i + 32 > len(seq) or seq[i + 30:i + 32] != 'GT': continue
        w = seq[i:i + 30]
        if 'N' in w: continue
        p = tr(w)
        if '*' in p: continue
        out.append((sum(a == b for a, b in zip(p, PIGEON)), p, seq[i + 30:i + 36], i, w))
    out.sort(reverse=True)
    return out


def bracket_intervals(mrnas, LEFT):
    """A-C intervals of every exon pair spanning insertion point LEFT/LEFT+1, all paralogs.
    Returns dicts (rid, contig, strand, lo, hi, score, exonC_gstart, exonA_gend)."""
    loci = []; seen = set()
    for rid, m in sorted(mrnas.items(), key=lambda kv: -kv[1]["score"]):
        parts = sorted(m["parts"], key=lambda x: x[0], reverse=(m["strand"] == "-"))
        for i in range(len(parts) - 1):
            a = parts[i]; c = parts[i + 1]
            if a[2] is None or c[2] is None: continue
            if not (a[3] == LEFT and c[2] == LEFT + 1): continue
            if m["strand"] == "+":
                lo, hi = a[1], c[0] - 1; exonC = c[0]; exonA_end = a[1]
            else:
                lo, hi = c[1], a[0] - 1; exonC = c[1]; exonA_end = a[0]
            key = (m["contig"], lo, hi)
            if key not in seen:
                seen.add(key)
                loci.append(dict(rid=rid, contig=m["contig"], strand=m["strand"], lo=lo, hi=hi,
                                 score=m["score"], exonC_gstart=exonC, exonA_gend=exonA_end))
            break
    return loci


def exonC_flank(seqs, contig, strand, exonC_gstart, naa=8):
    """First naa residues of exon C (downstream constant exon), translated in frame from the genome."""
    if contig not in seqs: return ""
    s = seqs[contig]
    if strand == "+":
        sub = s[exonC_gstart - 1:exonC_gstart - 1 + naa * 3]
    else:
        sub = s[exonC_gstart - naa * 3:exonC_gstart]; sub = rc(sub)
    return tr(sub)


def get_intron(seqs, contig, strand, lo, hi):
    if contig not in seqs: return None
    s = seqs[contig][lo - 1:hi]
    if strand == "-": s = rc(s)
    return s
