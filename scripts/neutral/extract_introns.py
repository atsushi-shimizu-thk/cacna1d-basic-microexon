#!/usr/bin/env python3
# @kind: tool
"""Rebuild data/neutral/introns.json from the genome window FASTAs (not run by run.sh).

The window FASTAs are the 600-kb genome windows cut around each peptide-anchor hit by the first-pass
scan (directory per taxon, one FASTA per window, header ">LABEL_pN strippedbyte=OFFSET len=600000",
OFFSET = byte offset in the genome FASTA with newlines removed). They are not shipped (about 7 MB per
taxon); `window_provenance.py` verifies each window used here against its genome assembly.

For each taxon: translate both strands in three frames, find the upstream anchor peptide
LK[VLIM]IAFKP[KRMQ] and the nearest downstream anchor [GH]YF[SGACT]DA[WF] within 20 kb; the sequence
between them is the intron that contains the cassette. Inside it, the stop-free in-frame 30-nt window
(N-free, starting at offset >= 2 and leaving >= 2 nt at the end) with the most positions identical to
the placental consensus IFVDQKERTL is the cassette; `i` is its offset in the intron. This is the audit
re-implementation (getint.py), unchanged in logic. Ties keep the first window in (file, strand, frame)
order, i.e. the sort is stable.

usage: extract_introns.py --windows DIR [--out FILE]
  DIR  = folder holding v2_<Taxon>_w/ and v3_Mesocricetus_auratus_w/
  FILE = output path (default: data/neutral/introns.json next to this repository's scripts)
Exit status is non-zero if any taxon fails or a provenance record does not match.
"""
import glob, json, os, re, sys

CODON = {}; _b = 'TCAG'; _aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, c1 in enumerate(_b):
    for j, c2 in enumerate(_b):
        for k, c3 in enumerate(_b): CODON[c1 + c2 + c3] = _aa[i * 16 + j * 4 + k]
COMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(COMP)[::-1]
tr = lambda s: ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))
UP = re.compile(r'LK[VLIM]IAFKP[KRMQ]'); DN = re.compile(r'[GH]YF[SGACT]DA[WF]')
CONS = "IFVDQKERTL"

def intervals(seq):
    out = []
    for st, s in (('+', seq), ('-', rc(seq))):
        Us = [(f + 3 * m.start(), f + 3 * m.end()) for f in range(3) for m in UP.finditer(tr(s[f:]))]
        Ds = [(f + 3 * m.start(), f + 3 * m.end()) for f in range(3) for m in DN.finditer(tr(s[f:]))]
        for u in Us:
            best = None
            for d in Ds:
                if d[0] > u[1] and d[0] - u[1] <= 20000:
                    if best is None or d[0] < best[0]: best = d
            if best: out.append(s[u[1]:best[0]])
    return out

def best(d):
    """Return (score, i, window, intron, fasta_path, header) of the best consensus match in directory d."""
    picks = []
    for fa in sorted(glob.glob(os.path.join(d, "*.fa"))):
        L = open(fa).read().split('\n'); seq = ''.join(x.strip() for x in L[1:]).upper()
        for intron in intervals(seq):
            for i in range(2, len(intron) - 32):
                w = intron[i:i + 30]
                if 'N' in w: continue
                p = tr(w)
                if '*' in p: continue
                picks.append((sum(a == b for a, b in zip(p, CONS)), i, w, intron, fa, L[0], seq))
    picks.sort(key=lambda x: -x[0]); return picks[0]

# Provenance of each taxon's window. window_start0 = 0-based position on `seqid` of the first base of
# `window_file`; established by window_provenance.py, which streams the genome and checks that the
# 600,000 bases of the window are identical to the assembly at that offset (all eight: identical).
# The window directory of Peromyscus is labelled "Peromyscus_maniculatus", but its windows were cut
# from the P. leucopus assembly GCF_004664715.2 (UCI_PerLeu_2.1): the run log of the scan invokes the
# scan on that genome file under that label, and window_provenance.py finds the window byte-identical
# to NC_051070.1 of UCI_PerLeu_2.1. The entry is therefore recorded as Peromyscus leucopus.
PROV = [
 # key, species, window dir, assembly, assembly name, genome file, seqid (chromosome), window file, window_start0
 ("Mus_musculus", "Mus musculus", "v2_Mus_musculus_w", "GCA_964188535.1", "C57BL_6J_T2T_v1",
  "GCA_964188535.1_C57BL_6J_T2T_v1_genomic.fna.gz", "OZ077255.1 (chromosome 14)", "v2_Mus_musculus_p7.fa", 32774996),
 ("Rattus_norvegicus", "Rattus norvegicus", "v2_Rattus_norvegicus_w", "GCF_036323735.1", "GRCr8",
  "GCF_036323735.1_GRCr8_genomic.fna.gz", "NC_086034.1 (chromosome 16)", "v2_Rattus_norvegicus_p7.fa", 4978514),
 ("Peromyscus_leucopus", "Peromyscus leucopus", "v2_Peromyscus_maniculatus_w", "GCF_004664715.2", "UCI_PerLeu_2.1",
  "GCF_004664715.2_UCI_PerLeu_2.1_genomic.fna.gz", "NC_051070.1 (chromosome 9)", "v2_Peromyscus_maniculatus_p6.fa", 110226165),
 ("Cricetulus_griseus", "Cricetulus griseus", "v2_Cricetulus_griseus_w", "GCF_003668045.3", "CriGri-PICRH-1.0",
  "GCF_003668045.3_CriGri-PICRH-1.0_genomic.fna.gz", "NW_023276807.1 (chromosome 1 unlocalized scaffold)", "v2_Cricetulus_griseus_p1.fa", 189335741),
 ("Bos_taurus", "Bos taurus", "v2_Bos_taurus_w", "GCF_002263795.3", "ARS-UCD2.0",
  "GCF_002263795.3_ARS-UCD2.0_genomic.fna.gz", "NC_037349.1 (chromosome 22)", "v2_Bos_taurus_p15.fa", 46908358),
 ("Hippopotamus_amphibius", "Hippopotamus amphibius", "v2_Hippopotamus_amphibius_w", "GCF_030028045.1", "mHipAmp2.hap2",
  "GCF_030028045.1_mHipAmp2.hap2_genomic.fna.gz", "NC_080198.1 (chromosome 13)", "v2_Hippopotamus_amphibius_p5.fa", 34113362),
 ("Physeter_macrocephalus", "Physeter macrocephalus", "v2_Physeter_macrocephalus_w", "GCF_002837175.3", "ASM283717v5",
  "GCF_002837175.3_ASM283717v5_genomic.fna.gz", "NC_041231.1 (chromosome 18)", "v2_Physeter_macrocephalus_p6.fa", 39522519),
 ("Kogia_breviceps", "Kogia breviceps", "v2_Kogia_breviceps_w", "GCF_026419965.1", "mKogBre1 haplotype 1",
  "GCF_026419965.1_mKogBre1_haplotype_1_genomic.fna.gz", "NC_081319.1 (chromosome 10)", "v2_Kogia_breviceps_p5.fa", 35235854),
]
NOTE = {"Peromyscus_leucopus": "window directory labelled Peromyscus_maniculatus in the original analysis; "
        "the windows were cut from the P. leucopus assembly GCF_004664715.2 (verified byte-identical)"}
NOT_MEASURED = [("Mesocricetus_auratus", "v3_Mesocricetus_auratus_w")]

def main(argv):
    wd = None; here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "..", "..", "data", "neutral", "introns.json")
    a = list(argv)
    while a:
        k = a.pop(0)
        if k == "--windows": wd = a.pop(0)
        elif k == "--out": out = a.pop(0)
        else: print(__doc__); return 2
    if not wd: print(__doc__); return 2
    D = {}; fail = 0
    for key, sp, wdir, acc, aname, gfile, seqid, wfile, w0 in PROV:
        d = os.path.join(wd, wdir)
        try: score, i, w, intron, fa, hdr, seq = best(d)
        except Exception as e:
            print("FAIL %-24s %s" % (key, e)); fail += 1; continue
        if os.path.basename(fa) != wfile:
            print("FAIL %-24s best window in %s, provenance recorded for %s" % (key, os.path.basename(fa), wfile)); fail += 1; continue
        n = len(seq); L = len(intron)
        if seq.count(intron) == 1 and rc(seq).count(intron) == 0:
            strand = '+'; f0 = seq.find(intron); c0 = f0 + i
        elif rc(seq).count(intron) == 1 and seq.count(intron) == 0:
            strand = '-'; p = rc(seq).find(intron); f0 = n - p - L; c0 = n - (p + i) - 30
        else:
            print("FAIL %-24s intron not unique in its window" % key); fail += 1; continue
        e = {"species": sp, "assembly": acc, "assembly_name": aname, "genome_file": gfile, "seqid": seqid,
             "strand": strand, "intron_start": w0 + f0 + 1, "intron_end": w0 + f0 + L,
             "cassette_start": w0 + c0 + 1, "cassette_end": w0 + c0 + 30,
             "window_file": wdir + "/" + wfile, "consensus_identity": score, "i": i, "intron": intron}
        if key in NOTE: e["note"] = NOTE[key]
        D[key] = e
        print("ok   %-24s %s %s %s:%d-%d(%s) intron %d nt, cassette at %d: %s (consensus %d/10)"
              % (key, acc, aname, seqid.split()[0], e["intron_start"], e["intron_end"], strand, L, i, w, score))
    for key, wdir in NOT_MEASURED:
        try: best(os.path.join(wd, wdir)); print("note %-24s a cassette was found; not used (not in the original analysis)" % key)
        except Exception:
            print("NA   %-24s no anchor-bracketed intron with a cassette window in %s (recorded as NA, not absent)" % (key, wdir))
    if fail == 0:
        with open(out, "w") as fh: fh.write(json.dumps(D, indent=1) + "\n")
        print("wrote %s (%d taxa)" % (out, len(D)))
    print("GUARD_SUMMARY stage=extract_introns taxa=%d fail=%d" % (len(D), fail))
    return 1 if (fail or not D) else 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
