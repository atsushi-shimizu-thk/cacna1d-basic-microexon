#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Local audit: which exon did the downstream anchor land on, per taxon (manuscript section 5.5).

Why: the downstream anchor is not constitutive; it is the first member of a tandem pair of
homologous 84-nt alternative exons (historical exons 31/31A). The bracket rule fixes the
downstream side at the exon where miniprot placed query residue 1263 onward. If that exon
is the H-type member, the A-C interval grows by ~550 bp. For every taxon this script
reports whether the anchor hit is G-type or H-type and the interval length.
It does not recompute calls, null tests or any number of the ledger: it re-reads and lists.

Port of T7 `_audit/audit_downstream_anchor.py` (2026-09-04 run). Changes: sequence is read
from data/anchors/slices/ instead of whole assemblies; the taxon set is the GFFs shipped in
data/anchors/miniprot/ (= the 43 GFFs of the stored run: R2 GFFs where both packages had
one, T7 otherwise); status and package strings are in English (see docs/anchors.md);
no time-box/resume (the run takes seconds).
Output: results/anchors/audit_parts/<label>.json (one record per taxon, same fields as the original).
"""
import glob, json, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import (GFF_DIR, RESULTS, genome_table, parse_gff, loci_of, read_contigs,
                       slice_path, tr, rc)

PARTS = os.path.join(RESULTS, "audit_parts")
GTYPE = "GYFSDAWN"     # first 8 residues of human G-type (the downstream anchor of the paper)
HTYPE = "HYFTDAWN"     # the other member of the tandem pair (H-type)


def classify(aa8):
    if not aa8 or len(aa8) < 8: return "unreadable", None, None
    dg = sum(a == b for a, b in zip(aa8, GTYPE)); dh = sum(a == b for a, b in zip(aa8, HTYPE))
    if dg > dh: return "G", dg, dh
    if dh > dg: return "H", dg, dh
    return "tie", dg, dh


def main():
    gt = genome_table()
    srcs = {}
    for gff in sorted(glob.glob(os.path.join(GFF_DIR, "*.gff"))):
        lab = os.path.basename(gff)[:-4]
        srcs[lab] = (gff, gt[lab]["source"])
    print("GUARD_SUMMARY stage=audit_setup taxa=%d" % len(srcs))
    if os.path.isdir(PARTS): shutil.rmtree(PARTS)
    os.makedirs(PARTS)
    done = 0; errors = 0
    for lab, (gff, pkgname) in sorted(srcs.items()):
        outp = os.path.join(PARTS, lab + ".json")
        rec = {"label": lab, "source": pkgname, "gff": os.path.basename(gff)}
        try:
            mrnas = parse_gff(gff); L = loci_of(mrnas)
            rec["n_mrna"] = len(mrnas); rec["n_loci"] = len(L)
            if not L:
                rec["status"] = "no-bracket"
                json.dump(rec, open(outp, "w", encoding="utf-8"), ensure_ascii=False); done += 1
                print("  %-28s no-bracket" % lab); continue
            rec["genome"] = os.path.basename(gt[lab]["genome_file"])
            sp = slice_path(lab)
            if not os.path.exists(sp):
                # "cannot read" is not "absent": say where we looked.
                rec["status"] = "genome-not-resolved (looked in: data/anchors/slices/%s)" % os.path.basename(sp)
                json.dump(rec, open(outp, "w", encoding="utf-8"), ensure_ascii=False); done += 1
                print("  %-28s slice missing" % lab); continue
            seqs = read_contigs(lab, {x["contig"] for x in L})
            out = []
            for x in L:
                s = seqs.get(x["contig"])
                aa8 = ""
                if s:
                    if x["strand"] == "+": sub = s[x["cstart"] - 1:x["cstart"] - 1 + 24]
                    else:                  sub = rc(s[x["cstart"] - 24:x["cstart"]])
                    aa8 = tr(sub)
                typ, dg, dh = classify(aa8)
                out.append({"contig": x["contig"], "strand": x["strand"], "interval_nt": x["hi"] - x["lo"] + 1,
                            "exonC_aa8": aa8, "type": typ, "id_to_G": dg, "id_to_H": dh})
            rec["loci"] = out; rec["status"] = "ok"
        except Exception as e:
            rec["status"] = "ERROR: %s" % e; errors += 1
        json.dump(rec, open(outp, "w", encoding="utf-8"), ensure_ascii=False, indent=1); done += 1
        l0 = rec.get("loci", [{}])[0]
        print("  %-28s %-10s loci %s  interval %s  downstream %s -> %s" % (
            lab, rec["status"][:10], rec.get("n_loci", "-"),
            format(l0.get("interval_nt", 0), ",") if l0 else "-", l0.get("exonC_aa8", "-"), l0.get("type", "-")))
    print("GUARD_SUMMARY stage=audit done=%d fail=%d" % (done, errors))
    return 1 if (errors or done == 0) else 0


if __name__ == "__main__":
    sys.exit(main())
