#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""For taxa whose species-call locus has an H-type downstream anchor: where in the A-C
interval does the recorded cassette lie, and does the interval contain a second
anchor-like exon ([GH]YF.DAW) downstream of it? (manuscript section 5.5)

Why: with an H-type anchor the interval may contain the G-type exon, so in principle the
best window in the interval could lie downstream of the G-type exon instead of right below
exon A. This measures the recorded cassette DNA position; calls are not recomputed.

Port of T7 `_audit/locate_cassette.py`. Changes: sequence from data/anchors/slices/, T7
records from data/anchors/t7_cassette_calls.tsv / t7_cassette_dna.tsv (locus tag translated),
no time-box/resume. Output: results/anchors/audit_locate/<label>.json (same fields).
"""
import glob, json, os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import DATA, GFF_DIR, RESULTS, parse_gff, loci_of, read_contigs, tr, rc

PARTS = os.path.join(RESULTS, "audit_parts")
OUT = os.path.join(RESULTS, "audit_locate")


def main():
    if os.path.isdir(OUT): shutil.rmtree(OUT)
    os.makedirs(OUT)
    dna = {}
    for ln in open(os.path.join(DATA, "t7_cassette_dna.tsv"), encoding="utf-8").read().splitlines()[1:]:
        f = ln.split("\t")
        if len(f) >= 4 and f[3]: dna[f[0].replace(" ", "_")] = (f[2], f[3])
    calls = open(os.path.join(DATA, "t7_cassette_calls.tsv"), encoding="utf-8").read().splitlines()[1:]
    targets = [json.load(open(p, encoding="utf-8")) for p in sorted(glob.glob(os.path.join(PARTS, "*.json")))]
    sel = []
    for r in targets:
        if r.get("status") != "ok": continue
        lab = r["label"]
        if lab not in dna: continue
        # species-call locus = the locus whose interval length equals the recorded one
        recint = None
        for ln in calls:
            f = ln.split("\t")
            if f[0].replace(" ", "_") == lab and "[locus" not in f[0]: recint = f[5]
        hit = [L for L in r["loci"] if str(L["interval_nt"]) == str(recint)]
        if hit and hit[0]["type"] == "H": sel.append((lab, r, hit[0]))
    print("GUARD_SUMMARY stage=locate targets=%d" % len(sel))
    n = 0
    for lab, r, L in sel:
        gff = os.path.join(GFF_DIR, lab + ".gff")
        mr = parse_gff(gff); LL = loci_of(mr)
        x = [y for y in LL if y["hi"] - y["lo"] + 1 == L["interval_nt"]][0]
        seqs = read_contigs(lab, {x["contig"]})
        s = seqs[x["contig"]]; intron = s[x["lo"] - 1:x["hi"]]
        if x["strand"] == "-": intron = rc(intron)
        cas_aa, cas_dna = dna[lab]
        pos = intron.find(cas_dna)
        # every [GH]YF.DAW exon start inside the interval, any frame
        inner = []
        for m in re.finditer(r'(?=AG)', intron):
            i = m.start() + 2
            aa = tr(intron[i:i + 24])
            if re.match(r'^[GH]YF.DAW', aa): inner.append({"offset": i, "aa8": aa[:8]})
        rec = {"label": lab, "interval_nt": len(intron), "anchor_type": L["type"], "anchor_aa8": L["exonC_aa8"],
               "cassette_aa": cas_aa, "cassette_dna": cas_dna, "cassette_offset": pos,
               "dist_from_exonA_end": pos, "dist_to_interval_end": (len(intron) - pos - 30) if pos >= 0 else None,
               "inner_anchor_like": inner}
        json.dump(rec, open(os.path.join(OUT, lab + ".json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        n += 1
        print("  %-26s interval %8s  cassette %s  offset %s from exon A  to end %s  inner [GH]YF.DAW %d %s" % (
            lab, format(len(intron), ","), cas_aa, format(pos, ",") if pos >= 0 else "NOT FOUND",
            format(len(intron) - pos - 30, ",") if pos >= 0 else "-", len(inner), [d["aa8"] for d in inner][:4]))
    print("GUARD_SUMMARY stage=locate done=%d fail=%d" % (n, len(sel) - n))
    return 0 if n == len(sel) and n > 0 else 1


if __name__ == "__main__":
    sys.exit(main())
