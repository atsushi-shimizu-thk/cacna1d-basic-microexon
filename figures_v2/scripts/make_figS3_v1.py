#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Fig. S3 (v1 2026-12-03; was Supplementary Figure 3 of 11-03): the microexon in the two cacna1d paralogs of five teleosts.
#   Input : data/paralogs/paralog_final.tsv (env PARALOG_TSV)
#   Output: argv[1] (SVG)
#   v1: no title, caption or interpretation inside the image; no red/green pair; rainbow trout drawn as rows (was a footnote);
#       the flanking exons are shown as boxes without residues (the downstream residue differs between taxa).
import csv, os, sys, html
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from fig_common import COL
from names_v1 import COMMON
P = os.environ.get("PARALOG_TSV", os.path.join(ROOT, "data", "paralogs", "paralog_final.tsv"))
OUT = sys.argv[1]
rows = [r for r in csv.DictReader(open(P, encoding="utf-8"), delimiter="\t") if r.get("species")]
order = ["Electrophorus electricus", "Ictalurus punctatus", "Danio rerio", "Oryzias latipes", "Oncorhynchus mykiss"]
assert [r["species"] for r in rows if r["species"] in order] and set(r["species"] for r in rows) == set(order), "species set changed"
def net(p): return sum(c in "KR" for c in p) - sum(c in "DE" for c in p)
for r in rows:
    if r["state"] == "cassette+":
        assert len(r["cassette_aa"]) == 10 and net(r["cassette_aa"]) == int(r["net"]), r["species"]
LAB = {"cacna1da": "cacna1da", "cacna1db": "cacna1db", "copy_with_module": "copy not assigned", "cacna1da-annotated": "annotated *cacna1da*"}
EVI = lambda e: "RefSeq annotation" if e.startswith("RefSeq") else "protein-to-genome alignment"

RH = 22; TOP = 34; FS = 12
X_SP = 12; X_PA = 230; X_A = 380; X_C0 = 440; CW = 16; X_C = X_C0 + 10 * CW + 4; X_NET = X_C + 70; X_EV = X_NET + 40; X_LOC = X_EV + 190
W = X_LOC + 110
n = len(rows); H = TOP + n * RH + 4 * 10 + 6
o = []; A = o.append; esc = lambda s: html.escape(s, quote=True)
A('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Arial, Helvetica, sans-serif">' % (W, H, W, H))
A('<rect width="100%" height="100%" fill="#ffffff"/>')
for x, s, anc in ((X_SP, "species", "start"), (X_PA, "copy", "start"), (X_C0 + 5 * CW - 8, "microexon (10 residues)", "middle"),
                  (X_NET, "net", "middle"), (X_EV, "assignment", "start"), (X_LOC, "sequence", "start")):
    A('<text x="%d" y="%d" font-size="10.5" fill="#444" text-anchor="%s">%s</text>' % (x, TOP - 14, anc, s))
y = TOP; prev = None; drawn = 0
for sp in order:
    sub = [r for r in rows if r["species"] == sp]
    sub.sort(key=lambda r: 0 if r["state"] == "cassette+" else 1)
    if prev is not None: y += 10
    A('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#e3e6ea"/>' % (X_SP, y - RH / 2 - 2, W - 10, y - RH / 2 - 2))
    A('<text x="%d" y="%.1f" font-size="%d" font-style="italic" fill="#111">%s</text>' % (X_SP, y + 4, FS, esc(sp)))
    A('<text x="%d" y="%.1f" font-size="10.5" fill="#555">%s</text>' % (X_SP, y + 4 + RH, esc(COMMON[sp])))
    for r in sub:
        yy = y + 4
        lab = LAB[r["paralog"]]
        if lab.startswith("cacna1d"): A('<text x="%d" y="%.1f" font-size="%d" font-style="italic" fill="#111">%s</text>' % (X_PA, yy, FS, esc(lab)))
        elif "*" in lab: A('<text x="%d" y="%.1f" font-size="%d" fill="#111">annotated <tspan font-style="italic">cacna1da</tspan></text>' % (X_PA, yy, FS))
        else: A('<text x="%d" y="%.1f" font-size="%d" fill="#111">%s</text>' % (X_PA, yy, FS, esc(lab)))
        A('<rect x="%d" y="%.1f" width="44" height="14" fill="#d9dde3"/><text x="%d" y="%.1f" font-size="10" fill="#333" text-anchor="middle">exon A</text>' % (
            X_A, yy - 11, X_A + 22, yy))
        A('<rect x="%d" y="%.1f" width="44" height="14" fill="#d9dde3"/><text x="%d" y="%.1f" font-size="10" fill="#333" text-anchor="middle">exon C</text>' % (
            X_C, yy - 11, X_C + 22, yy))
        if r["state"] == "cassette+":
            for k, c in enumerate(r["cassette_aa"]):
                A('<text x="%.1f" y="%.1f" font-size="%d" font-family="Courier New, Courier, monospace" text-anchor="middle" fill="%s"%s>%s</text>' % (
                    X_C0 + k * CW, yy, FS + 0.5, COL.get(c, "#222"), ' font-weight="bold"' if c in COL else "", c))
            v = int(r["net"]); s = ("+%d" % v) if v > 0 else ("−%d" % -v if v < 0 else "0")
            A('<text x="%d" y="%.1f" font-size="%d" text-anchor="middle"%s>%s</text>' % (X_NET, yy, FS, ' font-weight="bold"' if v > 0 else "", s))
        else:
            A('<rect x="%d" y="%.1f" width="%d" height="14" fill="none" stroke="#777" stroke-dasharray="3,2"/>' % (X_C0 - 8, yy - 11, 10 * CW))
            A('<text x="%.1f" y="%.1f" font-size="10" fill="#555" text-anchor="middle">no cassette</text>' % (X_C0 - 8 + 5 * CW, yy - 1))
            A('<text x="%d" y="%.1f" font-size="%d" text-anchor="middle" fill="#888">–</text>' % (X_NET, yy, FS))
        A('<text x="%d" y="%.1f" font-size="10.5" fill="#444">%s</text>' % (X_EV, yy, EVI(r["evidence"])))
        A('<text x="%d" y="%.1f" font-size="10.5" fill="#444" font-family="Courier New, Courier, monospace">%s</text>' % (X_LOC, yy, esc(r["locus"])))
        y += RH; drawn += 1
    prev = sp
A('</svg>')
open(OUT, "w", encoding="utf-8").write("\n".join(o))
print("wrote %s canvas %dx%d rows=%d/%d" % (OUT, W, H, drawn, len(rows)))
print("GUARD_SUMMARY stage=figS3_v1 processed=%d fail=%d" % (drawn, 0 if drawn == len(rows) else 1))
sys.exit(0 if drawn == len(rows) else 1)
