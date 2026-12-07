#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Fig. S2 (v1 2026-12-03; was Supplementary Figure 1 of 11-03): the 30-nt microexon as ten codons in the 52 taxa.
#   Inputs : data/ledger/dna_ledger52.tsv (env DNA_LEDGER52), in/tree52_timetree.nwk (env TREE52) for the row order (= Fig. 1)
#   Output : argv[1] (SVG)
#   Each 30-nt sequence is translated and checked against cassette_aa before drawing (stops otherwise).
#   Flanking dinucleotides: AG ... GT unless listed in FLANK (the five Muroidea; values as in the 11-03 generator make_dna_fig.py).
#   No title, caption or interpretation inside the image; rows are not faded (v1: the sequences are genomic, wording "splice acceptor disrupted").
import csv, os, sys, html
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "scripts", "common"))
from seqtools import tr
from fig_common import COL
from names_v1 import COMMON, tip_order, show

LED = os.environ.get("DNA_LEDGER52", os.path.join(ROOT, "data", "ledger", "dna_ledger52.tsv"))
TRE = os.environ.get("TREE52", os.path.join(ROOT, "in", "tree52_timetree.nwk"))
OUT = sys.argv[1]
FLANK = {"Cricetulus griseus": ("GG", "GT"), "Mesocricetus auratus": ("GG", "GT"), "Peromyscus leucopus": ("GG", "GT"),
         "Rattus norvegicus": ("GG", "GT"), "Mus musculus": ("GG", "TG")}

rows = {r["species"]: r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")}
_, tips = tip_order(TRE)
assert len(rows) == 52 and set(tips) == set(rows) == set(COMMON)
for sp, r in rows.items():
    assert len(r["cassette_dna"]) == 30 and tr(r["cassette_dna"]) == r["cassette_aa"], sp
broken = [sp for sp in tips if rows[sp]["splice"] == "broken"]
assert set(broken) == set(FLANK), broken

RH = 19.0; TOP = 34.0; FS = 11.5
X_SP = 12; X_CN = X_SP + 190; X_ACC = X_CN + 205; X_C0 = X_ACC + 30; CW = 40; X_DON = X_C0 + 10 * CW - 6; X_NET = X_DON + 46
W = X_NET + 30; H = TOP + 52 * RH + 74
RED = "#C0392B"; DIM = "#8a9099"; BEIGE = "#fbf3dc"; GREY = "#e4e4e4"
def net(p): return sum(c in "KR" for c in p) - sum(c in "DE" for c in p)
o = []; A = o.append
A('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Arial, Helvetica, sans-serif">' % (W, H, W, H))
A('<rect width="100%" height="100%" fill="#ffffff"/>')
for i, sp in enumerate(tips):
    r = rows[sp]; y = TOP + i * RH
    fill = GREY if r["splice"] == "broken" else (BEIGE if r["er"].startswith("present") else None)
    if fill: A('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"/>' % (X_SP - 4, y - RH / 2, W - X_SP, RH, fill))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444">species</text>' % (X_SP, TOP - 16))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444">common name</text>' % (X_CN, TOP - 16))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444" text-anchor="middle">acceptor</text>' % (X_ACC - 2, TOP - 16))
for k in range(10):
    A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#666" text-anchor="middle">%d</text>' % (X_C0 + k * CW + 14, TOP - 16, k + 1))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444" text-anchor="middle">donor</text>' % (X_DON + 8, TOP - 16))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444" text-anchor="middle">net</text>' % (X_NET, TOP - 16))
esc = lambda s: html.escape(s, quote=True)
for i, sp in enumerate(tips):
    r = rows[sp]; y = TOP + i * RH + FS * 0.36
    A('<text x="%d" y="%.1f" font-size="%.1f" font-style="italic" fill="#111">%s</text>' % (X_SP, y, FS, esc(show(sp))))
    A('<text x="%d" y="%.1f" font-size="%.1f" fill="#444">%s</text>' % (X_CN, y, FS - 0.5, esc(COMMON[sp])))
    mono = 'font-family="Courier New, Courier, monospace"'
    if r["splice"] in ("ok", "broken"):
        acc, don = FLANK.get(sp, ("AG", "GT"))
        A('<text x="%d" y="%.1f" font-size="%.1f" %s text-anchor="middle" fill="%s"%s>%s</text>' % (
            X_ACC - 2, y, FS, mono, RED if acc != "AG" else DIM, ' font-weight="bold"' if acc != "AG" else "", acc.lower()))
        A('<text x="%d" y="%.1f" font-size="%.1f" %s text-anchor="middle" fill="%s"%s>%s</text>' % (
            X_DON + 8, y, FS, mono, RED if don != "GT" else DIM, ' font-weight="bold"' if don != "GT" else "", don.lower()))
    dna = r["cassette_dna"]; aa = r["cassette_aa"]
    for k in range(10):
        c = aa[k]; col = COL.get(c, "#222")
        A('<text x="%.1f" y="%.1f" font-size="%.1f" %s text-anchor="middle" fill="%s"%s>%s</text>' % (
            X_C0 + k * CW + 14, y, FS, mono, col, ' font-weight="bold"' if c in COL else "", dna[3 * k:3 * k + 3]))
    v = net(aa); s = ("+%d" % v) if v > 0 else ("−%d" % -v if v < 0 else "0")
    A('<text x="%d" y="%.1f" font-size="%.1f" text-anchor="middle" fill="#111"%s>%s</text>' % (X_NET, y, FS, ' font-weight="bold"' if v > 0 else "", s))
ky = TOP + 52 * RH + 20
x = X_SP
for c, lab in (("R", "Arg"), ("K", "Lys"), ("D", "Asp"), ("E", "Glu")):
    A('<text x="%d" y="%.1f" font-size="12" font-weight="bold" font-family="Courier New, Courier, monospace" fill="%s">%s</text>' % (x, ky, COL[c], c))
    A('<text x="%d" y="%.1f" font-size="10.5" fill="#333">%s codon</text>' % (x + 12, ky, lab)); x += 92
A('<text x="%d" y="%.1f" font-size="10.5" fill="#333">other codons in black; net = (K + R) − (D + E) of the encoded decapeptide</text>' % (x + 4, ky))
ky2 = ky + 20
A('<rect x="%d" y="%.1f" width="14" height="11" fill="%s"/>' % (X_SP, ky2 - 9, BEIGE))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#333">electroreceptive organ reported</text>' % (X_SP + 20, ky2))
A('<rect x="%d" y="%.1f" width="14" height="11" fill="%s"/>' % (X_SP + 230, ky2 - 9, GREY))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#333">splice acceptor disrupted; dinucleotides that differ from ag / gt in red</text>' % (X_SP + 250, ky2))
A('</svg>')
open(OUT, "w", encoding="utf-8").write("\n".join(o))
print("wrote %s canvas %dx%d rows=%d translated_ok=52 acceptor_disrupted=%d no_flank(cDNA)=%d" % (
    OUT, W, H, len(tips), len(broken), sum(rows[s]["splice"] not in ("ok", "broken") for s in tips)))
print("GUARD_SUMMARY stage=figS2_v1 processed=52 fail=0")
