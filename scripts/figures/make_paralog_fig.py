#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Supplementary Figure 3: teleost cacna1d paralogy (Ts3R). cacna1da keeps the cassette; no
# qualifying cassette is recovered at cacna1db.
#   Input : data/paralogs/paralog_final.tsv (env PARALOG_TSV)
#           data/ledger/ledger52.tsv (env LEDGER52; only to count teleost clade values)
#   Output: results/figures/SupFigure3_teleost_paralogy.svg (or argv[1])
import os, sys, csv, html
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "scripts", "common"))
from seqtools import tr, charge
from fig_common import (COL, BASIC_COL, ACID_COL, marker, chevron, cross,
                        twidth, rich, wrap, er_class, ledger_counts)
PARALOG_TSV = os.environ.get("PARALOG_TSV", os.path.join(REPO, "data", "paralogs", "paralog_final.tsv"))
LEDGER52 = os.environ.get("LEDGER52", os.path.join(REPO, "data", "ledger", "ledger52.tsv"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "figures", "SupFigure3_teleost_paralogy.svg")

META = {
 "Electrophorus electricus": ("electric eel", "Gymnotiformes", "reported"),
 "Ictalurus punctatus":      ("channel catfish", "Siluriformes", "reported"),
 "Danio rerio":              ("zebrafish", "Cypriniformes", "not reported"),
 "Oryzias latipes":          ("medaka", "Beloniformes", "not reported"),
 "Paramormyrops kingsleyae": ("elephantfish", "Osteoglossiformes", "reported"),
 "Oncorhynchus mykiss":      ("rainbow trout", "Salmoniformes", "not reported"),
}
def load():
    """Read paralog_final.tsv. Oncorhynchus (Ss4R exception) is left out of the figure body and
    described in a footnote instead."""
    d = {}
    f = PARALOG_TSV
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        if r["species"].startswith("Oncorhynchus"): continue
        if r["paralog"] not in ("cacna1da", "cacna1db"): continue
        d.setdefault(r["species"], {})[r["paralog"]] = {
            "state": r["state"], "aa": r["cassette_aa"] if r["cassette_aa"] != "-" else "",
            "inter": ""}
    return d
data = load()
species = [x for x in ["Electrophorus electricus","Ictalurus punctatus","Danio rerio","Oryzias latipes"] if x in data]

_par = list(csv.DictReader(open(PARALOG_TSV, encoding="utf-8"), delimiter="\t"))
ORDERS_PAR = sorted({r["order"] for r in _par if r.get("order")})
_led = LEDGER52
ORDERS_TEL = sorted({r["clade"] for r in csv.DictReader(open(_led, encoding="utf-8"), delimiter="\t")
                     if r.get("clade") and "Teleostei" in r["clade"]})
_body_orders = {META[sp][1] for sp in species}
assert _body_orders <= set(ORDERS_PAR), "orders in the figure body missing from paralog_final.tsv: %s" % (
    sorted(_body_orders - set(ORDERS_PAR)),)
assert len(ORDERS_PAR) == len(_body_orders) + 1, \
    "order count mismatch (expected body %d + 1 footnote; paralog_final has %d)" % (
        len(_body_orders), len(ORDERS_PAR))
assert len(ORDERS_PAR) <= len(ORDERS_TEL), "more paralogy orders than teleost clade values in the ledger"
_W2 = {1:"one",2:"two",3:"three",4:"four",5:"five",6:"six",7:"seven",8:"eight",9:"nine",10:"ten"}
N_PAR_W = _W2[len(ORDERS_PAR)]
N_TEL_W = _W2[len(ORDERS_TEL)]

INK, DIM, LINE, HI, ACC = "#1a1a1a", "#8a9099", "#e3e6ea", "#fff6e0", "#b26b00"
RED, GREENISH = "#c0392b", "#2e7d32"
def esc(s): return html.escape(str(s))

padL = 26
W = 1180
rowH = 26; blockH = 62
H = None
o = []; a = o.append
a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="__H__" viewBox="0 0 {W} __H__" font-family="Helvetica,Arial,sans-serif">')
a(f'<rect width="{W}" height="__H__" fill="#ffffff"/>')
a(f'<text x="{padL}" y="30" font-size="17" font-weight="700" fill="{INK}">Supplementary Figure 3.  Teleost <tspan font-style="italic">cacna1d</tspan> paralogy: the microexon is kept on one copy, and is not recovered at <tspan font-style="italic">cacna1db</tspan></text>')
a(f'<text x="{padL}" y="52" font-size="12" fill="{DIM}">After the teleost genome duplication (Ts3R), the ancestral <tspan font-style="italic">cacna1d</tspan> is retained as two paralogs. The module is kept on one copy in all {N_PAR_W} teleost orders analysed for paralogy; the reciprocal pattern is</text>')
a(f'<text x="{padL}" y="68" font-size="12" fill="{DIM}">resolved in four of them — <tspan font-style="italic">cacna1da</tspan> keeps the 30-nt module and no qualifying cassette is recovered at <tspan font-style="italic">cacna1db</tspan>, exon A joining exon C — with Salmoniformes unresolved.</text>')
# T21 (2026-09-29): the sentence below ran past the right edge (x 1355 > 1180) since the 09-04 version; own line now,
# and the body below is shifted down by one line (HDR_SHIFT).
a(f'<text x="{padL}" y="84" font-size="12" fill="{DIM}">Paralog identity is fixed by reference annotation and by genomic coordinates.</text>')
HDR_SHIFT = 16
a(f'<g transform="translate(0,{HDR_SHIFT})">')

# schematic of duplication
sy = 96
a(f'<text x="{padL}" y="{sy}" font-size="12" font-weight="700" fill="{ACC}">Ts3R duplication</text>')
a(f'<text x="{padL+150}" y="{sy-3}" font-size="12" font-style="italic" fill="{DIM}">ancestral cacna1d</text>')
a(f'<line x1="{padL+270}" y1="{sy-6}" x2="{padL+340}" y2="{sy-16}" stroke="{DIM}"/>')
a(f'<line x1="{padL+270}" y1="{sy-6}" x2="{padL+340}" y2="{sy+8}" stroke="{DIM}"/>')
a(f'<text x="{padL+346}" y="{sy-12}" font-size="12" font-style="italic" fill="{GREENISH}">cacna1da  (cassette kept +)</text>')
a(f'<text x="{padL+346}" y="{sy+12}" font-size="12" font-style="italic" fill="{RED}">cacna1db  (not recovered −)</text>')

# column headers
hy = sy + 40
a(f'<line x1="{padL}" y1="{hy-14}" x2="{W-padL}" y2="{hy-14}" stroke="{LINE}"/>')
x_lab = padL; x_par = padL+250; x_str = padL+330
a(f'<text x="{x_lab}" y="{hy}" font-size="11" fill="{DIM}">species (order)</text>')
a(f'<text x="{x_par}" y="{hy}" font-size="11" fill="{DIM}">paralog</text>')
a(f'<text x="{x_str}" y="{hy}" font-size="11" fill="{DIM}">domain-IV S2–S3:  exon A …IAFKP  |  cassette (10 aa)  |  GYF… exon C</text>')

def draw_cassette(x, y, aa):
    for i, r in enumerate(aa):
        cx = x + i * 15
        col = COL.get(r, INK)
        w = "700" if r in COL else "400"
        a(f'<text x="{cx}" y="{y}" font-family="monospace" font-size="12.5" font-weight="{w}" fill="{col}">{r}</text>')
    return x + 10 * 15

y = hy + 30
for sp in species:
    cn, order, er = META[sp]
    da = data[sp].get("cacna1da", {}); db = data[sp].get("cacna1db", {})
    if er == "reported":
        a(f'<rect x="{padL-4}" y="{y-16}" width="{W-2*padL+8}" height="{blockH-6}" fill="{HI}" opacity="0.5"/>')
    a(f'<text x="{x_lab}" y="{y}" font-size="12.5" font-style="italic" fill="{INK}">{esc(sp)}</text>')
    a(f'<text x="{x_lab}" y="{y+15}" font-size="10" fill="{DIM}">{esc(cn)} · {esc(order)}</text>')
    # --- cacna1da line ---
    a(f'<text x="{x_par}" y="{y}" font-size="11.5" font-style="italic" fill="{GREENISH}">cacna1da</text>')
    ax = x_str
    a(f'<text x="{ax}" y="{y}" font-family="monospace" font-size="12" fill="{DIM}">…IAFKP</text>')
    a(f'<line x1="{ax+52}" y1="{y-10}" x2="{ax+52}" y2="{y+3}" stroke="{LINE}"/>')
    if da.get("state") == "cassette+" and da.get("aa"):
        ex = draw_cassette(ax+60, y, da["aa"])
        a(f'<line x1="{ex+4}" y1="{y-10}" x2="{ex+4}" y2="{y+3}" stroke="{LINE}"/>')
        a(f'<text x="{ex+12}" y="{y}" font-family="monospace" font-size="12" fill="{DIM}">GYF…</text>')
        a(f'<text x="{ex+70}" y="{y}" font-size="11.5" font-weight="700" fill="{INK}">net {charge(da["aa"]):+d}</text>')
        a(f'<text x="{ex+130}" y="{y}" font-size="11" fill="{GREENISH}">cassette kept</text>')
    else:
        a(f'<text x="{ax+60}" y="{y}" font-size="11" fill="{DIM}">(pending fetch)</text>')
    # --- cacna1db line ---
    yb = y + 22
    a(f'<text x="{x_par}" y="{yb}" font-size="11.5" font-style="italic" fill="{RED}">cacna1db</text>')
    a(f'<text x="{ax}" y="{yb}" font-family="monospace" font-size="12" fill="{DIM}">…IAFKP</text>')
    a(f'<line x1="{ax+52}" y1="{yb-10}" x2="{ax+52}" y2="{yb+3}" stroke="{LINE}"/>')
    if db.get("state") == "cassette-":
        a(f'<rect x="{ax+60}" y="{yb-11}" width="{10*15-4}" height="15" fill="none" stroke="{RED}" stroke-width="1" stroke-dasharray="3,3"/>')
        a(f'<text x="{ax+60+(10*15-4)/2}" y="{yb}" font-size="10.5" text-anchor="middle" fill="{RED}">not recovered</text>')
        ex = ax+60+10*15
        a(f'<line x1="{ex+4}" y1="{yb-10}" x2="{ex+4}" y2="{yb+3}" stroke="{LINE}"/>')
        a(f'<text x="{ex+12}" y="{yb}" font-family="monospace" font-size="12" fill="{DIM}">GYF…</text>')
        a(f'<text x="{ex+70}" y="{yb}" font-size="11.5" font-weight="700" fill="{DIM}">net 0</text>')
        a(f'<text x="{ex+130}" y="{yb}" font-size="11" fill="{RED}">no qualifying cassette recovered</text>')
    else:
        a(f'<text x="{ax+60}" y="{yb}" font-size="10.5" font-style="italic" fill="{DIM}">not resolved from gene-region fetch (whole genome needed)</text>')
    y += blockH

# contrast box: two independent loss mechanisms
by = y + 6
a(f'<rect x="{padL-4}" y="{by-14}" width="{W-2*padL+8}" height="70" fill="#f7f8fa" stroke="{LINE}"/>')
a(f'<text x="{padL+6}" y="{by+2}" font-size="12" font-weight="700" fill="{INK}">Two independent routes to the same functional loss of the charged insert:</text>')
a(f'<text x="{padL+6}" y="{by+22}" font-size="11.5" fill="{INK}">• teleost <tspan font-style="italic">cacna1db</tspan>: <tspan fill="{RED}">no qualifying cassette recovered</tspan> — exon A adjoins exon C (not recovered, rather than deleted, pending synteny).</text>')
a(f'<text x="{padL+6}" y="{by+40}" font-size="11.5" fill="{INK}">• rodent (Muroidea): <tspan fill="{RED}">splice-acceptor point mutation</tspan> (<tspan font-family="monospace">AG→GG</tspan>) — the 30 nt persist as a pseudo-exon that cannot be spliced (see DNA supplementary).</text>')

a(f'<text x="{padL}" y="{by+74}" font-size="10.5" fill="{INK}"><tspan font-weight="700">Salmonid exception:</tspan> <tspan font-style="italic">Oncorhynchus mykiss</tspan> underwent a further duplication (Ss4R). The module is retained in one copy (<tspan font-family="monospace">LCVEKKDRDP</tspan>, net 0) while the copy carrying the</text>')
a(f'<text x="{padL}" y="{by+90}" font-size="10.5" fill="{INK}"><tspan font-style="italic">cacna1da</tspan> annotation lacks it, so the two-paralog dichotomy does not map onto the annotation in this lineage.</text>')
_fy = by + 112
_FB = W - 2*padL
for _l in wrap("Paralog assignment: reference annotation (Electrophorus, Ictalurus) or "
               "protein-to-genome placement checked against the annotated gene coordinates "
               "(Danio, Oryzias). Non-teleost lineages carry a single cassette-bearing ortholog.",
               10.5, _FB):
    a(f'<text x="{padL}" y="{_fy}" font-size="10.5" fill="{DIM}">{esc(_l)}</text>'); _fy += 15
# State the count once ("five of the six teleost orders in the panel")
for _l in wrap("Orders sampled for paralogy: " + ", ".join(ORDERS_PAR) +
               f" ({N_PAR_W} of the {N_TEL_W} teleost orders in the panel of Fig. 1).", 10.5, _FB):
    a(f'<text x="{padL}" y="{_fy}" font-size="10.5" fill="{DIM}">{esc(_l)}</text>'); _fy += 15
a('</g>')
a('</svg>')
H = int(_fy + 8 + HDR_SHIFT)
open(OUT, "w", encoding="utf-8").write("\n".join(o).replace("__H__", str(H)))
print("wrote %s (species %d / cassette+ found %d / canvas %dx%d)." % (OUT, len(species),
      sum(1 for s in species if data[s].get("cacna1da",{}).get("state")=="cassette+"), W, H))
print("  orders: paralogy %d %s / teleost clade values in ledger %d %s" % (
      len(ORDERS_PAR), ORDERS_PAR, len(ORDERS_TEL), ORDERS_TEL))
