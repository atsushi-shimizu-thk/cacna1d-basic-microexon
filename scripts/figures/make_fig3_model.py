#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# @kind: tool
# Fig 3 (conceptual model, paper). Grounded in data, marked as hypothesis.
#   A. one module, two controls (analog charge tuning + digital splicing switch)
#   B. deployment & loss across evolution (polarity + two loss routes)
#   C. same part, two receptors (hypothesis) + the test
#   Input : data/ledger/ledger52.tsv (env LEDGER52); ledger-derived counts via ledger_counts().
#   Output: results/figures/Figure3_model.svg (or argv[1])
#   Some numbers in this figure are typed text, not computed: see docs/figures.md.
import html, csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "scripts", "common"))
from fig_common import (COL, BASIC_COL, ACID_COL, marker, chevron, cross,
                        twidth, rich, wrap, er_class, ledger_counts)
_rows = [r for r in csv.DictReader(open(os.environ.get("LEDGER52", os.path.join(REPO, "data", "ledger", "ledger52.tsv")), encoding="utf-8"),
                                   delimiter="\t") if r.get("species")]
AGG = ledger_counts(_rows)
N = AGG["N"]
INK, DIM, LINE, PANEL, HI = "#1a1a1a", "#7f858c", "#e3e6ea", "#f7f8fa", "#fff6e0"
ACC, RED, GREEN = "#b26b00", "#c0392b", "#2e7d32"
def esc(s): return html.escape(str(s))
W, H = 1180, 1078
o = []; a = o.append
a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif">')
a(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
a(f'<text x="26" y="30" font-size="17" font-weight="700" fill="{INK}">Figure 3.  A conserved tuning module: charge set at the locus, deployment switched by splicing <tspan fill="{DIM}" font-weight="400" font-size="13">(hypothesis)</tspan></text>')

# ---------- Panel A ----------
ay = 60
a(f'<rect x="20" y="{ay}" width="{W-40}" height="270" rx="6" fill="{PANEL}" stroke="{LINE}"/>')
a(f'<text x="34" y="{ay+24}" font-size="13" font-weight="700" fill="{ACC}">A.  One module, two kinds of control</text>')
# the decapeptide as 10 cells (example = skate KKKER-type shown generically)
cells = [("I","v"),("F","v"),("V","core"),("D","ov"),("Q","ov"),("K","core"),("E","ov"),("R","core"),("T","ov"),("F","v")]
cx0, cyr, cw = 60, ay+70, 40
for i,(res,kind) in enumerate(cells):
    x = cx0 + i*cw
    if kind=="core":
        a(f'<rect x="{x}" y="{cyr-22}" width="34" height="30" rx="4" fill="{INK}"/>')
        a(f'<text x="{x+17}" y="{cyr}" font-family="monospace" font-size="15" font-weight="700" text-anchor="middle" fill="#ffffff">{res}</text>')
    elif kind=="ov":
        a(f'<rect x="{x}" y="{cyr-22}" width="34" height="30" rx="4" fill="#ffffff" stroke="{ACC}" stroke-width="1.6"/>')
        a(f'<text x="{x+17}" y="{cyr}" font-family="monospace" font-size="15" font-weight="700" text-anchor="middle" fill="{ACC}">{res}</text>')
    else:
        a(f'<rect x="{x}" y="{cyr-22}" width="34" height="30" rx="4" fill="#ffffff" stroke="{LINE}"/>')
        a(f'<text x="{x+17}" y="{cyr}" font-family="monospace" font-size="14" text-anchor="middle" fill="{DIM}">{res}</text>')
    a(f'<text x="{x+17}" y="{cyr+22}" font-size="9" text-anchor="middle" fill="{DIM}">{i+1}</text>')
# legend for cells
a(f'<rect x="{cx0}" y="{cyr+38}" width="16" height="14" fill="{INK}"/>')
a(f'<text x="{cx0+22}" y="{cyr+49}" font-size="11" fill="{INK}">conserved core — positions 3, 6, 8 (V / basic / basic): '
  f'{AGG["pos3_V"]}/{N}, {AGG["pos6_basic"]}/{N}, {AGG["pos8_basic"]}/{N}; intact in all '
  f'{AGG["core_ok_present"]}/{AGG["present"]} taxa with a reported organ</text>')
a(f'<rect x="{cx0}" y="{cyr+58}" width="16" height="14" fill="#ffffff" stroke="{ACC}" stroke-width="1.6"/>')
a(f'<text x="{cx0+22}" y="{cyr+69}" font-size="11" fill="{INK}">charge overlay — positions 4, 5, 7, 9 vary across taxa '
  f'(net {AGG["net_min"]:+d} … {AGG["net_max"]:+d}). Set at the locus; not adjustable within an animal</text>')
# analog knob (right)
kx = 900
a(f'<circle cx="{kx}" cy="{ay+80}" r="30" fill="#ffffff" stroke="{ACC}" stroke-width="2"/>')
a(f'<line x1="{kx}" y1="{ay+80}" x2="{kx+18}" y2="{ay+62}" stroke="{ACC}" stroke-width="3" stroke-linecap="round"/>')
for ang,lab in [(-40,"−"),(40,"+")]:
    import math
    rx=kx+38*math.cos(math.radians(ang-90)); ry=ay+80+38*math.sin(math.radians(ang-90))
a(f'<text x="{kx}" y="{ay+130}" font-size="11" font-weight="700" text-anchor="middle" fill="{ACC}">ANALOG — across lineages</text>')
a(f'<text x="{kx}" y="{ay+146}" font-size="10.5" text-anchor="middle" fill="{DIM}">the charge setting changes by</text>')
a(f'<text x="{kx}" y="{ay+160}" font-size="10.5" text-anchor="middle" fill="{DIM}">substitution at the locus,</text>')
a(f'<text x="{kx}" y="{ay+174}" font-size="9.5" text-anchor="middle" fill="{DIM}">and sets the activation</text>')
a(f'<text x="{kx}" y="{ay+186}" font-size="9.5" text-anchor="middle" fill="{DIM}">threshold (skate: neutralise</text>')
a(f'<text x="{kx}" y="{ay+198}" font-size="9.5" text-anchor="middle" fill="{DIM}">→ +threshold, current↓; Bellono 2017)</text>')
# digital splice switch (below the cells)
sy = cyr+92
a(f'<text x="{cx0}" y="{sy+6}" font-size="12" font-weight="700" fill="{INK}">splicing switch</text>')
# ON
a(f'<rect x="{cx0+130}" y="{sy-10}" width="150" height="26" rx="13" fill="{GREEN}" opacity="0.15" stroke="{GREEN}"/>')
a(f'<circle cx="{cx0+267}" cy="{sy+3}" r="10" fill="{GREEN}"/>')
a(f'<text x="{cx0+142}" y="{sy+7}" font-size="11" fill="{GREEN}">exon included</text>')
a(f'<text x="{cx0+295}" y="{sy+7}" font-size="11" fill="{INK}">→ module present</text>')
# OFF
a(f'<rect x="{cx0+450}" y="{sy-10}" width="150" height="26" rx="13" fill="{DIM}" opacity="0.12" stroke="{DIM}"/>')
a(f'<circle cx="{cx0+463}" cy="{sy+3}" r="10" fill="{DIM}"/>')
a(f'<text x="{cx0+480}" y="{sy+7}" font-size="11" fill="{DIM}">exon skipped</text>')
a(f'<text x="{cx0+610}" y="{sy+7}" font-size="11" fill="{INK}">→ module absent</text>')
a(f'<text x="{cx0}" y="{sy+30}" font-size="10.5" fill="{DIM}">DIGITAL — within an individual: splicing installs or omits the whole module.</text>')
a(f'<text x="{cx0}" y="{sy+46}" font-size="10.5" fill="{DIM}">No alternative 30-nt cassette sequence was detected in any sampled copy. In human the element is a minor isoform (inclusion ratio 0.06–0.08%; detected in at most 2.8% of samples, cerebellar hemisphere).</text>')

# ---------- Panel B ----------
by = ay+290
a(f'<rect x="20" y="{by}" width="{W-40}" height="270" rx="6" fill="{PANEL}" stroke="{LINE}"/>')
a(f'<text x="34" y="{by+24}" font-size="13" font-weight="700" fill="{ACC}">B.  Deployment and loss across evolution</text>')
# polarity arrow: ancestral charged -> placental neutral -> delphinid regain
py = by+70
a(f'<line x1="60" y1="{py}" x2="{W-90}" y2="{py}" stroke="{DIM}" stroke-width="2" marker-end="url(#arr)"/>')
a(f'<defs><marker id="arr" markerWidth="10" markerHeight="10" refX="7" refY="3" orient="auto"><path d="M0,0 L7,3 L0,6 Z" fill="{DIM}"/></marker></defs>')
def node(x,title,charge,ccol,lines):
    a(f'<circle cx="{x}" cy="{py}" r="7" fill="{ccol}" stroke="#ffffff" stroke-width="2"/>')
    a(f'<text x="{x}" y="{py-30}" font-size="11.5" font-weight="700" text-anchor="middle" fill="{INK}">{esc(title)}</text>')
    a(f'<text x="{x}" y="{py-15}" font-size="11" text-anchor="middle" fill="{ccol}">{esc(charge)}</text>')
    for k,ln in enumerate(lines):
        a(f'<text x="{x}" y="{py+26+k*14}" font-size="10" text-anchor="middle" fill="{DIM}">{esc(ln)}</text>')
node(180,"ancestral gnathostome","charged (net +2/+3)",BASIC_COL,["outgroups uniformly","high-charge (Sankoff)"])
node(560,"therian stem","charge removed (net 0)",DIM,["core & splicing kept —","spliced in human cerebellum"])
node(940,"delphinid stem","charge regained (net +1)",BASIC_COL,["one gain, one branch","(Sup. Fig. 2)"])
# two loss routes
ly = by+150
a(f'<text x="60" y="{ly}" font-size="12" font-weight="700" fill="{RED}">Two ways the module has been switched off (independently):</text>')
a(f'<rect x="60" y="{ly+12}" width="500" height="80" rx="5" fill="#ffffff" stroke="{LINE}"/>')
a(f'<text x="74" y="{ly+34}" font-size="11.5" font-weight="700" fill="{INK}">Muroidea ({AGG["n_broken"]} spp.)</text>')
a(f'<text x="74" y="{ly+52}" font-size="10.5" fill="{INK}">splice acceptor <tspan font-family="monospace" fill="{RED}">AG→GG</tspan> — the 30 nt remain</text>')
a(f'<text x="74" y="{ly+68}" font-size="10.5" fill="{DIM}">as a pseudo-exon that cannot be spliced.</text>')
a(f'<text x="74" y="{ly+84}" font-size="10" fill="{DIM}">sequence stays, use is lost.</text>')
a(f'<rect x="600" y="{ly+12}" width="500" height="80" rx="5" fill="#ffffff" stroke="{LINE}"/>')
a(f'<text x="614" y="{ly+34}" font-size="11.5" font-weight="700" fill="{INK}">teleost <tspan font-style="italic">cacna1db</tspan></text>')
a(f'<text x="614" y="{ly+52}" font-size="10.5" fill="{INK}">no qualifying cassette recovered —</text>')
a(f'<text x="614" y="{ly+68}" font-size="10.5" fill="{INK}">exon A adjoins exon C.</text>')
a(f'<text x="614" y="{ly+84}" font-size="10" fill="{DIM}">not recovered; the sister paralog cacna1da keeps it.</text>')

# ---------- Panel C ----------
cy = by+290
a(f'<rect x="20" y="{cy}" width="{W-40}" height="348" rx="6" fill="{HI}" stroke="{LINE}"/>')
a(f'<text x="34" y="{cy+24}" font-size="13" font-weight="700" fill="{ACC}">C.  The same part, two mammalian receptors built from different organs  <tspan fill="{DIM}" font-weight="400">(hypothesis)</tspan></text>')
# two receptor cards
def receptor(x,name,organ,detail,net):
    a(f'<rect x="{x}" y="{cy+44}" width="480" height="120" rx="6" fill="#ffffff" stroke="{LINE}"/>')
    a(f'<text x="{x+16}" y="{cy+68}" font-size="12.5" font-weight="700" font-style="italic" fill="{INK}">{esc(name)}</text>')
    a(f'<text x="{x+16}" y="{cy+88}" font-size="11" fill="{INK}">{esc(organ)}</text>')
    a(f'<text x="{x+16}" y="{cy+106}" font-size="10.5" fill="{DIM}">{esc(detail)}</text>')
    a(f'<text x="{x+16}" y="{cy+134}" font-size="11" fill="{GREEN}">carries the charged module ({esc(net)})</text>')
receptor(60,"Ornithorhynchus (platypus)","modified mucous-gland electroreceptor","free trigeminal ending; no hair cell interposed","net +1")
receptor(640,"Tursiops / Sotalia (dolphin)","vibrissal crypt (modified hair follicle)","Delphinidae; a single regain of charge","net +1")
# connecting note
a(f'<text x="{W/2}" y="{cy+186}" font-size="11.5" text-anchor="middle" fill="{INK}">Different organs, one conserved part — the module re-used, independently, in two mammalian electroreceptors.</text>')
# necessity + ceiling + test
a(f'<rect x="60" y="{cy+200}" width="{W-120}" height="146" rx="5" fill="#ffffff" stroke="{LINE}"/>')
a(f'<text x="74" y="{cy+222}" font-size="11" fill="{INK}"><tspan font-weight="700">What the data support:</tspan> no taxon with a reported electroreceptive organ lacks the charged setting</text>')
a(f'<text x="74" y="{cy+240}" font-size="11" fill="{INK}">({AGG["present_net_pos"]}/{AGG["present"]}, five independent origins), '
  f'and the cell that would refute this is empty ({AGG["n_le0"]}/{N} taxa sit at net &#8804; 0).</text>')
a(f'<text x="74" y="{cy+266}" font-size="11" fill="{INK}"><tspan font-weight="700">What they cannot:</tspan> whether the charge <tspan font-style="italic">contributes</tspan> to electroreception — the single informative branch</text>')
a(f'<text x="74" y="{cy+284}" font-size="11" fill="{INK}">is Delphinidae, so "tracks electroreception" and "tracks Delphinidae" are one proposition here.</text>')
a(f'<text x="74" y="{cy+308}" font-size="11" fill="{ACC}"><tspan font-weight="700">The test that would settle it (no whale needed):</tspan> the neutral (human-type) and charged (delphinid-type)</text>')
a(f'<text x="74" y="{cy+326}" font-size="11" fill="{ACC}">decapeptide in one CaV1.3 backbone, expressed and patch-clamped.</text>')
a('</svg>')
OUT = sys.argv[1] if len(sys.argv)>1 else os.path.join(REPO, "results", "figures", "Figure3_model.svg")
open(OUT,"w",encoding="utf-8").write("\n".join(o))
import re as _re
_bad=[]
for m in _re.finditer(r'<text x="([0-9.]+)"[^>]*font-size="([0-9.]+)"[^>]*>(.*?)</text>', "\n".join(o), _re.S):
    x=float(m.group(1)); fs=float(m.group(2))
    txt=_re.sub(r'<[^>]+>','',m.group(3))
    if 'text-anchor="middle"' in m.group(0): continue
    if x + len(txt)*fs*0.52 > W-8: _bad.append((round(x), fs, txt[:48]))
if _bad:
    print("%d text line(s) may overflow the canvas:"%len(_bad))
    for b in _bad: print("   x=%s size=%s %s…"%b)
    print("GUARD_SUMMARY stage=fig3_overflow total=%d fail=%d"%(len(o),len(_bad))); sys.exit(1)
print("wrote %s (overflow 0 / canvas %dx%d / ledger %d rows"
      " / core %d,%d,%d / net %+d..%+d / present %d / net<=0 %d)"
      % (OUT, W, H, N, AGG["pos3_V"], AGG["pos6_basic"], AGG["pos8_basic"],
         AGG["net_min"], AGG["net_max"], AGG["present"], AGG["n_le0"]))
