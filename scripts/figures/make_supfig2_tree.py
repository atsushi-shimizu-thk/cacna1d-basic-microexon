#!/usr/bin/env python3
# @kind: tool
# Supplementary Figure 2: Cetartiodactyla cladogram with the cassette, its net charge and the
# electroreception status mapped on the tips.
#   Topology: fixed in TREE below (McGowen et al. 2020; Vilstrup et al. 2011); the same topology is
#   used by the ancestral-state (Sankoff) analysis. Lagenorhynchus albirostris is placed as sister to
#   the remaining Delphinidae and drawn with a dashed tip (support value printed in the figure).
#   Input : data/ledger/ledger52.tsv (env LEDGER52); net charge recomputed from sequence.
#   Output: results/figures/SupFigure2_cetartiodactyl_tree.svg (or argv[1])
import csv, os, sys, html
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "scripts", "common"))
from fig_common import (COL, BASIC_COL, ACID_COL, marker, chevron, cross,
                        twidth, rich, wrap, er_class, ledger_counts)
LED = os.environ.get("LEDGER52", os.path.join(REPO, "data", "ledger", "ledger52.tsv"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "figures", "SupFigure2_cetartiodactyl_tree.svg")

_all = [r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")]
led = {r["species"]: r for r in _all}
AGG = ledger_counts(_all)
N_LEDGER = AGG["N"]
BASIC, ACID = set("KR"), set("DE")
def charge(s): return sum(1 for c in s if c in BASIC) - sum(1 for c in s if c in ACID)

def L(sp): return (sp, None, [])
TREE = ("Cetartiodactyla", "Cetartiodactyla", [
  L("Sus scrofa"),
  ("Ruminantia_Whippo", None, [
    L("Bos taurus"),
    ("Whippomorpha", "Whippomorpha", [
      L("Hippopotamus amphibius"),
      ("Cetacea", "Cetacea", [
        ("Mysticeti", "Mysticeti", [
          L("Eubalaena glacialis"),
          ("Balaenopteridae", None, [L("Balaenoptera musculus"), L("Balaenoptera ricei")]),
        ]),
        ("Odontoceti", "Odontoceti", [
          ("Physeteroidea", "Physeteroidea", [L("Physeter macrocephalus"), L("Kogia breviceps")]),
          ("Ziphi_Delphinoidea", None, [
            L("Mesoplodon densirostris"),
            ("Delphinoidea", None, [
              L("Phocoena sinus"),
              ("Delphinidae", "Delphinidae", [
                L("Lagenorhynchus albirostris"),
                ("Delphinidae_crown", None, [
                  ("Globicephalinae", None, [L("Peponocephala electra"), L("Pseudorca crassidens")]),
                  ("Delphininae", "Delphininae", [L("Sotalia guianensis"), L("Tursiops truncatus")]),
                ]),
              ]),
            ]),
          ]),
        ]),
      ]),
    ]),
  ]),
])
PROVISIONAL = {"Lagenorhynchus albirostris"}

SUB_BUDGET = 1060
SUB = wrap(f"Topology after McGowen et al. 2020 and Vilstrup et al. 2011; Lagenorhynchus albirostris "
           f"placed as sister to the remaining Delphinidae. Tip data from the {N_LEDGER}-taxon "
           f"ledger; net charge recomputed from sequence.", 12, SUB_BUDGET)
GAINNOTE = wrap("The pos-5 Lys (K) that raises net charge to +1 arose once, on the Delphinidae stem "
                "\u2014 the clade with the only cetaceans in which electroreception has been "
                "measured.", 12, SUB_BUDGET)
y_sub0  = 72
y_note0 = y_sub0 + len(SUB) * 16 + 2
y_leg0  = y_note0 + len(GAINNOTE) * 16 + 14
y_leg1  = y_leg0 + 19

COMMON = {
 "Sus scrofa":"Pig","Bos taurus":"Cattle","Hippopotamus amphibius":"Hippopotamus",
 "Eubalaena glacialis":"N. Atlantic right whale","Balaenoptera musculus":"Blue whale",
 "Balaenoptera ricei":"Rice's whale","Physeter macrocephalus":"Sperm whale",
 "Kogia breviceps":"Pygmy sperm whale","Mesoplodon densirostris":"Blainville's beaked whale",
 "Phocoena sinus":"Vaquita","Peponocephala electra":"Melon-headed whale",
 "Pseudorca crassidens":"False killer whale","Sotalia guianensis":"Guiana dolphin",
 "Tursiops truncatus":"Bottlenose dolphin","Lagenorhynchus albirostris":"White-beaked dolphin",
}
leaves = []
def collect(node):
    if not node[2]: leaves.append(node[0])
    else:
        for c in node[2]: collect(c)
collect(TREE)
NL = len(leaves)
miss = [s for s in leaves if s not in led]
assert not miss, "tree tips missing from the ledger: %s" % miss

rowH = 16 + 30
topY = y_leg1 + 40
depth_step = 22
leafY = {sp: topY + i*rowH for i, sp in enumerate(leaves)}
x_root = 150

def depth(node, d=0, acc=None):
    acc = acc if acc is not None else {}
    acc[id(node)] = d
    for c in node[2]: depth(c, d+1, acc)
    return acc
DEP = depth(TREE)
maxdep = max(DEP.values())
x_tip = x_root + (maxdep+1)*depth_step

def yof(node):
    if not node[2]: return leafY[node[0]]
    ys = [yof(c) for c in node[2]]
    return (min(ys)+max(ys))/2.0
def xof(node):
    if not node[2]: return x_tip
    return x_root + DEP[id(node)]*depth_step

# ---- SVG ----
INK,DIM,LINE,HI,ACC = "#1a1a1a","#8a9099","#cfd3d8","#fff6e0","#b26b00"
GAIN="#c0392b"
cellW = 22
x_cas = x_tip + 232
x_net = x_cas + cellW*10 + 26
x_er  = x_net + 54
W = max(x_er + 160, 1140)
H = None
out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="__H__" viewBox="0 0 {W} __H__" font-family="Helvetica,Arial,sans-serif">']
a=out.append
a(f'<rect width="{W}" height="__H__" fill="#ffffff"/>')
a(f'<text x="28" y="32" font-size="17" font-weight="700" fill="{INK}">Supplementary Figure 2.  The CACNA1D microexon, its charge, and</text>')
a(f'<text x="28" y="53" font-size="17" font-weight="700" fill="{INK}">electroreception across Cetartiodactyla</text>')
for _i,_l in enumerate(SUB):
    a(f'<text x="28" y="{y_sub0+_i*16}" font-size="12" fill="{DIM}">{html.escape(_l)}</text>')
for _i,_l in enumerate(GAINNOTE):
    a(f'<text x="28" y="{y_note0+_i*16}" font-size="12" fill="{DIM}">{html.escape(_l)}</text>')
for _res,_lab,_dx in [("R","Arg",0),("K","Lys",60),("D","Asp",120),("E","Glu",180)]:
    a(f'<text x="{28+_dx}" y="{y_leg0}" font-family="monospace" font-size="14" font-weight="700" fill="{COL[_res]}">{_res}</text>'
      f'<text x="{28+_dx+14}" y="{y_leg0}" font-size="11.5" fill="{DIM}">{_lab}</text>')
for _s in rich(28+250, y_leg0, 11.5, DIM, [
        ("m","full",GAIN), ("t","pos-5 Q\u2192K gain (single event)")])[0]: a(_s)
for _s in rich(28, y_leg1, 11.5, DIM, [
        ("m","full",BASIC_COL), ("t","electroreception reported (threshold, physiology or organ described)"), ("sp",14),
        ("m","half",ACC),       ("t","untested \u2014 not the same as absent"), ("sp",14),
        ("m","open",DIM),       ("t","absent (clade-level inference; see Methods)")])[0]: a(_s)
a(f'<text x="{x_cas}" y="{topY-16}" font-size="11" fill="{DIM}">cassette (10 aa)</text>')
a(f'<text x="{x_net+18}" y="{topY-16}" font-size="11" text-anchor="end" fill="{DIM}">net</text>')
a(f'<text x="{x_er}" y="{topY-16}" font-size="11" fill="{DIM}">electroreception</text>')

def draw_edges(node):
    x0,y0 = xof(node), yof(node)
    for c in node[2]:
        x1,y1 = xof(c), yof(c)
        if not c[2] and c[0] in PROVISIONAL:
            a(f'<path d="M {x0} {y0} V {y1}" fill="none" stroke="{INK}" stroke-width="1.4"/>')
            assert x1 - x0 > 1, "dashed tip has zero length"
            a(f'<line x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}" stroke="{INK}" stroke-width="1.4" stroke-dasharray="5 4"/>')
        else:
            a(f'<path d="M {x0} {y0} V {y1} H {x1}" fill="none" stroke="{INK}" stroke-width="1.4"/>')
        draw_edges(c)
draw_edges(TREE)

def draw_clade_labels(node):
    if node[1] and node[2]:
        x,y = xof(node), yof(node)
        a(f'<text x="{x-3}" y="{y-3}" font-size="9.5" fill="{ACC}" text-anchor="end">{html.escape(node[1])}</text>')
    for c in node[2]: draw_clade_labels(c)
draw_clade_labels(TREE)

def parent_of(name, node=None):
    """Return the parent node of a leaf (the dashed tip is drawn from the parent x to the leaf x)."""
    node = TREE if node is None else node
    for c in node[2]:
        if c[0] == name: return node
        r = parent_of(name, c)
        if r: return r
    return None
def find(node,name):
    if node[0]==name: return node
    for c in node[2]:
        r=find(c,name)
        if r: return r
    return None
delph = find(TREE,"Delphinidae")
if delph:
    a(f'<circle cx="{xof(delph)}" cy="{yof(delph)}" r="5" fill="{GAIN}"/>')
    a(f'<text x="{xof(delph)+8}" y="{yof(delph)-6}" font-size="10" fill="{GAIN}">Q→K</text>')

for sp in leaves:
    y = leafY[sp]; r = led[sp]; ins = r["insert"]; net = charge(ins)
    prov = sp in PROVISIONAL
    style = ' stroke-dasharray="3 2"' if prov else ''
    if prov:
        assert x_tip - xof(parent_of(sp)) > 1, "dashed tip has zero length"
    cn = COMMON[sp]
    a(f'<text x="{x_tip+8}" y="{y+4}" font-size="11.5" font-style="italic" fill="{INK}">{html.escape(sp)}</text>')
    a(f'<text x="{x_tip+8}" y="{y+16}" font-size="9.5" fill="{DIM}">{html.escape(cn)}{"  [88.3% ML / 0.993 PP]" if prov else ""}</text>')
    for i,ch in enumerate(ins):
        cx=x_cas+i*cellW
        col=COL.get(ch,INK)
        fw = "700" if ch in COL else "500"
        a(f'<text x="{cx+cellW/2}" y="{y+4}" font-family="monospace" font-size="13" font-weight="{fw}" text-anchor="middle" fill="{col}">{ch}</text>')
    # net
    a(f'<text x="{x_net+18}" y="{y+4}" font-family="monospace" font-size="12.5" text-anchor="end" font-weight="{700 if net>0 else 400}" fill="{INK}">{net:+d}</text>')
    # ER
    _kind,cc,tx = {"present":("full",BASIC_COL,"reported"),
                   "untested":("half",ACC,"untested"),
                   "absent":("open",DIM,"absent")}[er_class(r["er"])]
    a(marker(_kind, x_er+5, y, cc))
    a(f'<text x="{x_er+15}" y="{y+4}" font-size="10" fill="{DIM}">{tx}</text>')

_fy = topY + NL*rowH - 6
_FB = 1060
def _foot(parts_or_text):
    global _fy
    if isinstance(parts_or_text, str):
        for _l in wrap(parts_or_text, 10.5, _FB):
            a(f'<text x="28" y="{_fy}" font-size="10.5" fill="{DIM}">{html.escape(_l)}</text>'); _fy += 15
    else:
        for _s in rich(28, _fy, 10.5, DIM, parts_or_text)[0]: a(_s)
        _fy += 15
_foot("Thresholds measured only in Sotalia guianensis (4.6 \u00b5V/cm; Czech-Damal 2012) and "
      "Tursiops truncatus (2.4\u20135.5 \u00b5V/cm; H\u00fcttner 2023); all other cetaceans untested.")
_foot([("t","Net charge is a summary statistic, not a functional measurement.  "),
       ("b","untested is not a negative"), ("t",": an untested taxon")])
_foot("cannot occupy the empty cell of the main-text table.")
_foot("Lagenorhynchus albirostris is sister to the remaining Delphinidae (McGowen 2020; Vilstrup 2011, "
      "88.3% ML / 0.993 PP); the dashed tip marks that support, not a provisional guess. The K at "
      "position 5 therefore lies on both sides of the deepest split in the clade, so the Q\u2192K stem "
      "assignment does not depend on which crown subfamilies were sampled.")
_foot(f'Panel-wide, the {AGG["present"]} electroreceptive taxa are annotated by evidence class in the '
      f'ledger: behavioural threshold measured ({AGG["ev_threshold"]}), receptor physiology recorded '
      f'({AGG["ev_physiology"]}), organ described ({AGG["ev_organ"]}). The class is the floor supported '
      f'by our own reading of the primary sources, not a ceiling.')
a('</svg>')
H = int(_fy + 10)
open(OUT,"w",encoding="utf-8").write("\n".join(out).replace("__H__", str(H)))
print(f"wrote {OUT} (Cetartiodactyla {NL} spp. / canvas {W}x{H} / ledger {N_LEDGER} rows). "
      f"Lagenorhynchus at the base of Delphinidae (McGowen 2020; Vilstrup 2011). net recomputed from sequence."
      f" evidence(threshold/physiology/organ)={AGG['ev_threshold']}/{AGG['ev_physiology']}/{AGG['ev_organ']}"
      f" present={AGG['present']}")
