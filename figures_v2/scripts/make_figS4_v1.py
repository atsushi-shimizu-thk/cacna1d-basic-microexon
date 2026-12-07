#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Fig. S4 (v1 2026-12-03; was Supplementary Figure 2 of 11-03): the 15 cetartiodactyls, cut from the same dated 52-taxon tree as Fig. 1.
#   Inputs : data/ledger/ledger52.tsv, in/tree52_timetree.nwk
#   Output : argv[1] (SVG)
#   v1: no title, caption or interpretation inside the image; the position-5 change is marked on the delphinid stem with the
#       same symbol as Fig. 1; the white-beaked dolphin branch is dashed with the support given for its placement (Vilstrup et al. 2011,
#       as in the 11-03 figure).
import csv, os, sys, html
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from fig_common import COL
from names_v1 import COMMON, parse
LED = os.environ.get("LEDGER52", os.path.join(ROOT, "data", "ledger", "ledger52.tsv"))
TRE = os.environ.get("TREE52", os.path.join(ROOT, "in", "tree52_timetree.nwk"))
OUT = sys.argv[1]
rows = {r["species"]: r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")}
tree = parse(open(TRE, encoding="utf-8").read())
def find(n, name):
    if n["name"] == name: return n
    for k in n["kids"]:
        f = find(k, name)
        if f: return f
sub = find(tree, "Cetartiodactyla"); assert sub
tips = []
def collect(n):
    if not n["kids"]: tips.append(n["name"].replace("_", " "))
    for k in n["kids"]: collect(k)
collect(sub); assert len(tips) == 15, len(tips)
def net(p): return sum(c in "KR" for c in p) - sum(c in "DE" for c in p)
RH = 34.0; TOP = 40.0; FS = 12.5
def rank(n):
    n["rank"] = 0 if not n["kids"] else 1 + max(rank(k) for k in n["kids"]); return n["rank"]
R = rank(sub); DX = 34; X0 = 20; XT = X0 + R * DX
yi = {sp: TOP + i * RH for i, sp in enumerate(tips)}
def place(n, parent=None):
    n["parent"] = parent; n["x"] = XT - n["rank"] * DX
    if not n["kids"]: n["y"] = yi[n["name"].replace("_", " ")]
    else:
        for k in n["kids"]: place(k, n)
        n["y"] = (n["kids"][0]["y"] + n["kids"][-1]["y"]) / 2
place(sub)
X_SP = XT + 14; X_AA = X_SP + 290; CW = 18; X_NET = X_AA + 10 * CW + 20; X_ER = X_NET + 46; X_EV = X_ER + 12
W = X_EV + 80; H = TOP + 15 * RH + 70
ERC = "#0072B2"; UNT = "#E69F00"; ABS = "#7f7f7f"; GAIN = "#009E73"; BEIGE = "#fbf3dc"
o = []; A = o.append; esc = lambda s: html.escape(s, quote=True)
A('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Arial, Helvetica, sans-serif">' % (W, H, W, H))
A('<rect width="100%" height="100%" fill="#ffffff"/>')
for sp in tips:
    if rows[sp]["er"].startswith("present"):
        A('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"/>' % (X_SP - 4, yi[sp] - RH / 2 + 2, W - X_SP, RH - 4, BEIGE))
for k in range(10):
    A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#666" text-anchor="middle">%d</text>' % (X_AA + k * CW, TOP - 20, k + 1))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444" text-anchor="middle">net</text>' % (X_NET, TOP - 20))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#444">electroreception</text>' % (X_ER - 6, TOP - 20))
LAG = "Lagenorhynchus_albirostris"
def draw(n):
    for k in n["kids"]:
        dash = ' stroke-dasharray="4,3"' if k["name"] == LAG else ""
        A('<path d="M %.1f %.1f V %.1f" fill="none" stroke="#333" stroke-width="1.2"/>' % (n["x"], n["y"], k["y"]))
        A('<path d="M %.1f %.1f H %.1f" fill="none" stroke="#333" stroke-width="1.2"%s/>' % (n["x"], k["y"], k["x"], dash))
        draw(k)
draw(sub)
def allnodes(n):
    yield n
    for k in n["kids"]: yield from allnodes(k)
LABELS = {"Cetartiodactyla", "Cetacea", "Mysticeti", "Odontoceti", "Delphinidae"}
for n in allnodes(sub):
    if n["name"] in LABELS:
        A('<rect x="%.1f" y="%.1f" width="%.1f" height="12" fill="#ffffff"/>' % (n["x"] + 2, n["y"] - 6, 5.6 * len(n["name"]) + 4))
        A('<text x="%.1f" y="%.1f" font-size="10" fill="#555" text-anchor="start">%s</text>' % (n["x"] + 4, n["y"] + 4, n["name"]))
d = find(sub, "Delphinidae"); p = d["parent"]; x = (p["x"] + d["x"]) / 2; y = d["y"]
A('<path d="M %.1f %.1f L %.1f %.1f L %.1f %.1f Z" fill="%s" stroke="#fff" stroke-width="0.8"/>' % (x - 6, y + 5, x + 6, y + 5, x, y - 6, GAIN))
for sp in tips:
    r = rows[sp]; y = yi[sp] + FS * 0.36
    A('<text x="%.1f" y="%.1f" font-size="%.1f" font-style="italic" fill="#111">%s</text>' % (X_SP, y - 5, FS, esc(sp)))
    cn = COMMON[sp] + ("  (placement 88.3% / 0.993)" if sp.replace(" ", "_") == LAG else "")
    A('<text x="%.1f" y="%.1f" font-size="9.8" fill="#555">%s</text>' % (X_SP, y + 9, esc(cn)))
    aa = r["insert"]; assert net(aa) == int(r["net"])
    for k, c in enumerate(aa):
        A('<text x="%.1f" y="%.1f" font-size="%.1f" font-family="Courier New, Courier, monospace" text-anchor="middle" fill="%s"%s>%s</text>' % (
            X_AA + k * CW, y, FS + 0.5, COL.get(c, "#222"), ' font-weight="bold"' if c in COL else "", c))
    v = int(r["net"]); s = ("+%d" % v) if v > 0 else ("−%d" % -v if v < 0 else "0")
    A('<text x="%d" y="%.1f" font-size="%.1f" text-anchor="middle"%s>%s</text>' % (X_NET, y, FS, ' font-weight="bold"' if v > 0 else "", s))
    cx, cy = X_ER, yi[sp]
    if r["er"].startswith("present"):
        A('<circle cx="%.1f" cy="%.1f" r="4.8" fill="%s"/>' % (cx, cy, ERC))
        A('<text x="%.1f" y="%.1f" font-size="9.8" fill="#555">%s</text>' % (X_EV, y, {"threshold": "threshold", "physiology": "recording", "organ": "anatomy"}[r["er_evidence"]]))
    elif r["er"] == "untested":
        A('<circle cx="%.1f" cy="%.1f" r="4.8" fill="#fff" stroke="%s" stroke-width="1.4"/><path d="M %.1f %.1f A 4.8 4.8 0 0 0 %.1f %.1f Z" fill="%s"/>' % (cx, cy, UNT, cx, cy - 4.8, cx, cy + 4.8, UNT))
    else:
        A('<circle cx="%.1f" cy="%.1f" r="4.8" fill="#fff" stroke="%s" stroke-width="1.4"/>' % (cx, cy, ABS))
ky = TOP + 15 * RH + 12
A('<path d="M %d %.1f L %d %.1f L %d %.1f Z" fill="%s"/>' % (X0, ky + 1, X0 + 10, ky + 1, X0 + 5, ky - 9, GAIN))
A('<text x="%d" y="%.1f" font-size="10.5" fill="#333">position 5, Q → K (delphinid stem)</text>' % (X0 + 16, ky))
A('<circle cx="%d" cy="%.1f" r="4.8" fill="%s"/><text x="%d" y="%.1f" font-size="10.5" fill="#333">reported</text>' % (X0 + 266, ky - 4, ERC, X0 + 276, ky))
A('<circle cx="%d" cy="%.1f" r="4.8" fill="#fff" stroke="%s" stroke-width="1.4"/><path d="M %d %.1f A 4.8 4.8 0 0 0 %d %.1f Z" fill="%s"/><text x="%d" y="%.1f" font-size="10.5" fill="#333">untested</text>' % (
    X0 + 356, ky - 4, UNT, X0 + 356, ky - 8.8, X0 + 356, ky + 0.8, UNT, X0 + 366, ky))
A('<circle cx="%d" cy="%.1f" r="4.8" fill="#fff" stroke="%s" stroke-width="1.4"/><text x="%d" y="%.1f" font-size="10.5" fill="#333">absent (clade-level inference)</text>' % (
    X0 + 446, ky - 4, ABS, X0 + 456, ky))
A('</svg>')
open(OUT, "w", encoding="utf-8").write("\n".join(o))
print("wrote %s canvas %dx%d tips=%d reported=%d" % (OUT, W, H, len(tips), sum(rows[s]["er"].startswith("present") for s in tips)))
print("GUARD_SUMMARY stage=figS4_v1 processed=15 fail=0")
