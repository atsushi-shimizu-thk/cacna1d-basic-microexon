#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Fig. 1 (J Mol Evol new submission, v1 2026-12-03): 52-taxon cladogram + decapeptide + net charge + electroreception.
#   Inputs : data/ledger/ledger52.tsv (env LEDGER52), in/tree52_timetree.nwk (env TREE52; the dated tree of the R3/R7 runs),
#            in/decision_table.tsv (env DECISION; marginal P of K at Mammalia, models ER and ARD)
#   Output : argv[1] (SVG)
#   Rules  : no title or caption inside the image (legend is in the text); common names = those of the manuscript v0i;
#            row order = tip order of the tree; every number drawn is computed here from the inputs.
import csv, os, re, sys, html
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from fig_common import COL

LED = os.environ.get("LEDGER52", os.path.join(ROOT, "data", "ledger", "ledger52.tsv"))
TRE = os.environ.get("TREE52", os.path.join(ROOT, "in", "tree52_timetree.nwk"))
DEC = os.environ.get("DECISION", os.path.join(ROOT, "in", "decision_table.tsv"))
OUT = sys.argv[1]

from names_v1 import COMMON, parse, show

# ---------- inputs ----------
rows = {r["species"]: r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")}
assert len(rows) == 52, "ledger rows = %d" % len(rows)
assert set(rows) == set(COMMON), "names differ: %s" % (set(rows) ^ set(COMMON))

tree = parse(open(TRE, encoding="utf-8").read())
tips = []
def collect(n):
    if not n["kids"]: tips.append(n["name"].replace("_", " "))
    for k in n["kids"]: collect(k)
collect(tree)
assert len(tips) == 52 and set(tips) == set(rows), "tree tips do not match the ledger"

pk = {}
for r in csv.DictReader(open(DEC, encoding="utf-8"), delimiter="\t"):
    if r.get("node") == "Mammalia" and r.get("coding", "").startswith("A"):
        pk["ER"] = float(r["P (time tree)"])
        m = re.search(r"ARD: K P=([0-9.]+)", r.get("other model (coding A)", ""))
        pk["ARD"] = float(m.group(1)) if m else None
assert "ER" in pk and pk.get("ARD") is not None, "Mammalia row not found in decision table"

def net(s): return sum(c in "KR" for c in s) - sum(c in "DE" for c in s)
for sp, r in rows.items():
    assert len(r["insert"]) == 10 and net(r["insert"]) == int(r["net"]), sp

# ---------- layout ----------
RH = 19.0; TOP = 40.0; FS = 11.5
def rank(n):
    n["rank"] = 0 if not n["kids"] else 1 + max(rank(k) for k in n["kids"])
    return n["rank"]
R = rank(tree)
DX = 10.5; X0 = 14.0; XT = X0 + R * DX
yi = {sp: TOP + i * RH for i, sp in enumerate(tips)}
def place(n):
    n["x"] = XT - n["rank"] * DX
    if not n["kids"]:
        n["y"] = yi[n["name"].replace("_", " ")]
    else:
        for k in n["kids"]: place(k)
        n["y"] = (n["kids"][0]["y"] + n["kids"][-1]["y"]) / 2
place(tree)
nodes = {}
def index(n, parent=None):
    n["parent"] = parent
    if n["name"]: nodes[n["name"]] = n
    for k in n["kids"]: index(k, n)
index(tree)

X_SP = XT + 12; X_CN = X_SP + 190; X_AA = X_CN + 190; CW = 17.0; X_NET = X_AA + 10 * CW + 22; X_ER = X_NET + 44; X_EV = X_ER + 12
W = X_EV + 70; H = TOP + 52 * RH + 120

LOSS = "#D55E00"; GAIN = "#009E73"; ERC = "#0072B2"; UNT = "#E69F00"; ABS = "#7f7f7f"
BEIGE = "#fbf3dc"; GREY = "#e4e4e4"; CORE = "#eef2f8"
out = []
A = out.append
A('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" font-family="Arial, Helvetica, sans-serif">' % (W, H, W, H))
A('<rect width="100%" height="100%" fill="#ffffff"/>')
# row shading
for sp in tips:
    r = rows[sp]; y = yi[sp]
    if r["splice"] == "broken":
        A('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"/>' % (X_SP - 4, y - RH / 2, W - X_SP, RH, GREY))
    elif r["er"].startswith("present"):
        A('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s"/>' % (X_SP - 4, y - RH / 2, W - X_SP, RH, BEIGE))
# conserved core columns 3, 6, 8
for p in (3, 6, 8):
    x = X_AA + (p - 1) * CW
    A('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" opacity="0.8"/>' % (x - CW / 2 + 1, TOP - RH, CW - 2, 52 * RH + RH / 2, CORE))
# headers
A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#444">species</text>' % (X_SP, TOP - 14))
A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#444">common name</text>' % (X_CN, TOP - 14))
for p in range(1, 11):
    A('<text x="%.1f" y="%.1f" font-size="10.5" fill="%s" text-anchor="middle"%s>%d</text>' % (
        X_AA + (p - 1) * CW, TOP - 14, "#222" if p in (3, 6, 8) else "#666", ' font-weight="bold"' if p in (3, 6, 8) else "", p))
A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#444" text-anchor="middle">net</text>' % (X_NET, TOP - 14))
A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#444" text-anchor="start">electroreception</text>' % (X_ER - 6, TOP - 14))
# tree
def draw(n):
    for k in n["kids"]:
        A('<path d="M %.1f %.1f V %.1f H %.1f" fill="none" stroke="#333" stroke-width="1"/>' % (n["x"], n["y"], k["y"], k["x"]))
        draw(k)
draw(tree)
for sp in tips:
    A('<path d="M %.1f %.1f H %.1f" stroke="#bbb" stroke-width="0.6" stroke-dasharray="1.5,2"/>' % (XT, yi[sp], X_SP - 5))
def stem_mark(name, color, up):
    n = nodes[name]; p = n["parent"]; x = (p["x"] + n["x"]) / 2; y = n["y"]
    if up: d = "M %.1f %.1f L %.1f %.1f L %.1f %.1f Z" % (x - 5, y + 4, x + 5, y + 4, x, y - 5)
    else:  d = "M %.1f %.1f L %.1f %.1f L %.1f %.1f Z" % (x - 5, y - 4, x + 5, y - 4, x, y + 5)
    A('<path d="%s" fill="%s" stroke="#ffffff" stroke-width="0.8"/>' % (d, color))
    return x, y
stem_mark("Theria", LOSS, False)
stem_mark("Delphinidae", GAIN, True)
m = nodes["Mammalia"]
A('<circle cx="%.1f" cy="%.1f" r="3.2" fill="#ffffff" stroke="#333" stroke-width="1.2"/>' % (m["x"], m["y"]))
lab = 'K %.2f / %.2f' % (pk['ER'], pk['ARD'])
A('<rect x="%.1f" y="%.1f" width="62" height="12" fill="#ffffff"/>' % (m['x'] - 67, m['y'] - 15))
A('<text x="%.1f" y="%.1f" font-size="9.5" fill="#333" text-anchor="end">%s</text>' % (m['x'] - 6, m['y'] - 6, lab))
# rows
def esc(s): return html.escape(s, quote=True)
for sp in tips:
    r = rows[sp]; y = yi[sp] + FS * 0.36
    A('<text x="%.1f" y="%.1f" font-size="%.1f" font-style="italic" fill="#111">%s</text>' % (X_SP, y, FS, esc(show(sp))))
    A('<text x="%.1f" y="%.1f" font-size="%.1f" fill="#444">%s</text>' % (X_CN, y, FS - 0.5, esc(COMMON[sp])))
    for i, c in enumerate(r["insert"]):
        col = COL.get(c, "#222"); bold = ' font-weight="bold"' if c in COL else ""
        A('<text x="%.1f" y="%.1f" font-size="%.1f" font-family="Courier New, Courier, monospace" text-anchor="middle" fill="%s"%s>%s</text>' % (
            X_AA + i * CW, y, FS + 0.5, col, bold, c))
    v = int(r["net"]); s = ("+%d" % v) if v > 0 else ("−%d" % -v if v < 0 else "0")
    A('<text x="%.1f" y="%.1f" font-size="%.1f" text-anchor="middle" fill="#111"%s>%s</text>' % (
        X_NET, y, FS, ' font-weight="bold"' if v > 0 else "", s))
    cx, cy = X_ER, yi[sp]
    if r["er"].startswith("present"):
        A('<circle cx="%.1f" cy="%.1f" r="4.6" fill="%s"/>' % (cx, cy, ERC))
        ev = {'threshold': 'threshold', 'physiology': 'recording', 'organ': 'anatomy'}[r['er_evidence']]
        A('<text x="%.1f" y="%.1f" font-size="9.5" fill="#555">%s</text>' % (X_EV, y, ev))
    elif r["er"] == "untested":
        A('<circle cx="%.1f" cy="%.1f" r="4.6" fill="#ffffff" stroke="%s" stroke-width="1.4"/><path d="M %.1f %.1f A 4.6 4.6 0 0 0 %.1f %.1f Z" fill="%s"/>' % (
            cx, cy, UNT, cx, cy - 4.6, cx, cy + 4.6, UNT))
    else:
        A('<circle cx="%.1f" cy="%.1f" r="4.6" fill="#ffffff" stroke="%s" stroke-width="1.4"/>' % (cx, cy, ABS))
# key (symbols only; the legend is in the text)
ky = TOP + 52 * RH + 22
def key_text(x, y, s): A('<text x="%.1f" y="%.1f" font-size="10.5" fill="#333">%s</text>' % (x, y, esc(s)))
x = X0
for c, lab in (("R", "Arg"), ("K", "Lys"), ("D", "Asp"), ("E", "Glu")):
    A('<text x="%.1f" y="%.1f" font-size="12" font-weight="bold" font-family="Courier New, Courier, monospace" fill="%s">%s</text>' % (x, ky, COL[c], c))
    key_text(x + 12, ky, lab); x += 58
key_text(x + 6, ky, "net = (K + R) − (D + E);  shaded columns = positions 3, 6, and 8")
ky2 = ky + 20
A('<rect x="%.1f" y="%.1f" width="14" height="11" fill="%s"/>' % (X0, ky2 - 9, BEIGE)); key_text(X0 + 20, ky2, "electroreceptive organ reported")
A('<rect x="%.1f" y="%.1f" width="14" height="11" fill="%s"/>' % (X0 + 230, ky2 - 9, GREY)); key_text(X0 + 250, ky2, "splice acceptor disrupted (AG → GG)")
ky3 = ky2 + 20
A('<circle cx="%.1f" cy="%.1f" r="4.6" fill="%s"/>' % (X0 + 6, ky3 - 4, ERC)); key_text(X0 + 16, ky3, "reported (evidence: threshold, recording, anatomy)")
A('<circle cx="%.1f" cy="%.1f" r="4.6" fill="#ffffff" stroke="%s" stroke-width="1.4"/><path d="M %.1f %.1f A 4.6 4.6 0 0 0 %.1f %.1f Z" fill="%s"/>' % (
    X0 + 316, ky3 - 4, UNT, X0 + 316, ky3 - 8.6, X0 + 316, ky3 + 0.6, UNT)); key_text(X0 + 326, ky3, "untested")
A('<circle cx="%.1f" cy="%.1f" r="4.6" fill="#ffffff" stroke="%s" stroke-width="1.4"/>' % (X0 + 406, ky3 - 4, ABS)); key_text(X0 + 416, ky3, "absent (clade-level inference)")
ky4 = ky3 + 20
xk = X0 + 6
A('<path d="M %.1f %.1f L %.1f %.1f L %.1f %.1f Z" fill="%s"/>' % (xk - 5, ky4 - 8, xk + 5, ky4 - 8, xk, ky4 + 1, LOSS))
key_text(xk + 10, ky4, "position 5, K → Q (therian stem)")
xk = X0 + 236
A('<path d="M %.1f %.1f L %.1f %.1f L %.1f %.1f Z" fill="%s"/>' % (xk - 5, ky4 + 1, xk + 5, ky4 + 1, xk, ky4 - 8, GAIN))
key_text(xk + 10, ky4, "position 5, Q → K (delphinid stem)")
xk = X0 + 476
A('<circle cx="%.1f" cy="%.1f" r="3.2" fill="#ffffff" stroke="#333" stroke-width="1.2"/>' % (xk, ky4 - 4))
key_text(xk + 9, ky4, "Mammalia: probability of K at position 5 (equal-rates / two-rate Mk model)")
A('</svg>')
open(OUT, "w", encoding="utf-8").write("\n".join(out))
nrep = sum(rows[s]["er"].startswith("present") for s in tips); nbr = sum(rows[s]["splice"] == "broken" for s in tips)
print("wrote %s  canvas %dx%d  tips=%d  reported=%d  acceptor_disrupted=%d  Mammalia P(K) ER=%.3f ARD=%.3f  tree_ranks=%d" % (
    OUT, W, H, len(tips), nrep, nbr, pk["ER"], pk["ARD"], R))
print("GUARD_SUMMARY stage=fig1_v1 processed=%d fail=0" % len(tips))
