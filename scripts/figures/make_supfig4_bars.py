#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Supplementary Figure 4: detection rate of the cassette junctions in 13 human (GTEx) tissues
(horizontal bars).

Input : results/junctions/tissue_table.json (env TISSUE_JSON), written by the junctions area
        (schema of t6_tissue_table.py: rows[] with tissue / positive / total / rate_pct).
Output: results/figures/SupFigure4_human_tissue_rates.svg (or argv[1])

The original generator parsed the manuscript table (section 2.5). Here the numbers come from the
tissue table itself:
  * rate printed = round(100 * positive / total, 1), the one-decimal value used in the manuscript
    table (recomputed from the counts, not from rate_pct, so it does not depend on how rate_pct
    was rounded upstream);
  * tissue labels: the GTEx tissue names are mapped to the manuscript's display labels by LABEL
    below (the only typed text that carries data identity; every tissue must be in the map);
  * rows sorted by the printed rate, descending; ties keep the order of the JSON (which is sorted
    by the unrounded rate).
Brain vs non-brain is shown by order and a bracket as well as by colour (survives greyscale).
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
TISSUE_JSON = os.environ.get("TISSUE_JSON", os.path.join(REPO, "results", "junctions", "tissue_table.json"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "figures", "SupFigure4_human_tissue_rates.svg")

# GTEx tissue name -> display label (as in the manuscript table and the delivered figure).
LABEL = {
    "Brain - Cerebellar Hemisphere": "Brain — cerebellar hemisphere",
    "Brain - Hippocampus": "Brain — hippocampus",
    "Brain - Cerebellum": "Brain — cerebellum",
    "Brain - Frontal Cortex (BA9)": "Brain — frontal cortex (BA9)",
    "Small Intestine - Terminal Ileum": "Small intestine — terminal ileum",
    "Brain - Anterior cingulate cortex (BA24)": "Brain — anterior cingulate (BA24)",
    "Brain - Putamen (basal ganglia)": "Brain — putamen",
    "Testis": "Testis",
    "Heart - Atrial Appendage": "Heart — atrial appendage",
    "Breast - Mammary Tissue": "Breast — mammary tissue",
    "Lung": "Lung",
    "Nerve - Tibial": "Nerve — tibial",
    "Muscle - Skeletal": "Muscle — skeletal",
}

if not os.path.exists(TISSUE_JSON):
    sys.exit("tissue table not found: %s (run the junctions area first, or set TISSUE_JSON)" % TISSUE_JSON)
tab = json.load(open(TISSUE_JSON, encoding="utf-8"))
rows = []
for r in tab["rows"]:
    t = r["tissue"]
    if t not in LABEL:
        sys.exit("tissue without a display label: %r" % t)
    pos, tot = int(r["positive"]), int(r["total"])
    rows.append((LABEL[t], pos, tot, round(100.0 * pos / tot, 1)))
if len(rows) != int(tab["n_tissues"]):
    sys.exit("row count %d != n_tissues %s" % (len(rows), tab["n_tissues"]))
if len(rows) != 13:
    sys.exit("expected 13 tissues (manuscript section 2.5), got %d" % len(rows))
rows.sort(key=lambda r: -r[3])

INK, DIM, BRAIN, OTHER = "#1A1A1A", "#8A9099", "#0B3EA8", "#8A9099"
is_brain = lambda t: t.startswith("Brain")
W, LEFT, BARX, BARW = 1400, 100, 470, 600
ROW, TOP = 46, 70
H = TOP + ROW*len(rows) + 90
mx = max(r[3] for r in rows)
a = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
     f'font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="#ffffff"/>']
esc = lambda t: t.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")

# brain bracket (keeps the brain / non-brain split readable in greyscale)
nb = sum(1 for r in rows if is_brain(r[0]))
y0, y1 = TOP-14, TOP + ROW*nb - 30
a.append(f'<path d="M{LEFT-16} {y0} h-10 V{y1} h10" fill="none" stroke="{INK}" stroke-width="2"/>')
a.append(f'<text x="{LEFT-34}" y="{(y0+y1)/2}" font-size="19" fill="{INK}" text-anchor="middle" '
         f'transform="rotate(-90 {LEFT-34} {(y0+y1)/2})">brain</text>')

for i,(t,p,tot,rate) in enumerate(rows):
    y = TOP + i*ROW
    col = BRAIN if is_brain(t) else OTHER
    a.append(f'<text x="{BARX-14}" y="{y+6}" font-size="21" fill="{INK}" text-anchor="end">{esc(t)}</text>')
    w = max(2.0, BARW*rate/mx)
    a.append(f'<rect x="{BARX}" y="{y-13}" width="{w:.1f}" height="20" fill="{col}"/>')
    a.append(f'<text x="{BARX+w+12:.1f}" y="{y+5}" font-size="20" fill="{INK}">{rate}%</text>')
    a.append(f'<text x="{BARX+BARW+150}" y="{y+5}" font-size="19" fill="{DIM}">{p} / {tot}</text>')

ax = TOP + ROW*len(rows) - 20
a.append(f'<line x1="{BARX}" y1="{ax}" x2="{BARX+BARW}" y2="{ax}" stroke="{DIM}" stroke-width="1.5"/>')
for v in (0,1,2,3):
    x = BARX + BARW*v/mx
    a.append(f'<line x1="{x:.1f}" y1="{ax}" x2="{x:.1f}" y2="{ax+8}" stroke="{DIM}" stroke-width="1.5"/>')
    a.append(f'<text x="{x:.1f}" y="{ax+30}" font-size="19" fill="{DIM}" text-anchor="middle">{v}%</text>')
a.append(f'<text x="{BARX}" y="{ax+62}" font-size="19" fill="{DIM}">detection rate</text>')
a.append(f'<text x="{BARX+BARW+150}" y="{ax+30}" font-size="19" fill="{DIM}">positive / total</text>')
a.append("</svg>")
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
open(OUT,"w",encoding="utf-8").write("\n".join(a))

print(f"rows read from {os.path.relpath(TISSUE_JSON, REPO) if TISSUE_JSON.startswith(REPO) else TISSUE_JSON}: {len(rows)} (brain {nb})")
print(f"max: {rows[0][0]} {rows[0][3]}%  /  min: {rows[-1][0]} {rows[-1][3]}%")
print(f"positive samples summed over tissues: {sum(r[1] for r in rows)} (json samples_distinct={tab.get('samples_distinct')})")
print("wrote", OUT, "canvas %dx%d" % (W, H))
