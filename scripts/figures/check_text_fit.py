#!/usr/bin/env python3
# @kind: hook
"""Every <text> in the scripted SVG figures must end inside the canvas (x + measured width <= width).
Widths from fig_metrics (Helvetica/Arial advance widths). Only start-anchored text is measured;
middle/end-anchored text is checked on the corresponding half-width. Non-zero exit on any overflow."""
import re, sys, os, html, glob
sys.path.insert(0, os.path.dirname(__file__))
from fig_common import twidth
fail = n = 0
for svg in sys.argv[1:] or sorted(glob.glob("results/figures/*.svg")):
    s = open(svg, encoding="utf-8").read()
    W = float(re.search(r'<svg[^>]*\bwidth="([\d.]+)"', s).group(1))
    for m in re.finditer(r'<text([^>]*)>(.*?)</text>', s, re.S):
        attrs, body = m.group(1), m.group(2)
        if "transform=" in attrs: continue
        x = re.search(r'\bx="([\d.\-]+)"', attrs); fs = re.search(r'font-size="([\d.]+)"', attrs)
        if not x or not fs: continue
        txt = html.unescape(re.sub(r"<[^>]+>", "", body))
        mono = "monospace" in attrs or "Mono" in attrs; bold = 'font-weight="700"' in attrs or "bold" in attrs
        w = twidth(txt, float(fs.group(1)), mono=mono, bold=bold); x0 = float(x.group(1))
        anc = re.search(r'text-anchor="(\w+)"', attrs); anc = anc.group(1) if anc else "start"
        right = x0 + (w if anc == "start" else w / 2 if anc == "middle" else 0)
        n += 1
        if right > W + 0.5:
            fail += 1; print(f"OVERFLOW {os.path.basename(svg)}: right edge {right:.0f} > {W:.0f}: {txt[:70]}...")
print(f"GUARD_SUMMARY stage=figures_text_fit texts={n} fail={fail}")
sys.exit(1 if fail or not n else 0)
