#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""SVG -> PDF for the submission figure files (vector stays vector).

Same call as the submission build: cairosvg.svg2pdf(url=svg, write_to=pdf).
Requires the third-party package cairosvg (pip install cairosvg) and the Cairo library.

Usage: svg_to_pdf.py [SVG_DIR] [PDF_DIR]
  defaults: results/figures -> results/figures/pdf
Submission file names: Fig1.pdf, Fig3.pdf, SupFig1.pdf ... SupFig4.pdf
(Fig 2 is a PyMOL raster image and is not produced by this repository.)
PDF files embed a creation date, so they are not byte-reproducible; compare them by
rendering or by pdftotext, not by md5.
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SVG_DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "figures")
PDF_DIR = sys.argv[2] if len(sys.argv) > 2 else os.path.join(REPO, "results", "figures", "pdf")
FIGS = [("Figure1_microexon_alignment", "Fig1"), ("Figure3_model", "Fig3"),
        ("SupFigure1_dna_alignment", "SupFig1"), ("SupFigure2_cetartiodactyl_tree", "SupFig2"),
        ("SupFigure3_teleost_paralogy", "SupFig3"), ("SupFigure4_human_tissue_rates", "SupFig4")]
try:
    import cairosvg
except ImportError:
    print("cairosvg is not installed; PDFs not generated (pip install cairosvg)")
    print("GUARD_SUMMARY stage=figures_pdf run=0 fail=1 total=%d" % len(FIGS))
    sys.exit(1)
os.makedirs(PDF_DIR, exist_ok=True)
ok = fail = 0
for stem, short in FIGS:
    svg = os.path.join(SVG_DIR, stem + ".svg"); dst = os.path.join(PDF_DIR, short + ".pdf")
    if not os.path.exists(svg):
        print("missing SVG: %s" % svg); fail += 1; continue
    cairosvg.svg2pdf(url=svg, write_to=dst)
    if os.path.getsize(dst) == 0:
        print("empty PDF: %s" % dst); fail += 1; continue
    print("wrote %s" % dst); ok += 1
print("GUARD_SUMMARY stage=figures_pdf run=%d fail=%d total=%d" % (ok, fail, len(FIGS)))
sys.exit(1 if (fail or ok == 0) else 0)
