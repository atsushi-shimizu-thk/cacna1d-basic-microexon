#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Core-free rescan of the anchored intervals (manuscript section 5.5).

The detector's core condition (position 3 V, positions 6 and 8 basic) is switched off and
every in-frame AG(30 nt)GT window without a stop codon in the A-C interval is listed:
(1) how many windows each interval holds, (2) how many satisfy the core, (3) the 3/6/8
residues of the windows. Also checks the downstream-anchor widening DA -> D[AS]: does the
widened pattern match any exon C that the old one did not?

Port of R2 `steps/50_corefree_rescan.py` (run 2026-09-04). Changes: sequence from
data/anchors/slices/ (a taxon without a slice gives an NA row, exactly as a missing
assembly did in the original); taxon set = GFFs of the R2 package (data/anchors/genomes.tsv
source_package R2_package_20260904; 42 taxa); the JSON "note" strings are in English
(docs/anchors.md gives the mapping). Outputs: results/anchors/50_corefree.tsv, 50_corefree.json.
"""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import GFF_DIR, RESULTS, LEFT, MAXI, Guard, genome_table, parse_gff, read_contigs, slice_path
import scan as _scan

g = Guard("50_corefree_rescan")
OUT = os.path.join(RESULTS, "50_corefree.tsv")
JOUT = os.path.join(RESULTS, "50_corefree.json")
os.makedirs(RESULTS, exist_ok=True)


def has_core(aa):
    """Core condition = pos3 V, pos6 basic (K/R), pos8 basic (K/R)."""
    return len(aa) >= 8 and aa[2] == "V" and aa[5] in "KR" and aa[7] in "KR"

OLD_ANCHOR = re.compile(r'[GH]YF[SGACT]DA[WF]')
NEW_ANCHOR = re.compile(r'[GH]YF[SGACT]D[AS][WF]')

gt = genome_table()
gffs = sorted(x for x in os.listdir(GFF_DIR)
              if x.endswith(".gff") and gt[x[:-4]]["source"] == "R2_package_20260904")

rows = []; jrows = []
anchor_old_hits = 0; anchor_new_hits = 0; anchor_new_only = []
tot_windows = 0; single_window = 0; core_one = 0; core_counts = []
for gf in gffs:
    lab = gf[:-4]; sp = lab.replace("_", " ")
    if not os.path.exists(slice_path(lab)):
        print("  NA %-24s no sequence (slice missing; windows cannot be counted)" % sp); g.na += 1
        rows.append([sp, "NA", "", "", "", ""]); continue
    loci = _scan.bracket_intervals(parse_gff(os.path.join(GFF_DIR, gf)), LEFT)
    if not loci:
        print("  --  %-24s no bracket (no interval)" % sp); g.na += 1
        rows.append([sp, "no-bracket", "", "", "", ""]); continue
    # representative locus = locus of the highest-scoring mRNA (as in step 40)
    L = loci[0]
    seqs = read_contigs(lab, set(x["contig"] for x in loci))
    contig = L["contig"]; strand = L["strand"]; lo = L["lo"]; hi = L["hi"]; ilen = hi - lo + 1
    intron = _scan.get_intron(seqs, contig, strand, lo, hi)
    if intron is None or ilen < 0 or ilen > MAXI:
        print("  NA %-24s interval too long / contig absent" % sp); g.na += 1
        rows.append([sp, "NA", "", "", "", ""]); continue
    wins = _scan.all_windows(intron)   # every in-frame AG(30)GT window, not filtered by the core
    nwin = len(wins)
    core_wins = [w for w in wins if has_core(w[1])]
    tot_windows += nwin
    if nwin <= 1: single_window += 1
    if len(core_wins) == 1: core_one += 1
    core_counts.append(len(core_wins))
    pos368 = [(w[1][2], w[1][5], w[1][7]) for w in wins]
    top = wins[0] if wins else None
    real = top[1] if top else ""
    note = ""
    if nwin == 1: note = "1 window (core condition not needed; invariance is not a product of the core)"
    elif len(core_wins) == 1: note = "%d windows, exactly 1 satisfies the core" % nwin
    else: note = "%d windows, %d satisfy the core" % (nwin, len(core_wins))
    # anchor widening check: translate the start of exon C and compare old/new patterns
    flank = _scan.exonC_flank(seqs, contig, strand, L["exonC_gstart"], naa=8)
    oh = bool(OLD_ANCHOR.match(flank)); nh = bool(NEW_ANCHOR.match(flank))
    if oh: anchor_old_hits += 1
    if nh: anchor_new_hits += 1
    if nh and not oh: anchor_new_only.append((sp, flank))
    print("  %-24s windows %2d (core %2d) / best=%-11s / downstream %-8s old=%s new=%s" % (
        sp, nwin, len(core_wins), real or "-", flank or "?", oh, nh))
    rows.append([sp, nwin, len(core_wins), real, flank, "old=%s new=%s" % (oh, nh)])
    jrows.append(dict(species=sp, n_windows=nwin, n_core_windows=len(core_wins),
                      top_window=real, pos368=pos368[:12], exonC_flank=flank,
                      anchor_old=oh, anchor_new=nh, note=note))
    g.run += 1

with open(OUT, "w") as fh:
    fh.write("species\tn_windows\tn_core_windows\ttop_window\texonC_flank\tanchor_old_new\n")
    for r in rows: fh.write("\t".join(str(x) for x in r) + "\n")
import statistics as _st
med_core = _st.median(core_counts) if core_counts else 0
mean_win = (tot_windows / len(jrows)) if jrows else 0
summary = dict(n_species=len(jrows),
               total_windows=tot_windows, mean_windows_per_species=round(mean_win, 1),
               single_window_species=single_window,
               species_with_exactly_one_core_window=core_one,
               core_window_count_median=med_core,
               anchor_old_hits=anchor_old_hits, anchor_new_hits=anchor_new_hits,
               anchor_new_only=anchor_new_only, rows=jrows)
json.dump(summary, open(JOUT, "w"), ensure_ascii=False, indent=1)
print()
print("taxa scanned %d; mean windows per interval %.1f (all AG(30)GT windows, core not applied)" % (len(jrows), mean_win))
print("taxa with exactly one core-satisfying window: %d / %d (median %g)" % (core_one, len(jrows), med_core))
print("downstream anchor: old pattern hit %d, widened pattern hit %d, widened only %d %s" % (
    anchor_old_hits, anchor_new_hits, len(anchor_new_only),
    ("= " + ", ".join(x for x, _ in anchor_new_only) if anchor_new_only else "")))
print("written:", os.path.relpath(OUT), os.path.relpath(JOUT))
sys.exit(g.summary())
