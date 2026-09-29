#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Decide whether the 30-nt cassette is used as a real exon, from Snaptron junction counts.

Principle: if the cassette is included, a PAIR of junctions appears inside the annotated
intron whose inner distance is exactly 30 nt. 3'-end snRNA-seq counts cannot see internal
exons, but junction counts also report unannotated junctions.
Calibration: the same detector must first recover annotated short cassette exons of CACNA1D;
if it recovers none the detector is blind and absence is not reported.
The decision criteria below were fixed before the results were seen.

Used for human (GTEx v2 + SRAv3h, hg38 chr3) and, with the same defaults, for mouse
(SRAv1M, mm39 chr14).

Repo changes versus the original package step (logic unchanged except two verdict branches added on 2026-09-29, below):
  * inputs are given on the command line (--jx files, --chrom slice) instead of globbing a
    work/ directory; the compilation name is still the file name after "jx_";
  * the chromosome is read from a locus slice (jxlib.load_slice) indexed by absolute
    coordinates, instead of the whole chromosome;
  * the output path is given with --out;
  * printed messages and verdict strings translated to English.
"""
import os, sys, gzip, json, re, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jxlib

ap = argparse.ArgumentParser()
ap.add_argument("--jx", nargs="+", required=True, help="junction TSV(.gz) files named jx_<compilation>.tsv[.gz]")
ap.add_argument("--chrom", default="", help="locus slice FASTA (make_slices.py)")
ap.add_argument("--out", required=True)
A = ap.parse_args()
DRY = os.environ.get("DRY", "0") == "1"
os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)

# Species-independent. Read from the environment (defaults = human).
CASSETTE_LEN = int(os.environ.get("TGT_CASSETTE_LEN", "30"))
CONS_AA = os.environ.get("TGT_CONSENSUS", "IFVDQKERTL")
# -- pre-registered decision criteria (fixed before the results were seen) --
MIN_SAMPLES = 2       # independent samples required for "used"
MIN_COVSUM = 5        # summed reads required for "used"
CTRL_MIN_SAMPLES = 100  # samples an adjacent annotated junction needs for the locus to count as "measured"
# ---------------------------------------------------------------------------

def parse(path):
    """Read a Snaptron TSV without relying on column names (column-order assumptions broke before)."""
    rows = []
    if not os.path.exists(path): return rows
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        for ln in fh:
            if not ln.strip(): continue
            f = ln.rstrip("\n").split("\t")
            ci = None
            for i, v in enumerate(f):
                if re.fullmatch(r"chr[0-9XYM]+", v): ci = i; break
            if ci is None or ci + 2 >= len(f): continue
            try: st = int(f[ci + 1]); en = int(f[ci + 2])
            except ValueError: continue
            if en <= st: continue
            samp = ""; nsamp = 0; cov = 0
            for v in f[ci + 3:]:
                if v.startswith(",") and ":" in v: samp = v
            ints = []
            for v in f[ci + 3:]:
                if re.fullmatch(r"\d+", v): ints.append(int(v))
            if samp:
                nsamp = samp.count(":")
                try: cov = sum(int(x.split(":")[1]) for x in samp.strip(",").split(",") if ":" in x)
                except Exception: cov = 0
            # The annotated column is at chromosome+5 in Snaptron's fixed layout
            # (chrom,start,end,length,strand,annotated). Use it only if the preceding field is
            # the strand (+/-); otherwise ann=None (do not assert "annotated").
            ann = None
            if ci + 5 < len(f) and f[ci + 4] in ("+", "-"):
                v = f[ci + 5]
                if v in ("0", "1"): ann = int(v)
                elif v not in ("", "NA"): ann = 1
            rows.append(dict(chrom=f[ci], start=st, end=en, ann=ann, nsamp=nsamp, cov=cov, samples=samp))
    return rows

def find_short_exons(rows, lo=CASSETTE_LEN, hi=CASSETTE_LEN):
    """Enumerate ALL internal exons of inner length lo..hi nt from junction pairs (do not stop at the first)."""
    # Index by start; a linear scan is O(n^2) and stalls on 14,533 junctions.
    by_end = {}; by_start = {}
    for r in rows:
        by_end.setdefault(r["end"], []).append(r)
        by_start.setdefault(r["start"], []).append(r)
    out = []
    for e, left in by_end.items():
        for L in range(lo, hi + 1):
            s2 = e + L + 1
            right = by_start.get(s2)
            if not right: continue
            for a in left:
                for b in right:
                    out.append(dict(exon_start=e + 1, exon_end=s2 - 1, length=L,
                                    left=a, right=b,
                                    nsamp=min(a["nsamp"], b["nsamp"]),
                                    cov=min(a["cov"], b["cov"]),
                                    novel=(a["ann"] == 0 or b["ann"] == 0),
                                    ann_known=(a["ann"] is not None and b["ann"] is not None)))
    return out

CODON = {}; _b = 'TCAG'; _aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i, c1 in enumerate(_b):
    for j, c2 in enumerate(_b):
        for k, c3 in enumerate(_b): CODON[c1 + c2 + c3] = _aa[i * 16 + j * 4 + k]
COMP = str.maketrans('ACGTN', 'TGCAN')
def tr(s): return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))

summary = dict(compilations={}, calibration={}, hits=[], verdict=None)
total = 0; fail = 0
_paths = {jxlib.comp_name(p): p for p in A.jx}
_comps = sorted(_paths)
if not _comps: print("FAIL: no junction files"); sys.exit(1)
for comp in _comps:
    p = _paths[comp]
    rows = parse(p)
    total += 1
    if not rows:
        print("FAIL %s: 0 junction rows" % comp); fail += 1
        summary["compilations"][comp] = dict(junctions=0); continue
    # -- calibration: can annotated short cassette exons (20-60 nt) be recovered?
    cal = [x for x in find_short_exons(rows, 20, 60) if x["ann_known"] and not x["novel"]]
    summary["calibration"][comp] = dict(annotated_short_exons=len(cal),
        lengths=sorted(set(x["length"] for x in cal))[:20])
    # -- target: exactly 30 nt
    hits = find_short_exons(rows, CASSETTE_LEN, CASSETTE_LEN)
    ann_max = max((r["nsamp"] for r in rows if r["ann"] == 1), default=0)
    summary["compilations"][comp] = dict(junctions=len(rows),
        annotated_max_samples=ann_max, exon30_candidates=len(hits))
    # Secondary scan (pre-registered): lengths 20-60 nt with consensus match >= 8, reported
    # separately (a real exon with shifted boundaries, e.g. the 45-nt Cricetulus case).
    for h in find_short_exons(rows, 20, 60):
        if h["length"] == CASSETTE_LEN: continue
        if h["nsamp"] < MIN_SAMPLES or h["cov"] < MIN_COVSUM: continue   # filter before the costly match
        summary.setdefault("shifted", []).append(dict(compilation=comp, chrom=h["left"]["chrom"],
            exon_start=h["exon_start"], exon_end=h["exon_end"], length=h["length"],
            samples=h["nsamp"], coverage=h["cov"], novel=h["novel"],
            samples_raw=(h["left"]["samples"] or "") + (h["right"]["samples"] or "")))
    for h in hits:
        summary["hits"].append(dict(compilation=comp, chrom=h["left"]["chrom"],
            exon_start=h["exon_start"], exon_end=h["exon_end"],
            samples=h["nsamp"], coverage=h["cov"], novel=h["novel"],
            samples_raw=(h["left"]["samples"] or "") + (h["right"]["samples"] or "")))
    print("%s: %d junctions / max samples of an annotated junction %d / 30-nt candidates %d / calibration (annotated short exons) %d" % (
        comp, len(rows), ann_max, len(hits), len(cal)))

# -- sequence check (the chromosome is the locus slice given with --chrom)
_cn = None; seq = None
if A.chrom and os.path.exists(A.chrom):
    _cn, seq = jxlib.load_slice(A.chrom)
summary["chrom_used"] = _cn
for h in summary["hits"]:
    if seq and h["chrom"] == _cn:
        nt = seq[h["exon_start"] - 1:h["exon_end"]]
        h["nt"] = nt
        aa_f = tr(nt); aa_r = tr(nt.translate(COMP)[::-1])
        h["aa_fwd"] = aa_f; h["aa_rev"] = aa_r
        h["match_consensus"] = max(sum(a == b for a, b in zip(aa_f, CONS_AA)),
                                   sum(a == b for a, b in zip(aa_r, CONS_AA)))
    else:
        h["nt"] = None; h["match_consensus"] = None

for h in summary.get("shifted", []):
    if seq and h["chrom"] == _cn:
        nt = seq[h["exon_start"] - 1:h["exon_end"]]
        h["nt"] = nt; h["aa_fwd"] = tr(nt); h["aa_rev"] = tr(nt.translate(COMP)[::-1])
        h["match_consensus"] = max((max(sum(a == b for a, b in zip(x[i:i + 10], CONS_AA)) for i in range(max(1, len(x) - 9)))
                                    for x in (h["aa_fwd"], h["aa_rev"])), default=0)
    else:
        h["nt"] = None; h["match_consensus"] = None
summary["shifted_strong"] = [h for h in summary.get("shifted", []) if (h.get("match_consensus") or 0) >= 8
                             and h["samples"] >= MIN_SAMPLES and h["coverage"] >= MIN_COVSUM]

# -- decision as pre-registered
# A threshold-passing 30-nt pair is not enough: unless its sequence matches the consensus it is
# an unrelated 30-nt exon (exposed in mouse: 0 matches but "used" was reported).
MATCH_MIN = 8
_thr = [h for h in summary["hits"] if h["samples"] >= MIN_SAMPLES and h["coverage"] >= MIN_COVSUM]
best = [h for h in _thr if (h.get("match_consensus") or 0) >= MATCH_MIN]
seq_checked = any(h.get("nt") for h in summary["hits"]) if summary["hits"] else False
measurable = any(v.get("annotated_max_samples", 0) >= CTRL_MIN_SAMPLES for v in summary["compilations"].values())
calib_ok = any(v.get("annotated_short_exons", 0) > 0 for v in summary["calibration"].values())
# "not found" may be written as "absent" only if (1) calibration passed and (2) the locus is measured.
blockers = []
if not calib_ok: blockers.append("detector recovered no annotated short cassette exon (possibly blind)")
if not measurable: blockers.append("adjacent annotated junctions seen in fewer than %d samples (locus not measured)" % CTRL_MIN_SAMPLES)
# 2026-09-29 (destructive tests D2, D3, D6, D7): this detector did not implement two of the pre-registered
# "undetermined" conditions for the case in which unrelated 30-nt pairs pass the thresholds - a cassette pair
# below threshold, and a failed calibration or unmeasured locus - so all three returned "not used". The two
# branches below were ADDED (they did not exist before; mouse_detect.py already had the blockers). Verdicts on
# the shipped data are unchanged (results/junctions/destructive_tests.json, docs/junctions.md).
_sub = [h for h in summary["hits"] if (h.get("match_consensus") or 0) >= MATCH_MIN and h not in _thr]
if best:
    summary["verdict"] = "used (junction pair of a 30-nt exon with consensus match >= %d/10 detected)" % MATCH_MIN
elif _sub:
    summary["verdict"] = ("undetermined - %d 30-nt pair(s) with consensus match >= %d/10, all below the pre-registered"
                          " thresholds (%d samples, %d reads)" % (len(_sub), MATCH_MIN, MIN_SAMPLES, MIN_COVSUM))
elif _thr and blockers:
    summary["verdict"] = "undetermined - " + " / ".join(blockers)
elif _thr and not seq_checked:
    summary["verdict"] = ("undetermined - %d threshold-passing 30-nt pairs, but their sequence was not checked"
                          " (no chromosome); they may be unrelated 30-nt exons" % len(_thr))
elif _thr:
    summary["verdict"] = ("not used (%d threshold-passing 30-nt pairs, but 0 with consensus match >= %d/10;"
                          " all are unrelated 30-nt exons)" % (len(_thr), MATCH_MIN))
elif summary["hits"]:
    summary["verdict"] = ("undetermined - %d 30-nt junction pairs, all below the pre-registered thresholds"
                          " (%d samples, %d reads)" % (len(summary["hits"]), MIN_SAMPLES, MIN_COVSUM))
elif blockers:
    summary["verdict"] = "undetermined - " + " / ".join(blockers)
else:
    summary["verdict"] = "not used (locus measured, 0 pairs)"
summary["blockers"] = blockers
summary["criteria"] = dict(min_samples=MIN_SAMPLES, min_coverage=MIN_COVSUM, match_min=MATCH_MIN,
                           control_min_samples=CTRL_MIN_SAMPLES, cassette_len=CASSETTE_LEN,
                           note="these criteria were fixed before the results were seen")
json.dump(summary, open(A.out, "w"), ensure_ascii=False, indent=1)
print()
print("threshold-passing 30-nt pairs %d / with consensus match >= %d: %d" % (len(_thr), MATCH_MIN, len(best)))
print("verdict: %s" % summary["verdict"])
print("secondary scan (20-60 nt, match >= 8, threshold-passing): %d" % len(summary.get("shifted_strong", [])))
print("GUARD_SUMMARY step=50_detect total=%d hits=%d fail=%d" % (total, len(summary["hits"]), fail))
sys.exit(1 if fail >= total else 0)
