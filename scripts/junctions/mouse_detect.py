#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Rescan the mouse Cacna1d junctions at 29/30/31 nt and check each candidate against the
cassette BY SEQUENCE.

Review point: the 30-nt-only scan would miss a 31-nt element (the Mus cassette carries a
one-nucleotide insertion). For lengths 29/30/31, junction pairs with that inner distance are
counted, the chromosome sequence is translated, and only candidates matching a consensus at
>= 8/10 positions count as the cassette. (An earlier version counted pairs without sequence
matching; its "30 nt: 10" were a different exon near chr14:30,084,604, matching 0-1/10.)

Repo changes versus the original package step (logic unchanged): junction files are given
on the command line (--jx, files named jx_<compilation>.tsv[.gz]) instead of globbing
work/mjx_*.tsv; the chromosome is the locus slice (--chrom) indexed by absolute coordinates;
the output path is --out; messages and verdict strings are in English.
The repo runs this on SRAv1M only (see docs/junctions.md).
"""
import os, sys, gzip, re, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from jxlib import tr, rc, load_slice, comp_name
ap = argparse.ArgumentParser()
ap.add_argument("--jx", nargs="+", required=True); ap.add_argument("--chrom", default="")
ap.add_argument("--out", required=True)
A = ap.parse_args()
os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)
MIN_SAMPLES = 2; MIN_COV = 5         # same pre-registered thresholds as the human assay
MATCH_MIN = 8                        # consensus match (/10) required for "the cassette"
CTRL_MIN_SAMPLES = 100               # samples of an adjacent annotated junction for "measured"
LENGTHS = [29, 30, 31]
# Mus placental type (ledger, pos5 = R) / human type / general consensus; the maximum match is used.
CONS_LIST = ["IFVDRKERTF", "IFVDQKERTF", "IFVDQKERTL"]

def parse(path):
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
            samp = ""
            for v in f[ci + 3:]:
                if v.startswith(",") and ":" in v: samp = v
            ns = samp.count(":") if samp else 0
            cov = 0
            if samp:
                try: cov = sum(int(x.split(":")[1]) for x in samp.strip(",").split(",") if ":" in x)
                except Exception: cov = 0
            ann = None
            if ci + 5 < len(f) and f[ci + 4] in ("+", "-"):
                vv = f[ci + 5]
                if vv in ("0", "1"): ann = int(vv)
                elif vv not in ("", "NA"): ann = 1
            rows.append(dict(chrom=f[ci], start=st, end=en, ann=ann, nsamp=ns, cov=cov))
    return rows

def short_exons(rows, L):
    by_end = {}; by_start = {}
    for r in rows:
        by_end.setdefault(r["end"], []).append(r); by_start.setdefault(r["start"], []).append(r)
    out = []
    for e, left in by_end.items():
        s2 = e + L + 1; right = by_start.get(s2)
        if not right: continue
        for a in left:
            for b in right:
                out.append(dict(chrom=a["chrom"], exon_start=e + 1, exon_end=s2 - 1, length=L,
                                nsamp=min(a["nsamp"], b["nsamp"]), cov=min(a["cov"], b["cov"]),
                                novel=(a["ann"] == 0 or b["ann"] == 0),
                                ann_known=(a["ann"] is not None and b["ann"] is not None)))
    return out

def load_chr(name):
    if A.chrom and os.path.exists(A.chrom):
        n, s = load_slice(A.chrom)
        if n == name: return s
    return None

def best_match(aa):
    if not aa: return 0
    best = 0
    for c in CONS_LIST:
        for i in range(max(1, len(aa) - len(c) + 1)):
            best = max(best, sum(x == y for x, y in zip(aa[i:i + len(c)], c)))
    return best

paths = {comp_name(p): p for p in A.jx}
comps = sorted(paths)
if not comps:
    print("FAIL: no mouse junction files")
    print("GUARD_SUMMARY stage=72_mouse_detect run=0 skip=0 fail=0 na=1 total=1"); sys.exit(1)

run = 0; na = 0; fail = 0; allrows = []
for comp in comps:
    r = parse(paths[comp])
    if not r:
        na += 1; continue            # an empty compilation is "not applicable", not a failure
    run += 1; allrows.append((comp, r))
if not allrows:
    print("FAIL: no compilation has junctions")
    print("GUARD_SUMMARY stage=72_mouse_detect run=0 skip=0 fail=0 na=%d total=%d" % (na, na)); sys.exit(1)

# chromosome = the most common chromosome name in the data (the locus is on chr14)
from collections import Counter
chrom_name = Counter(x["chrom"] for _, r in allrows for x in r).most_common(1)[0][0]
seq = load_chr(chrom_name)

# calibration = recover at least one annotated short exon (20-60 nt): the detector is not blind
calib = 0; ann_max = 0
for comp, r in allrows:
    for L in range(20, 61):
        calib += sum(1 for x in short_exons(r, L) if x["ann_known"] and not x["novel"])
    ann_max = max(ann_max, max((x["nsamp"] for x in r if x["ann"] == 1), default=0))

out = {"consensus": CONS_LIST, "chrom_used": chrom_name, "seq_checked": bool(seq),
       "per_length": {}, "compilations": comps, "match_min": MATCH_MIN}
for L in LENGTHS:
    raw = []; matched = []
    for comp, r in allrows:
        for h in short_exons(r, L):
            if h["nsamp"] < MIN_SAMPLES or h["cov"] < MIN_COV: continue
            rec = dict(compilation=comp, **{k: h[k] for k in ("chrom", "exon_start", "exon_end", "length", "nsamp", "cov", "novel")})
            raw.append(rec)
            if seq and h["chrom"] == chrom_name:
                nt = seq[h["exon_start"] - 1:h["exon_end"]]
                m = max(best_match(tr(nt)), best_match(tr(rc(nt))))
                rec["match_consensus"] = m; rec["nt"] = nt
                if m >= MATCH_MIN: matched.append(rec)
    # collapse duplicates (the same exon from several junction rows) by coordinates
    def dedup(xs):
        seen = set(); o = []
        for x in xs:
            k = (x["chrom"], x["exon_start"], x["exon_end"])
            if k in seen: continue
            seen.add(k); o.append(x)
        return o
    raw = dedup(raw); matched = dedup(matched)
    out["per_length"][str(L)] = dict(threshold_passing_raw=len(raw),
                                     sequence_matched=len(matched),
                                     hits=matched[:20], raw_hits=raw[:20])
    print("  length %d nt: threshold-passing pairs %d / sequence match >= %d: %d" % (L, len(raw), MATCH_MIN, len(matched)))
out["calibration_annotated_short_exons"] = calib
out["annotated_max_samples"] = ann_max

any_matched = any(out["per_length"][str(L)]["sequence_matched"] > 0 for L in LENGTHS)
any_raw = any(out["per_length"][str(L)]["threshold_passing_raw"] > 0 for L in LENGTHS)
if not seq:
    verdict = "undetermined - no chromosome sequence, sequence not checked (may be unrelated exons); provide the chr14 slice and rerun"
elif calib == 0:
    verdict = "undetermined - detector recovered no annotated short exon (possibly blind)"
elif ann_max < CTRL_MIN_SAMPLES:
    verdict = "undetermined - adjacent annotated junctions seen in fewer than %d samples (locus not measured)" % CTRL_MIN_SAMPLES
elif any_matched:
    verdict = "used (cassette junction with sequence match >= %d/10 detected at one of 29-31 nt) - needs scrutiny" % MATCH_MIN
elif any_raw:
    verdict = ("not detected (threshold-passing pairs exist, but 0 with sequence match >= %d/10 at 29, 30 and 31 nt;"
               " all are unrelated exons). The 30-nt-only conclusion holds when the length window is widened" % MATCH_MIN)
else:
    verdict = "not detected (locus measured, 0 threshold-passing pairs)"
out["verdict"] = verdict
out["criteria"] = dict(min_samples=MIN_SAMPLES, min_coverage=MIN_COV, match_min=MATCH_MIN,
                       lengths=LENGTHS, control_min_samples=CTRL_MIN_SAMPLES,
                       note="same pre-registered thresholds as the human assay; lengths widened to 29-31 nt and sequence matching required")
json.dump(out, open(A.out, "w"), ensure_ascii=False, indent=1)
print("  calibration (annotated short exons recovered) %d / max samples of an annotated junction %d / chromosome %s (sequence checked: %s)" % (
    calib, ann_max, chrom_name, "yes" if seq else "no"))
print("  verdict:", verdict)
if not seq: na += 1
print("GUARD_SUMMARY stage=72_mouse_detect run=%d skip=0 fail=%d na=%d total=%d" % (run, fail, na, run + fail + na))
sys.exit(1 if (fail > 0 or run == 0 or not seq) else 0)
