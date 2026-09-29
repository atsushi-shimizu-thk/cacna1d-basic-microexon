#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""PSI (inclusion ratio) of the human cassette from junction counts.

Detection rate = fraction of samples with >= 1 read (Table 2). PSI = inclusion reads /
(inclusion + skipping). Both are reported, as separate quantities.
Inclusion junctions = the two junctions joining the cassette to its neighbours;
skipping junction = upstream exon joined directly to the downstream exon.

Repo changes versus the original package step (logic unchanged): junction files are given
on the command line instead of globbing work/jx_*.tsv (gzip accepted), the output path is
--out, settings come from environment variables with the original config values as
defaults, and messages are in English.
"""
import os, sys, gzip, json, re, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from jxlib import Guard, cfg, comp_name
ap = argparse.ArgumentParser()
ap.add_argument("--jx", nargs="+", required=True); ap.add_argument("--out", required=True)
A = ap.parse_args()
g = Guard("62_psi")
CHR = cfg("HUMAN_CASSETTE_CHR", "chr3")
CS = int(cfg("HUMAN_CASSETTE_START", "53754915")); CE = int(cfg("HUMAN_CASSETTE_END", "53754944"))
os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)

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
            nsamp = samp.count(":") if samp else 0
            cov = 0
            if samp:
                try: cov = sum(int(x.split(":")[1]) for x in samp.strip(",").split(",") if ":" in x)
                except Exception: cov = 0
            rows.append(dict(chrom=f[ci], start=st, end=en, nsamp=nsamp, cov=cov))
    return rows

paths = {comp_name(p): p for p in A.jx}
comps = sorted(paths)
if not comps:
    print("no junction files")
    print("GUARD_SUMMARY stage=62_psi run=0 skip=0 fail=0 na=1 total=1"); sys.exit(1)

out = {"cassette": f"{CHR}:{CS}-{CE}", "compilations": {}}
total = 0; fail = 0
for comp in comps:
    total += 1
    rows = parse(paths[comp])
    rows = [r for r in rows if r["chrom"] == CHR]
    if not rows:
        print("  %s: 0 junctions on the target chromosome" % comp); fail += 1; out["compilations"][comp] = dict(junctions=0); continue
    # inclusion 1 = intron ending just before the cassette (end == CS-1); inclusion 2 = starting just after it (start == CE+1)
    incl1 = [r for r in rows if r["end"] == CS - 1]
    incl2 = [r for r in rows if r["start"] == CE + 1]
    # skipping = joins the upstream and downstream exons directly (start matches an incl1 start, end matches an incl2 end)
    i1_starts = set(r["start"] for r in incl1); i2_ends = set(r["end"] for r in incl2)
    skip = [r for r in rows if r["start"] in i1_starts and r["end"] in i2_ends and not (r["end"] == CS - 1 or r["start"] == CE + 1)]
    incl1_cov = sum(r["cov"] for r in incl1); incl2_cov = sum(r["cov"] for r in incl2)
    incl1_ns = sum(r["nsamp"] for r in incl1); incl2_ns = sum(r["nsamp"] for r in incl2)
    skip_cov = sum(r["cov"] for r in skip); skip_ns = sum(r["nsamp"] for r in skip)
    incl_reads = (incl1_cov + incl2_cov) / 2.0
    psi = incl_reads / (incl_reads + skip_cov) if (incl_reads + skip_cov) > 0 else None
    rec = dict(junctions=len(rows),
               incl1_junctions=len(incl1), incl1_reads=incl1_cov, incl1_samples=incl1_ns,
               incl2_junctions=len(incl2), incl2_reads=incl2_cov, incl2_samples=incl2_ns,
               skip_junctions=len(skip), skip_reads=skip_cov, skip_samples=skip_ns,
               psi=(round(psi, 5) if psi is not None else None),
               skip_observed=(len(skip) > 0))
    out["compilations"][comp] = rec
    print("  %-8s inclusion j=%d (reads %d) / skipping j=%d (reads %d) -> PSI=%s" % (
        comp, len(incl1) + len(incl2), incl1_cov + incl2_cov, len(skip), skip_cov,
        ("%.4f" % psi) if psi is not None else "NA (no skipping junction)"))
    if incl1 or incl2 or skip: g.run += 1
    else: g.na += 1
out["note"] = ("PSI = inclusion reads / (inclusion + skipping). The detection rate (Table 2) is a different "
               "quantity with a different numerator and is reported separately.")
json.dump(out, open(A.out, "w"), ensure_ascii=False, indent=1)
print("written:", os.path.basename(A.out))
print("GUARD_SUMMARY stage=62_psi run=%d skip=0 fail=%d na=%d total=%d" % (g.run, fail, g.na, total))
sys.exit(1 if (fail >= total or g.run == 0) else 0)
