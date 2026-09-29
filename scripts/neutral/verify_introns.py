#!/usr/bin/env python3
# @kind: hook
"""Offline provenance check of data/neutral/introns.json against the shipped genome slices of the anchors
area (data/anchors/slices/<Taxon>.fa.gz, cut directly from the same assemblies; see docs/anchors.md).

For every taxon: the slice record on the recorded seqid must cover intron_start..intron_end, and the
slice sequence there (reverse-complemented for strand '-') must equal the stored intron; the cassette
coordinates must point at intron[i:i+30]. The assembly accession of the slice file must equal the
recorded one. Exit status is non-zero on any mismatch or if nothing was checked.
"""
import gzip, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
INTRONS = os.environ.get("NEUTRAL_INTRONS", os.path.join(ROOT, "data", "neutral", "introns.json"))
SLICES = os.environ.get("ANCHORS_SLICES_DIR", os.path.join(ROOT, "data", "anchors", "slices"))
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan'); rc = lambda s: s.translate(COMP)[::-1]

def records(p):
    recs = []; h = None; buf = []
    for line in gzip.open(p, "rt"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if h: recs.append((h, "".join(buf)))
            h = line[1:]; buf = []
        else: buf.append(line)
    if h: recs.append((h, "".join(buf)))
    return recs

D = json.load(open(INTRONS)); n = fail = 0
for key, e in D.items():
    n += 1; seqid = e["seqid"].split()[0]; p = os.path.join(SLICES, key + ".fa.gz")
    if not os.path.exists(p): print("FAIL %-24s no slice file %s" % (key, os.path.basename(p))); fail += 1; continue
    hit = None
    for h, s in records(p):
        f = dict(x.split("=", 1) for x in h.split()[1:] if "=" in x)
        if h.split()[0] == seqid and int(f["start"]) <= e["intron_start"] and e["intron_end"] <= int(f["end"]):
            hit = (f, s.upper())
    if hit is None: print("FAIL %-24s no slice on %s covers %d-%d" % (key, seqid, e["intron_start"], e["intron_end"])); fail += 1; continue
    f, s = hit; o = int(f["start"])
    seg = s[e["intron_start"] - o:e["intron_end"] - o + 1]; cas = s[e["cassette_start"] - o:e["cassette_end"] - o + 1]
    if e["strand"] == "-": seg, cas = rc(seg), rc(cas)
    ok = [f.get("accession") == e["assembly"], seg == e["intron"], cas == e["intron"][e["i"]:e["i"] + 30]]
    if all(ok):
        print("ok   %-24s %s %s:%d-%d(%s) intron identical to the shipped slice; cassette %s" % (key, e["assembly"], seqid, e["intron_start"], e["intron_end"], e["strand"], cas))
    else:
        print("FAIL %-24s accession/intron/cassette match = %s" % (key, ok)); fail += 1
print("GUARD_SUMMARY stage=verify_introns taxa=%d fail=%d" % (n, fail))
sys.exit(1 if (fail or not n) else 0)
