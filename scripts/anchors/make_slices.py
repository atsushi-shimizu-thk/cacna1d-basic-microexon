#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Build the per-taxon genome slices shipped in data/anchors/slices/ (NOT run by run.sh).

Whole assemblies (0.2-3.6 GB each) cannot be shipped. Every sequence read made by the
section 5.5 scripts lies inside an anchored locus, so for each taxon and each bracket
locus (same rule as the analysis: miniprot CDS pair ending at query residue 1262 and
starting at 1263) we keep contig[start..end] with
    start = min(interval start, exon A start, exon C start, first 24 nt of exon C)
    end   = max(interval end,   exon A end,   exon C end,   first 24 nt of exon C)
i.e. the anchored interval plus both flanking anchor exons. Overlapping regions on the
same contig are merged.

Each slice is extracted twice in one pass over the assembly and must agree:
  (1) by streaming line offsets, (2) by slicing the whole contig string built the way
the original read_contigs() builds it. The md5 of the slice (sequence as stored in the
assembly, case preserved) goes to data/anchors/slices.tsv.

Usage:
  python3 scripts/anchors/make_slices.py [--genome-root DIR] [--only A,B] [--force] [--seconds N]
  GENOME_ROOT defaults to ~/genomes; genome files are data/anchors/genomes.tsv:genome_file
  relative to it (if absent there, the basename directly under GENOME_ROOT is tried).
  Resumable: labels whose slice already exists are skipped unless --force.
  --verify re-reads the assembly and checks existing slices without writing.
  --genome-file PATH --only LABEL uses an explicit assembly file (e.g. a re-downloaded,
  uncompressed .fna); a size different from genomes.tsv:genome_bytes is reported.
"""
import argparse, glob, gzip, hashlib, io, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import (DATA, GFF_DIR, SLICE_DIR, genome_table, parse_gff, loci_of,
                       read_contigs_genome, slice_path)

ap = argparse.ArgumentParser()
ap.add_argument("--genome-root", default=os.environ.get("GENOME_ROOT", os.path.expanduser("~/genomes")))
ap.add_argument("--only", default="")
ap.add_argument("--force", action="store_true")
ap.add_argument("--verify", action="store_true")
ap.add_argument("--seconds", type=int, default=0, help="stop starting new taxa after N s (0 = no limit)")
ap.add_argument("--genome-file", default="", help="explicit assembly path (use with --only LABEL for one taxon)")
A = ap.parse_args()


def regions_for(loci):
    reg = {}
    for x in loci:
        c = x["cstart"]
        r24 = (c, c + 23) if x["strand"] == "+" else (c - 23, c)
        s = min(x["lo"], x["exonA"][0], x["exonC"][0], r24[0])
        e = max(x["hi"], x["exonA"][1], x["exonC"][1], r24[1])
        reg.setdefault(x["contig"], []).append([max(1, s), e])
    for c in reg:
        rs = sorted(reg[c]); m = [rs[0]]
        for s, e in rs[1:]:
            if s <= m[-1][1] + 1: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        reg[c] = m
    return reg


def stream_extract(path, reg):
    """Method (1): one streaming pass with line offsets. Also returns contig lengths.
    Method (2) needs whole contigs; they are collected in the same pass."""
    op = gzip.open if path.endswith(".gz") else open
    parts = {(c, s, e): [] for c in reg for s, e in reg[c]}
    lens = {}; whole = {}
    name = None; keep = False; pos = 0; buf = []
    def close():
        if keep:
            lens[name] = pos; whole[name] = "".join(buf)
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                close()
                if len(lens) == len(reg): keep = False; break
                name = line[1:].split()[0]; keep = name in reg; pos = 0; buf = []
                continue
            if not keep: continue
            s = line.strip(); n = len(s)
            buf.append(s)
            for rs, re_ in reg[name]:
                a = max(rs - 1, pos); b = min(re_, pos + n)
                if a < b: parts[(name, rs, re_)].append(s[a - pos:b - pos])
            pos += n
        else:
            close()
    return parts, lens, whole


def write_slice(label, acc, gfile, rows):
    os.makedirs(SLICE_DIR, exist_ok=True)
    raw = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
        for r in rows:
            gz.write((">%s start=%d end=%d contig_length=%d label=%s accession=%s\n"
                      % (r["contig"], r["start"], r["end"], r["contig_length"], label, acc)).encode())
            s = r["seq"]
            for i in range(0, len(s), 80): gz.write((s[i:i + 80] + "\n").encode())
    open(slice_path(label), "wb").write(raw.getvalue())
    with open(os.path.join(SLICE_DIR, label + ".tsv"), "w") as fh:
        for r in rows:
            fh.write("\t".join(str(x) for x in (label, acc, gfile, r["contig"], r["contig_length"],
                     r["start"], r["end"], r["end"] - r["start"] + 1, r["md5"])) + "\n")


def main():
    gt = genome_table()
    labels = sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(GFF_DIR, "*.gff")))
    if A.only: labels = [l for l in labels if l in A.only.split(",")]
    t0 = time.time(); done = fail = skip = nob = miss = 0
    for lab in labels:
        if A.seconds and time.time() - t0 > A.seconds:
            print("  time limit reached; run again to continue"); break
        g = gt[lab]
        loci = loci_of(parse_gff(os.path.join(GFF_DIR, lab + ".gff")))
        if not loci:
            print("  %-28s no bracket locus (no slice needed)" % lab); nob += 1; continue
        if os.path.exists(slice_path(lab)) and not (A.force or A.verify):
            skip += 1; continue
        path = A.genome_file or os.path.join(A.genome_root, g["genome_file"])
        if not os.path.exists(path):
            alt = os.path.join(A.genome_root, os.path.basename(g["genome_file"]))
            path = alt if os.path.exists(alt) else None
        if path is None:
            print("  %-28s MISSING assembly %s under GENOME_ROOT" % (lab, g["genome_file"])); miss += 1; continue
        if g["genome_bytes"] and str(os.path.getsize(path)) != g["genome_bytes"]:
            print("  %-28s WARNING size %d != recorded %s" % (lab, os.path.getsize(path), g["genome_bytes"]))
        reg = regions_for(loci)
        parts, lens, whole = stream_extract(path, reg)
        rows = []; ok = True
        for c in sorted(reg):
            if c not in lens: print("  %-28s contig %s not found" % (lab, c)); ok = False; continue
            for s, e in reg[c]:
                e2 = min(e, lens[c])
                seq1 = "".join(parts[(c, s, e)])
                seq2 = whole[c][s - 1:e2]
                if seq1 != seq2 or len(seq1) != e2 - s + 1:
                    print("  %-28s MISMATCH %s:%d-%d" % (lab, c, s, e2)); ok = False
                rows.append(dict(contig=c, start=s, end=e2, contig_length=lens[c], seq=seq1,
                                 md5=hashlib.md5(seq1.encode()).hexdigest()))
        del whole
        if not ok: fail += 1; continue
        if A.verify:
            from anchorlib import read_contigs
            have = read_contigs(lab, set(reg))
            bad = 0
            for r in rows:
                if have[r["contig"]][r["start"] - 1:r["end"]] != r["seq"].upper(): bad += 1
            print("  %-28s verify %s (%d regions)" % (lab, "OK" if not bad else "FAIL", len(rows)))
            if bad: fail += 1
            else: done += 1
            continue
        write_slice(lab, g["accession"], g["genome_file"], rows)
        done += 1
        print("  %-28s %d region(s), %s bp, %.0f s" % (lab, len(rows), format(sum(len(r["seq"]) for r in rows), ","), time.time() - t0))
    # manifest
    rows = []
    for p in sorted(glob.glob(os.path.join(SLICE_DIR, "*.tsv"))):
        rows += [l for l in open(p).read().splitlines() if l]
    with open(os.path.join(DATA, "slices.tsv"), "w") as fh:
        fh.write("label\taccession\tgenome_file\tcontig\tcontig_length\tstart\tend\tlength\tmd5\n")
        for l in rows: fh.write(l + "\n")
    print("GUARD_SUMMARY stage=make_slices done=%d skipped=%d no_bracket=%d missing_assembly=%d fail=%d"
          % (done, skip, nob, miss, fail))
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
