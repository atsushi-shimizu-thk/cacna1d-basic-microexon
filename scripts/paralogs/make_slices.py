#!/usr/bin/env python3
# @kind: tool
"""Build or verify the genome slices (and the RefSeq gene-line subsets) that let the paralogs area run
offline. NOT run by run.sh: it needs the five whole-genome FASTA files (and two RefSeq GFF3 files),
which are not shipped.

What is sliced (1-based, inclusive coordinates):
  Electrophorus electricus, Ictalurus punctatus : the cacna1da and cacna1db gene intervals, exactly as
      given by the first 'gene' line with gene=<symbol> in the RefSeq GFF3 (what paralog_cassette.py reads).
  Danio rerio, Oryzias latipes, Oncorhynchus mykiss : every miniprot placement that brackets the insertion
      point (as ranked by resolve_db_from_gff.py), inter-anchor interval +/- FLANK bp, clipped to the contig.

  build  : make_slices.py build  --genomes DIR     writes data/paralogs/slices/*.fa.gz, slices/SLICES.tsv,
                                                    data/paralogs/refseq_gene_lines/*.gene_lines.gff
  verify : make_slices.py verify --genomes DIR     re-reads the genomes; every slice must equal the genome
                                                    substring and match the md5 in SLICES.tsv
  check  : make_slices.py check                    offline: md5 of every shipped slice equals SLICES.tsv (run.sh)
  regions: make_slices.py regions --genomes DIR    compares each NCBI Gene region record (ncbi_gene_regions/)
                                                    with the assembly used here (same accession, or the same
                                                    chromosome when the accession differs, e.g. RefSeq NC_ vs
                                                    GenBank CM_ for GRCz13ab)
"""
import argparse, gzip, hashlib, io, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, GFF_DIR, ANNOT_DIR, SLICE_DIR, REGION_DIR, readfa, read_headers
import resolve_db_from_gff as R
from seqtools import rc

FLANK = 1000
ANNOTATED = [  # (species, genome FASTA, RefSeq GFF3, assembly accession)
    ("Electrophorus_electricus", "GCF_041902795.1_ASM4190279v1_genomic.fna.gz",
     "GCF_041902795.1_ASM4190279v1_genomic.gff.gz", "GCF_041902795.1"),
    ("Ictalurus_punctatus", "GCF_001660625.3_Coco_2.0_genomic.fna.gz",
     "GCF_001660625.3_Coco_2.0_genomic.gff.gz", "GCF_001660625.3"),
]
PLACED = [  # (species, genome FASTA, assembly accession)
    ("Danio_rerio", "GCA_052040795.2_GRCz13ab_genomic.fna.gz", "GCA_052040795.2"),
    ("Oncorhynchus_mykiss", "GCF_013265735.2_USDA_OmykA_1.1_genomic.fna.gz", "GCF_013265735.2"),
    ("Oryzias_latipes", "GCF_053564925.1_Olatipes_Hd-rR_3.1_genomic.fna.gz", "GCF_053564925.1"),
]
SYMBOLS = ("cacna1da", "cacna1db")

def md5s(s): return hashlib.md5(s.encode()).hexdigest()
def md5f(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""): h.update(b)
    return h.hexdigest()

def load_contigs(fa, names):
    """{contig: (sequence as in file, chromosome)} for the requested contigs (streams the whole file)."""
    out = {}; name = None; buf = []; chrom = ""
    with gzip.open(fa, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name in names: out[name] = ("".join(buf), chrom)
                name = ln[1:].split()[0]; buf = []
                m = re.search(r"chromosome (\w+)", ln); chrom = m.group(1) if m else ""
            elif name in names:
                buf.append(ln.strip())
        if name in names: out[name] = ("".join(buf), chrom)
    return out

def gene_lines(gff):
    rows = []
    with gzip.open(gff, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"): continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene": continue
            m = re.search(r"gene=([^;]+)", f[8])
            if m and m.group(1) in SYMBOLS: rows.append(ln.rstrip("\n"))
    return rows

def plan(genomes):
    """[(species, genome file, assembly, contig, start, end, purpose)]"""
    jobs = []
    for sp, fa, gff, acc in ANNOTATED:
        first = {}
        for ln in gene_lines(os.path.join(genomes, gff)):
            f = ln.split("\t"); g = re.search(r"gene=([^;]+)", f[8]).group(1)
            if g not in first: first[g] = (f[0], int(f[3]), int(f[4]))
        for g in SYMBOLS:
            c, st, en = first[g]
            jobs.append((sp, fa, acc, c, st, en, "%s gene interval (RefSeq GFF3)" % g))
    for sp, fa, acc in PLACED:
        loci, ranked = R.bracket_loci(R.parse(os.path.join(GFF_DIR, sp + ".gff")))
        for rank, rid, score, (c, strand, lo, hi, q) in ranked:
            jobs.append((sp, fa, acc, c, lo - FLANK, hi + FLANK, "locus%d %s inter-anchor %d-%d +/- %d" % (rank, rid, lo, hi, FLANK)))
    return jobs

def write_fa_gz(path, recs):
    raw = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fh:
        for head, s in recs:
            fh.write((">" + head + "\n").encode())
            for i in range(0, len(s), 60): fh.write((s[i:i + 60] + "\n").encode())
    open(path, "wb").write(raw.getvalue())

def build(genomes):
    os.makedirs(SLICE_DIR, exist_ok=True); os.makedirs(ANNOT_DIR, exist_ok=True)
    for sp, fa, gff, acc in ANNOTATED:
        with open(os.path.join(ANNOT_DIR, gff.replace("_genomic.gff.gz", ".gene_lines.gff")), "w") as w:
            w.write("##gff-version 3\n# gene lines with gene=cacna1da or gene=cacna1db from %s (file order kept)\n" % gff)
            for ln in gene_lines(os.path.join(genomes, gff)): w.write(ln + "\n")
    jobs = plan(genomes); man = []; n = 0
    for sp in sorted(set(j[0] for j in jobs), key=[j[0] for j in jobs].index):
        js = [j for j in jobs if j[0] == sp]; fa = js[0][1]
        seqs = load_contigs(os.path.join(genomes, fa), set(j[3] for j in js))
        recs = []; fmd5 = md5f(os.path.join(genomes, fa))
        for _, _, acc, c, st, en, why in js:
            full, chrom = seqs[c]; st = max(1, st); en = min(len(full), en)
            s = full[st - 1:en]
            head = "%s offset=%d start=%d end=%d length=%d assembly=%s chromosome=%s" % (c, st - 1, st, en, len(s), acc, chrom)
            recs.append((head, s)); n += 1
            man.append((sp, acc, fa, fmd5, c, chrom, st - 1, st, en, len(s), md5s(s), why))
        write_fa_gz(os.path.join(SLICE_DIR, sp + ".fa.gz"), recs)
        print("%-26s %d slices, %d bp" % (sp, len(recs), sum(len(r[1]) for r in recs)))
    with open(os.path.join(SLICE_DIR, "SLICES.tsv"), "w") as w:
        w.write("species\tassembly\tgenome_file\tgenome_file_md5\tcontig\tchromosome\toffset0\tstart\tend\tlength\tmd5_slice_seq\tpurpose\n")
        for r in man: w.write("\t".join(map(str, r)) + "\n")
    print("GUARD_SUMMARY stage=make_slices run=%d fail=0" % n)

def verify(genomes):
    man = [l.rstrip("\n").split("\t") for l in open(os.path.join(SLICE_DIR, "SLICES.tsv"))][1:]
    fail = 0; n = 0
    for sp in sorted(set(r[0] for r in man)):
        rows = [r for r in man if r[0] == sp]
        seqs = load_contigs(os.path.join(genomes, rows[0][2]), set(r[4] for r in rows))
        shipped = {}
        for h, (name, s) in zip(read_headers(os.path.join(SLICE_DIR, sp + ".fa.gz")), readfa(os.path.join(SLICE_DIR, sp + ".fa.gz"))):
            shipped[(name, int(re.search(r"start=(\d+)", h).group(1)))] = s
        for r in rows:
            n += 1; c, st, en = r[4], int(r[7]), int(r[8])
            s = shipped[(c, st)]; ok = (s == seqs[c][0][st - 1:en]) and md5s(s) == r[10]
            if not ok: fail += 1
            print("%-26s %-12s %10d-%-10d %7d bp md5=%s identical_to_genome=%s" % (sp, c, st, en, len(s), md5s(s), ok))
    print("GUARD_SUMMARY stage=verify_slices run=%d fail=%d" % (n, fail))
    return fail

def check():
    man = [l.rstrip("\n").split("\t") for l in open(os.path.join(SLICE_DIR, "SLICES.tsv"))][1:]
    got = {}
    for sp in sorted(set(r[0] for r in man)):
        p = os.path.join(SLICE_DIR, sp + ".fa.gz")
        for h, (name, s) in zip(read_headers(p), readfa(p)):
            got[(sp, name, int(re.search(r"start=(\d+)", h).group(1)))] = s
    fail = 0
    for r in man:
        s = got.get((r[0], r[4], int(r[7])))
        ok = s is not None and len(s) == int(r[9]) and md5s(s) == r[10]
        fail += 0 if ok else 1
    print("slices listed=%d shipped=%d md5_mismatch=%d" % (len(man), len(got), fail))
    print("GUARD_SUMMARY stage=check_slices run=%d fail=%d" % (len(man), fail + (len(got) != len(man))))
    return fail + (len(got) != len(man))

def regions(genomes):
    """NCBI Gene region records vs the assembly used for placement (full-record comparison)."""
    fail = 0; n = 0
    genome_of = dict((sp, fa) for sp, fa, acc in PLACED)
    for f in sorted(os.listdir(REGION_DIR)):
        if not f.endswith(".fna.gz"): continue
        sp = f.split("__")[0]; p = os.path.join(REGION_DIR, f)
        heads = read_headers(p); recs = list(readfa(p))
        # contigs of this assembly by accession and by chromosome
        chrom_map = {}; names = set()
        with gzip.open(os.path.join(genomes, genome_of[sp]), "rt") as fh:
            for ln in fh:
                if ln.startswith(">"):
                    m = re.search(r"chromosome (\w+)", ln); nm = ln[1:].split()[0]
                    if m: chrom_map[m.group(1)] = nm
                    names.add(nm)
        want = {}
        for h, (name, s) in zip(heads, recs):
            m = re.match(r"(\S+?):(c?)(\d+)-(\d+)", h); acc = m.group(1)
            ch = re.search(r"\[chromosome=(\w+)\]", h)
            tgt = acc if acc in names else (chrom_map.get(ch.group(1)) if ch else None)
            want[h] = (tgt, m.group(2) == "c", int(m.group(3)), int(m.group(4)), s)
        seqs = load_contigs(os.path.join(genomes, genome_of[sp]), set(v[0] for v in want.values() if v[0]))
        for h, (tgt, comp, a, b, s) in want.items():
            n += 1
            if tgt is None: print("%s -> no contig in this assembly" % h.split()[0]); continue
            lo, hi = min(a, b), max(a, b); g = seqs[tgt][0][lo - 1:hi].upper()
            same = (rc(g) if comp else g) == s.upper()
            print("%-40s -> %-12s %d-%d identical=%s" % (h.split()[0], tgt, lo, hi, same))
    print("GUARD_SUMMARY stage=check_regions run=%d fail=%d" % (n, fail))
    return fail

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["build", "verify", "regions", "check"])
    ap.add_argument("--genomes", help="directory holding the whole-genome files (build, verify, regions)")
    a = ap.parse_args()
    if a.mode == "check": sys.exit(1 if check() else 0)
    if not a.genomes: ap.error("--genomes is required for " + a.mode)
    if a.mode == "build": build(a.genomes)
    elif a.mode == "verify": sys.exit(1 if verify(a.genomes) else 0)
    else: sys.exit(1 if regions(a.genomes) else 0)
