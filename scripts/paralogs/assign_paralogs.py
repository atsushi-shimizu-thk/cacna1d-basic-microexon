#!/usr/bin/env python3
# @kind: tool
"""Assign every cassette call to a cacna1d paralog by COORDINATE (not by alignment score) and derive the
paralog numbers quoted in the manuscript (main 2.7, 4 item 10, 5.6; Supplementary Note 2).

Annotated gene intervals (written to annotated_gene_intervals.tsv):
  Electrophorus, Ictalurus : the RefSeq GFF3 gene lines (data/paralogs/refseq_gene_lines/).
  Danio, Oryzias, Oncorhynchus : the NCBI Gene records downloaded with 'datasets download gene symbol
      cacna1da|cacna1db' (data/paralogs/ncbi_gene_regions/); the interval is the record header
      'ACCESSION:[c]FROM-TO'. The GRCz13ab annotation (GFF3) itself is not on disk; the Danio records are on
      RefSeq NC_141031.1 / NC_141028.1 while the placements are on the GenBank copies CM124817.1 / CM124814.1
      of the same assembly. A record is used for a placement only if (i) it has the same accession, or the
      same chromosome, and (ii) the shipped genome slice of the placement is identical to the record's
      sequence at the same coordinates (checked here, offline, for every placement inside a record).
      Records from another assembly (GRCz12tu NC_133186.1 / NC_133183.1, also returned by NCBI Gene) are
      listed but never match.

Inputs : results/paralogs/paralog_cassette_detail.tsv, results/paralogs/paralog_db_detail_<Species>.tsv,
         data/paralogs/refseq_gene_lines/, data/paralogs/ncbi_gene_regions/, data/paralogs/slices/
Outputs: results/paralogs/annotated_gene_intervals.tsv, paralog_assignment.tsv, numbers.json
"""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import ANNOT_DIR, REGION_DIR, SLICE_DIR, RESULTS, SliceStore, readfa, read_headers
from seqtools import rc

# order of each species as given in Table S1 (clade column); fixed table, cross-checked against
# data/paralogs/paralog_final.tsv by check_values.py
ORDER = {"Electrophorus electricus": "Gymnotiformes", "Ictalurus punctatus": "Siluriformes",
         "Danio rerio": "Cypriniformes", "Oryzias latipes": "Beloniformes", "Oncorhynchus mykiss": "Salmoniformes"}
SPECIES = ["Electrophorus electricus", "Ictalurus punctatus", "Danio rerio", "Oryzias latipes", "Oncorhynchus mykiss"]
PLACED = ["Danio rerio", "Oryzias latipes", "Oncorhynchus mykiss"]

def tsv(path):
    L = [l.rstrip("\n").split("\t") for l in open(path)]
    return [dict(zip(L[0], r)) for r in L[1:]]

def mb(x): return "%.2f" % (x / 1e6)

def intervals():
    out = []
    for f in sorted(os.listdir(ANNOT_DIR)):
        for ln in open(os.path.join(ANNOT_DIR, f)):
            if ln.startswith("#"): continue
            c = ln.rstrip("\n").split("\t")
            sym = re.search(r"gene=([^;]+)", c[8]).group(1); gid = re.search(r"GeneID:(\d+)", c[8]).group(1)
            sp = "Electrophorus electricus" if f.startswith("GCF_041902795") else "Ictalurus punctatus"
            out.append({"species": sp, "query_symbol": sym, "record_symbol": sym, "accession": c[0],
                        "start": int(c[3]), "end": int(c[4]), "strand": c[6], "chromosome": "", "gene_id": gid,
                        "source": "RefSeq GFF3 gene line (%s)" % f, "seq": None})
    for f in sorted(os.listdir(REGION_DIR)):
        if not f.endswith(".fna.gz"): continue
        sp, q = f[:-len(".fna.gz")].split("__"); sp = sp.replace("_", " ")
        p = os.path.join(REGION_DIR, f)
        for h, (name, s) in zip(read_headers(p), readfa(p)):
            m = re.match(r"(\S+?):(c?)(\d+)-(\d+) (\S+)", h)
            a, b = int(m.group(3)), int(m.group(4))
            ch = re.search(r"\[chromosome=(\w+)\]", h); gid = re.search(r"\[GeneID=(\d+)\]", h)
            plus = rc(s.upper()) if m.group(2) == "c" else s.upper()
            out.append({"species": sp, "query_symbol": q, "record_symbol": m.group(5), "accession": m.group(1),
                        "start": min(a, b), "end": max(a, b), "strand": "-" if m.group(2) == "c" else "+",
                        "chromosome": ch.group(1) if ch else "", "gene_id": gid.group(1) if gid else "",
                        "source": "NCBI Gene record (%s)" % f, "seq": plus})
    return out

def main():
    iv = intervals(); rows = []; fail = 0
    # annotated species: paralog fixed by the annotation itself
    for r in tsv(os.path.join(RESULTS, "paralog_cassette_detail.tsv")):
        chrom = SliceStore(os.path.join(SLICE_DIR, r["species"].replace(" ", "_") + ".fa.gz")).chrom.get(r["contig"], "")
        rows.append({"species": r["species"], "locus": r["paralog"], "contig": r["contig"], "chromosome": chrom,
                     "start": int(r["gene_start"]), "end": int(r["gene_end"]), "score": "", "state": r["state"],
                     "cassette_aa": r["cassette_aa"], "net": r["net"], "inter_nt": int(r["inter_anchor_nt"]),
                     "assigned": r["paralog"], "interval": "%s:%d-%d" % (r["contig"], int(r["gene_start"]), int(r["gene_end"])),
                     "interval_Mb": "%s-%s" % (mb(int(r["gene_start"])), mb(int(r["gene_end"]))),
                     "seq_check": "n/a (same annotation)", "basis": "RefSeq GFF3 gene interval"})
    # placed species: intersect each placement's inter-anchor interval with the annotated intervals
    for sp in PLACED:
        store = SliceStore(os.path.join(SLICE_DIR, sp.replace(" ", "_") + ".fa.gz"))
        for r in tsv(os.path.join(RESULTS, "paralog_db_detail_%s.tsv" % sp.replace(" ", "_"))):
            lo, hi, c = int(r["start"]), int(r["end"]), r["contig"]; chrom = store.chrom.get(c, "")
            hit = None; checks = []
            for g in iv:
                if g["species"] != sp or g["seq"] is None: continue
                if not (g["accession"] == c or (g["chromosome"] and g["chromosome"] == chrom)): continue
                if not (g["start"] <= lo and hi <= g["end"]): continue
                same = store.get(c, lo, hi).upper() == g["seq"][lo - g["start"]:hi - g["start"] + 1]
                checks.append("%s:%s" % (g["accession"], "identical" if same else "DIFFERENT"))
                if not same: fail += 1; continue
                if hit is None: hit = g
            rows.append({"species": sp, "locus": r["locus"], "contig": c, "chromosome": chrom, "start": lo, "end": hi,
                         "score": int(r["score"]), "state": r["state"], "cassette_aa": r["cassette_aa"], "net": r["net"],
                         "inter_nt": int(r["inter_nt"]), "assigned": hit["record_symbol"] if hit else "outside",
                         "interval": "%s:%d-%d" % (hit["accession"], hit["start"], hit["end"]) if hit else "",
                         "interval_Mb": "%s-%s" % (mb(hit["start"]), mb(hit["end"])) if hit else "",
                         "seq_check": ";".join(checks) or "-", "basis": "miniprot placement; " + (hit["source"] if hit else "outside all annotated intervals")})
    cols = ["species", "locus", "contig", "chromosome", "start", "end", "score", "state", "cassette_aa", "net", "inter_nt",
            "assigned", "interval", "interval_Mb", "seq_check", "basis"]
    with open(os.path.join(RESULTS, "paralog_assignment.tsv"), "w") as w:
        w.write("\t".join(cols) + "\n")
        for r in rows: w.write("\t".join(str(r[k]) for k in cols) + "\n")
    with open(os.path.join(RESULTS, "annotated_gene_intervals.tsv"), "w") as w:
        k2 = ["species", "query_symbol", "record_symbol", "accession", "start", "end", "strand", "chromosome", "gene_id", "source"]
        w.write("\t".join(k2 + ["interval_Mb"]) + "\n")
        for g in iv: w.write("\t".join(str(g[k]) for k in k2) + "\t%s-%s\n" % (mb(g["start"]), mb(g["end"])))

    # ---- numbers
    N = {"orders": {}, "cacna1da": {}, "cacna1db": {}, "status": {}, "placements": {}, "outside_both_intervals": {}}
    for sp in SPECIES:
        R = [r for r in rows if r["species"] == sp]
        da = [r for r in R if r["assigned"] == "cacna1da"]; db = [r for r in R if r["assigned"] == "cacna1db"]
        plus = [r for r in R if r["state"] == "cassette+"]
        N["orders"][sp] = ORDER[sp]
        resolved = (len(da) == 1 and len(db) == 1 and da[0]["state"] == "cassette+" and db[0]["state"] == "cassette-"
                    and len(plus) == 1)
        N["status"][sp] = {"resolved": resolved, "n_copies_with_module": len(plus),
                           "module_copy_assigned": plus[0]["assigned"] if len(plus) == 1 else None,
                           "cacna1da_states": [r["state"] for r in da], "cacna1db_states": [r["state"] for r in db]}
        if da: N["cacna1da"][sp] = {"locus": da[0]["locus"], "contig": da[0]["contig"], "chromosome": da[0]["chromosome"],
                                    "start": da[0]["start"], "start_Mb": mb(da[0]["start"]), "state": da[0]["state"],
                                    "cassette_aa": da[0]["cassette_aa"], "net": da[0]["net"], "interval": da[0]["interval"],
                                    "interval_Mb": da[0]["interval_Mb"], "inter_anchor_nt": da[0]["inter_nt"]}
        if db: N["cacna1db"][sp] = {"locus": db[0]["locus"], "contig": db[0]["contig"], "chromosome": db[0]["chromosome"],
                                    "start": db[0]["start"], "start_Mb": mb(db[0]["start"]), "state": db[0]["state"],
                                    "interval": db[0]["interval"], "interval_Mb": db[0]["interval_Mb"],
                                    "inter_anchor_nt": db[0]["inter_nt"]}
        if sp in PLACED:
            N["placements"][sp] = [{"locus": r["locus"], "contig": r["contig"], "chromosome": r["chromosome"],
                                    "start_Mb": mb(r["start"]), "score": r["score"], "state": r["state"],
                                    "assigned": r["assigned"]} for r in R]
            out = [r for r in R if r["assigned"] == "outside"]
            par = [r["score"] for r in R if r["assigned"] in ("cacna1da", "cacna1db")]
            N["outside_both_intervals"][sp] = {"n": len(out), "scores": [r["score"] for r in out],
                                               "paralog_scores": par,
                                               "score_ratio_to_lower_paralog": [round(r["score"] / float(min(par)), 3) for r in out] if par else []}
    N["n_orders_analysed"] = len(set(N["orders"].values()))
    N["module_on_at_least_one_copy_all"] = all(N["status"][s]["n_copies_with_module"] >= 1 for s in SPECIES)
    N["n_orders_resolved"] = len(set(N["orders"][s] for s in SPECIES if N["status"][s]["resolved"]))
    N["resolved_species"] = [s for s in SPECIES if N["status"][s]["resolved"]]
    N["unresolved_species"] = [s for s in SPECIES if not N["status"][s]["resolved"]]
    om = [r for r in rows if r["species"] == "Oncorhynchus mykiss" and r["state"] == "cassette+"]
    N["oncorhynchus_module_copy"] = {"contig": om[0]["contig"], "chromosome": om[0]["chromosome"], "start_Mb": mb(om[0]["start"]),
                                     "cassette_aa": om[0]["cassette_aa"], "net": om[0]["net"], "assigned": om[0]["assigned"]} if om else None
    with open(os.path.join(RESULTS, "numbers.json"), "w") as w:
        json.dump(N, w, indent=1, sort_keys=True); w.write("\n")
    for r in rows:
        print("%-24s %-8s %-12s %10s %6s %-9s %-10s %-4s -> %-12s %s" % (r["species"], r["locus"], r["contig"], r["start"], r["score"],
              r["state"], r["cassette_aa"] or "-", r["net"] or "-", r["assigned"], r["interval_Mb"]))
    print("orders analysed=%d resolved=%d unresolved=%s" % (N["n_orders_analysed"], N["n_orders_resolved"], N["unresolved_species"]))
    print("GUARD_SUMMARY stage=assign_paralogs run=%d fail=%d" % (len(rows), fail))
    return 1 if (fail or not rows) else 0

if __name__ == "__main__":
    sys.exit(main())
