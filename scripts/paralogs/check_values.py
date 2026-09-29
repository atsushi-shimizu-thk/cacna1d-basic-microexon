#!/usr/bin/env python3
# @kind: hook
"""Check the paralogs-area outputs against
  (A) the values printed in the manuscript (the map below; docs/paralogs.md holds the same map), and
  (B) the transcribed table data/paralogs/paralog_final.tsv (input of Sup. Fig. 3), field by field.
Each (A) entry: (section, text as printed, check function on numbers.json).
If PARALOGS_MANUSCRIPT_DIR points to a folder holding main_final.md and supp_final.md, every printed text
is also searched for in the manuscript (markdown emphasis, escapes and backticks removed).
Exits non-zero on any mismatch."""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import RESULTS, DATA, GFF_DIR

N = json.load(open(os.path.join(RESULTS, "numbers.json")))
E, I, D, O, M = "Electrophorus electricus", "Ictalurus punctatus", "Danio rerio", "Oryzias latipes", "Oncorhynchus mykiss"
da, db, st = N["cacna1da"], N["cacna1db"], N["status"]

MAP = [
 ("main 2.7; 4 item 10; Sup. Fig. 3 legend", "retained on one cacna1d copy in all five teleost orders analyzed",
  lambda: N["n_orders_analysed"] == 5 and all(st[s]["n_copies_with_module"] == 1 for s in st)),
 ("main 2.7", "in four of them the exon is not recovered at the other Ts3R paralog", lambda: N["n_orders_resolved"] == 4),
 ("main 4 item 10", "the reciprocal pattern is resolved in four of them", lambda: N["n_orders_resolved"] == 4),
 ("main 2.7; 4 item 10", "In Electrophorus electricus, Ictalurus punctatus, Danio rerio, and Oryzias latipes, cacna1da retains the module",
  lambda: N["resolved_species"] == [E, I, D, O]),
 ("main 2.7; 4 item 10; Sup. Note 2", "retains the module on a copy other than the one bearing the cacna1da annotation, so its assignment is unresolved",
  lambda: N["unresolved_species"] == [M] and st[M]["module_copy_assigned"] != "cacna1da" and st[M]["cacna1da_states"] == ["cassette-"]),
 ("main 5.6", "in Danio rerio and Oryzias latipes, three placements per species fall outside both annotated paralog intervals",
  lambda: N["outside_both_intervals"][D]["n"] == 3 and N["outside_both_intervals"][O]["n"] == 3),
 ("Sup. Note 2 (S2.1)", "Three further placements in Danio and three in Oryzias fall outside both intervals",
  lambda: N["outside_both_intervals"][D]["n"] == 3 and N["outside_both_intervals"][O]["n"] == 3),
 ("main 5.6; Sup. Note 2; Sup. S4.3", "alignment scores 0.80–0.95 of the lower-scoring paralog",
  lambda: ["%.2f" % f(x for s in (D, O) for x in N["outside_both_intervals"][s]["score_ratio_to_lower_paralog"])
           for f in (min, max)] == ["0.80", "0.95"]),
 ("Sup. Note 2 table", "| Electrophorus electricus | Gymnotiformes | LFVKKKDRKL (net +4) | absent",
  lambda: (da[E]["cassette_aa"], da[E]["net"], db[E]["state"], N["orders"][E]) == ("LFVKKKDRKL", "+4", "cassette-", "Gymnotiformes")),
 ("Sup. Note 2 table", "| Ictalurus punctatus | Siluriformes | LFVPKKERVL (net +2) | absent",
  lambda: (da[I]["cassette_aa"], da[I]["net"], db[I]["state"], N["orders"][I]) == ("LFVPKKERVL", "+2", "cassette-", "Siluriformes")),
 ("Sup. Note 2 table", "| Danio rerio | Cypriniformes | ICVQKKDRML (net +2) | absent",
  lambda: (da[D]["cassette_aa"], da[D]["net"], db[D]["state"], N["orders"][D]) == ("ICVQKKDRML", "+2", "cassette-", "Cypriniformes")),
 ("Sup. Note 2 table", "| Oryzias latipes | Beloniformes | LCVPKKDRML (net +2) | absent",
  lambda: (da[O]["cassette_aa"], da[O]["net"], db[O]["state"], N["orders"][O]) == ("LCVPKKDRML", "+2", "cassette-", "Beloniformes")),
 ("Sup. Note 2 (S2.1)", "approximately 300 nt in Electrophorus and 273 nt in Ictalurus",
  lambda: db[E]["inter_anchor_nt"] == 300 and db[I]["inter_anchor_nt"] == 273),
 ("Sup. Note 2 (S2.1)", "the cassette-bearing locus lies at chromosome 11, 39.74 Mb, inside the annotated cacna1da interval (39.69–39.88 Mb)",
  lambda: (da[D]["chromosome"], da[D]["start_Mb"], da[D]["interval_Mb"], da[D]["state"]) == ("11", "39.74", "39.69-39.88", "cassette+")),
 ("Sup. Note 2 (S2.1)", "the cassette-free locus lies at chromosome 8, 61.11 Mb, inside the annotated cacna1db interval (61.06–61.13 Mb)",
  lambda: (db[D]["chromosome"], db[D]["start_Mb"], db[D]["interval_Mb"], db[D]["state"]) == ("8", "61.11", "61.06-61.13", "cassette-")),
 ("Sup. Note 2 (S2.1)", "In Oryzias the corresponding loci lie inside the annotated cacna1da interval on chromosome 5 and the cacna1db interval on chromosome 7",
  lambda: (da[O]["chromosome"], da[O]["state"], db[O]["chromosome"], db[O]["state"]) == ("5", "cassette+", "7", "cassette-")),
 ("Sup. Note 2 (S2.1)", "the module is carried by a locus on NC_048571.1 (LCVEKKDRDP, net 0), while the locus bearing the cacna1da annotation on chromosome 17 lacks it",
  lambda: (N["oncorhynchus_module_copy"]["contig"], N["oncorhynchus_module_copy"]["cassette_aa"], int(N["oncorhynchus_module_copy"]["net"]),
           da[M]["chromosome"], da[M]["state"]) == ("NC_048571.1", "LCVEKKDRDP", 0, "17", "cassette-")),
 ("main 5 tools table", "| miniprot | 0.18-r281 | protein-to-genome placement of CACNA1D | -t 4 --gff --outn 6 --outs=0.4 |",
  lambda: all(1 <= sum(1 for l in open(os.path.join(GFF_DIR, f)) if "\tmRNA\t" in l) <= 6 for f in os.listdir(GFF_DIR))),
]

def norm(t):
    t = t.replace("*", "").replace("\\", "").replace("`", "")
    return re.sub(r"\s+", " ", re.sub(r" *\| *", " | ", t))

fail = 0; n = 0
MS = os.environ.get("PARALOGS_MANUSCRIPT_DIR")
text = norm(open(os.path.join(MS, "main_final.md")).read() + "\n" + open(os.path.join(MS, "supp_final.md")).read()) if MS else None
for sec, printed, fn in MAP:
    n += 1
    try: ok = bool(fn())
    except Exception as e: ok = False; print("  error:", e)
    found = "" if text is None else ("  printed_text_found=%s" % (norm(printed) in text))
    if text is not None and norm(printed) not in text: ok = False
    print("%-4s %-40s %s%s" % ("ok" if ok else "FAIL", sec, printed, found))
    fail += 0 if ok else 1

# (B) data/paralogs/paralog_final.tsv (transcribed; no writer script) against the computed values
# The Ictalurus locus labels (originally "NC_030416.2-related") were corrected in the repository copy on 2026-09-29,
# so no known discrepancies remain; any mismatch is now a failure.
KNOWN = set()
A = [l.rstrip("\n").split("\t") for l in open(os.path.join(RESULTS, "paralog_assignment.tsv"))]
A = [dict(zip(A[0], r)) for r in A[1:]]
F = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "paralog_final.tsv"))]
F = [dict(zip(F[0], r)) for r in F[1:]]
nb = 0; known = 0
for r in F:
    sp, par = r["species"], r["paralog"]
    if par in ("cacna1da", "cacna1db"): cand = [a for a in A if a["species"] == sp and a["assigned"] == par]
    elif par == "copy_with_module": cand = [a for a in A if a["species"] == sp and a["state"] == "cassette+"]
    else: cand = [a for a in A if a["species"] == sp and a["assigned"] == "cacna1da"]      # 'cacna1da-annotated'
    a = cand[0] if len(cand) == 1 else None
    checks = []
    if a is None: checks.append(("row", "one computed locus", "%d" % len(cand)))
    else:
        checks.append(("order", N["orders"][sp], r["order"]))
        checks.append(("state", a["state"], r["state"]))
        checks.append(("cassette_aa", a["cassette_aa"] or "-", r["cassette_aa"]))
        checks.append(("net", a["net"] or "-", r["net"]))
        checks.append(("locus", a["contig"], r["locus"]))
        ev = r["evidence"]
        for m in re.finditer(r"chr(\w+) ([\d.]+)Mb", ev): checks.append(("evidence chr/Mb", "chr%s %.2fMb" % (a["chromosome"], int(a["start"]) / 1e6), m.group(0)))
        for m in re.finditer(r"NC_\d+\.\d+ ([\d.]+)Mb", ev): checks.append(("evidence Mb", "%s %.2fMb" % (a["contig"], int(a["start"]) / 1e6), m.group(0)))
        for m in re.finditer(r"\(([\d.]+-[\d.]+)Mb\)", ev): checks.append(("evidence interval", a["interval_Mb"], m.group(1)))
        for m in re.finditer(r"(\d+)nt", ev): checks.append(("evidence nt", a["inter_nt"], m.group(1)))
    for field, comp, tab in checks:
        nb += 1; ok = str(comp) == str(tab)
        if not ok and (sp, par, field) in KNOWN:
            known += 1; print("note %-24s %-18s %-17s computed=%s table=%s (known transcription error, see docs)" % (sp, par, field, comp, tab)); continue
        if not ok: fail += 1; print("FAIL %-24s %-18s %-17s computed=%s table=%s" % (sp, par, field, comp, tab))
print("paralog_final.tsv: %d fields compared, %d known discrepancies" % (nb, known))
print("GUARD_SUMMARY stage=check_values manuscript=%d table_fields=%d fail=%d" % (n, nb, fail))
sys.exit(1 if (fail or not n) else 0)
