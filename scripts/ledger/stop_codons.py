#!/usr/bin/env python3
# @kind: tool
"""Human codons of the basic microexon that are one substitution from a stop codon
(manuscript §2.6: "Three of the ten human codons - CAA (Q5), AAA (K6) and GAA (E7) - are a
single substitution from a stop codon, verified by exhaustive single-base mutation").

Reads the human 30-nt cassette from dna_ledger52.tsv (column cassette_dna), mutates every
base of every codon to the three alternatives, and lists the codons for which any single
mutation gives TAA/TAG/TGA. Checks the result against the manuscript values.
Output: results/ledger/stop_codons.json
"""
import csv, os, sys, json

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import data, result

STOP = {"TAA", "TAG", "TGA"}
EXPECTED_DNA = "ATCTTTGTGGACCAAAAAGAAAGGACATTT"          # §2.3, human cassette (GRCh38)
EXPECTED_HITS = [[5, "CAA"], [6, "AAA"], [7, "GAA"]]     # §2.6

def main():
    rows = list(csv.DictReader(open(data("dna_ledger52.tsv"), encoding="utf-8"), delimiter="\t"))
    hs = [r for r in rows if r["species"] == "Homo sapiens"]
    fails = []
    if len(hs) != 1:
        print("FAIL Homo sapiens rows = %d" % len(hs), file=sys.stderr)
        print("GUARD_SUMMARY stage=stop_codons processed=0 fail=1"); sys.exit(1)
    nt = hs[0]["cassette_dna"]
    if len(nt) != 30 or set(nt) - set("ACGT"): fails.append("cassette_dna is not 30 nt ACGT: %r" % nt)
    hits = []; tested = 0
    for i in range(10):
        c = nt[3 * i:3 * i + 3]
        muts = [c[:j] + b + c[j + 1:] for j in range(3) for b in "ACGT" if b != c[j]]
        tested += len(muts)
        stops = sorted(m for m in muts if m in STOP)
        if stops: hits.append([i + 1, c, stops])
    got = [[p, c] for p, c, _ in hits]
    if nt != EXPECTED_DNA: fails.append("human cassette %s != manuscript %s" % (nt, EXPECTED_DNA))
    if got != EXPECTED_HITS: fails.append("hits %s != manuscript %s" % (got, EXPECTED_HITS))
    out = {"human_cassette_dna": nt, "n_codons": 10, "n_single_mutants_tested": tested,
           "n_codons_one_step_from_stop": len(hits),
           "codons": [{"position": p, "codon": c, "stop_mutants": s} for p, c, s in hits],
           "matches_manuscript": not fails}
    with open(result("stop_codons.json"), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
    print("human cassette %s; codons one substitution from a stop: %s" % (nt, got))
    for f in fails: print("FAIL", f, file=sys.stderr)
    print("GUARD_SUMMARY stage=stop_codons processed=%d hits=%d fail=%d" % (tested, len(hits), len(fails)))
    sys.exit(1 if fails else 0)

if __name__ == "__main__":
    main()
