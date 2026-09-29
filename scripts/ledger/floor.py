#!/usr/bin/env python3
# @kind: tool
"""The pre-registered "charge floor" test (manuscript §2.10, Table 7), on the 52-taxon ledger.

Proposition tested (Prediction 1, the floor): no taxon has net charge below 0.
Definitions (fixed in the pre-registration before any value was seen):
  Gate A (circularity) : the lowest net charge attainable from the residues present at each
                         position = sum over the ten positions of the most acidic charge among
                         the residues observed in that column. The floor is treated as a claim
                         only if A < -1.
  q                    : P(net < 0) for a decapeptide drawn position by position, independently,
                         from the observed column frequencies (exact convolution).
  Gate C (chance)      : C = (1 - q)^n, the probability that all n taxa lie at net >= 0 by
                         chance. C > 0.05 means the pattern is indistinguishable from chance.
Charges: K, R = +1; D, E = -1; all other residues 0. Net is recomputed from the decapeptide
and checked against the ledger `net` column.
The values recorded at registration (38 taxa: A = -1, q = 0.0084, C = 0.726) came from a
ledger version that was not preserved; they are cited in docs/ledger.md and are NOT produced
by this script.
Output: results/ledger/floor.json
"""
import csv, os, sys, json
from collections import Counter, OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import LEDGER52, result

CH = {"K": 1, "R": 1, "D": -1, "E": -1}


def net_of(seq):
    return sum(CH.get(a, 0) for a in seq)


def floor_stats(seqs):
    n = len(seqs); L = len(seqs[0])
    cols = [Counter(s[i] for s in seqs) for i in range(L)]
    A = sum(min(CH.get(a, 0) for a in c) for c in cols)
    dist = {0: 1.0}
    for c in cols:
        tot = float(sum(c.values())); nd = {}
        for k, p in dist.items():
            for a, m in c.items():
                v = k + CH.get(a, 0)
                nd[v] = nd.get(v, 0.0) + p * m / tot
        dist = nd
    q = sum(p for k, p in dist.items() if k < 0)
    return n, A, q, (1.0 - q) ** n, dist


def main():
    with open(LEDGER52, encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("species")]
    seqs = [r["insert"] for r in rows]
    bad = [r["species"] for r in rows
           if len(r["insert"]) != 10 or net_of(r["insert"]) != int(r["net"].replace("+", ""))]
    if not rows or bad:
        print("FAIL rows=%d bad=%r" % (len(rows), bad), file=sys.stderr)
        print("GUARD_SUMMARY stage=floor taxa=%d fail=1" % len(rows)); sys.exit(1)
    n, A, q, C, dist = floor_stats(seqs)
    nets = {r["species"]: net_of(r["insert"]) for r in rows}
    obs_min = min(nets.values())
    below = [r["species"] for r in rows if nets[r["species"]] < 0]
    out = OrderedDict([
        ("ledger", "data/ledger/ledger52.tsv"), ("n", n),
        ("A_min_attainable", A), ("q_P_net_lt_0", round(q, 6)), ("C_P_all_ge_0", round(C, 6)),
        ("q_4dp", round(q, 4)), ("C_3dp", round(C, 3)),
        ("observed_min", obs_min), ("taxa_below_0", below), ("n_taxa_below_0", len(below)),
        ("gate_A_criterion", "floor treated as a claim only if A < -1"),
        ("gate_A_met", A < -1),
        ("gate_C_criterion", "C > 0.05: indistinguishable from chance"),
        ("gate_C_indistinguishable_from_chance", C > 0.05),
        ("prediction_1_no_taxon_below_0", "falsified" if below else "not falsified"),
        ("independent_draw_net_distribution",
         OrderedDict((str(k), round(dist[k], 6)) for k in sorted(dist))),
        ("registration_values_note",
         "registration-time values (38 taxa) are cited in docs/ledger.md; not computed here"),
    ])
    with open(result("floor.json"), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
    print("GUARD_SUMMARY stage=floor taxa=%d A=%d q=%.4f C=%.3f observed_min=%d below0=%d fail=0 -> floor.json"
          % (n, A, q, C, obs_min, len(below)))


if __name__ == "__main__":
    main()
