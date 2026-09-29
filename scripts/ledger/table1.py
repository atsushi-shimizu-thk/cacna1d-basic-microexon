#!/usr/bin/env python3
# @kind: tool
"""Table 1 of the manuscript: composition of the 52-taxon panel and electroreceptive-organ
status by group, recomputed from ledger52.tsv (er: present / present (validated) = present;
absent; untested). Also the group counts quoted in §2.1 (teleost orders, rodents).

Groups are contiguous blocks of the ledger's phylogenetic order (as in Table 1).
The values printed in Table 1 are held in EXPECTED; any disagreement exits non-zero.
Output: results/ledger/table1.json
"""
import csv, os, sys, json
from collections import OrderedDict, Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import LEDGER52, result

R = [r for r in csv.DictReader(open(LEDGER52, encoding="utf-8"), delimiter="\t") if r.get("species")]
o = lambda r: int(r["order"])
# group -> (first order, last order) in ledger52
G = OrderedDict([("Chondrichthyes", (1, 2)), ("Chondrostei (Acipenseriformes)", (3, 4)),
                 ("Teleostei", (5, 10)), ("Actinistia (coelacanth)", (11, 11)), ("Urodela", (12, 12)),
                 ("Anura", (13, 14)), ("Squamata, Aves", (15, 17)), ("Monotremata", (18, 19)),
                 ("Marsupialia", (20, 23)), ("Placentalia (excl. Cetartiodactyla)", (24, 37)),
                 ("Cetartiodactyla", (38, 52))])
# Table 1 of the manuscript: group -> (taxa, present, absent, untested)
EXPECTED = OrderedDict([("Chondrichthyes", (2, 2, 0, 0)), ("Chondrostei (Acipenseriformes)", (2, 2, 0, 0)),
                        ("Teleostei", (6, 3, 3, 0)), ("Actinistia (coelacanth)", (1, 1, 0, 0)),
                        ("Urodela", (1, 1, 0, 0)), ("Anura", (2, 0, 2, 0)), ("Squamata, Aves", (3, 0, 3, 0)),
                        ("Monotremata", (2, 2, 0, 0)), ("Marsupialia", (4, 0, 4, 0)),
                        ("Placentalia (excl. Cetartiodactyla)", (14, 0, 14, 0)),
                        ("Cetartiodactyla", (15, 2, 2, 11)), ("total", (52, 13, 28, 11))])

def status(r):
    if r["er"].startswith("present"): return "present"
    if r["er"] == "absent": return "absent"
    if r["er"] == "untested": return "untested"
    raise ValueError("unknown er value %r" % r["er"])

def main():
    fails = []
    out = OrderedDict(); tot = Counter(); seen = set()
    for g, (a, b) in G.items():
        rs = [r for r in R if a <= o(r) <= b]
        seen.update(r["species"] for r in rs)
        c = Counter(status(r) for r in rs); tot.update(c)
        out[g] = {"taxa": len(rs), "present": c["present"], "absent": c["absent"], "untested": c["untested"],
                  "clades": sorted({r["clade"] for r in rs}),
                  "present_taxa": [r["species"] for r in rs if status(r) == "present"]}
    out["total"] = {"taxa": sum(tot.values()), "present": tot["present"], "absent": tot["absent"],
                    "untested": tot["untested"]}
    if len(seen) != len(R): fails.append("groups cover %d of %d taxa" % (len(seen), len(R)))
    for g, exp in EXPECTED.items():
        got = (out[g]["taxa"], out[g]["present"], out[g]["absent"], out[g]["untested"])
        out[g]["matches_table1"] = got == exp
        if got != exp: fails.append("%s: got %s, Table 1 says %s" % (g, got, exp))
    tel = [r for r in R if 5 <= o(r) <= 10]
    extra = {"teleost_orders_distinct_clade_labels": len({r["clade"] for r in tel}),
             "teleost_orders_with_organ": sum(status(r) == "present" for r in tel),
             "rodent_hystricomorph": sum("Hystricomorpha" in r["clade"] for r in R),
             "muroidea_acceptor_broken": sum(r["splice"] == "broken" for r in R),
             "absent_amniote": sum(status(r) == "absent" and o(r) >= 15 for r in R),
             "absent_teleost": sum(status(r) == "absent" for r in tel),
             "absent_anura": sum(status(r) == "absent" and 13 <= o(r) <= 14 for r in R)}
    out["section_2_1"] = extra
    with open(result("table1.json"), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
    for g in list(G) + ["total"]:
        v = out[g]
        print("%-38s n=%2d present=%2d absent=%2d untested=%2d" % (g, v["taxa"], v["present"], v["absent"], v["untested"]))
    print("section 2.1:", json.dumps(extra))
    for f in fails: print("FAIL", f, file=sys.stderr)
    print("GUARD_SUMMARY stage=table1 groups=%d taxa=%d fail=%d" % (len(G), len(seen), len(fails)))
    sys.exit(1 if fails or not R else 0)

if __name__ == "__main__":
    main()
