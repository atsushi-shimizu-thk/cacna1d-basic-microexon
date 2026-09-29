#!/usr/bin/env python3
# @kind: tool
"""Check the ledger-area outputs against the values printed in the manuscript.
Each entry: (manuscript section, value as printed, output file, key path, expected value).
Exits non-zero on any mismatch or missing output. docs/ledger.md holds the same map."""
import json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import RESULTS

PN, BO, RC = "paper_numbers52.json", "branch_opportunity_panel52.json", "rejected_charge.json"
T1, SC = "table1.json", "stop_codons.json"
SK, FL = "sankoff52.json", "floor.json"
# Expected values of the corrected manuscript (entered here, not read from the manuscript file).
THIRTEEN = ["Marsupialia", "Atlantogenata", "Euarchontoglires", "Myotis_brandtii", "Phoca_vitulina",
            "Sus_scrofa", "Bos_taurus", "Hippopotamus_amphibius", "Mysticeti", "Physeteroidea",
            "Mesoplodon_densirostris", "Phocoena_sinus", "Delphinidae"]
REVERSAL = ["Mus musculus", "Oncorhynchus mykiss", "Rattus norvegicus"]
DEEP = "Sarcopterygii,Tetrapoda,Amniota"
# Values cited in the manuscript that no repo script produces (printed, not checked).
CITED = [
 ("2.10; Table 7", "floor criteria at registration, on the 38 taxa then sampled: attainable minimum -1, "
  "chance 0.726, both criteria failed", "recorded result of the registered test; ledger version not preserved"),
]

MAP = [
 ("Abstract; 2.1; 5.1", "52 taxa", PN, "N_taxa", 52),
 ("2.1; 5.1", "51 genome assemblies and one cDNA", PN, "N_genomes", 51),
 ("2.1 Table 1", "13 present, 28 absent, 11 untested", T1, "total.taxa,present,absent,untested", [52, 13, 28, 11]),
 ("2.1 Table 1", "Cetartiodactyla 15: 2 present, 11 untested, 2 not reported", T1, "Cetartiodactyla.untested", 11),
 ("2.1", "teleosts by six orders, three with the trait", T1, "section_2_1.teleost_orders_distinct_clade_labels", 6),
 ("2.1", "a hystricomorph and five Muroidea", T1, "section_2_1.muroidea_acceptor_broken", 5),
 ("2.6 Table", "position 3: V in 51/52", PN, "pos3_V", "51/52"),
 ("2.6 Table", "position 3 break: Sarcophilus harrisii", PN, "pos3_breaks", ["Sarcophilus harrisii"]),
 ("2.6 Table", "position 6: basic 52/52", PN, "pos6_basic", "52/52"),
 ("2.6 Table", "position 6: K in 51", PN, "pos6_K", 51),
 ("2.6 Table", "position 6: R in 1 (Acipenser ruthenus)", PN, "pos6_notK", [["Acipenser ruthenus", "R"]]),
 ("2.6 Table", "position 8: basic 49/52", PN, "pos8_basic", "49/52"),
 ("2.6 Table", "position 8: R in 48", PN, "pos8_R", 48),
 ("2.6", "all four core breaks in taxa without an organ", PN, "pos8_breaks_er+pos3_breaks_er", "all absent"),
 ("Abstract; 2.3", "net charge ranges -1 to +4", PN, "net_min,net_max", [-1, 4]),
 ("Abstract; 2.6; 2.8", "27/52 at net <= 0", PN, "net_le0", "27/52"),
 ("2.8 Table 5", "present 13 / 0", PN, "2x2.present", [13, 0]),
 ("2.8 Table 5", "absent 9 / 19", PN, "2x2.absent", [9, 19]),
 ("2.8 Table 5", "untested 3 / 8", PN, "2x2.untested", [3, 8]),
 ("2.8; 3.5", "13 present / 28 absent / 11 untested", PN, "present_n,absent_n,untested_n", [13, 28, 11]),
 ("2.8", "absent: 23 amniote, 3 teleost, 2 anuran", T1, "section_2_1.absent_amniote,absent_teleost,absent_anura", [23, 3, 2]),
 ("2.6; 2.9", "position 5 K in all 19 non-therian taxa", PN, "pos5_K_outside_theria", "19/19"),
 ("2.9", "marsupial position 5: Q, Q, Q, P", PN, "marsupials[*][3]", ["Q", "Q", "Q", "P"]),
 ("2.7", "five Muroidea acceptor broken", PN, "acceptor_broken", ["Cricetulus griseus", "Mesocricetus auratus", "Peromyscus leucopus", "Rattus norvegicus", "Mus musculus"]),
 ("2.6", "over the 46 taxa with an intact acceptor, position 8 is basic in 44", PN, "acceptor_intact", 46),
 ("3.9", "acceptor-intact count is 44/46", PN, "pos8_basic_among_intact", "44/46"),
 ("2.8", "Cricetulus, Mesocricetus, Peromyscus net 0; Rattus, Mus +1", PN, "muroidea_net[*][1]", ["0", "0", "0", "+1", "+1"]),
 ("3.5", "nine taxa carry the charged form with no organ", PN, "len(lower_left)", 9),
 ("4 (item 1)", "thirteen branches from a node at net <= 0 (listed)", BO, "branches", THIRTEEN),
 ("4 (item 1)", "same under both readings of ambiguous nodes", BO, "readings_identical", True),
 ("4 (item 1)", "charge regained on one of the thirteen (Delphinidae)", BO, "regains", ["Delphinidae"]),
 ("4 (item 1); 5.10", "three taxa the two codings classify differently removed", BO, "reversal_excluded[*].species", REVERSAL),
 ("2.6", "Sarcopterygii, Tetrapoda, Amniota reconstruct at net +2", SK, "net.ordered.key_nodes." + DEEP, [[2], [2], [2]]),
 ("5.9", "net unordered: Sarcopterygii, Tetrapoda, Amniota at +2 or +3", SK, "net.unordered.key_nodes." + DEEP, [[2, 3], [2, 3], [2, 3]]),
 ("2.9; 5.9", "Theria 0 and Delphinidae +1 (ordered)", SK, "net.ordered.key_nodes.Theria,Delphinidae", [[0], [1]]),
 ("5.9", "Theria 0 and Delphinidae +1 unchanged (unordered)", SK, "net.unordered.key_nodes.Theria,Delphinidae", [[0], [1]]),
 ("2.9", "position 5: one loss on the therian stem, one gain (Q->K) on the delphinid stem", SK, "pos5.internal_node_changes",
  [{"branch_to": "Theria", "from": "K", "to": "Q"}, {"branch_to": "Delphinidae", "from": "Q", "to": "K"}]),
 ("2.9", "position 5: K at every node outside Theria", SK, "pos5.internal_nodes_outside_Theria_all_K", True),
 ("2.10; Table 7", "full panel: attainable minimum -2", FL, "A_min_attainable", -2),
 ("2.10; Table 7", "full panel: chance criterion still fails, at 0.246", FL, "C_3dp,gate_C_indistinguishable_from_chance", [0.246, True]),
 ("2.10; Table 7", "full panel: two dasyurids at net -1", FL, "observed_min,taxa_below_0", [-1, ["Sminthopsis crassicaudata", "Sarcophilus harrisii"]]),
 ("2.6", "339 in-frame AG(30 nt)GT windows, 27 taxa", RC, "n_windows,n_taxa_scanned", [339, 27]),
 ("2.6", "72 (21%) net negative", RC, "n_negative,frac_negative", [72, 0.2124]),
 ("2.6", "two at -3", RC, "n_minus3", 2),
 ("2.6", "none of the 72 is an accepted cassette", RC, "n_negative_equal_to_ledger_cassette", 0),
 ("2.6", "CAA (Q5), AAA (K6), GAA (E7)", SC, "codons[*].codon", ["CAA", "AAA", "GAA"]),
]

def load(f):
    return json.load(open(os.path.join(RESULTS, f), encoding="utf-8"))

def get(d, path):
    if path == "pos8_breaks_er+pos3_breaks_er":
        v = d["pos8_breaks_er"] + d["pos3_breaks_er"]
        return "all absent" if v and all(x[2] == "absent" for x in v) else v
    if path.startswith("len("): return len(d[path[4:-1]])
    if "[*]" in path:
        k, rest = path.split("[*]")
        return [x[int(rest[1:-1])] if rest.startswith("[") else x[rest[1:]] for x in d[k]]
    if "," in path:                       # "a.b.k1,k2,k3" -> [d[a][b][k1], d[a][b][k2], ...]
        keys = path.split(",")
        pre, _, first = keys[0].rpartition(".")
        base = get(d, pre) if pre else d
        return [base[k] for k in [first] + keys[1:]]
    for k in path.split("."): d = d[k]
    return d

def main():
    fail = 0; n = 0
    for sec, txt, f, key, exp in MAP:
        n += 1
        try:
            got = get(load(f), key)
        except Exception as e:
            got = "ERROR %s" % e
        ok = got == exp
        fail += not ok
        print("%-4s %-18s %-60s %s:%s" % ("OK" if ok else "FAIL", sec, txt, f, key))
        if not ok: print("     got=%r expected=%r" % (got, exp), file=sys.stderr)
    for sec, txt, note in CITED:
        print("CITE %-18s %s (%s)" % (sec, txt, note))
    print("GUARD_SUMMARY stage=check_manuscript_values checked=%d cited_not_computed=%d fail=%d" % (n, len(CITED), fail))
    sys.exit(1 if fail or n == 0 else 0)

if __name__ == "__main__":
    main()
