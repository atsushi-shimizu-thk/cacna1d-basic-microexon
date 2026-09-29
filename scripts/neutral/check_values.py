#!/usr/bin/env python3
# @kind: hook
"""Check results/neutral/*.json against the values printed in the manuscript (as corrected on 2026-09-29:
Physeter x Kogia 2.8% / minimum P 0.44; empirical null reported as a range; Peromyscus leucopus).
Exit status is non-zero on any mismatch. Values that the manuscript does not print are reported, not checked.
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.environ.get("NEUTRAL_RESULTS_DIR", os.path.join(ROOT, "results", "neutral"))
J = lambda f: json.load(open(os.path.join(OUT, f)))
IR, SU, CA, EN, LB = J("intron_rates.json"), J("subtree.json"), J("cassette.json"), J("empirical_null.json"), J("length_balance.json")
pr = {p["pair"]: p for p in IR["pairs"]}; cp = {p["pair"]: p for p in CA["pairwise_30mer"]}
n = fail = 0
def chk(where, printed, got):
    global n, fail
    n += 1; ok = str(printed) == str(got); fail += 0 if ok else 1
    print("%-4s %-52s printed %-12s computed %s" % ("ok" if ok else "FAIL", where, printed, got))

# Sup. Note 1 table: intron substitutions and rates (the three printed pairs), plus the other three pairs
for pair, s, a, r in (("Mus x Rattus", 141, 952, "0.1481"), ("Rattus x Cricetulus", 159, 899, "0.1769"),
                      ("Peromyscus x Cricetulus", 90, 918, "0.0980"), ("Mus x Peromyscus", 129, 884, "0.1459"),
                      ("Mus x Cricetulus", 137, 895, "0.1531"), ("Rattus x Peromyscus", 139, 890, "0.1562")):
    chk("S1 intron %s" % pair, "%d/%d %s" % (s, a, r), "%d/%d %s" % (pr[pair]["substitutions"], pr[pair]["aligned"], pr[pair]["rate_4dp"]))
# Sup. Note 1 table: cassette columns
for pair, cs, ci in (("Mus x Rattus", "0/29", 2), ("Rattus x Cricetulus", "1/29", 2), ("Peromyscus x Cricetulus", "1/30", 0)):
    chk("S1 cassette %s" % pair, "%s %d" % (cs, ci), "%d/%d %d" % (cp[pair]["substitutions"], cp[pair]["aligned"], cp[pair]["indel_events"]))
# subtree test (Sup. Note 1; main 2.7 "expected 8.4, observed 2, P = 0.0098"; 3.4, 4 item 7 "fourfold")
chk("S1 subtree length (subs/site)", "0.2811", SU["subtree_length_4dp"])
chk("S1 expected substitutions in 30 nt", "8.43", SU["expected_2dp"])
chk("2.7 expected substitutions (1 dp)", "8.4", "%.1f" % SU["expected_substitutions"])
chk("S1 observed substitutions", 2, SU["observed_substitutions"])
chk("S1 observed changes", "Cricetulus A1C, Mus A14G",
    ", ".join(sorted("%s %s" % (x["species"].split("_")[0], ",".join(x["changes"])) for x in CA["elements_vs_ancestral"] if x["changes"])))
chk("S1/2.7 one-sided Poisson P", "0.0098", SU["P_4dp"])
chk("2.7/3.4 suppression approximately fourfold", "4", "%.0f" % SU["suppression_fold"])
chk("S1 expected indel events in 30 nt", "1.67", SU["expected_indel_2dp"])
chk("3.4 expected indels (~1.7)", "1.7", "%.1f" % SU["expected_indel_events"])
chk("S1 observed indel events (at least three)", 3, SU["observed_indel_events"])
chk("S1 Rattus gapped vs ungapped score", "48 vs 25", "%d vs %d" % (CA["rattus_vs_peromyscus"]["gapped_score"], CA["rattus_vs_peromyscus"]["ungapped_score"]))
pk = SU["ceiling"]["Physeter x Kogia"]
chk("S1 Physeter x Kogia intron divergence", "2.8%", pk["percent_1dp"])
chk("S1 Physeter x Kogia (27/978 = 2.76%)", "2.76%", pk["percent_2dp"])
chk("S1 Physeter x Kogia minimum attainable P", "0.44", "%.2f" % pk["min_P_poisson"])
chk("S1 Physeter x Kogia verdict", "indeterminate", pk["verdict"])
# empirical null: every rule, three pairs (sensitivity range in Sup. Note 1)
EXP = {"Rattus x Peromyscus": {"any_step1": (1012, 4, "0.0731"), "gapfree_step1": (311, 6, "0.0000"), "gapfree_step3": (102, 5.5, "0.0000"),
                               "gapfree_k0": (112, 7, "0.0000"), "gapfree_k1": (199, 5, "0.0000"), "seqA_any": (922, 4, "0.0466"), "seqA_indel0": (311, 6, "0.0000")},
       "Mus x Rattus": {"any_step1": (950, 4, "0.0126"), "gapfree_step1": (470, 4, "0.0213"), "gapfree_step3": (156, 4, "0.0192"),
                        "gapfree_k0": (231, 6, "0.0000"), "gapfree_k1": (239, 2, "0.0418"), "seqA_any": (922, 4, "0.0130"), "seqA_indel0": (470, 4, "0.0213")},
       "Bos x Hippopotamus": {"any_step1": (963, 4, "0.0187"), "gapfree_step1": (537, 5, "0.0000"), "gapfree_step3": (180, 5, "0.0000"),
                              "gapfree_k0": (276, 6, "0.0000"), "gapfree_k1": (261, 4, "0.0000"), "seqA_any": (922, 4, "0.0054"), "seqA_indel0": (537, 5, "0.0000")}}
for pair, rules in EXP.items():
    chk("S1 null %s cassette substitutions" % pair, 0, EN["pairs"][pair]["cassette_substitutions"])
    for rule, (nn, med, p) in rules.items():
        r = EN["pairs"][pair]["rules"][rule]
        chk("S1 null %s %s" % (pair, rule), "n=%d med=%g p=%s" % (nn, med, p), "n=%d med=%g p=%s" % (r["n"], r["median"], r["p_4dp"]))
mr, rp, bh = EN["pairs"]["Mus x Rattus"], EN["pairs"]["Rattus x Peromyscus"], EN["pairs"]["Bos x Hippopotamus"]
chk("S1 Mus x Rattus two-flank range", "0.013-0.021", "%.3f-%.3f" % (mr["two_flank_p_min"], mr["two_flank_p_max"]))
chk("S1 Mus x Rattus single flank (<= 0.042)", "0.042", "%.3f" % mr["single_flank_p_max"])
chk("S1 Rattus x Peromyscus gap-free (< 0.004; 0 of 311)", "0/311", "%d/%d" % (rp["rules"]["gapfree_step1"]["le_cassette"], rp["rules"]["gapfree_step1"]["n"]))
chk("S1 Rattus x Peromyscus all windows", "0.073", "%.3f" % rp["two_flank_p_max"])
chk("S1 Bos x Hippopotamus two-flank (p <= 0.019)", "0.019", "%.3f" % bh["two_flank_p_max"])
# Sup. Note 1: "The flanking introns at this locus are 10-18% diverged within Muroidea"
_mu = ("Mus", "Rattus", "Peromyscus", "Cricetulus", "Mesocricetus")
_r = [p["rate"] for p in IR["pairs"] if all(x.split("_")[0] in _mu for x in (p["a"], p["b"]))]
chk("S1 Muroidea intron divergence range (%d pairs)" % len(_r), "10-18%", "%.0f-%.0f%%" % (100 * min(_r), 100 * max(_r)))
# length balance (Sup. Note 1): value printed in the manuscript = this implementation, event-start rule
chk("S1 indel events in the six Muroidea intron alignments", 213, LB["events"])
chk("S1 length balance P(net 0 | >=2 events), event-start rule", "0.1386 (221/1595)",
    "%s (%d/%d)" % (LB["F1_4dp"], LB["rules"]["start"]["net0_ge2"], LB["rules"]["start"]["windows_ge2"]))
_oth = [v["F_net0_given_ge2"] for k, v in LB["rules"].items() if k != "start"]
chk("S1 length balance under the three other window rules", "0.12-0.15", "%.2f-%.2f" % (min(_oth), max(_oth)))
chk("S1 length-balance conclusion (P > 0.05: coincidence)", True, LB["F1"] > 0.05 and LB["post_hoc_2_lineages"] > 0.05)
chk("S1 post-hoc correction range", "0.26-0.45", "%.2f-%.2f" % (LB["post_hoc_2_lineages"], LB["post_hoc_4_lineages"]))
print("GUARD_SUMMARY stage=check_values checked=%d fail=%d" % (n, fail))
sys.exit(1 if (fail or not n) else 0)
