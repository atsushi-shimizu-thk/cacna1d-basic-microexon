#!/usr/bin/env python3
# @kind: tool  decision table: Sankoff MPR set vs ML marginal state at the 10 report nodes (rule fixed before the run)
"""Rule (fixed 2026-11-19, before the run; docs/rerun.md):
  agree     = the ML state with the highest marginal P is in the Sankoff MPR set and P >= 0.70 on the time tree
  ambiguous = it is in the MPR set but P < 0.70
  disagree  = another state has the highest P
Sankoff sets are read from inputs/sankoff52.json (not retyped): position 5 from pos5.key_nodes (residues mapped to
K / notK; a node not listed there is K when it lies outside Theria and internal_nodes_outside_Theria_all_K is true);
net charge from net.ordered.all_internal_nodes.
Coding A main model = the one of ER / ARD with the lower AICc on the time tree; the other is written next to it."""
import os, sys, csv, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C

THRESH = 0.70
LET2NET = {v: k for k, v in C.NET_CODE.items()}


def main():
    mkdir = C.out("mk", "x")[:-2]
    try:
        fits = list(csv.DictReader(open(os.path.join(mkdir, "mk_fits.tsv")), delimiter="\t"))
        marg = {}
        for r in csv.DictReader(open(os.path.join(mkdir, "mk_marginals.tsv")), delimiter="\t"):
            marg.setdefault((r["tree"], r["coding"], r["model"], r["node"]), {})[r["state"]] = float(r["prob"])
    except Exception as e:      # noqa: BLE001
        print("  FAIL step 70 output missing or unreadable: %r" % e)
        sys.exit(C.guard_summary("80_decision", fail=1))
    sk = json.load(open(os.path.join(C.INPUTS, "sankoff52.json")))
    t = C.read_tree52()
    theria = [n for n in C.walk(t) if n.name == "Theria"][0]
    in_theria = {n.name for n in C.walk(theria)}
    have_time = any(f["tree"] == "time" for f in fits)
    base = "time" if have_time else "unit"
    aicc = {(f["tree"], f["coding"], f["model"]): float(f["AICc"]) for f in fits}
    try:
        mainA = "ER" if aicc[(base, "A", "ER")] <= aicc[(base, "A", "ARD")] else "ARD"
    except KeyError:
        print("  FAIL coding A fits missing on the %s tree" % base); sys.exit(C.guard_summary("80_decision", fail=1))
    otherA = "ARD" if mainA == "ER" else "ER"
    print("  coding A main model on the %s tree: %s (AICc ER=%.3f ARD=%.3f)" % (base, mainA, aicc[(base, "A", "ER")], aicc[(base, "A", "ARD")]))

    def sankoff_set(node, coding):
        if coding == "A":
            kn = sk["pos5"]["key_nodes"]
            if node in kn:
                res = kn[node]; src = "pos5.key_nodes"
            elif node not in in_theria and sk["pos5"].get("internal_nodes_outside_Theria_all_K"):
                res = ["K"]; src = "all-K flag (outside Theria)"
            else:
                return None, "not in sankoff52.json"
            s = set("K" if x == "K" else "notK" for x in res)
            return sorted(s), "%s: {%s}" % (src, ",".join(res))
        v = sk["net"]["ordered"]["all_internal_nodes"].get(node)
        if v is None:
            return None, "not in sankoff52.json"
        return sorted(C.NET_CODE[x] for x in v), "net.ordered: {%s}" % ",".join("%+d" % x if x else "0" for x in v)

    def show(coding, state):
        return state if coding == "A" else ("%+d" % LET2NET[state] if LET2NET[state] else "0")

    rows = []; ok = 0; fail = 0; counts = {"agree": 0, "ambiguous": 0, "disagree": 0, "no_time_tree": 0}
    for coding, model in (("A", mainA), ("B", "ORD")):
        for node in C.REPORT_NODES:
            sset, src = sankoff_set(node, coding)
            pt = marg.get(("time", coding, model, node)); pu = marg.get(("unit", coding, model, node))
            if sset is None or pu is None or (have_time and pt is None):
                fail += 1; print("  FAIL %s coding %s: %s" % (node, coding, src if sset is None else "marginals missing")); continue
            bu = max(pu, key=lambda s: pu[s])
            if pt is not None:
                bt = max(pt, key=lambda s: pt[s]); p = pt[bt]
                verdict = "disagree" if bt not in sset else ("agree" if p >= THRESH else "ambiguous")
            else:
                bt = None; p = float("nan"); verdict = "no_time_tree"
            counts[verdict] += 1
            other = ""
            if coding == "A":
                po = marg.get((base, "A", otherA, node))
                if po:
                    bo = max(po, key=lambda s: po[s]); other = "%s: %s P=%.3f" % (otherA, bo, po[bo])
            rows.append([node, "A (position 5: K / notK)" if coding == "A" else "B (net charge, ordered)", model,
                         "{" + ",".join(show(coding, s) for s in sset) + "}", src,
                         show(coding, bt) if bt else "NA", "%.4f" % p if bt else "NA",
                         show(coding, bu), "%.4f" % pu[bu], ("%.4f" % pu[bt]) if bt else "NA",
                         "; ".join("%s=%.3f" % (show(coding, s), pt[s]) for s in sorted(pt)) if pt else "NA",
                         other, verdict])
            ok += 1
    if not have_time and not C.DRY:
        fail += 1; print("  FAIL no time tree: the rule cannot be applied (unit-length values are written)")
    head = ["node", "coding", "model", "Sankoff MPR set", "source of the set", "ML state (time tree)", "P (time tree)",
            "ML state (unit lengths)", "P (unit lengths)", "P of the time-tree state on unit lengths",
            "all marginal P (time tree)", "other model (coding A)", "verdict"]
    with open(C.out("decision_table.tsv"), "w") as w:
        w.write("\t".join(head) + "\n")
        for r in rows:
            w.write("\t".join(r) + "\n")
    with open(C.out("decision_table.md"), "w") as w:
        w.write("# Decision table (%s)\n\n" % ("DRY: placeholder node ages, NOT results" if C.DRY else "real run"))
        w.write("Rule: agree = ML state in the Sankoff set and P >= %.2f on the time tree; ambiguous = in the set, P < %.2f; "
                "disagree = another state has the highest P.\n\n" % (THRESH, THRESH))
        w.write("| " + " | ".join(head) + " |\n|" + "---|" * len(head) + "\n")
        for r in rows:
            w.write("| " + " | ".join(r) + " |\n")
    for r in rows:
        print("  %-13s %-1s set=%-8s ML(time)=%-5s P=%-6s ML(unit)=%-5s P=%-6s -> %s" % (r[0], r[1][0], r[3], r[5], r[6], r[7], r[8], r[12]))
    sys.exit(C.guard_summary("80_decision", run=ok, fail=fail,
                             extra="agree=%d ambiguous=%d disagree=%d no_time_tree=%d mainA=%s" %
                             (counts["agree"], counts["ambiguous"], counts["disagree"], counts["no_time_tree"], mainA)))


if __name__ == "__main__":
    main()
