#!/usr/bin/env python3
# @kind: tool  node ages from the kept TimeTree answers -> time-scaled tree52 (+ unit-length tree)
"""Rules (written in README.md before any run; not changed after seeing results):
 - node age = studies.adjusted_age of the first pair of that node that has data (precomputed_age only if adjusted_age
   is absent); precomputed_age and its interval are kept in the table.
 - a branch whose parent age <= child age (equality included) is set to 0.1 Myr; the analysis continues; every such
   branch is listed in age_reversals.tsv and in the GUARD_SUMMARY line (reversals=N).
 - for Theria, Mammalia, Delphinidae the age from the pre-specified 2nd pair is listed next to the 1st (not used).
 - real run: a node without an age is a failure and no time tree is written (the unit-length analysis still runs).
 - --dry: only 3 nodes are fetched. The other nodes get PLACEHOLDER ages (max age of the children + 10) so that the
   same code path runs; files are written under results/dry and say so. They are not results.
Outputs: tree52_timetree.nwk, tree52_unit.nwk, node_ages.tsv, age_reversals.tsv, timetree_raw/ (copies of the answers used)."""
import os, sys, json, shutil
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C

MIN_BRANCH = 0.1


def main():
    req = C.out("timetree_requests.tsv")
    if not os.path.exists(req):
        print("  FAIL %s missing (step 50 did not write it)" % req)
        sys.exit(C.guard_summary("60_timetree_ages", fail=1))
    first = {}; second = {}; tried = {}
    for i, ln in enumerate(open(req, encoding="utf-8")):
        if i == 0:
            continue
        f = ln.rstrip("\n").split("\t")
        node, pset, a, b, ta, tb, st = f[:7]
        if pset == "1":
            tried[node] = tried.get(node, 0) + 1
        if st in ("cached", "fetched"):
            d = first if pset == "1" else second
            if node not in d:
                d[node] = (a, b, ta, tb, tried.get(node, 1))
    t = C.read_tree52()
    internal = [n for n in C.walk(t) if not n.is_leaf]
    age = {}; info = {}; fail = 0; run = 0

    def load(ta, tb):
        p = C.cache("timetree", "%s_%s.json" % (ta, tb))
        st = json.load(open(p))["studies"]
        shutil.copyfile(p, C.out("timetree_raw", os.path.basename(p)))
        return st

    for n in internal:
        if n.name in first:
            a, b, ta, tb, ntry = first[n.name]
            st = load(ta, tb)
            v = st.get("adjusted_age"); src = "adjusted_age"
            if v is None:
                v = st.get("precomputed_age"); src = "precomputed_age"
            age[n.name] = float(v)
            info[n.name] = [a, b, ta, tb, src, st.get("adjusted_age"), st.get("precomputed_age"),
                            st.get("precomputed_ci_low"), st.get("precomputed_ci_high"), ntry]
            run += 1
    missing = [n.name for n in internal if n.name not in age]
    placeholder = set()
    if missing and C.DRY:
        for n in reversed(list(C.walk(t))):          # children before parents
            if not n.is_leaf and n.name not in age:
                age[n.name] = max([0.0] + [age.get(c.name, 0.0) for c in n.children if not c.is_leaf]) + 10.0
                placeholder.add(n.name)
        print("  DRY: %d nodes have PLACEHOLDER ages (not fetched in --dry): not results" % len(placeholder))
    elif missing:
        fail += len(missing)
        print("  FAIL %d node(s) without an age: %s" % (len(missing), ", ".join(missing)))

    with open(C.out("node_ages.tsv"), "w", encoding="utf-8") as w:
        w.write("node\tn_leaves\tage_used_Myr\tsource\tleaf_a\tleaf_b\ttaxid_a\ttaxid_b\tadjusted_age\tprecomputed_age\t"
                "ci_low\tci_high\tpairs_tried\tsubstituted_pair\tpair2_leaf_a\tpair2_leaf_b\tpair2_adjusted_age\tpair2_differs\n")
        ndiff = 0
        for n in internal:
            nl = len(n.leaves())
            if n.name in info:
                a, b, ta, tb, src, adj, pre, lo, hi, ntry = info[n.name]
                p2 = ["", "", "", ""]
                if n.name in second:
                    a2, b2, ta2, tb2, _ = second[n.name]
                    v2 = load(ta2, tb2).get("adjusted_age")
                    differs = (v2 is None) or abs(float(v2) - age[n.name]) > 1e-6
                    ndiff += differs
                    p2 = [a2, b2, str(v2), "yes" if differs else "no"]
                w.write("\t".join([n.name, str(nl), "%.5f" % age[n.name], src, a, b, ta, tb, str(adj), str(pre), str(lo), str(hi),
                                   str(ntry), "yes" if ntry > 1 else "no"] + p2) + "\n")
            elif n.name in placeholder:
                w.write("\t".join([n.name, str(nl), "%.5f" % age[n.name], "DRY_PLACEHOLDER"] + [""] * 14) + "\n")
            else:
                w.write("\t".join([n.name, str(nl), "NA", "MISSING"] + [""] * 14) + "\n")

    # unit-length tree (always)
    for n in C.walk(t):
        n.length = 1.0
    open(C.out("tree52_unit.nwk"), "w").write(C.to_newick(t) + ";\n")

    nrev = 0
    if not (missing and not C.DRY):
        rev = []
        for n in C.walk(t):
            if n.parent is None:
                n.length = None; continue
            pa = age[n.parent.name]; ca = 0.0 if n.is_leaf else age[n.name]
            d = pa - ca
            if d <= 0:
                rev.append([n.parent.name, "%.5f" % pa, n.name, "%.5f" % ca, "%.5f" % d, "%.1f" % MIN_BRANCH]); d = MIN_BRANCH
            n.length = d
        nrev = len(rev)
        with open(C.out("age_reversals.tsv"), "w") as w:
            w.write("parent\tparent_age\tchild\tchild_age\tparent_minus_child\tbranch_length_used\n")
            for r in rev:
                w.write("\t".join(r) + "\n")
        open(C.out("tree52_timetree.nwk"), "w").write(C.to_newick(t) + ";\n")
        for r in rev:
            print("  reversal: %s (%s) <= %s (%s) -> branch set to %s Myr" % (r[0], r[1], r[2], r[3], r[5]))
        print("  wrote tree52_timetree.nwk (%d nodes with TimeTree ages, %d placeholder, %d branches set to %.1f Myr)"
              % (len(info), len(placeholder), nrev, MIN_BRANCH))
    else:
        for p in ("tree52_timetree.nwk",):
            if os.path.exists(C.out(p)):
                os.remove(C.out(p))
    for k in C.SECOND_PAIR_NODES:
        if k in info and k in second:
            print("  2nd pair %s: 1st=%s  2nd=%s" % (k, age[k], load(second[k][2], second[k][3]).get("adjusted_age")))
    sys.exit(C.guard_summary("60_timetree_ages", run=run, na=len(placeholder), fail=fail,
                             extra="reversals=%d pair2_differs=%d placeholder=%d" % (nrev, ndiff, len(placeholder))))


if __name__ == "__main__":
    main()
