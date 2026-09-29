#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Equivalence check: outputs recomputed from the slices vs the outputs stored by the
original runs of 2026-09-04 (data/anchors/reference/, translated as in docs/anchors.md).

Per taxon, a recomputed record must be identical to the stored one. A taxon whose slice is
not shipped yet (assembly not on disk when the repository was built) is reported PENDING,
not FAIL. When no taxon is pending, 50_corefree.tsv and 50_corefree.json must also be
byte-identical to the stored files.
Writes results/anchors/equivalence.json; exits non-zero on any FAIL.
"""
import filecmp, glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import DATA, RESULTS

REF = os.path.join(DATA, "reference")


def main():
    res = {"audit_parts": {}, "audit_locate": {}, "corefree_tsv_rows": {}, "corefree_json_rows": {}}
    fail = 0; pending = set()
    # audit parts
    ref = json.load(open(os.path.join(REF, "audit_parts_20260904.json")))
    got = {os.path.basename(p)[:-5]: json.load(open(p)) for p in glob.glob(os.path.join(RESULTS, "audit_parts", "*.json"))}
    for lab in sorted(set(ref) | set(got)):
        a, b = got.get(lab), ref.get(lab)
        if a == b: st = "identical"
        elif a is not None and b is not None and a.get("status", "").startswith("genome-not-resolved") and b.get("status") == "ok":
            st = "PENDING"; pending.add(lab)
        else: st = "FAIL"; fail += 1
        res["audit_parts"][lab] = st
    # locate
    ref = json.load(open(os.path.join(REF, "audit_locate_20260904.json")))
    got = {os.path.basename(p)[:-5]: json.load(open(p)) for p in glob.glob(os.path.join(RESULTS, "audit_locate", "*.json"))}
    for lab in sorted(set(ref) | set(got)):
        if got.get(lab) == ref.get(lab): st = "identical"
        elif lab not in got and lab in pending: st = "PENDING"
        else: st = "FAIL"; fail += 1
        res["audit_locate"][lab] = st
    # corefree rows
    rt = [l for l in open(os.path.join(REF, "50_corefree_20260904.tsv")).read().split("\n")[1:] if l]
    gt = [l for l in open(os.path.join(RESULTS, "50_corefree.tsv")).read().split("\n")[1:] if l]
    rtd = {l.split("\t")[0]: l for l in rt}; gtd = {l.split("\t")[0]: l for l in gt}
    for sp in sorted(set(rtd) | set(gtd)):
        if rtd.get(sp) == gtd.get(sp): st = "identical"
        elif gtd.get(sp, "").split("\t")[1:2] == ["NA"] and sp.replace(" ", "_") in pending: st = "PENDING"
        else: st = "FAIL"; fail += 1
        res["corefree_tsv_rows"][sp] = st
    rj = json.load(open(os.path.join(REF, "50_corefree_20260904.json")))
    gj = json.load(open(os.path.join(RESULTS, "50_corefree.json")))
    rjd = {r["species"]: r for r in rj["rows"]}; gjd = {r["species"]: r for r in gj["rows"]}
    for sp in sorted(set(rjd) | set(gjd)):
        if rjd.get(sp) == gjd.get(sp): st = "identical"
        elif sp not in gjd and sp.replace(" ", "_") in pending: st = "PENDING"
        else: st = "FAIL"; fail += 1
        res["corefree_json_rows"][sp] = st
    res["pending_taxa"] = sorted(pending)
    if not pending:
        for a, b in (("50_corefree.tsv", "50_corefree_20260904.tsv"), ("50_corefree.json", "50_corefree_20260904.json")):
            same = filecmp.cmp(os.path.join(RESULTS, a), os.path.join(REF, b), shallow=False)
            res["byte_identical_" + a] = same
            if not same: fail += 1
    else:
        res["byte_identical_50_corefree.tsv"] = "not applicable while taxa are pending"
    for k in ("audit_parts", "audit_locate", "corefree_tsv_rows", "corefree_json_rows"):
        v = list(res[k].values())
        print("  %-20s identical %d  pending %d  FAIL %d" % (k, v.count("identical"), v.count("PENDING"), v.count("FAIL")))
        for lab, st in sorted(res[k].items()):
            if st == "FAIL": print("    FAIL", lab)
    if pending: print("  PENDING (slice not shipped yet):", ", ".join(sorted(pending)))
    json.dump(res, open(os.path.join(RESULTS, "equivalence.json"), "w"), indent=1)
    n = sum(len(res[k]) for k in ("audit_parts", "audit_locate", "corefree_tsv_rows", "corefree_json_rows"))
    print("GUARD_SUMMARY stage=compare_reference items=%d pending=%d fail=%d" % (n, len(pending), fail))
    return 1 if (fail or n == 0) else 0


if __name__ == "__main__":
    sys.exit(main())
