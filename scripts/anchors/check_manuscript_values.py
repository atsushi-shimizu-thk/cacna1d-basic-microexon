#!/usr/bin/env python3
# @kind: hook
# -*- coding: utf-8 -*-
"""Check the anchors-area outputs against the numbers printed in main text section 5.5.

Two value sets are computed:
  recomputed - only what this repository recomputed from the shipped slices;
  filled     - the same, with the stored 2026-09-04 record substituted for any taxon whose
               slice is PENDING (see compare_reference.py). With no pending taxon the two
               sets are the same thing.
The manuscript values are required of the filled set; the recomputed set is reported next
to it. If MANUSCRIPT_MD points to the manuscript markdown, every quoted phrase is also
looked up in it. Writes results/anchors/manuscript_check.json; exits non-zero on mismatch.
"""
import json, os, re, statistics, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import DATA, RESULTS
import summarize_audit

REF = os.path.join(DATA, "reference")
MUROIDEA = ["Cricetulus griseus", "Mesocricetus auratus", "Mus musculus", "Peromyscus leucopus", "Rattus norvegicus"]
DASYURIDS = ["Sarcophilus harrisii", "Sminthopsis crassicaudata"]
TELEOSTS4 = ["Electrophorus electricus", "Ictalurus punctatus", "Oncorhynchus mykiss", "Paramormyrops kingsleyae"]


def corefree_values(rows, summ=None):
    nw = [r["n_windows"] for r in rows]; nc = [r["n_core_windows"] for r in rows]
    zero = sorted(r["species"] for r in rows if r["n_core_windows"] == 0)
    v = dict(n_species=len(rows), total_windows=sum(nw), mean=round(sum(nw) / len(rows), 1) if rows else 0,
             range=[min(nw), max(nw)] if rows else [], one_core=sum(1 for x in nc if x == 1),
             zero_core=len(zero), zero_core_taxa=zero, max_core=max(nc) if nc else None,
             zero_core_groups=[sum(1 for s in zero if s in MUROIDEA), sum(1 for s in zero if s in DASYURIDS),
                               sum(1 for s in zero if s in TELEOSTS4), sum(1 for s in zero if s not in MUROIDEA + DASYURIDS + TELEOSTS4)],
             anchor_old_hits=sum(1 for r in rows if r["anchor_old"]), anchor_new_hits=sum(1 for r in rows if r["anchor_new"]),
             anchor_new_only=[r["species"] for r in rows if r["anchor_new"] and not r["anchor_old"]])
    return v


def audit_values(parts, loc):
    _, s = summarize_audit.build(parts, loc)
    return dict(n_audited_ok=s["n_audited_ok"], not_read=[x[0] for x in s["not_read"]],
                interval_mismatches=len(s["interval_mismatches"]), n_taxa_with_t7_record=s["n_taxa_with_t7_record"],
                n_loci_with_t7_record=s["n_loci_with_t7_record"], H=s["species_call_types"]["H"],
                H_taxa=s["species_call_H_taxa"], inner=s["with_inner_anchor"], n_inner=s["n_with_inner_anchor"],
                remaining=s["n_locate"] - s["n_with_inner_anchor"],
                cassette_upstream=s["all_cassettes_upstream_of_inner_anchor"])


def main():
    eq = json.load(open(os.path.join(RESULTS, "equivalence.json")))
    pending = set(eq["pending_taxa"])
    parts = summarize_audit.load_dir("audit_parts"); loc = summarize_audit.load_dir("audit_locate")
    refp = json.load(open(os.path.join(REF, "audit_parts_20260904.json")))
    refl = json.load(open(os.path.join(REF, "audit_locate_20260904.json")))
    parts_f = sorted([p for p in parts if p["label"] not in pending] + [refp[l] for l in pending], key=lambda r: r["label"])
    loc_f = sorted(loc + [refl[l] for l in pending if l in refl], key=lambda r: r["label"])
    cj = json.load(open(os.path.join(RESULTS, "50_corefree.json")))
    rj = json.load(open(os.path.join(REF, "50_corefree_20260904.json")))
    rows = cj["rows"]
    rows_f = sorted(rows + [r for r in rj["rows"] if r["species"].replace(" ", "_") in pending],
                    key=lambda r: r["species"].replace(" ", "_"))
    # consistency: recomputed row values must agree with the script's own summary
    c_rec = corefree_values(rows)
    assert c_rec["total_windows"] == cj["total_windows"] and c_rec["one_core"] == cj["species_with_exactly_one_core_window"]
    assert c_rec["mean"] == cj["mean_windows_per_species"] and c_rec["anchor_new_hits"] == cj["anchor_new_hits"]
    V = {"recomputed": dict(audit=audit_values(parts, loc), corefree=c_rec),
         "filled": dict(audit=audit_values(parts_f, loc_f), corefree=corefree_values(rows_f))}
    items = [
     ("5.5", "A local audit of the 42 taxa", "audit", lambda a: a["n_audited_ok"], 42),
     ("5.5", "recovered the recorded interval length in every case", "audit", lambda a: a["interval_mismatches"], 0),
     ("5.5", "beginning with histidine rather than glycine in 8 of them", "audit", lambda a: a["H"], 8),
     ("5.5", "in 2 of those (*Danio rerio*, *Oncorhynchus mykiss*)", "audit", lambda a: a["inner"], ["Danio_rerio", "Oncorhynchus_mykiss"]),
     ("5.5", "downstream of the detected cassette", "audit", lambda a: a["cassette_upstream"], True),
     ("5.5", "in the remaining 6 no second anchor-like exon", "audit", lambda a: a["remaining"], 6),
     ("5.5", "across 42 taxa", "corefree", lambda c: c["n_species"], 42),
     ("5.5", "this returns 1,013 windows", "corefree", lambda c: c["total_windows"], 1013),
     ("5.5", "mean 24.1 per taxon", "corefree", lambda c: c["mean"], 24.1),
     ("5.5", "range 1–75", "corefree", lambda c: c["range"], [1, 75]),
     ("5.5", "is one in 31 taxa", "corefree", lambda c: c["one_core"], 31),
     ("5.5", "zero in the remaining 11", "corefree", lambda c: c["zero_core"], 11),
     ("5.5", "the five Muroidea, the two dasyurids, and four teleosts", "corefree", lambda c: c["zero_core_groups"], [5, 2, 4, 0]),
     ("5.5", "(*Electrophorus*, *Ictalurus*, *Oncorhynchus*, *Paramormyrops*)", "corefree",
      lambda c: [s for s in c["zero_core_taxa"] if s in TELEOSTS4], TELEOSTS4),
     ("5.5", "No taxon yields two core-satisfying windows", "corefree", lambda c: c["max_core"] <= 1, True),
     ("5.5", "admits no additional core-satisfying window in any taxon", "corefree",
      lambda c: (c["anchor_new_only"], c["anchor_old_hits"] == c["anchor_new_hits"]), ([], True)),
    ]
    ms = None
    mp = os.environ.get("MANUSCRIPT_MD")
    if mp and os.path.exists(mp):
        ms = re.sub(r"\s+", " ", open(mp, encoding="utf-8").read())
    out = []; fail = 0
    for sec, phrase, kind, fn, exp in items:
        vf = fn(V["filled"][kind]); vr = fn(V["recomputed"][kind])
        vr = list(vr) if isinstance(vr, tuple) else vr
        vf = list(vf) if isinstance(vf, tuple) else vf; exp2 = list(exp) if isinstance(exp, tuple) else exp
        ok = (vf == exp2)
        inms = None if ms is None else (phrase in ms)
        if not ok or inms is False: fail += 1
        out.append(dict(section=sec, text=phrase, expected=exp2, value=vf, value_recomputed_only=vr,
                        match=ok, phrase_found_in_manuscript=inms))
        print("  %-4s %-62s expected %-28s got %-28s %s%s" % (sec, phrase[:62], json.dumps(exp2)[:28], json.dumps(vf)[:28],
              "OK" if ok else "MISMATCH", "" if inms is None else (" text-found" if inms else " TEXT-NOT-FOUND")))
        if pending and vr != vf:
            print("       without pending taxa (recomputed only): %s" % json.dumps(vr))
    notes = dict(
        taxa_compared_with_T7_record=V["filled"]["audit"]["n_taxa_with_t7_record"],
        loci_compared_with_T7_record=V["filled"]["audit"]["n_loci_with_t7_record"],
        not_audited=V["filled"]["audit"]["not_read"],
        widening_check_scope="exon C start of the representative locus of each taxon (anchor pattern match), not windows")
    json.dump(dict(pending_taxa=sorted(pending), items=out, notes=notes, values=V),
              open(os.path.join(RESULTS, "manuscript_check.json"), "w"), indent=1)
    if pending: print("  PENDING taxa (stored 2026-09-04 records used in 'filled'):", ", ".join(sorted(pending)))
    print("GUARD_SUMMARY stage=check_manuscript items=%d fail=%d pending=%d manuscript_text=%s"
          % (len(items), fail, len(pending), "checked" if ms else "not given"))
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
