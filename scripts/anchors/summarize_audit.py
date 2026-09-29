#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
"""Summarize the local audit and compare every locus with the interval length recorded by
the T7 bracket scan (manuscript section 5.5).

Port of T7 `_audit/summarize_audit.py`. The counting is unchanged; the report is written in
English (results/anchors/audit_summary.md) and the numbers also go to
results/anchors/audit_summary.json. Reads results/anchors/audit_parts/, audit_locate/ and
data/anchors/t7_cassette_calls.tsv.
"""
import collections, glob, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anchorlib import DATA, RESULTS


def load_dir(sub):
    return [json.load(open(p, encoding="utf-8")) for p in sorted(glob.glob(os.path.join(RESULTS, sub, "*.json")))]


def build(parts, loc):
    """parts: audit records sorted by label; loc: locate records sorted by label.
    Returns (report lines, summary dict)."""
    rec = collections.defaultdict(dict)
    for ln in open(os.path.join(DATA, "t7_cassette_calls.tsv"), encoding="utf-8").read().splitlines()[1:]:
        f = ln.split("\t")
        if not f or len(f) < 8: continue
        sp = f[0]
        if "[locus" in sp:
            base = sp.split(" [locus")[0]; k = int(sp.split("locus")[1].strip().rstrip("]"))
            rec[base.replace(" ", "_")][k] = {"state": f[1], "intron": f[5], "cassette": f[6]}
        else:
            rec[sp.replace(" ", "_")]["species"] = {"state": f[1], "intron": f[5], "cassette": f[6]}

    rows = []; mism = []; types = collections.Counter(); notread = []
    for r in parts:
        lab = r["label"]
        if r["status"] != "ok":
            notread.append((lab, r["status"])); continue
        for i, L in enumerate(r["loci"], 1):
            t7 = rec.get(lab, {}).get(i)
            agree = (t7 is not None and str(L["interval_nt"]) == str(t7["intron"]))
            rows.append((lab, i, L["type"], L["exonC_aa8"], L["interval_nt"],
                         (t7["intron"] if t7 else "-"), (t7["state"] if t7 else "-"),
                         "match" if agree else ("-" if t7 is None else "MISMATCH")))
            if t7 is not None and not agree: mism.append(rows[-1])
        types[r["loci"][0]["type"]] += 1

    # type of the locus used for the species call (= the locus whose interval equals the species row)
    species_type = {}
    for r in parts:
        if r["status"] != "ok": continue
        sp = rec.get(r["label"], {}).get("species")
        if not sp: continue
        hit = [L for L in r["loci"] if str(L["interval_nt"]) == str(sp["intron"])]
        if hit: species_type[r["label"]] = (hit[0]["type"], hit[0]["exonC_aa8"], sp["state"], sp["cassette"])
    gg = [k for k, v in species_type.items() if v[0] == "G"]; hh = [k for k, v in species_type.items() if v[0] == "H"]

    out = []; A = out.append
    A("# Local audit - which exon did the downstream anchor land on")
    A("")
    A("Re-read from the miniprot GFFs and the genome slices by `audit_downstream_anchor.py`. Calls, null tests and")
    A("cassette sequences are not recomputed; this only re-reads and lists.")
    A("")
    A("## 1. Result")
    A("")
    A("- taxa audited **%d** / not read **%d** (section 4)" % (len(parts) - len(notread), len(notread)))
    A("- downstream-anchor type of the first locus: " + " / ".join("**%s-type %d**" % (k, v) for k, v in types.most_common()))
    A("- **comparison with the interval length recorded by T7: %d mismatches** (%s)" % (len(mism), "all match" if not mism else "see table"))
    A("")
    A("**Downstream anchor of the locus used for the species call** = G-type **%d** / H-type **%d**" % (len(gg), len(hh)))
    if hh:
        A("")
        A("**Taxa whose species-call locus has an H-type anchor (the A-C interval contains the G-type exon: the search range widens, never narrows)**")
        A("")
        A("| taxon | downstream anchor (8 aa) | T7 call | cassette |")
        A("| :-- | :-- | :-- | :-- |")
        for k in sorted(hh):
            t = species_type[k]; A("| *%s* | `%s` | %s | %s |" % (k.replace("_", " "), t[1], t[2], t[3] or "-"))
    A("")
    A("### Where the cassette lies in intervals with an H-type anchor (`locate_cassette.py`)")
    A("")
    A("| taxon | interval | cassette | offset from exon A end | other anchor-like exon in the interval | reading |")
    A("| :-- | --: | :-- | --: | :-- | :-- |")
    locrows = []
    for d in loc:
        inner = d["inner_anchor_like"]
        innertxt = ("none" if not inner else " / ".join("`%s` @%s" % (x["aa8"], format(x["offset"], ",")) for x in inner))
        if inner and d["cassette_offset"] >= 0:
            ok = all(d["cassette_offset"] < x["offset"] for x in inner)
            read = "cassette upstream of the inner anchor (microexon position)" if ok else "CASSETTE DOWNSTREAM OF THE INNER ANCHOR"
        else:
            ok = None
            read = "no other anchor in the interval"
        locrows.append(dict(label=d["label"], interval_nt=d["interval_nt"], cassette_aa=d["cassette_aa"],
                            cassette_offset=d["cassette_offset"], inner=[x["aa8"] + "@" + str(x["offset"]) for x in inner],
                            cassette_upstream_of_inner=ok))
        A("| *%s* | %s | %s | %s | %s | %s |" % (d["label"].replace("_", " "), format(d["interval_nt"], ","),
            d["cassette_aa"] or "-", format(d["cassette_offset"], ",") if d["cassette_offset"] >= 0 else "NOT FOUND",
            innertxt, read))
    with_inner = [d for d in locrows if d["inner"]]
    A("")
    A("## 2. All loci")
    A("")
    A("| taxon | locus | type | downstream anchor (8 aa) | audit interval | T7 record | T7 call | comparison |")
    A("| :-- | --: | :-- | :-- | --: | --: | :-- | :-- |")
    for r in rows:
        A("| *%s* | %d | %s | `%s` | %s | %s | %s | %s |" % (
            r[0].replace("_", " "), r[1], r[2], r[3] or "-", format(r[4], ","),
            (format(int(r[5]), ",") if str(r[5]).isdigit() else r[5]), r[6], r[7]))
    A("")
    A("## 3. How to read")
    A("")
    A("The downstream anchor is not searched with a regular expression: it is the exon on which miniprot placed human")
    A("query residue 1263 onward, so whether it is G- or H-type depends on which member resembles the query more in")
    A("that taxon. An H-type hit makes the A-C interval contain the G-type exon, i.e. the interval widens; the cassette")
    A("lies right below exon A, so widening cannot hide it (only narrowing could).")
    A("")
    A("## 4. Not read (\"cannot read\" is not \"absent\")")
    A("")
    if notread:
        A("| taxon | reason |")
        A("| :-- | :-- |")
        for lab, st in notread: A("| *%s* | %s |" % (lab.replace("_", " "), st))
    else:
        A("none.")
    summ = dict(n_parts=len(parts), n_audited_ok=len(parts) - len(notread), not_read=[list(x) for x in notread],
                first_locus_types=dict(sorted(types.items())), n_loci=len(rows),
                n_loci_with_t7_record=sum(1 for r in rows if r[5] != "-"),
                n_taxa_with_t7_record=len(set(r[0] for r in rows if r[5] != "-")),
                taxa_without_t7_record=sorted(set(r[0] for r in rows if r[5] == "-") - set(r[0] for r in rows if r[5] != "-")),
                interval_mismatches=[list(m) for m in mism],
                species_call_types={"G": len(gg), "H": len(hh)}, species_call_H_taxa=sorted(hh),
                locate=locrows, n_locate=len(locrows), n_with_inner_anchor=len(with_inner),
                with_inner_anchor=sorted(d["label"] for d in with_inner),
                all_cassettes_upstream_of_inner_anchor=all(d["cassette_upstream_of_inner"] for d in with_inner),
                loci=[list(r) for r in rows])
    return out, summ


def main():
    parts = load_dir("audit_parts"); loc = load_dir("audit_locate")
    out, summ = build(parts, loc)
    open(os.path.join(RESULTS, "audit_summary.md"), "w", encoding="utf-8").write("\n".join(out) + "\n")
    json.dump(summ, open(os.path.join(RESULTS, "audit_summary.json"), "w"), indent=1)
    types = summ["first_locus_types"]; hh = summ["species_call_H_taxa"]
    mism = summ["interval_mismatches"]; notread = summ["not_read"]; rows = summ["loci"]
    print("GUARD_SUMMARY stage=summarize taxa=%d loci=%d mismatch=%d notread=%d" % (len(parts), len(rows), len(mism), len(notread)))
    print("  first-locus types:", dict(types))
    print("  species-call loci: G=%d H=%d" % (summ["species_call_types"]["G"], len(hh)))
    print("  H-type:", ", ".join(sorted(hh)) or "none")
    for m in mism: print("  MISMATCH:", m)
    for lab, st in notread: print("  not read:", lab, st)
    return 1 if (mism or not parts) else 0


if __name__ == "__main__":
    sys.exit(main())
