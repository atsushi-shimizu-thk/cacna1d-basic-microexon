#!/usr/bin/env python3
# @kind: tool
"""Table 2: per-tissue detection of the cassette junctions in GTEx, rebuilt from primary data
(the human detector output + the GTEx sample table).

Fixed defect of an earlier report step: it counted `samples_raw` (the upstream-junction sample
list CONCATENATED with the downstream-junction sample list) entry by entry, so a sample seen at
both junctions was counted twice. The numerator was then "junction x sample occurrences"
(GTEx: 48 = 26 + 22) while the denominator was samples per tissue. Here the numerator is the
number of DISTINCT samples, which is the definition in the main text (fraction of samples in
which at least one of the two junctions is seen).

Output = JSON on stdout (the text and figures take numbers only from it). --selftest runs
five consistency checks.

Repo changes versus the original (logic unchanged): input paths are repo-relative
(env JX_DETECT_JSON, JX_SAMPLES_TSV override), the sample table may be gzipped, and messages
are in English.
"""
import json, csv, os, sys, collections, argparse, gzip

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import jxlib
DETECT = os.environ.get("JX_DETECT_JSON", os.path.join(jxlib.FULL, "human_detect.json"))
SAMPLES = os.environ.get("JX_SAMPLES_TSV", os.path.join(jxlib.DATA, "samples_gtexv2.tsv.gz"))
EXON = (53754915, 53754944)

def parse_samples(raw):
    """',id:cov,id:cov...' -> [(id,cov)]. The two lists are concatenated, so duplicates occur."""
    out = []
    for e in (raw or "").split(","):
        if not e: continue
        i, _, c = e.partition(":")
        if i.isdigit(): out.append((i, int(c or 0)))
    return out

def _open(path):
    if path.endswith(".gz"): return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")

def load(detect_path=None, samples_path=None):
    d = json.load(open(detect_path or DETECT, encoding="utf-8"))
    hit = [h for h in d["hits"]
           if h["compilation"] == "gtexv2" and h["exon_start"] == EXON[0] and h["exon_end"] == EXON[1]]
    if len(hit) != 1:
        raise SystemExit(f"FAIL target cassette hit count is {len(hit)} (not 1)")
    tis = {}
    with _open(samples_path or SAMPLES) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tis[row["rail_id"]] = row.get("SMTSD") or row.get("SMTS") or "unknown"
    return hit[0], tis

def build(hit, tis):
    ent = parse_samples(hit["samples_raw"])
    ids = [i for i, _ in ent]
    c = collections.Counter(ids)
    distinct = sorted(set(ids))
    both = sorted(i for i, n in c.items() if n > 1)
    denom = collections.Counter(tis.values())
    num = collections.Counter(tis.get(i, "unknown") for i in distinct)
    rows = []
    for t, n in sorted(num.items(), key=lambda kv: (-kv[1] / max(1, denom.get(kv[0], 1)), kv[0])):
        rows.append({"tissue": t, "positive": n, "total": denom.get(t, 0),
                     "rate_pct": round(100.0 * n / max(1, denom.get(t, 1)), 2)})
    return {
        "exon": f"chr3:{EXON[0]}-{EXON[1]}",
        "compilation": "gtexv2",
        "junction1_samples": len(ent) - c.__len__() + len([i for i in c if c[i] == 1]) if False else None,
        "occurrences_both_junctions": len(ent),      # numerator of the old table (occurrences)
        "samples_distinct": len(distinct),           # numerator of the new table
        "samples_both_junctions": len(both),
        "samples_min_over_junctions": hit["samples"],   # conservative detector value (headline in the text)
        "reads_min_over_junctions": hit["coverage"],
        "n_tissues": len(num),
        "max_rate_pct": max(r["rate_pct"] for r in rows),
        "max_tissue": max(rows, key=lambda r: r["rate_pct"])["tissue"],
        "rows": rows,
    }

def selftest():
    hit, tis = load()
    fails = []
    # 1) occurrences > distinct samples (the old double count is reproduced)
    r = build(hit, tis)
    if r["occurrences_both_junctions"] <= r["samples_distinct"]:
        fails.append("occurrences <= distinct samples: the double count is not reproduced (premise broken)")
    # 2) after removing duplicates artificially, occurrences == distinct
    h2 = dict(hit); ent = parse_samples(hit["samples_raw"])
    seen = set(); uniq = []
    for i, c in ent:
        if i in seen: continue
        seen.add(i); uniq.append(f"{i}:{c}")
    h2["samples_raw"] = "," + ",".join(uniq)
    r2 = build(h2, tis)
    if r2["occurrences_both_junctions"] != r2["samples_distinct"]:
        fails.append("de-duplicated input still gives occurrences != distinct (counting broken)")
    if r2["samples_both_junctions"] != 0:
        fails.append("de-duplicated input does not give 0 samples at both junctions")
    # 3) numerator never exceeds denominator
    for row in r["rows"]:
        if row["positive"] > row["total"]:
            fails.append(f"{row['tissue']}: numerator {row['positive']} > denominator {row['total']}")
    # 4) no sample without a tissue
    if any(row["tissue"] == "unknown" for row in r["rows"]):
        fails.append("some samples have no tissue")
    # 5) per-tissue sum equals the number of distinct samples
    if sum(row["positive"] for row in r["rows"]) != r["samples_distinct"]:
        fails.append("per-tissue sum differs from the number of distinct samples")
    print(f"GUARD_SUMMARY stage=t6_tissue_selftest checks=5 fail={len(fails)}")
    for f in fails: print("FAIL", f, file=sys.stderr)
    sys.exit(1 if fails else 0)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: selftest()
    hit, tis = load()
    r = build(hit, tis)
    r.pop("junction1_samples", None)
    print(json.dumps(r, ensure_ascii=False, indent=1))
