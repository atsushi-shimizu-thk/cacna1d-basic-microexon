#!/usr/bin/env python3
# @kind: tool  Table S1: are the 6 sequence records found on 2026-11-19 part of the listed assemblies?
"""For 5 assemblies of Table S1 (anole, pigeon, chicken, Brandt's bat, harbour seal) fetch the sequence report
(`datasets summary genome accession <GCF> --report sequence --as-json-lines`), keep the raw answer, and check whether
the record(s) that carried the microexon in cacna1d_route_verify8 (2026-11-19) are in that assembly.
A record that is NOT in the listed assembly is a finding (column in_listed_assembly = no), not a failure of this step;
for such a record the other RefSeq assemblies of the species are listed and searched (at most 3).
The accession is searched as a quoted string in the raw answer, so the check does not depend on the JSON field names.
--dry: the chicken assembly only (same path; it has 2 records, so the "not in the listed assembly" branch is
exercised if one of them belongs to another assembly)."""
import os, sys, json, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C, ncbi

TARGETS = [  # species, assembly in Table S1, record(s) found 2026-11-19 (route_verify8_results/verify8.tsv)
    ("Anolis carolinensis", "GCF_035594765.1", ["NC_085842.1"]),
    ("Columba livia", "GCF_036013475.1", ["NC_088611.1"]),
    ("Gallus gallus", "GCF_016699485.2", ["NC_052543.1", "NC_052584.1"]),
    ("Myotis brandtii", "GCF_000412655.1", ["NW_005362116.1"]),
    ("Phoca vitulina", "GCF_004348235.1", ["NW_022589716.1"]),
]


def report(acc):
    """Returns (path or None, status). Cached raw answers are reused (never fetched twice)."""
    raw = C.cache("seqreport", acc + ".jsonl")
    if os.path.exists(raw) and os.path.getsize(raw) > 0:
        return raw, "cached"
    ok, msg = ncbi.datasets(["summary", "genome", "accession", acc, "--report", "sequence", "--as-json-lines"], raw)
    return (raw, "fetched") if ok else (None, "fetch_fail: " + msg)


def has(raw, rec):
    needle = '"%s"' % rec; n = 0; lines = 0
    with open(raw, errors="replace") as fh:
        for ln in fh:
            lines += 1
            if needle in ln:
                n += 1
    return n, lines


def other_assemblies(species, listed):
    raw = C.cache("seqreport", "assemblies_%s.jsonl" % species.replace(" ", "_"))
    if not (os.path.exists(raw) and os.path.getsize(raw) > 0):
        ok, msg = ncbi.datasets(["summary", "genome", "taxon", species, "--assembly-source", "RefSeq", "--as-json-lines"], raw)
        if not ok:
            return None, msg
    accs = []
    for m in re.finditer(r'"(GCF_\d+\.\d+)"', open(raw, errors="replace").read()):
        if m.group(1) != listed and m.group(1) not in accs:
            accs.append(m.group(1))
    return accs, "ok"


def main():
    targets = [t for t in TARGETS if t[0] == "Gallus gallus"] if C.DRY else TARGETS
    run = skip = fail = 0; rows = []; absent = 0
    for sp, acc, recs in targets:
        raw, st = report(acc)
        if raw is None:
            fail += 1; print("  FAIL %s %s: %s" % (sp, acc, st))
            for r in recs:
                rows.append([sp, acc, r, "not_checked", "", st, ""])
            continue
        run += st == "fetched"; skip += st == "cached"
        for r in recs:
            n, lines = has(raw, r)
            if n:
                rows.append([sp, acc, r, "yes", str(lines), st, ""]); print("  yes  %s %s contains %s (%d sequence lines)" % (sp, acc, r, lines))
                continue
            absent += 1; found = ""
            others, msg = other_assemblies(sp, acc)
            if others is None:
                fail += 1; found = "lookup_fail: " + msg
            else:
                for o in others[:3]:
                    raw2, st2 = report(o)
                    if raw2 is None:
                        fail += 1; found = "lookup_fail: " + st2; break
                    if has(raw2, r)[0]:
                        found = o; break
                if not found:
                    found = "not in: " + ",".join(others[:3]) if others else "no other RefSeq assembly listed"
            rows.append([sp, acc, r, "no", str(lines), st, found]); print("  NO   %s %s does not contain %s -> %s" % (sp, acc, r, found))
    with open(C.out("accession_map.tsv"), "w") as w:
        w.write("species\tassembly_in_Table_S1\trecord_found_20261119\tin_listed_assembly\tn_sequence_lines_in_report\tsource\tassembly_that_contains_it\n")
        for r in rows:
            w.write("\t".join(r) + "\n")
    sys.exit(C.guard_summary("15_accession_map", run=run, skip=skip, fail=fail,
                             extra="records=%d not_in_listed_assembly=%d" % (len(rows), absent)))


if __name__ == "__main__":
    main()
