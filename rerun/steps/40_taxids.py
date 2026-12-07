#!/usr/bin/env python3
# @kind: tool  NCBI Taxonomy IDs of the 52 taxa (needed for the TimeTree pairwise requests)
"""`datasets summary taxonomy taxon <name> ... --as-json-lines`, all names in one call; names that the batch call did
not resolve are asked one by one (20-40 s apart). The raw answers are kept. cache/taxids.tsv accumulates and is
never re-fetched. --dry: only the taxa needed for the 3 dry nodes (same path)."""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C, ncbi

TSV = C.cache("taxids.tsv")


def load():
    d = {}
    if os.path.exists(TSV):
        for ln in open(TSV, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0] != "species":
                d[f[0]] = (f[1], f[2])
    return d


def save(d):
    with open(TSV + ".part", "w", encoding="utf-8") as w:
        w.write("species\ttaxid\tncbi_scientific_name\n")
        for k in sorted(d):
            w.write("%s\t%s\t%s\n" % (k, d[k][0], d[k][1]))
    os.replace(TSV + ".part", TSV)


def parse(raw, wanted):
    """Schema-tolerant: a line is used when it carries a tax_id and a name/query equal to a wanted species."""
    got = {}
    low = {w.lower(): w for w in wanted}
    for ln in open(raw, encoding="utf-8", errors="replace"):
        ln = ln.strip()
        if not ln.startswith("{"):
            continue
        try:
            o = json.loads(ln)
        except ValueError:
            continue
        t = o.get("taxonomy", o) if isinstance(o, dict) else {}
        tid = t.get("tax_id", t.get("taxId"))
        csn = t.get("current_scientific_name", t.get("currentScientificName", {}))
        sci = (csn.get("name") if isinstance(csn, dict) else csn) or t.get("organism_name") or ""
        names = [sci] + list(o.get("query", []) or [])
        if tid is None:
            continue
        for n in names:
            if isinstance(n, str) and n.lower() in low:
                got[low[n.lower()]] = (str(tid), sci)
    return got


def main():
    rows = C.read_ledger(); order = {r["leaf"]: r["order_i"] for r in rows}
    species = [r["species"] for r in rows]
    if C.DRY:
        t = C.read_tree52(); need = []
        for n in C.walk(t):
            if n.name in C.DRY_NODES:
                for a, b in C.node_pairs(n, order, max_pairs=1):
                    need += [a.replace("_", " "), b.replace("_", " ")]
        species = [s for s in species if s in set(need)]
    alias = C.read_aliases()                       # ledger name -> (NCBI name, expected taxid)
    if not C.DRY:                                  # species used only as TimeTree substitutes (inputs/timetree_substitutes.tsv)
        for subs in C.read_substitutes().values():
            species += [x for x in subs if x not in species]
    q = lambda sp: alias.get(sp, (sp, ""))[0]      # the name NCBI is asked for
    have = load(); todo = [s for s in species if s not in have]
    run = 0; fail = 0; skip = len(species) - len(todo)

    def take(raw, names):
        got = parse(raw, [q(n) for n in names])
        for n in names:
            if q(n) in got:
                have[n] = got[q(n)]
        save(have)

    if todo:
        raw = C.cache("taxonomy_raw", "batch_%s_%d_%s.jsonl" % (C.MODE, len(todo), C.md5(os.path.join(C.INPUTS, "taxon_aliases.tsv"))[:6]))
        ok, msg = ncbi.datasets(["summary", "taxonomy", "taxon"] + [q(s) for s in todo] + ["--as-json-lines"], raw)
        if ok:
            take(raw, todo)
        else:
            print("  batch call failed (%s); asking one by one" % msg)
        for s in [x for x in todo if x not in have]:
            raw1 = C.cache("taxonomy_raw", "single_%s.jsonl" % q(s).replace(" ", "_"))
            ok, msg = ncbi.datasets(["summary", "taxonomy", "taxon", q(s), "--as-json-lines"], raw1)
            if ok:
                take(raw1, [s])
            if s not in have:
                open(C.cache("taxonomy_raw", "single_%s.error.txt" % q(s).replace(" ", "_")), "w").write(msg + "\n")
                print("  FAIL no taxid for %s (asked as %s) (%s)" % (s, q(s), msg if not ok else "answer kept in %s but not understood" % raw1))
        for s in todo:
            if s in have:
                run += 1
            else:
                fail += 1
    with open(C.out("taxids.tsv"), "w", encoding="utf-8") as w:
        w.write("species\ttaxid\tncbi_scientific_name\tname_differs\n")
        for s in species:
            if s in have:
                w.write("%s\t%s\t%s\t%s\n" % (s, have[s][0], have[s][1], "yes" if have[s][1] != s else "no"))
                print("  %s\t%s\t%s" % (s, have[s][0], have[s][1]))
    for s in species:                              # an alias must return the taxid written next to it
        want = alias.get(s, ("", ""))[1]
        if want and s in have and have[s][0] != want:
            fail += 1; print("  FAIL %s (asked as %s): taxid %s, expected %s (inputs/taxon_aliases.tsv)" % (s, q(s), have[s][0], want))
    # a taxid used twice would silently merge two taxa
    ids = [have[s][0] for s in species if s in have]
    dup = sorted({i for i in ids if ids.count(i) > 1})
    if dup:
        fail += 1; print("  FAIL the same taxid was returned for two taxa: %r" % dup)
    sys.exit(C.guard_summary("40_taxids", run=run, skip=skip, fail=fail, extra="taxa=%d" % len(species)))


if __name__ == "__main__":
    main()
