#!/usr/bin/env python3
# @kind: tool  TimeTree 5 pairwise divergence times for the 51 internal nodes of tree52 (raw JSON kept)
"""One request per node: https://api.timetree.org/pairwise/<taxid_a>/<taxid_b>/json for one leaf pair spanning the
node (pair order fixed in lib/common.node_pairs: leaves of each child in ledger order; (1st,1st) first).
If TimeTree has no data for a pair, the next pair of the same node is tried (at most 4 pairs per node); every
substitution is written to the table of step 60. Theria, Mammalia and Delphinidae get one extra request with a
pre-specified 2nd pair (51 + 3 = 54 requests).
Rate: one request per 60-120 s (random). Answers are cached in cache/timetree/ and never fetched twice; a rerun
only asks for what is missing. HTTP 403 = stop at once, no retry. 429/503 = wait long. No personal address is sent.
--dry: the 3 nodes Mammalia, Theria, Delphinidae (first pair only; same path)."""
import os, sys, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import common as C

URL = os.environ.get("TIMETREE_URL", "https://api.timetree.org/pairwise/%s/%s/json")
GAP = (float(os.environ.get("TIMETREE_GAP_MIN", "60")), float(os.environ.get("TIMETREE_GAP_MAX", "120")))
_last = [0.0]


def age_fields(j):
    """Returns dict of the fields we use, or None when the answer carries no age."""
    st = j.get("studies") if isinstance(j, dict) else None
    if not isinstance(st, dict):
        return None
    adj = st.get("adjusted_age"); pre = st.get("precomputed_age")
    if adj is None and pre is None:
        return None
    return {"adjusted_age": adj, "precomputed_age": pre, "ci_low": st.get("precomputed_ci_low"),
            "ci_high": st.get("precomputed_ci_high"), "taxon_a_id": j.get("taxon_a_id"), "taxon_b_id": j.get("taxon_b_id"),
            "name_a": j.get("scientific_name_a"), "name_b": j.get("scientific_name_b"),
            "version": j.get("version"), "n_studies": j.get("all_total")}


def get_pair(ta, tb):
    """Returns (status, fields). status: cached | fetched | no_data(cached) | no_data | blocked | error"""
    raw = C.cache("timetree", "%s_%s.json" % (ta, tb)); nod = raw + ".no_data"
    if os.path.exists(raw) and os.path.getsize(raw) > 0:
        try:
            f = age_fields(json.load(open(raw)))
            if f:
                return "cached", f
        except ValueError:
            pass
    if os.path.exists(nod):
        return "no_data(cached)", None
    wait = _last[0] + random.uniform(*GAP) - time.time()
    if _last[0] and wait > 0:
        time.sleep(wait)
    try:
        body = C.http_get(URL % (ta, tb))
    except C.Blocked as e:
        _last[0] = time.time(); print("  BLOCKED %s" % e); return "blocked", None
    except C.NoData as e:
        _last[0] = time.time(); open(nod, "w").write(str(e) + "\n"); return "no_data", None
    except Exception as e:      # noqa: BLE001
        _last[0] = time.time(); print("  ERROR %r" % e); return "error", None
    _last[0] = time.time()
    try:
        f = age_fields(json.loads(body.decode("utf-8", "replace")))
    except ValueError:
        f = None
    if not f:
        with open(nod, "wb") as w:
            w.write(body[:2000])
        return "no_data", None
    with open(raw + ".part", "wb") as w:
        w.write(body)
    os.replace(raw + ".part", raw)
    return "fetched", f


def main():
    rows = C.read_ledger(); order = {r["leaf"]: r["order_i"] for r in rows}
    tax = {}
    tp = C.cache("taxids.tsv")
    if os.path.exists(tp):
        for ln in open(tp, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if f[0] != "species" and len(f) >= 2:
                tax[f[0].replace(" ", "_")] = f[1]
    t = C.read_tree52()
    nodes = [n for n in C.walk(t) if not n.is_leaf]
    if C.DRY:
        nodes = [n for n in nodes if n.name in C.DRY_NODES]
    jobs = [(n, False) for n in nodes]
    if not C.DRY:
        jobs += [(n, True) for n in nodes if n.name in C.SECOND_PAIR_NODES]
    run = skip = fail = 0; blocked = False; log = []; nsub = 0
    subs = C.read_substitutes()
    for n, second in jobs:
        pairs = C.node_pairs(n, order, second=second)
        done = False; tried = 0
        for a, b in pairs:
            if a not in tax or b not in tax:
                log.append([n.name, "2" if second else "1", a, b, tax.get(a, ""), tax.get(b, ""), "no_taxid", "", "", "", ""]); tried += 1
                continue
            if blocked:
                break
            st, f = get_pair(tax[a], tax[b]); tried += 1
            if st == "blocked":
                blocked = True
                log.append([n.name, "2" if second else "1", a, b, tax[a], tax[b], st, "", "", "", ""]); break
            if f:
                swapped = str(f.get("taxon_a_id")) != str(tax[a])
                idok = {str(f.get("taxon_a_id")), str(f.get("taxon_b_id"))} == {str(tax[a]), str(tax[b])}
                log.append([n.name, "2" if second else "1", a, b, tax[a], tax[b], st, str(f["adjusted_age"]), str(f["precomputed_age"]),
                            "%s | %s" % (f.get("name_a"), f.get("name_b")), "ids_match" if idok else "IDS_DIFFER"])
                print("  %-22s pair%s %s x %s -> %s Myr (%s; TimeTree names: %s | %s)%s"
                      % (n.name, "2" if second else "1", a, b, f["adjusted_age"], st, f.get("name_a"), f.get("name_b"),
                         "" if idok else "  ** returned taxon ids differ from the request **"))
                run += st == "fetched"; skip += st == "cached"; done = True; break
            log.append([n.name, "2" if second else "1", a, b, tax[a], tax[b], st, "", "", "", ""])
            print("  %-22s pair%s %s x %s -> %s" % (n.name, "2" if second else "1", a, b, st))
            if second:
                break            # the 2nd pair is pre-specified; it is not substituted
        if not done and not blocked and not second and all(x in tax for x in pairs[0]):
            # every pair of the node is without data -> congener substitutes written in inputs/timetree_substitutes.tsv
            a0, b0 = pairs[0]
            cands = [(sub, b0, "%s(for %s)" % (sub.replace(" ", "_"), a0), b0) for sub in subs.get(a0, [])] + \
                    [(a0, sub, a0, "%s(for %s)" % (sub.replace(" ", "_"), b0)) for sub in subs.get(b0, [])]
            for xa, xb, la, lb in cands:
                ka, kb = xa.replace(" ", "_"), xb.replace(" ", "_")
                if ka not in tax or kb not in tax:
                    log.append([n.name, "1", la, lb, tax.get(ka, ""), tax.get(kb, ""), "no_taxid", "", "", "", ""]); tried += 1; continue
                st, f = get_pair(tax[ka], tax[kb]); tried += 1
                if st == "blocked":
                    blocked = True; log.append([n.name, "1", la, lb, tax[ka], tax[kb], st, "", "", "", ""]); break
                if f:
                    idok = {str(f.get("taxon_a_id")), str(f.get("taxon_b_id"))} == {str(tax[ka]), str(tax[kb])}
                    log.append([n.name, "1", la, lb, tax[ka], tax[kb], st, str(f["adjusted_age"]), str(f["precomputed_age"]),
                                "%s | %s" % (f.get("name_a"), f.get("name_b")), "ids_match" if idok else "IDS_DIFFER"])
                    print("  %-22s SUBSTITUTE SPECIES %s x %s -> %s Myr (%s; TimeTree names: %s | %s)"
                          % (n.name, la, lb, f["adjusted_age"], st, f.get("name_a"), f.get("name_b")))
                    run += st == "fetched"; skip += st == "cached"; done = True; nsub += 1; break
                log.append([n.name, "1", la, lb, tax[ka], tax[kb], st, "", "", "", ""])
                print("  %-22s substitute %s x %s -> %s" % (n.name, la, lb, st))
        if not done:
            fail += 1; print("  FAIL %s (pair set %s): no age after %d pair(s)" % (n.name, "2" if second else "1", tried))
    with open(C.out("timetree_requests.tsv"), "w", encoding="utf-8") as w:
        w.write("node\tpair_set\tleaf_a\tleaf_b\ttaxid_a\ttaxid_b\tstatus\tadjusted_age\tprecomputed_age\ttimetree_names\tid_check\n")
        for r in log:
            w.write("\t".join(r) + "\n")
    if blocked:
        print("  ** HTTP 403 from TimeTree: stopped, nothing was retried. Tell the author; do not rerun today. **")
    sys.exit(C.guard_summary("50_timetree_fetch", run=run, skip=skip, fail=fail,
                             extra="requests_planned=%d blocked=%s substitute_species=%d" % (len(jobs), "yes" if blocked else "no", nsub)))


if __name__ == "__main__":
    main()
