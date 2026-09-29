#!/usr/bin/env python3
# @kind: tool
"""Build the 52-taxon ledger (ledger52.tsv) from the 46-taxon base ledger plus the
six taxa added in R2 (new6_cassette_calls.tsv).

Conventions (Methods 5.3)
  - Basic = K, R. Acidic = D, E. Histidine is NOT counted as basic.
  - basic / acidic / net are always recomputed from the insert column (never copied).
  - For the six new taxa, insert / net / pos5 come from new6_cassette_calls.tsv (the R2
    cassette calls). net is recomputed here; if it disagrees with the declared value the
    script exits non-zero.
  - splice for the six new taxa is "ok" by definition of "present" (a reading-frame
    compatible AG(30 nt)GT window). er is scored absent at the clade level.
Output: ledger52.tsv; prints GUARD_SUMMARY and exits non-zero on any mismatch.
"""
import csv, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import data, result

CDNA_ONLY_SPLICE_NA = {"Scyliorhinus retifer"}

BASE = data("ledger46_base.tsv")
R2 = data("new6_cassette_calls.tsv")
OUT = result("ledger52.tsv")

POS = set("KR")        # H is not counted
NEG = set("DE")

def charges(seq):
    b = sum(1 for c in seq if c in POS)
    a = sum(1 for c in seq if c in NEG)
    return b, a, b - a

# Metadata of the six new taxa (the sequences themselves are read from the R2 calls file)
NEW_META = {
 "Xenopus laevis":            ("Amphibia (Anura)", "absent", "ok", ""),
 "Xenopus tropicalis":        ("Amphibia (Anura)", "absent", "ok", ""),
 "Monodelphis domestica":     ("Marsupialia (Didelphimorphia)", "absent", "ok", ""),
 "Sminthopsis crassicaudata": ("Marsupialia (Dasyuromorphia)", "absent", "ok", ""),
 "Sarcophilus harrisii":      ("Marsupialia (Dasyuromorphia)", "absent", "ok", ""),
 "Vombatus ursinus":          ("Marsupialia (Diprotodontia)", "absent", "ok", ""),
}
# Insertion position in the 46-taxon order (phylogenetic order): key = species after
# which the new taxa are inserted
INSERT_AFTER = {
 "Ambystoma mexicanum": ["Xenopus laevis", "Xenopus tropicalis"],
 "Tachyglossus aculeatus": ["Monodelphis domestica", "Sminthopsis crassicaudata",
                            "Sarcophilus harrisii", "Vombatus ursinus"],
}

def main():
    with open(BASE, encoding="utf-8") as fh:
        base = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("species")]
    hdr = list(base[0].keys())
    with open(R2, encoding="utf-8") as fh:
        new = {r["species"]: r for r in csv.DictReader(fh, delimiter="\t")}

    fails, checked = [], 0
    # 1) re-check the 46 existing rows from their sequences
    for r in base:
        b, a, n = charges(r["insert"])
        checked += 1
        if (str(b) != r["basic"] or str(a) != r["acidic"]
                or n != int(r["net"].replace("+", ""))):
            fails.append(f"base {r['species']}: ledger={r['basic']}/{r['acidic']}/{r['net']} recomputed={b}/{a}/{n:+d}")
        for i in range(10):
            if r[f"pos{i+1}"] != r["insert"][i]:
                fails.append(f"base {r['species']}: pos{i+1} != insert[{i}]")

    # 2) build the six new rows (declared R2 net vs our recomputation)
    rows_new = {}
    for sp, meta in NEW_META.items():
        if sp not in new:
            fails.append(f"new {sp}: no row in the R2 calls file"); continue
        seq = new[sp]["cassette"]
        b, a, n = charges(seq)
        checked += 1
        declared = int(new[sp]["net"].replace("+", ""))
        if n != declared:
            fails.append(f"new {sp}: R2 net={declared:+d} != recomputed {n:+d}")
        if new[sp]["pos5"] != seq[4]:
            fails.append(f"new {sp}: R2 pos5={new[sp]['pos5']} != insert[4]={seq[4]}")
        if new[sp]["state"] != "present":
            fails.append(f"new {sp}: state={new[sp]['state']} (only present rows enter the ledger)")
        clade, er, splice, erev = meta
        row = {"order": "", "species": sp, "clade": clade, "insert": seq,
               "basic": str(b), "acidic": str(a), "net": f"{n:+d}" if n else "+0",
               "er": er, "splice": splice, "er_evidence": erev}
        for i in range(10):
            row[f"pos{i+1}"] = seq[i]
        rows_new[sp] = row

    if fails:
        for f in fails: print("FAIL", f, file=sys.stderr)
        print(f"GUARD_SUMMARY stage=build_ledger52 checked={checked} fail={len(fails)}")
        sys.exit(1)

    # 3) insert in phylogenetic order
    out = []
    for r in base:
        out.append(r)
        for sp in INSERT_AFTER.get(r["species"], []):
            out.append(rows_new[sp])
    if len(out) != len(base) + len(NEW_META):
        print("FAIL inserted row count does not match", file=sys.stderr); sys.exit(1)
    for i, r in enumerate(out, 1):
        r["order"] = str(i)

    # Correction 2026-09-29 (manuscript T24-7): the cDNA-only taxon has no genomic flank, so its splice
    # acceptor cannot be scored. The 46-taxon base ledger carried "ok"; it is set to "NA" here, and
    # data/ledger/ledger52.tsv carries the corrected value (README: Corrections to shipped inputs).
    for r in out:
        if r["species"] in CDNA_ONLY_SPLICE_NA:
            r["splice"] = "NA"
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(out)
    print(f"GUARD_SUMMARY stage=build_ledger52 checked={checked} rows={len(out)} fail=0 -> {os.path.basename(OUT)}")

if __name__ == "__main__":
    main()
