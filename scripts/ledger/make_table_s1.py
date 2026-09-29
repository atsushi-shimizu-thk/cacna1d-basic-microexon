#!/usr/bin/env python3
# @kind: tool
"""Build Table S1 (English, for submission).

Input = table_s1_source.tsv (the R2 accession table, 52 rows) and ledger52.tsv.
What it does
  (a) map the ledger clade labels to the clade names used in Table S1 (a fixed one-to-one
      table below; nothing is inferred - any label not in the table makes the script exit
      non-zero)
  (b) drop the internal `source` column (local / fetched / resolved) from the shipped table
  (c) check on every run that the species set equals the ledger (empty set difference)
Outputs: Table_S1_accessions_EN.tsv and Table_S1_accessions_EN.md.
The .md table is column-aligned (pad_md_table) exactly as in the delivered file; the
unpadded markdown written by the original script differs from it only in cell padding.
"""
import csv, os, sys, unicodedata

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import data, result, LEDGER52

SRC = data("table_s1_source.tsv")
LED = LEDGER52
OUT_TSV = result("Table_S1_accessions_EN.tsv")
OUT_MD  = result("Table_S1_accessions_EN.md")

# key = clade label in the (English) ledger; value = clade name printed in Table S1
CLADE = {
 "Elasmobranchii": "Chondrichthyes (Elasmobranchii)",
 "Actinopterygii (Acipenseridae)": "Actinopterygii: Acipenseriformes",
 "Actinopterygii (Polyodontidae)": "Actinopterygii: Acipenseriformes",
 "Teleostei (Mormyridae)": "Teleostei: Osteoglossiformes",
 "Teleostei (Cypriniformes)": "Teleostei: Cypriniformes",
 "Teleostei (Siluriformes)": "Teleostei: Siluriformes",
 "Teleostei (Gymnotiformes)": "Teleostei: Gymnotiformes",
 "Teleostei": "Teleostei: Salmoniformes",
 "Teleostei (Beloniformes)": "Teleostei: Beloniformes",
 "Sarcopterygii (Actinistia)": "Sarcopterygii: Actinistia",
 "Amphibia (Urodela)": "Amphibia: Urodela",
 "Squamata": "Reptilia: Squamata",
 "Aves": "Aves",
 "Monotremata": "Mammalia: Monotremata",
 "Rodentia (Hystricomorpha)": "Mammalia: Rodentia (Hystricomorpha)",
 "Rodentia (Muroidea)": "Mammalia: Rodentia (Muroidea)",
 "Rodentia": "Mammalia: Rodentia (Muroidea)",
 "Primates": "Mammalia: Primates",
 "Proboscidea (Afrotheria)": "Mammalia: Proboscidea (Afrotheria)",
 "Xenarthra (Pilosa)": "Mammalia: Xenarthra (Pilosa)",
 "Xenarthra (Cingulata)": "Mammalia: Xenarthra (Cingulata)",
 "Chiroptera": "Mammalia: Chiroptera",
 "Carnivora": "Mammalia: Carnivora",
 "Cetartiodactyla (Suidae)": "Mammalia: Cetartiodactyla (Suidae)",
 "Cetartiodactyla (Bovidae)": "Mammalia: Cetartiodactyla (Bovidae)",
 "Hippopotamidae (sister to Cetacea)": "Mammalia: Cetartiodactyla (Hippopotamidae)",
 "Mysticeti (Balaenidae)": "Mammalia: Cetacea, Mysticeti (Balaenidae)",
 "Mysticeti (Balaenopteridae)": "Mammalia: Cetacea, Mysticeti (Balaenopteridae)",
 "Odontoceti (Physeteridae)": "Mammalia: Cetacea, Odontoceti (Physeteridae)",
 "Odontoceti (Kogiidae)": "Mammalia: Cetacea, Odontoceti (Kogiidae)",
 "Odontoceti (Phocoenidae)": "Mammalia: Cetacea, Odontoceti (Phocoenidae)",
 "Odontoceti (Delphinidae)": "Mammalia: Cetacea, Odontoceti (Delphinidae)",
 "Odontoceti (Ziphiidae)": "Mammalia: Cetacea, Odontoceti (Ziphiidae)",
 "Amphibia (Anura)": "Amphibia: Anura",
 "Marsupialia (Didelphimorphia)": "Mammalia: Marsupialia (Didelphimorphia)",
 "Marsupialia (Dasyuromorphia)": "Mammalia: Marsupialia (Dasyuromorphia)",
 "Marsupialia (Diprotodontia)": "Mammalia: Marsupialia (Diprotodontia)",
}
EV = {"organ": "organ described", "physiology": "receptor physiology",
      "threshold": "behavioural threshold", "": "—"}


def _w(s):
    return sum(2 if unicodedata.east_asian_width(c) in "WF" else 1 for c in s)


def pad_md_table(md):
    """Column-align every pipe table (width = max(3, widest cell); '--:' columns right-aligned)."""
    L = md.split("\n"); out = []; i = 0
    while i < len(L):
        if not L[i].startswith("|"):
            out.append(L[i]); i += 1; continue
        j = i
        while j < len(L) and L[j].startswith("|"): j += 1
        rows = [[x.strip() for x in l.strip()[1:-1].split("|")] for l in L[i:j]]
        n = len(rows[0])
        right = [c.endswith(":") and not c.startswith(":") for c in rows[1]]
        W = [max([3] + [_w(r[c]) for k, r in enumerate(rows) if k != 1]) for c in range(n)]
        for k, r in enumerate(rows):
            if k == 1:
                cells = [("-" * (W[c] - 1) + ":") if right[c] else (":" + "-" * (W[c] - 1)) for c in range(n)]
            else:
                cells = [(" " * (W[c] - _w(r[c])) + r[c]) if right[c] else (r[c] + " " * (W[c] - _w(r[c])))
                         for c in range(n)]
            out.append("| " + " | ".join(cells) + " |")
        i = j
    return "\n".join(out)


def main():
    src = [r for r in csv.DictReader(open(SRC, encoding="utf-8"), delimiter="\t") if r.get("species")]
    led = {r["species"]: r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")}
    fails = []
    # (c) set difference
    a, b = {r["species"] for r in src}, set(led)
    if a - b or b - a: fails.append(f"species set difference src-only={a-b} ledger-only={b-a}")
    if len(src) != 52: fails.append(f"row count {len(src)} (not 52)")
    out = []
    for r in src:
        clade = (r["clade"] or "").strip()
        # "(added in R2)" is replaced by the ledger clade
        if clade in ("(added in R2)", ""):
            clade = (led[r["species"]]["clade"] or "").strip()
        if clade not in CLADE:
            fails.append(f"{r['species']}: no Table S1 name for clade '{clade}' (not inferred)")
            continue
        ev = (r.get("evidence") or "").strip()
        if ev not in EV:
            fails.append(f"{r['species']}: no mapping for evidence '{ev}'"); continue
        out.append({"n": r["order"], "species": r["species"], "clade": CLADE[clade],
                    "data type": "genome assembly" if r["set"] == "genome" else "cDNA",
                    "accession": r["accession"],
                    "assembly / record": r["assembly_or_file"].replace("_genomic.fna.gz", "")
                                          .replace(".fasta.gz", ""),
                    "retrieved": r["retrieved"],
                    "electroreception evidence": EV[ev]})
    if fails:
        for f in fails: print("FAIL", f, file=sys.stderr)
        print(f"GUARD_SUMMARY stage=make_table_s1 rows={len(out)} fail={len(fails)}"); sys.exit(1)
    hdr = list(out[0].keys())
    with open(OUT_TSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(out)
    md = []
    md.append("# Table S1. Sequences analysed\n\n")
    md.append("*Fifty-two gnathostome taxa: 51 genome assemblies and one cDNA record. "
              "Where several assemblies of a species were available, the largest was used; "
              "for *Monodelphis domestica* the assembly is named explicitly (Methods §5.1). "
              "Electroreception evidence is the class of primary evidence we read (Methods §5.2); "
              "taxa with no entry are scored absent or untested.*\n\n")
    md.append("| " + " | ".join(hdr) + " |\n")
    md.append("| " + " | ".join(["--:" if h == "n" else ":--" for h in hdr]) + " |\n")
    for r in out:
        md.append("| " + " | ".join(f"*{r[h]}*" if h == "species" else str(r[h]) for h in hdr) + " |\n")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write(pad_md_table("".join(md)))
    ngen = sum(1 for r in out if r["data type"] == "genome assembly")
    print(f"GUARD_SUMMARY stage=make_table_s1 rows={len(out)} genomes={ngen} cDNA={len(out)-ngen} fail=0")

main()
