#!/usr/bin/env python3
# @kind: tool
# Shared by the v1 figures (2026-12-03): common names as in manuscript v0i, Newick parser, tip order of the dated 52-taxon tree.
import re
COMMON = {
 "Leucoraja erinacea": "little skate", "Scyliorhinus retifer": "chain catshark", "Acipenser ruthenus": "sterlet",
 "Polyodon spathula": "American paddlefish", "Paramormyrops kingsleyae": "", "Danio rerio": "zebrafish",
 "Ictalurus punctatus": "channel catfish", "Electrophorus electricus": "electric eel", "Oncorhynchus mykiss": "rainbow trout",
 "Oryzias latipes": "Japanese medaka", "Latimeria chalumnae": "West Indian Ocean coelacanth", "Ambystoma mexicanum": "axolotl",
 "Xenopus laevis": "African clawed frog", "Xenopus tropicalis": "western clawed frog", "Anolis carolinensis": "green anole",
 "Columba livia": "rock pigeon", "Gallus gallus": "chicken", "Ornithorhynchus anatinus": "platypus",
 "Tachyglossus aculeatus": "short-beaked echidna", "Monodelphis domestica": "gray short-tailed opossum",
 "Sminthopsis crassicaudata": "fat-tailed dunnart", "Sarcophilus harrisii": "Tasmanian devil", "Vombatus ursinus": "common wombat",
 "Loxodonta africana": "African savanna elephant", "Choloepus didactylus": "Linnaeus's two-toed sloth",
 "Dasypus novemcinctus": "nine-banded armadillo", "Homo sapiens": "human", "Pongo abelii": "Sumatran orangutan",
 "Macaca fascicularis": "crab-eating macaque", "Heterocephalus glaber": "naked mole-rat", "Cricetulus griseus": "Chinese hamster",
 "Mesocricetus auratus": "golden hamster", "Peromyscus leucopus": "white-footed mouse", "Rattus norvegicus": "brown rat",
 "Mus musculus": "house mouse", "Myotis brandtii": "Brandt's bat", "Phoca vitulina": "harbor seal", "Sus scrofa": "pig",
 "Bos taurus": "cattle", "Hippopotamus amphibius": "common hippopotamus", "Eubalaena glacialis": "North Atlantic right whale",
 "Balaenoptera musculus": "blue whale", "Balaenoptera ricei": "Rice's whale", "Physeter macrocephalus": "sperm whale",
 "Kogia breviceps": "pygmy sperm whale", "Mesoplodon densirostris": "Blainville's beaked whale", "Phocoena sinus": "vaquita",
 "Lagenorhynchus albirostris": "white-beaked dolphin", "Peponocephala electra": "melon-headed whale",
 "Pseudorca crassidens": "false killer whale", "Sotalia guianensis": "Guiana dolphin", "Tursiops truncatus": "common bottlenose dolphin",
}

# Display names (2026-12-03, Shimizu: follow NCBI Taxonomy). Keys stay as in the ledgers and the dated tree
# (the analysis inputs are not edited); only the label drawn in the figure changes.
DISPLAY = {"Leucoraja erinacea": "Leucoraja erinaceus"}

def show(sp):
    return DISPLAY.get(sp, sp)

def parse(s):
    s = s.strip().rstrip(";")
    pos = 0
    def node():
        nonlocal pos
        kids = []
        if s[pos] == "(":
            pos += 1
            while True:
                kids.append(node())
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
        m = re.match(r"[^,():;]*", s[pos:]); name = m.group(0); pos += len(name)
        if pos < len(s) and s[pos] == ":":
            m = re.match(r":[0-9.eE+-]+", s[pos:]); pos += len(m.group(0))
        return {"name": name, "kids": kids}
    return node()

def tip_order(path):
    tree = parse(open(path, encoding="utf-8").read())
    tips = []
    def collect(n):
        if not n["kids"]: tips.append(n["name"].replace("_", " "))
        for k in n["kids"]: collect(k)
    collect(tree)
    return tree, tips
