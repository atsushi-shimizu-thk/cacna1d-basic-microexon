#!/usr/bin/env python3
# @kind: tool
# -*- coding: utf-8 -*-
# Supplementary Figure 1: the cassette at the DNA level (the DNA of Fig. 1). Ten codons per row,
# each codon coloured by the charge of the residue it encodes; flanking splice sites shown.
#   Input : data/ledger/dna_ledger52.tsv (env DNA_LEDGER52)
#   Output: results/figures/SupFigure1_dna_alignment.svg (or argv[1])
#   Each 30-nt sequence is translated and checked against the ledger cassette_aa before drawing.
import csv, os, sys, html
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "scripts", "common"))
from seqtools import tr
from fig_common import (COL, BASIC_COL, ACID_COL, marker, chevron, cross,
                        twidth, rich, wrap, er_class, ledger_counts)

LED = os.environ.get("DNA_LEDGER52", os.path.join(REPO, "data", "ledger", "dna_ledger52.tsv"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "figures", "SupFigure1_dna_alignment.svg")
BROKEN_DIM = float(sys.argv[2]) if len(sys.argv) > 2 else 0.33

rows = [r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")]
for r in rows:
    if r["cassette_dna"]:
        assert len(r["cassette_dna"]) == 30, "%s: cassette DNA is not 30 nt" % r["species"]
        assert tr(r["cassette_dna"]) == r["cassette_aa"], \
            "%s: DNA translates to %s but ledger AA is %s" % (r["species"], tr(r["cassette_dna"]), r["cassette_aa"])
N = len(rows)

COMMON = {
 "Leucoraja erinacea": "little skate", "Scyliorhinus retifer": "chain catshark",
 "Acipenser ruthenus": "sterlet sturgeon", "Polyodon spathula": "paddlefish",
 "Paramormyrops kingsleyae": "elephantfish (mormyrid)", "Danio rerio": "zebrafish",
 "Ictalurus punctatus": "channel catfish", "Electrophorus electricus": "electric eel",
 "Oncorhynchus mykiss": "rainbow trout", "Oryzias latipes": "medaka",
 "Latimeria chalumnae": "coelacanth", "Ambystoma mexicanum": "axolotl",
 "Anolis carolinensis": "green anole", "Columba livia": "rock pigeon", "Gallus gallus": "chicken",
 "Ornithorhynchus anatinus": "platypus", "Tachyglossus aculeatus": "echidna",
 "Heterocephalus glaber": "naked mole-rat", "Cricetulus griseus": "Chinese hamster",
 "Mesocricetus auratus": "golden hamster", "Peromyscus leucopus": "white-footed mouse",
 "Rattus norvegicus": "brown rat", "Mus musculus": "house mouse",
 "Homo sapiens": "human", "Pongo abelii": "Sumatran orangutan",
 "Macaca fascicularis": "crab-eating macaque", "Loxodonta africana": "African elephant",
 "Choloepus didactylus": "two-toed sloth", "Dasypus novemcinctus": "nine-banded armadillo",
 "Myotis brandtii": "Brandt's bat", "Phoca vitulina": "harbour seal",
 "Sus scrofa": "pig", "Bos taurus": "cattle", "Hippopotamus amphibius": "hippopotamus",
 "Eubalaena glacialis": "N. Atlantic right whale", "Balaenoptera musculus": "blue whale",
 "Balaenoptera ricei": "Rice's whale", "Physeter macrocephalus": "sperm whale",
 "Kogia breviceps": "pygmy sperm whale", "Phocoena sinus": "vaquita",
 "Peponocephala electra": "melon-headed whale", "Lagenorhynchus albirostris": "white-beaked dolphin",
 "Sotalia guianensis": "Guiana dolphin", "Tursiops truncatus": "bottlenose dolphin",
 "Pseudorca crassidens": "false killer whale", "Mesoplodon densirostris": "Blainville's beaked whale",
 "Monodelphis domestica": "gray short-tailed opossum",
 "Sminthopsis crassicaudata": "fat-tailed dunnart",
 "Sarcophilus harrisii": "Tasmanian devil",
 "Vombatus ursinus": "common wombat",
 "Xenopus laevis": "African clawed frog",
 "Xenopus tropicalis": "western clawed frog",
}
miss = [r["species"] for r in rows if r["species"] not in COMMON]
assert not miss, "species without a common name: %s" % miss

LESION = {
 "Cricetulus griseus": ("GG", "GT"), "Mesocricetus auratus": ("GG", "GT"),
 "Peromyscus leucopus": ("GG", "GT"), "Rattus norvegicus": ("GG", "GT"),
 "Mus musculus": ("GG", "TG"),
}
def accdon(r):
    if not r["cassette_dna"]: return None
    if r["splice"] not in ("ok", "broken"): return None
    return LESION.get(r["species"], ("AG", "GT"))
RED = "#c0392b"

INK, DIM, LINE, PANEL, HI = "#1a1a1a", "#8a9099", "#e3e6ea", "#f7f8fa", "#fff6e0"
ACC = "#b26b00"; BROKEN_BG = "#e3e4e6"; OUTLINE_DARK = "#5f6368"
def charge_net(aa): return sum(1 for c in aa if c in "KR") - sum(1 for c in aa if c in "DE")

padL, padTop = 24, 200
nameW, cladeW = 172, 156
ntW = 8.5; codonGap = 7; codonW = ntW * 3 + codonGap
rowH = 17
juncW = 24
x_up = padL + nameW + cladeW
x_acc = x_up + 12
x_dna = x_acc + juncW
gridW = int(codonW * 10)
x_don = x_dna + gridW + 6
x_net = x_don + juncW + 12
x_er = x_net + 52
W = max(x_er + 150, 1120)
H = None

def esc(s): return html.escape(str(s))
out = []; a = out.append
a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="__H__" viewBox="0 0 {W} __H__" font-family="Helvetica,Arial,sans-serif">')
a(f'<rect width="{W}" height="__H__" fill="#ffffff"/>')
a(f'<text x="{padL}" y="30" font-size="17" font-weight="700" fill="{INK}">Supplementary Figure 1.  The CACNA1D microexon at the nucleotide level (DNA of Fig. 1)</text>')
a(f'<text x="{padL}" y="52" font-size="12" fill="{DIM}">The 30-nt cassette shown as ten codons; each codon is coloured by the charge of the residue it encodes (as in Fig. 1). Taxa in phylogenetic order.</text>')
lx, ly = padL, 78
a('<g font-size="11.5">')
a(f'<text x="{lx}" y="{ly}" fill="{DIM}">codon colour = encoded residue:</text>')
for res, lab, dx in [("R", "Arg (+)", 178), ("K", "Lys (+)", 262), ("D", "Asp (−)", 350), ("E", "Glu (−)", 438)]:
    a(f'<text x="{lx+dx}" y="{ly}" font-family="monospace" font-size="13" font-weight="700" fill="{COL[res]}">{res}</text>')
    a(f'<text x="{lx+dx+13}" y="{ly}" fill="{DIM}">{lab}</text>')
a(f'<text x="{lx}" y="{ly+17}" fill="{DIM}">net = (K+R) − (D+E), from the encoded peptide.   uncharged codons in black.</text>')
a(f'<text x="{lx}" y="{ly+34}" fill="{DIM}">flanking splice sites, lower-case: <tspan font-family="monospace" fill="{INK}">ag</tspan> | &#8230; | <tspan font-family="monospace" fill="{INK}">gt</tspan> = canonical GT&#8211;AG intron ends;</text>')
a(f'<text x="{lx}" y="{ly+51}" fill="{DIM}"><tspan font-family="monospace" font-weight="700" fill="{RED}">red</tspan> = lesion (Muroidea acceptor <tspan font-family="monospace">AG&#8594;GG</tspan>, so the exon cannot be spliced).</text>')
a(f'<rect x="{lx}" y="{ly+58}" width="16" height="12" fill="{BROKEN_BG}"/>')
_n_cdna = sum(1 for r in rows if r["splice"] not in ("ok","broken") and r["cassette_dna"])
if _n_cdna:
    a(f'<text x="{lx}" y="{ly+85}" fill="{DIM}">no flanking lower-case pair = the row comes from a cDNA record, in which splice sites are not determinable ({_n_cdna} row).</text>')
a(f'<text x="{lx+22}" y="{ly+68}" fill="{DIM}">grey row = splice-disabled (pseudo-cassette, not translated); its codons shown faded &amp; knocked-out.</text>')
# Print this legend line only if a row actually lacks sequence, and not on top of the cDNA line
if any(not r["cassette_dna"] for r in rows):
    a(f'<text x="{lx}" y="{ly+102}" fill="{ACC}">— no sequence — : genome not available (AA from a published figure).</text>')
a('</g>')
hy = padTop - 10
a(f'<text x="{padL}" y="{hy}" font-size="11" fill="{DIM}">species</text>')
a(f'<text x="{padL+nameW}" y="{hy}" font-size="11" fill="{DIM}">common name</text>')
a(f'<text x="{x_dna-5}" y="{hy}" font-size="9" text-anchor="end" fill="{DIM}">acc</text>')
a(f'<text x="{x_don+6}" y="{hy}" font-size="9" fill="{DIM}">don</text>')
for i in range(10):
    cx = x_dna + i * codonW + codonW/2 - codonGap/2
    a(f'<text x="{cx}" y="{hy}" font-size="10" text-anchor="middle" fill="{DIM}">{i+1}</text>')
a(f'<text x="{x_net+18}" y="{hy}" font-size="11" text-anchor="end" fill="{DIM}">net</text>')
a(f'<text x="{x_er}" y="{hy}" font-size="11" fill="{DIM}">electroreception</text>')

grp_label = {"fish": "Fishes (root of gnathostomes)", "tetrapod": "Tetrapods",
             "mammal": "Mammals (excl. Cetartiodactyla)", "cetart": "Cetartiodactyla"}
def clade_group(c):
    # Predicates follow the English clade values of the ledger (see docs/figures.md).
    if c.startswith(("Cetartiodactyla", "Hippopotamidae", "Mysticeti", "Odontoceti")): return "cetart"
    if c in {"Elasmobranchii"} or "Actinopterygii" in c or "Teleostei" in c or "Sarcopterygii" in c: return "fish"
    if c in {"Amphibia (Urodela)", "Squamata", "Aves"} or "Amphibia" in c: return "tetrapod"
    return "mammal"

# Guard: a clade that falls through to the "mammal" default must be one of the intended mammal clades.
_MAMMAL_OK = ("Monotremata", "Marsupialia", "Rodentia", "Primates",
              "Proboscidea", "Xenarthra", "Chiroptera", "Carnivora")
_unknown = sorted({r["clade"] for r in rows
                   if clade_group(r["clade"]) == "mammal" and not r["clade"].startswith(_MAMMAL_OK)})
assert not _unknown, "clade fell through to the mammal default: %s" % _unknown

y = padTop + 12; last = None
for r in rows:
    dna = r["cassette_dna"]; aa = r["cassette_aa"]; ok = r["splice"] == "ok" and dna
    grp = clade_group(r["clade"])
    if grp != last:
        a(f'<text x="{padL}" y="{y+2}" font-size="10.5" font-weight="700" fill="{ACC}" letter-spacing="0.4">{esc(grp_label[grp])}</text>')
        last = grp; y += rowH
    if dna and r["splice"] == "broken":
        a(f'<rect x="{padL-4}" y="{y-12}" width="{W-2*padL+8}" height="{rowH}" fill="{BROKEN_BG}"/>')
    elif er_class(r["er"]) == "present":
        a(f'<rect x="{padL-4}" y="{y-12}" width="{W-2*padL+8}" height="{rowH}" fill="{HI}" opacity="0.55"/>')
    a(f'<text x="{padL}" y="{y}" font-size="12" font-style="italic" fill="{INK}">{esc(r["species"])}</text>')
    cn = COMMON[r["species"]]; cn = cn[:1].upper() + cn[1:]
    a(f'<text x="{padL+nameW}" y="{y}" font-size="10.5" fill="{DIM}">{esc(cn)}</text>')
    if not dna:
        a(f'<text x="{x_dna}" y="{y}" font-size="11.5" fill="{ACC}">— no sequence (AA {esc(aa)} from Nimpf 2019 Fig. 4J) —</text>')
        y += rowH; continue
    broke = (r["splice"] == "broken")
    row_op = BROKEN_DIM if broke else 1.0
    ad = accdon(r)
    if ad:
        acc, don = ad
        acc_bad = acc != "AG"; don_bad = don != "GT"
        a(f'<text x="{x_dna-5}" y="{y}" font-family="monospace" font-size="11" text-anchor="end" '
          f'fill="{RED if acc_bad else DIM}" font-weight="{700 if acc_bad else 400}" '
          f'opacity="{1.0 if acc_bad else row_op}">{acc.lower()}</text>')
        a(f'<line x1="{x_dna-3}" y1="{y-9.5}" x2="{x_dna-3}" y2="{y+2.5}" stroke="{LINE}" stroke-width="1"/>')
    for ci in range(10):
        codon = dna[ci*3:ci*3+3]; res = aa[ci]
        cx0 = x_dna + ci * codonW
        charged = res in COL
        for k, nt in enumerate(codon):
            nx = cx0 + k * ntW + ntW/2
            if charged:
                a(f'<text x="{nx}" y="{y}" font-family="monospace" font-size="11.5" font-weight="700" text-anchor="middle" fill="{COL[res]}" opacity="{row_op}">{nt}</text>')
            elif broke:
                a(f'<text x="{nx}" y="{y}" font-family="monospace" font-size="11.5" font-weight="600" text-anchor="middle" fill="#ffffff" stroke="{OUTLINE_DARK}" stroke-width="0.7" paint-order="stroke">{nt}</text>')
            else:
                a(f'<text x="{nx}" y="{y}" font-family="monospace" font-size="11.5" text-anchor="middle" fill="{INK}">{nt}</text>')
    if ad:
        a(f'<line x1="{x_dna+gridW+2}" y1="{y-9.5}" x2="{x_dna+gridW+2}" y2="{y+2.5}" stroke="{LINE}" stroke-width="1"/>')
        a(f'<text x="{x_dna+gridW+6}" y="{y}" font-family="monospace" font-size="11" '
          f'fill="{RED if don_bad else DIM}" font-weight="{700 if don_bad else 400}" '
          f'opacity="{1.0 if don_bad else row_op}">{don.lower()}</text>')
    net = charge_net(aa)
    net_s = f"({net:+d})" if broke else f"{net:+d}"
    a(f'<text x="{x_net+18}" y="{y}" font-family="monospace" font-size="12" text-anchor="end" fill="{INK if not broke else DIM}" font-weight="{700 if (net>0 and not broke) else 400}">{net_s}</text>')
    _kind, cc, tx = {"present": ("full", BASIC_COL, "reported"),
                     "untested": ("half", ACC, "untested"),
                     "absent":  ("open", DIM, "absent")}[er_class(r["er"])]
    a(marker(_kind, x_er+5, y-4, cc))
    a(f'<text x="{x_er+15}" y="{y}" font-size="10" fill="{DIM}">{tx}</text>')
    y += rowH

a(f'<line x1="{padL}" y1="{padTop-4}" x2="{W-padL}" y2="{padTop-4}" stroke="{LINE}"/>')
n_dna = sum(1 for r in rows if r["cassette_dna"])
_fy = y + 16
_FB = W - padL - 24
# The cDNA row is not genomic DNA, and its sequence is from MF959522.1, not from Nimpf 2019
_n_gen = sum(1 for r in rows if r["cassette_dna"] and r["splice"] in ("ok", "broken"))
for _l in wrap(f"Cassette sequence obtained for {n_dna}/{N} taxa ({_n_gen} from genome assemblies, "
               f"{n_dna - _n_gen} from a cDNA record); every sequence translates to the residue shown in "
               f"Fig. 1 (checked). Scyliorhinus retifer has no genome assembly — its sequence is from the "
               f"ampullary-organ cDNA MF959522.1 (Bellono et al. 2018).", 11, _FB):
    a(f'<text x="{padL}" y="{_fy}" font-size="11" fill="{INK}">{esc(_l)}</text>'); _fy += 16
_n_lesion = sum(1 for r in rows if r["splice"] == "broken")
for _l in wrap(f"The 30-nt cassette is a spliced microexon (canonical GT–AG). In all {_n_lesion} "
               f"Muroidea the acceptor is AG→GG (red), so the 30 nt persist as a pseudo-exon that "
               f"cannot be spliced — a single ancestral loss; rows shown faded, as in Fig. 1.", 11, _FB):
    a(f'<text x="{padL}" y="{_fy}" font-size="11" fill="{DIM}">{esc(_l)}</text>'); _fy += 16
a('</svg>')
H = int(_fy + 8)
open(OUT, "w", encoding="utf-8").write("\n".join(out).replace("__H__", str(H)))
print(f"wrote {OUT} ({N} taxa / with DNA {n_dna} / canvas {W}x{H}). "
      f"checked: every DNA translates to the ledger AA. ledger {os.path.basename(LED)} has {N} rows.")
