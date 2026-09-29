#!/usr/bin/env python3
# @kind: tool
# Figure 1: alignment of the 10-residue CACNA1D cassette exon across the 52-taxon ledger.
#   Input : data/ledger/ledger52.tsv (env LEDGER52)
#   Output: results/figures/Figure1_microexon_alignment.svg (or argv[1])
#   Every number printed in the figure is computed here from the ledger sequences; the ledger
#   'net' and 'pos1..pos10' columns are cross-checked against the sequence (assert).
#   argv[2] = text opacity of splice-disabled rows (default 0.33).
import csv, os, sys, html

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "scripts", "common"))
from fig_common import (COL, BASIC_COL, ACID_COL, marker, chevron, cross,
                        twidth, rich, wrap, er_class, ledger_counts)
LED = os.environ.get("LEDGER52", os.path.join(REPO, "data", "ledger", "ledger52.tsv"))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "figures", "Figure1_microexon_alignment.svg")
BROKEN_DIM = float(sys.argv[2]) if len(sys.argv) > 2 else 0.33
DIM_TAG = sys.argv[3] if len(sys.argv) > 3 else ""

COMMON = {
 "Leucoraja erinacea": "little skate", "Scyliorhinus retifer": "chain catshark",
 "Acipenser ruthenus": "sterlet sturgeon", "Polyodon spathula": "paddlefish",
 "Paramormyrops kingsleyae": "elephantfish (mormyrid)", "Danio rerio": "zebrafish",
 "Ictalurus punctatus": "channel catfish", "Electrophorus electricus": "electric eel",
 "Oncorhynchus mykiss": "rainbow trout", "Oryzias latipes": "medaka",
 "Latimeria chalumnae": "coelacanth",
 "Ambystoma mexicanum": "axolotl", "Anolis carolinensis": "green anole",
 "Columba livia": "rock pigeon", "Gallus gallus": "chicken",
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

BASIC, ACID = set("KR"), set("DE")
def charge(s):
    b = sum(1 for c in s if c in BASIC); a = sum(1 for c in s if c in ACID)
    return b, a, b - a

rows = [r for r in csv.DictReader(open(LED, encoding="utf-8"), delimiter="\t") if r.get("species")]
for r in rows:
    ins = r["insert"]; assert len(ins) == 10, f'{r["species"]}: insert is not 10 residues'
    b, a, net = charge(ins)
    ref = int(r["net"].replace("+", "")) if r["net"] not in ("+0", "0") else 0
    assert net == ref, f'{r["species"]}: net from sequence {net:+d} but ledger says {r["net"]}'
    for i, c in enumerate(ins, 1):
        assert r[f"pos{i}"] == c, f'{r["species"]}: column pos{i}={r[f"pos{i}"]} but sequence={c}'
N = len(rows)
missing = [r["species"] for r in rows if r["species"] not in COMMON]
assert not missing, f"species without a common name: {missing}"
AGG = ledger_counts(rows)

invariant, variable = [], []
for i in range(10):
    col = {r["insert"][i] for r in rows}
    (invariant if len(col) == 1 else variable).append(i + 1)
CORE = [3, 6, 8]
shaded = CORE
pos6_basic = sum(1 for r in rows if r["insert"][5] in BASIC)
pos8_basic = sum(1 for r in rows if r["insert"][7] in BASIC)
pos3_V     = sum(1 for r in rows if r["insert"][2] == "V")
spliced = [r for r in rows if r["splice"] == "ok" and r["species"] not in {"Scyliorhinus retifer"}]  # T24-7: the cDNA-only taxon has no scorable acceptor
pos6_basic_sp = sum(1 for r in spliced if r["insert"][5] in BASIC)
pos8_basic_sp = sum(1 for r in spliced if r["insert"][7] in BASIC)
forbidden = [r["species"] for r in rows
             if er_class(r["er"]) == "present" and charge(r["insert"])[2] == 0 and r["splice"] != "broken"]
n_broken = sum(1 for r in rows if r["splice"] == "broken")

INK, DIM, LINE, PANEL, HI = "#1a1a1a", "#8a9099", "#e3e6ea", "#f7f8fa", "#fff6e0"
ACC = "#b26b00"
BROKEN_BG = "#e3e4e6"
OUTLINE = "#9aa0a6"
OUTLINE_DARK = "#5f6368"

padL, padTop = 24, 128
nameW = 172
cladeW = 156
cellW = 24
gridW = cellW * 10
gapA = 16
netW, splW, erW = 46, 30, 118
rowH = 17
padTop = 186
x_up   = padL + nameW + cladeW
x_ins  = x_up + 26 + gapA
x_dn   = x_ins + gridW + gapA
x_net  = x_dn + 26 + 14
x_spl  = x_net + netW
x_er   = x_spl + splW + 8
W = x_er + erW + padL
H = None

def esc(s): return html.escape(str(s))
out = []
def add(s): out.append(s)

add(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="__H__" viewBox="0 0 {W} __H__" font-family="Helvetica,Arial,sans-serif">')
add(f'<rect width="{W}" height="__H__" fill="#ffffff"/>')

add(f'<text x="{padL}" y="30" font-size="17" font-weight="700" fill="{INK}">Figure 1.  A charged microexon in the Ca<tspan font-size="12" baseline-shift="-18%">V</tspan>1.3 (CACNA1D) domain-IV S2–S3 loop</text>')
CDNA_ONLY = {"Scyliorhinus retifer"}
assert CDNA_ONLY <= {r["species"] for r in rows}, "the cDNA-only taxon is not in the ledger"
assert len(CDNA_ONLY) == 1, "expected exactly one cDNA-only taxon"
add(f'<text x="{padL}" y="52" font-size="17" font-weight="700" fill="{INK}">across {N} gnathostome taxa '
    f'({N-len(CDNA_ONLY)} genome assemblies and one ampullary-organ cDNA)</text>')
add(f'<text x="{padL}" y="72" font-size="12" fill="{DIM}">The 30-nt in-frame cassette exon (10 residues) between the invariant anchors '
    f'<tspan font-family="monospace" fill="{INK}">IA[FY]KP</tspan> and '
    f'<tspan font-family="monospace" fill="{INK}">[GH]YF[SGACT]D[AS][WF]</tspan>,</text>')
add(f'<text x="{padL}" y="89" font-size="12" fill="{DIM}">inserted between human residues 1262 and 1263. Taxa in phylogenetic order.</text>')

lx, ly = padL, 106
add(f'<g font-size="12">')
for res, lab, dx in [("R", "Arg (+)", 0), ("K", "Lys (+)", 92), ("D", "Asp (−)", 184), ("E", "Glu (−)", 276)]:
    add(f'<text x="{lx+dx}" y="{ly}" font-family="monospace" font-size="15" font-weight="700" fill="{COL[res]}">{res}</text>')
    add(f'<text x="{lx+dx+16}" y="{ly}" fill="{DIM}">{lab}</text>')
add(f'<text x="{lx+380}" y="{ly}" fill="{DIM}">net = (K+R) − (D+E)</text>')
add(f'<rect x="{lx}" y="{ly+8}" width="16" height="12" fill="{BROKEN_BG}"/>')
add(f'<text x="{lx+22}" y="{ly+18}" fill="{DIM}">grey row = splice-disabled (pseudo-cassette, not translated); uncharged residues knocked-out:</text>')
add(f'<rect x="{lx+560}" y="{ly+6}" width="16" height="15" fill="{BROKEN_BG}"/>')
add(f'<text x="{lx+568}" y="{ly+18}" font-family="monospace" font-size="14" font-weight="600" text-anchor="middle" fill="#ffffff" stroke="{OUTLINE_DARK}" stroke-width="0.8" paint-order="stroke">L</text>')
add(f'<rect x="{lx}" y="{ly+26}" width="16" height="12" fill="{HI}" stroke="#e6dcbf" stroke-width="1"/>')
for _s in rich(lx+22, ly+36, 12, DIM, [
        ("t", "beige row = electroreception reported; evidence class from the ledger:"), ("sp", 8),
        ("m", "full", BASIC_COL), ("t", f'threshold ({AGG["ev_threshold"]})'), ("sp", 10),
        ("m", "full", BASIC_COL), ("t", f'physiology ({AGG["ev_physiology"]})'), ("sp", 10),
        ("m", "full", BASIC_COL), ("t", f'organ described ({AGG["ev_organ"]})'),
    ])[0]: add(_s)
for _s in rich(lx+22, ly+53, 12, DIM, [
        ("m", "half", ACC), ("t", "untested"), ("sp", 16),
        ("m", "open", DIM), ("t", "absent (clade-level inference; see Methods)"),
    ])[0]: add(_s)
add('</g>')

grp_label = {"fish": "Fishes (root of gnathostomes)", "tetrapod": "Tetrapods",
             "mammal": "Mammals (excl. Cetartiodactyla)", "cetart": "Cetartiodactyla"}
def clade_group(clade):
    # Predicates follow the English clade values of the ledger (see docs/figures.md).
    if clade.startswith(("Cetartiodactyla", "Hippopotamidae", "Mysticeti", "Odontoceti")): return "cetart"
    if clade in {"Elasmobranchii"} or "Actinopterygii" in clade or "Teleostei" in clade or "Sarcopterygii" in clade: return "fish"
    if clade in {"Amphibia (Urodela)", "Squamata", "Aves"} or "Amphibia" in clade: return "tetrapod"
    return "mammal"

# Guard: a clade that falls through to the "mammal" default must be one of the intended mammal clades.
_MAMMAL_OK = ("Monotremata", "Marsupialia", "Rodentia", "Primates",
              "Proboscidea", "Xenarthra", "Chiroptera", "Carnivora")
_unknown = sorted({r["clade"] for r in rows
                   if clade_group(r["clade"]) == "mammal" and not r["clade"].startswith(_MAMMAL_OK)})
assert not _unknown, "clade fell through to the mammal default: %s" % _unknown
n_grp = len({clade_group(r["clade"]) for r in rows})

hy = padTop - 10
add(f'<text x="{padL}" y="{hy}" font-size="11" fill="{DIM}">species</text>')
add(f'<text x="{padL+nameW}" y="{hy}" font-size="11" fill="{DIM}">common name</text>')
for i in range(10):
    cx = x_ins + i * cellW
    inv = (i + 1) in shaded
    if inv:
        add(f'<rect x="{cx-1}" y="{padTop-4}" width="{cellW}" height="{rowH*(N+n_grp)+8}" fill="{PANEL}"/>')
    add(f'<text x="{cx+cellW/2}" y="{hy}" font-size="11" text-anchor="middle" '
        f'fill="{ACC if inv else DIM}" font-weight="{700 if inv else 400}">{i+1}</text>')
add(f'<text x="{x_net+netW-4}" y="{hy}" font-size="11" text-anchor="end" fill="{DIM}">net</text>')
add(f'<text x="{x_er}" y="{hy}" font-size="11" fill="{DIM}">electroreception</text>')

y = padTop + 12
last_grp = None
for r in rows:
    ins = r["insert"]; net = charge(ins)[2]; ok = r["splice"] != "broken"  # NA (cDNA) is not splice-disabled
    grp = clade_group(r["clade"])
    if grp != last_grp:
        add(f'<text x="{padL}" y="{y+2}" font-size="10.5" font-weight="700" fill="{ACC}" letter-spacing="0.4">{esc(grp_label[grp])}</text>')
        last_grp = grp; y += rowH
    if not ok:
        add(f'<rect x="{padL-4}" y="{y-12}" width="{W-2*padL+8}" height="{rowH}" fill="{BROKEN_BG}"/>')
    elif er_class(r["er"]) == "present":
        add(f'<rect x="{padL-4}" y="{y-12}" width="{W-2*padL+8}" height="{rowH}" fill="{HI}" opacity="0.55"/>')
    add(f'<text x="{padL}" y="{y}" font-size="12" font-style="italic" fill="{INK}">{esc(r["species"])}</text>')
    _cn = COMMON[r["species"]]; _cn = _cn[:1].upper() + _cn[1:]
    add(f'<text x="{padL+nameW}" y="{y}" font-size="10.5" fill="{DIM}">{esc(_cn)}</text>')
    add(f'<text x="{x_up}" y="{y}" font-family="monospace" font-size="13" fill="{DIM}">…KP·</text>')
    row_op = BROKEN_DIM if not ok else 1.0
    for i, a in enumerate(ins):
        cx = x_ins + i * cellW
        if a in COL:
            add(f'<text x="{cx+cellW/2}" y="{y}" font-family="monospace" font-size="14" font-weight="700" '
                f'text-anchor="middle" fill="{COL[a]}" opacity="{row_op}">{a}</text>')
        elif not ok:
            add(f'<text x="{cx+cellW/2}" y="{y}" font-family="monospace" font-size="14" font-weight="600" '
                f'text-anchor="middle" fill="#ffffff" stroke="{OUTLINE_DARK}" stroke-width="0.8" paint-order="stroke">{a}</text>')
        else:
            add(f'<text x="{cx+cellW/2}" y="{y}" font-family="monospace" font-size="14" font-weight="500" '
                f'text-anchor="middle" fill="{INK}">{a}</text>')
    add(f'<text x="{x_dn}" y="{y}" font-family="monospace" font-size="13" fill="{DIM}">·[GH]…</text>')
    net_s = f"({net:+d})" if not ok else f"{net:+d}"
    fw = 700 if (ok and net > 0) else 400
    add(f'<text x="{x_net+netW-4}" y="{y}" font-family="monospace" font-size="12.5" text-anchor="end" '
        f'fill="{INK if ok else DIM}" font-weight="{fw}">{net_s}</text>')
    if not ok:
        add(cross(x_spl + 7, y - 4.3, ACC))
    kind, cc, tx = {"present": ("full", BASIC_COL, "reported"),
                    "untested": ("half", ACC, "untested"),
                    "absent":   ("open", DIM, "absent")}[er_class(r["er"])]
    add(marker(kind, x_er + 5, y - 4, cc))
    add(f'<text x="{x_er+16}" y="{y}" font-size="10.5" fill="{DIM}">{tx}</text>')
    y += rowH

add(f'<line x1="{padL}" y1="{padTop-4}" x2="{W-padL}" y2="{padTop-4}" stroke="{LINE}"/>')
add(f'<line x1="{padL}" y1="{y-rowH+6}" x2="{W-padL}" y2="{y-rowH+6}" stroke="{LINE}"/>')

cy = y + 18
inv_s = "·".join(map(str, invariant)); var_s = "·".join(map(str, variable))
_shaded_s = "·".join(map(str, shaded))
caps = [
  ([("t", f"Shaded columns = the conserved core: positions {_shaded_s} (Val / basic / basic). "
          f"No position is invariant across all {N} taxa.")], INK),
  ([("t", f'Position 3 = Val in {AGG["pos3_V"]}/{N}; positions 6 and 8 basic in {AGG["pos6_basic"]}/{N} '
          f'and {AGG["pos8_basic"]}/{N} (splice-intact taxa only: {pos6_basic_sp}/{len(spliced)}, '
          f'{pos8_basic_sp}/{len(spliced)}).')], INK),
  ([("t", f'The core is intact in all {AGG["core_ok_present"]} of {AGG["present"]} taxa with a reported '
          f'electroreceptive organ; the {len(AGG["core_break"])} taxa that break it all lack the organ.')], INK),
  ([("t", f'Splice-disabled (pseudo-cassette) taxa: {AGG["n_broken"]}/{N}, all within Muroidea '
          f'— a single loss of the splice acceptor.')], INK),
  (([("t", "The cell "), ("chev", "L", INK),
     ("t", "electroreception present, net ≤ 0"), ("chev", "R", INK),
     ("t", f' is empty: {AGG["present_net_pos"]} of {AGG["present"]} present taxa carry net > 0;')], INK)
   if not forbidden else ([("t", "WARNING: forbidden cell filled: " + ", ".join(forbidden))], "#c0392b")),
  ([("t", f'{AGG["n_le0"]} of {N} taxa sit at net ≤ 0 and none of them is classified present.')], INK),
  ([("t", "Net charge is a summary statistic, not a functional measurement; sequence presence in a genome "
          "is not proof of transcript incorporation.")], DIM),
]
for i, (_parts, _fill) in enumerate(caps):
    for _s in rich(padL, cy + i * 17, 11, _fill, _parts)[0]: add(_s)

add('</svg>')
H = int(cy + (len(caps) - 1) * 17 + 22)
open(OUT, "w", encoding="utf-8").write("\n".join(out).replace("__H__", str(H)))
print(f"wrote {OUT} ({N} taxa / splice-disabled text opacity={BROKEN_DIM}{' '+DIM_TAG if DIM_TAG else ''}). "
      f"checked: sequence net == ledger net and pos columns for all {N} rows."
      f" canvas={W}x{H} invariant positions={invariant} (shaded={shaded})"
      f" present/absent/untested={AGG['present']}/{AGG['absent']}/{AGG['untested']}"
      f" evidence(threshold/physiology/organ)={AGG['ev_threshold']}/{AGG['ev_physiology']}/{AGG['ev_organ']}"
      f" net<=0={AGG['n_le0']}/{N}"
      f" forbidden cell={'empty' if not forbidden else forbidden}")
