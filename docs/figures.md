# Figures (area: figures)

Six scripted figures of the paper are regenerated from the repository data:
Figure 1, Figure 3 and Supplementary Figures 1-4. (Figure 2 is a PyMOL raster image; its
rendering script is not part of this repository.)

```
bash scripts/figures/run.sh          # data -> results/figures/*.svg, then md5 check
MAKE_PDF=1 bash scripts/figures/run.sh   # also writes results/figures/pdf/*.pdf (needs cairosvg)
```

Requirements: Python 3 standard library only (SVG step). The optional PDF step needs the
third-party package `cairosvg` (and Cairo).
Run order: the junctions area must have written `results/junctions/tissue_table.json`
(input of Sup. Fig. 4) before this area runs; `TISSUE_JSON=<path>` overrides the location.
Other overrides: `LEDGER52`, `DNA_LEDGER52`, `PARALOG_TSV`, `FIG_OUT_DIR`, `FIG_CHECK_MD5=0`.

`run.sh` prints `GUARD_SUMMARY` lines for three stages (inputs, generate, md5) and exits
non-zero if an input is missing, a generator fails, an output is empty, or an SVG differs
from `data/figures/reference_svg_md5.tsv`.

## Outputs and equivalence

Every SVG written by the repository generators is byte-identical to the delivered SVG
(figure set v1.3, 2026-09-04; for Sup. Figs. 1-3 the SVGs re-issued on 2026-09-29: Sup. Fig. 2
cites Vilstrup et al. 2011, Sup. Figs. 1 and 3 carry the text corrections listed under
"Changes of 2026-09-29" below). The original generators were also re-run on copies of their
original (Japanese-valued) inputs and give the same md5.

| output (results/figures/) | generator | original output md5 | repo output md5 |
|---|---|---|---|
| Figure1_microexon_alignment.svg | make_fig1_paper.py | ed813d67090cf79b99865188b7d5e1de | ed813d67090cf79b99865188b7d5e1de |
| Figure3_model.svg | make_fig3_model.py | e98d79d0fc3c53f9936711168ce3fa85 | e98d79d0fc3c53f9936711168ce3fa85 |
| SupFigure1_dna_alignment.svg | make_dna_fig.py | 9724e74eb2332d6477836c17da9a368a | 9724e74eb2332d6477836c17da9a368a |
| SupFigure2_cetartiodactyl_tree.svg | make_supfig2_tree.py | e7dd3073dc12f850c0d2184a58dbe4bd | e7dd3073dc12f850c0d2184a58dbe4bd |
| SupFigure3_teleost_paralogy.svg | make_paralog_fig.py | a11a20dec8f016b0427cb581ca279ec3 | a11a20dec8f016b0427cb581ca279ec3 |
| SupFigure4_human_tissue_rates.svg | make_supfig4_bars.py | ebac28539341712596eeff696091daa8 | ebac28539341712596eeff696091daa8 |

The Sup. Fig. 2 SVG delivered on 2026-09-04 (md5 fa44aa3940c095566c08580caa565ee3) cites
"Xiong et al. 2011"; it is superseded and is not a target.

### Changes of 2026-09-29 (Sup. Figs. 1 and 3)

The submission generators of Sup. Figs. 1 and 3 were corrected on 2026-09-29 and the same text
changes were applied to `make_dna_fig.py` and `make_paralog_fig.py` here (no data change):

* Sup. Fig. 1, legend: the line "— no sequence — : genome not available ..." is drawn only when a
  row actually lacks sequence (none in the 52-row ledger), and one line lower (y+102), so it can no
  longer overlap the cDNA legend line.
* Sup. Fig. 1, footnote: "Genomic DNA obtained for 52/52 taxa ... read from Nimpf 2019 Fig. 4J" ->
  "Cassette sequence obtained for 52/52 taxa (51 from genome assemblies, 1 from a cDNA record) ...
  its sequence is from the ampullary-organ cDNA MF959522.1 (Bellono et al. 2018)".
* Sup. Fig. 3, footnote: "Teleost orders in the 6-order panel of Fig. 1: 6." -> "(five of the six
  teleost orders in the panel of Fig. 1)".

The superseded md5s (figure set v1.3, 2026-09-04) were bd4f95e4cb0396fd32e13d63b089f914
(Sup. Fig. 1) and 4d9c16e03ef85c4accd2cbf826bba7ec (Sup. Fig. 3). The new targets in
`data/figures/reference_svg_md5.tsv` are the md5s of the re-issued submission SVGs
(SupFig1_T15T16_20260929.svg, SupFig3_T17_20260929.svg), and the repository output is
byte-identical to both.

PDFs: `svg_to_pdf.py` makes the submission PDFs with the same call the submission build used
(`cairosvg.svg2pdf(url=svg, write_to=pdf)`; names Fig1.pdf, Fig3.pdf, SupFig1-4.pdf). The PDFs
were **not regenerated** while building this repository (cairosvg was not available in the build
environment); PDFs embed a creation date and are not byte-reproducible in any case.

## Changes relative to the original generators

Only (a) paths and (b) Japanese literal keys were changed; comments and messages were
translated to English.

* Paths: inputs are read from `data/...` (repo-relative, resolved from `__file__`, overridable by
  environment variable); outputs default to `results/figures/`. The generators no longer `chdir`.
* Ledger values: the ledger category values are English (mapping applied by the ledger area).
  Predicates were rewritten to the English values:
  * `er_class()` (fig_common.py): `present (validated)` and `present` -> present, `untested` ->
    untested, `absent` -> absent. A value outside these four now raises an error (originally any
    other value silently became "absent"); this guard does not change any output.
  * `r["er"].startswith(<present in Japanese>)` -> `er_class(r["er"]) == "present"` (Fig. 1, Sup. Fig. 1).
  * `clade_group()` (Fig. 1, Sup. Fig. 1): Cetartiodactyla / Hippopotamidae / Mysticeti /
    Odontoceti -> Cetartiodactyla band; Elasmobranchii, Actinopterygii*, Teleostei*,
    Sarcopterygii* -> fishes; Amphibia*, Squamata, Aves -> tetrapods; everything else -> mammals,
    guarded by the prefix list Monotremata, Marsupialia, Rodentia, Primates, Proboscidea,
    Xenarthra, Chiroptera, Carnivora.
  * Sup. Fig. 3: teleost clade values are those containing `Teleostei`.
* `tr` and `charge` come from `scripts/common/seqtools.py`, a verbatim copy of the functions in
  the cassette-locus package helper (`lib/_common.py`); identical for all 125 A/C/G/T/N codons.
* fig_metrics.py: the four CJK punctuation keys of the width tables are written as `\u` escapes
  (same characters, same values).
* Fig. 1: the text of the failure branch (drawn only if an electroreceptive taxon had net <= 0)
  now reads "WARNING: forbidden cell filled"; it is not drawn with the current data.
* Sup. Fig. 4 (only substantive rewrite): the original parsed the table of manuscript section 2.5
  (markdown). The repository version reads `results/junctions/tissue_table.json` (schema of
  `t6_tissue_table.py`) and prints `round(100*positive/total, 1)` %, which reproduces the
  manuscript's one-decimal values (the JSON `rate_pct` has two decimals, e.g. 1.82, and 0.15
  would round to 0.1 in floating point, while 1/655 = 0.153 gives 0.2 as printed). GTEx tissue
  names are mapped to the manuscript display labels by the `LABEL` table in the generator
  (e.g. "Brain - Putamen (basal ganglia)" -> "Brain — putamen",
  "Brain - Anterior cingulate cortex (BA24)" -> "Brain — anterior cingulate (BA24)"). With the
  tissue table of the original analysis the SVG is byte-identical, so there is no label difference.
* data/paralogs/paralog_final.tsv: the free-text `evidence` column and one `locus` suffix were
  translated (e.g. "RefSeq annotation; exonA->exonC joined directly (300nt)",
  "within RefSeq cacna1db region (61.06-61.13Mb); 2852nt between anchors",
  "NC_030416.2-related"). On 2026-09-29 the two *Ictalurus* `locus` values were corrected in the
  repository copy ("NC_030416.2-related" -> NC_030436.2 / NC_030420.2; see `docs/paralogs.md`).
  No column read by the generator (species, order, paralog, state, cassette_aa) was changed, and
  Sup. Fig. 3 is byte-identical with the corrected and the uncorrected table.

## Figures: inputs and printed numbers

Values are for the current data (52-taxon ledger).

### Figure 1 — make_fig1_paper.py
Input: `data/ledger/ledger52.tsv` (columns species, clade, insert, pos1..pos10, net, er, splice,
er_evidence). Asserts that the net charge recomputed from `insert` equals the ledger `net`
column and that pos1..pos10 match the sequence for all rows.

| printed | value | computed from |
|---|---|---|
| taxa; genome assemblies + one cDNA | 52; 51 + 1 | row count; minus the cDNA-only taxon (typed: Scyliorhinus retifer) |
| evidence classes (legend) | threshold 3, physiology 1, organ described 9 | `er_evidence` of present rows |
| position 3 = Val; positions 6 / 8 basic | 51/52; 52/52, 49/52 | insert column |
| splice-intact only | 46/46, 44/46 | rows with splice = ok, excluding the cDNA-only taxon (corrected 2026-09-29) |
| core intact in all present taxa | 13 of 13; 3 taxa break the core | present rows; core = V at 3, K/R at 6 and 8 |
| splice-disabled taxa | 5/52 (all Muroidea) | splice = broken |
| present taxa with net > 0 | 13 of 13 | net recomputed |
| taxa at net <= 0, none present | 27 of 52 | net recomputed |
| per-row net and marker | each row | insert, er |

### Figure 3 — make_fig3_model.py
Input: `data/ledger/ledger52.tsv` via `ledger_counts()`.
Computed: core 51/52, 52/52, 49/52; intact in 13/13 present taxa; net range -1 ... +4;
Muroidea 5 spp.; 13/13 present taxa with net > 0; 27/52 taxa at net <= 0.

### Supplementary Figure 1 — make_dna_fig.py
Input: `data/ledger/dna_ledger52.tsv` (cassette_aa, cassette_dna, er, splice). Asserts every
30-nt sequence translates to `cassette_aa`.
Computed: per-row codons, colours and net; 52/52 rows with DNA; 1 cDNA row (no splice sites
shown); 5 Muroidea rows with the acceptor lesion.

### Supplementary Figure 2 — make_supfig2_tree.py
Input: `data/ledger/ledger52.tsv`. 15 Cetartiodactyla tips; per-tip cassette, net (recomputed)
and electroreception marker; ledger size 52; evidence classes 3 / 1 / 9 of 13 present taxa.

### Supplementary Figure 3 — make_paralog_fig.py
Inputs: `data/paralogs/paralog_final.tsv`; `data/ledger/ledger52.tsv` (teleost clade values only).
Computed: cassette sequences and net of cacna1da (+4, +2, +2, +2); state of cacna1db
(cassette-); "all five teleost orders analysed for paralogy" (distinct `order` values);
"Teleost orders in the 6-order panel of Fig. 1: 6" (distinct ledger clade values containing
Teleostei; see caveats).

### Supplementary Figure 4 — make_supfig4_bars.py
Input: `results/junctions/tissue_table.json` (junctions area). 13 tissues, 6 brain; per tissue
positive / total and rate (max Brain — cerebellar hemisphere 7/250 = 2.8%, min Muscle — skeletal
1/881 = 0.1%); positives sum to 34 (= `samples_distinct`).

## Hard-coded content that remains inside the generators

These are typed in the code, not computed from repository data:

* Fig. 1: cDNA-only taxon (Scyliorhinus retifer, GenBank MF959522.1); core positions 3, 6, 8;
  "inserted between human residues 1262 and 1263"; anchor motifs `IA[FY]KP` and
  `[GH]YF[SGACT]D[AS][WF]`; "all within Muroidea — a single loss of the splice acceptor";
  English common names (COMMON); splice-disabled text opacity 0.33.
* Fig. 3: example decapeptide of panel A (schematic); "inclusion ratio 0.06–0.08%; detected in at
  most 2.8% of samples, cerebellar hemisphere" (human junction results, produced by the junctions
  area); node labels "net +2/+3" (ancestral), "net 0" (therian stem), "net +1" (delphinid stem,
  platypus and dolphin cards); "five independent origins"; "AG→GG"; "Bellono 2017".
* Sup. Fig. 1: splice-site dinucleotides of the five Muroidea (acceptor GG, donor GT; Mus donor TG)
  in `LESION` (from the splice geometry analysis); the "no sequence" row text citing
  Nimpf 2019 Fig. 4J (drawn only for a row without sequence; none in the ledger); the footnote
  sentence about Scyliorhinus retifer (MF959522.1, Bellono et al. 2018).
* Sup. Fig. 2: the tree topology (`TREE`); "88.3% ML / 0.993 PP"; thresholds "4.6 µV/cm;
  Czech-Damal 2012" and "2.4–5.5 µV/cm; Hüttner 2023"; the Q→K gain mark placed on the
  Delphinidae stem by name; "raises net charge to +1".
* Sup. Fig. 3: `META` (common name, order, and electroreception "reported / not reported" for the
  six teleosts — not read from the ledger); "resolved in four of them"; "net 0" for cacna1db rows;
  Oncorhynchus footnote "LCVEKKDRDP, net 0" (matches the TSV but is typed).
* Sup. Fig. 4: tissue display labels (`LABEL`); expected tissue count 13; axis ticks 0–3%.

## Caveats found while rebuilding (figure content, not reproducibility)

The three caveats below concern the SVGs of figure set v1.3 and were corrected in the re-issue of
2026-09-29 (see "Changes of 2026-09-29"); the "Mormyridae"/unlabeled "Teleostei" composition of the
six-order count is unchanged.

* Sup. Fig. 1, legend: two legend lines are drawn at the same position (x=24, y=163): "no flanking
  lower-case pair = ... cDNA record ... (1 row)" and "— no sequence — : genome not available (AA
  from a published figure)". The second line refers to rows without DNA, of which there are none
  in the 52-row ledger. The texts overlap in the delivered SVG and therefore in SupFig1.pdf.
* Sup. Fig. 1, footnote: "Genomic DNA obtained for 52/52 taxa" counts the Scyliorhinus retifer
  cDNA row as genomic, and the next sentence says its residues "are read from Nimpf 2019 Fig. 4J",
  while Fig. 1 and the legend of Sup. Fig. 1 describe it as an ampullary-organ cDNA
  (GenBank MF959522.1).
* Sup. Fig. 3: the "6-order panel" count is the number of distinct teleost clade values in the
  ledger. It includes "Teleostei (Mormyridae)" (a family) and the unlabeled "Teleostei" row
  (Oncorhynchus mykiss, Salmoniformes); the sentence also prints the same number twice.

## Provenance

Original paths are relative to the mission folder unless stated; Japanese parts of folder names
are replaced by a description in angle brackets.

| repo file | original path | original md5 |
|---|---|---|
| scripts/figures/fig_common.py | T5_CACNA1D_KKER_20260830/_build/fig_common.py | a21f45a3fbfd9f92d3ed60cc3c516efc |
| scripts/figures/fig_metrics.py | T5_CACNA1D_KKER_20260830/_build/fig_metrics.py | e2ffef1e10727561e538613542d031da |
| scripts/figures/make_fig1_paper.py | T5_CACNA1D_KKER_20260830/_build/make_fig1_paper.py | a59e8255980f70b9b78994f58b1c7df8 |
| scripts/figures/make_fig3_model.py | T5_CACNA1D_KKER_20260830/_build/make_fig3_model.py | 2d401750183f61de359dfe0d1ec83711 |
| scripts/figures/make_dna_fig.py | T5_CACNA1D_KKER_20260830/_build/make_dna_fig.py (patched 2026-09-29, legend/footnote) | 7d0cd15db88ae4f34a39d4327ef60809 (before the patch: 67e813107da6c21a27eaba53a0cbc120) |
| scripts/figures/make_supfig2_tree.py | T5_CACNA1D_KKER_20260830/_build/make_supfig2_tree.py (patched 2026-09-29, Vilstrup) | a56e22d8bbc4ee38c70e6e0138caea09 |
| scripts/figures/make_paralog_fig.py | T5_CACNA1D_KKER_20260830/_build/make_paralog_fig.py (patched 2026-09-29, order count) | ae61d760a0b387051bbeee5265718304 (before the patch: e696c79bb1f769a8d9f836ecf2e74ca3) |
| scripts/figures/make_supfig4_bars.py | outside the mission folder: figure deliverables of 2026-09-03, _build/make_supfig4_bars.py (read the manuscript v1.3 of 2026-09-04, md5 3fec67511c148191d2f46d02e50fdee9) | 5cac26cddd25d81ef7e23e90d825c9c3 |
| scripts/figures/svg_to_pdf.py | paper folder _build/build_editing_package.py (figure-to-PDF block only) | 66e565320ac1707aafe54b5d2383a76b |
| scripts/common/seqtools.py | T7_&lt;cassette-locus package&gt;/lib/_common.py (CODON, rc, tr, charge only) | 8ebcd50fd51b3bf75cbee6d061abad05 |
| data/paralogs/paralog_final.tsv | T9_&lt;teleost paralog cassette scan&gt;/results/paralog_final.tsv (evidence/locus text translated) | e00224fa272e8f7066020619df9f7a29 |
| data/figures/reference_svg_md5.tsv | md5 of the delivered SVGs (figure set v1.3, 2026-09-04; Sup. Figs. 1-3 re-issued 2026-09-29) | - |
| (input, ledger area) data/ledger/ledger52.tsv | T5_CACNA1D_KKER_20260830/_build/fig_ledger52.tsv (values translated) | cc74cb25017a423dd0fc4da8283f2417 |
| (input, ledger area) data/ledger/dna_ledger52.tsv | T5_CACNA1D_KKER_20260830/_build/dna_ledger52.tsv (values translated) | 247cfc6983b72d9f55330108f286754a |
| (input, junctions area) results/junctions/tissue_table.json | T5_CACNA1D_KKER_20260830/_build/t6_tissue_table.json (used for testing) | 6091e04b19a33ec77237e37bc6e35192 |

Repo md5 of data/paralogs/paralog_final.tsv: ab3b0cb3af5ab51f396a083ba2dddf7c (73da2020ee84018167b5464ff40fdf74
before the 2026-09-29 *Ictalurus* locus correction).
