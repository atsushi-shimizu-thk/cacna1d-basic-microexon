# figures_v2: figures of the manuscript submitted to the Journal of Molecular Evolution (version 2)

`figures_v2/` holds the scripts that draw the six figures of the resubmitted manuscript and the submitted SVG files
of the five scripted figures. The figures of version 1 (`scripts/figures/`, `results/figures/`) belong to the earlier
manuscript and are unchanged.

## Running

```
bash figures_v2/run.sh
```

Python 3 standard library only. Fig. 1 and Figs. S1-S4 are regenerated into a temporary folder and compared byte for
byte with `figures_v2/svg/` (whose md5 equal those recorded when the figures were made on 2026-12-03); every file of `figures_v2/` is checked against `figures_v2/MANIFEST.tsv`; and every text
element of the regenerated figures must end inside the canvas (`check_text_fit.py`). The PNG and PDF versions
submitted with the manuscript were made from these SVG files with cairosvg (`svg2png`, scale 3; `svg2pdf`).
`reproduce/run_offline.sh` runs this check.

## Which script draws which figure, from which input

| figure (manuscript) | script (`figures_v2/scripts/`) | inputs |
| :-- | :-- | :-- |
| Fig. 1 (52 taxa: topology, changes at position 5, Mammalia marginal probabilities, decapeptides) | `make_fig1_v1.py` | `data/ledger/ledger52.tsv`; `rerun/results/run/tree52_timetree.nwk`; `rerun/results/run/decision_table.tsv` |
| Fig. 2 (insertion point in the structure of human CaV1.3, PDB 7UHF) | `scripts/structure/make_fig2.py` of version 1 (PyMOL) | `data/structure/`; the submitted Fig. 2 has the same pixels as `results/structure/Figure2_insertion_point.png` with the (fully opaque) alpha channel removed |
| Fig. S1 (detection of the microexon junctions in human tissues, GTEx v8) | `make_figS1_v1.py` | `results/junctions/tissue_table.json` |
| Fig. S2 (nucleotide sequence of the microexon in the 52 taxa, with the flanking dinucleotides) | `make_figS2_v1.py` | `data/ledger/dna_ledger52.tsv`; `rerun/results/run/tree52_timetree.nwk` |
| Fig. S3 (the microexon in the two cacna1d paralogs of five teleosts) | `make_figS3_v1.py` | `data/paralogs/paralog_final.tsv` |
| Fig. S4 (the microexon, its net charge and electroreception in the 15 cetartiodactyls) | `make_figS4_v1.py` | `data/ledger/ledger52.tsv`; `rerun/results/run/tree52_timetree.nwk` |

Shared modules: `fig_common.py` (colours, layout), `fig_metrics.py` (font advance widths), `names_v1.py` (taxon
names; the skate is labelled *Leucoraja erinaceus*, the current NCBI Taxonomy name, while the analysis files keep the
spelling used when the data were assembled), `seqtools.py`. The tree and the decision table read by the scripts are the
outputs of `rerun/` (identical md5).
