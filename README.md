# cacna1d-basic-microexon

Code, input tables and outputs for the manuscript
**"The CaV1.3 IVS2–S3 microexon is conserved across jawed vertebrates and positively charged in monotremes and delphinids"**
(Atsushi Shimizu; submitted to the *Journal of Molecular Evolution*).
Version 1 of this record accompanied an earlier version of the manuscript; section numbers in `docs/` other than
`docs/rerun.md` refer to that version.

The manuscript is currently unpublished. This repository is the archived record of the analyses it reports.
Every number in the manuscript is meant to be regenerated from this repository; `reproduce/run_offline.sh`
re-runs all offline stages from the stored inputs and checks the outputs against the values printed in the text.

## Layout

```
data/ledger/      52-taxon ledger (cassette sequence, charges, electroreception status), Table S1 source, first-pass scan intervals
data/junctions/   Snaptron splice-junction tables (GTEx v8, SRAv3h, SRAv1M) and CACNA1D / Cacna1d locus sequence slices
data/paralogs/    teleost cacna1d paralog calls: miniprot GFFs, NCBI gene regions, genome slices, assignments
data/anchors/     per-taxon locus slices and miniprot GFFs for the anchor audit and the core-free rescan
data/neutral/     introns flanking the cassette (8 taxa, with assembly and coordinates) for the Muroidea neutral expectation
data/figures/     md5 of the submitted figure SVGs (regression check)
data/structure/   the four deposited CaV1.3 mmCIF files (RCSB PDB, as retrieved) and UniProt transmembrane segments
scripts/<area>/   analysis scripts; scripts/<area>/run.sh runs one area
results/<area>/   outputs of run.sh (committed, so they can be read without running anything)
docs/<area>.md    what each script does and which manuscript numbers it produces
reproduce/        run_offline.sh: all areas in order
tools/            scrub_check.py
rerun/            version 2: HyPhy re-run (15 taxa), Mk ancestral states, test of correlated evolution (docs/rerun.md)
figures_v2/       version 2: scripts and submitted SVG of the figures of the resubmitted manuscript (docs/figures_v2.md)
scripts/retrieval/ fetch_public_data.sh: re-download the public inputs (not run by run_offline.sh)
```

## Running

Python 3 and bash. The structure area also needs numpy; `mkdssp` and `pymol-open-source` are optional
(without them the stored DSSP files and PyMOL rows are used and Figure 2 is not re-rendered; the script says so).
Every other area uses the standard library only. No network access is needed.

```
bash reproduce/run_offline.sh
```

Each stage prints a `GUARD_SUMMARY` line and exits non-zero on any failure or when nothing was processed.
Figure 2 is drawn from the deposited structure by `scripts/structure/make_fig2.py` (PyMOL).
The six other scripted figures are regenerated as SVG and compared by md5 with the submitted versions
(`MAKE_PDF=1 bash scripts/figures/run.sh` also writes PDFs if `cairosvg` is installed).

| area | manuscript | docs |
| :-- | :-- | :-- |
| ledger | Abstract; §2.1, §2.6–2.10; Tables 1, 3–5; §4 item 1; §5.1–5.3; Table S1 | `docs/ledger.md` |
| junctions | §2.5 and Table 2; §2.7 (mouse); §5.7, §5.8 (destructive tests); Supplementary Note 1 | `docs/junctions.md` |
| paralogs | §2.7 (teleosts), §4 item 10, §5.6; Supplementary Note 2 | `docs/paralogs.md` |
| anchors | §5.4–5.5 (anchor audit, core-free rescan) | `docs/anchors.md` |
| neutral | §2.7 (Muroidea), §3.4, §4 item 7, §5.11; Supplementary Note 1 (neutral expectation) | `docs/neutral.md` |
| figures | Figs. 1 and 3; Sup. Figs. 1–4 | `docs/figures.md` |
| structure | §2.3 (structural context), §5.12, Fig. 2; Supplementary S4.6 | `docs/structure.md` |
| figures_v2 (version 2) | Figs. 1, S1–S4 of the resubmitted manuscript (Fig. 2: structure area) | `docs/figures_v2.md` |
| rerun (version 2) | Table 4; Tables S2–S5; Results and Methods on ancestral states, correlated evolution and tests of selection | `docs/rerun.md` |

Retrieval of public data (genome assemblies, Snaptron queries, PDB entries) is not needed to reproduce the numbers
from the stored inputs; see `docs/retrieval.md`.

## Status of this repository

Version 2 (December 2026) adds `rerun/`: the analyses re-run in November 2026 for the resubmitted manuscript, with their scripts, inputs, logs and outputs (`docs/rerun.md`), and `figures_v2/`: the scripts and submitted SVG files of its figures (`docs/figures_v2.md`). Besides these, version 2 changes this README, `reproduce/run_offline.sh` and four files corrected for the primate topology (see Corrections to shipped inputs); every other file is byte-identical to version 1 as published on GitHub (commit 3fd64a0; the list is in `docs/rerun.md`). `docs/retrieval.md` and `scripts/retrieval/` describe how the shipped public inputs were obtained and how to download them again (not needed to reproduce the numbers).

## Corrections to shipped inputs

- data/ledger/ledger52.tsv: *Scyliorhinus retifer* `splice` set to `NA` on 2026-09-29 (cDNA record; acceptor not scorable); the original read `ok` (docs/ledger.md)
- data/paralogs/paralog_final.tsv: Ictalurus locus label corrected 2026-09-29; the original read NC_030416.2-related (chromosome 1)
- data/ledger/tree52.nwk, results/ledger/sankoff52.json, results/ledger/branch_opportunity_panel52.json, docs/ledger.md: corrected 2026-11-20 (version 2); version 1 grouped the three primates as (Homo, (Pongo, Macaca) Hominidae) Primates, version 2 as ((Homo, Pongo) Hominidae, Macaca) Catarrhini. In the parsimony results only the node name changes (docs/rerun.md, Change of 2026-11-20)

## Licence

Code: MIT (`LICENSE`). Data and results: CC BY 4.0 (`DATA_LICENSE.md`).
