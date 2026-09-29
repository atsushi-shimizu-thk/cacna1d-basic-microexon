# Paralogs area

Assignment of the teleost *cacna1d* paralogs (Ts3R: *cacna1da* / *cacna1db*) and presence of the basic
microexon (cassette) on each paralog, for five teleost orders. Manuscript: main §2.7 (teleost paragraph),
§4 item 10, §5.6 and the tools table (§5, miniprot); Supplementary Note 2 (S2.1) and the Sup. Fig. 3 legend.

Run: `bash scripts/paralogs/run.sh` (Python 3 standard library only; bash 3.2 compatible; no network).
Writes `results/paralogs/`, prints one `GUARD_SUMMARY` line per stage, exits non-zero if any stage fails.
Paths are repo-relative; override with `PARALOGS_DATA_DIR`, `PARALOGS_RESULTS_DIR`. Setting
`PARALOGS_MANUSCRIPT_DIR` to a folder holding `main_final.md` and `supp_final.md` makes `check_values.py`
also confirm that every printed text in the map below occurs in the manuscript (17/17 found at build time).

Whole genomes are not shipped. The offline steps read (i) the miniprot GFF outputs, (ii) the annotated
gene intervals and (iii) 20 genome slices that contain every interval a number depends on
(`data/paralogs/slices/SLICES.tsv`: assembly, contig, chromosome, 0-based offset, start, end, length,
md5 of the slice sequence, md5 of the whole-genome file; each slice was verified identical to the genome
substring with `make_slices.py verify`, 20/20). A slice loader refuses any coordinate outside a shipped slice.

## Pipeline

| step | script | offline | what it does | inputs | outputs |
| :-- | :-- | :-- | :-- | :-- | :-- |
| 1 | `paralog_cassette.py` | yes | *Electrophorus*, *Ictalurus* (both paralogs annotated): reads the `gene=cacna1da/cacna1db` interval from the RefSeq GFF3, finds the S2-S3 anchor pair (`…IA[FY]KP` / `[GH]YF[SGACT]DA[WF]`) in the gene, tests the inter-anchor interval for an AG-(30 nt, no stop)-GT window with V3, K6, R8 and net >= +1 | `refseq_gene_lines/*.gff`, `slices/{Electrophorus_electricus,Ictalurus_punctatus}.fa.gz` | `paralog_cassette.tsv` (original format), `paralog_cassette_detail.tsv` (additive: coordinates, inter-anchor length that the original printed to stdout only) |
| 2 | `resolve_db_from_gff.py <Species>` | yes | *Danio*, *Oryzias*, *Oncorhynchus*: for every miniprot placement of human CACNA1D, the CDS pair spanning the insertion point (query residue 1262 +/- 6, consecutive in the query); placements collapsed by (contig, start // 100 kb) and ranked by score; conserved-core cassette test (V3, K/R6, K/R8) in the inter-anchor interval | `miniprot_gff/<Species>.gff`, `slices/<Species>.fa.gz` | `paralog_db_resolved_<Species>.tsv` (original format), `paralog_db_detail_<Species>.tsv` (additive: score, end, strand, miniprot ID, mRNA span) |
| 3 | `scan_region.py` | yes | first pass on the NCBI Gene region sequences: cacna1da resolved in *Danio*, *Oryzias*, *Oncorhynchus*; no anchor pair in the *Danio*/*Oryzias* cacna1db records (hence step 2). No manuscript number depends on it. | `ncbi_gene_regions/*.fna.gz` | `paralog_cassette_fetched.tsv` |
| 4 | `assign_paralogs.py` | yes (new) | assigns every call to a paralog by coordinate: a placement is assigned to a gene when its inter-anchor interval lies inside the annotated gene interval (same accession, or same chromosome when the accession differs) AND the shipped slice is sequence-identical to the gene record at those coordinates; derives all numbers below | outputs of 1-2, `refseq_gene_lines/`, `ncbi_gene_regions/`, `slices/` | `annotated_gene_intervals.tsv`, `paralog_assignment.tsv`, `numbers.json` |
| 5 | `check_values.py` | yes (new) | (A) manuscript values (map below); (B) every field of `data/paralogs/paralog_final.tsv` (the transcribed table that feeds Sup. Fig. 3) against the computed assignment | `numbers.json`, `paralog_assignment.tsv`, `data/paralogs/paralog_final.tsv` | stdout; non-zero exit on mismatch |
| - | `make_slices.py check` | yes | md5 of every shipped slice equals `SLICES.tsv` (run by run.sh) | `slices/` | stdout |
| - | `make_slices.py build / verify / regions --genomes DIR` | needs whole genomes | builds the slices and the RefSeq gene-line subsets; verifies slices against the genomes; compares each NCBI Gene record with the assembly (not run by run.sh) | whole genomes (below) | `slices/`, `refseq_gene_lines/` |

`run.sh` also compares the four original-format outputs with the md5 of the ORIGINAL steps' outputs
(`data/paralogs/reference_outputs_md5.tsv`, stage `same_as_original`).

## Retrieval steps (network / whole genome; not run by run.sh)

1. Genome assemblies (NCBI; files named as below; verify with the md5 in `slices/SLICES.tsv`):
   GCF_041902795.1 (*Electrophorus*, ASM4190279v1, plus `_genomic.gff.gz`), GCF_001660625.3 (*Ictalurus*, Coco_2.0,
   plus `_genomic.gff.gz`), GCA_052040795.2 (*Danio*, GRCz13ab), GCF_053564925.1 (*Oryzias*, Olatipes_Hd-rR_3.1),
   GCF_013265735.2 (*Oncorhynchus*, USDA_OmykA_1.1). The download command was not recorded; any retrieval giving these
   md5s is equivalent, e.g. `datasets download genome accession GCF_041902795.1 --include genome,gff3`.
   RefSeq GFF3 md5 (.gz): GCF_041902795.1 `392f7c7c79d3561d02cff7fc3525b9b4`, GCF_001660625.3 `2ed1b66f1f3c6b14b151caff1a8a51bb`.
2. NCBI Gene records (original `fetch_paralogs.py`, 2026-09-03), for each species and symbol:
   `datasets download gene symbol cacna1da --taxon "Danio rerio" --include gene --filename g.zip`
   (then `ncbi_dataset/data/*.fna` saved as `<Species>__<symbol>.fna`). Taxa queried: *Danio rerio*, *Oryzias latipes*,
   *Paramormyrops kingsleyae*, *Oncorhynchus mykiss*; symbols cacna1da, cacna1db. Files exist for the five shown in
   `ncbi_gene_regions/` only (no file for *Paramormyrops*, none for *O. mykiss* cacna1db; the download log was not kept).
   NCBI Gene changes over time: the shipped records are the ones used.
3. miniprot 0.18-r281 on each uncompressed whole genome (original `miniprot_db.py`):
   `miniprot -t 4 --gff --outn 6 --outs=0.4 <genome>.fna data/paralogs/query/Q01668_hdr.fa > <Species>.gff`.
   The original hard-codes the query path inside the local genome folder (`T5_kker/Q01668_hdr.fa`, same md5 as the shipped query). The query
   must carry a FASTA header (the headerless version gave an empty GFF). Run times/peak RSS in the original logs:
   *Danio* 27 s / 8.1 GB, *Oncorhynchus* 49 s / 12.0 GB, *Oryzias* 15 s / 6.5 GB.
4. `python3 scripts/paralogs/make_slices.py build --genomes DIR`, then `verify` and `regions` (results at build time:
   20/20 slices identical; NCBI Gene records NC_141031.1 and NC_141028.1 identical over their full length to the
   GRCz13ab GenBank sequences CM124817.1 / CM124814.1 at the same coordinates; GRCz12tu records NC_133186.1 /
   NC_133183.1 differ, as expected; *Oryzias* and *Oncorhynchus* records identical to their own accessions).

## Number map

| manuscript section | value as printed | output file : key |
| :-- | :-- | :-- |
| main 2.7; §4 item 10; Sup. Fig. 3 legend | module retained on one *cacna1d* copy in all five teleost orders analyzed | numbers.json : `n_orders_analysed` = 5; `status.<species>.n_copies_with_module` = 1 for all five |
| main 2.7; §4 item 10; Sup. Fig. 3 legend | resolved in four of them | numbers.json : `n_orders_resolved` = 4; `resolved_species` = Electrophorus, Ictalurus, Danio, Oryzias |
| main 2.7; §4 item 10; S2.1 | *Oncorhynchus*: module on a copy other than the one bearing the *cacna1da* annotation; unresolved | numbers.json : `unresolved_species`; `status.Oncorhynchus mykiss.module_copy_assigned` = LOC100135991; `cacna1da_states` = [cassette-] |
| S2.1 table | *cacna1da* `LFVKKKDRKL` (+4), `LFVPKKERVL` (+2), `ICVQKKDRML` (+2), `LCVPKKDRML` (+2); *cacna1db* absent | numbers.json : `cacna1da.<species>.cassette_aa/net`; `cacna1db.<species>.state` |
| S2.1 | *cacna1db* inter-anchor intron approximately 300 nt (*Electrophorus*) and 273 nt (*Ictalurus*) | numbers.json : `cacna1db.<species>.inter_anchor_nt` = 300, 273 (paralog_cassette_detail.tsv) |
| S2.1 | *Danio* cassette-bearing locus chromosome 11, 39.74 Mb, inside *cacna1da* interval 39.69–39.88 Mb | numbers.json : `cacna1da.Danio rerio.chromosome/start_Mb/interval_Mb` |
| S2.1 | *Danio* cassette-free locus chromosome 8, 61.11 Mb, inside *cacna1db* interval 61.06–61.13 Mb | numbers.json : `cacna1db.Danio rerio.*` |
| S2.1 | *Oryzias* loci inside the *cacna1da* interval on chromosome 5 and the *cacna1db* interval on chromosome 7 | numbers.json : `cacna1da/cacna1db.Oryzias latipes.chromosome` (5 / 7; 6.95 Mb in 6.90–6.97, 29.03 Mb in 28.97–29.06) |
| main 5.6; S2.1 | three placements per species (*Danio*, *Oryzias*) outside both intervals | numbers.json : `outside_both_intervals.<species>.n` = 3, with `scores` |
| S2.1 | *Oncorhynchus* module on NC_048571.1 (`LCVEKKDRDP`, net 0); the *cacna1da*-annotated locus on chromosome 17 lacks it | numbers.json : `oncorhynchus_module_copy`; `cacna1da.Oncorhynchus mykiss` |
| main 5 tools table | miniprot 0.18-r281, `-t 4 --gff --outn 6 --outs=0.4` | shipped GFFs have 5/6/5 mRNA (<= 6); version and command from the original miniprot logs (not shipped: they contain local paths) |

Scores behind "at scores comparable to the true paralogs" (§5.6): *Danio* paralogs 6986 / 6894, outside 6537 / 6114 / 5624
(0.95 / 0.89 / 0.82 of the lower paralog); *Oryzias* paralogs 7061 / 7004, outside 6465 / 6096 / 5584 (0.92 / 0.87 / 0.80).
"Comparable" is a qualitative reading of these values; no threshold is applied.

## Computed vs transcribed

* Computed by script: every value in the number map, including the annotated intervals (39.69–39.88, 61.06–61.13,
  6.90–6.97, 28.97–29.06 Mb), which `assign_paralogs.py` reads from the NCBI Gene record headers
  (`NC_141031.1:c39877281-39693082`, `NC_141028.1:61062869-61126948`, `NC_136241.1:6895944-6969210`,
  `NC_136243.1:28971554-29055935`) and for *Electrophorus*/*Ictalurus* from the RefSeq GFF3 gene lines.
* Not on disk: the GRCz13ab (and Hd-rR 3.1, OmykA 1.1) annotation GFF3. The intervals come from NCBI Gene (RefSeq
  annotation of those assemblies) as downloaded by `datasets`; the *Danio* records are on RefSeq NC_ accessions,
  shown to be sequence-identical to the GenBank CM_ accessions used for placement.
* Transcribed (no writer script): `data/paralogs/paralog_final.tsv`, assembled by hand from the outputs of steps 1-2
  and the NCBI Gene intervals. `check_values.py` confirms all 64 of its checkable fields (62 before the 2026-09-29
  correction of the two *Ictalurus* `locus` labels; see Known issues 1).
* Not established by any script: that the three outside placements per species "correspond to other Cav genes".
  They are computed to lie outside both paralog intervals; their identity as other Cav genes is not derived from
  an annotation on disk.

## Known issues

1. `paralog_final.tsv`, *Ictalurus* `locus` column: the original table reads `NC_030416.2-related` for both paralogs.
   NC_030416.2 is chromosome 1 of Coco_2.0; the annotated genes are *cacna1da* on NC_030436.2 (chr 21) and *cacna1db*
   on NC_030420.2 (chr 5) (`numbers.json`: `cacna1da/cacna1db."Ictalurus punctatus".contig`). **Corrected in the
   repository copy on 2026-09-29** (the original file in the analysis folder is unchanged; original md5 in the
   provenance table). The column is not printed in the manuscript and not drawn in Sup. Fig. 3: the SVG generated from
   the corrected table is byte-identical to the one generated from the uncorrected table
   (md5 a11a20dec8f016b0427cb581ca279ec3 in both cases). `check_values.py` no longer carries a known-discrepancy
   exception for these two fields.
2. The delivered original `paralog_cassette.tsv` has 9 columns (adds inter-anchor length, loss mechanism, source,
   electroreception); the original script writes 5. The extra columns were added by hand; their numbers (1415, 300,
   2335, 273) equal the script's stdout and `paralog_cassette_detail.tsv`.
3. `resolve_db.py` (original) is superseded and not ported: it ran miniprot internally with the headerless query
   and wrote an empty `paralog_db_resolved.tsv`. `resolve_db_from_gff.py` replaced it.
4. *Oncorhynchus*: no NCBI Gene record for *cacna1db*; the two highest-scoring placements (NC_048580.1, NC_048573.1;
   scores 7206, 7154; both cassette-) lie outside every shipped interval. Consistent with "unresolved".
5. "approximately 300 nt" (S2.1) is exactly 300 nt in the output.

## Equivalence (original step run on a copy vs repository script, same inputs)

| script | original output md5 | repo output md5 | identical |
| :-- | :-- | :-- | :-- |
| paralog_cassette.py -> paralog_cassette.tsv | 76b4ea78013e225b9c37c0e49aafc454 | 76b4ea78013e225b9c37c0e49aafc454 | yes |
| resolve_db_from_gff.py Danio_rerio | 3b2f714f16d415bde5b9181477e54c5b | 3b2f714f16d415bde5b9181477e54c5b | yes (= delivered file) |
| resolve_db_from_gff.py Oncorhynchus_mykiss | e733a73143109e481a1f5f3493be1a5b | e733a73143109e481a1f5f3493be1a5b | yes (= delivered file) |
| resolve_db_from_gff.py Oryzias_latipes | bac1e8dcb9edf3b6a50a0baf96f3913e | bac1e8dcb9edf3b6a50a0baf96f3913e | yes (= delivered file) |
| scan_region.py -> paralog_cassette_fetched.tsv | 42079f034567d1686809f8da87018d9b | 42079f034567d1686809f8da87018d9b | yes (= delivered file) |

The originals read whole genomes; the repository versions read the slices. stdout was translated to English;
the numbers printed are the same.

## Provenance

Original paths are relative to the analysis folder; `T9_/` is the teleost paralog cassette-scan package,
`T7_/lib` the cassette-locus package helper library.

| repo file | original path | original md5 |
| :-- | :-- | :-- |
| scripts/paralogs/paralog_cassette.py | T9_/steps/paralog_cassette.py | 886f7e67218aab1d8ed3138db6ee8873 |
| scripts/paralogs/resolve_db_from_gff.py | T9_/steps/resolve_db_from_gff.py | e8f1a7ceedd3782ec4511ca1169934a1 |
| scripts/paralogs/scan_region.py | T9_/steps/scan_region.py | 241bf59d2b3428b5a53ceb5996fcc4c4 |
| scripts/common/seqtools.py (tr, rc, charge) | T7_/lib/_common.py | 8ebcd50fd51b3bf75cbee6d061abad05 |
| (documented, not shipped) fetch step | T9_/steps/fetch_paralogs.py, T9_/run_paralogs.sh | dcd2d92ad7d69ff06a7b1c222e10c051, c65cdcf0924a56112e783250ef8c3639 |
| (documented, not shipped) miniprot step | T9_/steps/miniprot_db.py, T9_/run_db.sh | 321266e43700a79c60032d3a40aa3970, 05740422c87adb69746bd0f2b08705b8 |
| (superseded, not shipped) | T9_/steps/resolve_db.py | 58b2e7b2c3fd0f62315b7d06e0b93847 |
| data/paralogs/paralog_final.tsv | T9_/results/paralog_final.tsv | e00224fa272e8f7066020619df9f7a29 |
| data/paralogs/miniprot_gff/Danio_rerio.gff | T9_/results/miniprot_db/Danio_rerio.gff | 3d946b5d33891caa7b2aebfb9b6a588c |
| data/paralogs/miniprot_gff/Oncorhynchus_mykiss.gff | T9_/results/miniprot_db/Oncorhynchus_mykiss.gff | 54a960eda01b1cea5816ddd881a59bfa |
| data/paralogs/miniprot_gff/Oryzias_latipes.gff | T9_/results/miniprot_db/Oryzias_latipes.gff | 420e043accc7b5045b9a1bcd4bd83bdb |
| data/paralogs/ncbi_gene_regions/*.fna.gz | T9_/results/paralog_regions/*.fna | see data/paralogs/MANIFEST.tsv |
| data/paralogs/query/Q01668_hdr.fa | genomes/T5_kker/Q01668_hdr.fa | 222e954cf40733a71a292e869c1bab0c |
| data/paralogs/slices/*, refseq_gene_lines/* | whole genomes / RefSeq GFF3 | see slices/SLICES.tsv and MANIFEST.tsv |
