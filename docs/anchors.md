# Anchors area: cassette-locus detection checks (main text 5.4-5.5)

This area reproduces the two checks of section 5.5 that concern how cassette loci are anchored:

1. **Local audit of the downstream anchor.** For every taxon, which member of the exon 31/31A pair
   (G-type `GYFSDAWN` or H-type `HYFTDAWN`) did the protein-level anchoring land on, is the
   interval length the one recorded by the bracket scan, and, where the anchor is H-type, where
   does the recorded cassette lie relative to any second anchor-like exon inside the interval.
2. **Core-free rescan.** Every in-frame `AG`(30 nt)`GT` window without a stop codon in the anchored
   interval, counted with the core condition (position 3 V, positions 6 and 8 basic) switched off,
   plus the check that widening the downstream anchor from `DA` to `D[AS]` admits nothing new.

## Run

    bash scripts/anchors/run.sh
    MANUSCRIPT_MD=/path/to/main_final.md bash scripts/anchors/run.sh   # also looks every quoted phrase up in the text

Python 3 standard library only, no network, a few seconds. Stages:
`verify_slices` -> `audit_downstream_anchor` -> `locate_cassette` -> `summarize_audit` ->
`corefree_rescan` -> `compare_reference` -> `check_manuscript_values`. Each prints a
`GUARD_SUMMARY` line; `run.sh` exits non-zero if any stage fails.

## The 42 taxa

Both checks run on the taxa for which the protein-level anchoring (miniprot, human CACNA1D query)
had been run on a whole assembly by 2026-09-04:

- **Audit:** the union of the miniprot GFFs of the two analysis packages as of the stored run
  (2026-09-04): 42 GFFs of the R2 package plus the T7 GFF of *Oryzias latipes* = 43 taxa (R2 wins
  where both packages had a GFF). *Platanista gangetica* was added to T7 on 2026-09-05 and is
  **not** part of the stored run, so it is not shipped here (a naive rerun of the original over the
  current T7 folder audits 43 + *Platanista*). *Oryzias latipes* cannot be audited: miniprot
  returned no alignment on its assembly (Hd-rR 3.1; the GFF is empty), so no interval brackets the
  insertion point (`no-bracket`). Its ledger cassette comes from a separate gene-region route and
  is not an anchored interval. **43 - 1 = 42 audited taxa.** The manuscript phrase "the 42 taxa
  whose assemblies were available" therefore means "the 42 taxa with an anchored interval"; the
  *Oryzias* assembly was available, the interval was not.
- **Core-free rescan:** the 42 GFFs of the R2 package (`genomes.tsv:source_package` =
  `R2_package_20260904`) - the same 42 taxa.
- The 52-taxon ledger has 10 further entries (human, the *Scyliorhinus* cDNA, *Oryzias*, and taxa
  analysed through other routes), which are not part of these checks.

### Taxa whose assembly is not on disk now (PENDING)

Two of the 42 assemblies were removed from the genome store on 2026-09-11, after the stored runs:
*Mesocricetus auratus* GCF_000349665.1 (re-download in progress) and *Heterocephalus glaber*
GCA_944319725.1 (not yet scheduled for re-download). Their slices are therefore not shipped yet.
The pipeline handles this explicitly:

- the audit writes `genome-not-resolved` for them and the rescan writes an `NA` row, exactly as the
  original scripts do for a missing assembly;
- `compare_reference.py` marks them PENDING (not FAIL); every other taxon must be identical;
- `check_manuscript_values.py` reports two value sets: **recomputed** (40 taxa, from slices only)
  and **filled** (the stored 2026-09-04 record of the original script substituted for each pending
  taxon). The manuscript values are checked against the filled set.

To add a slice later (on the machine that has the assembly):

    python3 scripts/anchors/make_slices.py --only Mesocricetus_auratus [--genome-file PATH]
    bash scripts/anchors/run.sh

With all 42 slices present nothing is pending, and `compare_reference.py` additionally requires
`50_corefree.tsv` and `50_corefree.json` to be byte-identical to the stored originals.

| quantity (5.5) | manuscript | filled (42) | recomputed now (40; without *Mesocricetus* and *Heterocephalus*) | without *Mesocricetus* only (41) |
| :-- | --: | --: | --: | --: |
| taxa audited | 42 | 42 | 40 | 41 |
| interval-length mismatches | 0 | 0 | 0 | 0 |
| species-call anchor H-type | 8 | 8 | 7 | 7 |
| of these, second G-type anchor in interval | 2 (*Danio*, *Oncorhynchus*) | 2 | 2 | 2 |
| remaining H-type, no second anchor | 6 | 6 | 5 | 5 |
| taxa rescanned | 42 | 42 | 40 | 41 |
| windows | 1,013 | 1,013 | 967 | 1,005 |
| mean per taxon | 24.1 | 24.1 | 24.2 | 24.5 |
| range | 1-75 | 1-75 | 1-75 | 1-75 |
| taxa with one core window | 31 | 31 | 30 | 31 |
| taxa with zero core windows | 11 (5 Muroidea, 2 dasyurids, 4 teleosts) | 11 | 10 (4 Muroidea) | 10 (4 Muroidea) |
| taxa with two or more | 0 | 0 | 0 | 0 |
| widened anchor matches, old does not | 0 | 0 | 0 | 0 |

(The "41" column is arithmetic on the per-taxon rows: *Heterocephalus* has 38 windows, one core
window, a G-type anchor; *Mesocricetus* has 8 windows, no core window, and an H-type species-call
locus.)

## Number map (main text section 5.5)

| text | value | output : key |
| :-- | :-- | :-- |
| "A local audit of the 42 taxa ..." | 42 | `audit_summary.json:n_audited_ok` (filled: `manuscript_check.json:values.filled.audit.n_audited_ok`) |
| "... recovered the recorded interval length in every case" | 0 mismatches | `audit_summary.json:interval_mismatches` |
| "... histidine rather than glycine in 8 of them" | 8 | `audit_summary.json:species_call_types.H` (= `n_locate`) |
| "in 2 of those (*Danio rerio*, *Oncorhynchus mykiss*) a second, glycine-type anchor exon lies inside the interval" | 2 | `audit_summary.json:with_inner_anchor` |
| "downstream of the detected cassette" / "no call and no cassette coordinate is affected" | true | `audit_summary.json:all_cassettes_upstream_of_inner_anchor` |
| "in the remaining 6 no second anchor-like exon" | 6 | `n_locate - n_with_inner_anchor` |
| "across 42 taxa" | 42 | `50_corefree.json:n_species` |
| "1,013 windows" | 1013 | `50_corefree.json:total_windows` |
| "mean 24.1 per taxon" | 24.1 | `50_corefree.json:mean_windows_per_species` |
| "range 1-75" | 1, 75 | min/max of `50_corefree.json:rows[].n_windows` |
| "one in 31 taxa" | 31 | `50_corefree.json:species_with_exactly_one_core_window` |
| "zero in the remaining 11 - the five Muroidea, the two dasyurids, and four teleosts (*Electrophorus*, *Ictalurus*, *Oncorhynchus*, *Paramormyrops*)" | 11 | `rows[].n_core_windows == 0`; list in `manuscript_check.json:values.filled.corefree.zero_core_taxa` |
| "No taxon yields two core-satisfying windows" | max 1 | max of `rows[].n_core_windows` |
| "The widening ... to `D[AS]` admits no additional ..." | none | `50_corefree.json:anchor_new_only` = [] (old 41 = new 41 hits) |

All 16 items are checked by `check_manuscript_values.py` (`results/anchors/manuscript_check.json`).
The audit numbers were written into the manuscript by the paper's `_build/patch_x2.py`, which read
them from the stored audit files: 42 = number of `ok` audit records, 8 = number of locate records,
2 = locate records with an inner anchor. The rescan numbers were typed from `50_corefree.json/.tsv`.

Reading notes (for the authors; the numbers themselves reproduce):

- "recovered the recorded interval length in every case": the comparison is against the T7 record,
  which exists for 34 of the 42 taxa (97 loci). The 8 taxa added in R2 (*Acipenser*, *Ambystoma*,
  *Monodelphis*, *Sarcophilus*, *Sminthopsis*, *Vombatus*, both *Xenopus*) have no recorded interval
  to compare with; for them the audit re-derives the interval but nothing is compared.
- "8 of them" counts the locus used for the species call. The first (highest-scoring) locus is also
  H-type in 8 taxa, but a different 8 (*Acipenser* instead of *Mesocricetus*); the manuscript
  sentence (8 = 2 + 6) follows the species-call count.
- "admits no additional core-satisfying window": the script tests the widened anchor pattern
  against the start of exon C of each taxon's representative locus (old and new pattern both match
  41 of 42; *Mesocricetus*' representative locus starts `GRRGRAWV`, matched by neither). It does not
  re-count core windows under the widened anchor, because the anchor pattern does not select the
  interval (the alignment does).
- *Paramormyrops*: the text calls the four zero-core teleosts copies "that do not carry the module";
  for *Paramormyrops* the paralog identity of the scanned copy was not determined (as the text says).

## Scripts (`scripts/anchors/`)

| script | what it does | inputs | outputs |
| :-- | :-- | :-- | :-- |
| `anchorlib.py` | shared: codon table, `tr`/`rc`, GFF parser, bracket rule (`loci_of`), genome table, slice reader `read_contigs(label, contigs)` returning objects that index like the full contig and raise on any read outside the slice | | |
| `verify_slices.py` | each slice file matches `slices.tsv` (regions, lengths, md5) and covers every bracket locus (interval + both anchor exons + 24 nt of exon C) | `slices/`, `slices.tsv`, `miniprot/` | stdout |
| `audit_downstream_anchor.py` | per taxon and locus: interval length, first 8 aa of the downstream exon, G/H/tie type | `miniprot/*.gff`, `slices/` | `audit_parts/<label>.json` |
| `locate_cassette.py` | for species-call loci with an H-type anchor: offset of the recorded cassette DNA in the interval, all `[GH]YF.DAW` exon starts inside the interval | `audit_parts/`, `t7_cassette_calls.tsv`, `t7_cassette_dna.tsv`, `slices/` | `audit_locate/<label>.json` |
| `summarize_audit.py` | counts, comparison with the T7 interval record, report | `audit_parts/`, `audit_locate/`, `t7_cassette_calls.tsv` | `audit_summary.md`, `audit_summary.json` |
| `scan.py` | window enumeration (`all_windows`), bracket intervals, exon C flank, interval extraction | | |
| `corefree_rescan.py` | core-free rescan of the representative (highest-scoring) locus of each R2 taxon; anchor-widening check | `miniprot/*.gff` (R2), `slices/` | `50_corefree.tsv`, `50_corefree.json` |
| `compare_reference.py` | equivalence with the stored original outputs (per taxon; byte-level when nothing is pending) | results above, `reference/` | `equivalence.json` |
| `check_manuscript_values.py` | the 16 manuscript items, filled and recomputed value sets, optional text lookup | results above, `reference/` | `manuscript_check.json` |
| `make_slices.py` | **not run by run.sh.** Builds the slices from whole assemblies: one pass per assembly, each region extracted twice (streamed line offsets and whole-contig slicing, must agree), md5 recorded; `--verify` re-reads the assembly and compares with the shipped slice | assemblies under `GENOME_ROOT` (`genomes.tsv:genome_file`) | `slices/<label>.fa.gz`, `slices/<label>.tsv`, `slices.tsv` |

## Inputs (`data/anchors/`)

| file | content |
| :-- | :-- |
| `miniprot/<label>.gff` (43) | miniprot GFF of the stored run, byte copies (`miniprot/MANIFEST.tsv`: source package, original path, md5) |
| `genomes.tsv` | label, species, source package, accession (Table S1), assembly file as used by miniprot (relative to the genome store), its size in bytes |
| `slices/<label>.fa.gz` (40) + `slices.tsv` | per-taxon genome slices: header `contig start= end= contig_length= label= accession=`; `slices.tsv` = label, accession, genome file, contig, contig length, start, end (1-based, inclusive; offset = start - 1), length, md5 of the sequence as stored in the assembly. gzip written with mtime 0. Total 0.5 MB, 121 regions |
| `t7_cassette_calls.tsv` | T7 bracket-scan record (per locus and per species: state, contig, strand, interval length, best window, net). Translated: `[locus N]` for the locus tag; notes `species call`, `no-bracket`, `no miniprot output`. Also holds rows for *Platanista* and *Ichthyophis* (added 2026-09-05; no GFF here, ignored) |
| `t7_cassette_dna.tsv` | T7 cassette DNA per taxon (byte copy) |
| `query_CACNA1D.faa` | human CACNA1D query protein used by miniprot (R2 package input) |
| `reference/audit_parts_20260904.json` | the 43 stored audit records (one file per taxon originally), merged; `source` and `status` translated |
| `reference/audit_locate_20260904.json` | the 8 stored locate records, merged |
| `reference/50_corefree_20260904.tsv` | stored rescan table (byte copy) |
| `reference/50_corefree_20260904.json` | stored rescan JSON; only the `note` strings translated (re-serialisation with the original settings is byte-identical to the original before translation) |

Translations applied (exact): package `R2_...20260904` -> `R2_package_20260904`, `T7_...` ->
`T7_package`; audit status "bracket not formed" -> `no-bracket`, "genome could not be resolved
(looked in: ...)" -> `genome-not-resolved (looked in: ...)`; rescan notes: "one window (core not
needed ...)" -> `1 window (core condition not needed; invariance is not a product of the core)`,
"N windows, only one satisfies the core" -> `N windows, exactly 1 satisfies the core`, "N windows,
M satisfy the core" -> `N windows, M satisfy the core`. The audit report is written in English;
its tables were compared row by row with the original report (below).

### Slices: what they cover and why that is enough

Every sequence read in these scripts lies in an anchored locus: the audit reads 24 nt at the start
of exon C of every locus, the locate step reads one interval, the rescan reads the interval and 24
nt of exon C of the representative locus. A slice region is, per bracket locus,
`[min(interval, exon A, exon C, exon C 24 nt) .. max(...)]`, merged per contig and clipped to the
contig. `SliceSeq` raises if any read falls outside a region, so a missing base cannot silently
change a result. *Ambystoma mexicanum*: its miniprot input was itself a 2 Mb locus extract of
GCF_040938575.1 (`NC_090923.1:312262485-314262515`, made by the R2 package's `slice_locus.py`
because miniprot ran out of memory on the 29 Gb assembly); coordinates in its GFF and slice refer
to that extract.

## Whole-genome steps (not run here)

miniprot 0.18-r281, as run by the R2 package (`steps/30_miniprot.sh`) for each assembly:

    miniprot -t 4 --gff --outs=0.5 <assembly>.fna.gz data/anchors/query_CACNA1D.faa > miniprot/<Label>.gff

*Oryzias latipes* (T7 package): same options on `GCF_053564925.1_Olatipes_Hd-rR_3.1_genomic.fna.gz`
with the query file `Q01668.fa` of the genome store (a different file from `query_CACNA1D.faa`;
md5 b2006be1a8cee9dd04121f1c53ac22c9 vs 6884ca728b7dba4f628285a496edebd2); the output was empty.
Slices: `GENOME_ROOT=<genome store> python3 scripts/anchors/make_slices.py` (resumable; `--verify`).

## Equivalence proof

The original scripts were run on copies (paths only changed: genome-store prefix; the current T7
folder minus *Platanista*) against the whole assemblies present on 2026-09-29, and the repository
scripts on the slices. The original's genome-bound steps were run per taxon because the working
machine limits one process to three minutes (the audit resumes natively; the rescan was run once
per taxon on a package copy holding one GFF, and the rows concatenated).

| script | stored original output (md5) | original rerun 2026-09-29 | repository output | identical? |
| :-- | :-- | :-- | :-- | :-- |
| `audit_downstream_anchor.py` | 43 parts (md5 of sorted md5+name list 494ddded2d6824abad3b1162fac42c71) | 41 identical; *Mesocricetus*, *Heterocephalus* genome missing | 41 identical to stored; 2 PENDING | yes (41/41 readable) |
| `locate_cassette.py` | 8 parts (caa46cbb22995c2b72bec6d474a838d6) | 7 byte-identical (targets 7: *Mesocricetus* not auditable) | 7 identical; 1 PENDING | yes (7/7) |
| `summarize_audit.py` | report 11c5aa3d9be93c3f8bf6fbf03a6c4103 (original script on stored parts regenerates it byte-identically) | report on 41 readable taxa | English report; all four tables (H list 8/7 rows, locate 8/7, all loci 125/121, not read 1/3) identical cell by cell after translation, for stored parts and for the rerun | yes |
| `50_corefree_rescan.py` | tsv abbfc9b8ae458d76e3f1495fceefc93d, json 76ea8bbbd2d9d1f98352ef0a00ac3332 | 40 rows identical, 2 NA | tsv d292a1d25d865218178619bd1adb80e0 = original rerun (byte-identical, 42 rows incl. 2 NA); 40 JSON rows identical to stored | yes (40/40); byte identity with the stored files once the 2 slices are added |
| `make_slices.py --verify` | - | - | 40/40 slices re-extracted from the assemblies equal the shipped slices | yes |

## Provenance

Original paths are relative to the mission folder; `T7_/` = cassette-locus package, `R2_/` =
fill-in package of 2026-09-04, `paper_/` = manuscript folder.

| repo file | original path | original md5 |
| :-- | :-- | :-- |
| scripts/anchors/audit_downstream_anchor.py | T7_/_audit/audit_downstream_anchor.py | 5838caad9f530b4e984aa5b8eb0c0cae |
| scripts/anchors/locate_cassette.py | T7_/_audit/locate_cassette.py | d99d14c45bca50a89edd3e69d4158beb |
| scripts/anchors/summarize_audit.py | T7_/_audit/summarize_audit.py | b94b05219fe661acba8b0f4581b433e8 |
| scripts/anchors/corefree_rescan.py | R2_/steps/50_corefree_rescan.py | eadd19355ad257f47a6dca66db30f5bf |
| scripts/anchors/scan.py | R2_/lib/_scan.py | ccfed4bed679be04ead5ca6ddfaf2fab |
| scripts/anchors/anchorlib.py | R2_/lib/_common.py (Guard, tr, rc), T7_/_audit/audit_downstream_anchor.py (parse_gff, loci_of, read_contigs); constants from R2_/config.sh | 7b83b193ab088daba8b10df2234abb49; 4b586cea2903eea7e0a3c06fc7e8cf5d |
| scripts/anchors/make_slices.py, verify_slices.py, compare_reference.py, check_manuscript_values.py | new | - |
| data/anchors/miniprot/*.gff | R2_/results/miniprot/*.gff (42), T7_/results/miniprot/Oryzias_latipes.gff | see miniprot/MANIFEST.tsv |
| data/anchors/genomes.tsv | R2_/results/miniprot/*.gff.provenance (assembly path and size), R2_/inputs/ledger_genomes.tsv (0e1e14cf61bd83bf78f97e4f1c910d07), R2_/results/20_new_genome_paths.tsv (9cb7c2907568b7bf5447217edc27f4f8), accessions from data/ledger/table_s1_source.tsv | - |
| data/anchors/t7_cassette_calls.tsv | T7_/results/cassette_calls.tsv (translated) | 7629d96ae6552cbd76b24d78e1206e33 |
| data/anchors/t7_cassette_dna.tsv | T7_/results/cassette_dna.tsv | c19d798afbf415436359cfe20307c42c |
| data/anchors/query_CACNA1D.faa | R2_/inputs/query_CACNA1D.faa | 6884ca728b7dba4f628285a496edebd2 |
| data/anchors/reference/audit_parts_20260904.json | T7_/_audit/parts/*.json (43) | 494ddded2d6824abad3b1162fac42c71 (list md5) |
| data/anchors/reference/audit_locate_20260904.json | T7_/_audit/parts_locate/*.json (8) | caa46cbb22995c2b72bec6d474a838d6 (list md5) |
| data/anchors/reference/50_corefree_20260904.tsv | R2_/results/50_corefree.tsv | abbfc9b8ae458d76e3f1495fceefc93d |
| data/anchors/reference/50_corefree_20260904.json | R2_/results/50_corefree.json (notes translated) | 76ea8bbbd2d9d1f98352ef0a00ac3332 |
| (text) | paper_/_build/patch_x2.py (wrote the audit sentence) | 963770187f745ccd2a1a247d20c38ce1 |
| (manuscript checked) | paper_/submission_MBE_20260929/_work/main_final.md | 71304a28baa15f1a444855777f9231fd |

Changes to logic: none, except (a) sequence source (slices instead of whole assemblies) and
repository paths, (b) translated literal keys (`[locus N]`, status strings), (c) the original
time-box/resume loop of the audit and locate steps is dropped (the run takes seconds), (d) the
rescan's taxon set is taken from `genomes.tsv:source_package` instead of the R2 folder listing.


## Update 2026-09-29
The two assemblies that were missing (Mesocricetus auratus GCF_000349665.1, Heterocephalus glaber GCA_944319725.1) were re-retrieved from NCBI and sliced with `make_slices.py`. All 42 taxa are now recomputed from shipped slices (no stored record is used): `verify_slices` 42/42, `compare_reference` 135 items identical, `50_corefree.tsv` byte-identical to the stored 2026-09-04 output (42 taxa, 1,013 windows). The re-retrieved compressed files differ in byte size from the originals (different gzip); the slices are compared by sequence.
