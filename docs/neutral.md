# Neutral area

Neutral expectation for the 30 nt that the five Muroidea retain although their splice acceptor is destroyed
(`AG`->`GG`). The yardstick is the intron flanking the same cassette in the same species pair. Manuscript:
main §2.7 (Muroidea paragraph), §3.4, §4 item 7, §5.11; Supplementary Note 1 (S1.1 results, S1.3 methods).

Run: `bash scripts/neutral/run.sh` (Python 3 standard library only; bash 3.2 compatible; no network; about 2 s).
Writes `results/neutral/`, prints one `GUARD_SUMMARY` line per stage, exits non-zero if any stage fails.
Overrides: `NEUTRAL_INTRONS` (input JSON), `NEUTRAL_RESULTS_DIR`, `ANCHORS_SLICES_DIR`.

## Status of this analysis (read first)

* **The original analysis script was not preserved.** It was a short check script kept outside the analysis
  folders and was lost. What is shipped here is an **independent re-implementation** written during the
  reproducibility audit from the method recorded in the original results note (introns of up to 500 nt on
  each side, splice signals +/-10 nt excluded, affine-gap global alignment +2/-3/-5/-1, subtree test,
  indel expectation, 30-nt window null, length-balance test).
* The re-implementation **reproduces the main result exactly**: every intron rate of the six Muroidea
  pairs (e.g. *Mus* x *Rattus* 141/952), the subtree length 0.2811, expected 8.43 vs observed 2 substitutions,
  one-sided Poisson *P* = 0.0098, expected 1.67 vs observed 3 indel events, 213 intron indel events, and the
  post-hoc range 0.26-0.45. The main result uses no windows.
* **The empirical null is reported as a sensitivity range, not as a single p.** The original note says
  "30-nt windows over the same alignment" but not how windows containing alignment gaps were treated, nor the
  step. That rule decides the answer (*Rattus* x *Peromyscus*: p = 0 with gap-free windows, 0.073 with all
  windows). `empirical_null.json` therefore reports seven window rules for each pair. The earlier printed
  values (n = 168, median 5, p = 0.0000; 0.0124) are reproduced by none of them; the manuscript text is
  being corrected to the range.
* *Physeter* x *Kogia*: 27/978 = 2.76% (printed 2.8%), minimum attainable *P* 0.44 -> `indeterminate`
  (the earlier "2.5% / 0.47" is not reproducible).
* **Peromyscus species.** The genome-window directory used for the intron comparison is labelled
  `v2_Peromyscus_maniculatus_w`, but its windows were cut from the ***P. leucopus*** assembly GCF_004664715.2
  (UCI_PerLeu_2.1), the same assembly as the panel taxon: (i) the run script of the first-pass scan runs the scan
  on `GCF_004664715.2_UCI_PerLeu_2.1_genomic.fna.gz` under that label (script and window files dated 2026-08-31,
  one minute apart; the genome file itself is dated 2026-08-31); (ii) `window_provenance.py` finds the 600,000-nt window byte-identical to NC_051070.1 (chromosome 9)
  of UCI_PerLeu_2.1; (iii) `verify_introns.py` (run by `run.sh`) finds the 6,279-nt intron identical to the
  shipped anchors-area slice of GCF_004664715.2. The entry is therefore recorded as *Peromyscus leucopus*; the
  intron rates involving *Peromyscus* are *P. leucopus* values. A statement that *P. maniculatus* was used for
  the intron comparison would not be supported by these data.
* *Mesocricetus auratus*: the extraction finds no anchor-bracketed intron with a cassette window in its genome
  window (`v3_Mesocricetus_auratus_w`); recorded as `NA`, not as absent.

## Method (as implemented)

1. **Flanks.** For each taxon, `introns.json` holds the intron containing the cassette and the offset `i` of the
   30-nt cassette. Upstream flank = intron[max(10, i-500) : i-10]; downstream flank =
   intron[i+40 : min(len-10, i+530)] (up to 490 nt, 10 nt excluded at each end).
2. **Intron rate.** Upstream and downstream flanks of a pair are aligned separately (`aln.gotoh`: match +2,
   mismatch -3, gap open -5, extend -1) and summed: rate = substitutions / gap-free aligned columns
   (uncorrected *p*-distance); indel event = maximal run of gap columns on one side.
3. **Subtree test.** Quartet ((*Mus*,*Rattus*),(*Peromyscus*,*Cricetulus*)): internal branch
   e = (d_MP + d_MC + d_RP + d_RC - 2 d_MR - 2 d_PC)/4 = 0.0349; subtree length T = d_MR + d_PC + e = 0.2811;
   expected = 30 T = 8.43; one-sided Poisson P(K <= 2) = 0.0098 (minimum attainable 0.00022).
4. **Observed changes.** Each Muroidea element (acceptor to donor `GT`: 30 nt, 31 nt in *Mus*) aligned to
   *Peromyscus*, whose 30 nt equal those of the acceptor-intact hystricomorph outgroup *Heterocephalus* (ledger):
   *Cricetulus* A1C, *Mus* A14G (+1 insertion before the donor), *Rattus* 0 substitutions and 2 indels.
5. **Indel expectation.** 30 x (*Mus* x *Rattus* 28/952 indel events per site) x T / d_MR = 1.67; observed 3.
6. **Ceiling.** Minimum attainable *P* with 0 substitutions = exp(-30 x rate) (binomial (1-rate)^30 also given).
7. **Empirical null.** 30-column windows of the two flank alignments; seven rules (`rule_definitions` in the JSON);
   p = fraction of windows with substitutions <= those of the pairwise cassette alignment (0 in all three pairs).
8. **Length balance.** Indel events of the six Muroidea flank alignments; every 30-column window (step 1) with an
   event whose first column lies in it; F1 = P(net length 0 | >= 2 events); post-hoc 1-(1-F1)^2 and 1-(1-F1)^4.
   Three other event-to-window rules are reported as sensitivity.

## Scripts

| script | run by run.sh | what it does | inputs | outputs |
| :-- | :-- | :-- | :-- | :-- |
| `aln.py` | (module) | Gotoh global alignment and alignment statistics | | |
| `verify_introns.py` | yes | provenance: each intron and cassette in `introns.json` equals the shipped anchors-area slice of the recorded assembly at the recorded coordinates (8/8) | `data/neutral/introns.json`, `data/anchors/slices/*.fa.gz` | stdout |
| `neutral.py` | yes | steps 2-8 above | `data/neutral/introns.json` | `results/neutral/*.json` |
| `check_values.py` | yes | every manuscript value below against the outputs (56 checks) | `results/neutral/*.json` | stdout |
| `extract_introns.py --windows DIR` | no (needs the genome windows) | rebuilds `introns.json` from the window FASTAs; output byte-identical to the shipped file (md5 7e750f4a946bd24123891e1f2e7d7232) | window FASTAs (not shipped, ~7 MB per taxon) | `introns.json` |
| `window_provenance.py --windows DIR --genomes DIR` | no (needs the whole genomes) | checks each window against its assembly and prints seqid and position (8/8 identical) | window FASTAs, genome FASTAs | stdout |

## Input: `data/neutral/introns.json`

Per taxon: `species`, `assembly`, `assembly_name`, `genome_file`, `seqid`, `strand`, `intron_start/end`,
`cassette_start/end` (1-based, on `seqid`), `window_file`, `consensus_identity`, `i`, `intron`.

| taxon | assembly | seqid | intron (strand) | cassette |
| :-- | :-- | :-- | :-- | :-- |
| *Mus musculus* | GCA_964188535.1 (C57BL_6J_T2T_v1) | OZ077255.1 (chr 14) | 33075544-33080955 (-) | 33079800-33079829 |
| *Rattus norvegicus* | GCF_036323735.1 (GRCr8) | NC_086034.1 (chr 16) | 5279060-5283937 (-) | 5282815-5282844 |
| *Peromyscus leucopus* | GCF_004664715.2 (UCI_PerLeu_2.1) | NC_051070.1 (chr 9) | 110519887-110526165 (+) | 110521063-110521092 |
| *Cricetulus griseus* | GCF_003668045.3 (CriGri-PICRH-1.0) | NW_023276807.1 (chr 1 unlocalized) | 189630144-189635741 (+) | 189631296-189631325 |
| *Bos taurus* | GCF_002263795.3 (ARS-UCD2.0) | NC_037349.1 (chr 22) | 47208901-47218604 (-) | 47217401-47217430 |
| *Hippopotamus amphibius* | GCF_030028045.1 (mHipAmp2.hap2) | NC_080198.1 (chr 13) | 34413927-34423180 (-) | 34421946-34421975 |
| *Physeter macrocephalus* | GCF_002837175.3 (ASM283717v5) | NC_041231.1 (chr 18) | 39823084-39831565 (-) | 39830332-39830361 |
| *Kogia breviceps* | GCF_026419965.1 (mKogBre1 haplotype 1) | NC_081319.1 (chr 10) | 35536419-35544955 (-) | 35543739-35543768 |

## Manuscript numbers

| section | value | output : key |
| :-- | :-- | :-- |
| S1.1 table | *Mus* x *Rattus* 141/952, 0.1481; *Rattus* x *Cricetulus* 159/899, 0.1769; *Peromyscus* x *Cricetulus* 90/918, 0.0980 | intron_rates.json : `pairs[].substitutions/aligned/rate_4dp` |
| (not printed) | *Mus* x *Peromyscus* 129/884 0.1459; *Mus* x *Cricetulus* 137/895 0.1531; *Rattus* x *Peromyscus* 139/890 0.1562 | intron_rates.json |
| S1.1 table | cassette 0/29, 2; 1/29, 2; 1/30, 0 | cassette.json : `pairwise_30mer` |
| S1.1; 2.7; 3.4; Table 6 | subtree 0.2811 subs/site; expected 8.43 (8.4); observed 2 (*Cricetulus* A1C, *Mus* A14G); Poisson *P* = 0.0098; ~fourfold | subtree.json : `subtree_length`, `expected_substitutions`, `observed_substitutions`, `poisson_P_le_observed`, `suppression_fold` (4.2); cassette.json : `elements_vs_ancestral` |
| S1.1; 3.4 | indels expected 1.67 (~1.7), observed at least three (3) | subtree.json : `expected_indel_events`, `observed_indel_events` |
| S1.1 | *Rattus*: gapped score 48 vs 25 ungapped (7/30 mismatches ungapped) | cassette.json : `rattus_vs_peromyscus` |
| S1.1 | *Physeter* x *Kogia* 2.8% (27/978), minimum *P* 0.44, `indeterminate` | subtree.json : `ceiling."Physeter x Kogia"` |
| S1.1 | empirical null, *Mus* x *Rattus* p = 0.013-0.021 (both flanks), <= 0.042 (one flank) | empirical_null.json : `pairs."Mus x Rattus".two_flank_p_min/max`, `single_flank_p_max` |
| S1.1 | *Rattus* x *Peromyscus* p from < 0.004 (0/311 gap-free) to 0.073 (all windows, n = 1012, median 4) | empirical_null.json : `pairs."Rattus x Peromyscus".rules` |
| S1.1 | *Bos* x *Hippopotamus* cassette 0/30, p <= 0.019 (all two-flank rules) | empirical_null.json : `pairs."Bos x Hippopotamus"` |
| S1.1 | length balance: 213 indel events; P(net 0 given >= 2 events) 0.1386 (221/1,595; 0.12-0.15 under three other rules); post-hoc 0.26-0.45 | length_balance.json : `events`, `F1` (0.1386, 221/1595), `rules`, `post_hoc_2_lineages` (0.258), `post_hoc_4_lineages` (0.449) |
| 2.7; 4 item 7; S1.3 | *Mesocricetus auratus* `NA` | `extract_introns.py` output (not run by run.sh) |

All seven window rules for the three pairs (n, median, p):

| rule | *Rattus* x *Peromyscus* | *Mus* x *Rattus* | *Bos* x *Hippopotamus* |
| :-- | :-- | :-- | :-- |
| any_step1 | 1012, 4, 0.0731 | 950, 4, 0.0126 | 963, 4, 0.0187 |
| gapfree_step1 | 311, 6, 0.0000 | 470, 4, 0.0213 | 537, 5, 0.0000 |
| gapfree_step3 | 102, 5.5, 0.0000 | 156, 4, 0.0192 | 180, 5, 0.0000 |
| gapfree_k0 (upstream only) | 112, 7, 0.0000 | 231, 6, 0.0000 | 276, 6, 0.0000 |
| gapfree_k1 (downstream only) | 199, 5, 0.0000 | 239, 2, 0.0418 | 261, 4, 0.0000 |
| seqA_any | 922, 4, 0.0466 | 922, 4, 0.0130 | 922, 4, 0.0054 |
| seqA_indel0 | 311, 6, 0.0000 | 470, 4, 0.0213 | 537, 5, 0.0000 |

## Differences from the original results note (not reproducible exactly)

1. **Length balance: 0.1386 (221/1595) here and in the manuscript; the original results note had 0.1383 (219/1583).**
   The original event parsing and event-to-window rule were not recorded, and no window rule recovers 0.1383
   (the size distribution differs as well, see below). Other rules give 0.1366 (event end in window), 0.1510 (event wholly inside), 0.1246 (any
   overlap). The conclusion (coincidence; post-hoc 0.26-0.45) holds under every rule. Also: size distribution
   here 1 nt 86, 2 nt 34 (note: 84, 36); insertion/deletion 117/96 and the total 213 are identical.
2. **Internal branch 0.0349 here vs "0.040" in the note.** The subtree total, which is what the test uses,
   is identical (0.2811).
3. Empirical null n = 168 / median 5 / p = 0.0000 and 0.0124: reproduced by no rule (see above).
4. *Physeter* x *Kogia* 2.5% / 0.47: here 2.76% / 0.44.

## Equivalence (audit re-implementation run unmodified on a copy vs repository scripts, same input)

| original step | repository | result |
| :-- | :-- | :-- |
| `getint.best` on the 8 window directories -> `introns.json` (md5 35865fe78dac4ec580e998e6b07434b5) | `extract_introns.py` | `i` and `intron` identical for all 8 taxa (the repository file adds provenance fields and names *Peromyscus leucopus*) |
| `run1.py <a> <b> 490 10 0`, 8 pairs | `intron_rates.json` | identical (substitutions, aligned, rate, indel events) |
| `run2.py`, 3 pairs | `cassette.json`, `empirical_null.json:gapfree_step1` | identical |
| `run3.py <a> <b> 0`, 3 pairs x 7 rules | `empirical_null.json` | identical (n, median, p) |
| `run4.py`, 6 pairs -> `ev_*.json` | `length_balance.json:events_per_alignment` | identical (JSON equal; the 6 regenerated `ev_*.json` also have the md5 of the audit's files) |
| (lost original) subtree, indel expectation, ceiling, length-balance statistic | `neutral.py` | reproduces the note's values except as listed above |

## Provenance

`<paper folder>` = the manuscript folder of the analysis (Japanese name); the audit re-implementation is in
`<paper folder>/repo_prep_20260929/_reimpl_by_audit/neutral/`. The genome windows are in the genome store,
`T5_kker/v2_<Taxon>_w/` and `T5_kker/v3_Mesocricetus_auratus_w/`.

| repo file | original path | original md5 |
| :-- | :-- | :-- |
| scripts/neutral/aln.py | &lt;paper folder&gt;/repo_prep_20260929/_reimpl_by_audit/neutral/aln.py (comments added) | 6b87d5e710c0b1f8ab108ec89ec78826 |
| scripts/neutral/extract_introns.py | .../_reimpl_by_audit/neutral/getint.py (logic unchanged; driver, provenance and coordinates added) | 38311bf8ba0ec79d56cb961786b76eb5 |
| scripts/neutral/neutral.py (steps 2, 7) | .../_reimpl_by_audit/neutral/run1.py | 73d74d468edc53367a5854b9e9231465 |
| scripts/neutral/neutral.py (cassette, null) | .../_reimpl_by_audit/neutral/run2.py | 339ecb3dfaf434b1c8b28f94db214c63 |
| scripts/neutral/neutral.py (step 7) | .../_reimpl_by_audit/neutral/run3.py | 9f0f5ad6c7c011ef3dfdfdc0451cfed5 |
| scripts/neutral/neutral.py (step 8 events) | .../_reimpl_by_audit/neutral/run4.py | 0c90e71d0b705aeab8ecd6e32cdad4ab |
| scripts/neutral/neutral.py (steps 3-6, 8 statistic) | no original (lost); formulas from the original results note | - |
| data/neutral/introns.json | .../_reimpl_by_audit/neutral/introns.json (same `i`/`intron`; provenance fields added; key Peromyscus_leucopus) | 35865fe78dac4ec580e998e6b07434b5 |
| verify_introns.py, window_provenance.py, check_values.py, run.sh | new | - |

Repository md5 of data/neutral/introns.json: 7e750f4a946bd24123891e1f2e7d7232.
