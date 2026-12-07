# Ledger area

The 52-taxon ledger of the basic microexon (one row per taxon: decapeptide, per-position
residues, basic/acidic/net charge, electroreception status, splice state) and every
manuscript number that is derived from it.

Run: `bash scripts/ledger/run.sh` (Python 3 standard library only; bash 3.2 compatible).
Writes `results/ledger/`, prints one `GUARD_SUMMARY` line per stage and exits non-zero if any
stage fails. Paths are repo-relative; override with `LEDGER_DATA_DIR`, `LEDGER_RESULTS_DIR`,
`LEDGER52`, `LEDGER_TREE52` (see `scripts/ledger/_paths.py`).

Category values in the ledger: `er` = `present` / `present (validated)` / `absent` / `untested`
(`present (validated)` counts as present everywhere); `splice` = `ok` / `broken`.

## Scripts

| script | what it does | inputs | outputs |
| :-- | :-- | :-- | :-- |
| `build_ledger52.py` | rebuilds the 52-taxon ledger: re-checks charges of the 46 base rows from their sequences, adds the six R2 taxa (2 *Xenopus*, 4 marsupials) with net recomputed and checked against the declared value, inserts them in phylogenetic order | `data/ledger/ledger46_base.tsv`, `data/ledger/new6_cassette_calls.tsv` | `results/ledger/ledger52.tsv` (run.sh checks it is byte-identical to `data/ledger/ledger52.tsv`) |
| `paper_numbers52.py` | all ledger-derived counts quoted in the text (positions 3/6/8, net range, net <= 0, 2x2 table, position 5 inside/outside Theria, Muroidea) | `data/ledger/ledger52.tsv` | `results/ledger/paper_numbers52.json` |
| `make_table_s1.py` | Table S1 (accessions); maps ledger clade labels to Table S1 clade names (fixed table, no inference), checks the species set equals the ledger | `data/ledger/table_s1_source.tsv`, `data/ledger/ledger52.tsv` | `results/ledger/Table_S1_accessions_EN.tsv`, `.md` |
| `branch_opportunity.py` | the branch rules of Methods 5.10, including Reversal: derives the Reversal taxa from the ledger (position 5 is K XOR net > 0), prunes them, then runs Fitch parsimony (charged = net > 0 / neutral = net <= 0) on the fixed panel topology and enumerates branches whose parent node is neutral (opportunity) and branches on which charge is regained, reading ambiguous nodes both ways. The count without Reversal is kept as a labelled diagnostic field only | `data/ledger/ledger52.tsv`, `data/ledger/tree52.nwk` | `results/ledger/branch_opportunity_panel52.json` |
| `sankoff52.py` | Sankoff parsimony on the 52-taxon panel: net charge (recomputed from the decapeptide, states -2..+5) under an ordered cost (abs difference) and under an unordered 0/1 cost; residue at position 5 unordered. Reports the MPR state set of every internal node, tree lengths, and the position-5 changes. `--selftest` checks Sankoff against exhaustive enumeration on small trees (72 cases, both costs), a hand-worked case, and the leaf-set / net-column guards | `data/ledger/ledger52.tsv`, `data/ledger/tree52.nwk` | `results/ledger/sankoff52.json`, `sankoff52.txt` |
| `floor.py` | the pre-registered "charge floor" test on the 52-taxon ledger: gate A (lowest net attainable from the residues present at each position), q = P(net < 0) under independent draws from the column frequencies, gate C = (1 - q)^n, observed minimum and taxa below 0 | `data/ledger/ledger52.tsv` | `results/ledger/floor.json` |
| `rejected_charge.py` | every in-frame `AG`(30 nt)`GT` window without a stop in each taxon's first-pass anchored interval, and its net charge distribution | `data/ledger/first_pass_intervals.fa.gz`, `data/ledger/ledger52.tsv` | `results/ledger/rejected_charge.json`, `.txt` |
| `extract_first_pass_intervals.py` | (not run by run.sh; needs the ~200 MB window FASTAs, not shipped) reproduces the first-pass interval choice exactly and writes the derived input above plus a manifest | 28 first-pass window directories `v2_<taxon>_w` | `data/ledger/first_pass_intervals.fa.gz`, `data/ledger/first_pass_intervals.tsv` |
| `table1.py` | Table 1 group composition and organ status; section 2.1 / 2.8 group counts; checked against the printed Table 1 | `data/ledger/ledger52.tsv` | `results/ledger/table1.json` |
| `stop_codons.py` | exhaustive single-base mutation of the ten human codons; codons one substitution from TAA/TAG/TGA | `data/ledger/dna_ledger52.tsv` | `results/ledger/stop_codons.json` |
| `check_manuscript_values.py` | compares the outputs with the values of the corrected manuscript (the map below; expected values are entered in the script, not read from the manuscript file); prints the one cited value no script produces as a `CITE` line | `results/ledger/*.json` | stdout; non-zero exit on any mismatch |

`data/ledger/tree52.nwk` is the fixed 52-leaf panel topology, read by both `branch_opportunity.py`
and `sankoff52.py` (one shared file, so the two cannot drift apart). Leaves use `_` for the space
in the ledger species name.

## Number map

| manuscript section | value as printed | output file : key |
| :-- | :-- | :-- |
| Abstract; 2.1; 5.1 | 52 gnathostome taxa | paper_numbers52.json : `N_taxa` |
| 2.1; 5.1; Table S1 | 51 genome assemblies and one cDNA | paper_numbers52.json : `N_genomes`; Table_S1_accessions_EN.tsv (`data type`) |
| 2.1, Table 1 | group sizes 2/2/6/1/1/2/3/2/4/14/15; total 13 present, 28 absent, 11 untested | table1.json : `<group>.taxa/present/absent/untested`, `total` |
| 2.1 | teleosts by six orders, three with the trait; one hystricomorph and five Muroidea | table1.json : `section_2_1.teleost_orders_distinct_clade_labels`, `teleost_orders_with_organ`, `rodent_hystricomorph`, `muroidea_acceptor_broken` |
| 2.8 | 28 absent = 23 amniote + 3 teleost + 2 *Xenopus* | table1.json : `section_2_1.absent_amniote/absent_teleost/absent_anura` |
| 2.6 (position table) | position 3 V in 51/52, L in *Sarcophilus harrisii* | paper_numbers52.json : `pos3_V`, `pos3_breaks` |
| 2.6 (position table) | position 6 basic 52/52; K in 51, R in *Acipenser ruthenus* | `pos6_basic`, `pos6_K`, `pos6_notK` |
| 2.6 (position table) | position 8 basic 49/52; R in 48, K in *Mesoplodon*, S in 2 dasyurids, G in *Rattus* | `pos8_basic`, `pos8_R`, `pos8_other` |
| 2.6 | all four core breaks in taxa without an organ; 13/13 in taxa with one | `pos8_breaks_er`, `pos3_breaks_er` |
| Abstract; 2.3 | net charge ranges -1 to +4 | `net_min`, `net_max` |
| Abstract; 2.6; 2.8 | 27/52 at net <= 0 | `net_le0`, `net_le0_n` |
| 2.8, Table 5 | present 13 / 0; absent 9 / 19; untested 3 / 8 | `2x2` |
| 2.8; 3.5 | 13 present (list with charges); nine charged taxa without an organ | `present_list`, `lower_left` |
| 2.6; 2.9 | position 5 K in all 19 non-therian taxa and in none of the four marsupials (Q, Q, Q, P) | `pos5_K_outside_theria`, `marsupials`, `theria_pos5_counts` |
| 2.7; 2.8 | five Muroidea acceptor-broken; three at net 0, *Rattus* and *Mus* +1 | `acceptor_broken`, `muroidea_net` |
| 2.6, 3.9 | acceptor-intact 46, position 8 basic in 44 (44/46); the cDNA-only *Scyliorhinus* has `splice = NA` (corrected 2026-09-29; before: `ok`, giving 47 and 45/47) | `paper_numbers52.json`: `acceptor_intact`, `pos8_basic_among_intact` |
| 4 (item 1); 5.10 | thirteen branches descending from a node at net <= 0 (listed: Marsupialia; Atlantogenata; Euarchontoglires; *Myotis brandtii*; *Phoca vitulina*; *Sus scrofa*; *Bos taurus*; *Hippopotamus amphibius*; Mysticeti; Physeteroidea; *Mesoplodon densirostris*; *Phocoena sinus*; Delphinidae); charge regained on one (Delphinidae); three taxa removed by the Reversal rule (*Mus musculus*, *Oncorhynchus mykiss*, *Rattus norvegicus*) | branch_opportunity_panel52.json : `n_branches` (13), `branches`, `n_regain` (1), `regains`, `reversal_excluded`, `readings_identical` (true) |
| 2.6 | Sarcopterygii, Tetrapoda and Amniota reconstruct at net +2 | sankoff52.json : `net.ordered.key_nodes.<node>` = [2] |
| 5.9 | net charge ordered, position 5 unordered; with net unordered, Sarcopterygii, Tetrapoda, Amniota at +2 or +3; Theria (0) and Delphinidae (+1) unchanged | sankoff52.json : `net.unordered.key_nodes.<node>` = [2, 3]; `net.ordered/unordered.key_nodes.Theria` = [0], `.Delphinidae` = [1]; tree lengths `net.ordered.tree_length` 16, `net.unordered.tree_length` 13 |
| 2.9 | net 0 at Theria, +1 at Delphinidae; position 5: one loss on the therian stem, one gain (Q->K) on the delphinid stem | sankoff52.json : `net.ordered.key_nodes.Theria/Delphinidae`; `pos5.internal_node_changes`, `pos5.internal_nodes_outside_Theria_all_K` |
| 2.10; Table 7 | full panel: attainable minimum -2; chance criterion still fails (0.246); two dasyurid marsupials (*Sminthopsis crassicaudata*, *Sarcophilus harrisii*) at net -1 | floor.json : `A_min_attainable`, `q_4dp` (0.0266), `C_3dp`, `gate_C_indistinguishable_from_chance`, `observed_min`, `taxa_below_0` |
| 2.10; Table 7 | at registration, on the 38 taxa then sampled: attainable minimum -1, chance 0.726, both criteria failed | **not repo output** - cited from the recorded result of the registered test (q = 0.0084); the 38-taxon ledger version was not preserved, so these values cannot be regenerated (the surviving versions have 35, 45, 46 and 52 taxa) |
| 2.6 | 339 in-frame `AG`(30 nt)`GT` windows in the anchored intervals of 27 taxa; 72 (21%) net negative; two at -3; none of the 72 is an accepted cassette | rejected_charge.json : `n_windows`, `n_taxa_scanned`, `n_negative`, `frac_negative`, `n_minus3`, `n_negative_equal_to_ledger_cassette` |
| 2.6 | CAA (Q5), AAA (K6), GAA (E7) one substitution from a stop | stop_codons.json : `codons` |
| 2.3 | human cassette `ATCTTTGTGGACCAAAAAGAAAGGACATTT` | stop_codons.json : `human_cassette_dna` |

## Notes and known limitations

- **Methods 5.10, Reversal rule.** `branch_opportunity.py` applies all four rules of 5.10. The
  Reversal taxa are derived from the ledger, not typed: a taxon is excluded when
  (position 5 == K) XOR (net > 0). On the 52-taxon ledger this gives exactly *Mus musculus*
  (R, +1), *Oncorhynchus mykiss* (K, 0) and *Rattus norvegicus* (Q, +1). They are pruned from the
  tree before Fitch and enumeration (49 taxa counted). Without Murinae, Euarchontoglires is
  uniformly neutral and Resolution counts it once; the single +1 at Murinae had split it into
  four (Catarrhini [the three primates of the panel], *Heterocephalus*, Cricetidae, Murinae). Result: 13 branches, 12 opportunity +
  1 regain (Delphinidae), identical under both readings of ambiguous nodes and under the
  revised enumeration `enumerate_branches_v2` (`enumeration_v2_identical`).
  Earlier releases of this area shipped the count without Reversal (16 = 14 + 2, regains
  Murinae and Delphinidae); that count is kept only as the field
  `diagnostic_as_coded_no_reversal`, which is not a manuscript number. Panels 46 and 50 give
  12 and 13 branches with Reversal (diagnostic without Reversal: 13 + 2 and 14 + 2).
- **Ancestral net charge depends on the cost model.** Under ordered cost the deep nodes
  (Gnathostomata to Amniota) are +2; under unordered cost they are {+2, +3}, and Mammalia widens
  from {+1, +2} to {0, +1, +2, +3}. Theria (0) and Delphinidae (+1) are the same under both.
  The node sets are unchanged when the state range is narrowed to the observed -1..+4
  (`same_with_observed_state_range`). Only one multistate implementation is run on the
  52 taxa; the self-test checks the algorithm against exhaustive enumeration on small trees,
  not against a second implementation on the panel.
- **Charge floor.** On 52 taxa Prediction 1 (no taxon below 0) is falsified by observation
  (two dasyurids at -1). Gate A would now be met (-2 < -1); gate C still fails (0.246 > 0.05).
  The attainable minimum (-2) is below the observed minimum (-1).
- **First-pass intervals.** `rejected_charge.py` scans one anchored interval per taxon, chosen
  by the first upstream/downstream anchor pair found in the window FASTAs (see
  `extract_first_pass_intervals.py`). In 21 of the 27 intervals the accepted ledger cassette is
  not among the scanned windows (`n_windows_equal_to_ledger_cassette` = 6); many intervals end
  at a window-file boundary. The 339 / 72 / 2 distribution is reproduced exactly, but the
  wording "accepted cassettes included" applies to 6 taxa only.
- **Table S1 markdown.** The delivered `.md` is the script's markdown with column padding;
  `make_table_s1.py` applies that padding (`pad_md_table`) so the output is byte-identical.
  The Table S1 printed in the supplement differs editorially ("analyzed", "behavioral
  threshold" in 3 rows, caption wording); content is otherwise identical.
- `first_pass_intervals.fa.gz` is written with gzip mtime 0 (reproducible bytes);
  uncompressed md5 `6dfefe9c8bb7af09506ec4a002c62c7e` (134,171 bytes).

## Equivalence with the original analyses

Original scripts were run on copies of their inputs; category values in original outputs were
mapped with the ledger translation map (whole-cell exact match) before comparison.

| script | original output md5 | repo output md5 | identical? |
| :-- | :-- | :-- | :-- |
| build_ledger52.py | cc74cb25017a423dd0fc4da8283f2417 (mapped: 3be459c52d54876d85627b9e94e88a6c) | 3be459c52d54876d85627b9e94e88a6c | yes (after map) |
| paper_numbers52.py | b374b39b47b7f1203a788db46c1a5537 (mapped: fc82676799ac9b99fc0b8578154c1d9f) | fc82676799ac9b99fc0b8578154c1d9f | yes (after map; keys and order unchanged) |
| make_table_s1.py (.tsv) | 56f05880f489ac6ed0669f39d5c06e98 | 56f05880f489ac6ed0669f39d5c06e98 | yes (bytes) |
| make_table_s1.py (.md) | 2af7226be76a2b79a7e3d64af7c92ed5 (delivered) | 2af7226be76a2b79a7e3d64af7c92ed5 | yes (bytes; original rerun unpadded 932da9ff3327b788d0bed73dc7e23553, padding only) |
| branch_opportunity.py | panel 52/50/46 counts 14+2 / 14+2 / 13+2 (original, no Reversal) | `diagnostic_as_coded_no_reversal` of each panel | yes: counts, gains and branch lists identical for all three panels and both readings. The main output now applies Reversal (intended change: 13 branches, 1 regain) |
| data/ledger/tree52.nwk | `NEWICK` string of the original script, md5 be26de69e1238ddc12621bcaf6acb433 | `NEWICK` as read by the repo script, md5 be26de69e1238ddc12621bcaf6acb433 | yes (string identical; file = string + one newline, md5 cc2a9f89924dd4a6458727493d1a1413) |
| sankoff52.py | no original runs on 52 taxa (the original reads the 46-row ledger and a hard-coded 35-leaf tree) | sankoff52.json | new script; values match the ruled table (ordered +2 / unordered {2,3} / Mammalia {1,2} / Theria 0 / Delphinidae +1 / lengths 16 and 13) |
| floor.py | audit re-implementation output (A -2, q 0.0266, C 0.246) | floor.json | yes |
| rejected_charge.py | stdout b1e74031bd401af196edcd4194d47148 | json 322b7cda771f0e6c0087abb4310393e3 | yes: taxa 27, windows 339, full distribution and all 72 negatives identical; the 27 intervals the original scanned are byte-identical to the shipped ones |
| table1.py | audit re-implementation output | table1.json | yes (all group counts) |
| stop_codons.py | audit re-implementation output | stop_codons.json | yes (5 CAA, 6 AAA, 7 GAA) |

## Provenance

Original paths are relative to the project analysis folder; `R2_*_20260904` is the R2 package.

| repo file | original path | original md5 |
| :-- | :-- | :-- |
| scripts/ledger/build_ledger52.py | T5_CACNA1D_KKER_20260830/_build/build_ledger52.py | c5112635db8309df11bfadb24f91efcf |
| scripts/ledger/paper_numbers52.py | T5_CACNA1D_KKER_20260830/_build/paper_numbers52.py | 8520e9e8195015b1c6d1900269b659b0 |
| scripts/ledger/make_table_s1.py | T5_CACNA1D_KKER_20260830/_build/make_table_s1.py | 9807f900a2cab7e2afa126bc382bb4bf |
| scripts/ledger/rejected_charge.py | T5_CACNA1D_KKER_20260830/_build/rejected_charge.py | 861b0a0cc2657bffe05b35cbfa318519 |
| scripts/ledger/extract_first_pass_intervals.py | new (interval choice copied from rejected_charge.py) | - |
| scripts/ledger/branch_opportunity.py | T5_CACNA1D_KKER_20260830/_build/branch_opportunity.py (Reversal added; tree moved to data/ledger/tree52.nwk) | 4aea9182406636047a1570af90dc86b7 |
| data/ledger/tree52.nwk | `NEWICK` in T5_CACNA1D_KKER_20260830/_build/branch_opportunity.py | string md5 be26de69e1238ddc12621bcaf6acb433 |
| scripts/ledger/sankoff52.py | Sankoff routine adapted from T5_CACNA1D_KKER_20260830/_build/ancestral_sankoff.py; driver after audit re-implementation sankoff52_recompute.py | 1cfc723799702d466eec57813c1e5658 / 814f258f81a9f22fce7062693642ec74 |
| scripts/ledger/floor.py | audit re-implementation floor_recompute.py (definitions of the pre-registered floor test) | 4b1ccb9103ad2d810407b2d09ca26461 |
| scripts/ledger/table1.py | audit re-implementation table1_recompute.py | f397d1f65da2b739b09cb98320d254e2 |
| scripts/ledger/stop_codons.py | audit re-implementation stop_neighbors.py | d3f0657edd432b805ebab2f1a6797040 |
| scripts/ledger/check_manuscript_values.py, run.sh, _paths.py | new | - |
| data/ledger/first_pass_intervals.fa.gz, .tsv | derived from 28 window directories `v2_<taxon>_w` (genome store `T5_kker/`, first pass, 2026-08-31) | uncompressed 6dfefe9c8bb7af09506ec4a002c62c7e |
| results/ledger/ledger52.tsv | T5_CACNA1D_KKER_20260830/_build/fig_ledger52.tsv (translated) | cc74cb25017a423dd0fc4da8283f2417 |
| results/ledger/Table_S1_accessions_EN.tsv / .md | T5_CACNA1D_KKER_20260830/_build/Table_S1_accessions_EN.tsv / .md | 56f05880f489ac6ed0669f39d5c06e98 / 2af7226be76a2b79a7e3d64af7c92ed5 |
| results/ledger/branch_opportunity_panel52.json | new format (Reversal applied); the original output (947030d925e9745d605835910d8222cf) corresponds to its `diagnostic_as_coded_no_reversal` field | - |
| (input) data/ledger/new6_cassette_calls.tsv | R2_*_20260904/results/40_new_cassette_calls.tsv | bc328cfc7fa3cbd81c2290930e2019e2 |
| (input) data/ledger/table_s1_source.tsv | R2_*_20260904/results/Table_S1_accessions.tsv | 2ff34276f1350f2fb63a1c17b23842cd |
| (input) data/ledger/ledger46_base.tsv | T5_CACNA1D_KKER_20260830/_build/fig_ledger.tsv | 9d7ae32a36298a2bace489f48b8a842d |

## Correction 2026-09-29: splice of the cDNA-only taxon

`build_ledger52.py` sets `splice = NA` for *Scyliorhinus retifer* (a cDNA record: no genomic flank, acceptor not scorable; the 46-taxon base ledger had `ok`), and `data/ledger/ledger52.tsv` carries the corrected value. `paper_numbers52.py` and `table1.py` count splice-disabled taxa as `splice == broken` (before: `!= ok`), so the five Muroidea stay the only disabled taxa. Effect: acceptor-intact 47 -> 46, position 8 basic among them 45/47 -> 44/46; every other output is unchanged (all six figure SVGs byte-identical). The equivalence table above describes the scripts before this correction.
