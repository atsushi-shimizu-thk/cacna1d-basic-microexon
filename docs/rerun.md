# rerun: analyses re-run in November 2026 (version 2 of this record)

Version 2 adds the analyses that were re-run for the manuscript submitted to the *Journal of Molecular Evolution*
in December 2026. Besides `rerun/`, `figures_v2/`, `docs/rerun.md` and `docs/figures_v2.md`, version 2 changes six
files of version 1 (2026-10-06): `README.md`, `reproduce/run_offline.sh` (runs the two new checks), and the four
files corrected for the primate topology on 2026-11-20, `data/ledger/tree52.nwk`, `results/ledger/sankoff52.json`, `results/ledger/branch_opportunity_panel52.json` and `docs/ledger.md`
(see "Change of 2026-11-20 (topology)" below). Every other file is byte-identical to version 1 as published on
GitHub (commit 3fd64a0). `results/neutral/subtree.json` is the version-1 file. Re-running the neutral area can change
the last digit of one value, `poisson_P_le_observed`, depending on the platform's maths library (0.00979201353933983
in the file; 0.009792013539339832 on one Linux machine, aarch64 with glibc 2.35); the rounded values reported
(P = 0.0098) are the same.
The three analyses are:

1. gene-wide codon models in HyPhy 2.5.101 on a fixed 15-taxon topology (aBSREL, BUSTED, RELAX ten times);
2. maximum-likelihood ancestral states (Mk model, phytools) on the 52-taxon topology with TimeTree 5 branch lengths,
   compared with Sankoff parsimony at ten nodes;
3. the test of correlated evolution between positive net charge and electroreception (corHMM 2.8, parametric bootstrap).

`rerun/` is the analysis package as it was run on 2026-11-19 (HyPhy, Mk) and 2026-11-23 (correlated evolution),
with its inputs, logs and outputs. It is self-contained (paths are relative to `rerun/`).

## Running

```
bash rerun/run.sh          # offline check, Python 3 standard library only
bash rerun/run.sh full     # all stages; needs the conda environment made by rerun/00_setup_env.sh
```

The check verifies every shipped file of `rerun/` against `rerun/MANIFEST.tsv` and re-runs stages 30, 60 and 80 in a
temporary copy from the stored HyPhy JSON files, TimeTree answers and Mk outputs; their nine output files must be
identical to `rerun/results/run/` (two of them quote the md5 of the HyPhy JSON files, which changed when machine paths
were removed; these md5 values are mapped back through `rerun/SCRUB.tsv` before the comparison). HyPhy (stage 20), the Mk fits (70, 75; R phytools, numpy, scipy) and the
correlated-evolution test (90; R corHMM 2.8, about 30 min on 14 cores) are not part of the check.
`reproduce/run_offline.sh` runs the check after the version-1 areas.

## Stages

| stage | what | output (under `rerun/results/run/`) |
| :-- | :-- | :-- |
| `steps/10_check_inputs.py` | md5 of inputs; 15 sequences = leaves of the fixed tree; 52 leaves = ledger; labelled trees for HyPhy | `versions.txt`, `hyphy/labeled/*.nwk` |
| `steps/15_accession_map.py` | checks that the records used for five taxa are in the assemblies listed in Table S1 (NCBI) | `accession_map.tsv` |
| `steps/20_hyphy.sh` | aBSREL (foreground: platypus, echidna), aBSREL control (beaver, star-nosed mole, shrew), BUSTED, RELAX (test: echidna) ten times | `hyphy/*.json`, `hyphy/commands.txt`, `hyphy/hyphy_version.txt`, `hyphy/numerical_tolerance.tsv` |
| `steps/30_hyphy_table.py` | table of LRT, P, omega and K from the JSON files | `hyphy_table.tsv`, `hyphy_table.md`, `relax_replicates.tsv` |
| `steps/40_taxids.py` | NCBI Taxonomy IDs of the 52 taxa | `taxids.tsv` |
| `steps/50_timetree_fetch.py` | one TimeTree query per internal node (a second pair for Theria, Mammalia, Delphinidae) | `timetree_requests.tsv`, `timetree_raw/` |
| `steps/60_timetree_ages.py` | node ages (adjusted age), dated tree, unit-length tree | `node_ages.tsv`, `age_reversals.tsv`, `tree52_timetree.nwk`, `tree52_unit.nwk` |
| `steps/70_mk.sh` (`lib/mk.R`) | Mk fits and marginal ancestral states (phytools fitMk, ancr) | `mk/` |
| `steps/75_mk_crosscheck.py` | the same likelihoods and marginals by an independent Python implementation | `mk/mk_crosscheck.tsv` |
| `steps/80_decision.py` | parsimony vs likelihood at ten nodes, two characters | `decision_table.tsv`, `decision_table.md` |
| `steps/90_pagel.sh` (`lib/pagel.R`) | correlated evolution: four models, parametric bootstrap (1,000), stochastic maps, convergence checks | `r7/2031aca5c01c/` |

## Which file supports which part of the manuscript

| path (under `rerun/`) | what | manuscript |
| :-- | :-- | :-- |
| `inputs/CACNA1D_NT.hyphy.fna` | codon alignment, 15 taxa, 2,302 codons | Methods, Tests of selection; Table S1 (taxa of the selection tests) |
| `inputs/fixed15.nwk`, `results/run/hyphy/labeled/*.nwk` | fixed 15-taxon topology and the labelled foreground/test sets | Methods, Tests of selection |
| `results/run/hyphy/CACNA1D.aBSREL_FG.json`, `CACNA1D.aBSREL_CONF.json` | aBSREL on monotreme and control branches | Results, Gene-wide tests (LRT 0, corrected P = 1, omega 0.14; controls omega 0.02-0.06) |
| `results/run/hyphy/CACNA1D.BUSTED.json` | BUSTED | Results, Gene-wide tests |
| `results/run/hyphy/CACNA1D.RELAX_r01.json` ... `_r10.json`, `results/run/relax_replicates.tsv` | RELAX, ten runs of the same command | Table S3; Results and Methods (P 0.0025-0.0105 and K 0.20-0.55 in the seven converged runs; reported run r08) |
| `results/run/hyphy/CACNA1D.RELAX_single_run_before_rule11.json` | the second of the two single runs made before the ten-run procedure was fixed | Methods, Tests of selection ("Two single runs ... gave different estimates") |
| `results/run/hyphy_table.tsv`, `hyphy_table.md` | summary of the four tests | Results, Gene-wide tests |
| `results/run/hyphy/commands.txt`, `hyphy_version.txt`, `numerical_tolerance.tsv` | commands, HyPhy version, numerical self-check | Methods, Tests of selection |
| `inputs/tree52.nwk`, `inputs/ledger52.tsv`, `inputs/sankoff52.json` | 52-taxon topology, ledger, parsimony sets (copies of `data/ledger/` and `results/ledger/`) | Fig. 1; Table 4; Table 5 |
| `results/run/node_ages.tsv`, `timetree_requests.tsv`, `timetree_raw/`, `taxids.tsv`, `age_reversals.tsv` | TimeTree 5 ages, pairs queried, raw answers, the one zero-length branch set to 0.1 Myr | Table S5; Methods, Ancestral-state reconstruction |
| `results/run/tree52_timetree.nwk`, `tree52_unit.nwk` | dated tree and unit-length tree | Methods, Ancestral-state reconstruction; Table S4 |
| `results/run/mk/mk_fits.tsv`, `mk_marginals.tsv`, `mk_Q_*.tsv`, `mk_codingB_states.tsv` | Mk fits (AICc 28.30 vs 29.39 for position 5) and marginal probabilities | Table 4; Table S4; Results (Theria 0.933 and 0.749; Mammalia 0.774 and 0.587; unit tree 0.979) |
| `results/run/mk/mk_crosscheck.tsv` | independent recomputation | Methods (agreement within 10^-6 in log-likelihood, 10^-10 in marginal probability) |
| `results/run/decision_table.tsv`, `decision_table.md` | agreement / ambiguous / disagreement at ten nodes | Table 4; Results (19 agree, 1 ambiguous, 0 disagree) |
| `results/run/r7/2031aca5c01c/r7_models.tsv`, `r7_result.md` | four models, AICc, bootstrap P | Table S2; Results and Methods, Test of correlated evolution (P = 0.0020; 0.0021 without the 44 one-state datasets) |
| `results/run/r7/2031aca5c01c/r7_bootstrap_fits.tsv`, `r7_bootstrap_data.tsv` | the 1,000 simulated datasets and their fits | Methods, Test of correlated evolution |
| `results/run/r7/2031aca5c01c/r7_checkA.tsv`, `r7_checkB.tsv`, `r7_starts.tsv`, `r7_nesting.tsv`, `r7_selfcheck.tsv` | convergence checks, starting points, nesting order, independent recomputation of the likelihoods | Methods, Test of correlated evolution; Table S2 (starts at maximum) |
| `results/run/r7/2031aca5c01c/r7_simmap_counts.tsv`, `r7_simmap_passthrough.tsv` | stochastic maps | Methods, Test of correlated evolution |
| `results/run/accession_map.tsv` | records found in the listed assemblies | Table S1 |
| `logs/` | stage logs and the HyPhy screen logs of the runs | (provenance) |

The coding alignment itself was made in August 2026 (MACSE 2.07, trimAl 1.5.1; Methods, Tests of selection);
the alignment file is shipped here as the input of the re-run.

## What was changed when the package was archived

Listed file by file in `rerun/SCRUB.tsv` (md5 before and after). Only the following kinds of change were made:

- absolute paths of the machine that ran the package were removed from the HyPhy JSON files and logs
  (`file name` fields now read `inputs/...`);
- comments that named people and internal notes were rewritten; in `steps/50_timetree_fetch.py` and
  `00_setup_env.sh`, messages that named a person now say "the author"; for the Python files the syntax tree is
  identical before and after apart from these message strings;
- `inputs/timetree_substitutes.tsv`: the free-text reason column names no person; its md5 in
  `inputs/expected_md5.tsv` was updated accordingly (stage 10 checks it);
- `_guard.sh` and the provenance headers were translated into English (logic unchanged); the run used a
  Japanese-language version;
- `config.sh` no longer copies outputs to a cloud-sync folder; `run.sh` replaces the original runner.

Because `lib/pagel.R` changed (comments only), stage 90 computes a different fingerprint from the one that named
`results/run/r7/2031aca5c01c/` and would run again under `run.sh full`. `results/run/r7/039527984156/` is the first
real run of stage 90 (2026-11-22 22:5x JST, rules 1-18 only), stopped during the bootstrap after 16 replicates; it is
kept for completeness and none of its values is used. The outputs of `--dry` runs are not included, except the NCBI
Taxonomy answers cached by stage 40 during the dry run (`cache/taxonomy_raw/batch_dry_5.jsonl`), which the real run
reused. The cached NCBI sequence reports used by stage 15
(about 50 MB) are not included; stage 15 downloads them again.

## Rules fixed before the runs, and disclosures

This section is the English text of the rules written in the package README before each run (comments in the
scripts cite them as "README section 4", "rule 11", "4c-21" and so on; the numbering is kept). Dates are JST.
The rules were not changed after the results were seen, except where a disclosure below says otherwise.

### Section 4. HyPhy and Mk (written 2026-11-19, before the first real run)

1. HyPhy: the numbers of this re-run replace the August 2026 numbers in the text and the supplementary tables,
   whatever they are. The August JSON files are kept under names that mark them as replaced.
2. HyPhy: if any test is significant, it is reported as a result about the channel without the microexon, not as
   evidence about the microexon. A significant RELAX K < 1 on the echidna branch is read as consistent with the
   report that echidnas have fewer electroreceptors; ancestral reduction and an increase in the platypus are not
   distinguished.
3. Ancestral states: agreement = the state with the highest maximum-likelihood marginal probability belongs to the
   Sankoff most-parsimonious set and has a probability of at least 0.70 on the dated tree; ambiguous = it belongs to
   the set with a lower probability; disagreement = another state has the highest probability. Theria and Mammalia
   decide the wording of the text.
4. Age reversals: a branch whose parent age is equal to or smaller than its daughter age is set to 0.1 Myr and listed
   in `age_reversals.tsv`; the unit-length fit is the sensitivity analysis for this treatment.
5. Ages: TimeTree `adjusted_age`; `precomputed_age` and the confidence interval are kept in the table.
6. ARD rates at the boundary (0) are reported as they are. For position 5, the main model is the one with the lower
   AICc on the dated tree; the other is reported in the supplement.
7. Where TimeTree and `tree52.nwk` differ in topology or taxa, the fixed topology is kept and the age of the
   corresponding most recent common ancestor is used; every substituted leaf pair is listed.
8. Fitting: each model from the default starting values and ten random starting values (seed 20261119); the highest
   log-likelihood is used; all eleven values are logged.
9. HyPhy version: 2.5.101 (the version installed on 2026-11-19). The version used in August 2026 was not recorded,
   and the text does not say that the same version was used.
10. (added 2026-11-19, after the dry run stopped in all four tests with HyPhy's "Internal error in ComputeBranchCache",
    before the real run) Only when HyPhy stops at this numerical self-check, the same command is repeated once with
    `ENV="TOLERATE_NUMERICAL_ERRORS=1;"` (the remedy given in HyPhy's own error message; model and test unchanged).
    Whether it was used and the relative difference of the two likelihoods reported by HyPhy are written to
    `hyphy/numerical_tolerance.tsv`; above 1e-6 the test counts as failed. In the real run it was not needed.
11. (added 2026-11-19 22:0x, before the ten runs) RELAX is run ten times. Reason: two single runs with the same input,
    command and HyPhy 2.5.101 gave different numbers (K 0.225, LRT 10.56, P 0.0012; then K 0.550, LRT 7.60, P 0.0058),
    because RELAX starts from random values. The same command, with no added options, is run ten times and all ten
    JSON files are kept; the text reports K, LRT and P of the run with the highest log-likelihood under the
    alternative model; the supplement lists all ten runs. If significance differs among the runs, the Results say so.
    The two single runs are not counted among the ten; the JSON of the second is kept as
    `CACNA1D.RELAX_single_run_before_rule11.json`, and that of the first was overwritten by the second.
    aBSREL and BUSTED gave the same numbers in both runs and were not repeated.

### Section 4b. Changes after the first real run (2026-11-19 19:33-20:55)

The four HyPhy tests completed. Two nodes had no age, so the dated tree could not be built. Fixes:
- `inputs/taxon_aliases.tsv`: NCBI did not resolve the ledger spelling "Leucoraja erinacea"; the NCBI Taxonomy name is
  "Leucoraja erinaceus" (Taxonomy ID 7782). The ledger spelling was not changed.
- `inputs/timetree_substitutes.tsv`: TimeTree had no data for *Balaenoptera ricei*. As fixed in the plan (substitute a
  congener and list it), *B. edeni* (else *B. borealis*) was used.
- TimeTree answers and HyPhy JSON files already obtained were reused, not fetched again.
- One taxon has a TimeTree ID different from its NCBI ID (*Paramormyrops kingsleyae*: NCBI 1676925, TimeTree 91732);
  the names match; the table marks it `IDS_DIFFER`.

### Change of 2026-11-20 (topology)

`inputs/tree52.nwk`: `(Homo_sapiens,(Pongo_abelii,Macaca_fascicularis)Hominidae)Primates` was corrected to
`((Homo_sapiens,Pongo_abelii)Hominidae,Macaca_fascicularis)Catarrhini`; nothing else changed. `inputs/sankoff52.json`
was recomputed on the corrected tree: tree lengths are unchanged and no node set changed (only the node name).
Written before the next run: HyPhy results kept; one new TimeTree query; `age_reversals.tsv` reduced to Teleostei;
the ten-node table unchanged. The run confirmed these.
The same correction was made in the version-1 files `data/ledger/tree52.nwk`, `results/ledger/sankoff52.json`, `results/ledger/branch_opportunity_panel52.json` and `docs/ledger.md`; version 1
carried the earlier grouping. In the parsimony results only the node name changes (Primates to Catarrhini).

### Section 4c. Test of correlated evolution (written 2026-11-22, before the run; items 19-24 added 2026-11-23, before the run)

1. Characters: X = net charge > 0 (ledger column `net`); Y = electroreception (`present`, `present (validated)` = 1;
   `absent` = 0); the 11 untested taxa have Y unknown (both states allowed). Counts: X = 1 in 25, X = 0 in 27;
   Y present 13, absent 28, untested 11.
2. Tree: the dated tree of stage 60 (`tree52_timetree.nwk`, Myr); internal node names not used.
3. States (corHMM, collapse = FALSE): 1 = X0Y0, 2 = X0Y1, 3 = X1Y0, 4 = X1Y1 (the run stops if corHMM's legend differs).
   Simultaneous changes in both characters are not allowed.
4. Models: M0 = independent (Pagel 1994; 4 rates); M0h = the M0 structure within each of two rate classes with one
   rate of switching between classes, equal in both directions (9 rates; multirate independent model of Boyko and
   Beaulieu); M1 = dependent (Pagel 1994; 8 rates); M2 = M1 with the gain of Y on the X = 0 background (state 1 to 2)
   fixed at 0 (7 rates). The M0h pattern is checked against a matrix built with corHMM getFullMat.
5. Root prior: flat in every model and every fit, bootstrap included (M0h: flat over its 8 states).
6. Fitting of the real data (all three codings): 11 random corHMM starting points (seeds derived from 20261122) plus
   warm starts at the maximum-likelihood points of the nested models (M2 and M0h from M0; M1 from M0 and M2; order
   M0, M2, M1, M0h); the highest log-likelihood is used; all values in `r7_starts.tsv`; the number of starts within
   0.01 of the maximum is tabulated. corHMM default optimizer settings (upper 100, lower 1e-9).
7. Convergence by nesting order: logL(M1) >= logL(M0), logL(M1) >= logL(M2), logL(M0h) >= logL(M0) (tolerance 0.01).
   If violated, the model that is too low is refitted once from 33 starting points; if still violated, the row is not
   reported and the stage fails.
8. Independent check: each fit's likelihood is recomputed without corHMM (matrix exponential per branch, same root
   and same treatment of unknowns); a difference of 1e-6 or more is a failure.
9. AICc = -2 logL + 2k n/(n - k - 1), n = 52.
10. Bootstrap: null = the independent model (M0 or M0h) with the lower AICc on the real data. 1,000 datasets are
    simulated with its rates; the root state is drawn from its root posterior; hidden states are dropped; Y of the 11
    untested taxa is set to unknown as in the real data; seed 20261122; all datasets in `r7_bootstrap_data.tsv`.
    Each dataset is fitted with the four models from 2 random starts, the real-data estimate of the same model, and
    the warm starts of item 6. Item 7 is applied to each replicate (one refit with 6 random starts); replicates
    still violating it are excluded and counted (more than 5% = failure). Replicates in which X or Y has one state
    cannot be fitted and count as LR = 0; P without them is also reported.
11. LR = 2(logL(M1) - logL(null)), likewise for M2. P = (1 + number of used replicates with simulated LR >= observed
    LR) / (number of used replicates + 1). No chi-square distribution is used.
12. Decision: "supports correlated evolution" only if M1 has a lower AICc than both M0 and M0h and P(M1) < 0.05;
    "consistent with charge as a precondition" only if M2 has a lower AICc than both M0 and M0h and P(M2) < 0.05.
    Otherwise the M2 row is shown and the text says that the data do not distinguish it. In both cases the text
    says "suggestive", and every row is reported.
13. Sensitivity: the 11 untested taxa all coded absent, and all coded present; same four models and rules 6-9; no
    bootstrap.
14. Stochastic maps: 100 maps under M1 and under the null (phytools make.simmap with the fitted rates, the same flat
    root and treatment of unknowns, because corHMM 2.8 makeSimmap does not accept a numeric root prior). Counted:
    gain of Y on X = 1, gain of Y on X = 0, loss of Y, gain of X, loss of X (mean and 2.5-97.5%). The order of
    segments on a branch is checked on terminal branches with fully observed states before counting.
15. Parallel: every replicate and starting point has its own seed, so the number of cores does not change the result.
16. Expectation written before the run by the internal review (2026-11-20, verbatim): "charge > 0 is ancestral and
    widespread, so every ER gain falls on a charge > 0 background by chance alone; the signal mostly comes from
    mammals (monotremes, therians, Delphinidae) = 1-2 events. M0h may beat M1. If so, that is the result."
17. Disclosure. On 2026-11-22, during implementation, the four models were fitted to the real data in a cloud test
    (Linux, R 4.3.3, corHMM 2.8; 3 starting points, 4 simulations) to check that the code ran and how long it took;
    the log-likelihoods were therefore seen. Choices not in the specification of 2026-11-20 (one switching rate in
    M0h; the flat root; the number of starting points and the nested warm starts in items 6 and 10; drawing the
    simulated root from the posterior in item 10; counting one-state replicates as LR = 0) were written into this
    section after those values had been seen. The warm starts and the LR = 0 rule were added after a cloud dry run
    (20 simulations) in which, from random starts alone, the maximum of M2 was reached by 1 of 11 starts in one
    coding, and 2 of 20 replicates had one state, so that the run stopped below 95% usable replicates. They were not
    chosen by the direction of the result, but they cannot be called fixed in advance. Only the numbers of the
    single real run under these rules are used.
    Addendum 2026-11-23: items 19-24 were written after the internal review of 2026-11-23 and before a second cloud
    dry run, in which the real-data log-likelihoods were again visible. Three details not in that review were
    decided then: (a) check A is applied right after the model is fitted, and the warm starts of the following
    models come from the checked value; (b) in check B each model takes the higher of the original and refitted
    value, and P is not recomputed from the refitted values; (c) a pass-through is a visit that enters and leaves
    within one branch; segments touching a node are not counted. All were written before the results.
18. The dry run on the final machine used placeholder ages; its numbers are not results.
19. The internal review of 2026-11-23 (before the results) accepted the six choices of item 17 and item 14; a version
    of M0h with two switching rates (k = 10) is not added afterwards, whatever the outcome. The review did not open
    the outputs or the log of the first real run of stage 90 (2026-11-22, `r7/039527984156/`, stopped during the
    bootstrap). Items 19-24 were added after that run had been stopped.
20. Check A (starting points, real data): in every coding and model, if only one start comes within 0.01 of the
    maximum, the model is refitted once from 33 random starts plus the same warm starts and the higher value is
    used; both values in `r7_checkA.tsv`. Item 7 applies after check A. Reason: an under-fitted M0h biases toward
    support, an under-fitted M1 or M2 against it; the same rule applies to both.
21. Check B (asymmetry of starts in the bootstrap): replicates 1-50 (by number; unfittable ones are not replaced)
    are refitted from 11 random starts plus the same warm starts; for each model the higher value is kept; the
    number of replicates in which LR_M1 or LR_M2 rose by more than 0.1 is counted. Three or more = the stage fails
    and no P is reported; fewer than three = P is used unchanged and the count is reported (`r7_checkB.tsv`).
22. Pass-through (reported separately from item 14): a visit to state X0Y1 that enters and leaves within one branch
    in less than 0.1 Myr, split by way in (1 to 2, 4 to 2) and way out (2 to 1, 2 to 4); mean and 2.5-97.5% per map
    in `r7_simmap_passthrough.tsv`, with the item-14 counts excluding these events. Maps are descriptive; the decision
    is item 12. A pass-through is not cited in the text as a gain of electroreception without charge.
23. Rates at the corHMM upper bound (100 per Myr; >= 100 - 1e-6) are listed in `r7_models.tsv` (`at_upper`); k in AICc
    is the nominal number.
24. Wording in Methods: not "all choices were pre-registered", but that the rules were fixed before the final run and
    that two optimization details (nested warm starts; LR = 0 for one-state replicates) were added after trial fits
    on the same data. The disclosure of item 17 is archived here.

### Where the runs were checked before the real runs

The package was run end to end in a Linux cloud container with other versions (R 4.3.3, phytools 2.1.1,
HyPhy 2.5.59); those numbers were not used. NCBI and TimeTree were replaced there by test doubles (`tests/`).
The numbers in the manuscript come only from the runs on the author's macOS computer (HyPhy 2.5.101, R 4.4.3,
phytools 2.5.2, corHMM 2.8): HyPhy and Mk on 2026-11-19 to 2026-11-20, the test of correlated evolution on
2026-11-23 22:44-23:16.
