# Junctions area: splice-junction counting at the CACNA1D / Cacna1d cassette

This area reproduces the RNA evidence of the paper: whether the 30-nt IVS2-S3 cassette
(human hg38 `chr3:53,754,915-53,754,944`, `IFVDQKERTF`) is spliced in public human RNA-seq,
in which GTEx tissues (Table 2), at what inclusion ratio (PSI), and whether the mouse
locus shows any cassette junction at 29, 30 or 31 nt.

## Run

    bash scripts/junctions/run.sh

Python 3 standard library only; about 15 s and < 1 GB RAM. No network. Every stage prints a
`GUARD_SUMMARY` line and the script exits non-zero on any failure. The last stage
(`report_numbers.py`) compares every manuscript number with its expected value and fails on
any difference.

Order: human detector -> Table 2 (with its 5 self-checks) -> PSI -> mouse detector (30 nt)
-> mouse rescan (29-31 nt) -> manuscript numbers.

## Scripts (`scripts/junctions/`)

| script | what it does | inputs | outputs |
|---|---|---|---|
| `detect.py` | Pre-registered 30-nt detector: enumerates junction pairs whose inner distance is 30 nt, applies thresholds (>= 2 samples, >= 5 reads), translates the candidate from the chromosome and requires >= 8/10 match to `IFVDQKERTL`; calibration = annotated 20-60-nt exons recovered; observability = max samples of an annotated junction. Used for human and (same defaults) for mouse. | `jx_*.tsv.gz`, locus slice | `full/human_detect.json`, `full/mouse_detect_30nt.json` |
| `slim_detect.py` | Drops only the `samples_raw` fields (per-sample lists, 79/247 MB) and records the md5 of the full file. | full detector JSON | `human_detect.json`, `mouse_detect_30nt.json` |
| `tissue_table.py` | Table 2: distinct GTEx samples carrying >= 1 of the two cassette junctions, per tissue (`--selftest`: 5 consistency checks). | `full/human_detect.json`, `samples_gtexv2.tsv.gz` | `tissue_table.json` (same schema as before; read by the figures area) |
| `psi.py` | PSI = mean inclusion-junction reads / (that + skipping-junction reads), per compilation. | `jx_gtexv2`, `jx_srav3h` | `psi.json` |
| `mouse_detect.py` | Mouse rescan at 29/30/31 nt with sequence matching (>= 8/10 to any of `IFVDRKERTF`, `IFVDQKERTF`, `IFVDQKERTL`), calibration, observability. SRAv1M only. | `jx_srav1m`, mm39 slice | `mouse_detect_29to31nt.json` |
| `check_locus.py` | Human locus facts on the hg38 slice: cassette coordinates, sequence and translation (main 2.3); the G-type (53,761,998) and H-type (53,762,551) exons reached by junctions from the cassette, 553 bp apart (main 2.4, "about 550 bp"). | hg38 slice, `jx_srav3h` | (printed) |
| `destructive_tests.py` | Seven perturbations of the real inputs, twelve detector checks (see below). | `jx_*.tsv.gz`, slices | `destructive_tests.json` |
| `report_numbers.py` | Collects all manuscript numbers; adds calibration as distinct exons as well as junction pairs (recomputed with the detectors' own functions, loaded via `ast`, and cross-checked against the detectors' counts) and PSI with per-side junction reads. | results above, `jx_*.tsv.gz` | `numbers.json` |
| `make_slices.py` | Provenance only (not run by `run.sh`): builds and verifies the locus slices from the full UCSC chromosomes. | UCSC `chr3.fa.gz` / `chr14.fa.gz` | `data/junctions/*_slice.fa.gz` |
| `jxlib.py` | Shared helpers: `Guard`, `cfg`, `tr`, `rc`, repo paths, and `load_slice`/`OffsetSeq` (slice indexed by absolute chromosome coordinates; any access outside the slice raises). | | |

## Inputs (`data/junctions/`)

See `data/junctions/MANIFEST.tsv` for md5 sums of the original uncompressed files and of the
shipped files. Junction tables are Snaptron/recount3 region queries (GTEx v8 = `gtexv2`,
SRAv3h, SRAv1M). Whole chromosomes (40-65 MB) are not shipped: the detectors read sequence
only between junction coordinates, so each slice spans min(start)..max(end) of all junction
rows on that chromosome (hg38 chr3:52,964,297-54,575,235; mm39 chr14:29,512,844-31,025,497).
`make_slices.py verify` confirmed both slices equal the corresponding region of the original
chromosome files.

**ENCODE1159 is not used.** The original mouse package also queried a compilation named
`encode1159`; its rows are on chr3 at human CACNA1D coordinates (a human compilation), so it
is excluded and the mouse assay uses SRAv1M only. This is the one intended difference from the
original runs:

| output | with encode1159 (original) | SRAv1M only (repo) |
|---|---|---|
| mouse 29-31-nt rescan: calibration pairs (`calibration_annotated_short_exons`) | 24 (16 SRAv1M + 8 encode1159) | **16** (= 10 distinct exons) |
| mouse 29-31-nt rescan: `compilations` | encode1159, srav1m | srav1m |
| mouse 29-31-nt rescan: observability, raw/matched counts at 29/30/31 nt, verdict | 176,889; 23/21/17; 0/0/0; not detected | unchanged |
| mouse 30-nt detector: `compilations`/`calibration` entries for encode1159; `shifted` list | present; 3,699 | absent; 3,688 (the 11 removed were encode1159 chr3 rows) |
| mouse 30-nt detector: SRAv1M values, 4,866 candidates, 193 threshold-passing, best match 4/10, verdict | | unchanged |

## Manuscript numbers produced (all checked in `results/junctions/numbers.json`)

| manuscript | value | output : key |
|---|---|---|
| Abstract, 2.5, Table 2 | detected in 13 human tissues; max detection rate 2.8% (cerebellar hemisphere, 7/250) | `tissue_table.json`: `n_tissues`, `max_rate_pct`, `rows` |
| 2.5 | GTEx pair: 22 samples, 24 reads (smaller of the two junctions) | `human_detect.json`: `hits` (gtexv2, 53754915-53754944) = `tissue_table.json`: `samples_min_over_junctions`, `reads_min_over_junctions` |
| 2.5 | SRAv3h pair: 152 samples, 261 reads | `human_detect.json`: `hits` (srav3h; the exon has 4 junction pairs, one per downstream junction; this is the one with most samples, the others are 1/1, 1/1, 2/2 and fail the thresholds) |
| 2.5 | upstream junction 26 samples, downstream 22; 34 distinct, 14 both | `psi.json`: `gtexv2.incl1_samples/incl2_samples`; `tissue_table.json`: `samples_distinct`, `samples_both_junctions` |
| 2.5, Table 2 | all 13 rows (positive/total, rate) ; cerebellum 1.75% (text 1.8%) | `tissue_table.json`: `rows` |
| 2.5, 3.x | PSI 0.064% (GTEx), 0.076% (SRAv3h) | `psi.json`: `*.psi` |
| 2.5 | GTEx inclusion reads 26/24 in 26/22 samples; 1 skipping junction, 39,052 reads, 8,982 samples | `psi.json`: `gtexv2.*` |
| 2.5 | SRAv3h inclusion reads 293/265 in 168/156 samples; 3 skipping junctions, 368,861 reads | `psi.json`: `srav3h.*` (downstream side sums 4 junctions) |
| 2.5, 5.8 | calibration: 7 annotated short exons (27-60 nt; 9 flanking-junction pairs), human | `numbers.json`: `calibration.gtexv2/srav3h` (same 7 exons in each compilation); `human_detect.json`: `calibration.*.annotated_short_exons` = 9 |
| 2.5, 5.8 | observability 13,552 (GTEx), 62,665 (SRAv3h) | `human_detect.json`: `compilations.*.annotated_max_samples` |
| 2.5, 5.7, Sup Note 1 | thresholds >= 2 samples, >= 5 reads; match >= 8/10 | `*_detect.json`: `criteria`; `mouse_detect_29to31nt.json`: `match_min` |
| 2.7, 5.7 | mouse 29/30/31 nt: no qualifying junction (0/0/0 sequence-matched) | `mouse_detect_29to31nt.json`: `per_length.*.sequence_matched`, `verdict` |
| 2.7, Sup Note 1 | mouse calibration 10 annotated short exons (27-60 nt; 16 flanking-junction pairs) | `numbers.json`: `calibration.srav1m`; `mouse_detect_29to31nt.json`: `calibration_annotated_short_exons` = 16 |
| 2.7, Sup Note 1 | mouse observability 176,889 samples | `mouse_detect_29to31nt.json`: `annotated_max_samples` (= `mouse_detect_30nt.json`: `compilations.srav1m.annotated_max_samples`) |
| Sup Note 1 | 4,866 candidate 30-nt junction pairs; none >= 8/10; best 4/10 | `mouse_detect_30nt.json`: `compilations.srav1m.exon30_candidates`, `hits[*].match_consensus`, `verdict` |

Sup. Fig. 4 is drawn by the figures area from `tissue_table.json`.

## Destructive tests (`destructive_tests.py`; main 2.5, 5.8; Sup Note 1)

The harness of the original runs (2026-09-01, "7/7 passed" on synthetic data) did not survive. It was
rebuilt on 2026-09-29 on the **real shipped inputs**: each test perturbs a copy of `data/junctions/jx_*.tsv.gz`
in one declared way, runs the detector, and checks the call. Seven perturbations, twelve checks:

| test | perturbation (copy of the real input) | detector | required call | result |
|---|---|---|---|---|
| B1 | none | `detect.py` human | used | used |
| B2, B3 | none | `detect.py` mouse 30 nt; `mouse_detect.py` 29-31 nt | not used / not detected | same |
| D1 | the two cassette junctions removed (2 GTEx rows, 5 SRAv3h rows) | `detect.py` human | not used | not used |
| D2 | cassette junctions cut to 1 sample | `detect.py` human | undetermined (pair below threshold) | undetermined |
| D3 | cassette junctions cut to 2 samples x 2 reads | `detect.py` human | undetermined | undetermined |
| D4 | downstream cassette junction moved 1 nt upstream (29-nt decoy) | `detect.py` human | not used | not used |
| D5 | downstream cassette junction moved 1 nt downstream (31-nt decoy) | `detect.py` human | not used | not used |
| D6 | every annotated junction pair forming a 20-60-nt exon removed (calibration count -> 0) | both mouse detectors | undetermined (detector blind) | undetermined |
| D7 | every annotated junction cut to 99 samples (observability -> 99) | both mouse detectors | undetermined (locus not measured) | undetermined |

Each test also checks that the perturbation took effect (no 30-nt hit left at the cassette after D1, D4, D5;
calibration 0 after D6; observability < 100 after D7). The required calls are the pre-registered decision
table; the manuscript's weaker criterion ("a detector still returning a positive is rejected") is recorded
per check as `manuscript_criterion_met`.

**Defect found and fixed.** On first run, `detect.py` failed D2, D3, D6 and D7
(`results/junctions/destructive_tests_before_fix.json`): it returned "not used". The detector **did not implement two
of the pre-registered `undetermined` conditions** for the case in which unrelated 30-nt pairs pass the thresholds
(44 in the perturbed human inputs, 192-193 in the perturbed mouse inputs): a cassette pair below threshold, and a failed calibration or an
unmeasured locus. Two verdict branches were **added** ahead of "not used" (commented in the script); they did not exist
before, so a diff shows additions, not a reordering. The manuscript sentence "returns a negative when the calibration set
is removed" described this defective behaviour correctly from 2026-09-01 on. `mouse_detect.py`, which carries the mouse
absence call of the paper, had the blockers and passed D6 and D7 before the fix. **Every output on the shipped data is
byte-identical before and after the fix.** The positive control for the mouse path is not a destructive test but the
calibration: 10 annotated short cassette exons (16 flanking-junction pairs) are recovered at the same locus, and D6
shows the call becomes `undetermined` when they are removed.

(`tissue_table.py --selftest` is a different, five-check consistency test of Table 2 only.)

## Equivalence with the original scripts

Each original script was run on a copy of its original inputs (mouse runs with the SRAv1M
file only), and the repo script on the shipped inputs (gzip + locus slices). Output md5s:

| script | original output md5 | repo output md5 | identical? |
|---|---|---|---|
| `detect.py` (human) | c6c30514ee56e4565c3255c61fabc96f (= stored original) | 55cf1579245090d7d0763c04c16f69f2 (`full/human_detect.json`) | byte-identical after replacing the 2 translated strings (verdict, criteria note) |
| `detect.py` (mouse, SRAv1M) | def607ae6578249934be9989c6e6b935 | 3b123c26a1979773a31c757ae22ad0a2 (`full/mouse_detect_30nt.json`) | byte-identical after replacing the 2 translated strings |
| `tissue_table.py` | 6091e04b19a33ec77237e37bc6e35192 (= stored original) | 6091e04b19a33ec77237e37bc6e35192 | byte-identical |
| `psi.py` | f59f8e8e9b1c4c50dfe4393e41b108b8 (= stored original) | 3b65ae995d2f63e2e12a2b020a69c5f1 | byte-identical after replacing the translated note |
| `mouse_detect.py` (SRAv1M) | 1d9c8863ee2c76d74a32fab7c6edbf9b | 7c488350787c6c2f25c6833c7f861438 | byte-identical after replacing the 2 translated strings |
| `slim_detect.py` | (new) | human 4317db1f0a4e16ea8ef090fb6b356c8e, mouse 197a3e74e4dc58528e5a06d938618b7d | equals full output minus `samples_raw` (checked) |

Re-running the originals with ENCODE1159 included reproduced the stored original outputs
exactly (mouse 30-nt de42a17ac0c47e2f48ec82be0425de97, 29-31-nt c0cfc325dcc2186569636ce453587217).
Changes to code are limited to: input/output paths (command-line arguments and repo-relative
defaults), reading gzipped inputs, the locus slice loader, English messages and verdict
strings, and non-zero exit codes when nothing could be processed (the originals exited 0
with "not applicable" when inputs were missing).

## Provenance

Original paths are relative to the folder holding the original analysis packages; package folders are abbreviated to their
ASCII prefix (`T6_` = human RNA junction package, `T6b_` = mouse RNA junction package,
`R2_` = pre-submission fill-in package of 2026-09-04).

| repo file | original path | original md5 |
|---|---|---|
| `scripts/junctions/detect.py` | `T6_/steps/50_detect.py` (identical file in `T6b_/steps/50_detect.py`) | 7166987d6c0423ec251e06024c4f2f87 |
| `scripts/junctions/tissue_table.py` | `T5_CACNA1D_KKER_20260830/_build/t6_tissue_table.py` | af0725722b45b7ed28c23e52bf3d8190 |
| `scripts/junctions/psi.py` | `R2_/steps/62_psi.py` (settings from `R2_/config.sh`, 4b586cea2903eea7e0a3c06fc7e8cf5d) | d58a56fd05b5361b80b89746f2ed2c24 |
| `scripts/junctions/mouse_detect.py` | `R2_/steps/72_mouse_detect.py` | 14442ee4e2b3191eed265b8e11056a85 |
| `scripts/junctions/jxlib.py` (Guard, cfg, tr, rc) | `R2_/lib/_common.py` | 7b83b193ab088daba8b10df2234abb49 |
| `scripts/junctions/slim_detect.py`, `report_numbers.py`, `make_slices.py`, `run.sh` | new | |
| `data/junctions/*` | see `MANIFEST.tsv` | |
| `results/junctions/tissue_table.json` | `T5_CACNA1D_KKER_20260830/_build/t6_tissue_table.json` | 6091e04b19a33ec77237e37bc6e35192 |
| `results/junctions/psi.json` | `R2_/results/62_psi.json` | f59f8e8e9b1c4c50dfe4393e41b108b8 |
| `results/junctions/full/human_detect.json` | `T6_/results/50_detect.json` | c6c30514ee56e4565c3255c61fabc96f |
