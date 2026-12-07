# R7 — correlated evolution of net charge > 0 (X) and electroreception (Y) — run

tree: tree52_timetree.nwk ; tips 52 ; root prior flat ; seed 20261122 ; cores 14
data (main): X=1 25 / X=0 27 ; ER present 13 / absent 28 / untested 11 (= unknown)

| variant | model | logL | k | AICc | dAICc | starts at best / starts | rates at the upper bound (100) | bootstrap P |
|:--|:--|--:|--:|--:|--:|:--|:--|--:|
| unknown | M0 | -37.4641 | 4 | 83.779 | 1.899 | 6/11 | - |  |
| unknown | M0h | -31.4747 | 9 | 85.235 | 3.355 | 5/12 | - |  |
| unknown | M1 | -31.2655 | 8 | 81.880 | 0.000 | 11/13 | 6 | 0.0020 |
| unknown | M2 | -33.6180 | 7 | 83.781 | 1.902 | 7/12 | - | 0.0160 |
| all_absent | M0 | -42.0802 | 4 | 93.011 | 5.505 | 6/11 | - |  |
| all_absent | M0h | -34.1267 | 9 | 90.539 | 3.033 | 5/12 | - |  |
| all_absent | M1 | -35.4627 | 8 | 90.274 | 2.768 | 4/13 | - |  |
| all_absent | M2 | -35.4806 | 7 | 87.507 | 0.000 | 2/12 | 5 |  |
| all_present | M0 | -39.6341 | 4 | 88.119 | 0.000 | 11/11 | - |  |
| all_present | M0h | -36.9473 | 9 | 96.180 | 8.061 | 4/34 | - |  |
| all_present | M1 | -37.0077 | 8 | 93.364 | 5.245 | 5/13 | - |  |
| all_present | M2 | -40.8190 | 7 | 98.183 | 10.064 | 10/34 | - |  |

check A (README 4c-20; maximum reached by 1 start only -> one refit with 33 random + the same warm starts):
- all_present M2: first logL -40.818963 (1/12 at the max) ; refit logL -40.818963 (10 at the max) ; used = A
- all_present M0h: first logL -38.478137 (1/12 at the max) ; refit logL -36.947285 (4 at the max) ; used = A

nesting (logL M1>=M0, M1>=M2, M0h>=M0; tol 0.01): unknown=ok all_absent=ok all_present=ok
bootstrap: null = M0 ; 1000 simulations ; used 1000 ; of these one-state (LR = 0) 44 ; dropped for nesting NG after one rerun 0 ; reruns 0
check B (README 4c-21): replicates 1..50, refitted 46 (fittable) with 11 random + the same warm starts ; LR_M1 or LR_M2 rose by > 0.1 in 1 (fail at >= 3) -> P stands
observed LR: M1 vs M0 = 12.3972 (P = 0.0020 ; without one-state replicates 0.0021) ; M2 vs M0 = 7.6923 (P = 0.0160 ; 0.0167)

## Decision (README 4c-12, fixed before the run)
- Rule 1 (correlated evolution supported: AICc M1 < M0 and < M0h, and bootstrap P < 0.05): **met**
- Rule 2 (consistent with charge as a prerequisite: AICc M2 < M0 and < M0h, and bootstrap P < 0.05): **not met**
- Wording in the paper in every case: "suggestive"; report the rows above whatever they show.

## Stochastic maps (events carrying the signal)

| model | event | mean | 2.5% | 97.5% | maps |
|:--|:--|--:|--:|--:|--:|
| M1 | Ygain_on_X1 | 4.09 | 0 | 9 | 100 |
| M1 | Ygain_on_X0 | 1.85 | 1 | 3.52499999999999 | 100 |
| M1 | Yloss | 6.30 | 1 | 10 | 100 |
| M1 | Xgain | 124.26 | 66 | 163.525 | 100 |
| M1 | Xloss | 122.58 | 65.475 | 161 | 100 |
| M0 | Ygain_on_X1 | 5.71 | 1 | 11 | 100 |
| M0 | Ygain_on_X0 | 1.62 | 0 | 4 | 100 |
| M0 | Yloss | 4.82 | 1 | 10 | 100 |
| M0 | Xgain | 3.76 | 2 | 9.04999999999998 | 100 |
| M0 | Xloss | 2.65 | 2 | 5 | 100 |

### Pass-throughs (README 4c-22): within-branch visits to X0Y1 shorter than 0.1 Myr, and the counts above without them
Description only; the decision is rule 12. A pass-through is not an "ER gain without charge".

| model | count | mean | 2.5% | 97.5% | maps |
|:--|:--|--:|--:|--:|--:|
| M1 | pass_in1_out1 | 0.02 | 0 | 0 | 100 |
| M1 | pass_in1_out4 | 1.83 | 1 | 3.52499999999999 | 100 |
| M1 | pass_in4_out1 | 1.19 | 0 | 3 | 100 |
| M1 | pass_in4_out4 | 120.19 | 62.475 | 158.525 | 100 |
| M1 | Ygain_on_X1_excl_pass | 4.09 | 0 | 9 | 100 |
| M1 | Ygain_on_X0_excl_pass | 0.00 | 0 | 0 | 100 |
| M1 | Yloss_excl_pass | 5.09 | 1 | 8.52499999999999 | 100 |
| M1 | Xgain_excl_pass | 2.24 | 1 | 4.52499999999999 | 100 |
| M1 | Xloss_excl_pass | 1.20 | 0 | 3 | 100 |
| M0 | pass_in1_out1 | 0.00 | 0 | 0 | 100 |
| M0 | pass_in1_out4 | 0.00 | 0 | 0 | 100 |
| M0 | pass_in4_out1 | 0.00 | 0 | 0 | 100 |
| M0 | pass_in4_out4 | 0.00 | 0 | 0 | 100 |
| M0 | Ygain_on_X1_excl_pass | 5.71 | 1 | 11 | 100 |
| M0 | Ygain_on_X0_excl_pass | 1.62 | 0 | 4 | 100 |
| M0 | Yloss_excl_pass | 4.82 | 1 | 10 | 100 |
| M0 | Xgain_excl_pass | 3.76 | 2 | 9.04999999999998 | 100 |
| M0 | Xloss_excl_pass | 2.65 | 2 | 5 | 100 |

time: fits 31 s ; bootstrap 1611 s (1000 sims) ; check B 280 s (46 refits) ; maps 3 s (100) ; total 1929 s
ESTIMATE for the full run (1,000 sims, 100 maps) on this machine with 14 cores: 32 min (0.5 h)
