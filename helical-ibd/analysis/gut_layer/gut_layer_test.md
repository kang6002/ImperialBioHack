# Gut-compartment layer: paired gate test (report only)

Same folds, 20 seeds, 20 bags, nested C; held-out set = the 34 bucket-1 known targets (as gate_report.md). Layer: 16 columns from `results/gut_layer/gut_compartments.csv`.

| setting | recall@100 [95%] | Δ vs production [95%] (seeds > 0) | importance-weighted Δ | held-out UC / psoriasis recall@100 |
|---|---|---|---|---|
| A production | 0.249 [0.206, 0.294] | - | - | 6/18 / 7/14 |
| B + gut layer | 0.262 [0.206, 0.294] | +0.013 [-0.029, +0.059] (9/20) | +0.025 | 4/18 / 6/14 |
| C trainable buckets 1+2 | 0.201 [0.147, 0.251] | -0.047 [-0.104, +0.015] (1/20) | -0.043 | 6/18 / 8/14 |
| D + gut layer, trainable 1+2 | 0.228 [0.190, 0.265] | -0.021 [-0.074, +0.045] (5/20) | +0.005 | 5/18 / 7/14 |

## Rank of gut-mechanism and reference genes (mean out-of-fold score; within the scored pool of each setting)

| gene | bucket | A production | B + gut layer | C trainable buckets 1+2 | D + gut layer, trainable 1+2 |
|---|---|---|---|---|---|
| MADCAM1 | 1 | 1296 | 2239 | 888 | 975 |
| ITGB7 | 1 | 385 | 331 | 394 | 269 |
| ITGA4 | 1 | 112 | 59 | 167 | 49 |
| CCR9 | 2 | not scored | not scored | 574 | 385 |
| NOD2 | 1 | 559 | 570 | 709 | 743 |
| ATG16L1 | 1 | 7157 | 6921 | 6253 | 5280 |
| MUC2 | 1 | 1009 | 1463 | 748 | 1105 |
| HNF4A | 1 | 8852 | 7466 | 3967 | 5293 |
| IL23R | 2 | not scored | not scored | 851 | 691 |
| IL17A | 2 | not scored | not scored | 415 | 440 |
| IFNG | 2 | not scored | not scored | 358 | 324 |
| CD3E | 2 | not scored | not scored | 2291 | 1594 |
| TNF | 1 | 69 | 48 | 62 | 54 |
| IL1B | 1 | 18 | 25 | 33 | 45 |
| LILRB2 | 1 | 3 | 3 | 4 | 3 |

**Decision rule (EPMF):** a setting replaces production only if its paired Δ recall@100 95% CI is above 0.
