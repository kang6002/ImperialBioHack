# Novelty-weighted variant (report only; shipped list unchanged)

Rule: score × (1 + w) for every non-training gene, ranked in the shipped pool. w = 0 is the shipped list.

| w | labels in top 100 | label ranks | overlap with shipped | held-out UC targets in top 100 | blog benchmark CD / IBD |
|---|---|---|---|---|---|
| 0.0 | 10 | 2, 4, 15, 23, 30, 31, 38, 67, 79, 100 | 100/100 | 4 (IL2RA, IL2RG, PDCD1, TLR2) | 30 / 24 |
| 0.002 | 9 | 4, 5, 16, 24, 32, 34, 41, 70, 86 | 99/100 | 4 (IL2RA, IL2RG, PDCD1, TLR2) | 30 / 23 |
| 0.005 | 9 | 7, 8, 20, 28, 34, 36, 46, 76, 88 | 99/100 | 4 (IL2RA, IL2RG, PDCD1, TLR2) | 30 / 23 |
| 0.01 | 9 | 8, 10, 26, 33, 40, 42, 54, 87, 99 | 99/100 | 4 (IL2RA, IL2RG, PDCD1, TLR2) | 30 / 23 |
| 0.02 | 7 | 18, 19, 35, 45, 64, 67, 84 | 97/100 | 4 (IL2RA, IL2RG, PDCD1, TLR2) | 28 / 21 |
| 0.05 | 3 | 62, 63, 95 | 93/100 | 4 (IL2RA, IL2RG, PDCD1, TLR2) | 25 / 19 |

## Genes leaving and entering, by w
- **w = 0.002:** leave: TNF | enter: SEMA4D
- **w = 0.005:** leave: TNF | enter: SEMA4D
- **w = 0.01:** leave: TNF | enter: SEMA4D
- **w = 0.02:** leave: IL13, S1PR1, TNF | enter: SEMA4D, PROC, SIRPA
- **w = 0.05:** leave: IL1B, MMP9, IL1A, IL6, IL13, S1PR1, TNF | enter: SEMA4D, PROC, SIRPA, TNFRSF13C, CSF2, EBI3, TIGIT

Note: held-out validation measures recovery of KNOWN targets, so it cannot choose w. The UC column is the only check on new discoveries, and it is small (18 genes in the pool).
