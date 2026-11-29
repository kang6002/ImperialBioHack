# Held-out indication gradient (report only; no indication below was used for training or tuning)

Targets by the production label rules, minus all CD/IBD labels; production out-of-fold scores; bucket-1 pool (14,262 genes); random recall@100 = 0.007.

| indication | group | held-out targets | in focus-expressed pool | in top 100 | recall@100 | fold over random | p | median percentile |
|---|---|---|---|---|---|---|---|---|
| ulcerative colitis | same disease family | 24 | 18 | 5 (CD14, IL2RA, IL2RG, SELPLG, TLR2) | 0.278 | 40× | 1e-07 | 0.98 |
| psoriasis | immune-mediated | 24 | 14 | 7 (CD14, CSF2, IL15, ITGAL, ITGB2, SELL, TLR2) | 0.500 | 71× | 2e-12 | 0.99 |
| rheumatoid arthritis | immune-mediated | 74 | 59 | 9 (CCR1, CCR5, CSF2, IL15, ITGAL, ITGB2, LTB, PTGER4, TNFRSF13C) | 0.153 | 22× | 3e-10 | 0.96 |
| asthma | immune-mediated | 47 | 34 | 6 (ADRB2, CSF2, IL2RA, IL2RG, KCNN4, SELL) | 0.176 | 25× | 1e-07 | 0.95 |
| Alzheimer disease | non-immune control | 69 | 47 | 2 (CCR5, KCNN4) | 0.043 | 6× | 0.04 | 0.75 |
| type 2 diabetes | non-immune control | 82 | 56 | 5 (ADRB2, ASGR1, CCR2, CCR5, TLR4) | 0.089 | 13× | 4e-05 | 0.93 |
| schizophrenia | non-immune control | 35 | 14 | 0 | 0.000 | 0× | 1 | 0.55 |
