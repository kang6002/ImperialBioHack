# Held-out indication test: ulcerative colitis (never used for training or tuning)
- UC drug targets by the same label rules: 56; not already CD/IBD labels: 24; in the bucket-1 pool: 18
- recall@100 (bucket-1 pool, 14,262 genes): 5/18 = 0.278; random expectation 0.13 genes (0.007); hypergeometric p = 1.2e-07
- median out-of-fold percentile of held-out UC targets: 0.98 (1 = top)
- held-out UC targets in the shipped top 100: 4 (IL2RA, IL2RG, PDCD1, TLR2)
- held-out genes: ALOX5, CCL11, CD14, CD40LG, F13A1, FFAR2, FKBP1A, GPR84, HRH1, IL2RA, IL2RB, IL2RG, MAP3K8, PDCD1, PTAFR, PTGS1, PTGS2, RIPK1, SELPLG, SLC6A2, TLR2, TNFRSF4, TPH1, TPH2
