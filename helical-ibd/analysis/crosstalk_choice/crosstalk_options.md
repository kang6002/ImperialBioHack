# Cross-talk KEEP vs DROP: what the shipped top-100 lists look like (input to Ed's decision)

*`analysis/crosstalk_choice/compare_options.py`. Current committed pipeline (labels 0.4, Harrish's filters), scratch run, 5 seeds (run.py default). KEGG test = Ed's Claude's `functional_check.analyse` (background = bucket 1). Descriptive; Devin's 20-seed gate gives the recall numbers.*

| | KEEP cross-talk | KEEP + mechanism | DROP cross-talk | DROP + mechanism |
|---|---|---|---|---|
| known targets in top 100 | 9 | 12 | 4 | 4 |
| ligand/receptor | 100 | 100 | 38 | 40 |
| PANTHER classes | 13 | 12 | 27 | 25 |
| F12 composition-flagged | 42 | 41 | 71 | 63 |
| bucket 1/2/3 | 91/9/0 | 88/11/1 | 100/0/0 | 98/2/0 |
| KEGG IBD hits (of 46) | 8 | 8 | 4 | 3 |
| KEGG IBD FDR | 7e-09 | 6.2e-09 | 0.0046 | 0.039 |
| KEGG pathways FDR<0.05 | 94 | 87 | 33 | 38 |

## Top enriched KEGG pathways (FDR < 0.05)

- **KEEP cross-talk:** Cytokine-cytokine receptor interaction; Hematopoietic cell lineage; Viral protein interaction with cytokine and cytokine receptor; Malaria; Rheumatoid arthritis; Amoebiasis
- **KEEP + mechanism:** Cytokine-cytokine receptor interaction; Hematopoietic cell lineage; Rheumatoid arthritis; Malaria; Amoebiasis; Tuberculosis
- **DROP cross-talk:** Cytokine-cytokine receptor interaction; Osteoclast differentiation; Staphylococcus aureus infection; Chemokine signaling pathway; Viral protein interaction with cytokine and cytokine receptor; Neutrophil extracellular trap formation
- **DROP + mechanism:** Cytokine-cytokine receptor interaction; Neutrophil extracellular trap formation; Osteoclast differentiation; Viral protein interaction with cytokine and cytokine receptor; Tuberculosis; Staphylococcus aureus infection

## run.py summary lines

- **KEEP cross-talk:** shipped list (all scored buckets, after filters): recall@100 0.188 (9/48), importance-weighted 0.178; nested C choices {0.003: 14, 0.01: 10, 0.03: 1} | out-of-fold (bucket 1, 5 seeds): recall@100 0.235 (8/34), importance-weighted 0.204, AUPRC 0.070; random ≈ 0.0070
- **KEEP + mechanism:** shipped list (all scored buckets, after filters): recall@100 0.250 (12/48), importance-weighted 0.219; nested C choices {0.003: 9, 0.01: 9, 0.03: 4, 0.1: 3} | out-of-fold (bucket 1, 5 seeds): recall@100 0.235 (8/34), importance-weighted 0.204, AUPRC 0.066; random ≈ 0.0070
- **DROP cross-talk:** shipped list (all scored buckets, after filters): recall@100 0.083 (4/48), importance-weighted 0.055; nested C choices {0.003: 12, 0.01: 9, 0.03: 3, 0.1: 1} | out-of-fold (bucket 1, 5 seeds): recall@100 0.118 (4/34), importance-weighted 0.074, AUPRC 0.036; random ≈ 0.0070
- **DROP + mechanism:** shipped list (all scored buckets, after filters): recall@100 0.083 (4/48), importance-weighted 0.055; nested C choices {0.003: 13, 0.01: 7, 0.03: 3, 0.1: 2} | out-of-fold (bucket 1, 5 seeds): recall@100 0.088 (3/34), importance-weighted 0.056, AUPRC 0.032; random ≈ 0.0070

## Top 25 genes

| rank | KEEP cross-talk | KEEP + mechanism | DROP cross-talk | DROP + mechanism |
|---|---|---|---|---|
| 1 | LILRB2 | ITGAX | AQP9 | AQP9 |
| 2 | CXCR2 | TLR2 | ITGAX | MNDA |
| 3 | LILRB1 | LILRB2 | IL1B | IL1B |
| 4 | CXCR1 | PLAUR | S100A12 | PROK2 |
| 5 | PLAUR | CXCR2 | NCF2 | ITGAX |
| 6 | C1QA | IL1B | FCGR3B | NCF2 |
| 7 | CCR1 | IL1RN | PROK2 | TNFAIP6 |
| 8 | ITGAX | ACKR1 | TNFAIP6 | CLEC7A |
| 9 | IL1RN | ICAM1 | FPR1 | S100A12 |
| 10 | OSM | ITGAM | FPR2 | FCGR3B |
| 11 | FPR2 | LILRB1 | S100A8 | FPR1 |
| 12 | ITGAM | MMP12 | MNDA | PLAUR |
| 13 | TLR2 | FPR1 | KCNJ15 | ADGRG3 |
| 14 | IL2RG | ADGRE2 | TLR2 | BCL2A1 |
| 15 | CD1B | ITGAL | FCN1 | TLR2 |
| 16 | FPR1 | IL2RG | FPR3 | KCNJ15 |
| 17 | ICAM1 | CXCL8 | CXCR2 | MCEMP1 |
| 18 | MMP12 | C1QA | MCEMP1 | CCL4L2 |
| 19 | PLAU | MMP9 | IL1A | LITAF |
| 20 | SCARF1 | CCR1 | CD300E | FFAR2 |
| 21 | ADGRE2 | ITGB2 | FFAR2 | FPR2 |
| 22 | CD93 | CD93 | HCAR3 | APOBEC3A |
| 23 | MMP9 | CD55 | SIRPB2 | CXCR2 |
| 24 | FPR3 | SELL | CSF3R | SIRPB2 |
| 25 | ITGB2 | FPR3 | ACOD1 | CSF3R |

## Genes only in DROP (vs KEEP): 76

AQP9, S100A12, NCF2, FCGR3B, PROK2, TNFAIP6, MNDA, KCNJ15, FCN1, MCEMP1, CD300E, FFAR2, HCAR3, SIRPB2, CSF3R, ACOD1, CLEC7A, HCAR2, FGR, SPI1, EREG, HCK, APOBEC3A, BCL2A1, CCL4L2, CLEC4E, NIBAN1, CLEC12A, ADGRG3, DNAAF1, PSTPIP2, LILRB3, FCGR2A, RHOH, GBP5, FCAR, MYO1G, GBP1, SIRPB1, S100Z, LAMP3, HSH2D, C3AR1, TNIP3, LITAF, NOD2, GK, LILRA5, RNASE6, SIGLEC1, CCR7, MEFV, IDO1, EGR3, SLAMF7, DAPP1, TREM1, TAGAP, CLEC4D, TYROBP, LCP2, MS4A4A, KRT23, CCL3L3, RAC2, C1QB, TIPE2, GLT1D1, GPR132, LILRB5, NLRP3, JAML, IGSF6, CSF2RA, VSIG4, APOBR
