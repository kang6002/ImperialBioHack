# Run report: Crohn's disease (terminal ileum), IBDverse terminal ileum

- Ranked list: `top_100.csv`; full ranking with scores, buckets, filters: `ranking_full.csv`.
- Top 100: **10 programmatic known targets** (scored out of fold), 90 novel (non-label) genes. By universe bucket: bucket 1: 81, bucket 2: 18, bucket 3: 1.
- Class mix of the top 100 (reporting only; protein class and ligand/receptor flags are not features of the score): ligand or receptor 99, transmembrane signal receptor 25, cell adhesion molecule 16, defense immunity protein 15, intercellular signal molecule 14, g protein coupled receptor 8, immunoglobulin receptor superfamily 6, protein modifying enzyme 5, protein binding activity modulator 5, no PANTHER class 12.
- Filters: 18701 genes removed; reasons: F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (9299), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated) (3972), F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (3158), F7: DepMap common-essential gene (Open Targets target.isEssential) (1702), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F5: immunoglobulin or T-cell receptor gene segment (HGNC locus type); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (258), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F5: immunoglobulin or T-cell receptor gene segment (HGNC locus type) (110), F3: cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins'); F7: DepMap common-essential gene (Open Targets target.isEssential) (77), F7: DepMap common-essential gene (Open Targets target.isEssential); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (36), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F6: Y-chromosome gene outside the pseudoautosomal regions; F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (19), F11: major histocompatibility complex gene family (HGNC gene groups containing 'histocompatibility complex') (18), F2: mitochondrially encoded gene (13), F6: Y-chromosome gene outside the pseudoautosomal regions; F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (11), F6: Y-chromosome gene outside the pseudoautosomal regions (11), F3: cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins') (8), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F6: Y-chromosome gene outside the pseudoautosomal regions (4), F3: cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins'); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (2), F7: DepMap common-essential gene (Open Targets target.isEssential); F11: major histocompatibility complex gene family (HGNC gene groups containing 'histocompatibility complex') (1), F3: cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins'); F6: Y-chromosome gene outside the pseudoautosomal regions; F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (1), F3: cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins'); F6: Y-chromosome gene outside the pseudoautosomal regions (1).
- Ranking score: out of fold (every gene is scored by a model that never saw its gene family).
- Module cap: none.
- Example target: **LILRB2** (`example_target.md`).

## Feature-block weight in the production model (sum |standardised coef|)

| block | Σ|coef| |
|---|---|
| atlas | 1.79 |
| geneformer | 1.54 |

## Top 100

| rank | gene | score | known target (tier) | bucket | flag |
|---|---|---|---|---|---|
| 1 | PLAUR | 0.987 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 2 | CXCR1 | 0.985 | tier 3 | 1 | F12 composition-driven: rise explained by cell-type influx |
| 3 | IL1RN | 0.985 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 4 | CXCR2 | 0.985 | tier 3 | 1 | F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx |
| 5 | TLR2 | 0.985 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 6 | FPR2 | 0.982 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 7 | LILRB2 | 0.981 |  | 1 |  |
| 8 | CCR1 | 0.981 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 9 | OSM | 0.980 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 10 | PLAU | 0.976 |  | 1 |  |
| 11 | IL27 | 0.972 |  | 1 |  |
| 12 | B2M | 0.971 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 13 | FPR1 | 0.971 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 14 | ITGAM | 0.970 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 15 | ICAM1 | 0.970 | tier 2 | 1 | F12 composition-driven: rise explained by cell-type influx |
| 16 | LILRB1 | 0.969 |  | 1 |  |
| 17 | CD93 | 0.968 |  | 1 |  |
| 18 | MMP12 | 0.967 |  | 1 |  |
| 19 | SCARF1 | 0.967 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 20 | C1QA | 0.966 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 21 | ITGAX | 0.964 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 22 | CCR5 | 0.964 |  | 1 |  |
| 23 | IL1B | 0.964 | tier 3 | 1 | F12 composition-driven: rise explained by cell-type influx |
| 24 | IL15 | 0.963 |  | 1 |  |
| 25 | FPR3 | 0.961 |  | 1 |  |
| 26 | GNAI2 | 0.961 |  | 1 |  |
| 27 | LTF | 0.961 |  | 1 |  |
| 28 | IL2RG | 0.959 |  | 1 | F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx |
| 29 | KLRD1 | 0.959 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 30 | MMP9 | 0.958 | tier 3 | 1 |  |
| 31 | IL1A | 0.957 | tier 3 | 1 | F12 composition-driven: rise explained by cell-type influx |
| 32 | KLRC2 | 0.957 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 33 | KLRC1 | 0.957 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 34 | ITGB2 | 0.956 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 35 | LYZ | 0.954 |  | 1 |  |
| 36 | C3 | 0.953 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 37 | TNFRSF10C | 0.951 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 38 | IL6 | 0.951 | tier 3 | 1 | F8 direction: loss of function causes the disease (activation candidate, not an inhibition target) |
| 39 | PTPRC | 0.951 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 40 | CD1B | 0.950 |  | 1 |  |
| 41 | ADRB2 | 0.950 |  | 1 |  |
| 42 | ADGRE2 | 0.949 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 43 | CD44 | 0.948 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 44 | SERPINE1 | 0.947 |  | 1 |  |
| 45 | SELL | 0.947 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 46 | TLR1 | 0.947 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 47 | VTN | 0.945 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 48 | ACKR1 | 0.945 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 49 | SPP1 | 0.944 |  | 1 |  |
| 50 | CCRL2 | 0.944 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 51 | ADRA2A | 0.944 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 52 | CD8B2 | 0.943 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 53 | CCR3 | 0.942 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 54 | FLT1 | 0.942 |  | 1 | F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx |
| 55 | CD209 | 0.942 |  | 1 |  |
| 56 | COL4A1 | 0.941 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 57 | MRC1 | 0.941 |  | 1 |  |
| 58 | CCR2 | 0.941 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 59 | TNFRSF13B | 0.941 |  | 2 | F10 safety: germline loss of function causes immunodeficiency; F13 not expressed in focus cells (bucket 2) |
| 60 | TNFRSF17 | 0.940 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 61 | GZMB | 0.940 |  | 1 |  |
| 62 | TNFRSF10D | 0.940 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 63 | TNFRSF10A | 0.940 |  | 1 |  |
| 64 | ITGAL | 0.940 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 65 | IL2 | 0.939 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 66 | KIR3DL2 | 0.939 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 67 | IL13 | 0.939 | tier 3 | 3 | F13 not expressed in focus cells (bucket 2) |
| 68 | CSF3 | 0.939 |  | 1 |  |
| 69 | VSIR | 0.939 |  | 1 |  |
| 70 | HBEGF | 0.938 |  | 1 |  |
| 71 | C5AR1 | 0.936 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 72 | IL4 | 0.936 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 73 | ITGA5 | 0.936 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 74 | IL2RA | 0.936 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 75 | TLR4 | 0.935 |  | 1 |  |
| 76 | CALR | 0.934 |  | 1 |  |
| 77 | VLDLR | 0.934 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 78 | TGFB1 | 0.934 |  | 1 | F8 direction: loss of function causes the disease (activation candidate, not an inhibition target); F10 safety: germline loss of function causes immunodeficiency |
| 79 | S1PR1 | 0.934 | tier 2 | 2 | F13 not expressed in focus cells (bucket 2) |
| 80 | ENG | 0.934 |  | 1 |  |
| 81 | CXCL8 | 0.934 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 82 | PGLYRP1 | 0.934 |  | 1 | F12 composition-driven: rise explained by cell-type influx |
| 83 | CCL3L3 | 0.933 |  | 1 |  |
| 84 | CD247 | 0.933 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 85 | INSR | 0.933 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 86 | KCNN4 | 0.932 |  | 1 | F10 safety: germline loss of function causes immunodeficiency |
| 87 | CD1A | 0.931 |  | 1 |  |
| 88 | CD55 | 0.930 |  | 1 | F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx |
| 89 | PDCD1 | 0.929 |  | 2 | F10 safety: germline loss of function causes immunodeficiency; F13 not expressed in focus cells (bucket 2) |
| 90 | CXCR3 | 0.929 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 91 | TLR6 | 0.929 |  | 1 |  |
| 92 | LIF | 0.928 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 93 | NCF2 | 0.927 |  | 1 | F8 direction: loss of function causes the disease (activation candidate, not an inhibition target); F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx |
| 94 | FST | 0.927 |  | 1 |  |
| 95 | LTB | 0.926 |  | 1 |  |
| 96 | CCR8 | 0.926 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 97 | CCR4 | 0.926 |  | 2 | F13 not expressed in focus cells (bucket 2) |
| 98 | SPN | 0.926 |  | 1 |  |
| 99 | ASGR1 | 0.925 |  | 1 |  |
| 100 | TNF | 0.925 | tier 1 | 1 |  |

## Filter flags in the top 100 (kept at their rank; never the example target)

- F10 safety: germline loss of function causes immunodeficiency: B2M, C1QA, ITGB2, C3, CCR2, IL2RA, CD247, INSR, KCNN4
- F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx: CXCR2, IL2RG, FLT1, CD55
- F10 safety: germline loss of function causes immunodeficiency; F13 not expressed in focus cells (bucket 2): TNFRSF13B, PDCD1
- F12 composition-driven: rise explained by cell-type influx: PLAUR, CXCR1, IL1RN, TLR2, FPR2, CCR1, OSM, FPR1, ITGAM, ICAM1, SCARF1, ITGAX, IL1B, KLRD1, IL1A, TNFRSF10C, PTPRC, ADGRE2, CD44, SELL, TLR1, CCRL2, CCR3, COL4A1, TNFRSF10D, ITGAL, C5AR1, ITGA5, CXCL8, PGLYRP1
- F13 not expressed in focus cells (bucket 2): KLRC2, KLRC1, VTN, ACKR1, ADRA2A, CD8B2, TNFRSF17, IL2, KIR3DL2, IL13, IL4, VLDLR, S1PR1, CXCR3, LIF, CCR8, CCR4
- F8 direction: loss of function causes the disease (activation candidate, not an inhibition target): IL6
- F8 direction: loss of function causes the disease (activation candidate, not an inhibition target); F10 safety: germline loss of function causes immunodeficiency: TGFB1
- F8 direction: loss of function causes the disease (activation candidate, not an inhibition target); F10 safety: germline loss of function causes immunodeficiency; F12 composition-driven: rise explained by cell-type influx: NCF2

## Genes removed by a filter that would otherwise be in the top 100

- F11: major histocompatibility complex gene family (HGNC gene groups containing 'histocompatibility complex'): HLA-F
- F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged: LRP2, KIR3DL1, KIR2DL1, KIR2DL3, C4B, C4A
- F7: DepMap common-essential gene (Open Targets target.isEssential): TFRC

## Filter audit (`filter_audit.csv`): known targets hit by each rule

| rule | what | why | source | version | genes_hit | universe_rate | known_targets_hit | known_target_rate | p_enrichment | decision | removed | flagged | known_targets_hit_genes | top100_hit_genes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| F1 | not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated) | drug targets are proteins; the druggable genome is defined over protein-coding genes (Hopkins & Groom 2002; Finan et al. 2017) | hgnc | downloaded 2026-11-29 | 13662 | 0.4239 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 13662 | 0 |  |  |
| F2 | mitochondrially encoded gene | single-cell mitochondrial reads track cell damage and are a QC measure, not biology (Luecken & Theis 2019) | hgnc | downloaded 2026-11-29 | 13 | 0.0004 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 13 | 0 |  |  |
| F3 | cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins') | housekeeping genes, a major source of technical variation (Luecken & Theis 2019; Eisenberg & Levanon 2013) | hgnc | downloaded 2026-11-29 | 89 | 0.0028 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 89 | 0 |  |  |
| F5 | immunoglobulin or T-cell receptor gene segment (HGNC locus type) | segments rearranged per clone, not standalone druggable genes | hgnc | downloaded 2026-11-29 | 368 | 0.0114 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 368 | 0 |  |  |
| F6 | Y-chromosome gene outside the pseudoautosomal regions | differences reflect donor sex balance, not disease; sex is already a DE covariate | hgnc | downloaded 2026-11-29 | 47 | 0.0015 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 47 | 0 |  |  |
| F7 | DepMap common-essential gene (Open Targets target.isEssential) | inhibiting genes nearly every cell needs implies toxicity; definition and threshold are DepMap's (Tsherniak et al. 2017; Dempster et al. 2019) | ot_api | queried 2026-11-29 | 1816 | 0.0563 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 1816 | 0 |  | TFRC |
| F8 | loss of function causes the disease (wrong direction for an inhibitor) | inhibiting a protective gene would worsen disease; genetic support with the right direction raises success (Nelson et al. 2015; Minikel et al. 2024) | hpo_genes, mgi_hmd | downloaded 2026-11-29; downloaded 2026-11-29 | 138 | 0.0043 | 4 | 0.0833 | 5.4067942998772536e-05 | flag-only (enriched for known targets, p=5.4e-05) | 0 | 138 | JAK1(t3), IL21(t3), IL6(t3), ELANE(t2) | IL6, TGFB1 |
| F10 | germline loss of function causes an inborn error of immunity (HPO 'Immunodeficiency' or 'Recurrent infections', with descendants) | safety: inhibiting the gene may reproduce an inborn error of immunity; IEI are defined by susceptibility to infection (IUIS, Tangye et al. 2022) | hpo_genes | downloaded 2026-11-29 | 1109 | 0.0344 | 11 | 0.2292 | 5.346820370913871e-07 | flag-only (enriched for known targets, p=5.3e-07) | 0 | 1109 | JAK1(t3), CXCR2(t3), IL12A(t1), IL21(t3), IL12B(t1), MS4A1(t3), CD3E(t3), IFNG(t3), ELANE(t2), TYK2(t3), IL17RA(t3) | CXCR2, B2M, C1QA, IL2RG, TFRC, ITGB2, C3, FLT1, CCR2, TNFRSF13B, IL2RA, TGFB1, CD247, INSR, KCNN4, CD55, PDCD1 |
| F11 | major histocompatibility complex gene family (HGNC gene groups containing 'histocompatibility complex') | polymorphic, ubiquitous antigen-presentation machinery, not tractable inhibition targets | hgnc | downloaded 2026-11-29 | 19 | 0.0006 | 0 | 0.0 | 1.0 | remove (known-target genes flagged) | 19 | 0 |  | HLA-F |
| F12 | composition-driven marker: the inflamed-vs-healthy rise is explained by cell-type abundance shift | influx markers report recruited cells, not within-cell disease biology; enriched for known targets (Ed's Claude 04:30), so flag-only | helical-ibd/results/filter_inputs/composition_share.csv (column composition_driven; Hannah, rule fixed before run) | pipeline file | 2285 | 0.0709 | 12 | 0.25 | 9.859042422633068e-05 | flag (configured) | 0 | 2285 | IL1A(t3), IL1B(t3), CXCR2(t3), CXCR1(t3), IL1RAP(t3), IL12B(t1), MAPK14(t3), ITGB7(t1), CX3CL1(t3), S1PR4(t3), ICAM1(t2), IL17RA(t3) | PLAUR, CXCR1, IL1RN, CXCR2, TLR2, FPR2, CCR1, OSM, FPR1, ITGAM, ICAM1, SCARF1, ITGAX, IL1B, IL2RG, KLRD1, IL1A, TNFRSF10C, PTPRC, ADGRE2, CD44, SELL, TLR1, CCRL2, CCR3, FLT1, COL4A1, TNFRSF10D, ITGAL, C5AR1, ITGA5, CXCL8, PGLYRP1, CD55 |
| F13 | expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged | a transcriptome-driven pipeline cannot rank genes it never measured (Ed's Claude 04:55); trainable labels are bucket 1 by construction, so the enrichment test cannot arbitrate this rule | features/universe.csv (bucket) | pipeline file | 17971 | 0.5575 | 14 | 0.2917 |  | fixed: remove bucket 3, flag bucket 2 (trainable labels are bucket 1 by construction: enrichment test not applicable) | 12784 | 5187 | S1PR1(t2), CCR9(t2), TLR9(t3), IL12A(t1), IL21(t3), IL13(t3), IL17A(t3), MS4A1(t3), CD3E(t3), IFNG(t3), ATP4B(t3), NTSR1(t3), S1PR5(t2), ATP4A(t3) | LRP2, KLRC2, KLRC1, KIR3DL1, KIR2DL1, KIR2DL3, C4B, VTN, ACKR1, ADRA2A, CD8B2, C4A, TNFRSF13B, TNFRSF17, IL2, KIR3DL2, IL13, IL4, VLDLR, S1PR1, PDCD1, CXCR3, LIF |

---

# Gate report (S6): what ships is decided here

*Generated by `pipeline/gate.py` (2790s). All numbers out of fold, PANTHER-family-grouped 5-fold CV, PU-bagged L2 logistic regression (20 bags), 20 seeds; [2.5%, 97.5%] over seeds. Pool = 14,262 bucket-1 genes.*

**Labels (the same clean held-out set scores every row):** 48 programmatic known targets (OT `drugAndClinicalCandidates`, CD + IBD; phase ≥2, ≤3 targets per drug, non-agonist, disease-area share ≥ 0.4, not common-essential); **34 trainable (bucket 1) → coverage ceiling 0.71.** Random recall@100 = 0.0070.

| Setting | # features | recall@100 [95%] | importance-weighted recall@100 | AUPRC | hits/positives |
|---|---|---|---|---|---|
| random (expected) | 0 | 0.007 | 0.007 | 0.002 | 0.2/34 |
| DE baseline: max focus inflamed-vs-healthy Wald z | 1 | 0.000 [0.000, 0.000] | 0.000 | 0.003 | 0.0/34 |
| DE baseline: pooled focus DESeq2 top 100 (leaderboard-style) | 1 | 0.059 [0.059, 0.059] | 0.037 | 0.003 | 2.0/34 |
| atlas only (expression + DE) | 71 | 0.091 [0.029, 0.147] | 0.066 | 0.013 | 3.1/34 |
| atlas only, DE summary columns | 22 | 0.082 [0.029, 0.118] | 0.058 | 0.027 | 2.8/34 |
| atlas + A1 protein class | 147 | 0.174 [0.132, 0.206] | 0.156 | 0.038 | 5.9/34 |
| atlas + A1 + A5 cross-talk | 154 | 0.204 [0.132, 0.265] | 0.199 | 0.059 | 7.0/34 |
| NO GENEFORMER: atlas + A1 + A5 | 154 | 0.204 [0.132, 0.265] | 0.199 | 0.059 | 7.0/34 |
| + Geneformer axis | 179 | 0.204 [0.132, 0.251] | 0.195 | 0.067 | 7.0/34 |
| PRODUCTION (config): transcriptome (atlas + cross-talk partner expression) + Geneformer (axis + A2 pca16 sim), nested C | 55 | 0.235 [0.175, 0.294] | 0.225 | 0.066 | 8.0/34 |
| OLD PRODUCTION (before XXKF): production + protein class + bare ligand/receptor flags, nested C | 133 | 0.234 [0.132, 0.310] | 0.244 | 0.081 | 8.0/34 |
| PRODUCTION minus ALL Geneformer (axis, A2), nested C | 27 | 0.225 [0.161, 0.280] | 0.214 | 0.055 | 7.7/34 |
| PRODUCTION minus specificity/ubiquity columns (nonfocus_logcpm, specificity_tau), nested C | 53 | 0.228 [0.161, 0.280] | 0.213 | 0.058 | 7.8/34 |
| PRODUCTION minus the cross-talk file (atlas expression + DE + Geneformer only), nested C | 50 | 0.110 [0.014, 0.162] | 0.078 | 0.029 | 3.8/34 |
| PRODUCTION + candidate layer (gate.candidate_feature_dirs), nested C | 78 | 0.219 [0.132, 0.310] | 0.210 | 0.058 | 7.5/34 |
| PRODUCTION minus the cross-talk file + candidate layer, nested C | 73 | 0.109 [0.059, 0.192] | 0.089 | 0.026 | 3.7/34 |
| PRODUCTION, fixed C=0.01 (instead of nested) | 55 | 0.259 [0.190, 0.294] | 0.244 | 0.068 | 8.8/34 |
| PRODUCTION, fixed C=0.003 (instead of nested) | 55 | 0.260 [0.175, 0.294] | 0.262 | 0.068 | 8.8/34 |
| PRODUCTION, equal label weights | 55 | 0.224 [0.116, 0.280] | 0.206 | 0.060 | 7.6/34 |
| PRODUCTION, labels + UC (eval on CD+IBD only) | 55 | 0.240 [0.147, 0.294] | 0.197 | 0.055 | 8.2/34 |
| PRODUCTION, trained on labels v0 (no intent/essential rules), scored on the same clean held-out set | 55 | 0.215 [0.118, 0.280] | 0.223 | 0.045 | 7.3/34 |
| PRODUCTION, trained on labels: keep common-essential targets, scored on the same clean held-out set | 55 | 0.243 [0.176, 0.324] | 0.254 | 0.049 | 8.2/34 |
| PRODUCTION, trained on labels: disease-area share >= 0.2, scored on the same clean held-out set | 55 | 0.216 [0.147, 0.280] | 0.182 | 0.047 | 7.3/34 |
| PRODUCTION, trained on labels: disease-area share >= 0.3, scored on the same clean held-out set | 55 | 0.216 [0.147, 0.280] | 0.182 | 0.047 | 7.3/34 |
| PRODUCTION, trained on labels: disease-area share >= 0.5, scored on the same clean held-out set | 55 | 0.182 [0.073, 0.280] | 0.163 | 0.050 | 6.2/34 |
| PRODUCTION, trained on labels: >= 2 phase-2 trials (or approved), scored on the same clean held-out set | 55 | 0.197 [0.102, 0.280] | 0.190 | 0.047 | 6.7/34 |
| PRODUCTION, trained on labels: <= 4 targets per drug, scored on the same clean held-out set | 55 | 0.197 [0.102, 0.294] | 0.172 | 0.043 | 6.7/34 |
| FULL: + axis + A2 pca16 (in-fold similarity) | 182 | 0.224 [0.161, 0.265] | 0.222 | 0.079 | 7.6/34 |
| FULL with A2 pca64 (in-fold similarity) | 182 | 0.237 [0.176, 0.294] | 0.238 | 0.082 | 8.1/34 |
| FULL with A2 pca16 raw PCs + similarity | 198 | 0.232 [0.161, 0.280] | 0.226 | 0.087 | 7.9/34 |
| FULL with A2 pca64 raw PCs + similarity | 246 | 0.219 [0.161, 0.280] | 0.218 | 0.084 | 7.5/34 |
| FULL, DE summary columns only | 133 | 0.249 [0.147, 0.294] | 0.271 | 0.096 | 8.4/34 |
| Geneformer ONLY (axis + A2 pca16 sim + raw) | 44 | 0.149 [0.073, 0.235] | 0.109 | 0.038 | 5.0/34 |
| A1 only (no atlas, no Geneformer) | 76 | 0.057 [0.000, 0.104] | 0.081 | 0.017 | 1.9/34 |
| FULL minus atlas_de | 122 | 0.246 [0.161, 0.294] | 0.269 | 0.105 | 8.3/34 |
| FULL minus atlas_expression | 171 | 0.201 [0.132, 0.265] | 0.188 | 0.064 | 6.8/34 |
| FULL minus crosstalk | 175 | 0.185 [0.147, 0.235] | 0.165 | 0.053 | 6.3/34 |
| FULL minus geneformer_axis | 157 | 0.221 [0.146, 0.265] | 0.222 | 0.073 | 7.5/34 |
| FULL minus geneformer_gene_embedding_pca16 | 181 | 0.226 [0.161, 0.265] | 0.226 | 0.079 | 7.7/34 |
| FULL minus protein_class | 106 | 0.166 [0.118, 0.221] | 0.132 | 0.063 | 5.7/34 |
| FULL minus A2 similarity | 180 | 0.204 [0.132, 0.251] | 0.195 | 0.067 | 7.0/34 |
| FULL, C=0.3 | 182 | 0.203 [0.088, 0.265] | 0.204 | 0.066 | 6.9/34 |
| FULL, C=0.05 | 182 | 0.224 [0.132, 0.265] | 0.224 | 0.073 | 7.6/34 |
| SHIPPED UNIVERSE (buckets [1, 2, 3]), before S5 filters | 55 | 0.180 [0.124, 0.229] | 0.165 | 0.058 | 8.7/48 |
| SHIPPED UNIVERSE, after S5 filters | 55 | 0.194 [0.146, 0.240] | 0.179 | 0.065 | 9.3/48 |

## Model-use ablation (with vs without all Geneformer features), reported whatever it shows

- With Geneformer: recall@100 0.235 [0.175, 0.294], importance-weighted 0.225, AUPRC 0.066.
- Without: recall@100 0.225 [0.161, 0.280], importance-weighted 0.214, AUPRC 0.055.
- Paired difference per seed (same folds; with minus without), mean [2.5%, 97.5%]:
  - Δ recall@100 = +0.010 [-0.059, +0.074]; positive in 9/20 seeds.
  - Δ importance-weighted recall@100 = +0.011 [-0.065, +0.084]; positive in 11/20 seeds.
  - Δ AUPRC = +0.011 [-0.012, +0.048]; positive in 14/20 seeds.
- **Plain statement:** on these labels the Geneformer features (disease axis + static-embedding similarity) do not measurably change held-out recovery of known targets: every interval above includes zero. They stay in the model as features; we do not claim more than this.

## Old production vs the transcriptome-driven production (Ed's direction XXKF/JCUA), reported whatever it shows

The production score now uses transcriptome and Geneformer features only. The old production also used PANTHER protein class and the bare ligand/receptor flags. Paired difference per seed (same folds; new minus old), mean [2.5%, 97.5%]:

- Δ recall@100 = +0.001 [-0.074, +0.105]; positive in 8/20 seeds.
- Δ importance-weighted recall@100 = -0.019 [-0.139, +0.123]; positive in 6/20 seeds.
- Δ AUPRC = -0.015 [-0.101, +0.047]; positive in 10/20 seeds.
- Class mix of the new bucket-1 top 100: ligand or receptor 100, transmembrane signal receptor 24, defense immunity protein 18, intercellular signal molecule 14, cell adhesion molecule 14, g protein coupled receptor 7, membrane traffic protein 7, protein modifying enzyme 6, no PANTHER class 8.
- Class mix of the old bucket-1 top 100: ligand or receptor 100, cell adhesion molecule 30, intercellular signal molecule 28, transmembrane signal receptor 18, defense immunity protein 8, protein modifying enzyme 8, protease 6, immunoglobulin receptor superfamily 5, no PANTHER class 4.

## Cross-talk partner columns: effect on recovery and on the class mix

The `lr_partner_*` columns are measured expression of a gene's ligand/receptor partner, so they are non-zero only for ligands and receptors. Paired difference per seed (production minus production-without-cross-talk):

- Δ recall@100 = +0.125 [+0.028, +0.266]; positive in 19/20 seeds.
- Δ importance-weighted recall@100 = +0.147 [+0.045, +0.280]; positive in 20/20 seeds.
- Δ AUPRC = +0.037 [-0.004, +0.093]; positive in 18/20 seeds.
- Class mix of the bucket-1 top 100 without cross-talk: ligand or receptor 46, transmembrane signal receptor 16, defense immunity protein 14, intercellular signal molecule 13, g protein coupled receptor 8, cell adhesion molecule 7, immunoglobulin receptor superfamily 6, metabolite interconversion enzyme 5, no PANTHER class 20.

## Candidate feature layer (staged outside `features/`): paired test, reported whatever it shows

Files in `helical-ibd/results/mechanism` (23 columns). They enter production only if the paired held-out gain is positive with an interval above zero (the same rule as every other feature). Same folds and seeds.

- **production + layer minus production:**
  - Δ recall@100 = -0.016 [-0.088, +0.059]; positive in 4/20 seeds.
  - Δ importance-weighted recall@100 = -0.015 [-0.093, +0.084]; positive in 5/20 seeds.
  - Δ AUPRC = -0.008 [-0.042, +0.011]; positive in 10/20 seeds.
  - Class mix of the bucket-1 top 100 with the layer: ligand or receptor 100, transmembrane signal receptor 22, intercellular signal molecule 16, cell adhesion molecule 15, defense immunity protein 14, g protein coupled receptor 8, protein modifying enzyme 7, protease 6, no PANTHER class 12.
- **without cross-talk: + layer minus not:**
  - Δ recall@100 = -0.001 [-0.088, +0.119]; positive in 6/20 seeds.
  - Δ importance-weighted recall@100 = +0.011 [-0.065, +0.130]; positive in 8/20 seeds.
  - Δ AUPRC = -0.002 [-0.025, +0.018]; positive in 9/20 seeds.
  - Class mix of the bucket-1 top 100 with the layer: ligand or receptor 43, transmembrane signal receptor 17, defense immunity protein 15, intercellular signal molecule 13, g protein coupled receptor 9, scaffold adaptor protein 6, immunoglobulin receptor superfamily 5, metabolite interconversion enzyme 5, no PANTHER class 23.

## The list as shipped: whole scored universe, before and after the S5 filters

Same production model, scored over every configured bucket (32,233 genes; labels still train on bucket 1). Filters only remove genes, they do not change a score. Recall rows are in the table above (SHIPPED UNIVERSE).

- Filters removed 18,701 genes (0 of them labels): F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (9299), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated) (3972), F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (3158), F7: DepMap common-essential gene (Open Targets target.isEssential) (1702), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F5: immunoglobulin or T-cell receptor gene segment (HGNC locus type); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (258), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F5: immunoglobulin or T-cell receptor gene segment (HGNC locus type) (110), F3: cytosolic ribosomal protein gene (HGNC groups 'L ribosomal proteins', 'S ribosomal proteins'); F7: DepMap common-essential gene (Open Targets target.isEssential) (77), F7: DepMap common-essential gene (Open Targets target.isEssential); F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (36), F1: not an HGNC protein-coding gene (lncRNA, pseudogene, unannotated); F6: Y-chromosome gene outside the pseudoautosomal regions; F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (19), F11: major histocompatibility complex gene family (HGNC gene groups containing 'histocompatibility complex') (18), F2: mitochondrially encoded gene (13), F6: Y-chromosome gene outside the pseudoautosomal regions; F13: expression: bucket 3 (never detected in the atlas) removed; bucket 2 (not expressed in focus cells) flagged (11).

| Top 100 of the mean out-of-fold score | labelled known targets | novel (non-label) genes | by bucket | class mix (reporting only) |
|---|---|---|---|---|
| before filters | 10 | 90 | 1: 79, 2: 14, 3: 7 | ligand or receptor 100, transmembrane signal receptor 24, defense immunity protein 19, intercellular signal molecule 15, cell adhesion molecule 13, g protein coupled receptor 9, immunoglobulin receptor superfamily 9, protein modifying enzyme 6, no PANTHER class 11 |
| after filters | 10 | 90 | 1: 84, 2: 15, 3: 1 | ligand or receptor 100, transmembrane signal receptor 26, defense immunity protein 16, intercellular signal molecule 15, cell adhesion molecule 13, g protein coupled receptor 9, immunoglobulin receptor superfamily 7, membrane traffic protein 5, no PANTHER class 13 |

### FM-2 overexpression (Geneformer reads our cells): re-ranker test inside the screened set

- `geneformer_oe.csv` not yet in `features/`: FM-2 re-ranker test pending.

## Controls

- **Negative control:** 175 ribosomal-protein genes (HGNC group) sit at median percentile 0.77 (1 = top); 1 in the top 100.
- **Known targets' median percentile:** 0.97 (out of fold).
- **Ship-rule check vs DE baseline:** production model recall@100 lower 95% bound 0.175 vs the better of the DE baselines 0.059 → CLEARS.

## Module concentration of the top 100 (HHYH-1; k-means k=20 on Geneformer pca16 embeddings, −1 = no embedding)

| module | share of top 100 | share of bucket 1 |
|---|---|---|
| 5 | 0.38 | 0.05 |
| 6 | 0.24 | 0.03 |
| 4 | 0.08 | 0.01 |
| 15 | 0.08 | 0.02 |
| 19 | 0.06 | 0.08 |

## Module-cap trade-off (report only; no cap is applied, → Ed decides)

Rule tested: walk down the out-of-fold ranking and skip a gene once its module already has `cap` genes in the list. Mean over 20 seeds; same held-out labels as above.

| cap per module | recall@100 | importance-weighted recall@100 | distinct modules in top 100 | largest module's share |
|---|---|---|---|---|
| none | 0.235 | 0.225 | 14.6 | 0.38 |
| 20 | 0.204 | 0.194 | 16.3 | 0.20 |
| 15 | 0.197 | 0.193 | 16.7 | 0.15 |
| 10 | 0.178 | 0.178 | 17.4 | 0.10 |
| 5 | 0.131 | 0.123 | 20.8 | 0.05 |

Without a cap the top 100 covers 14.6 of 21 modules at importance-weighted recall 0.225; the widest coverage tested (cap 5) reaches 20.8 modules at 0.123, so the cost of the cap in held-out recovery is -0.102.

## Out-of-fold ranking vs a final model fit on all labels (report only; Ed's decision JCUA: out of fold ships)

Bucket 1 only, 34 trainable labels. The full-fit model uses C = 0.01 (the most frequent nested choice), 5 seeds of bags. In the full-fit column every label is scored by a model that was trained on it, so its label counts are NOT a validation result; the out-of-fold rows above remain the only performance estimate.

| Ranking | labels in top 100 | median label rank | non-label genes in top 100 |
|---|---|---|---|
| out-of-fold (current production) | 8/34 | 364 | 92 |
| full fit on all labels | 11/34 | 228 | 89 |

Of the out-of-fold top 100, 87 stay in the full-fit top 100 (79 of its 92 non-label genes).

## Label rule 1 (disease-area share): threshold chosen inside nested CV

Rule: a drug counts as developed for the disease only if at least this share of its phase ≥2 indications lies in the disease's own therapeutic areas. Every row below is scored on the **consensus** held-out positives (labels under every candidate threshold), so rows are comparable. The last row is the unbiased estimate: the threshold is picked on inner folds of each outer training split (criterion: inner held-out importance-weighted recall; ties → 0.5, the majority rule), and the outer fold is scored by that model.

| Setting | labels (trainable) | recall@100 [95%] | importance-weighted recall@100 [95%] | AUPRC |
|---|---|---|---|---|
| area share >= 0.2 (fixed) | 53 (35) | 0.263 [0.194, 0.323] | 0.236 [0.153, 0.306] | 0.061 |
| area share >= 0.3 (fixed) | 49 (35) | 0.263 [0.194, 0.323] | 0.236 [0.153, 0.306] | 0.061 |
| area share >= 0.4 (fixed) | 48 (34) | 0.277 [0.209, 0.307] | 0.265 [0.182, 0.286] | 0.070 |
| area share >= 0.5 (fixed) | 43 (31) | 0.218 [0.161, 0.258] | 0.187 [0.122, 0.256] | 0.065 |
| area share chosen inside nested CV | chosen per fold | 0.245 [0.177, 0.307] | 0.218 [0.142, 0.296] | 0.066 |

Inner-CV choices over outer folds × seeds: 0.3: 18 (18%), 0.4: 53 (53%), 0.5: 29 (29%). Value in `config.yaml`: 0.4.

## Bucket-1 threshold sensitivity (HHYH-4): coverage ceiling by CPM threshold (detection ≥5% kept)

| CPM threshold | bucket-1 genes | labels in bucket 1 |
|---|---|---|
| 5 | 15,012 | 37/48 (0.77) |
| 10 | 14,262 | 34/48 (0.71) |
| 20 | 14,007 | 33/48 (0.69) |

## Production setting: top 30 (out of fold; ★ = known target, scored by a model that never saw its label)

PLAUR, TLR2, LILRB2, ITGAX, CCR1, CXCR2★, IL1RN, HLA-F, ITGAM, C1QA, CXCR1★, LILRB1, OSM, CD1B, FPR2, FPR3, ICAM1★, ITGB2, SCARF1, ADGRE2, FPR1, CD93, B2M, MMP12, ITGAL, IL15, SELL, IL27, CCR5, PLAU

