# Biological rationale

Team La Presión

Half-page rationale for `top100_combined.csv`. The PDF for upload is `biological_rationale.pdf`, built from this text.

---

Differential expression does not distinguish a gene that drives pathology from one that limits it or one that marks infiltrating cells. We therefore ranked targets by a fixed hierarchy of evidence in which benefit in patients precedes genetic association, which precedes transcriptional and model evidence.

Fibroblasts and macrophages from the terminal ileum of 343 donors were analysed by donor-level pseudobulk DESeq2 with cohort, sex, age and cell number as covariates, and an effect was accepted only if it replicated in both cohorts. Geneformer embeddings of 69,005 cells, obtained through Helical, defined a disease axis in each cell type between healthy and inflamed donor centroids. The axis separated held-out donors (AUC 0.82 to 0.83), and genes were related to it by covariate-adjusted partial Spearman correlation.

Four rules determined entry. Positions 1 to 10 required a specific inhibitor at phase 3 or beyond in inflammatory bowel disease. Positions 11 to 84 required human genetic association together with clinical-grade tractability or an established immune or stromal function. Positions 85 to 94 required no prior evidence, only replicated upregulation (adjusted p < 0.05) and association with the disease axis in the same cell type (ρ ≥ 0.30, q < 0.05, also within Crohn's disease), with clinical-grade tractability. Positions 95 to 100 required that in silico knock-in of the gene alone shifted healthy fibroblasts toward the inflamed state further than every one of 119 negative controls, which 6 of 190 candidates achieved. Genes whose risk variants reduce function and targets whose inhibition is harmful or broadly immunosuppressive were excluded throughout, targets whose inhibitors failed in trials were excluded from positions 1 to 94, and no pathway contributed more than ten genes.

TNFSF15 (TL1A) illustrates the hierarchy. Its 1.4-fold increase in macrophages did not replicate, yet it ranks fourth because three anti-TL1A antibodies have reached phase 3.

In silico deletion was uninformative and received no weight. Deleting 50 upregulated genes moved cells no further than deleting 50 matched random genes (0.10 versus 0.09 axis units, p = 0.73), whereas knock-in of such a set did (1.73 versus 0.04). Amass was used to identify recent trials that Open Targets does not assign to a target, and it corroborated the clinical evidence without adding much that was new.

Relative to ranking by differential expression alone, the list spans 11 pathway groups rather than 6 and contains 10 targets of phase 3 agents rather than 1. Knock-in shows that a gene is sufficient to produce an inflamed profile, not that its inhibition is beneficial, so these genes occupy the lowest positions.
