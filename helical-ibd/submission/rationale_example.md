# Example biological rationale (half page)

An example of the final text, written from the notes in biological_rationale_notes.md. All figures refer to the current list in top100_combined.csv. It may need trimming to fit half a page.

---

Differential expression in inflamed tissue does not distinguish a gene that drives pathology from one that limits it or one that marks infiltrating cells. We therefore ranked targets by a fixed hierarchy of evidence in which demonstrated benefit in patients precedes genetic association, which in turn precedes transcriptional evidence.

Transcriptional evidence was derived from fibroblasts and macrophages of the terminal ileum in 343 donors. Counts were summed per donor and cell type, with a minimum of ten cells per donor, and inflamed Crohn's disease was compared with healthy tissue using DESeq2 with cohort, sex, age and cell number as covariates. An effect was considered replicated when its direction agreed and nominal p was below 0.1 in each of two cohorts analysed separately. Geneformer embeddings of 69,005 cells were obtained through Helical. Within each cell type a disease axis was defined as the vector between the healthy and inflamed centroids, computed from donor means so that no donor was weighted by its cell number. The axis separated healthy from inflamed donors under leave-one-donor-out validation (AUC 0.82 to 0.83). Gene expression was related to the donor-level axis score by partial Spearman correlation adjusted for the same covariates, with Benjamini-Hochberg correction.

Three rules determined entry. Positions 1 to 10 required a specific inhibitory agent at phase 3 or beyond in inflammatory bowel disease. Positions 11 to 90 required human genetic association (score of at least 0.3, from Open Targets and colocalised eQTLs) together with either clinical-grade tractability or predicted tractability and an established immune or stromal function. Positions 91 to 100 required no prior evidence. A gene qualified if it was upregulated and replicated (adjusted p < 0.05), associated with the disease axis in the same cell type (ρ ≥ 0.30, q < 0.05, and positive at q < 0.05 among donors with Crohn's disease alone), and tractable at clinical grade. Within each tier, transcriptional support could raise a score by no more than 0.05 and could not move a gene between tiers.

Three rules determined exclusion. Genes were removed if their risk variants reduce function, if a specific inhibitor had failed in a clinical trial, or if inhibition is harmful, broadly immunosuppressive or lethal to most cell lines. No pathway contributed more than ten genes.

TNFSF15 (TL1A) illustrates the hierarchy. Its increase in macrophages was 1.4-fold and was not replicated, yet it ranks fourth because three anti-TL1A antibodies have reached phase 3.

In silico gene deletion with Geneformer was evaluated as a further source of evidence and rejected. Single deletions displaced cells by no more than 0.03 axis units against a between-cell standard deviation of 1.62, and positive controls were not separated from negative controls. Deletion of 50 upregulated genes had no greater effect than deletion of 50 expression-matched random genes (0.10 versus 0.09, p = 0.73). Deletion results were given no weight.

We are now exploring the converse perturbation, in silico knock-in, in which a single gene is forced to the highest expression rank in healthy cells. Unlike deletion, this readout responds. Forced expression of the 50 upregulated genes shifted healthy cells toward the inflamed state (1.73 versus 0.04 for random genes), and in a screen of 190 atlas-derived candidates in healthy fibroblasts, 8.4% exceeded two standard deviations of the negative controls compared with 2.5% of the controls themselves. A knock-in shows that a gene is sufficient to produce an inflamed profile, not that its inhibition is therapeutic, and it does not yet contribute to the ranking.

Amass was used to identify recent clinical trials that Open Targets does not assign to a molecular target. It corroborated existing clinical evidence, including the three anti-TL1A programmes, and added little that was new.

Relative to ranking by differential expression alone, the list spans 12 pathway groups rather than 6 and contains 10 targets of phase 3 agents rather than 1. Transcriptional and model evidence indicate where a target is active and do not establish that its inhibition is beneficial.
