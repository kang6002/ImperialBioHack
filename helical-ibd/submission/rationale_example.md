# Example biological rationale (half page)

An example of the final text, written from the notes in biological_rationale_notes.md. All figures refer to the current list in top100_combined.csv. It runs to about 510 words and may need trimming.

---

Differential expression in inflamed tissue does not distinguish a gene that drives pathology from one that limits it or one that merely marks infiltrating cells. We therefore ranked targets by a fixed hierarchy of evidence, applied to fibroblasts and macrophages from the terminal ileum of 343 donors, in which evidence of therapeutic benefit in patients takes precedence over evidence of transcriptional change.

The first ten positions were assigned to targets of a specific inhibitory agent that has reached phase 3 or beyond in inflammatory bowel disease. Under this criterion TNFSF15 (TL1A) ranks fourth, although its increase in macrophages was modest (1.4-fold) and was not replicated. Three anti-TL1A antibodies are in phase 3, and one produced clinical remission in 26% of patients with ulcerative colitis compared with 1% on placebo in a randomised phase 2 trial. Positions 11 to 90 required human genetic association with the disease together with either clinical-grade tractability or an established immune or stromal function. Genetic association alone was considered insufficient, and 20 loci with no supporting biology were removed.

Positions 91 to 100 required no prior evidence. A gene qualified if its expression was higher in inflamed than in healthy tissue in both cohorts (adjusted p < 0.05, with donors as the unit of replication) and if it was associated, in the same cell type, with a disease axis derived from Geneformer embeddings of 69,005 cells (partial ρ ≥ 0.30, q < 0.05, with the association also present among donors with Crohn's disease alone). This axis separated healthy from inflamed donors not used in its construction (AUC 0.82 to 0.83). Two of the ten genes admitted, FCGR3A and CASP1, have no genetic association with the disease.

Across all positions we excluded genes whose risk variants reduce function, including NOD2, targets whose inhibitors failed in clinical trials, and targets whose inhibition is harmful or broadly immunosuppressive. No pathway contributed more than ten genes.

We also performed in silico gene deletion with Geneformer. Deletion of single genes displaced cells by no more than 0.03 axis units, against a between-cell standard deviation of 1.62, and positive controls were not separated from negative controls. Deletion of 50 disease-associated genes had no greater effect than deletion of 50 expression-matched random genes (0.10 versus 0.09, p = 0.73). Forced expression of a comparable gene set did shift healthy cells toward the inflamed state (1.73 versus 0.04). The deletion experiments were therefore uninformative and were given no weight in the ranking.

Amass was used to identify recent clinical trials that Open Targets does not assign to a molecular target. It confirmed the three anti-TL1A programmes and an anti-IL-36R antibody and identified a phase 2 trial of an anti-OX40 antibody. Its yield was low and it served to corroborate the clinical evidence.

Relative to a ranking by differential expression alone, the list spans 12 pathway groups rather than 6 and contains 10 targets of phase 3 agents rather than 1. The genes admitted on atlas and model evidence indicate where a target is active and do not establish that its inhibition is beneficial.
