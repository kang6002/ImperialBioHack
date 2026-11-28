# Example biological rationale (half page)

An example of the final text, written from [the notes](biological_rationale_notes.md). Every number is from the current list (`top100_combined.csv`) and its evidence table. About 480 words; trim to fit the half page.

---

**Premise.** A gene that rises in inflamed tissue may drive damage, protect against it, or only mark arriving cells. Expression alone cannot tell these apart, so we rank by rules that ask a different question at each step: is there human evidence that changing this target helps, and is it active in the cells that matter (fibroblasts and macrophages in 343 terminal-ileum donors)?

**Rule 1: evidence from patients outranks evidence from transcripts.** Places 1–10 go to targets with a specific inhibitory IBD drug at phase 3 or beyond. This is why TL1A (TNFSF15) is #4 although its rise in macrophages is small (1.4-fold) and did not replicate: three anti-TL1A antibodies are in phase 3, and one gave 26% versus 1% remission in a phase 2 colitis trial.

**Rule 2: genetics needs a mechanism.** Places 11–90 require human IBD genetic evidence plus either clinical-grade druggability or a known immune or stromal role. A risk locus alone is not enough: we removed 20 genes that had nothing else.

**Rule 3: no prior evidence is needed if the data and the model agree in the same cell type.** Places 91–100 require higher expression in inflamed tissue in both cohorts (adjusted p < 0.05, donors as replicates) and association with a Geneformer disease axis in that same cell type (ρ ≥ 0.30, q < 0.05, also within Crohn’s alone). The axis, built from 69,005 cell embeddings, separates held-out healthy from inflamed donors (AUC 0.82–0.83). Two of the ten (FCGR3A, CASP1) have no IBD genetics and almost no prior IBD association.

**Rule 4: direction and safety can veto any signal.** We exclude genes whose risk variants reduce function (13, plus NOD2), targets whose drugs failed in IBD trials (12), harmful or marker-only targets (12, e.g. IL17A, S100A8/9), and broad immunosuppression. At most 10 genes come from one pathway.

**Rule 5: evidence that fails its controls gets no weight.** We ran Geneformer knockouts through Helical. Deleting single genes moved cells by at most 0.03 axis units (cell-to-cell SD 1.62), and positive controls did not separate from negative ones. Deleting 50 disease genes shifted cells no more than 50 random genes (+0.10 vs +0.09, p = 0.73). Forcing the same kind of gene set up did work (+1.73 vs +0.04), so the model sees disease genes gained, not lost. Knockouts therefore yielded no usable ranking and are not scored.

**Amass.** We used Amass to find recent trials that Open Targets does not link to a target. It confirmed the three anti-TL1A programmes and the anti-IL-36R antibody, and found a phase 2 colitis trial of an anti-OX40 antibody. The yield was low: it corroborated the clinical evidence rather than adding a separate score.

**Result.** Against a simple differential-expression top 100, the list covers 12 versus 6 pathway groups, holds 10 versus 1 targets with a phase 3 IBD drug, and 0 versus 1 genes we consider harmful. The atlas-led genes are hypotheses about where a target acts, not proof that blocking it helps.
