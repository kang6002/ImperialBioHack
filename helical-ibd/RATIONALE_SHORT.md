# Biological rationale: submission 2 (half-page version of `RATIONALE.md`; same numbers, tag `v2-final`)

**Pipeline.** One command (`pipeline/run.py`) ranks every gene of the IBDverse ileal atlas. No step names a gene, and the disease, atlas and
cell types are config.

**Data use.** We use fibroblasts, four macrophage states and two monocyte states (69k cells; monocytes because recruited monocytes replace
resident macrophages in inflamed ileum). Features:
- donor-level pseudobulk DESeq2 (inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy; cohort-adjusted, replicated);
- expression and specificity;
- focus-cell expression of each gene's OmniPath ligand–receptor partners.

**Model use.**
- **Disease axis:** Geneformer embeds every focus cell. Within each cell type it defines a healthy→inflamed axis between donor centroids that
  classifies held-out donors (AUC 0.815–0.834). Uninflamed Crohn's donors, never used to build it, fall in between, so the axis captures a graded
  disease state.
- **Ranking features:** each gene's correlation with the axis (all donors, and within Crohn's only) is a feature, plus in-fold
  gene-embedding similarity to the training targets.
- **Pre-registered controls:** every Geneformer readout had to beat expression-matched random genes before influencing the ranking.
  In-silico overexpression (pretrained and fine-tuned, held-out AUROC 0.73–0.89) failed that control, so it was excluded.
- **Measured contribution:** removing all Geneformer features changes held-out recall by +0.010 [−0.059, +0.074], i.e. no measurable gain over
  our transcriptome features. Helical's benchmark reports the same pattern.

**Ranking logic.**
- **Labels only:** 48 Open Targets IBD drug targets (phase ≥2, selective, non-agonist, IBD-focused, non-essential) train a positive-unlabelled
  logistic regression. Evidence never enters as a feature; a circularity test enforces this.
- **Out of fold:** genes are scored out of fold, with CV grouped by PANTHER family.
- **Result:** held-out recall@100 is **0.235 [0.175, 0.294]**, vs 0.059 for a DESeq2 list and 0.007 for random.
- **Generalisation to a held-out indication** (Helical-style benchmark design): of 18 ulcerative-colitis drug targets never used for training
  or tuning, 5 rank in our top 100 (recall 0.28 vs 0.007 random; p = 10⁻⁷).
- **Specificity across held-out indications:** recovery is high for immune-mediated diseases (psoriasis 0.50, UC 0.28, asthma 0.18,
  RA 0.15) and near random for non-immune controls (Alzheimer's 0.04, type 2 diabetes 0.09, schizophrenia 0). The model learned
  inflammatory-target biology, not generic druggability.
- **Helical benchmark definition** (top 5% Open Targets association without RNA evidence, recovery@100): 30 Crohn's targets vs 18 for the DE
  baseline and 5 for random.
- **Not just DE:** differential expression is one input among 55 features. The learned score recovers 4× more held-out targets than the DE
  baseline.
- Every design choice was kept only if held-out recall improved. Genetic labels and pathogenic-module features didn't, so they were rejected.

**Expression filter.**
- Genes must reach ≥10 CPM or ≥5% detection in a focus state.
- Thirteen public-source rules remove artefacts: non-coding, mitochondrial, ribosomal, Ig/TCR, chrY, MHC, essential.
- Rules that hit known targets more than chance (loss-of-function → colitis, immunodeficiency, composition-driven rises) only flag.
- 18,701 genes removed, none a known target.

**Biology.**
- The top 100 is enriched for KEGG "IBD" (8/46, FDR 3×10⁻⁹; 88 pathways vs 28 for DE).
- It spans cytokines, leukocyte trafficking and adhesion, chemokine recruitment, innate sensing, complement, myeloid checkpoints and tissue
  remodelling.
- 90/100 are not current IBD drug targets.

**Example target: LILRB2** (rule-selected, rank 7).
- Its partner HLA-F rises in inflamed fibroblasts (z = 6.33), and LILRB2 tracks the ITGA4+ macrophage disease axis (ρ = 0.66). This suggests
  fibroblast → macrophage inhibitory signalling.
- LILRB2 is an inhibitory receptor, so the therapeutic direction is **agonism**.

**Accessibility and evidence.**
- Without any localisation rule, 98 of the top 100 are secreted or membrane proteins, reflecting what the model learned from known IBD targets
  (mostly reached by biologics).
- After ranking, candidates are annotated automatically (UniProt function, Open Targets genetics/literature, filter flags). This never enters
  the score.
- Innate sensors (TLR1/2/4/6) rank highly as markers of the microbial response. Inhibiting them is uncertain, since TLR signalling also
  protects the gut lining, so we treat them as pathway evidence rather than ready drug targets.

**Limitations.** Labels are mostly ligands and receptors, so the list is too. Ileal Crohn's only; transcript ≠ protein.
