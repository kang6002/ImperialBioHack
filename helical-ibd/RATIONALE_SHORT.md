# Biological rationale: submission 2 (half-page version of `RATIONALE.md`; same numbers, tag `v2-final`)

**Pipeline.** One command (`pipeline/run.py`) ranks every gene of the IBDverse ileal atlas. No step names a gene, and the disease, atlas and
cell types are config.

**Data use.** We use fibroblasts, four macrophage states and two monocyte states (69k cells; monocytes because recruited monocytes replace
resident macrophages in inflamed ileum). Features:
- donor-level pseudobulk DESeq2 (inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy; cohort-adjusted, replicated);
- expression and specificity;
- focus-cell expression of each gene's OmniPath ligand–receptor partners.

**Model use.** Geneformer contributes:
- a healthy→inflamed cell-state axis per cell type (held-out donor AUC 0.82–0.83), with each gene's correlation to it;
- in-fold gene-embedding similarity to known targets.

Removing both changes held-out recall by +0.010 [−0.059, +0.074]: not significant, reported as such. In-silico overexpression (also after
fine-tuning, AUROC 0.73–0.89) failed its pre-registered control, so it was excluded.

**Ranking logic.**
- **Labels only:** 48 Open Targets IBD drug targets (phase ≥2, selective, non-agonist, IBD-focused, non-essential) train a positive-unlabelled
  logistic regression. Evidence never enters as a feature; a circularity test enforces this.
- **Out of fold:** genes are scored out of fold, with CV grouped by PANTHER family.
- **Result:** held-out recall@100 is **0.235 [0.175, 0.294]**, vs 0.059 for a DESeq2 list and 0.007 for random.
- **Generalisation to a held-out indication** (Helical-style benchmark design): of 18 ulcerative-colitis drug targets never used for training
  or tuning, 5 rank in our top 100 (recall 0.28 vs 0.007 random; p = 10⁻⁷).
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

**Limitations.** Labels are mostly ligands and receptors, so the list is too. Ileal Crohn's only; transcript ≠ protein.
