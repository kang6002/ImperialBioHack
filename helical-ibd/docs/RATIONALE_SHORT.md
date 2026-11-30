# Biological rationale (short version)

*Corrected after submission to match the final outputs. The ranked list is unchanged.*

**Pipeline.** One command (`pipeline/run.py`) ranks every gene of the IBDverse ileal atlas. No scoring or filter rule names a gene. Disease IDs and
label rules are config; using another atlas also means adapting and rebuilding the features.

**Data use.** We use fibroblasts, four macrophage states and two monocyte states (69k cells; monocytes because recruited monocytes replace
resident macrophages in inflamed ileum). Features:
- donor-level pseudobulk DESeq2 (inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy; cohort-adjusted, with
  replication checked);
- expression and specificity;
- focus-cell expression of each gene's OmniPath ligand–receptor partners.

**Model use.**
- **Disease axis:** Geneformer embeds every focus cell. In fibroblasts and CD163-hi/lo macrophages, the healthy→inflamed axis between donor
  centroids classifies held-out donors (AUC 0.815–0.834). The median score of uninflamed Crohn's donors, who weren't used to build the axis,
  falls in between, consistent with a graded disease state.
- **Ranking features:** each gene's correlation with the axis (all donors, and within Crohn's only) is a feature, plus in-fold
  gene-embedding similarity to the training targets.
- **Perturbation control:** in-silico overexpression had to separate known targets from expression-matched random genes before it could
  influence the ranking. The pretrained model (AUROC 0.50–0.60) and the fine-tuned model (0.49–0.59) both failed, so neither was used. The
  fine-tuned model did separate healthy from inflamed cells (held-out AUROC 0.73–0.89).
- **Measured contribution:** adding the Geneformer features changes held-out recall by +0.010 [−0.059, +0.074], i.e. no measurable gain over
  our transcriptome features.

**Ranking logic.**
- **Labels only:** 48 Open Targets IBD drug targets (phase ≥2, selective, non-agonist, IBD-focused, non-essential) train a positive-unlabelled
  logistic regression. Evidence never enters as a feature; a circularity test enforces this.
- **Out of fold:** genes are scored out of fold, with CV grouped by PANTHER family.
- **Result:** among focus-expressed genes, held-out recall@100 is **0.235 [0.175, 0.294]** (central 95% of 20 cross-validation seeds), vs
  0.059 for a DESeq2 list and 0.007 for random.
- **Held-out indication:** of 18 focus-expressed ulcerative-colitis targets that aren't production training labels, 5 rank in the top 100
  focus-expressed genes (recall 0.28 vs 0.007 random; p ≈ 10⁻⁷). The final list, which covers the whole atlas after filtering, includes 4
  held-out UC targets.
- **Other indications:** recall is 0.50 for psoriasis, 0.18 for asthma and 0.15 for RA. It's lower for the non-immune controls: type 2
  diabetes 0.09, Alzheimer's 0.04 and schizophrenia 0. Type 2 diabetes is still 13× random (p = 4×10⁻⁵), so the signal favours
  immune-mediated disease but isn't exclusive to it.
- **Open Targets-based benchmark** (top 5% association score without RNA evidence, recovery@100): 30 Crohn's genes, 10 of them training
  labels, vs 18 for the DE baseline and 5 for random.
- **Cross-talk:** partner features add +0.125 [+0.028, +0.266] recall. Shuffled partner networks kept most of their benefit (21.2% vs 22.5%
  recall weighted by clinical stage, and 7.8% with no partner features), so we don't credit specific ligand–receptor pairs.
- **Not just DE:** differential expression is one input among 55 features. The learned score recovers 4× more held-out targets than the DE
  baseline.
- **Design choices:** not every choice improved recall. Leaving out protein-class features and bare ligand/receptor flags made no measurable
  difference (+0.001 [−0.074, +0.105]). Broader genetic labels (tested on an earlier design) and IBD-mechanism features showed no gain, so
  neither was used.

**Expression filter.**
- Training targets must reach ≥10 CPM or ≥5% detection in a focus state. Other genes below that threshold in every atlas cell type are
  removed, and genes that only reach it outside the focus cells are flagged. Known targets are never removed.
- There are eleven general rules, based on public sources or the atlas. Besides the expression rule, seven remove non-coding, mitochondrial,
  ribosomal, Ig/TCR, chrY, MHC and common-essential genes.
- Three rules only flag. Two hit known targets more often than chance (loss of function → colitis, and immunodeficiency). The third,
  composition-driven rises, was set to flag only.
- In total, 18,701 genes were removed, none of them a known target.

**Biology.**
- The top 100 is enriched for KEGG "IBD" (8/46, FDR 3×10⁻⁹; 88 pathways vs 28 for DE).
- It spans cytokines, leukocyte trafficking and adhesion, chemokine recruitment, innate sensing, complement, myeloid checkpoints and tissue
  remodelling.
- 10 of the 100 are known targets under our label rules. The other 90 are unlabelled, which doesn't mean they have never been studied.

**Example target: LILRB2** (rule-selected, rank 7).
- Its partner HLA-F rises in inflamed fibroblasts (z = 6.33), and LILRB2 tracks the ITGA4+ macrophage disease axis (ρ = 0.66; that
  axis partly reflects cell composition). This suggests fibroblast → macrophage inhibitory signalling, but doesn't show that the proteins
  interact in tissue.
- LILRB2 is an inhibitory receptor, so the hypothesis is **agonism**.

**Accessibility and evidence.**
- Without any localisation rule, 98 of the top 100 are secreted or membrane proteins, reflecting what the model learned from known IBD targets
  (mostly reached by biologics).
- After ranking, candidates are annotated automatically (UniProt function, Open Targets genetics/literature, filter flags). This never enters
  the score.
- Innate sensors (TLR1/2/4/6) rank highly as markers of the microbial response. Inhibiting them is uncertain, since TLR signalling also
  protects the gut lining, so we treat them as pathway evidence rather than ready drug targets.

**Limitations.** Labels are mostly ligands and receptors, so the list is too (99 of 100). With 34 trainable targets, small differences can't
be detected. The score doesn't predict direction: about 15 of the 100 may need activating, not inhibiting. Ileal Crohn's only;
transcript ≠ protein.
