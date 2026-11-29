# Biological rationale: submission 2

**Pipeline:** one command (`helical-ibd/pipeline/run.py`) runs six steps:
1. build a gene universe;
2. compute atlas and Geneformer features;
3. take labels from an Open Targets query;
4. score every gene out of fold;
5. apply general filters;
6. validate on held-out known targets.

No step names an individual gene.

### Data use

**Atlas:** IBDverse ileal atlas (300,000 cells; 343 donors: 232 healthy, 47 Crohn's uninflamed, 64 inflamed).

**Focus cells:** 69,005 cells from fibroblasts, four macrophage states and two monocyte states. Monocytes are included because recruited monocytes
replace resident macrophages in inflamed ileum.

**Pseudobulk:** we summed counts per donor (≥ 10 cells), because the donor, not the cell, is the unit of replication.

**DESeq2:** adjusted for cohort, sex, age and cell count. It contrasts inflamed with healthy and with uninflamed tissue (the lesion), and
uninflamed with healthy (predisposition). Replication is checked across discovery and replication cohorts.

**Partner expression:** each gene also gets its ligand–receptor partners' expression in focus cells, because targets often act on neighbouring
cells.

### Model use

**Cell-state axis:** Geneformer (`gf-12L-40M-i2048-CZI-CellxGene`) embedded every focus cell. Within each cell type, a healthy→inflamed axis
between donor centroids classifies held-out donors (AUC 0.815–0.834, fibroblasts and CD163-hi/lo macrophages). Each gene's correlation with donor
axis position, over all donors and within Crohn's only, is a feature.

**Gene embeddings:** pretrained gene embeddings (16 PCs) give each gene a similarity to the training targets, computed in-fold so a gene's own
label never contributes.

**Contribution:** removing both changes held-out recall@100 by +0.010 [−0.059, +0.074], so the gain is not significant.

In-silico overexpression, both pretrained and fine-tuned on healthy vs inflamed cells, failed its pre-registered control against 63
expression-matched random genes (p = 0.025 vs Bonferroni 0.0167), so it was excluded.

### Ranking logic

**Labels:** 48 Open Targets IBD drug targets (34 trainable), each rule with a reason:
- phase ≥ 2, for clinical support;
- ≤ 3 targets per drug, to drop off-targets of promiscuous inhibitors;
- non-agonist, for one direction of effect;
- a disease-area share ≥ 0.4, to drop drugs developed mainly for other diseases;
- not common-essential.

Labels are weighted 1.0 / 0.8 / 0.6 for approved / phase 3 / phase 2. A circularity check stops the run if evidence becomes a feature.

**Model:** a positive-unlabelled bagged logistic regression, since unlabelled genes include undiscovered targets. CV is grouped by PANTHER family,
so no gene is scored by a model trained on its paralogues.

**Recall@100** (held-out targets, 20 seeds):
- this pipeline: **0.235 [0.175, 0.294]**, 8 of 34;
- DE baseline: 0.059;
- random: 0.007.

**Controls:**
- Ribosomal genes, highly expressed but not targets, sit at a median percentile of 0.77, against 0.97 for known targets.
- Removing partner expression costs 0.125 recall.
- 17 of the top 20 genes appear in every seed's top 100.

### Expression filter

**Expression:** a gene must reach ≥ 10 CPM or ≥ 5% detection in a focus state, because a target unseen in disease-relevant cells has no
evidence behind it. Genes expressed only in other cells are flagged.

**General rules (public sources):**
- Removed: non-coding, mitochondrial, ribosomal, Ig/TCR, Y-chromosome, MHC and common-essential genes.
- Flagged: genes whose loss of function causes disease or immunodeficiency (inhibition could mimic disease), and composition-driven changes.

**Remove or flag:** the data decides. A rule removes genes only if its hits are not enriched for known targets (hypergeometric test).
Otherwise it flags them and they keep their rank.

**Result:** 18,701 genes removed (no known targets) and 8,288 flagged. Recall rose from 0.180 to 0.194.

### Example target

**Selection:** a rule in code picked **LILRB2** (rank 7): the top non-training, unflagged gene with above-median atlas and Geneformer
contributions.

**Atlas evidence (+5.25):** its ligand partners are in the top percentile of focus-cell expression and rise in inflamed macrophages and
fibroblasts.

**Geneformer evidence (+0.93):** similarity to known targets, and correlation with the ITGA4+ macrophage axis (ρ = 0.66).

**Hypothesis:** its partner HLA-F rises in inflamed fibroblasts (z = 6.33), which suggests fibroblast-to-macrophage inhibitory signalling.

**Direction:** LILRB2 is an inhibitory receptor, so the therapeutic direction is agonism, not blockade.
