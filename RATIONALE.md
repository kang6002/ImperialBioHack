# Biological rationale: submission 2

**How the pipeline runs:** one command (`helical-ibd/pipeline/run.py`) runs six steps:
1. build a gene universe;
2. compute atlas and Geneformer features;
3. take labels from an Open Targets query;
4. score every gene out of fold;
5. apply general filters;
6. validate on held-out known targets.

No step names an individual gene. The disease, atlas and cell types live in `config.yaml`.

### Data use

**Atlas:** the organisers' QC'd IBDverse ileal atlas (300,000 cells; 343 donors: 232 healthy, 47 Crohn's uninflamed, 64 inflamed).

**Focus cells:** fibroblasts, four macrophage states and two monocyte states (69,005 cells). Monocytes are included because recruited monocytes
replace resident macrophages in inflamed ileum.

**Pseudobulk:** we summed counts per donor (≥ 10 cells), because the donor is the unit of replication. Cell-level tests would count one patient's
thousands of cells as independent evidence.

**DESeq2:** adjusted for cohort, sex, age and cell count. It contrasts inflamed tissue with healthy and with uninflamed tissue (the lesion) and
uninflamed with healthy (predisposition). Each effect is checked for replication across discovery and replication cohorts.

**Partner expression:** each gene also gets the focus-cell expression of its OmniPath ligand–receptor partners, because a target often acts on a
neighbouring cell.

We also built donor-level pathogenic-module features. They did not improve held-out recall (Δ −0.016 [−0.088, +0.059], `outputs/gate_report.md`).

### Model use

Geneformer (`gf-12L-40M-i2048-CZI-CellxGene`) adds two signals that counts lack:
- **Cell state:** we embedded every focus cell and drew a healthy→inflamed axis between donor centroids within each cell type. It classifies
  held-out donors (AUC 0.815–0.834 in fibroblasts and CD163-hi/lo macrophages, `archive/v1/helical-ibd/results/axis_validation.csv`). Each gene's
  correlation with donor axis position is a feature, computed over all donors and within Crohn's donors only, which separates severity from
  case–control difference.
- **Gene identity:** pretrained gene embeddings (16 PCs) give each gene a similarity to the training targets. It is computed inside each fold,
  so a gene's own label never contributes.

**Measured, not assumed:** removing both signals changes held-out recall@100 by +0.010 [−0.059, +0.074] (`outputs/gate_report.md`). That is not
significant, and we report it as such.

In-silico overexpression (pretrained, and fine-tuned on healthy vs inflamed cells, held-out AUROC 0.73–0.89) failed its pre-registered control
against 63 expression-matched random genes (best p = 0.025 vs Bonferroni 0.0167, `results/fm2/`, `results/fm4/`), so it was kept out of the
ranking.

### Ranking logic

**Labels:** we learn what a successful IBD target looks like from 48 Open Targets drug targets (34 trainable). Each rule has a reason:
- **Phase ≥ 2:** clinical support.
- **≤ 3 targets per drug:** drops off-targets of promiscuous inhibitors.
- **Non-agonist:** keeps one direction of effect.
- **Disease-area share ≥ 0.4:** drops drugs developed mainly for other diseases.
- **Not common-essential:** essential genes are unsafe to target.

Labels are weighted 1.0, 0.8 and 0.6 for approved, phase 3 and phase 2. Evidence is used only as labels: a circularity check stops the run if it
becomes a feature.

**Learner:** a positive-unlabelled bagged logistic regression, because unlabelled genes include undiscovered targets and are not true negatives.

**Cross-validation:** grouped by PANTHER family, so no gene is scored by a model trained on its paralogues. Recall therefore measures discovery of
new families, not recognition of relatives.

**Validation:** on one held-out set (34 targets, 14,262 genes, 20 seeds; `outputs/gate_report.md`):

| | recall@100 [95%] | hits |
|---|---|---|
| Pipeline | **0.235 [0.175, 0.294]** | 8.0/34 |
| DE baseline (pooled DESeq2) | 0.059 | 2.0/34 |
| Random | 0.007 | 0.2/34 |

**Controls:**
- **Expression bias:** highly expressed ribosomal genes sit at a median percentile of 0.77 (1 in the top 100), against 0.97 for known targets.
- **Partner expression:** removing it costs 0.125 recall. Shuffled partner networks keep most of the gain, so it captures ligand/receptor biology,
  not specific pairs.
- **Seed stability:** 17 of the top 20 are in every seed's top 100 (`analysis/rank_stability/rank_stability.md`).

Adding genetic-association and multi-target-drug labels did not raise recall (`analysis/label_broadening/eval_combo_results.csv`).

### Expression filter

**Expression threshold:** a gene must reach ≥ 10 CPM or ≥ 5% detection in a focus state, because a target unseen in disease-relevant cells has
no evidence behind it. Genes below threshold everywhere are removed. Genes expressed only in other cells are flagged, since they may act elsewhere.

**General rules** from versioned public sources, so they transfer to any disease:
- **Removed:** non-coding, mitochondrial, ribosomal, Ig/TCR, Y-chromosome, MHC and common-essential genes (artefacts or unsafe).
- **Flagged:** genes whose loss of function causes disease or immunodeficiency (inhibition could mimic the disease), and rises explained by cell
  composition.

**Remove or flag:** the data decides. A rule may remove genes only if its hits are not enriched for known targets (hypergeometric test).
Otherwise it flags them, and a flagged gene keeps its rank. That is why the loss-of-function rules flag (p = 5.4×10⁻⁵, 5.3×10⁻⁷).

**Result:** 18,701 genes removed (no known targets) and 8,288 flagged (`outputs/filter_audit.csv`). Recall rose from 0.180 to 0.194.

### Example target

**Selection rule:** a rule in code, not a hand pick: the top non-training gene with no flag and above-median atlas and Geneformer contributions.
It selected **LILRB2** (rank 7, score 0.981 ± 0.013, `outputs/example_target.md`).

**Atlas (+5.25):** its ligand partners are in the top percentile of focus-cell expression and rise in inflamed macrophages and fibroblasts.

**Geneformer (+0.93):** similarity to known targets, and correlation with the ITGA4+ macrophage axis (ρ = 0.66).

**Hypothesis:** its partner HLA-F rises in inflamed fibroblasts (z = 6.33), which suggests fibroblast-to-macrophage inhibitory signalling.

**Direction:** LILRB2 is an inhibitory receptor, so the therapeutic direction is agonism, not blockade. Our score ranks relevance, and direction is
judged separately.
