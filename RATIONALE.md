# Biological rationale: submission 2

Our pipeline (`helical-ibd/pipeline/run.py`) runs in six steps:
1. build a gene universe;
2. compute atlas and Geneformer features;
3. take labels from an Open Targets query;
4. score every gene out of fold;
5. filter by general rules;
6. validate on held-out known targets.

### Data use

**Atlas:** the organisers' QC'd IBDverse ileal atlas (300,000 cells; 343 donors: 232 healthy, 47 Crohn's uninflamed, 64 inflamed).

**Focus cells:** fibroblasts, four macrophage states and two monocyte states (69,005 cells). Monocytes are included as the recruited precursors
of inflamed-gut macrophages.

**Pseudobulk:** we summed counts per donor (≥ 10 cells), because donors, not cells, are the replicates. We fitted DESeq2 (`~ cohort + sex + age +
log n_cells + condition`) for inflamed vs healthy, inflamed vs uninflamed, and uninflamed vs healthy.

**Features:** these contrasts and their cross-cohort replication, expression, specificity, and the focus-cell expression of each gene's OmniPath
ligand–receptor partners.

Donor-level pathogenic-module features did not improve held-out recall (Δ −0.016 [−0.088, +0.059], `outputs/gate_report.md`).

### Model use

We use one Geneformer checkpoint (`gf-12L-40M-i2048-CZI-CellxGene`) in two ways:
- **Disease axis:** we embedded all focus cells and built a healthy→inflamed axis between donor centroids for each cell type. It separates
  held-out donors (AUC 0.815–0.834 in fibroblasts and CD163-hi/lo macrophages, `archive/v1/helical-ibd/results/axis_validation.csv`). Each gene's
  correlation with donor axis position is a feature.
- **Gene embeddings:** the pretrained gene-token embeddings (16 PCs) give an in-fold similarity to the training targets.

**Effect:** removing both changes held-out recall@100 by +0.010 [−0.059, +0.074] (`outputs/gate_report.md`), so there is no measurable gain.

In-silico overexpression, pretrained and fine-tuned on healthy-vs-inflamed cells (held-out AUROC 0.73–0.89), failed its pre-registered control
against 63 expression-matched random genes (best p = 0.025 vs Bonferroni 0.0167, `results/fm2/`, `results/fm4/`).

### Ranking logic

**Labels:** 48 Open Targets IBD drug targets (34 trainable). A target qualifies at phase ≥ 2, with ≤ 3 targets per drug, a non-agonist
mechanism, and not common-essential. Weights are 1.0 for approved, 0.8 for phase 3 and 0.6 for phase 2. A circularity check stops the run if
evidence becomes a feature.

**Learner:** a positive-unlabelled bagged logistic regression scores every gene out of fold, with PANTHER-family-grouped CV.

**Validation:** on the same held-out set (34 targets, 14,262 genes, 20 seeds; `outputs/gate_report.md`):

| | recall@100 [95%] | hits |
|---|---|---|
| Pipeline | **0.235 [0.175, 0.294]** | 8.0/34 |
| DE baseline (pooled DESeq2) | 0.059 | 2.0/34 |
| Random | 0.007 | 0.2/34 |

**Controls:** known targets sit at a median percentile of 0.97. Ribosomal genes, the negative control, sit at 0.77.

**Partner expression:** removing it costs 0.125 recall, but shuffled partner networks keep most of that gain, so it reflects ligand/receptor
biology generally, not specific pairs.

**Stability:** each seed's own top 100 shares a median of 68 genes with the shipped 5-seed list. 17 of the top 20 are in every seed's top 100
(`analysis/rank_stability/rank_stability.md`).

Adding genetic-association and multi-target-drug labels did not raise recall (`analysis/label_broadening/eval_combo_results.csv`).

### Expression filter

**Expression:** a gene counts as focus-expressed at ≥ 10 CPM or ≥ 5% detection in any focus state, and only these genes train the model.
- Genes below threshold everywhere are removed.
- Genes expressed only outside focus cells are flagged: they lack focus-cell support but may act elsewhere.

**General rules** from public sources:
- **Removed:** non-protein-coding, mitochondrial, ribosomal, Ig/TCR, Y-chromosome, MHC and common-essential genes.
- **Flagged:** genes whose loss of function causes disease or immunodeficiency, and composition-driven rises.

**Remove or flag:** a rule may remove genes only if its hits are not enriched for known targets. Otherwise it flags them, and a flagged gene keeps
its rank. The loss-of-function rules are flags for this reason (p = 5.4×10⁻⁵, 5.3×10⁻⁷).

**Result:** 18,701 genes removed (no known targets) and 8,288 flagged (`outputs/filter_audit.csv`). Shipped recall rose from 0.180 to 0.194.

### Example target

**Selection rule:** the top non-training gene with no flag and above-median atlas and Geneformer contributions. It picked **LILRB2**: rank 7,
score 0.981 ± 0.013 (`outputs/example_target.md`).

**Atlas (+5.25):** its ligand partners are in the top percentile of focus-cell expression and rise in inflamed macrophages and fibroblasts.

**Geneformer (+0.93):** embedding similarity to known targets, and correlation with the ITGA4+ macrophage axis (ρ = 0.66).

**Supporting check:** its partner HLA-F rises in inflamed fibroblasts (z = 6.33), suggesting fibroblast-to-myeloid signalling.

**Direction:** LILRB2 is an inhibitory receptor, so the hypothesis is agonism. Our score ranks relevance, not direction.
