# Method

Numbers come from `outputs/gate_report.md` (20 seeds), `outputs/filter_audit.csv` and `results/functional_check/`.

## Summary
Each gene is described by how it behaves in fibroblasts, macrophages and monocytes across healthy, uninflamed and inflamed ileum, and by
Geneformer's representation of it. A model learns what known IBD drug targets look like in that space and scores every gene **out of fold**.
General filters are then applied. Prior evidence supplies training labels and never enters as a feature.

## Design rules
- **No gene is named in the scoring or filter logic.** Every inclusion, exclusion and ordering comes from the learned score or a general rule.
- **Evidence is used for labels only.** A leakage check runs before every ranking.
- **Known targets get no head start.** Each gene is scored by a model that saw neither its label nor its gene family.
- **Changing a default needs evidence.** After the production design was set, a variant could replace it only if its paired held-out gain had
  a 95% interval above zero.

## Stages

| Stage | What it does | Code |
|---|---|---|
| **S0 Config** | Disease IDs, focus cell types, label rules, seeds and list length | `config.yaml` |
| **S1 Universe** | Indexes all 32,233 atlas genes. Training targets must be expressed in focus cells | `features_build/atlas_expression.py` |
| **S2 Features** | 55 columns: expression, DE summaries, partner expression, Geneformer disease-axis association, an embedding-availability flag and in-fold embedding similarity | `features_build/`, `build_crosstalk.py` |
| **S3 Labels** | Open Targets drug programmes for Crohn's disease and IBD: 48 targets, 34 trainable | `labels.py` |
| **S4 Learner** | Positive-unlabelled bagged logistic regression | `learner.py` |
| **S5 Filters** | 11 general rules from public sources or the atlas | `filters.py`, `filters.yaml` |
| **S6 Validation** | Baselines, ablations, controls and sensitivity checks | `gate.py` |
| **S7 Outputs** | Ranked list, full table, report and rule-selected example | `run.py`, `report.py` |

**Labels (S3).** A gene is a known target if a drug acting on it meets all of these rules:
- phase ≥ 2 for the disease;
- at most 3 targets;
- not agonist-like;
- at least 40% of the drug's phase ≥ 2 indications in the disease's own therapeutic areas (threshold chosen by nested CV).

DepMap common-essential genes are excluded. Labels are weighted 1.0 / 0.8 / 0.6 for approved / phase 3 / phase 2.

**Learner (S4).** Unlabelled genes are not treated as true negatives. Each bag samples some of them as provisional negatives, and scores are
averaged over bags. Cross-validation holds out whole PANTHER families. Regularisation strength is chosen inside each training fold, and
similarity to known targets is computed from that fold's training targets only.

**Filters (S5).** For most rules the data decides. A rule removes genes unless its hits are enriched for known targets (hypergeometric test);
if they are, it only flags them. Two rules differ:
- the composition-driven rule only flags;
- the expression rule removes genes in bucket 3 and flags those in bucket 2. Known targets are flagged, never removed.

## Results

| Measure | Value |
|---|---|
| Held-out recall@100 (focus-expressed genes) | **0.235 [0.175, 0.294]** (8 of 34) |
| Recall@100, weighted by clinical stage | 0.225 |
| DE baseline (pooled DESeq2, top 100) | 0.059 |
| Random | 0.007 |
| Whole-atlas list, before → after filters | 0.180 → 0.194 |

Intervals are the central 95% across cross-validation seeds. They show sensitivity to how the data is split, not uncertainty across patient
cohorts.

**Ablations** (paired across the same 20 seeds):

| Change | Δ recall@100 |
|---|---|
| Adding Geneformer features | +0.010 [−0.059, +0.074]: no measurable gain |
| Adding ligand–receptor partner features | +0.125 [+0.028, +0.266]: a clear gain |
| Leaving out protein-class features and bare ligand/receptor flags | +0.001 [−0.074, +0.105]: no measurable effect |
| Adding disease-mechanism features | −0.016 [−0.088, +0.059]: not adopted |

**Partner identity.** With shuffled partner networks, clinical-stage-weighted recall was 21.2%, against 22.5% for the real network and 7.8%
with no partner features. Most of the gain can't be attributed to specific partners; see
[`pipeline/experiments/SUMMARY.md`](../pipeline/experiments/SUMMARY.md).

**Top 100.** It contains 10 known targets by our label rules, and 99 genes are annotated as ligands or receptors. It includes 8 of 46 KEGG
IBD-pathway genes (FDR 3×10⁻⁹), against 2 for the DE baseline. The filters removed 18,701 genes, none of them a known target.

## Foundation model
Geneformer (`gf-12L-40M-i2048-CZI-CellxGene`) provides:
1. **A disease axis.** Cell embeddings define a healthy→inflamed axis for each cell type. It separates held-out donors with an AUC of
   0.815–0.834 in the three cell types used for the summary score.
2. **Gene embeddings.** These become similarity to the training targets, computed inside each fold.

Further tests (FM-2 to FM-4 in the code) did not enter the score:
- **Overexpression (FM-2 pretrained, FM-4 fine-tuned):** both failed the pre-set control, which compared known targets with
  expression-matched random genes. The best pretrained result was AUROC 0.60 (p = 0.025, against a threshold of 0.0167).
- **Disease-context gene embeddings (FM-3):** no gain in validation.

## Names used in reports
- **A1:** protein class. **A2:** Geneformer gene-embedding similarity. **A5:** ligand–receptor cross-talk.
- **A3x / A1x:** follow-up experiments on directional cross-talk and a separate protein-class score.
- **FM-1 to FM-4:** gene embeddings, pretrained overexpression, context embeddings and fine-tuned overexpression.
- **Bucket 1 / 2 / 3:** expressed in focus cells / only in other cells / below threshold everywhere.

## Limitations
- **Few labels.** With 34 trainable targets, small differences between models can't be detected.
- **Label bias.** Most labels are ligands or receptors, and so is most of the list. Broader label sets lowered held-out recall.
- **No direction of effect.** The score doesn't say whether to inhibit or activate a target. About 15 of the top 100 look like activation
  candidates; see [`results/review/direction_of_effect.md`](../results/review/direction_of_effect.md).
- **Cell coverage.** T-cell and epithelial targets are judged mainly by what the focus cells show.
- **Composition.** Some genes rise because more cells of one type are present. They are flagged, not removed.
- **Scope.** The data is RNA only, from the terminal ileum only, and some uninflamed patients may have been treated.
