# v2 pipeline: the core (judge-aligned)

*Proposal by Kang (with Claude). Follows `PRINCIPLES.md` and `JUDGE_NOTES.md` (J1–J8). Deliberately minimal: build the core first, add later.*

## Idea
**Learn from known IBD targets what a successful target looks like in our atlas and Geneformer features, then score every gene by that pattern.**

## Core pipeline (5 steps, all genes, general rules, no per-gene edits)

| # | Step | What it does | Judge points it serves | Reuse (`archive/v1`) |
|---|---|---|---|---|
| 1 | **Atlas features** | Per gene, in fibroblasts, each macrophage state and the monocyte/neutrophil-like states: pseudobulk DE (inflamed vs healthy, per donor), cohort replication, cell-type specificity | J6 data use; J7 monocytes | `de.py`, `celltype_expression.py` |
| 2 | **Geneformer features** | Per gene, per cell type: donor-level association with the Geneformer healthy → inflamed disease axis (embedding already computed) | J6 bioFM use | `axis.py` |
| 3 | **Labels (programmatic)** | Known IBD targets queried automatically (specific inhibitor drug, phase ≥2). **Graded by evidence strength:** approved > phase 3 > phase 2, so the model learns what the *most important* targets look like. All other expressed genes are unlabelled | J5 ranking quality; J8 known targets; J2 (priors only as labels) | `b1_ot_clinical.py` |
| 4 | **Learn + score** | Regularised logistic regression on steps 1–2 only (no prior evidence as features), weighted by step 3 grades. 5-fold cross-validation; **every gene scored out-of-fold**, by a model that never saw its label | J1 no tailored bias; J2 data drives the score; J8 novel genes that resemble targets rise | new; scikit-learn on CPU (no GPU) |
| 5 | **Filter + validate** | **General rules only:** expressed in target cells (by CPM); remove mitochondrial/ribosomal/stress/sex genes; remove genes essential in ≥90% of cell lines. **Report:** held-out recall@100 vs random genes and vs the DE baseline; feature importances; pathway enrichment of the top N as a "makes sense for IBD" check. **The example target is auto-selected:** the top-ranked non-training gene, with its evidence table | J6 filtering, example target; J3 functional; J1 | `validate_submission.py` |

**Output:** `top_N.csv` + a one-page report (validation numbers, feature importances, pathway check, example-target evidence).

## How it answers each judge comment
- **J1 (no tailored biases):** every inclusion, exclusion and ordering comes from one learned function plus general rules. No gene is touched by hand, and the same code runs for any disease ID, atlas or N.
- **J2 (not Open Targets):** prior evidence is used **only to label training examples**. The score is computed from atlas + Geneformer features, and known targets are scored out-of-fold. Feature importances and held-out recall show that the data, not the priors, does the ranking.
- **J3 (makes sense for IBD):** the model learns from real IBD targets, so high scorers share their biology. The top-N pathway enrichment is reported as a check.
- **J4/J5 (overlap and ranking quality):** graded labels teach the model what the *most important* targets look like, so the most established targets that our data supports rise to the top. Novel genes that resemble them fill the rest.
- **J6 (honest methodology):** five steps, each describable in one sentence, with validation numbers. The example target comes out of the pipeline.
- **J7 (monocytes):** monocyte/neutrophil-like states are included as feature cell types, with the reasoning (recruitment and turnover) stated. Fibroblasts and macrophages stay the focus.
- **J8 (known + novel):** out-of-fold scoring keeps well-supported known targets high; unlabelled genes with the same pattern are the novel picks.

## Honest trade-off
Known targets that are barely expressed in these cells (e.g. lymphocyte-only receptors) may score low. That's the price of a data-driven, unbiased system (J1/J2). The report states it rather than hiding it.

## Done when
- [ ] One command + config (disease ID, atlas, cell types, N) runs end to end.
- [ ] Held-out recall@100 is clearly above random genes and the DE baseline.
- [ ] Feature importances show atlas + Geneformer features carry the score.

## Add later, only once the core works (in order)
1. Geneformer in-silico knockout shift (one batched Helical job, ~1 credit), benchmarked against a simple baseline.
2. Direction gate from structured evidence (mouse knockout phenotypes, loss-of-function genetics): don't inhibit protective genes.
3. Macrophage ↔ fibroblast cross-talk feature (ligand–receptor database).
4. Genetics as a label source or a causal-gene feature.

## Proposed 4-person split (≈4–5 h to submission 2)

| Person | Owns | Delivers | Depends on |
|---|---|---|---|
| **Hannah** | Steps 1–2: features | `features.csv` (gene × feature: DE, replication, specificity, axis association per cell type incl. monocyte states). Then add-on 1 (knockout shift) if time allows | Existing DE / axis outputs |
| **Kang** (+ Claude) | Steps 3–5: labels, learning, filtering, validation, the runner | `labels.csv`, out-of-fold scores, `top_N.csv`, validation report, auto example target, single-command runner + config | `features.csv` (can start on v1 outputs) |
| **Ed** | Integration + methodology description | Reviews each step against `JUDGE_NOTES.md`, keeps `METHOD.md` current, writes the honest rationale (data, bioFM, filters, example target), final validation + **submission 2 upload** | Report from Kang |
| **Harrish** | Checks + presentation | DE-baseline comparison, pathway "makes sense for IBD" check (J3), figures, and the **demo video** walking through the 5 steps | Outputs from Kang + Hannah |

**Credits:** none needed for the core (local CPU). Optional add-on 1: ≤1 Helical credit. No Amass.
