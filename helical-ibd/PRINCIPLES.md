# Core principle for v2: we are building a PIPELINE, not a ranking

*Kang, Sun 29 Nov. Required reading for every human and agent before any v2 work.*

## The principle
**The product is a high-throughput target-discovery pipeline. The top-100 CSV is just one output of it.**
- **Input:** any single-cell atlas (any size, any disease, any cell types) + a biological foundation model.
- **Output:** a ranked target list of **any length N**.
- **The hidden-list overlap measures how good the pipeline's output is.** It is not the goal to optimise by hand.

This is the main thing v1 got wrong. v1 was a hand-built **ranking**:
- tiers and weights tuned gene by gene;
- curated per-gene lists;
- individual human decisions on TGFB1, OSMR, CCR9, IL1RAP, ITGB1…;
- Open Targets priors driving the order.

The judges saw exactly that ("your method doesn't offer much on top of what open targets give you"), and **ranking logic scored 1/5**.

## What the judges are looking for (all sources: `BRIEF.md`, organiser clarifications, submission 1 feedback)

| Criterion | Points | What it rewards | v1 score |
|---|---|---|---|
| Overlap with the hidden IBD target list (genetic, clinical, experimental evidence; **known and novel** targets) | 35 | The pipeline surfacing real targets | 8.75 (DE baseline: 0.7) |
| Ranking quality: the most important targets near the top; "do you filter for the right targets?" | 15 | The pipeline ordering and filtering correctly | 6.33 (baseline: 0.31) |
| Functional coverage of IBD biology | 25 | The pipeline's output spanning the disease mechanisms | 17.86 |
| Rationale: data use (5), model use (5), ranking logic (5), expression filter / removing genes that don't make sense (5), one example target (5). Graded as an **honest, concise methodology description** | 25 | A clear, reproducible method driven by the data and the foundation model | 10 (logic 1, model 2) |

- **Title of the challenge:** *"Shape a billion dollar IBD **pipeline**"*. The task: *"combine biological foundation models with single-cell data"*.
- **Focus:** fibroblasts and macrophages are suggested (monocytes are allowed if justified), but genes are scored as IBD targets regardless of cell type.
- **Inferred from submission 1:** overlap seems to be ~0.35 points per hit, so the hidden list is ~100 genes. v1 found ~25; the DE baseline ~2.
  DE alone surfaces downstream effectors (neutrophil influx, interferon response, stress genes), not targets.

## Design rules that follow
1. **Every step is code, applied to all genes.** No manual adding, removing or reordering of individual genes. A decision we'd want to
   make about one gene must be expressed as a **general rule** that would apply to any gene, in any disease.
2. **The data and the foundation model drive the score.** Atlas-derived and Geneformer-derived features (cell-type DE, the disease axis,
   in-silico perturbation, embedding similarity, cross-talk) produce the ranking.
3. **External evidence (genetic, clinical, experimental) enters programmatically, never as a hand-picked list.** For example:
   - as **training labels** (what a successful target looks like);
   - as **calibration** (known drug targets as positive controls for the knockout screen);
   - as **direction and safety gates** (e.g. loss of function causes disease → don't inhibit).

   It must be pulled by query for any disease ID, so the pipeline transfers to other diseases.
4. **Scalable and parameterised:**
   - disease, cell types, dataset path, model and N are configuration;
   - per-gene work is vectorised or batched (one embedding job, batched knockouts), so cost scales with data size, not with human effort.
5. **Validation is built in and reported:**
   - recovery of held-out known targets;
   - negative and random-gene controls;
   - the comparison against the DE baseline.

   This **is** the "ranking logic" evidence.
6. **Filters are rules with a stated reason:** expression in the target cells, direction of effect, essentiality, tractability class, and
   technical genes (mitochondrial, ribosomal, stress, ambient). That's the "avoid certain genes" criterion, done as pipeline logic.
7. **The example target is an output of the pipeline,** explained by the evidence the pipeline produced for it, not picked by hand.
8. **The rationale and video describe the pipeline's stages**, what each one computes and its validation, in the order they run.

**How to check yourself:** *"If we ran this on a different atlas, a different disease, or asked for the top 500 or 5,000, would it work
unchanged, with no human touching individual genes?"* If not, it's a ranking, not a pipeline.
