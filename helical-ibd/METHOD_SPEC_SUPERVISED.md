# Method spec: supervised target ranking from Geneformer + atlas features

Status: design spec, not yet implemented. Written Sun 29 Nov 2026, ~00:40, for v2.
Read `PRINCIPLES.md` first. This document is the labelling and training stage of the pipeline
described there, and it is bound by the design rules in that file (every step is code, no
per-gene human decisions, external evidence enters programmatically).

---

## 1. What "training" means here, and what it does not

Geneformer cannot be trained on drug targets. There is no target label in its vocabulary and no
way to tell it what a good target is. Two separate trainable things exist, and the pipeline uses
both at different stages.

### Stage A: fine-tune Geneformer on cell state

Objective: classify cells as inflamed vs healthy (or along a disease axis) in the focus cell
types. The label is a property of the **cell**, not of the gene.

Then run in-silico perturbation. For each gene, delete it from a cell's rank-value encoding,
re-embed, and measure the shift of the cell toward the healthy centroid. Genes whose deletion
moves inflamed cells toward health score highly.

Why this matters for novelty: every gene in the encoding gets a score by the same operation. The
model has no notion of which genes are well studied, so an unstudied gene is not penalised.

### Stage B: supervised model over gene-level features

Objective: learn the mapping from *data-derived* gene features to "is a credible IBD target",
using known targets as positive labels, then apply that mapping to genes with no evidence.

- Rows: every gene passing the expression filter (~order 10k, not 20k, after filtering).
- Features: pipeline-derived only. See section 4.
- Labels: known IBD targets as positives. Everything else unlabeled, **not** negative.

---

## 2. The circularity rule (non-negotiable)

**Evidence may determine labels. Evidence may never appear as a feature.**

If Open Targets scores, ChEMBL phase, publication counts or any evidence-derived quantity enters
the feature matrix, the model learns "this gene is famous". A novel gene then cannot score well
by construction, because it has no evidence. That reproduces Open Targets, which is exactly the
criticism of submission 1 ("your method doesn't offer much on top of what open targets give you",
ranking logic 1/5).

Practical consequence: the feature matrix and the label vector are built by separate code paths
that share only the gene index. Worth asserting in a test that no column name in the feature
matrix comes from the evidence loader.

---

## 3. Building the known-target label set

### 3.1 Source requirement

Must be queryable by disease ID so the pipeline transfers to another disease unchanged. The
interface should look like:

```
get_known_targets(disease_id: str) -> DataFrame[gene_id, evidence_type, strength, tier]
```

Amass is the intended source if it can be queried this way. Check what it returns per gene:

- Structured fields (evidence type, clinical phase, score): usable directly, label builder is short.
- Free-text literature summaries: needs a parsing layer. Do not curate by hand. If parsing is
  not reliable, fall back to Open Targets known-drug and genetic-association endpoints, which are
  queryable by EFO ID.

Prefer clinical and genetic evidence over literature volume. Literature counts encode fame.

### 3.2 Tiers

| Tier | Definition | Use |
|---|---|---|
| 1 | Drug against this gene approved or phase 2+ in IBD | train |
| 2 | Fine-mapped or coding genetic association with CD or UC | train |
| 3 | Strong experimental evidence only (e.g. colitis model phenotype) | held-back test set |

Map all gene identifiers to Ensembl IDs, dedupe, keep the tier as a column.

### 3.3 Intersection with scoreable genes

**A training positive is a row in the feature matrix, not a name on a list.** The model learns
from measured values. A gene with no measurements has an empty row, teaches the model nothing,
and risks teaching it that missingness predicts target-ness.

So the label set is intersected with the scoreable gene set. Keep both versions:

- `labels_full`: everything the evidence source returned. Used only for coverage and ceiling
  reporting (section 5).
- `labels_trainable`: `labels_full` intersected with the feature matrix index. Used for training.

Pseudo-negatives sampled from the unlabeled pool must also come from the scoreable set.

---

## 4. Gene buckets and feature availability

| Bucket | Definition | Features | Perturbable | Can be a training positive |
|---|---|---|---|---|
| 1 | Expressed in fibroblasts, macrophages or monocytes above threshold | full | yes | yes |
| 2 | In the atlas but mainly in other cell types | partial, focus-cell features near zero | yes | yes, with caveat |
| 3 | Not detected in the atlas at all | none from the atlas | no (deletion) | no |

**Check bucket 2 actually exists.** The data-pack README says the atlas was subsampled "keeping
every fibroblast, macrophage and monocyte", which reads as other cell types being downsampled
rather than removed. If T cells and epithelium are still present, bucket 2 is real and those genes
have usable expression. Verify before assuming the atlas is focus-cells-only.

### 4.1 Feature list (all atlas or model derived)

- Pseudobulk differential expression effect size, per focus cell type. Pseudobulk per donor, not
  per cell, to avoid pseudoreplication.
- Fraction of cells expressing, per focus cell type.
- Mean expression level, per focus cell type.
- In-silico deletion shift toward healthy centroid (stage A output).
- Geneformer embedding distance to the centroid of high-scoring genes.
- Ligand-receptor cross-talk centrality between focus cell types.
- Essentiality (as a gate or a feature, see section 7).
- Tractability class (as a gate or a feature).

### 4.2 Fallbacks for bucket 3

Two options, both still code rather than curation:

1. **Context-free gene embeddings.** Geneformer holds an embedding for every gene in its
   pretraining vocabulary, independent of your atlas. Measure similarity to the centroid of
   top-scoring genes. A weak, model-derived score. Enough to rank bucket 3 below bucket 1 rather
   than dropping it.
2. **Activation instead of deletion.** Geneformer's in-silico perturber supports overexpression
   as well as deletion (inserting the gene at the top of the rank-value encoding). For a gene that
   is off, ask what switching it on does. If activation pushes cells toward disease, the gene is
   disease-promoting and inhibition is the sensible direction. **Verify whether the Helical MCP
   exposes activation, not just deletion.** If it does, part of bucket 3 collapses into bucket 1
   and the ceiling in section 5 rises.

---

## 5. Coverage ceiling (compute early, report in the rationale)

The hidden grading list is roughly 100 genes (inferred: ~0.35 points per hit) and contains both
known and novel targets. Some fraction of it is unreachable by any method built on this atlas.

Proxy the ceiling with the assembled label set:

```
ceiling_focus = |labels_full ∩ genes expressed in focus cells| / |labels_full|
ceiling_atlas = |labels_full ∩ genes detected anywhere in atlas| / |labels_full|
```

If `ceiling_focus` is 0.6, roughly 40 of the hidden 100 cannot be surfaced from focus-cell
expression, and maximum achievable overlap is capped accordingly. This number decides where to
spend remaining time: improving the ranking inside bucket 1, or building the bucket 3 branch.
Report it either way. It reads as rigour and pre-empts the obvious question.

---

## 6. Fitting with ~100 positives against ~10k rows

- **Positive-unlabeled learning.** Bagged classifiers. Each bag trains on all positives plus a
  random sample of unlabeled genes as pseudo-negatives. Average predicted scores across bags.
  Robust at this label count and gives a free stability estimate.
- **Keep the model small.** Logistic regression or shallow gradient boosting, 10 to 20 features.
  With ~100 positives anything deeper memorises.
- **Group-aware cross-validation.** Hold out whole gene families and pathway blocks, not random
  genes. Random splits let IL23R and IL12B leak into each other's folds and inflate recovery.
- **Standardise features** before fitting, and record the scaler so the same transform applies to
  bucket 2 and 3 rows.

---

## 7. Gates vs features

Decide per item whether it filters or scores, and state the reason (this is the "avoid certain
genes" criterion, 5 points):

- Technical genes (mitochondrial, ribosomal, stress response, ambient contamination): hard gate, removed.
- Expression threshold in focus cells: gate for bucket assignment, not removal from the output.
- Direction of effect: if loss of function causes disease, inhibition is the wrong direction. Gate.
- Essentiality: gate if strongly essential across cell types, otherwise a feature.
- Tractability: feature, not a gate. An intractable gene can still be a correct biological answer
  and the list is scored on target quality.

---

## 8. Validation to implement and report

This is the evidence for "ranking logic", which scored 1/5 in v1. All of it is code.

1. **Held-out positive recovery.** Hold out 20% of trainable positives, train on the rest, report
   what fraction return in the top 100. Repeat across folds, report mean and spread.
2. **DE baseline comparison** on the identical held-out set.
3. **Negative controls.** Random gene sets, and housekeeping/ribosomal genes, should score near zero.
4. **Rank stability.** Across random seeds and bootstrap resamples of cells. Report the spread of
   each top-20 gene's rank, not just the point ranking.
5. **Ablation with and without Geneformer features.** This is the direct evidence for "model use",
   which scored 2/5. If the ablation shows no gain, that is important to know before the rationale
   claims otherwise.
6. **Tier 3 positives as an external test set**, never trained on.

---

## 9. Output and reporting split

Rank all genes by the single predicted score. Do not rank known and novel genes separately.

For reporting only, split the top 100 by evidence status:

- Known targets near the top: sanity check that the method finds real biology.
- Novel genes scoring in the same range: the headline claim.

The justification for the novel ones is the held-out recovery number from section 8, not an
argument about any individual gene. The example target required by the rubric is whichever gene
the pipeline ranks highly with the clearest feature evidence, selected by a rule, not by hand.

---

## 10. Known limitation to state explicitly

Every current IBD target is roughly a cytokine, a cytokine receptor, or a kinase. A model trained
on them will favour those mechanism classes, so "novel" hits will mostly be novel genes in
familiar classes. Say this in the rationale. It is a real limit on novelty and it lands better
stated by us than found by a judge.

---

## 11. Open questions blocking implementation

1. What does Amass return per gene? Structured fields or prose? Determines the label builder.
2. Does the Helical MCP expose overexpression/activation perturbation, or deletion only?
3. Does the atlas retain non-focus cell types after subsampling? Determines whether bucket 2 exists.
4. Which disease IDs to query: IBD as one entity, or CD and UC separately and then union?
