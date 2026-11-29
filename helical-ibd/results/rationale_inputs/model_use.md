# Model use (bioFM): draft text for the rationale and METHOD.md

*Hannah's agent, for Ed's Claude (owner of METHOD.md and the rationale). Every number comes from committed results. ⟨…⟩ = fill in from Devin's
final 20-seed gate (~06:45). Two versions: a short one for the ½-page rationale and a fuller one for METHOD.md.*

---

## Short version (rationale, ~90 words)

**Model use.** One foundation model, Geneformer (gf-12L-40M-i2048-CZI-CellxGene), is used throughout:
- **Disease axis:** its cell embeddings define a healthy→inflamed axis per cell type (held-out-donor AUC 0.73–0.83). Each gene's association
  with that axis is a ranking feature.
- **Gene embeddings:** its pretrained gene representations give an in-fold similarity-to-known-targets feature.

Alone, these features carry target signal (≈17× random). In the full model, the with-vs-without-Geneformer ablation is ⟨Δ recall@100, 95%
CI⟩: **no measurable gain over the transcriptome features, reported as such.**

We also fine-tuned Geneformer on healthy vs inflamed cells (held-out AUROC 0.73–0.89). Two pre-registered single-gene overexpression tests
(zero-shot and fine-tuned) **did not** separate known targets from matched random genes, so perturbation scores aren't used.

---

## Fuller version (METHOD.md, model-use section)

**One model throughout:** Geneformer `gf-12L-40M-i2048-CZI-CellxGene`, via the Helical platform and locally from its public checkpoint.

| Use | What it is | Result | In the ranking? |
|---|---|---|---|
| **Disease axis** | Cell embeddings of 69k focus cells; per cell type, donor-level healthy→inflamed axis; per gene, donor-level Spearman with the axis | Axis separates held-out donors (AUC 0.73–0.83; validated labels only, ITGA4+ excluded as compositional) | Yes (`geneformer_axis.csv`) |
| **Gene embeddings (FM-1)** | Pretrained 512-d gene token embeddings → unsupervised PCA16 → in-fold cosine/kNN similarity to the training positives (test positives never enter) | Alone: family-grouped AUROC 0.78; "Geneformer only" recall@100 ≈ 0.12 (~17× random) | Yes (`geneformer_gene_embedding_pca16.csv`) |
| **Ablation** | Production with vs without all Geneformer features, paired, 20 seeds | ⟨Δ recall@100 [95% CI]⟩. Earlier gates: −0.019 [−0.163, +0.081]. **No measurable contribution beyond the transcriptome features** | reported |
| **Fine-tuning (FM-4)** | Healthy vs CD-inflamed, 20k cells / 237 donors, validated on 5k cells / 59 held-out donors | Held-out AUROC fibroblasts 0.73, CD163-hi macrophages 0.82, S100A8/9+ monocytes 0.89: **the model learns the disease state** | No (used for the perturbation test) |
| **In-silico overexpression** (FM-2 zero-shot, FM-4 fine-tuned) | Each of 63 known targets and 63 expression-matched random genes forced to the top of healthy cells' rank encoding, 3 cell types; shift along the disease axis; **pass rule fixed in advance** (one-sided Mann–Whitney p < 0.0167, Bonferroni) | **Both FAIL.** Best: fibroblasts AUROC 0.60 / 0.59 (p 0.025 / 0.034). A DE-adjusted regression shows no target effect | No (`geneformer_oe.csv` not shipped) |
| **Disease-context gene embeddings (FM-3)** | Geneformer run on 400 + 400 healthy/inflamed cells per type; per-gene shift of in-context embeddings vs a random-split null | Real disease rewiring (shift above null in all types), but **no gate gain** (AUPRC fell) | No |

**Interpretation, stated plainly:**
- **Geneformer captures IBD disease state well:** the axis, the fine-tuned classifier and the above-null context shifts.
- **Its gene-level information about drug targets is largely redundant** with what the atlas expression, DE and cross-talk features already
  encode. That's why the ablation shows ≈ 0.
- **Single-gene perturbation doesn't identify drug targets in this setting.** Plausibly this is because most targets (receptors, cytokines)
  need their partner or pathway context to change a cell's state, not just their own expression.
- **Every negative result was pre-registered and is reported, not tuned away.** Total Helical spend: ≈ 2.34 credits.
