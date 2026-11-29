**PIPELINE OVERVIEW**  
One command runs six steps on any single-cell atlas:
1. build a gene universe;
2. pseudobulk counts per donor;
3. compute atlas and Geneformer features;
4. take labels from an Open Targets query;
5. score every gene out of fold;
6. apply general filters and validate on held-out known targets.

No step names an individual gene.

**DATA USE**  
We used the IBDverse ileal atlas: 300,000 cells from 343 donors (healthy, Crohn's uninflamed and inflamed).

Focus cells are fibroblasts, four macrophage states and two monocyte states (69,005 cells). Monocytes are included because they replace
resident macrophages in inflamed ileum.

Counts are summed per donor, because the donor is the unit of replication. DESeq2 (adjusted for cohort, sex, age and cell count) contrasts
inflamed, uninflamed and healthy tissue.

Each gene becomes a row of 55 features:
- expression and specificity (11);
- differential expression and its replication across cohorts (11);
- expression of its OmniPath ligand–receptor partners in focus cells (5), since targets often act on neighbouring cells;
- Geneformer features (28).

**MODEL USE**  
Geneformer embeds every focus cell. Within each cell type, an axis runs from the healthy to the inflamed donor centroid. It classifies held-out
donors (AUC 0.815–0.834). Uninflamed Crohn's donors, never used to build it, fall in between, so the axis captures a graded disease state.

Each gene's correlation with the axis is a feature. It is computed across all donors and again within Crohn's donors only, which separates
severity from case–control difference.

Pretrained Geneformer gene embeddings (16 PCs) give each gene a similarity to the training targets, computed inside each fold.

**RANKING LOGIC**  
Labels come from one Open Targets query (Crohn's disease and IBD). A gene is labelled a known target if a drug acting on it:
- reached phase ≥ 2;
- hits ≤ 3 targets;
- is not an agonist;
- has ≥ 40% of its indications in the disease area.

Common-essential genes are excluded. That gives 48 targets, weighted 1.0, 0.8 and 0.6 for approved, phase 3 and phase 2. Evidence is used only
as labels: a circularity check stops the run if it becomes a feature.

A positive-unlabelled bagged logistic regression learns which combination of the 55 features distinguishes known targets. Each of its 50 bags
holds all known targets plus 10× as many sampled unlabelled genes, because unlabelled genes include undiscovered targets. Cross-validation is
grouped by PANTHER gene family, so no gene is scored by a model that saw its paralogues.

Validation (34 held-out targets, 14,262 genes, 20 seeds), recall@100:
- **this pipeline: 0.235;**
- DE baseline: 0.059;
- random: 0.007.

Known targets sit at a median percentile of 0.97, against 0.77 for highly expressed ribosomal genes (the negative control). Partner expression
adds 0.125 recall. 17 of the top 20 genes are in every seed's top 100.

**EXPRESSION FILTER**  
A gene must reach ≥ 10 CPM or ≥ 5% detection in a focus state, because a target unseen in disease-relevant cells has no evidence behind it.

General rules from public sources remove non-coding, mitochondrial, ribosomal, Ig/TCR, Y-chromosome, MHC and common-essential genes. They flag
genes whose loss of function causes disease, and rises explained by immune-cell influx.

Each rule tunes itself to the disease. If the genes it hits are enriched for known targets, it flags instead of removing, so no rule discards
real targets. 18,701 genes were removed, none of them a known target.

**EXAMPLE TARGET**  
A rule in code picks the example: the top-ranked gene that is not a training label, carries no filter flag, and has above-median atlas and
Geneformer support. Ranks 1–6 were excluded: two are training targets, and all six rise only because immune cells flood in. The rule therefore
chose **LILRB2** (rank 7, score 0.981 ± 0.013).

- **Atlas (+5.25):** its ligand partners are in the top percentile of focus-cell expression and rise in inflamed macrophages and fibroblasts.
- **Geneformer (+0.93):** its embedding is closely similar to known IBD targets.
- **Biology:** its ligand HLA-F rises in inflamed fibroblasts (z = 6.33). This points to a fibroblast-to-macrophage inhibitory signal.
- **Direction:** LILRB2 is an inhibitory receptor, so the therapeutic direction is agonism, not blockade.
