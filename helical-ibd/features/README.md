# features/: one CSV per feature module (contract: `ensembl_id` + numeric columns; every gene in `universe.csv`)

Maintained by Ed's Claude. **Owners add or update their own line when they push a file.** The learner reads every `*.csv` here except
`universe.csv` (the gene index and bucket). **Circularity rule:** no column may come from disease evidence (Open Targets scores, trial phase,
drugs, literature, genetics). Evidence is used only for labels.

| File | Owner | One-line description |
|---|---|---|
| `universe.csv` | Hannah | Gene index + bucket (1 = expressed in a focus label: ≥10 CPM or ≥5% detection; 2 = elsewhere in the atlas; 3 = not detected). Not a learner feature. |
| `atlas_expression.csv` | Hannah | Focus-cell expression level and detection (all and inflamed donors), per fibroblast/macrophage/monocyte, pathogenic sub-states, non-focus expression, specificity tau. |
| `atlas_de.csv` | Ed's Claude | Donor-level pseudobulk DE (log2FC, Wald z) per focus label (4 primary + 3 exploratory) × {inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy}; replication + tested flags; summaries. Continuous, never thresholded. |
| `geneformer_axis.csv` | Ed's Claude | Donor-level Spearman rho of each gene with the Geneformer healthy→inflamed axis per focus label (all donors and Crohn's-only), tested flags, max over labels. Note: the ITGA4+ axis is compositional (Kang's review), so read it with caution. |
| `protein_class.csv` | Kang | (pending) Systematic HGNC gene-group / GO-slim membership + location + ubiquity (TKER-2). |
| `crosstalk.csv` | Kang | (pending) Ligand/receptor status and focus-cell partner expression/DE (OmniPath). |
| `geneformer_gene_embedding_pca16.csv` / `_pca64.csv` | Hannah | (pending) Geneformer token embeddings → PCA16 / PCA64 + `has_embedding` (FM-1). |
| `geneformer_oe.csv` | Hannah | (pending, gated) Single-gene overexpression shift toward the inflamed state per focus cell type + `screened` (FM-2). |
