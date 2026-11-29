# features/: one CSV per feature module (contract: `ensembl_id` + numeric columns; every gene in `universe.csv`)

Maintained by Ed's Claude. **Owners add or update their own line when they push a file.** The learner reads every `*.csv` here except
`universe.csv` (the gene index and bucket). **Circularity rule:** no column may come from disease evidence (Open Targets scores, trial phase,
drugs, literature, genetics). Evidence is used only for labels.

| File | Owner | One-line description |
|---|---|---|
| `universe.csv` | Hannah | Gene index + bucket (1 = expressed in a focus label: ≥10 CPM or ≥5% detection; 2 = elsewhere in the atlas; 3 = not detected). Not a learner feature. Bucket 2 enters the shipped list only via a bucket-1 L-R partner up in inflamed focus cells (z ≥ 1.96; TKER-5 as tightened in v0.1). |
| `atlas_expression.csv` | Hannah | Focus-cell expression level and detection (all and inflamed donors), per fibroblast/macrophage/monocyte, pathogenic sub-states, non-focus expression, specificity tau. |
| `atlas_de.csv` | Ed's Claude | Donor-level pseudobulk DE (log2FC, Wald z) per focus label (4 primary + 3 exploratory) × {inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy}; replication + tested flags; summaries. Continuous, never thresholded. |
| `geneformer_axis.csv` | Ed's Claude | Donor-level Spearman rho of each gene with the Geneformer healthy→inflamed axis per focus label (all donors and Crohn's-only), tested flags, max over labels. Note: the ITGA4+ axis is compositional (Kang's review), so read it with caution. |
| `protein_class.csv` | Kang | Systematic (TKER-2), size rule only: PANTHER 19.0 protein classes with ≥200 human genes (30 cols) + PANTHER GO-slim cellular components with ≥500 genes (37 cols) + `panther_annotated`, `protein_coding`. Builder: `pipeline/build_protein_class.py`. |
| `crosstalk.csv` | Kang | OmniPath `ligrecextra`: is_ligand / is_receptor, `lr_has_focus_partner` (yes/no: a bucket-1 partner exists; the partner count was dropped because counts encode fame), partner focus expression, partner inflamed-vs-healthy z (all / fibroblast / macrophage). |
| `geneformer_gene_embedding_pca16.csv` / `_pca64.csv` | Hannah | FM-1: Geneformer (`gf-12L-40M-i2048-CZI-CellxGene`, same checkpoint as the axis/OE) pretrained 512-d gene token embeddings → unsupervised PCA (fit on universe genes, no labels) → 16 / 64 components (`gf_emb16_pc*` / `gf_emb64_pc*`) + `has_embedding` (19,531 of 32,233; missing = 0 = PCA mean). **Load only one of the two** (the gate picks). Script: `pipeline/features_build/geneformer_gene_embedding.py`. |
| `geneformer_oe.csv` | Hannah | (pending, gated) Single-gene overexpression shift toward the inflamed state per focus cell type + `screened` (FM-2). |
