# Feature tables

Each feature module is one CSV: `ensembl_id` plus numeric columns, covering every gene in `universe.csv`. The learner reads every file here
except those excluded in `pipeline/config.yaml`. **To add a feature, add a file.**

**Leakage rule:** no column may come from disease evidence (Open Targets scores, trial phase, drugs, literature or genetics). Evidence is
used only for labels. `pipeline/contracts.py` checks this on every run.

| File | In the production score? | Description |
|---|---|---|
| `universe.csv` | No (gene index) | Expression bucket. 1 = ≥10 CPM or ≥5% detection in a focus cell type; 2 = only in other cell types; 3 = below threshold everywhere. |
| `atlas_expression.csv` | Yes | Expression and detection in focus cells (all and inflamed donors), by cell group; expression in other cells; specificity (tau). |
| `atlas_de.csv` | Summary and tested-flag columns only | Donor-level pseudobulk differential expression: log2FC and Wald z for 7 cell types × 3 contrasts, with replication flags. The per-cell-type effect columns overfit, so production leaves them out. |
| `crosstalk.csv` | Partner columns only | OmniPath ligand–receptor context: whether a partner is expressed in focus cells, how strongly, and whether it changes in inflammation. The bare `is_ligand` / `is_receptor` flags are left out. |
| `geneformer_axis.csv` | Yes | Correlation of each gene with the Geneformer healthy→inflamed axis, per cell type (all donors, and Crohn's donors only). The ITGA4+ axis partly reflects cell composition, so read it with caution. |
| `geneformer_gene_embedding_pca16.csv` | As in-fold similarity, plus `has_embedding` | Pretrained Geneformer gene embeddings, reduced by PCA without labels. The learner turns them into similarity to that fold's training targets. |
| `geneformer_gene_embedding_pca64.csv` | No (gate comparison) | The same embeddings with 64 components. |
| `protein_class.csv` | No (gate comparison) | PANTHER protein classes and cellular components, chosen by a size rule. |

Build scripts are in `pipeline/features_build/`, `pipeline/build_crosstalk.py` and `pipeline/build_protein_class.py`.
