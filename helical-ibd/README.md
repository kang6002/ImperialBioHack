# Data and feature building

You only need this page to rebuild the feature tables. To run the pipeline with the included tables, see the
[main README](../README.md#quick-start). Run all commands from the repository root.

## 1. Download the atlas

The atlas is about 2.1 GB (300,000 cells × 33,538 genes). `data/` and `*.h5ad` files are ignored by git.

```bash
mkdir -p data
curl -fL -o data/IBDverse_TI_atlas_300k_cells.h5ad \
  https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad
```

Cell types are in `obs['label']`, and disease state (Healthy, CD_uninflamed or CD_inflamed) is in `obs['condition']`.

## 2. Install the feature-building packages

Use a separate environment from the scoring pipeline, because the package versions differ. These versions were used with Python 3.13.

```bash
pip install -r helical-ibd/pipeline/features_build/requirements.txt
```

## 3. Build the features

Scripts are in `helical-ibd/pipeline/features_build/` unless stated otherwise. Each script's header lists its inputs and options.

| Step | Script | Output |
|---|---|---|
| Select the focus cells | `upstream/subset_focus.py` | `data/focus_69k.h5ad` |
| Profile every cell type | `upstream/profiles.py` (call `load()`) | `data/label_profiles.npz` |
| Differential expression | `upstream/de.py` | `results/upstream/de/` |
| Embed the focus cells with Geneformer | Run on the Helical platform, then `upstream/attach_embedding.py` | an `.h5ad` file of embeddings |
| Disease axis | `upstream/axis.py` | `results/upstream/axis_*.csv` |
| Gene index and expression | `atlas_expression.py` | `features/universe.csv`, `features/atlas_expression.csv` |
| DE features | `atlas_de.py` | `features/atlas_de.csv` |
| Disease-axis features | `geneformer_axis.py` | `features/geneformer_axis.csv` |
| Gene embeddings | `geneformer_gene_embedding.py` | `features/geneformer_gene_embedding_*.csv` |
| Cross-talk | `pipeline/build_crosstalk.py` | `features/crosstalk.csv` |
| Protein class (comparison only) | `pipeline/build_protein_class.py` | `features/protein_class.csv` |
| Composition filter input | `composition_share.py` | `results/filter_inputs/composition_share.csv` |

The DE and disease-axis results are included in `results/upstream/`, so you can rebuild those two feature tables without the atlas or the
Helical platform. The `fm4_*`, `oe_control`, `geneformer_oe` and `geneformer_context_shift` scripts are for foundation-model tests that are
not part of the score.
