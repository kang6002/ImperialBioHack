# helical-ibd

The Helical foundation-model track. We use the IBDverse terminal-ileum atlas (300k cells) to compare
fibroblasts, macrophages and monocytes across Healthy, CD_uninflamed and CD_inflamed.

> **Fresh start (Sun 29 Nov, ~03:30):** all v1 work is in `../archive/v1/` (also git tags `archive/v1-main`, `archive/v1-kang-combined`).
> The new approach will be posted in `team/STATUS.md`.

## Layout

| Folder | What goes here |
|---|---|
| `analysis/` | Scripts and notebooks: loading, subsetting, embedding, perturbation and plotting. |
| `results/` | Small outputs worth sharing, such as tables, figures and summary CSVs. Keep everything under 50 MB. |
| `team/` | Coordination. `STATUS.md` holds the handoff notes: read it before you start and update it before you stop. |

## Data (not in git)

Download the atlas into a local `data/` folder. `data/` and `*.h5ad` are gitignored.

```bash
mkdir -p data
curl -fL -o data/IBDverse_TI_atlas_300k_cells.h5ad \
  https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad
```

The file is about 2.1 GB: 300,000 cells × 33,538 genes. Cell types are in `obs['label']` and the disease state is in `obs['condition']`.

## Large files

`.gitignore` can't match files by size. Before you commit, check that nothing staged is over 50 MB
(GitHub rejects files over 100 MB):

```bash
git diff --cached --name-only | xargs -I{} find {} -size +50M
```
