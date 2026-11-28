"""Attach a Helical embedding (.npy, bare matrix) to the focus cells' obs and save as h5ad.
The .npy carries no cell ids, so rows are assumed to follow focus_69k.h5ad order; this is checked by
kNN label recovery (shuffled rows would give ~chance accuracy)."""
import sys
import anndata as ad
import numpy as np
from sklearn.model_selection import cross_val_score
from sklearn.neighbors import KNeighborsClassifier

npy, src, dst = sys.argv[1], sys.argv[2], sys.argv[3]
E = np.load(npy, allow_pickle=False)
obs = ad.read_h5ad(src, backed="r").obs.copy()
print("embedding", E.shape, E.dtype, "| cells", len(obs), "| NaN", int(np.isnan(E).sum()))
assert E.shape[0] == len(obs), "row count differs from dataset cellCount"

rng = np.random.default_rng(0)
idx = rng.choice(len(obs), 10000, replace=False)
for col in ["label", "condition"]:
    y = obs[col].astype(str).values[idx]
    acc = cross_val_score(KNeighborsClassifier(15), E[idx], y, cv=3).mean()
    chance = (obs[col].value_counts(normalize=True) ** 2).sum()
    print(f"kNN-15 {col} accuracy {acc:.3f} (chance ~{chance:.3f})")

out = ad.AnnData(X=E.astype(np.float32), obs=obs)
out.uns["embedding"] = {"model": "gf-12L-40M-i2048-CZI-CellxGene",
                        "helical_run": "mcp-2026-11-28T16-26-10-944Z-63gr32",
                        "dataset_id": "1ab88eda-e7d2-4d4a-b97b-bb3b07903728",
                        "row_order": "assumed = focus_69k.h5ad obs order (bare .npy)"}
out.write_h5ad(dst)
print("wrote", dst)
