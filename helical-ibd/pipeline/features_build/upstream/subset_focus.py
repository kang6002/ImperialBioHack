"""Subset the IBDverse atlas to the 7 focus labels, keeping .X as raw integer counts."""
import sys
import numpy as np
import scanpy as sc

src = sys.argv[1] if len(sys.argv) > 1 else "data/IBDverse_TI_atlas_300k_cells.h5ad"
dst = sys.argv[2] if len(sys.argv) > 2 else "data/focus_69k.h5ad"
FOCUS = ["Fibroblasts", "Macrophages CCL3/4+ CXCL9/10+", "Macrophages CD163-hi", "Macrophages CD163-lo",
         "Macrophages ITGA4+", "Monocytes S100A8/9+", "Monocytes SOD2+"]

a = sc.read_h5ad(src, backed="r")
mask = a.obs["label"].astype(str).isin(FOCUS).values
sub = a[mask].to_memory()
a.file.close()

X = sub.X
vals = X.data if hasattr(X, "data") else np.asarray(X).ravel()
assert np.all(vals >= 0) and np.all(vals == np.round(vals)), ".X is not raw integer counts"
sub.X = X.astype(np.int32)
for c in sub.obs.select_dtypes("category"):
    sub.obs[c] = sub.obs[c].cat.remove_unused_categories()
print(sub)
print("X:", type(sub.X).__name__, sub.X.dtype, "max", sub.X.max(), "nnz", getattr(sub.X, "nnz", None))
print(sub.obs["label"].value_counts().to_string())
sub.write_h5ad(dst, compression="gzip")
print("wrote", dst)
