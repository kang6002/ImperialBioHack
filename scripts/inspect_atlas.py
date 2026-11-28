"""Quick look at the IBDverse atlas without loading the matrix into RAM."""
import re
import sys

import anndata as ad
import pandas as pd

path = sys.argv[1] if len(sys.argv) > 1 else "data/IBDverse_TI_atlas_300k_cells.h5ad"
adata = ad.read_h5ad(path, backed="r")

print("shape:", adata.shape)
print("\nobs columns:", list(adata.obs.columns))

for col in ["condition", "category"]:
    print(f"\nobs['{col}'] value counts:")
    print(adata.obs[col].value_counts().to_string())

pat = re.compile(r"fibro|macro|mono", re.IGNORECASE)
labels = adata.obs["label"].value_counts()
hits = labels[[bool(pat.search(str(l))) for l in labels.index]]
print(f"\nobs['label'] matching fibroblast/macrophage/monocyte ({len(hits)} of {len(labels)} labels):")
print(hits.to_string())

print("\nunique individual_id:", adata.obs["individual_id"].nunique())

vn = pd.Index(adata.var_names)
gid = adata.var["gene_ids"].astype(str)
print("\nvar_names head:", list(vn[:8]))
print("var['gene_ids'] head:", list(gid[:8]))
print(f"var_names starting with ENSG: {vn.str.startswith('ENSG').mean():.1%}")
print(f"gene_ids starting with ENSG:  {gid.str.startswith('ENSG').mean():.1%}")
print("var_names unique:", vn.is_unique)

adata.file.close()
