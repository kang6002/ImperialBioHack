"""Per-gene expression (CPM) in every cell group of the atlas, for focus-cell relevance (owner: Ed).

Groups: Fibroblasts; Macrophages (4 macrophage labels pooled); Neutrophil-like (the 2 'Monocytes' labels, mostly neutrophils per
Kang's QC); and each of the 8 `category` lineages for everything else (T cell, B cell, Plasma B cell, Enterocyte, Secretory,
Stem cell, Myeloid-other, Mesenchymal-other). CPM = summed counts in the group / summed library size x 1e6 (pseudobulk).
Also reports CD_inflamed-only CPM for the focus groups.
Output: results/celltype_cpm.csv with focus_share = max(Fibroblasts, Macrophages) / max over all non-focus groups.
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
A = ad.read_h5ad(ROOT / "data" / "IBDverse_TI_atlas_300k_cells.h5ad", backed="r")
o = A.obs
lab, cat = o["label"].astype(str), o["category"].astype(str)
grp = cat.where(~cat.isin(["Myeloid", "Mesenchymal"]), cat + "_other")
grp[lab == "Fibroblasts"] = "Fibroblasts"
grp[lab.str.startswith("Macrophages")] = "Macrophages"
grp[lab.str.startswith("Monocytes")] = "Neutrophil_like"
infl = o["condition"].astype(str).eq("CD_inflamed").values
# the 7 focus labels as Hannah's data_only_rank.py defines them (FOCUS): fibroblasts, 4 macrophage and 2 monocyte labels
MAC_SUB = ["Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+", "Macrophages CCL3/4+ CXCL9/10+",
           "Monocytes S100A8/9+", "Monocytes SOD2+"]
# per-subtype columns (all donors and inflamed donors): pooling dilutes subtype-restricted products (Kang 00:05:
# IL23A 29 CPM / IL12B 63 CPM in inflamed CXCL9/10+ macrophages vs ~4/6 pooled)
keys = list(grp.unique()) + ["Fibroblasts_inflamed", "Macrophages_inflamed"] + MAC_SUB + [m + "_inflamed" for m in MAC_SUB]
idx = {k: i for i, k in enumerate(keys)}
rows = []
for i, g in enumerate(grp.values):
    r = [idx[g]] + ([idx[g + "_inflamed"]] if infl[i] and g in ("Fibroblasts", "Macrophages") else [])
    if lab.iloc[i] in MAC_SUB:
        r += [idx[lab.iloc[i]]] + ([idx[lab.iloc[i] + "_inflamed"]] if infl[i] else [])
    rows.append(r)
n, G = A.n_obs, A.n_vars
r_, c_ = zip(*[(i, j) for i, js in enumerate(rows) for j in js])
M = sp.csr_matrix((np.ones(len(r_)), (r_, c_)), shape=(n, len(keys)))
sums = np.zeros((G, len(keys)))
step = 20000
for s in range(0, n, step):
    X = A.X[s:s + step]
    X = X if sp.issparse(X) else sp.csr_matrix(X)
    sums += np.asarray((X.T @ M[s:s + step]).todense())
    print(f"{min(s + step, n)}/{n}", end="\r")
cpm = sums / sums.sum(axis=0, keepdims=True) * 1e6
df = pd.DataFrame(cpm, columns=keys)
df.insert(0, "ensembl_id", A.var["gene_ids"].values)
df.insert(1, "atlas_symbol", A.var_names.values)
FOCUS_COLS = ["Fibroblasts", "Macrophages", "Neutrophil_like", "Fibroblasts_inflamed", "Macrophages_inflamed"] + MAC_SUB + [m + "_inflamed" for m in MAC_SUB]
focus = df[FOCUS_COLS].max(axis=1)
other = df[[k for k in keys if k not in FOCUS_COLS]].max(axis=1)
df["focus_cpm"] = focus
df["focus_share"] = (focus + 1) / (other + 1)
df["top_group"] = df[[k for k in keys if not k.endswith("_inflamed") and k not in MAC_SUB]].idxmax(axis=1)
out = ROOT / "helical-ibd" / "results" / "celltype_cpm.csv"
df.round(3).to_csv(out, index=False)
print(f"\nwrote {out} ({len(df)} genes, groups: {keys})")
