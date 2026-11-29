"""Gut-compartment feature layer (candidate; staged in results/gut_layer/, NOT read by run.py). Owner: Hannah's agent.

From the SAME IBDverse atlas, the cell compartments outside our focus cells, where gut-specific IBD biology sits:
  epithelial (Enterocyte + Secretory + Stem cell labels), T cell, B/plasma cell, and non-fibroblast stromal cells (endothelium etc.).
Per compartment: log1p CPM in healthy and inflamed tissue, log2 fold change (inflamed vs healthy, +1 pseudocount) and detection in
inflamed tissue. Pseudobulk CPM = 1e6 * summed counts / summed library sizes (as atlas_expression.py). Expression only: no labels,
no evidence (circularity rule). Rows = every gene in features/universe.csv.
Usage: python helical-ibd/analysis/gut_layer/build_gut_layer.py --profiles ~/biohack-helical/data/label_profiles.npz
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
COMP = {"epi": ["Enterocyte", "Secretory", "Stem cell"], "tcell": ["T cell"], "bcell": ["B cell", "Plasma B cell"],
        "stroma_nonfib": ["Mesenchymal"]}
FOCUS_FIB = {"Fibroblasts"}   # fibroblasts are already focus cells, so they are excluded from the stromal compartment

ap = argparse.ArgumentParser(); ap.add_argument("--profiles", required=True); a = ap.parse_args()
z = np.load(Path(a.profiles).expanduser(), allow_pickle=True)
g = pd.Series(z["groups"]).str.split(r"\|\|", regex=True, expand=True); g.columns = ["label", "condition"]
cat = dict(zip(z["cat_label"].astype(str), z["cat_name"].astype(str)))
assert set(g.label) <= set(cat), "atlas label without a compartment"
sums, det, lib, ncell, ens = z["sums"], z["det"], z["lib"], z["ncell"], z["ensembl"].astype(str)
out = {}
for name, cats in COMP.items():
    labs = {l for l, c in cat.items() if c in cats and l not in FOCUS_FIB}
    for cond, tag in (("Healthy", "h"), ("CD_inflamed", "i")):
        m = (g.label.isin(labs) & (g.condition == cond)).values
        assert m.any(), f"no groups for {name} {cond}"
        cpm = 1e6 * sums[m].sum(0) / lib[m].sum()
        out[f"gut_{name}_logcpm_{tag}"] = np.log1p(cpm)
        if tag == "i": out[f"gut_{name}_det_i"] = det[m].sum(0) / ncell[m].sum()
    out[f"gut_{name}_log2fc_ivh"] = np.log2((np.expm1(out[f"gut_{name}_logcpm_i"]) + 1) / (np.expm1(out[f"gut_{name}_logcpm_h"]) + 1))
    print(f"{name}: {len(labs)} labels ({', '.join(sorted(labs))[:140]}...)")
X = pd.DataFrame(out, index=pd.Index(ens, name="ensembl_id"))
X = X[~X.index.duplicated()]
uni = pd.read_csv(ROOT / "helical-ibd/features/universe.csv", usecols=["ensembl_id"]).ensembl_id
X = X.reindex(uni).fillna(0.0)
f = ROOT / "helical-ibd/results/gut_layer/gut_compartments.csv"; X.to_csv(f)
print(f"wrote {f.relative_to(ROOT)}: {X.shape[0]} genes x {X.shape[1]} columns")
