"""Donors per label x condition for the focus cell types, counting a donor only if it
contributes >= MIN_CELLS cells of that label (the pseudobulk inclusion rule in WORKFLOW A1)."""
import sys
from pathlib import Path

import pandas as pd
import scanpy as sc

path = sys.argv[1] if len(sys.argv) > 1 else "data/IBDverse_TI_atlas_300k_cells.h5ad"
out = Path(sys.argv[2] if len(sys.argv) > 2 else "results/donor_counts.csv")

FOCUS = [
    "Fibroblasts",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Macrophages CD163-hi",
    "Macrophages CD163-lo",
    "Macrophages ITGA4+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]
CONDITIONS = ["Healthy", "CD_uninflamed", "CD_inflamed"]

adata = sc.read_h5ad(path, backed="r")
obs = adata.obs[["individual_id", "label", "condition", "cohort"]].copy()
adata.file.close()

for col in ["label", "condition", "cohort"]:
    vals = sorted(map(str, obs[col].unique()))
    print(f"obs['{col}'] ({len(vals)} unique):")
    for v in vals:
        print(f"  {v!r}")
    print()

missing = set(FOCUS) - set(obs["label"].astype(str))
assert not missing, f"focus labels not found: {missing}"

# Each donor has a single condition (one biopsy per donor), so grouping by it is safe.
assert (obs.groupby("individual_id", observed=True)["condition"].nunique() == 1).all()

focus = obs[obs["label"].astype(str).isin(FOCUS)].astype(str)
cells = focus.groupby(["label", "condition", "individual_id"]).size().rename("n_cells").reset_index()


def donor_table(min_cells: int) -> pd.DataFrame:
    kept = cells[cells["n_cells"] >= min_cells]
    t = kept.groupby(["label", "condition"]).size().unstack(fill_value=0)
    return t.reindex(index=FOCUS, columns=CONDITIONS, fill_value=0).rename_axis(index="label", columns=None)


pd.set_option("display.width", 200)
t20 = donor_table(20)
out.parent.mkdir(parents=True, exist_ok=True)
t20.to_csv(out)
print(f"Donors per label x condition with >=20 cells of that label (saved to {out}):")
print(t20.to_string())
print("\nDonors per label x condition with >=10 cells of that label:")
print(donor_table(10).to_string())
