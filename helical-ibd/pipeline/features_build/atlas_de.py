"""features/atlas_de.csv: per-gene differential expression features (owner: Ed's Claude; BUILD_PLAN HHYH-5).

Ported from the archived, cohort-fixed pseudobulk DESeq2 results (archive/v1/helical-ibd/results/de/, Hannah's de.py; donor-level, ~cohort+sex+age
(+log n_cells except ITGA4+)). Continuous features only, never thresholded (BUILD_PLAN §3). Per focus label x contrast:
  lfc_<label>_<contrast>   log2 fold change (clipped to +-6)
  z_<label>_<contrast>     Wald z = log2FC / lfcSE (signed strength of evidence; clipped to +-10)
  rep_<label>              1 if replicated (same sign, p<0.1 in both cohorts) for inflamed vs healthy, else 0
  tested_<label>           1 if the gene was tested in that label (else the label's columns are 0)
plus label-agnostic summaries over the 4 primary labels: de_max_z_ivh, de_max_z_ivu, de_max_z_uvh, de_n_rep.
Contrasts: ivh = inflamed vs healthy, ivu = inflamed vs uninflamed ("flare"), uvh = uninflamed vs healthy ("trait"; underpowered, possibly
treatment-confounded). Exploratory labels (CXCL9/10+ macrophages, the two monocyte/neutrophil-like labels) are included as separate columns.
No evidence-derived columns (circularity rule). Rows = every gene in features/universe.csv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
DE = ROOT / "archive/v1/helical-ibd/results/de"
OUT = ROOT / "helical-ibd/features/atlas_de.csv"
LABELS = {"fib": ("Fibroblasts", DE), "mac_cd163hi": ("Macrophages_CD163_hi", DE), "mac_cd163lo": ("Macrophages_CD163_lo", DE),
          "mac_itga4": ("Macrophages_ITGA4", DE), "mac_cxcl910": ("Macrophages_CCL3_4_CXCL9_10", DE / "exploratory"),
          "mono_s100a89": ("Monocytes_S100A8_9", DE / "exploratory"), "mono_sod2": ("Monocytes_SOD2", DE / "exploratory")}
PRIMARY = ["fib", "mac_cd163hi", "mac_cd163lo", "mac_itga4"]
CONTRASTS = {"ivh": "inflamed_vs_healthy", "ivu": "inflamed_vs_uninflamed", "uvh": "uninflamed_vs_healthy"}


def main():
    uni = pd.read_csv(ROOT / "helical-ibd/features/universe.csv", usecols=["ensembl_id"]).ensembl_id
    out = pd.DataFrame(index=pd.Index(uni, name="ensembl_id"))
    for key, (fname, d) in LABELS.items():
        for c, cname in CONTRASTS.items():
            f = d / f"de_{fname}_{cname}.csv"
            t = pd.read_csv(f).drop_duplicates("ensembl_id").set_index("ensembl_id")
            out[f"lfc_{key}_{c}"] = t.log2FC.clip(-6, 6).reindex(out.index)
            out[f"z_{key}_{c}"] = (t.log2FC / t.lfcSE).clip(-10, 10).reindex(out.index)
            if c == "ivh":
                out[f"tested_{key}"] = out.index.isin(t.index).astype(int)
                out[f"rep_{key}"] = t.replicated.fillna(False).astype(bool).astype(int).reindex(out.index)
    out = out.fillna(0.0)
    out["de_max_z_ivh"] = out[[f"z_{k}_ivh" for k in PRIMARY]].max(axis=1)
    out["de_max_z_ivu"] = out[[f"z_{k}_ivu" for k in PRIMARY]].max(axis=1)
    out["de_max_z_uvh"] = out[[f"z_{k}_uvh" for k in PRIMARY]].max(axis=1)
    out["de_n_rep"] = out[[f"rep_{k}" for k in PRIMARY]].sum(axis=1)
    out.reset_index().to_csv(OUT, index=False, float_format="%.5g")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(out)} genes x {out.shape[1]} features; tested in >=1 primary label: "
          f"{int(out[[f'tested_{k}' for k in PRIMARY]].max(axis=1).sum())}")


if __name__ == "__main__":
    main()
