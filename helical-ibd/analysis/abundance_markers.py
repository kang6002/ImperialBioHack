"""Cell-type abundance and marker genes for the 7 focus labels.

(1) Abundance: for every donor (all 343), the proportion of each focus label among that donor's
    myeloid + stromal cells (obs['category'] in {Myeloid, Mesenchymal}). Test CD_inflamed vs Healthy
    with a two-sided Mann-Whitney U on per-donor proportions. Report medians/means per condition,
    log2 ratio of mean proportions, rank-biserial correlation (positive = higher in CD_inflamed), p and BH q.
    Caveat: the atlas caps many labels at 5,742 cells, so these are within-atlas proportions, not true
    tissue proportions. The comparison between conditions is still informative.

(2) Markers: scanpy rank_genes_groups (Wilcoxon) on the 69k focus cells, each label vs the other
    six focus labels, after normalize_total(1e4) + log1p. Top N_MARKERS per label.

Usage: python analysis/abundance_markers.py [atlas.h5ad] [focus_69k.h5ad] [results_dir]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ATLAS = sys.argv[1] if len(sys.argv) > 1 else "data/IBDverse_TI_atlas_300k_cells.h5ad"
FOCUS_H5AD = sys.argv[2] if len(sys.argv) > 2 else "data/focus_69k.h5ad"
OUT = Path(sys.argv[3] if len(sys.argv) > 3 else "results")
FOCUS = ["Fibroblasts", "Macrophages CCL3/4+ CXCL9/10+", "Macrophages CD163-hi", "Macrophages CD163-lo",
         "Macrophages ITGA4+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
DENOM_CATEGORIES = ["Myeloid", "Mesenchymal"]
CONDITIONS = ["Healthy", "CD_uninflamed", "CD_inflamed"]
N_MARKERS = 100


def abundance() -> pd.DataFrame:
    a = sc.read_h5ad(ATLAS, backed="r")
    obs = a.obs[["individual_id", "condition", "category", "label"]].astype(str)
    a.file.close()
    donors = obs.drop_duplicates("individual_id").set_index("individual_id")["condition"]
    ms = obs[obs["category"].isin(DENOM_CATEGORIES)]
    denom = ms.groupby("individual_id").size().reindex(donors.index, fill_value=0)
    counts = (ms[ms["label"].isin(FOCUS)].groupby(["individual_id", "label"]).size()
              .unstack(fill_value=0).reindex(index=donors.index, columns=FOCUS, fill_value=0))
    zero = int((denom == 0).sum())
    print(f"{len(donors)} donors; {zero} have no myeloid/stromal cells (proportion undefined, excluded from tests)")
    prop = counts.div(denom.replace(0, np.nan), axis=0)
    prop.assign(condition=donors, n_myeloid_stromal=denom).to_csv(OUT / "abundance_per_donor.csv")

    rows = []
    for lab in FOCUS:
        p = prop[lab]
        g = {c: p[(donors == c) & p.notna()] for c in CONDITIONS}
        inf, hea = g["CD_inflamed"], g["Healthy"]
        u, pval = mannwhitneyu(inf, hea, alternative="two-sided")
        rbc = 2 * u / (len(inf) * len(hea)) - 1
        row = {"label": lab}
        for c in CONDITIONS:
            row[f"n_donors_{c}"] = len(g[c])
            row[f"median_prop_{c}"] = g[c].median()
            row[f"mean_prop_{c}"] = g[c].mean()
        row.update({"log2_ratio_mean_inflamed_vs_healthy": np.log2(inf.mean() / hea.mean()),
                    "rank_biserial_inflamed_vs_healthy": rbc, "mannwhitney_U": u, "pvalue": pval})
        rows.append(row)
    res = pd.DataFrame(rows)
    res["padj_bh"] = multipletests(res["pvalue"], method="fdr_bh")[1]
    return res


def markers() -> pd.DataFrame:
    ad = sc.read_h5ad(FOCUS_H5AD)
    ad.X = ad.X.astype(np.float32)
    sc.pp.filter_genes(ad, min_cells=int(0.01 * ad.n_obs))
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    sc.tl.rank_genes_groups(ad, groupby="label", groups=FOCUS, reference="rest",
                            method="wilcoxon", pts=True, tie_correct=True)
    out = []
    for lab in FOCUS:
        df = sc.get.rank_genes_groups_df(ad, group=lab).head(N_MARKERS)
        df.insert(0, "label", lab)
        df.insert(1, "rank", np.arange(1, len(df) + 1))
        out.append(df)
    m = pd.concat(out).rename(columns={"names": "gene", "logfoldchanges": "log2FC",
                                       "pvals": "pvalue", "pvals_adj": "padj",
                                       "pct_nz_group": "pct_in_label", "pct_nz_reference": "pct_in_other_focus"})
    return m


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)
    ab = abundance()
    ab.to_csv(OUT / "abundance.csv", index=False)
    print(ab[["label", "n_donors_Healthy", "n_donors_CD_inflamed", "median_prop_Healthy",
              "median_prop_CD_inflamed", "log2_ratio_mean_inflamed_vs_healthy",
              "rank_biserial_inflamed_vs_healthy", "pvalue", "padj_bh"]].round(4).to_string(index=False))
    mk = markers()
    mk.to_csv(OUT / "markers.csv", index=False)
    print("\nTop 10 markers per label:")
    for lab, d in mk.groupby("label", sort=False):
        print(f"  {lab}: {', '.join(d.gene.head(10))}")
