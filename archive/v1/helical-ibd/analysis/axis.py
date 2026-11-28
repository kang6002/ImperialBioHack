"""A2. Disease-axis scores from the Geneformer embedding, and per-donor gene association.

Per focus label:
  1. Donor centroids: mean embedding per donor (donors with >= MIN_CELLS cells of that label).
  2. Healthy centroid = mean of Healthy donor centroids; inflamed centroid = mean of CD_inflamed donor centroids
     (donor-weighted, so donors with many cells don't dominate). CD_uninflamed donors are NOT used to build the axis.
  3. Axis = inflamed - healthy. Each cell's score = (x - healthy) . axis / |axis|^2, so 0 = healthy centroid and
     1 = inflamed centroid. Scores are not clipped: cells beyond either centroid fall outside 0..1.
  4. Validation: leave-one-donor-out AUC (Healthy vs CD_inflamed donor-mean scores, each donor scored on an axis built
     without it), plus the CD_uninflamed median, which should sit between the two because those donors are held out.
  5. Gene association, per donor (no pseudoreplication): partial Spearman between the donor-mean axis score and the
     donor's pseudobulk log-CPM, adjusted for cohort, sex, age and log2(n_cells). All donors, plus a within-CD-only
     version (uninflamed + inflamed), which shows variation beyond the condition labels.

Outputs (results/):
  axis_validation.csv     per label: donors used, LOO AUC, median donor score per condition
  axis_donor_scores.csv   per donor x label: mean axis score, n_cells, condition
  axis_cell_scores.csv.gz per cell: axis score for its own label
  axis_gene_assoc.csv     per gene x label: rho, p, q (all donors) and rho_cd, p_cd (CD donors only), tier
  axis_scores_sct.csv     per gene (deliberately NOT named axis_scores.csv, so rank.py does not read it): ensembl_id, atlas_symbol, score, best_label, rho, q.
                          score = max over SCORE_LABELS (Fibroblasts, CD163-hi, CD163-lo; ITGA4+ is EXCLUDED because
                          its axis is compositional, i.e. monocyte-like cells; Kang's review 22:20) of the all-donor
                          rho where rho > 0 and q < 0.05 AND the
                          within-CD association also holds (rho_cd > 0, q_cd < 0.05), else 0. The within-CD condition
                          keeps genes that track the axis beyond the Healthy/CD label, which is the embedding's added
                          value over A1 DE. Without it, ~4.7k genes qualify; with it, ~2.5k.
                          The exploratory labels are excluded from `score`, matching the DE tiering.

Usage: python analysis/axis.py [--emb results/embeddings_gf12L.h5ad] [--counts data/focus_69k.h5ad] [--out results]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import rankdata, t as tdist
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from de import excluded  # noqa: E402  same technical-gene filter as A1

PRIMARY = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+"]
EXPLORATORY = ["Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
# labels allowed to contribute to the per-gene `score` (ITGA4+ still gets an axis + gene association, just not a score)
SCORE_LABELS = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo"]
MIN_CELLS = 10       # same donor threshold as A1
MIN_CPM, MIN_FRAC = 1.0, 0.2   # gene kept if CPM >= 1 in >= 20% of that label's donors
Q = 0.05


def donor_means(E, obs, cells):
    d = obs.loc[cells, "individual_id"].astype(str)
    n = d.value_counts()
    keep = n[n >= MIN_CELLS].index.sort_values()
    m = d.isin(keep).values
    idx = np.flatnonzero(cells)[m]
    codes = pd.Categorical(d.values[m], categories=keep).codes
    ind = sp.csr_matrix((np.ones(len(idx)), (codes, np.arange(len(idx)))), shape=(len(keep), len(idx)))
    cent = (ind @ E[idx]) / n.loc[keep].values[:, None]
    return keep, cent, n.loc[keep], idx, codes


def project(X, h, i):
    ax = i - h
    return (X - h) @ ax / (ax @ ax)


def partial_spearman(Y, x, C):
    """Spearman rho between each column of Y and x, partialling out covariates C (rank-based). Returns rho, p."""
    Yr = np.apply_along_axis(rankdata, 0, Y)
    xr = rankdata(x)
    C1 = np.column_stack([np.ones(len(x)), C]) if C.size else np.ones((len(x), 1))
    beta, *_ = np.linalg.lstsq(C1, np.column_stack([xr, Yr]), rcond=None)
    R = np.column_stack([xr, Yr]) - C1 @ beta
    rx, RY = R[:, 0], R[:, 1:]
    rho = (RY * rx[:, None]).sum(0) / np.sqrt((RY ** 2).sum(0) * (rx ** 2).sum() + 1e-300)
    dof = len(x) - 2 - (C1.shape[1] - 1)
    tstat = rho * np.sqrt(dof / np.clip(1 - rho ** 2, 1e-12, None))
    return rho, 2 * tdist.sf(np.abs(tstat), dof)


def covariates(meta, include_cohort=True):
    cols = [(meta["sex"] == "male").astype(float).values, meta["age_binned_10"].astype(float).values,
            np.log2(meta["n_cells"].astype(float).values)]
    if include_cohort and meta["cohort"].nunique() > 1:
        cols.append((meta["cohort"] == "Replication").astype(float).values)
    return np.column_stack(cols)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb", default="results/embeddings_gf12L.h5ad")
    ap.add_argument("--counts", default="data/focus_69k.h5ad")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    out = Path(a.out)

    emb = sc.read_h5ad(a.emb)
    cnt = sc.read_h5ad(a.counts)
    assert (emb.obs_names == cnt.obs_names).all(), "embedding and counts cells differ"
    E = np.asarray(emb.X, dtype=np.float64)
    obs = cnt.obs.astype({c: str for c in ["individual_id", "label", "condition", "cohort", "sex"]})
    keep_genes = ~cnt.var_names.isin([g for g in cnt.var_names if excluded(g)])
    X = cnt.X[:, keep_genes].tocsr()
    ens = cnt.var["gene_ids"].astype(str).values[keep_genes]
    sym = cnt.var_names.values[keep_genes]
    print(f"{emb.n_obs} cells, embedding dim {E.shape[1]}, {keep_genes.sum()} genes after technical filter")

    cell_score = np.full(len(obs), np.nan)
    val_rows, donor_rows, assoc = [], [], []
    for lab in PRIMARY + EXPLORATORY:
        tier = "primary" if lab in PRIMARY else "exploratory"
        cells = (obs["label"] == lab).values
        donors, cent, ncell, idx, codes = donor_means(E, obs, cells)
        meta = obs.drop_duplicates("individual_id").set_index("individual_id").loc[donors].copy()
        meta["n_cells"] = ncell.values
        cond = meta["condition"].values
        H, I = cond == "Healthy", cond == "CD_inflamed"
        h, i = cent[H].mean(0), cent[I].mean(0)

        # all cells of this label (incl. donors under MIN_CELLS) get a score on the full-data axis
        cell_score[cells] = project(E[cells], h, i)
        dscore = project(cent, h, i)  # donor-centroid projection == mean of its cells' scores (linear)

        # leave-one-donor-out: rebuild the axis without donor k, then score donor k
        loo = np.empty(len(donors))
        sH, sI, nH, nI = cent[H].sum(0), cent[I].sum(0), H.sum(), I.sum()
        for k in range(len(donors)):
            hk = (sH - cent[k]) / (nH - 1) if H[k] else h
            ik = (sI - cent[k]) / (nI - 1) if I[k] else i
            loo[k] = project(cent[k], hk, ik)
        hi = H | I
        auc = roc_auc_score(I[hi].astype(int), loo[hi]) if H.sum() and I.sum() else np.nan
        val_rows.append({"label": lab, "tier": tier, "n_donors_Healthy": int(H.sum()),
                         "n_donors_CD_uninflamed": int((cond == "CD_uninflamed").sum()),
                         "n_donors_CD_inflamed": int(I.sum()), "loo_auc_inflamed_vs_healthy": auc,
                         **{f"median_score_{c}": float(np.median(loo[cond == c])) if (cond == c).any() else np.nan
                            for c in ["Healthy", "CD_uninflamed", "CD_inflamed"]},
                         "axis_norm": float(np.linalg.norm(i - h))})
        print(f"  {lab:<32} donors H/U/I {H.sum()}/{(cond=='CD_uninflamed').sum()}/{I.sum()}  "
              f"LOO AUC {auc:.3f}  median LOO score H {val_rows[-1]['median_score_Healthy']:.2f} "
              f"U {val_rows[-1]['median_score_CD_uninflamed']:.2f} I {val_rows[-1]['median_score_CD_inflamed']:.2f}")
        donor_rows.append(pd.DataFrame({"individual_id": donors, "label": lab, "condition": cond, "cohort": meta["cohort"].values,
                                        "n_cells": ncell.values, "axis_score": dscore, "axis_score_loo": loo}))

        # per-donor pseudobulk log-CPM for the same donors
        ind = sp.csr_matrix((np.ones(len(idx)), (codes, np.arange(len(idx)))), shape=(len(donors), len(idx)))
        pb = np.asarray((ind @ X[idx]).todense(), dtype=np.float64)
        cpm = pb / pb.sum(1, keepdims=True) * 1e6
        g = (cpm >= MIN_CPM).mean(0) >= MIN_FRAC
        Y = np.log1p(cpm[:, g])
        rho, p = partial_spearman(Y, dscore, covariates(meta))
        cd = cond != "Healthy"
        rho_cd, p_cd = partial_spearman(Y[cd], dscore[cd], covariates(meta[cd]))
        df = pd.DataFrame({"ensembl_id": ens[g], "atlas_symbol": sym[g], "label": lab, "tier": tier,
                           "n_donors": len(donors), "rho": rho, "p": p, "rho_cd": rho_cd, "p_cd": p_cd})
        df["q"] = multipletests(df.p, method="fdr_bh")[1]
        df["q_cd"] = multipletests(df.p_cd, method="fdr_bh")[1]
        assoc.append(df)
        print(f"    {g.sum()} genes; q<0.05 up {((df.q < Q) & (df.rho > 0)).sum()}, down {((df.q < Q) & (df.rho < 0)).sum()}; "
              f"within-CD q<0.05 {(df.q_cd < Q).sum()}")

    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(val_rows).to_csv(out / "axis_validation.csv", index=False)
    pd.concat(donor_rows).to_csv(out / "axis_donor_scores.csv", index=False)
    pd.DataFrame({"cell_id": obs.index, "individual_id": obs["individual_id"].values, "label": obs["label"].values,
                  "condition": obs["condition"].values, "axis_score": cell_score}).to_csv(
        out / "axis_cell_scores.csv.gz", index=False, compression="gzip")
    A = pd.concat(assoc)
    A.to_csv(out / "axis_gene_assoc.csv", index=False)

    P = A[A.label.isin(SCORE_LABELS) & (A.rho > 0) & (A.q < Q) & (A.rho_cd > 0) & (A.q_cd < Q)].sort_values("rho", ascending=False).drop_duplicates("ensembl_id")
    allg = A.drop_duplicates("ensembl_id")[["ensembl_id", "atlas_symbol"]].set_index("ensembl_id")
    S = allg.join(P.set_index("ensembl_id")[["label", "rho", "q"]].rename(columns={"label": "best_label"}))
    S["score"] = S["rho"].clip(0, 1).fillna(0.0)
    S = S.reset_index()[["ensembl_id", "atlas_symbol", "score", "best_label", "rho", "q"]].sort_values("score", ascending=False)
    S.to_csv(out / "axis_scores_sct.csv", index=False)
    print(f"\naxis_scores_sct.csv: {len(S)} genes, {(S.score > 0).sum()} with score > 0. Top 20:")
    print(S.head(20).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
