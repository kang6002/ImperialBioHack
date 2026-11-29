"""S4 learner (owner: Kang). PU-bagged L2 logistic regression, gene-family-grouped CV, out-of-fold scores for EVERY gene.

- Positives: trainable labels (labels ∩ trainable buckets), sample weight = label weight (graded or equal).
- Unlabelled: every other trainable-bucket gene. Not negatives: each bag samples `unlabelled_per_positive` × n_pos of them
  as pseudo-negatives (PU bagging, Mordelet & Vert 2014); scores are averaged over bags.
- CV: genes are grouped by gene family (PANTHER family, HGNC group fallback) and whole families are held out together
  (StratifiedGroupKFold), so paralogs (e.g. two subunits of one cytokine) never sit on both sides of a split.
  Every gene, labelled or not, in every scored bucket, is scored by the fold model that did NOT train on its family.
- Geneformer embedding similarity (FM-1/A2) is computed INSIDE each fold from that fold's training positives only:
  cosine similarity to the positive centroid and mean similarity to the k nearest positives (self excluded).
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold

warnings.filterwarnings("ignore", category=UserWarning)


def family_groups(ids: pd.Index, panther: pd.DataFrame, hgnc: pd.DataFrame) -> pd.Series:
    """Group key per gene: PANTHER family, else first HGNC gene group, else the gene itself."""
    fam = panther.set_index("ensembl_id").family.reindex(ids)
    hg = hgnc.set_index("ensembl_gene_id").gene_group.reindex(ids).str.split("|").str[0]
    g = fam.fillna("HGNC:" + hg.fillna("")).where(fam.notna() | hg.notna(), "GENE:" + ids.to_series(index=ids))
    return g


def embedding_similarity(E: np.ndarray, has: np.ndarray, pos_rows: np.ndarray, k: int) -> np.ndarray:
    """In-fold similarity features from training positives only. E rows are L2-normalised; rows without an
    embedding get 0. Returns [n, 2] = (cosine to positive centroid, mean cosine to k nearest positives, self excluded)."""
    P = pos_rows[has[pos_rows]]
    out = np.zeros((len(E), 2))
    if len(P) == 0:
        return out
    c = E[P].mean(0); c /= np.linalg.norm(c) + 1e-12
    out[:, 0] = E @ c
    S = E @ E[P].T                                   # n x |P|
    S[P, np.arange(len(P))] = -np.inf                # a positive never counts itself
    kk = min(k, max(1, len(P) - 1))
    top = -np.sort(-S, axis=1)[:, :kk]
    top[~np.isfinite(top)] = 0
    out[:, 1] = top.mean(1)
    out[~has] = 0
    return out


def _fit_bags(Xtr, ytr, wtr, n_bags, ratio, C, rng):
    pos = np.where(ytr == 1)[0]; unl = np.where(ytr == 0)[0]
    n_u = min(len(unl), ratio * len(pos))
    mu = Xtr.mean(0); sd = Xtr.std(0); sd[sd == 0] = 1
    Z = (Xtr - mu) / sd
    coefs, models = [], []
    for _ in range(n_bags):
        u = rng.choice(unl, n_u, replace=False)
        rows = np.concatenate([pos, u])
        sw = np.where(ytr[rows] == 1, wtr[rows] * n_u / wtr[pos].sum(), 1.0)
        m = LogisticRegression(C=C, max_iter=2000).fit(Z[rows], ytr[rows], sample_weight=sw)
        models.append(m); coefs.append(m.coef_[0])
    return mu, sd, models, np.mean(coefs, 0)


def choose_C(Xf, yv, wv, gv, trn, grid, ratio, rng, seed, n_inner=3, inner_bags=10):
    """Nested selection: inner family-grouped CV on the outer TRAINING genes only; pick C by mean inner average precision."""
    from sklearn.metrics import average_precision_score
    idx = np.where(trn)[0]
    skf = StratifiedGroupKFold(n_splits=n_inner, shuffle=True, random_state=seed + 1000)
    res = {c: [] for c in grid}
    for itr, ite in skf.split(Xf[idx], yv[idx], gv[idx]):
        a, b = idx[itr], idx[ite]
        if yv[b].sum() == 0:
            continue
        for c in grid:
            mu, sd, models, _ = _fit_bags(Xf[a], yv[a], wv[a], inner_bags, ratio, c, rng)
            p = np.mean([m.predict_proba((Xf[b] - mu) / sd)[:, 1] for m in models], 0)
            res[c].append(average_precision_score(yv[b], p))
    return max(grid, key=lambda c: np.mean(res[c]) if res[c] else -1)


def oof_scores(X: pd.DataFrame, y: pd.Series, w: pd.Series, train_mask: pd.Series, groups: pd.Series, *,
               emb: pd.DataFrame | None = None, n_folds=5, n_bags=50, ratio=10, C=0.3, k=5, seed=0,
               C_grid=(0.003, 0.01, 0.03, 0.1), chosen_C: list | None = None):
    """Out-of-fold score for every row of X. Returns (scores Series, mean standardised coef Series)."""
    ids = X.index
    Xv = X.fillna(0).values.astype(float)
    yv = y.reindex(ids).fillna(0).astype(int).values
    wv = w.reindex(ids).fillna(1.0).values.astype(float)
    tr = train_mask.reindex(ids).fillna(False).values.astype(bool)
    gv = groups.reindex(ids).values
    if emb is not None:
        E = emb.reindex(ids).fillna(0).values.astype(float)
        has = np.linalg.norm(E, axis=1) > 0
        E[has] /= np.linalg.norm(E[has], axis=1, keepdims=True)
    rng = np.random.default_rng(seed)
    # fold assignment over ALL scored genes, grouped by family, stratified on the label
    skf = StratifiedGroupKFold(n_splits=n_folds, shuffle=True, random_state=seed)
    fold = np.zeros(len(ids), int)
    for f, (_, te) in enumerate(skf.split(Xv, yv, gv)):
        fold[te] = f
    scores = np.zeros(len(ids)); coefs = []
    names = list(X.columns) + (["gf_emb_sim_centroid", "gf_emb_sim_knn"] if emb is not None else [])
    for f in range(n_folds):
        trn = tr & (fold != f); te = fold == f
        Xf = Xv
        if emb is not None:
            Xf = np.hstack([Xv, embedding_similarity(E, has, np.where(trn & (yv == 1))[0], k)])
        Cf = choose_C(Xf, yv, wv, gv, trn, list(C_grid), ratio, rng, seed) if C == "auto" else C
        if chosen_C is not None:
            chosen_C.append(Cf)
        mu, sd, models, coef = _fit_bags(Xf[trn], yv[trn], wv[trn], n_bags, ratio, Cf, rng)
        Zte = (Xf[te] - mu) / sd
        scores[te] = np.mean([m.predict_proba(Zte)[:, 1] for m in models], 0)
        coefs.append(coef)
    return pd.Series(scores, index=ids, name="score"), pd.Series(np.mean(coefs, 0), index=names, name="coef")


def full_fit_scores(X: pd.DataFrame, y: pd.Series, w: pd.Series, train_mask: pd.Series, *, emb: pd.DataFrame | None = None,
                    n_bags=50, ratio=10, C=0.01, k=5, seed=0) -> pd.Series:
    """Deployment-style score: ONE model fit on all trainable labels, applied to every row (labels are scored in-sample).
    Used only for the gate's full-fit vs out-of-fold comparison; the embedding kNN similarity still excludes the gene itself."""
    ids = X.index
    Xv = X.fillna(0).values.astype(float)
    yv = y.reindex(ids).fillna(0).astype(int).values
    wv = w.reindex(ids).fillna(1.0).values.astype(float)
    tr = train_mask.reindex(ids).fillna(False).values.astype(bool)
    if emb is not None:
        E = emb.reindex(ids).fillna(0).values.astype(float)
        has = np.linalg.norm(E, axis=1) > 0
        E[has] /= np.linalg.norm(E[has], axis=1, keepdims=True)
        Xv = np.hstack([Xv, embedding_similarity(E, has, np.where(tr & (yv == 1))[0], k)])
    mu, sd, models, _ = _fit_bags(Xv[tr], yv[tr], wv[tr], n_bags, ratio, C, np.random.default_rng(seed))
    Z = (Xv - mu) / sd
    return pd.Series(np.mean([m.predict_proba(Z)[:, 1] for m in models], 0), index=ids, name="score")


def metrics(scores: pd.Series, y: pd.Series, tier: pd.Series, pool: pd.Index, top_k=100) -> dict:
    """recall@k of positives in the pool; importance-weighted recall (approved 3x, ph3 2x, ph2 1x; J5); AUPRC."""
    from sklearn.metrics import average_precision_score
    s = scores.reindex(pool).fillna(-np.inf)
    yy = y.reindex(pool).fillna(0).astype(int)
    imp = tier.reindex(pool).map({1: 3.0, 2: 2.0, 3: 1.0}).fillna(0.0)
    top = s.sort_values(ascending=False).index[:top_k]
    hit = yy.index.isin(top)
    return {"recall_at_k": float(yy[hit].sum() / max(1, yy.sum())),
            "hits_at_k": int(yy[hit].sum()),
            "imp_recall_at_k": float(imp[hit].sum() / max(1e-9, imp.sum())),
            "auprc": float(average_precision_score(yy, s.replace(-np.inf, s[np.isfinite(s)].min() - 1))),
            "n_pos": int(yy.sum()), "n_pool": int(len(pool))}
