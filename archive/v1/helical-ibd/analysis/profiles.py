"""Per (label x condition) expression profiles for all 57 atlas labels, computed in one chunked pass.

For every group g = (label, condition): pseudobulk CPM  = 1e6 * sum(counts) / sum(library sizes)
                                         detection pct  = fraction of cells with count > 0
Cached to data/label_profiles.npz (gitignored; ~60 MB). Used by data_only_rank.py (specificity vs all 57 labels,
ambient-suspect flag) and ko_candidates.py (expression bins in CD_inflamed cells).

Capped labels (5,742 cells) don't bias these: CPM and detection are within-group quantities.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

CHUNK = 2_000


def _u(x) -> np.ndarray:
    """Plain numpy unicode array (pandas 3 strings otherwise save as object arrays, which need pickle to load)."""
    return np.array([str(v) for v in x], dtype="U")


def build(atlas: str, cache: str) -> None:
    a = ad.read_h5ad(atlas, backed="r")
    obs = a.obs[["label", "category", "condition"]].astype(str)
    groups = (obs["label"] + "||" + obs["condition"]).values
    gnames = np.array(sorted(set(groups)))
    gidx = pd.Index(gnames).get_indexer(groups)
    G, n = len(gnames), a.n_vars
    sums = np.zeros((G, n)); det = np.zeros((G, n)); lib = np.zeros(G); ncell = np.zeros(G)
    for s in range(0, a.n_obs, CHUNK):
        e = min(s + CHUNK, a.n_obs)
        X = a.X[s:e]
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
        gi = gidx[s:e]
        ind = sp.csr_matrix((np.ones(e - s), (gi, np.arange(e - s))), shape=(G, e - s))
        sums += np.asarray((ind @ X).todense())
        det += np.asarray((ind @ (X > 0).astype(np.float32)).todense())
        lib += np.bincount(gi, weights=np.asarray(X.sum(1)).ravel(), minlength=G)
        ncell += np.bincount(gi, minlength=G)
        print(f"  profiles: {e}/{a.n_obs} cells", flush=True)
    cat = obs.drop_duplicates("label").set_index("label")["category"]
    np.savez_compressed(cache, sums=sums.astype(np.float32), det=det.astype(np.float32), lib=lib, ncell=ncell,
                        groups=_u(gnames), ensembl=_u(a.var["gene_ids"]), symbol=_u(a.var_names),
                        cat_label=_u(cat.index), cat_name=_u(cat.values))
    a.file.close()


def load(atlas: str = "data/IBDverse_TI_atlas_300k_cells.h5ad", cache: str = "data/label_profiles.npz"):
    """Returns a dict of DataFrames (genes x groups, index = ensembl_id) plus metadata.
    Aggregate over conditions with `agg(prof, labels, conditions)`."""
    if not Path(cache).exists():
        print(f"building {cache} from {atlas} (one pass over 300k cells)...")
        build(atlas, cache)
    z = np.load(cache, allow_pickle=False)
    groups = pd.MultiIndex.from_tuples([tuple(g.split("||")) for g in z["groups"]], names=["label", "condition"])
    ens = pd.Index(z["ensembl"], name="ensembl_id")
    return {"sums": pd.DataFrame(z["sums"].T, index=ens, columns=groups),
            "det": pd.DataFrame(z["det"].T, index=ens, columns=groups),
            "lib": pd.Series(z["lib"], index=groups), "ncell": pd.Series(z["ncell"], index=groups),
            "symbol": pd.Series(z["symbol"], index=ens),
            "category": pd.Series(z["cat_name"], index=z["cat_label"])}


def agg(prof, conditions=None):
    """Collapse to genes x label: CPM and detection fraction, over the given conditions (default: all)."""
    cols = prof["sums"].columns
    keep = cols if conditions is None else cols[cols.get_level_values("condition").isin(conditions)]
    s = prof["sums"][keep].T.groupby(level="label").sum().T
    d = prof["det"][keep].T.groupby(level="label").sum().T
    lib = prof["lib"][keep].groupby(level="label").sum()
    n = prof["ncell"][keep].groupby(level="label").sum()
    return s.div(lib, axis=1) * 1e6, d.div(n, axis=1), n
