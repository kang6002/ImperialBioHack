"""Readout sanity check for the A4 knockout screen (Fibroblasts): can ANY perturbation move cells along the disease axis?

The single-gene pilot (ko_pilot.py) showed shifts of ~1% of the axis with no separation of positive vs negative controls.
This asks whether the readout itself is sensitive, using three strong multi-gene perturbations on the same 500-cell panel:
  up50      zero the 50 genes most UP in inflamed vs healthy fibroblasts (A1 DE: padj < 0.05, log2FC > 0, replicated,
            ranked by padj; must be detected in >= 20% of panel cells)          -> expect a shift TOWARD healthy (shift > 0)
  down50    zero the 50 most DOWN genes (same rules, log2FC < 0)                  -> expect a shift TOWARD inflamed (shift < 0)
  random50  zero 50 random genes, each matched to an up50 gene on log CPM in CD_inflamed fibroblasts
            (the generic effect of deleting 50 expressed genes)                    -> expect ~0, the null for up50/down50
plus the 500 unperturbed anchors.

Readouts: (1) the fibroblast disease axis (as in axis.py / ko_pilot.py), shift = anchor - perturbed;
          (2) the change in cosine distance to the healthy fibroblast centroid, in the full 512-D embedding (> 0 = closer to healthy).

  build    -> data/ko_sanity_fibroblasts.h5ad, results/ko_sanity_genesets.csv
  analyze  --npy <embedding> -> results/ko_sanity_fibroblasts_scores.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
LABEL, COND, N_SET, MIN_PANEL_FRAC, SEED = "Fibroblasts", "CD_inflamed", 50, 0.20, 0
OUT = "data/ko_sanity_fibroblasts.h5ad"


def build(a):
    import profiles
    full = ad.read_h5ad(a.counts)
    panel = pd.read_csv(a.panel).cell_id.values
    P = full[panel].copy()
    P.X = sp.csr_matrix(P.X)
    ens = P.var["gene_ids"].astype(str).values
    frac = pd.Series(np.asarray((P.X > 0).mean(0)).ravel(), index=ens)
    de = pd.read_csv(a.de)
    de = de[de.ensembl_id.map(frac).fillna(0) >= MIN_PANEL_FRAC]
    rep = de.replicated.fillna(False).astype(bool) & (de.padj < 0.05)
    up = de[rep & (de.log2FC > 0)].sort_values("padj").head(N_SET)
    down = de[rep & (de.log2FC < 0)].sort_values("padj").head(N_SET)
    cpm, _, _ = profiles.agg(profiles.load(), [COND])
    lc = np.log10(cpm[LABEL] + 0.01)
    universe = pd.read_csv(a.data_rank).ensembl_id
    pool = lc.reindex(universe).dropna()
    pool = pool[~pool.index.isin(set(up.ensembl_id) | set(down.ensembl_id)) & (pool.index.map(frac).fillna(0) >= MIN_PANEL_FRAC)]
    rng = np.random.default_rng(SEED)
    rand = []
    for g in up.ensembl_id:  # nearest-neighbour expression match, without replacement
        c = (pool.drop(rand) - lc[g]).abs().nsmallest(5).index
        rand.append(rng.choice(c))
    sym = pd.Series(P.var_names.values, index=ens)
    sets = {"up50": list(up.ensembl_id), "down50": list(down.ensembl_id), "random50": rand}
    rows = [{"set": k, "ensembl_id": e, "symbol": sym[e], "log10_cpm_inflamed_fibro": round(float(lc[e]), 3),
             "panel_frac_expr": round(float(frac[e]), 3)} for k, v in sets.items() for e in v]
    S = pd.DataFrame(rows)
    S.to_csv("results/ko_sanity_genesets.csv", index=False)
    print(S.groupby("set")[["log10_cpm_inflamed_fibro", "panel_frac_expr"]].median().round(3).to_string())
    print("up50:", ", ".join(S[S.set == "up50"].symbol.head(20)), "...")
    print("down50:", ", ".join(S[S.set == "down50"].symbol.head(20)), "...")

    col = {e: i for i, e in enumerate(ens)}
    blocks = [P.X]
    obs = [pd.DataFrame({"perturbation": "unperturbed", "source_cell_id": panel})]
    for k, v in sets.items():
        Xk = P.X.tolil()
        Xk[:, [col[e] for e in v]] = 0
        blocks.append(Xk.tocsr())
        obs.append(pd.DataFrame({"perturbation": k, "source_cell_id": panel}))
    O = pd.concat(obs, ignore_index=True)
    meta = P.obs.loc[O.source_cell_id, ["label", "condition", "individual_id", "cohort", "sex"]].astype(str).reset_index(drop=True)
    O = pd.concat([O, meta], axis=1)
    O.index = [f"{c}__{p}" for c, p in zip(O.source_cell_id, O.perturbation)]
    K = ad.AnnData(X=sp.vstack(blocks).tocsr().astype(np.int32), obs=O, var=P.var.copy())
    for k, v in sets.items():  # exactly the set is zeroed, nothing else changed
        m = (O.perturbation == k).values
        d = (K.X[m] - P.X).tocsr()
        assert set(d.indices) <= {col[e] for e in v} and K.X[m][:, [col[e] for e in v]].nnz == 0
    K.write_h5ad(OUT, compression="gzip")
    print(f"wrote {OUT}: {K.n_obs} cells ({len(panel)} anchors + 3 x {len(panel)} perturbed)")


def analyze(a):
    from axis import donor_means, project
    K = ad.read_h5ad(OUT, backed="r")
    O = K.obs.copy()
    E = np.load(a.npy, allow_pickle=False).astype(np.float64)
    assert E.shape[0] == len(O)
    ref = ad.read_h5ad(a.emb)
    R = np.asarray(ref.X, dtype=np.float64)
    pos = pd.Series(np.arange(ref.n_obs), index=ref.obs_names)
    anc = np.flatnonzero((O.perturbation == "unperturbed").values)
    r = np.array([np.corrcoef(x, y)[0, 1] for x, y in zip(E[anc], R[pos[O.source_cell_id.values[anc]].values])])
    print(f"ANCHORS: per-cell r median {np.median(r):.6f}, min {r.min():.6f}")
    if np.median(r) < 0.99:
        print("STOP: anchors don't match")
        sys.exit(2)
    obs = ref.obs.astype({c: str for c in ["individual_id", "label", "condition"]})
    donors, cent, *_ = donor_means(R, obs, (obs["label"] == LABEL).values)
    cond = obs.drop_duplicates("individual_id").set_index("individual_id").loc[donors, "condition"].values
    h, i = cent[cond == "Healthy"].mean(0), cent[cond == "CD_inflamed"].mean(0)
    s = project(E, h, i)
    cosd = 1 - (E @ h) / (np.linalg.norm(E, axis=1) * np.linalg.norm(h))
    idx = pd.Series(anc, index=O.source_cell_id.values[anc])
    rows = []
    from scipy.stats import wilcoxon
    for k in ["up50", "down50", "random50"]:
        m = np.flatnonzero((O.perturbation == k).values)
        b = idx[O.source_cell_id.values[m]].values
        sh, dc = s[b] - s[m], cosd[b] - cosd[m]
        rows.append({"perturbation": k, "n": len(m), "mean_axis_shift": sh.mean(), "median_axis_shift": np.median(sh),
                     "frac_toward_healthy": (sh > 0).mean(), "wilcoxon_p_axis": wilcoxon(sh).pvalue,
                     "mean_cosdist_to_healthy_decrease": dc.mean(), "wilcoxon_p_cos": wilcoxon(dc).pvalue,
                     "mean_embedding_change_L2": np.linalg.norm(E[m] - E[b], axis=1).mean()})
    T = pd.DataFrame(rows).set_index("perturbation")
    T.to_csv("results/ko_sanity_fibroblasts_scores.csv")
    print(f"scale: axis healthy->inflamed = 1.0; anchor scores SD {s[anc].std():.3f}; "
          f"cell-to-cell L2 between anchors (median) {np.median(np.linalg.norm(E[anc] - E[np.roll(anc, 1)], axis=1)):.3f}")
    print(T.to_string(float_format=lambda x: f"{x:.4g}"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["build", "analyze"])
    ap.add_argument("--counts", default="data/focus_69k.h5ad")
    ap.add_argument("--panel", default="results/ko_panel_fibroblasts.csv")
    ap.add_argument("--de", default="results/de/de_Fibroblasts_inflamed_vs_healthy.csv")
    ap.add_argument("--data-rank", default="results/data_only_rank.csv")
    ap.add_argument("--emb", default="results/embeddings_gf12L.h5ad")
    ap.add_argument("--npy")
    a = ap.parse_args()
    build(a) if a.step == "build" else analyze(a)
