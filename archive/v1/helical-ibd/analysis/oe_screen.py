"""Per-gene OVEREXPRESSION screen, healthy Fibroblasts (A4, gain direction). Gated by oe_check.py (PASS, 29 Nov ~03:20).

Question per gene: forced to the top of a HEALTHY fibroblast's rank list ON ITS OWN, does it push the cell toward the
inflamed state on the A2 fibroblast disease axis more than expression-matched random genes do?

  Panel     200 healthy fibroblasts: a seeded subset of the 500-cell oe_check panel (results/oe_panel_fibroblasts_healthy.csv)
            -> results/oe_screen_panel.csv
  Genes     candidates  the data-only top N_CAND (results/data_only_rank.csv; atlas + model ONLY, no literature genes)
            neg_control N_NEG random genes from the data-only universe, matched to the candidates' log mean CPM in the panel
                        (decile-stratified), excluding: candidates, any fibroblast DE gene (padj < 0.05), genes ambient-suspect in
                        Fibroblasts, technical genes. Seed fixed.
  Arms      anchor (unperturbed, 200 cells), one arm per gene (200 cells each),
            plus two reference arms: set_up50 / set_down50 from oe_check (all 50 genes at once) for scale.
  Perturb   gene count = 100 x the cell's maximum count (verified: the gene is the unique top value in every cell).
  analyze   anchor check (stop if median r < 0.99) -> axis shift toward INFLAMED per cell (perturbed - anchor) ->
            per gene: mean / median shift, SE, frac of cells whose embedding changed (0 => invisible to the model),
            z vs the negative-control distribution, empirical p (one-sided, vs negative controls), BH q;
            plus the fibroblast DE log2FC, to show how much of the signal is just DE (circularity).

Usage: python analysis/oe_screen.py build | analyze --npy <embedding.npy>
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
LABEL, N_CELLS, N_CAND, N_NEG, FOLD, SEED = "Fibroblasts", 200, 200, 150, 100, 0
OUT = "data/oe_screen_fibroblasts.h5ad"


def overexpress(X: sp.csr_matrix, cols: list[int], cmax: np.ndarray) -> sp.csr_matrix:
    """Return a copy of X with each column in `cols` set to FOLD * row max (row-wise), via a sparse delta (exact)."""
    n = X.shape[0]
    cur = X[:, cols].toarray()
    target = (FOLD * cmax)[:, None].astype(np.int64) * np.ones((1, len(cols)), dtype=np.int64)
    rows = np.repeat(np.arange(n), len(cols))
    cc = np.tile(np.asarray(cols), n)
    D = sp.csr_matrix(((target - cur).ravel(), (rows, cc)), shape=X.shape)
    Y = (X + D).tocsr()
    Y.eliminate_zeros()
    return Y


def build(a):
    from de import excluded
    rng = np.random.default_rng(SEED)
    full = ad.read_h5ad(a.counts)
    p500 = pd.read_csv(a.oe_panel).cell_id.values
    panel = np.sort(rng.choice(p500, N_CELLS, replace=False))
    P = full[panel].copy()
    del full
    assert (P.obs["label"].astype(str) == LABEL).all() and (P.obs["condition"].astype(str) == "Healthy").all()
    P.X = sp.csr_matrix(P.X).astype(np.int64)
    pd.DataFrame({"cell_id": panel, "individual_id": P.obs["individual_id"].astype(str).values}).to_csv("results/oe_screen_panel.csv", index=False)
    print(f"panel: {N_CELLS} healthy fibroblasts from {P.obs['individual_id'].nunique()} donors (subset of the oe_check panel)")

    ens = P.var["gene_ids"].astype(str).values
    col = {e: i for i, e in enumerate(ens)}
    sym = pd.Series(P.var_names.values, index=ens)
    lib = np.asarray(P.X.sum(1)).ravel()
    lc = pd.Series(np.log10(np.asarray(P.X.multiply(1 / lib[:, None]).mean(0)).ravel() * 1e6 + 0.01), index=ens)
    frac = pd.Series(np.asarray((P.X > 0).mean(0)).ravel(), index=ens)

    d = pd.read_csv(a.data_rank)
    cand = d.sort_values("data_rank").head(N_CAND)
    de = pd.read_csv(a.de).set_index("ensembl_id")
    sig = set(de.index[de.padj < 0.05])
    amb = d.set_index("ensembl_id")["ambient_suspect_labels"].fillna("")
    pool = d[~d.ensembl_id.isin(cand.ensembl_id) & ~d.ensembl_id.isin(sig)
             & ~d.ensembl_id.map(amb).str.contains("Fibroblasts") & ~d.symbol.map(excluded)].ensembl_id
    pool = pool[pool.isin(lc.index)]
    # decile-stratified matching to the candidates' panel expression
    edges = np.quantile(lc[cand.ensembl_id], np.linspace(0, 1, 11))
    cb = np.clip(np.searchsorted(edges, lc[cand.ensembl_id], side="right") - 1, 0, 9)
    pb = np.clip(np.searchsorted(edges, lc[pool], side="right") - 1, 0, 9)
    quota = pd.Series(cb).value_counts().reindex(range(10), fill_value=0) / len(cb) * N_NEG
    alloc = np.floor(quota).astype(int)
    alloc[(quota - alloc).sort_values(ascending=False).index[: N_NEG - alloc.sum()]] += 1
    neg = []
    for b, k in alloc.items():
        avail = pool.values[pb == b]
        neg += list(rng.choice(avail, min(k, len(avail)), replace=False))
    assert len(neg) == N_NEG, f"only {len(neg)} negative controls"

    G = pd.concat([pd.DataFrame({"ensembl_id": cand.ensembl_id.values, "role": "candidate", "data_rank": cand.data_rank.values,
                                 "best_label": cand.best_label.values}),
                   pd.DataFrame({"ensembl_id": neg, "role": "neg_control", "data_rank": d.set_index("ensembl_id").data_rank.reindex(neg).values,
                                 "best_label": np.nan})], ignore_index=True)
    G.insert(1, "symbol", sym.reindex(G.ensembl_id).values)
    G["fibro_log2FC"] = de.log2FC.reindex(G.ensembl_id).values
    G["fibro_padj"] = de.padj.reindex(G.ensembl_id).values
    G["log10_cpm_healthy_panel"] = lc.reindex(G.ensembl_id).round(3).values
    G["frac_panel_expressing"] = frac.reindex(G.ensembl_id).round(3).values
    assert G.ensembl_id.is_unique and G.ensembl_id.isin(col).all()
    G.to_csv("results/oe_screen_genes.csv", index=False)
    print(G.groupby("role")[["log10_cpm_healthy_panel", "frac_panel_expressing"]].median().round(3).to_string())

    sets = pd.read_csv(a.oe_sets)
    cmax = np.asarray(P.X.max(1).todense()).ravel()
    assert (cmax > 0).all()
    blocks, obs = [P.X], [pd.DataFrame({"arm": "anchor", "perturbed_ensembl": "", "source_cell_id": panel})]
    for name, key in [("set_up50", "up50_oe"), ("set_down50", "down50_oe")]:
        cols = [col[e] for e in sets[sets.arm == key].ensembl_id]
        blocks.append(overexpress(P.X, cols, cmax))
        obs.append(pd.DataFrame({"arm": name, "perturbed_ensembl": "", "source_cell_id": panel}))
    bad = []
    for e in G.ensembl_id:
        j = col[e]
        Y = overexpress(P.X, [j], cmax)
        # verify: exactly column j changed; it equals FOLD*cmax and is strictly the unique top value in every cell
        dlt = (Y - P.X).tocsr()
        assert set(dlt.indices) <= {j}
        v = Y[:, j].toarray().ravel()
        rest = Y.copy(); rest[:, j] = 0; rest.eliminate_zeros()
        if not (np.all(v == FOLD * cmax) and np.all(v > np.asarray(rest.max(1).todense()).ravel())):
            bad.append(e)
        blocks.append(Y)
        obs.append(pd.DataFrame({"arm": sym[e], "perturbed_ensembl": e, "source_cell_id": panel}))
    print("genes failing the top-rank verification:", bad or "none")
    assert not bad
    O = pd.concat(obs, ignore_index=True)
    meta = P.obs.loc[O.source_cell_id, ["label", "condition", "individual_id", "cohort", "sex"]].astype(str).reset_index(drop=True)
    O = pd.concat([O, meta], axis=1)
    O.index = [f"{c}__{p or a}" for c, p, a in zip(O.source_cell_id, O.perturbed_ensembl, O.arm)]
    assert O.index.is_unique
    X = sp.vstack(blocks, format="csr")
    assert X.max() < np.iinfo(np.int32).max and X.shape[0] == len(O)
    K = ad.AnnData(X=X.astype(np.int32), obs=O, var=P.var.copy())
    assert (K.X[: N_CELLS] != P.X).nnz == 0  # anchors untouched
    K.uns["oe_screen"] = {"fold_of_cell_max": FOLD, "seed": SEED, "n_cells": N_CELLS, "model_to_use": "gf-12L-40M-i2048-CZI-CellxGene"}
    K.write_h5ad(OUT, compression="gzip")
    print(f"wrote {OUT}: {K.n_obs} cells = {N_CELLS} x (1 anchor + 2 set arms + {len(G)} genes); nnz {K.X.nnz:,}")


def analyze(a):
    from scipy.stats import false_discovery_control, spearmanr
    from axis import donor_means, project
    K = ad.read_h5ad(OUT, backed="r")
    O = K.obs.copy()
    E = np.load(a.npy, allow_pickle=False).astype(np.float32)
    assert E.shape[0] == len(O), f"rows {E.shape[0]} != {len(O)}"
    ref = ad.read_h5ad(a.emb)
    R = np.asarray(ref.X, dtype=np.float64)
    pos = pd.Series(np.arange(ref.n_obs), index=ref.obs_names)
    anc = np.flatnonzero((O.arm == "anchor").values)
    Ea = E[anc].astype(np.float64)
    r = np.array([np.corrcoef(x, y)[0, 1] for x, y in zip(Ea, R[pos[O.source_cell_id.values[anc]].values])])
    print(f"ANCHORS ({len(anc)}): per-cell r median {np.median(r):.6f}, min {r.min():.6f}")
    if np.median(r) < 0.99:
        print("STOP: anchors don't reproduce the reference embedding. Row order is wrong; nothing downstream is valid.")
        sys.exit(2)
    obs = ref.obs.astype({c: str for c in ["individual_id", "label", "condition"]})
    donors, cent, *_ = donor_means(R, obs, (obs["label"] == LABEL).values)
    cond = obs.drop_duplicates("individual_id").set_index("individual_id").loc[donors, "condition"].values
    h, i = cent[cond == "Healthy"].mean(0), cent[cond == "CD_inflamed"].mean(0)
    s = project(E.astype(np.float64), h, i)
    src = O.source_cell_id.values
    base = pd.Series(s[anc], index=src[anc])
    O["shift"] = s - base.reindex(src).values
    O["changed"] = np.linalg.norm(E - Ea[pd.Series(np.arange(len(anc)), index=src[anc]).reindex(src).values], axis=1) > 1e-4
    T = O[O.arm != "anchor"].groupby("arm").agg(ensembl_id=("perturbed_ensembl", "first"), n=("shift", "size"),
                                               mean_shift=("shift", "mean"), median_shift=("shift", "median"),
                                               sd=("shift", "std"), frac_changed=("changed", "mean"))
    T["se"] = T.sd / np.sqrt(T.n)
    G = pd.read_csv("results/oe_screen_genes.csv").set_index("ensembl_id")
    T = T.join(G, on="ensembl_id")
    T.loc[T.index.str.startswith("set_"), "role"] = "reference_set"
    T["model_invisible"] = T.frac_changed < 0.01
    neg = T[(T.role == "neg_control") & ~T.model_invisible].mean_shift
    T["z_vs_neg"] = (T.mean_shift - neg.mean()) / neg.std(ddof=1)
    T["emp_p"] = [((neg >= m).sum() + 1) / (len(neg) + 1) for m in T.mean_shift]
    c = T.role.eq("candidate") & ~T.model_invisible
    T["q_bh"] = np.nan
    T.loc[c, "q_bh"] = false_discovery_control(T.loc[c, "emp_p"].values, method="bh")
    T = T.sort_values("mean_shift", ascending=False)
    T.to_csv("results/oe_screen_fibroblasts_scores.csv")

    print(f"negative controls: n {len(neg)} (visible), mean {neg.mean():+.4f}, SD {neg.std():.4f}; "
          f"invisible genes: {int(T.model_invisible.sum())} ({', '.join(T.index[T.model_invisible])})")
    print("reference sets:", T.loc[T.role == "reference_set", ["mean_shift", "z_vs_neg"]].round(3).to_dict("index"))
    cc = T[c]
    print(f"candidates (visible) {len(cc)}: z>2 {int((cc.z_vs_neg > 2).sum())}, q<0.05 {int((cc.q_bh < 0.05).sum())}, q<0.1 {int((cc.q_bh < 0.1).sum())}; "
          f"z<-2 (push toward healthy) {int((cc.z_vs_neg < -2).sum())}")
    rho = spearmanr(cc.mean_shift, cc.fibro_log2FC, nan_policy="omit")[0]
    print(f"circularity check: Spearman(mean_shift, fibro DE log2FC) over candidates = {rho:.2f}; "
          f"vs data_rank = {spearmanr(cc.mean_shift, cc.data_rank)[0]:.2f}")
    pd.set_option("display.width", 220)
    show = ["role", "n", "mean_shift", "se", "z_vs_neg", "emp_p", "q_bh", "frac_changed", "fibro_log2FC", "data_rank", "best_label"]
    print("\nTop 25 by mean shift toward inflamed:")
    print(T[show].head(25).to_string(float_format=lambda x: f"{x:.4g}"))
    print("\nBottom 10 (push toward healthy):")
    print(T[show].tail(10).to_string(float_format=lambda x: f"{x:.4g}"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["build", "analyze"])
    ap.add_argument("--counts", default="data/focus_69k.h5ad")
    ap.add_argument("--oe-panel", default="results/oe_panel_fibroblasts_healthy.csv")
    ap.add_argument("--oe-sets", default="results/oe_check_genesets.csv")
    ap.add_argument("--de", default="results/de/de_Fibroblasts_inflamed_vs_healthy.csv")
    ap.add_argument("--data-rank", default="results/data_only_rank.csv")
    ap.add_argument("--emb", default="results/embeddings_gf12L.h5ad")
    ap.add_argument("--npy")
    a = ap.parse_args()
    build(a) if a.step == "build" else analyze(a)
