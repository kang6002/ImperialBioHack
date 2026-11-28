"""A4 knockout PILOT, Fibroblasts only (20 genes), to validate the knockout pipeline before the full screen.

  build    CD_inflamed Fibroblasts from data/focus_69k.h5ad -> fixed 500-cell panel (seed 0) -> results/ko_panel_fibroblasts.csv
           20 pilot genes:
             positive controls  OSMR, STAT3 (cell-intrinsic in fibroblasts);
             negative controls  12 from ko_candidates.csv (source == neg_control), spread across bin_fibroblasts 1-5;
             candidates         6 from the data-only top 50 (first six by data_rank).
           Pre-check: a gene is only drawn if >= 50 panel cells express it. Every gene that fails is logged.
           For each gene: every panel cell expressing it -> copy the raw counts, set that gene to 0.
           Output data/ko_pilot_fibroblasts.h5ad = all perturbed copies + the 500 unperturbed panel cells as anchors.
           obs: perturbed_gene ("unperturbed" for anchors), perturbed_ensembl, source_cell_id, label, condition, individual_id,
           cohort, sex.
  analyze  after the Helical embedding (.npy, same row order as the h5ad):
           1. Anchor check: the anchors' new embeddings vs the same cells' rows in results/embeddings_gf12L.h5ad
              (per-cell Pearson r + max abs diff). If they don't match, STOP: row order or preprocessing differs, and nothing
              downstream is valid.
           2. Project every cell on the fibroblast disease axis, built exactly as in axis.py (per-donor centroids, >= 10 cells,
              from the full 69k embedding). shift = anchor score - perturbed score of the same source cell
              (> 0 = moved toward healthy).
           3. Per gene: mean / median shift, SE, n cells, and z vs the pilot negative controls.
              Writes results/ko_pilot_fibroblasts_scores.csv.

Usage: python analysis/ko_pilot.py build
       python analysis/ko_pilot.py analyze --npy data/helical_runs/<run>.npy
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

LABEL, COND = "Fibroblasts", "CD_inflamed"
N_PANEL, MIN_EXPR, SEED = 500, 50, 0
POS = ["OSMR", "STAT3"]
N_NEG, N_CAND, CAND_TOP = 12, 6, 50
OUT_H5AD = "data/ko_pilot_fibroblasts.h5ad"
PANEL_CSV = "results/ko_panel_fibroblasts.csv"


def build(a):
    rng = np.random.default_rng(SEED)
    full = ad.read_h5ad(a.counts)
    cells = full.obs.index[(full.obs["label"].astype(str) == LABEL) & (full.obs["condition"].astype(str) == COND)]
    print(f"{LABEL} {COND}: {len(cells)} cells")
    panel = np.sort(rng.choice(cells, N_PANEL, replace=False))
    P = full[panel].copy()
    P.X = sp.csr_matrix(P.X)
    pd.DataFrame({"cell_id": panel, "individual_id": P.obs["individual_id"].astype(str).values}).to_csv(PANEL_CSV, index=False)
    print(f"panel: {N_PANEL} cells from {P.obs['individual_id'].nunique()} donors (seed {SEED}) -> {PANEL_CSV}")

    ens = P.var["gene_ids"].astype(str)
    sym2col = {s: i for i, s in enumerate(P.var_names)}
    ens2col = {e: i for i, e in enumerate(ens)}
    n_expr = pd.Series(np.asarray((P.X > 0).sum(0)).ravel(), index=ens.values)

    ko = pd.read_csv(a.ko_candidates)
    dr = pd.read_csv(a.data_rank)
    log, genes = [], []

    def add(sym, eid, role, extra=""):
        n = int(n_expr.get(eid, 0))
        if n < MIN_EXPR:
            log.append(f"skip {sym:10} ({role}{extra}): only {n} panel cells express it (< {MIN_EXPR})")
            return False
        genes.append({"gene": sym, "ensembl_id": eid, "role": role, "n_expressing": n, "note": extra.strip(", ")})
        return True

    for s in POS:
        add(s, ens.iloc[sym2col[s]], "pos_control")
    neg = ko[ko.source == "neg_control"].copy()
    neg["n_panel"] = neg.ensembl_id.map(n_expr).fillna(0).astype(int)
    for b, k in zip([1, 2, 3, 4, 5], [2, 2, 3, 3, 2]):  # 12 across the five expressed bins
        pool = neg[neg.bin_fibroblasts == b]
        ok = pool[pool.n_panel >= MIN_EXPR]
        log.append(f"neg bin {b}: {len(pool)} candidates, {len(ok)} with >= {MIN_EXPR} expressing panel cells; want {k}")
        take = ok.sample(min(k, len(ok)), random_state=SEED) if len(ok) else ok
        for _, r in take.iterrows():
            add(r.symbol, r.ensembl_id, "neg_control", f", bin {b}")
    short = N_NEG - sum(g["role"] == "neg_control" for g in genes)
    if short > 0:  # top up from the highest bins if the low bins can't supply cells
        used = {g["ensembl_id"] for g in genes}
        extra = (neg[(neg.n_panel >= MIN_EXPR) & ~neg.ensembl_id.isin(used)].sample(frac=1, random_state=SEED)
                 .sort_values("bin_fibroblasts", ascending=False, kind="stable"))
        for _, r in extra.head(short).iterrows():
            add(r.symbol, r.ensembl_id, "neg_control", f", bin {r.bin_fibroblasts} (top-up)")
        log.append(f"neg controls topped up by {short} from other bins")
    for _, r in dr.sort_values("data_rank").head(CAND_TOP).iterrows():
        if sum(g["role"] == "candidate" for g in genes) >= N_CAND:
            break
        if r.symbol in POS:
            continue
        add(r.symbol, r.ensembl_id, "candidate", f", data_rank {int(r.data_rank)}")
    G = pd.DataFrame(genes)
    print("\n".join(log))
    print(G.to_string(index=False))

    blocks, obs = [P.X], [pd.DataFrame({"perturbed_gene": "unperturbed", "perturbed_ensembl": "", "source_cell_id": panel})]
    for _, g in G.iterrows():
        j = ens2col[g.ensembl_id]
        rows = np.flatnonzero(np.asarray(P.X[:, j].todense()).ravel() > 0)
        Xk = P.X[rows].tolil()
        Xk[:, j] = 0
        blocks.append(Xk.tocsr())
        obs.append(pd.DataFrame({"perturbed_gene": g.gene, "perturbed_ensembl": g.ensembl_id, "source_cell_id": panel[rows]}))
    X = sp.vstack(blocks).tocsr()
    O = pd.concat(obs, ignore_index=True)
    meta = P.obs.loc[O.source_cell_id, ["label", "condition", "individual_id", "cohort", "sex"]].astype(str).reset_index(drop=True)
    O = pd.concat([O, meta], axis=1)
    O.index = [f"{c}__{g}" for c, g in zip(O.source_cell_id, O.perturbed_gene)]
    assert O.index.is_unique
    K = ad.AnnData(X=X.astype(np.int32), obs=O, var=P.var.copy())
    # sanity: perturbed gene is exactly 0 in every perturbed row; all other genes unchanged vs the source cell
    src = P[O.source_cell_id.values].X
    diff = (K.X - src).tocsr()
    for _, g in G.iterrows():
        m = (O.perturbed_gene == g.gene).values
        assert K.X[m][:, ens2col[g.ensembl_id]].nnz == 0
        d = diff[m]
        assert set(d.indices) <= {ens2col[g.ensembl_id]}, f"{g.gene}: other genes changed"
    assert diff[(O.perturbed_gene == "unperturbed").values].nnz == 0
    K.uns["ko_pilot"] = {"label": LABEL, "condition": COND, "seed": SEED, "n_panel": N_PANEL, "min_expr": MIN_EXPR,
                         "model_to_use": "gf-12L-40M-i2048-CZI-CellxGene", "reference_run": "mcp-2026-11-28T16-26-10-944Z-63gr32"}
    K.write_h5ad(OUT_H5AD, compression="gzip")
    G.to_csv("results/ko_pilot_fibroblasts_genes.csv", index=False)
    print(f"\nwrote {OUT_H5AD}: {K.n_obs} cells ({N_PANEL} anchors + {K.n_obs - N_PANEL} perturbed) x {K.n_vars} genes; "
          f"genes: {G.role.value_counts().to_dict()}")


def analyze(a):
    from axis import donor_means, project
    K = ad.read_h5ad(OUT_H5AD, backed="r")
    O = K.obs.copy()
    E = np.load(a.npy, allow_pickle=False).astype(np.float64)
    assert E.shape[0] == len(O), f"embedding rows {E.shape[0]} != cells {len(O)}"
    ref = ad.read_h5ad(a.emb)
    R = np.asarray(ref.X, dtype=np.float64)
    pos = pd.Series(np.arange(ref.n_obs), index=ref.obs_names)

    # 1. anchors
    anc = np.flatnonzero((O.perturbed_gene == "unperturbed").values)
    ea, er = E[anc], R[pos[O.source_cell_id.values[anc]].values]
    r = np.array([np.corrcoef(x, y)[0, 1] for x, y in zip(ea, er)])
    shuffled = np.array([np.corrcoef(x, y)[0, 1] for x, y in zip(ea, np.roll(er, 1, axis=0))])
    print(f"ANCHORS ({len(anc)}): per-cell Pearson r median {np.median(r):.6f}, min {r.min():.6f}; "
          f"max |diff| {np.abs(ea - er).max():.2e}; shuffled-pair r median {np.median(shuffled):.4f}")
    if np.median(r) < 0.99 or r.min() < 0.95:
        print("STOP: anchors do NOT match the reference embedding. Row order or preprocessing differs; nothing downstream is valid.")
        sys.exit(2)
    print("anchors match: row order and preprocessing are consistent with the reference run.")

    # 2. fibroblast axis exactly as in axis.py
    obs = ref.obs.astype({c: str for c in ["individual_id", "label", "condition"]})
    cells = (obs["label"] == LABEL).values
    donors, cent, *_ = donor_means(R, obs, cells)
    cond = obs.drop_duplicates("individual_id").set_index("individual_id").loc[donors, "condition"].values
    h, i = cent[cond == "Healthy"].mean(0), cent[cond == "CD_inflamed"].mean(0)
    s = project(E, h, i)
    base = pd.Series(s[anc], index=O.source_cell_id.values[anc])
    print(f"axis: {len(donors)} donors; panel baseline score median {base.median():.3f} "
          f"(reference run, same cells: {np.median(project(er, h, i)):.3f})")

    # 3. shifts
    O["score"] = s
    O["shift"] = base.reindex(O.source_cell_id.values).values - s
    G = pd.read_csv("results/ko_pilot_fibroblasts_genes.csv").set_index("gene")
    T = (O[O.perturbed_gene != "unperturbed"].groupby("perturbed_gene")["shift"]
         .agg(n_cells="size", mean_shift="mean", median_shift="median", sd="std"))
    T["se"] = T.sd / np.sqrt(T.n_cells)
    T = T.join(G[["role", "n_expressing", "note"]])
    negs = T[T.role == "neg_control"].mean_shift
    T["z_vs_neg"] = (T.mean_shift - negs.mean()) / negs.std(ddof=1)
    T = T.sort_values("mean_shift", ascending=False)
    T.to_csv("results/ko_pilot_fibroblasts_scores.csv")
    pd.set_option("display.width", 200)
    print("\nshift = baseline - perturbed (> 0 = toward healthy); z vs the 12 pilot negative controls")
    print(T[["role", "n_cells", "mean_shift", "median_shift", "se", "z_vs_neg", "note"]].to_string(float_format=lambda x: f"{x:.5f}"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["build", "analyze"])
    ap.add_argument("--counts", default="data/focus_69k.h5ad")
    ap.add_argument("--ko-candidates", default="results/ko_candidates.csv")
    ap.add_argument("--data-rank", default="results/data_only_rank.csv")
    ap.add_argument("--emb", default="results/embeddings_gf12L.h5ad")
    ap.add_argument("--npy")
    a = ap.parse_args()
    build(a) if a.step == "build" else analyze(a)
