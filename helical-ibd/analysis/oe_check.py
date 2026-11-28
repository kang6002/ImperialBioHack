"""Overexpression readout check (mirror of ko_sanity.py's deletion check), Fibroblasts only.

Question: can forcing disease genes UP push HEALTHY fibroblasts toward the inflamed state on the A2 disease axis,
more than forcing random genes up?

  Panel     500 Healthy fibroblasts (seed 0) -> results/oe_panel_fibroblasts_healthy.csv
  Sets      from results/de/de_Fibroblasts_inflamed_vs_healthy.csv (padj < 0.05), ranked by effect size:
              up50      the 50 largest positive log2FC
              down50    the 50 most negative log2FC
              random50  50 random genes matched to up50 on log mean CPM in the healthy panel cells, drawn from universe genes
                        that are NOT DE in fibroblasts (padj >= 0.05), so the null contains no disease genes
  Perturb   all 50 genes of a set at once, in every panel cell: count = 100 x that cell's current maximum count.
            Geneformer ranks genes by (count / library size) / gene median; the 50 targets then outrank every other gene
            unless a gene-median ratio exceeds 100. Verified per cell on the profile: the 50 targets must be its 50 largest
            values. Failures are reported.
  Arms      anchor | up50_oe | down50_oe | random50_oe, 500 cells each = 2,000.
            obs: arm, source_cell_id, label (+ condition, individual_id, cohort, sex)

  analyze   1. anchor check vs results/embeddings_gf12L.h5ad (stop if median r < 0.99)
            2. fibroblast disease axis (axis.py); shift toward INFLAMED = perturbed - anchor (healthy -> inflamed = +1)
            3. per arm: mean shift; difference vs random50_oe on the same cells (paired Wilcoxon)
            PASS: up50 > random50 significantly; down50 < random50 (or the opposite sign).

Usage: python analysis/oe_check.py build | analyze --npy <embedding.npy>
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
LABEL, COND, N_PANEL, N_SET, FOLD, SEED = "Fibroblasts", "Healthy", 500, 50, 100, 0
OUT, PANEL = "data/oe_check_fibroblasts.h5ad", "results/oe_panel_fibroblasts_healthy.csv"


def build(a):
    rng = np.random.default_rng(SEED)
    full = ad.read_h5ad(a.counts)
    cells = full.obs.index[(full.obs["label"].astype(str) == LABEL) & (full.obs["condition"].astype(str) == COND)]
    panel = np.sort(rng.choice(cells, N_PANEL, replace=False))
    P = full[panel].copy()
    P.X = sp.csr_matrix(P.X).astype(np.int64)
    pd.DataFrame({"cell_id": panel, "individual_id": P.obs["individual_id"].astype(str).values}).to_csv(PANEL, index=False)
    print(f"{LABEL} {COND}: {len(cells)} cells; panel {N_PANEL} from {P.obs['individual_id'].nunique()} donors -> {PANEL}")

    ens = P.var["gene_ids"].astype(str).values
    col = {e: i for i, e in enumerate(ens)}
    sym = pd.Series(P.var_names.values, index=ens)
    lib = np.asarray(P.X.sum(1)).ravel()
    cpm = pd.Series(np.asarray((P.X.multiply(1 / lib[:, None]) * 1e6).mean(0)).ravel(), index=ens)
    lc = np.log10(cpm + 0.01)

    de = pd.read_csv(a.de)
    sig = de[de.padj < 0.05]
    up = sig[sig.log2FC > 0].sort_values("log2FC", ascending=False).head(N_SET)
    down = sig[sig.log2FC < 0].sort_values("log2FC").head(N_SET)
    universe = pd.read_csv(a.data_rank).ensembl_id
    pool = lc.reindex(universe).dropna()
    pool = pool[~pool.index.isin(set(sig.ensembl_id))]
    rand = []
    for g in up.ensembl_id:  # nearest-neighbour expression match in the healthy panel, without replacement
        c = (pool.drop(rand) - lc[g]).abs().nsmallest(5).index
        rand.append(rng.choice(c))
    sets = {"up50_oe": list(up.ensembl_id), "down50_oe": list(down.ensembl_id), "random50_oe": rand}
    S = pd.DataFrame([{"arm": k, "ensembl_id": e, "symbol": sym[e], "log2FC_inflamed_vs_healthy":
                       de.set_index("ensembl_id").log2FC.get(e, np.nan), "baseMean": de.set_index("ensembl_id").baseMean.get(e, np.nan),
                       "log10_mean_cpm_healthy_panel": round(float(lc[e]), 3),
                       "frac_panel_expressing": round(float((P.X[:, col[e]] > 0).mean()), 3)}
                      for k, v in sets.items() for e in v])
    S.to_csv("results/oe_check_genesets.csv", index=False)
    print(S.groupby("arm")[["log10_mean_cpm_healthy_panel", "frac_panel_expressing", "baseMean"]].median().round(3).to_string())
    for k in sets:
        print(f"{k}: " + ", ".join(S[S.arm == k].symbol.head(15)) + " ...")

    cmax = np.asarray(P.X.max(1).todense()).ravel()
    blocks, obs, fails = [P.X], [pd.DataFrame({"arm": "anchor", "source_cell_id": panel})], {}
    for k, v in sets.items():
        Xk = P.X.tolil()
        idx = [col[e] for e in v]
        for r in range(N_PANEL):
            for j in idx:
                Xk[r, j] = int(FOLD * cmax[r])
        Xk = Xk.tocsr()
        # verify: in every cell the 50 targets are exactly its 50 largest values, all above every other gene
        bad = 0
        for r in range(N_PANEL):
            row = Xk[r].toarray().ravel()
            others = np.delete(row, idx)
            if row[idx].min() <= others.max():
                bad += 1
        fails[k] = bad
        blocks.append(Xk)
        obs.append(pd.DataFrame({"arm": k, "source_cell_id": panel}))
    print("cells where the targets were NOT the top-valued genes:", fails)
    assert all(v == 0 for v in fails.values())
    O = pd.concat(obs, ignore_index=True)
    meta = P.obs.loc[O.source_cell_id, ["label", "condition", "individual_id", "cohort", "sex"]].astype(str).reset_index(drop=True)
    O = pd.concat([O, meta], axis=1)
    O.index = [f"{c}__{k}" for c, k in zip(O.source_cell_id, O.arm)]
    X = sp.vstack(blocks).tocsr()
    assert X.max() < np.iinfo(np.int32).max
    K = ad.AnnData(X=X.astype(np.int32), obs=O, var=P.var.copy())
    d = (K.X[(O.arm == "anchor").values] - P.X).tocsr()
    assert d.nnz == 0
    for k, v in sets.items():  # only the target genes changed
        dk = (K.X[(O.arm == k).values] - P.X).tocsr()
        assert set(dk.indices) <= {col[e] for e in v}
    K.uns["oe_check"] = {"fold_of_cell_max": FOLD, "seed": SEED, "model_to_use": "gf-12L-40M-i2048-CZI-CellxGene"}
    K.write_h5ad(OUT, compression="gzip")
    print(f"wrote {OUT}: {K.n_obs} cells (4 arms x {N_PANEL}); max count {int(X.max())}")


def analyze(a):
    from scipy.stats import wilcoxon
    from axis import donor_means, project
    K = ad.read_h5ad(OUT, backed="r")
    O = K.obs.copy()
    E = np.load(a.npy, allow_pickle=False).astype(np.float64)
    assert E.shape[0] == len(O), f"rows {E.shape[0]} != {len(O)}"
    ref = ad.read_h5ad(a.emb)
    R = np.asarray(ref.X, dtype=np.float64)
    pos = pd.Series(np.arange(ref.n_obs), index=ref.obs_names)
    anc = np.flatnonzero((O.arm == "anchor").values)
    r = np.array([np.corrcoef(x, y)[0, 1] for x, y in zip(E[anc], R[pos[O.source_cell_id.values[anc]].values])])
    print(f"ANCHORS ({len(anc)}): per-cell r median {np.median(r):.6f}, min {r.min():.6f}")
    if np.median(r) < 0.99:
        print("STOP: anchors don't reproduce the reference embedding. Row order is wrong; nothing downstream is valid.")
        sys.exit(2)
    obs = ref.obs.astype({c: str for c in ["individual_id", "label", "condition"]})
    donors, cent, *_ = donor_means(R, obs, (obs["label"] == LABEL).values)
    cond = obs.drop_duplicates("individual_id").set_index("individual_id").loc[donors, "condition"].values
    h, i = cent[cond == "Healthy"].mean(0), cent[cond == "CD_inflamed"].mean(0)
    s = project(E, h, i)
    base = s[anc]
    print(f"anchor (healthy panel) axis score: median {np.median(base):.3f} (healthy centroid = 0, inflamed = 1)")
    sh = {k: s[(O.arm == k).values] - base for k in ["up50_oe", "down50_oe", "random50_oe"]}
    ax = (i - h) / np.linalg.norm(i - h)
    rows = []
    for k, v in sh.items():
        m = (O.arm == k).values
        dv = (E[m] - E[anc]).mean(0)
        row = {"arm": k, "n": len(v), "mean_shift_toward_inflamed": v.mean(), "median_shift": np.median(v),
               "p_vs_zero": wilcoxon(v).pvalue, "cos(mean_shift_vector, axis)": dv @ ax / np.linalg.norm(dv),
               "mean_L2_change": np.linalg.norm(E[m] - E[anc], axis=1).mean()}
        if k != "random50_oe":
            dd = v - sh["random50_oe"]
            row.update({"diff_vs_random50": dd.mean(), "frac_cells_above_random": (dd > 0).mean(),
                        "paired_p_vs_random50": wilcoxon(dd).pvalue})
        rows.append(row)
    T = pd.DataFrame(rows).set_index("arm")
    T.to_csv("results/oe_check_fibroblasts_scores.csv")
    pd.set_option("display.width", 220)
    print(T.to_string(float_format=lambda x: f"{x:.4g}"))
    up_ok = T.loc["up50_oe", "diff_vs_random50"] > 0 and T.loc["up50_oe", "paired_p_vs_random50"] < 0.05
    down_ok = T.loc["down50_oe", "diff_vs_random50"] < 0 and T.loc["down50_oe", "paired_p_vs_random50"] < 0.05
    print(f"\nPASS condition: up50 > random50 significantly: {up_ok}; down50 < random50 significantly: {down_ok}")
    print("VERDICT:", "PASS: overexpression readout is disease-specific" if up_ok and down_ok else
          ("PARTIAL: up50 passes, down50 consistency fails" if up_ok else
           "FAIL: up50 is indistinguishable from (or below) random50; second negative result, do not run a per-gene screen"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["build", "analyze"])
    ap.add_argument("--counts", default="data/focus_69k.h5ad")
    ap.add_argument("--de", default="results/de/de_Fibroblasts_inflamed_vs_healthy.csv")
    ap.add_argument("--data-rank", default="results/data_only_rank.csv")
    ap.add_argument("--emb", default="results/embeddings_gf12L.h5ad")
    ap.add_argument("--npy")
    a = ap.parse_args()
    build(a) if a.step == "build" else analyze(a)
