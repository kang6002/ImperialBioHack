"""FM-2 overexpression CONTROL (BUILD_PLAN §3b, HHYH-2). Owner: Hannah.

Question (fixed before running): when a single gene is forced to the top of a HEALTHY focus cell's rank encoding, do known IBD targets push the
cell toward the inflamed state (on that cell type's Geneformer healthy -> inflamed axis) more than expression-matched random genes do?
If yes in >= 1 cell type, the per-gene OE screen (geneformer_oe.csv) is worth running. If no, stop and propose FM-4 (fine-tune + perturb).

Design (general rules only; genes are chosen by label status and a seeded random draw, never by hand):
  cell types  Fibroblasts, Macrophages CD163-hi, Monocytes S100A8/9+  (one per focus lineage)
  panel       N_CELLS healthy cells per cell type (seeded); every arm reuses the same cells, so each shift is paired with its own anchor
  positives   every trainable known target: label (OT, specific inhibitor, phase >= 2) AND bucket 1 AND in the Geneformer vocabulary
  random      the same number of bucket-1, in-vocabulary non-label genes, each matched to one positive by nearest log mean CPM in the pooled
              healthy panels (without replacement, seeded); mitochondrial and ribosomal-protein genes excluded (technical, PLAN_EXPLAINED F2/F3)
  perturb     gene count = FOLD x the cell's maximum count (as v1 oe_check.py, which passed): the gene becomes the cell's unique top gene,
              verified in every cell. Anchors are the unperturbed cells
  model       gf-12L-40M-i2048-CZI-CellxGene (same checkpoint as the axis and FM-1), one Helical embedding job
  readout     per cell type: projection on the v1 axis (archive/v1/helical-ibd/analysis/axis.py; healthy centroid 0, inflamed 1);
              shift = perturbed - anchor, same cell; per gene: mean shift
  PASS        in >= 1 cell type, positives' per-gene mean shifts > random genes' (one-sided Mann-Whitney p < 0.05/3 = 0.0167, Bonferroni over
              the 3 cell types; fixed before results, Ed's Claude 02:05). AUROC + stratified-bootstrap 95% CI per type; monocytes exploratory.
  labels      the archived OT pull (CD + UC + IBD); pipeline labels.csv is CD + IBD (43 trainable, all within these 63). Not a problem for a
              control (it tests the model, not the labels); the difference is stated in METHOD.

Usage:
  python oe_control.py build   --counts <focus_69k.h5ad> --universe features/universe.csv --labels <labels.csv> --vocab <token_dictionary.json>
  python oe_control.py analyze --npy <embedding.npy> --emb <embeddings_gf12L.h5ad> --axis-module <dir containing axis.py>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[3]
CELL_TYPES = ["Fibroblasts", "Macrophages CD163-hi", "Monocytes S100A8/9+"]
N_CELLS, FOLD, SEED = 100, 100, 0
OUT_H5AD = ROOT / "data/fm2/oe_control_3types.h5ad"
OUT_GENES = ROOT / "helical-ibd/results/fm2/oe_control_genesets.csv"
OUT_SCORES = ROOT / "helical-ibd/results/fm2/oe_control_scores.csv"


def load_labels(path: str) -> set[str]:
    L = pd.read_csv(path)
    if "max_stage_specific_inhibitory" in L:  # archived OT pull; Kang's labels.csv (ensembl_id, tier, weight) is used as-is
        L = L[(L.max_stage_specific_inhibitory >= 2) & (L.agonist_only != True)]  # noqa: E712
    return set(L.ensembl_id)


def overexpress(X: sp.csr_matrix, col: int, cmax: np.ndarray) -> sp.csr_matrix:
    """Copy of X with column `col` set to FOLD * row max, via an exact sparse delta."""
    n = X.shape[0]
    cur = X[:, col].toarray().ravel()
    D = sp.csr_matrix(((FOLD * cmax).astype(np.int64) - cur, (np.arange(n), np.full(n, col))), shape=X.shape)
    Y = (X + D).tocsr()
    Y.eliminate_zeros()
    return Y


def build(a):
    rng = np.random.default_rng(SEED)
    full = ad.read_h5ad(a.counts)
    ens = full.var["gene_ids"].astype(str).values
    col = {e: i for i, e in enumerate(ens)}
    sym = pd.Series(full.var_names.astype(str).values, index=ens)
    lab, cond = full.obs["label"].astype(str), full.obs["condition"].astype(str)

    panels = {}
    for ct in CELL_TYPES:
        cells = full.obs.index[(lab == ct) & (cond == "Healthy")]
        panels[ct] = np.sort(rng.choice(cells, N_CELLS, replace=False))
        print(f"{ct}: {len(cells)} healthy cells -> panel {N_CELLS} from {full.obs.loc[panels[ct], 'individual_id'].nunique()} donors")

    # pooled healthy-panel log mean CPM, for expression matching
    Pall = full[np.concatenate(list(panels.values()))]
    Xp = sp.csr_matrix(Pall.X)
    lib = np.asarray(Xp.sum(1)).ravel()
    lc = pd.Series(np.log10(np.asarray(Xp.multiply(1 / lib[:, None]).mean(0)).ravel() * 1e6 + 0.01), index=ens)

    vocab = set(json.load(open(a.vocab)))
    U = pd.read_csv(a.universe)
    b1 = set(U.ensembl_id[U.bucket == 1]) & vocab & set(ens)
    labels = load_labels(a.labels)
    technical = sym.str.match(r"^(MT-|RPL\d|RPS\d)").reindex(list(b1)).fillna(False)
    done = set()
    for f in (a.exclude_done or []):  # genes already perturbed in an earlier run on the same panels (e.g. the control)
        done |= set(pd.read_csv(f).arm_gene)
    pool = lc.reindex(sorted(b1 - labels - done - set(technical[technical].index)))

    def matched(targets, n):
        """n random pool genes, each matched to one of `targets` by nearest log mean CPM (without replacement, seeded)."""
        tg = list(targets) if len(targets) <= n else list(rng.choice(sorted(targets), n, replace=False))
        out = []
        for g in tg:
            c = (pool.drop(out) - lc[g]).abs().nsmallest(5).index
            out.append(str(rng.choice(c)))
        return out

    if a.screen_genes:  # SCREEN: the learner's top genes (bucket 1, in vocab, not yet perturbed) + matched random genes
        cand = pd.read_csv(a.screen_genes).ensembl_id.astype(str)
        scr = [g for g in cand if g in b1 and g not in done]
        sets = (("screen", scr), ("random", matched(scr, a.n_random)))
    else:  # CONTROL: every trainable known target + one matched random gene each
        pos = sorted(b1 & labels)
        sets = (("positive", pos), ("random", matched(pos, len(pos))))
    S = pd.DataFrame([{"arm_gene": e, "role": r, "symbol": sym[e], "log10_cpm_healthy_panels": round(float(lc[e]), 3)}
                      for r, gs in sets for e in gs])
    OUT_GENES.parent.mkdir(parents=True, exist_ok=True)
    S.to_csv(OUT_GENES, index=False)
    print(f"{S.role.value_counts().to_dict()} | median log10 CPM: {S.groupby('role').log10_cpm_healthy_panels.median().to_dict()}")

    blocks, obs = [], []
    for ct, panel in panels.items():
        P = full[panel]
        X = sp.csr_matrix(P.X).astype(np.int64)
        cmax = np.asarray(X.max(1).todense()).ravel()
        meta = P.obs[["label", "condition", "individual_id", "cohort", "sex"]].astype(str).reset_index(drop=True)
        blocks.append(X)
        obs.append(meta.assign(arm="anchor", arm_gene="", source_cell_id=panel))
        for e in S.arm_gene:
            j = col[e]
            Y = overexpress(X, j, cmax)
            # verify: the target is the top value in every cell (strictly, since FOLD x max > max), and only that column changed
            top = np.asarray(Y.argmax(1)).ravel()
            assert (top == j).all(), f"{e}: target not the top gene in some {ct} cells"
            assert set((Y - X).tocsr().indices) <= {j}
            blocks.append(Y)
            obs.append(meta.assign(arm="oe", arm_gene=e, source_cell_id=panel))
        print(f"{ct}: {1 + len(S)} arms x {N_CELLS} cells")
    O = pd.concat(obs, ignore_index=True)
    O.index = [f"{c}__{g or 'anchor'}" for c, g in zip(O.source_cell_id, O.arm_gene)]
    Xall = sp.vstack(blocks).tocsr()
    assert Xall.max() < np.iinfo(np.int32).max
    K = ad.AnnData(X=Xall.astype(np.int32), obs=O, var=full.var.copy())
    K.uns["oe_control"] = {"fold_of_cell_max": FOLD, "seed": SEED, "n_cells_per_type": N_CELLS, "cell_types": CELL_TYPES,
                           "model_to_use": "gf-12L-40M-i2048-CZI-CellxGene"}
    OUT_H5AD.parent.mkdir(parents=True, exist_ok=True)
    K.write_h5ad(OUT_H5AD, compression="gzip")
    print(f"wrote {OUT_H5AD}: {K.n_obs} cells; {OUT_GENES}")


def analyze(a):
    from scipy.stats import mannwhitneyu
    from sklearn.metrics import roc_auc_score
    sys.path.insert(0, a.axis_module)
    from axis import donor_means, project
    K = ad.read_h5ad(OUT_H5AD, backed="r")
    O = K.obs.copy().reset_index(drop=True)
    E = np.load(a.npy, allow_pickle=False).astype(np.float64)
    assert E.shape[0] == len(O), f"rows {E.shape[0]} != {len(O)}"
    ref = ad.read_h5ad(a.emb)
    R = np.asarray(ref.X, dtype=np.float64)
    rpos = pd.Series(np.arange(ref.n_obs), index=ref.obs_names)
    robs = ref.obs.astype({c: str for c in ["individual_id", "label", "condition"]})
    S = pd.read_csv(OUT_GENES).set_index("arm_gene")
    rows = []
    for ct in CELL_TYPES:
        m = (O.label == ct).values
        anc = np.flatnonzero(m & (O.arm == "anchor").values)
        r = np.array([np.corrcoef(x, y)[0, 1] for x, y in zip(E[anc], R[rpos[O.source_cell_id.values[anc]].values])])
        print(f"{ct}: anchors r median {np.median(r):.6f}")
        if np.median(r) < 0.99:
            sys.exit(f"STOP: {ct} anchors don't reproduce the reference embedding (row order wrong)")
        donors, cent, *_ = donor_means(R, robs, (robs["label"] == ct).values)
        dc = robs.drop_duplicates("individual_id").set_index("individual_id").loc[donors, "condition"].values
        h, i = cent[dc == "Healthy"].mean(0), cent[dc == "CD_inflamed"].mean(0)
        s = project(E, h, i)
        base = pd.Series(s[anc], index=O.source_cell_id.values[anc])
        for g, idx in O[m & (O.arm == "oe").values].groupby("arm_gene").groups.items():
            idx = np.asarray(idx)
            sh = s[idx] - base[O.source_cell_id.values[idx]].values
            rows.append({"cell_type": ct, "ensembl_id": g, "role": S.role[g], "symbol": S.symbol[g], "mean_shift": sh.mean(),
                         "median_shift": np.median(sh), "frac_changed": (np.abs(sh) > 1e-6).mean()})
    T = pd.DataFrame(rows)
    OUT_SCORES.parent.mkdir(parents=True, exist_ok=True)
    T.to_csv(OUT_SCORES, index=False)
    if "positive" not in set(T.role):  # screen run: per-gene shifts only; geneformer_oe.py turns them into features
        print(f"wrote {OUT_SCORES}: {T.ensembl_id.nunique()} genes x {T.cell_type.nunique()} cell types")
        return
    # Pass rule (fixed before results; Ed's Claude 02:05): Bonferroni over the 3 cell types, alpha = 0.05 / 3.
    # Monocytes S100A8/9+ count but are flagged exploratory (their axis rests on few healthy donors).
    alpha = 0.05 / len(CELL_TYPES)
    rng = np.random.default_rng(SEED)
    verdict, summ = [], []
    for ct, t in T.groupby("cell_type", sort=False):
        yb = (t.role == "positive").astype(int).values
        sc = t.mean_shift.values
        p, q = sc[yb == 1], sc[yb == 0]
        pv = mannwhitneyu(p, q, alternative="greater").pvalue
        auc = roc_auc_score(yb, sc)
        boot = []
        for _ in range(2000):  # stratified bootstrap over genes
            i1 = rng.choice(np.flatnonzero(yb == 1), (yb == 1).sum()); i0 = rng.choice(np.flatnonzero(yb == 0), (yb == 0).sum())
            ii = np.concatenate([i1, i0]); boot.append(roc_auc_score(yb[ii], sc[ii]))
        lo, hi = np.percentile(boot, [2.5, 97.5])
        verdict.append(pv < alpha)
        flag = " (exploratory)" if ct.startswith("Monocytes") else ""
        summ.append({"cell_type": ct, "median_pos": np.median(p), "median_rand": np.median(q), "auroc": auc, "auroc_lo": lo, "auroc_hi": hi,
                     "mwu_p_one_sided": pv, "pass": pv < alpha})
        print(f"{ct + flag:38s} positives median {np.median(p):+.4f} | random {np.median(q):+.4f} | "
              f"AUROC {auc:.3f} [{lo:.3f}, {hi:.3f}] | one-sided MWU p {pv:.3g} | {'PASS' if pv < alpha else 'no'} at {alpha:.4f}")
    pd.DataFrame(summ).to_csv(OUT_SCORES.with_name(OUT_SCORES.name.replace("_scores", "_summary")), index=False)
    print("VERDICT:", "PASS (>= 1 cell type, Bonferroni): run the per-gene OE screen" if any(verdict) else "FAIL: stop, propose FM-4 to Ed")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["build", "analyze"])
    ap.add_argument("--counts")
    ap.add_argument("--universe", default=str(ROOT / "helical-ibd/features/universe.csv"))
    ap.add_argument("--labels", default=str(ROOT / "archive/v1/helical-ibd/results/prior_clinical_ot.csv"))
    ap.add_argument("--vocab", default=str(ROOT / "data/external/gf_czi/token_dictionary.json"))
    ap.add_argument("--npy")
    ap.add_argument("--emb")
    ap.add_argument("--axis-module", default=str(ROOT / "archive/v1/helical-ibd/analysis"))
    ap.add_argument("--tag", default="control", help="'control' or e.g. 'screen'; sets the output file names")
    ap.add_argument("--screen-genes", help="screen mode: CSV with ensembl_id (e.g. the learner's bucket-1 top 300)")
    ap.add_argument("--exclude-done", nargs="*", help="geneset CSV(s) of genes already perturbed on the same panels")
    ap.add_argument("--n-random", type=int, default=100)
    a = ap.parse_args()
    if a.tag != "control":
        OUT_H5AD = ROOT / f"data/fm2/oe_{a.tag}_3types.h5ad"
        OUT_GENES = ROOT / f"helical-ibd/results/fm2/oe_{a.tag}_genesets.csv"
        OUT_SCORES = ROOT / f"helical-ibd/results/fm2/oe_{a.tag}_scores.csv"
    build(a) if a.step == "build" else analyze(a)
