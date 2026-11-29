"""FM-3 (BUILD_PLAN §3b): disease-context gene embeddings -> features/geneformer_context_shift.csv. Owner: Hannah.

Geneformer (gf-12L-40M-i2048-CZI-CellxGene, the same checkpoint as FM-1, the axis and FM-2) is run LOCALLY on our own cells. Each gene gets
a contextual embedding inside every cell where it's among the cell's top-2048 ranked genes. Per focus cell type, we compare the gene's mean
contextual embedding in HEALTHY vs CD_INFLAMED cells. A gene whose context changes a lot with disease is "rewired" in that cell type.
No labels of any kind (drug, target or evidence) are used, so there is no circularity.

Encoding (reproduces helical's GeneformerTokenizer for v1 models): counts / cell total x 10,000 / gene's non-zero median (Genecorpus
median, `gene_median_dictionary.json`), non-zero genes ranked high -> low, first 2048 tokens; no CLS/EOS for v1. Embedding layer: the
penultimate hidden layer (Geneformer's recommendation for gene embeddings; the final layer is closest to the pretraining objective).

Cells: per cell type x condition, N_CELLS cells (seeded), at most MAX_PER_DONOR per donor so many donors contribute.
Per gene g and cell type k (only genes seen in >= MIN_N cells in BOTH conditions; else 0 + tested flag 0):
  ctx_shift_k   1 - cos(mean embedding in healthy cells, mean in inflamed cells)
  ctx_null_k    the same between two random halves of the pooled cells (same sizes): the sampling-noise level for that gene
  ctx_excess_k  ctx_shift_k - ctx_null_k (> 0 = more change with disease than chance)
  ctx_tested_k  1 if computed
plus ctx_excess_max. Rows = every gene in features/universe.csv.

Usage (needs torch + transformers; ~/biohack-helical/.venv-fm3):
  python geneformer_context_shift.py --counts <focus_69k.h5ad> [--n-cells 300]
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from transformers import BertModel

ROOT = Path(__file__).resolve().parents[3]
CKPT = ROOT / "data/external/gf_czi"
CELL_TYPES = {"Fibroblasts": "fib", "Macrophages CD163-hi": "mac", "Monocytes S100A8/9+": "mono"}
CONDS = ("Healthy", "CD_inflamed")
MAX_LEN, MAX_PER_DONOR, MIN_N, SEED, BATCH = 2048, 10, 10, 0, 8


def sample_cells(obs: pd.DataFrame, ct: str, cond: str, n: int, rng) -> np.ndarray:
    t = obs[(obs.label == ct) & (obs.condition == cond)]
    t = t.groupby("individual_id", group_keys=False).apply(lambda d: d.sample(min(len(d), MAX_PER_DONOR), random_state=int(rng.integers(1e9))))
    idx = t.index.values
    return np.sort(rng.choice(idx, min(n, len(idx)), replace=False))


def encode(X: sp.csr_matrix, ens: np.ndarray, tok: dict, med: dict) -> list[np.ndarray]:
    """Rank-value encode each cell (row of raw counts) into Geneformer token ids."""
    keep = np.array([e in tok and e in med for e in ens])
    cols = np.flatnonzero(keep)
    tid = np.array([tok[e] for e in ens[cols]])
    mvec = np.array([med[e] for e in ens[cols]], dtype=np.float64)
    out = []
    for r in range(X.shape[0]):
        row = X.getrow(r)
        tot = row.sum()
        sub = row[:, cols].toarray().ravel().astype(np.float64)
        nz = np.flatnonzero(sub)
        v = sub[nz] / tot * 10_000 / mvec[nz]
        order = nz[np.argsort(-v, kind="stable")][:MAX_LEN]
        out.append(tid[order])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--n-cells", type=int, default=300)
    ap.add_argument("--universe", default=str(ROOT / "helical-ibd/features/universe.csv"))
    ap.add_argument("--out", default=str(ROOT / "helical-ibd/features/geneformer_context_shift.csv"))
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)
    dev = "mps" if torch.backends.mps.is_available() else "cpu"
    model = BertModel.from_pretrained(CKPT, add_pooling_layer=False).to(dev).eval()
    tok = {k: v for k, v in json.load(open(CKPT / "token_dictionary.json")).items() if k.startswith("ENSG")}
    med = json.load(open(CKPT / "gene_median_dictionary.json"))
    inv = {v: k for k, v in tok.items()}
    V, D = max(tok.values()) + 1, model.config.hidden_size

    full = ad.read_h5ad(a.counts)
    ens = full.var["gene_ids"].astype(str).values
    obs = full.obs[["label", "condition", "individual_id"]].astype(str)
    U = pd.read_csv(a.universe, usecols=["ensembl_id"]).ensembl_id
    out = pd.DataFrame(index=pd.Index(U, name="ensembl_id"))

    for ct, k in CELL_TYPES.items():
        t0 = time.time()
        cells = {c: sample_cells(obs, ct, c, a.n_cells, rng) for c in CONDS}
        allc = np.concatenate([cells[c] for c in CONDS])
        half = rng.permutation(len(allc)) < len(cells[CONDS[0]])  # null split with the same group sizes
        grp = {"H": np.r_[np.ones(len(cells[CONDS[0]]), bool), np.zeros(len(cells[CONDS[1]]), bool)], "A": half}
        X = sp.csr_matrix(full[allc].X)
        toks = encode(X, ens, tok, med)
        S = {g: np.zeros((V, D)) for g in ("H", "I", "A", "B")}
        N = {g: np.zeros(V) for g in ("H", "I", "A", "B")}
        with torch.no_grad():
            for b in range(0, len(toks), BATCH):
                bt = toks[b:b + BATCH]
                L = max(len(x) for x in bt)
                ids = torch.zeros((len(bt), L), dtype=torch.long)
                att = torch.zeros((len(bt), L), dtype=torch.long)
                for j, x in enumerate(bt):
                    ids[j, :len(x)] = torch.as_tensor(x); att[j, :len(x)] = 1
                hs = model(input_ids=ids.to(dev), attention_mask=att.to(dev), output_hidden_states=True).hidden_states[-2]
                hs = hs.float().cpu().numpy()
                for j, x in enumerate(bt):
                    i = b + j
                    e = hs[j, :len(x)]
                    for g, (inside, outside) in {"H": ("H", "I"), "A": ("A", "B")}.items():
                        dst = inside if grp[g][i] else outside
                        np.add.at(S[dst], x, e); N[dst][x] += 1
        print(f"{ct}: {len(cells['Healthy'])} healthy + {len(cells['CD_inflamed'])} inflamed cells "
              f"from {obs.loc[allc, 'individual_id'].nunique()} donors, {time.time() - t0:.0f}s on {dev}")

        def dist(g1, g2):
            ok = (N[g1] >= MIN_N) & (N[g2] >= MIN_N)
            m1 = S[g1][ok] / N[g1][ok, None]; m2 = S[g2][ok] / N[g2][ok, None]
            cos = (m1 * m2).sum(1) / (np.linalg.norm(m1, axis=1) * np.linalg.norm(m2, axis=1))
            return pd.Series(1 - cos, index=[inv.get(t, "") for t in np.flatnonzero(ok)])
        sh, nu = dist("H", "I"), dist("A", "B")
        out[f"ctx_shift_{k}"] = sh.reindex(out.index)
        out[f"ctx_null_{k}"] = nu.reindex(out.index)
        out[f"ctx_excess_{k}"] = out[f"ctx_shift_{k}"] - out[f"ctx_null_{k}"]
        out[f"ctx_tested_{k}"] = out[f"ctx_excess_{k}"].notna().astype(int)
        print(f"  genes tested: {int(out[f'ctx_tested_{k}'].sum())}; median shift {sh.median():.4f} vs null {nu.median():.4f}")
    ex = [f"ctx_excess_{k}" for k in CELL_TYPES.values()]
    out["ctx_excess_max"] = out[ex].max(axis=1)
    out = out.fillna(0.0)
    out.reset_index().to_csv(a.out, index=False, float_format="%.5g")
    print(f"wrote {a.out}: {len(out)} rows x {out.shape[1]} columns")


if __name__ == "__main__":
    main()
