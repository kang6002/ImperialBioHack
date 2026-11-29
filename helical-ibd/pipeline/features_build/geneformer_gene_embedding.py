"""FM-1 (BUILD_PLAN §3b, A2): Geneformer gene embeddings -> features/geneformer_gene_embedding_pca16.csv and _pca64.csv. Owner: Hannah.

Model: gf-12L-40M-i2048-CZI-CellxGene, the SAME checkpoint used for the disease axis (v1 axis.py) and the OE perturbations, so the pipeline
uses one foundation model throughout. Files come from Helical's public bucket (the URLs the `helical` package itself uses) and are cached in
data/external/gf_czi/ (gitignored).

What a gene embedding is: Geneformer represents each gene token by a learned 512-number vector (bert.embeddings.word_embeddings). It was
learned during self-supervised pretraining on single-cell transcriptomes (rank-value encoded cells), with no disease or drug labels. Genes that
behave alike across cells end up with similar vectors.

Processing (unsupervised, no labels anywhere, so no leakage):
  1. take the vectors of universe genes that are in the model vocabulary (has_embedding = 1);
  2. PCA fitted on those genes only -> top k components (k = 16 and 64; the gate picks, TKER-7);
  3. genes without an embedding get 0 on every component (= the PCA mean, i.e. neutral) and has_embedding = 0.
The learner (Kang, S4) turns these components into an in-fold similarity to the training positives.

Rows = every gene in features/universe.csv. Columns = ensembl_id, gf_emb<k>_pc1..pc<k>, has_embedding. No evidence-derived columns.
Weights are read with a minimal safetensors parser (header JSON + raw float32), so no torch is needed.
"""
from __future__ import annotations

import argparse
import json
import struct
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[3]
MODEL = "gf-12L-40M-i2048-CZI-CellxGene"
BUCKET = "https://helicalpackage.s3.eu-west-2.amazonaws.com/geneformer/v1"
FILES = {"token_dictionary.json": f"{BUCKET}/token_dictionary.json",
         "config.json": f"{BUCKET}/{MODEL}/config.json",
         "model.safetensors": f"{BUCKET}/{MODEL}/model.safetensors"}
TENSOR = "bert.embeddings.word_embeddings.weight"


def fetch(cache: Path) -> None:
    cache.mkdir(parents=True, exist_ok=True)
    for name, url in FILES.items():
        if not (cache / name).exists():
            print(f"downloading {url}")
            urllib.request.urlretrieve(url, cache / name)


def read_tensor(path: Path, name: str) -> np.ndarray:
    with open(path, "rb") as f:
        n = struct.unpack("<Q", f.read(8))[0]
        header = json.loads(f.read(n))
        meta = header[name]
        if meta["dtype"] != "F32":
            raise SystemExit(f"unexpected dtype {meta['dtype']}")
        a, b = meta["data_offsets"]
        f.seek(8 + n + a)
        return np.frombuffer(f.read(b - a), dtype="<f4").reshape(meta["shape"]).copy()


def build(universe: pd.Series, cache: Path, ks: list[int], seed: int) -> dict[int, pd.DataFrame]:
    fetch(cache)
    tok = json.load(open(cache / "token_dictionary.json"))
    E = read_tensor(cache / "model.safetensors", TENSOR)
    has = universe.isin(tok).values
    ids = [tok[g] for g in universe[has]]
    X = E[ids]
    out = {}
    for k in ks:
        pca = PCA(n_components=k, random_state=seed).fit(X)
        Z = np.zeros((len(universe), k), dtype=np.float32)
        Z[has] = pca.transform(X)
        df = pd.DataFrame(Z, columns=[f"gf_emb{k}_pc{i + 1}" for i in range(k)])
        df.insert(0, "ensembl_id", universe.values)
        df["has_embedding"] = has.astype(int)
        out[k] = df
        print(f"PCA{k}: explained variance {pca.explained_variance_ratio_.sum():.3f}")
    print(f"embedding table {E.shape}; universe genes with an embedding: {has.sum()} / {len(universe)}")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--universe", default=str(ROOT / "helical-ibd/features/universe.csv"))
    p.add_argument("--cache", default=str(ROOT / "data/external/gf_czi"))
    p.add_argument("--out-dir", default=str(ROOT / "helical-ibd/features"))
    p.add_argument("--k", type=int, nargs="+", default=[16, 64])
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    U = pd.read_csv(a.universe, usecols=["ensembl_id"]).ensembl_id
    for k, df in build(U, Path(a.cache), a.k, a.seed).items():
        f = Path(a.out_dir) / f"geneformer_gene_embedding_pca{k}.csv"
        df.to_csv(f, index=False, float_format="%.5g")
        print(f"wrote {f}: {len(df)} rows x {df.shape[1] - 1} columns")


if __name__ == "__main__":
    main()
