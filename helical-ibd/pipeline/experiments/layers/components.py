"""Fit one component of the A1x/A3x experiment. Never writes production outputs."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

PIPELINE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PIPELINE))
from common import load_config, p
from contracts import circularity_check
from run import load_inputs, score


def split_features(cfg, component, directional=None):
    bucket, labels, X, src, embedding = load_inputs(cfg)
    if component == "protein":
        pc = pd.read_csv(p(cfg, "features_dir") / "protein_class.csv", index_col="ensembl_id")
        X = pc.loc[X.index, pc.columns.str.startswith(("pc_", "cc_"))]
        src = dict.fromkeys(X.columns, "protein_class")
        embedding = None
    elif component == "directional":
        if directional is None:
            raise ValueError("directional component needs --directional")
        D = pd.read_csv(directional, index_col="ensembl_id")
        if not D.index.is_unique or not X.index.difference(D.index).empty or not D.index.difference(X.index).empty:
            raise ValueError("directional feature IDs must match the universe exactly")
        X = X.drop(columns=[c for c in X if src[c] == "crosstalk"]).join(D, validate="one_to_one")
        src.update(dict.fromkeys(D.columns, "directional"))
    elif component != "biology":
        raise ValueError(component)
    if not np.isfinite(X.to_numpy()).all():
        raise ValueError(f"{component}: missing or nonfinite inputs")
    circularity_check(X, src, labels.set_index("ensembl_id").weight.gt(0), [Path(__file__).parent])
    return bucket, labels, X, embedding


def fit(cfg, component, out, directional=None):
    if not (p(cfg, "outputs_dir") / "labels.csv").exists():
        raise ValueError("Requires committed production labels")
    bucket, labels, X, embedding = split_features(cfg, component, directional)
    for scope, buckets, seeds, bags in [
        ("gate", cfg["labels"]["trainable_buckets"], range(cfg["gate"]["seeds"]), cfg["gate"]["n_bags"]),
        ("atlas", cfg["output"]["scored_buckets"], cfg["learner"]["seeds"], cfg["learner"]["n_bags"]),
    ]:
        cfg["output"]["scored_buckets"] = buckets
        S, _, _, _ = score(cfg, X, embedding, bucket, labels, seeds, n_bags=bags)
        S.columns = [f"seed_{s}" for s in seeds]
        S.to_csv(out / f"{component}_{scope}.csv.gz", index_label="ensembl_id")
        print(f"{component}/{scope}: {S.shape} out-of-fold scores", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("component", choices=("biology", "protein", "directional"))
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--config", type=Path, default=PIPELINE / "config.yaml")
    ap.add_argument("--directional", type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=1):
        fit(load_config(args.config), args.component, args.out, args.directional)


if __name__ == "__main__":
    main()
