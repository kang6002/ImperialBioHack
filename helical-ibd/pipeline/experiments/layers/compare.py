"""Paired factorial comparison. Never promotes a model or rewrites the submission."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from components import PIPELINE
from common import load_config, p
from learner import metrics

METRICS = ("imp_recall_at_k", "recall_at_k", "auprc")


def conditions(bio, directional, protein, annotated):
    for x in (directional, protein):
        if not (bio.index.equals(x.index) and bio.columns.equals(x.columns)):
            raise ValueError("Paired models must score the same genes and seeds in the same order")
    if not bio.index.is_unique or not bio.columns.is_unique:
        raise ValueError("Duplicate genes or seeds")
    if not all(np.isfinite(x.to_numpy()).all() for x in (bio, directional, protein)):
        raise ValueError("Missing or nonfinite component scores")
    # Equal-rank combination fixed before evaluation. Lack of annotation is not evidence of poor tractability.
    mask = annotated.loc[bio.index]
    pc = protein.where(mask, axis=0).rank(pct=True).fillna(0.5)
    return {"current": bio, "A3x": directional, "A1x": (bio.rank(pct=True) + pc) / 2,
            "A3x+A1x": (directional.rank(pct=True) + pc) / 2}, pc


def compare(cfg, out):
    fd, od = p(cfg, "features_dir"), p(cfg, "outputs_dir")
    pc = pd.read_csv(fd / "protein_class.csv", index_col=0).filter(regex=r"^(pc|cc)_")
    annotated = pc.ne(0).any(axis=1)
    lab = pd.read_csv(od / "labels.csv").set_index("ensembl_id")
    y = pd.Series(1, index=lab.index)
    k = cfg["gate"]["top_k"]
    n = cfg["output"]["N"]

    def load(scope, seeds):
        dfs = [pd.read_csv(out / f"{model}_{scope}.csv.gz", index_col=0)
               for model in ("biology", "directional", "protein")]
        if list(dfs[0].columns) != [f"seed_{s}" for s in seeds]:
            raise ValueError(f"{scope}: unexpected seed set")
        return conditions(*dfs, annotated)

    gate, _ = load("gate", range(cfg["gate"]["seeds"]))
    rows = []
    for name, S in gate.items():
        for seed in S:
            m = metrics(S[seed], y, lab.tier, S.index, k)
            rows.append({"setting": name, "seed": seed, **{key: m[key] for key in METRICS}})
    per = pd.DataFrame(rows).set_index(["setting", "seed"])
    paired = []
    baseline = per.loc["current"]
    references = pd.read_csv(od / "gate_results.csv")
    ref = references[references.setting.str.startswith("PRODUCTION (config):")].squeeze()
    if not np.allclose(baseline.mean().loc[list(METRICS)], ref[list(METRICS)].astype(float), atol=1e-8, rtol=0):
        raise ValueError("Baseline does not reproduce the committed gate; do not interpret differences")
    for name, comparator in [("A3x", "current"), ("A1x", "current"), ("A3x+A1x", "current"),
                             ("A3x+A1x", "A3x"), ("A3x+A1x", "A1x")]:
        delta = per.loc[name] - per.loc[comparator]
        for key in METRICS:
            d = delta[key]
            paired.append(dict(setting=name, comparator=comparator, metric=key, delta=d.mean(),
                               lo=d.quantile(.025), hi=d.quantile(.975), positive=int(d.gt(0).sum()), seeds=len(d)))
    per.to_csv(out / "per_seed_metrics.csv")
    per.groupby(level="setting", sort=False).mean().to_csv(out / "mean_metrics.csv")
    pd.DataFrame(paired).to_csv(out / "paired_deltas.csv", index=False)

    atlas, pc_pct = load("atlas", cfg["learner"]["seeds"])
    current = pd.read_csv(od / "ranking_full.csv", index_col=0)
    scores = current[["symbol", "bucket", "eligible"]].copy()
    scores["has_class_or_location"] = annotated
    scores["protein_proxy_percentile"] = pc_pct.mean(axis=1).where(annotated)
    scores["biology_percentile"] = atlas["current"].rank(pct=True).mean(axis=1)
    scores["directional_biology_percentile"] = atlas["A3x"].rank(pct=True).mean(axis=1)
    data = pd.read_csv(out / "directional.csv", index_col=0)
    scores = scores.join(data, validate="one_to_one")
    if not np.allclose(atlas["current"].mean(axis=1).loc[current.index], current.oof_score, atol=1e-7, rtol=0):
        raise ValueError("Atlas baseline scores do not reproduce production")
    expected = list(pd.read_csv(od / f"top_{n}.csv").gene)
    baseline_ids = set(current.index[current.in_top])
    lr = pd.read_csv(fd / "crosstalk.csv", index_col=0)[["is_ligand", "is_receptor"]].any(axis=1)
    composition = []
    for name, S in atlas.items():
        scores[f"{name}_score"] = S.mean(axis=1)
        eligible = scores.index[scores.eligible]
        order = scores.loc[eligible].sort_values(f"{name}_score", ascending=False, kind="stable").index
        scores.loc[order, f"{name}_rank"] = np.arange(len(order)) + 1
        top = order[:n]
        if name == "current" and list(scores.loc[top, "symbol"]) != expected:
            raise ValueError("Atlas baseline does not reproduce the ordered production list")
        composition.append(dict(setting=name, known=int(top.isin(lab.index).sum()),
                                ligand_receptor=int(lr.loc[top].sum()), production_overlap=len(baseline_ids & set(top))))
    scores.to_csv(out / "component_scores.csv.gz", index_label="ensembl_id")
    top = scores.loc[current.in_top].sort_values("current_rank")
    top.to_csv(out / "production_top100_components.csv", index_label="ensembl_id")
    pd.DataFrame(composition).to_csv(out / "top_comparison.csv", index=False)
    print(pd.DataFrame(paired).query("metric == 'imp_recall_at_k'").to_string(index=False))
    print(pd.DataFrame(composition).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--config", type=Path, default=PIPELINE / "config.yaml")
    args = ap.parse_args()
    compare(load_config(args.config), args.out)
