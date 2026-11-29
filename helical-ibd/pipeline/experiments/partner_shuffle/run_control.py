"""Refit the unchanged production learner on one real graph and 20 independent edge rewires."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from graph import features, partner_values, rewire

HERE = Path(__file__).resolve().parent
PIPELINE = HERE.parents[1]
sys.path.insert(0, str(PIPELINE))
from common import load_config, p
from contracts import circularity_check
from learner import metrics
from run import load_inputs, score

N_GRAPHS = 20
METRICS = ("imp_recall_at_k", "recall_at_k", "auprc")


def fit_job(args):
    graph_id, out = args
    cfg = load_config(PIPELINE / "config.yaml")
    if not (p(cfg, "outputs_dir") / "labels.csv").is_file():
        raise ValueError("Requires the committed labels; do not refresh production")
    bucket, lab, X, src, emb = load_inputs(cfg)
    fd = p(cfg, "features_dir")
    g = pd.read_csv(HERE / "mapped_graph.csv.gz")
    edges = set(g.itertuples(index=False, name=None))
    if len(edges) != len(g) or any(a == b for a, b in edges):
        raise ValueError("Expected a simple directed graph without self edges")
    vals = partner_values(bucket, pd.read_csv(fd / "atlas_expression.csv", index_col=0),
                          pd.read_csv(fd / "atlas_de.csv", index_col=0))
    ccols = [c for c in X if src[c] == "crosstalk"]
    real = features(edges, vals)
    pd.testing.assert_frame_equal(real, X[ccols], check_exact=True)
    audit = dict(movable_edges=None, proposed_swaps=0, accepted_swaps=0, undirected_edge_retention=1.0)
    if graph_id:
        edges, audit = rewire(edges, set(bucket.index), graph_id)
        if audit["undirected_edge_retention"] >= 0.5:
            raise ValueError("Null retained at least half the real partners; not a useful identity control")
        X[ccols] = features(edges, vals)
    seed_ids = list(range(cfg["gate"]["seeds"]))
    y = pd.Series(1, index=lab.ensembl_id)
    tier = lab.set_index("ensembl_id").tier
    circularity_check(X, src, y, [HERE])
    cfg["output"]["scored_buckets"] = [1]
    with threadpool_limits(limits=1):
        S, _, _, _ = score(cfg, X, emb, bucket, lab, seed_ids, n_bags=cfg["gate"]["n_bags"])
    rows = []
    for i, seed in enumerate(seed_ids):
        m = metrics(S.iloc[:, i], y, tier, S.index, cfg["gate"]["top_k"])
        rows.append(dict(graph_id=graph_id, model_seed=seed, **{k: m[k] for k in METRICS}))
    per = pd.DataFrame(rows)
    if graph_id == 0:
        ref = pd.read_csv(HERE.parent / "layers/results/per_seed_metrics.csv").query("setting == 'current'")
        if not (ref.seed.tolist() == [f"seed_{s}" for s in seed_ids]
                and np.allclose(per[list(METRICS)], ref[list(METRICS)], atol=1e-12, rtol=0)):
            raise ValueError("The real graph did not reproduce the production gate, seed by seed")
    per.to_csv(out / f"metrics_{graph_id:02}.csv", index=False)
    pd.DataFrame([dict(graph_id=graph_id, **audit)]).to_csv(out / f"audit_{graph_id:02}.csv", index=False)
    print(f"Completed graph {graph_id:02}; 20 model seeds, retention={audit['undirected_edge_retention']:.3f}", flush=True)


def summarize(out):
    per = pd.concat([pd.read_csv(out / f"metrics_{g:02}.csv") for g in range(N_GRAPHS + 1)], ignore_index=True)
    audit = pd.concat([pd.read_csv(out / f"audit_{g:02}.csv") for g in range(N_GRAPHS + 1)], ignore_index=True)
    seeds = range(load_config(PIPELINE / "config.yaml")["gate"]["seeds"])
    expected = pd.MultiIndex.from_product([range(N_GRAPHS + 1), seeds], names=["graph_id", "model_seed"])
    if not per.set_index(["graph_id", "model_seed"]).index.sort_values().equals(expected):
        raise ValueError("Missing or duplicated graph/seed pairs")
    if not np.isfinite(per[list(METRICS)].values).all():
        raise ValueError("Non-finite graph/seed metrics")
    real = per.query("graph_id == 0").set_index("model_seed")[list(METRICS)]
    null = per.query("graph_id != 0")
    by_graph = null.groupby("graph_id")[list(METRICS)].mean()
    by_seed = null.groupby("model_seed")[list(METRICS)].mean()
    delta = real - by_seed
    rows = []
    for k in METRICS:
        observed = real[k].mean()
        exceed = (by_graph[k] >= observed - 1e-12).sum()
        rows.append(dict(metric=k, real=observed, shuffled=by_graph[k].mean(), real_minus_shuffled=delta[k].mean(),
                         paired_lo=delta[k].quantile(.025), paired_hi=delta[k].quantile(.975),
                         seeds_better=int((delta[k] > 1e-12).sum()), graphs_matching_or_better=exceed,
                         graph_p=(1 + exceed)/(1 + len(by_graph))))
    per.to_csv(out / "per_seed.csv", index=False)
    audit.to_csv(out / "graph_audit.csv", index=False)
    by_graph.to_csv(out / "null_means.csv")
    delta.to_csv(out / "paired_seed_deltas.csv")
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "summary.csv", index=False)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(fit_job, [(g, args.out) for g in range(N_GRAPHS + 1)]))
    summarize(args.out)
