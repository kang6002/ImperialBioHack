"""Paired gate test of the gut-compartment layer (EPMF one rule: adopt only if the paired held-out gain's 95% CI is above 0). REPORT ONLY.

Settings (same folds, same seeds, same bucket-1 held-out set of known targets as gate_report.md):
  A  PRODUCTION (baseline, must reproduce gate_report.md)
  B  PRODUCTION + gut layer
  C  PRODUCTION, labels trainable in buckets 1+2 (gut/T-cell targets such as CCR9, IL17A, IFNG become training examples)
  D  PRODUCTION + gut layer, labels trainable in buckets 1+2
Also reports gut-mechanism gene ranks and held-out-indication recall (UC, psoriasis) per setting.
Run: python helical-ibd/analysis/gut_layer/test_gut_layer.py --config helical-ibd/pipeline/config.yaml [--seeds 20]
"""
import argparse, copy, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helical-ibd/pipeline"))
import run, learner  # noqa: E402
from contracts import circularity_check  # noqa: E402
from labels import get_known_targets  # noqa: E402  (evaluation of held-out indications only)

ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); ap.add_argument("--seeds", type=int); a = ap.parse_args()
cfg0 = run.load_config(a.config); t0 = time.time()
G = cfg0["gate"]; seeds = list(range(a.seeds or G["seeds"])); nb = G["n_bags"]
bucket, lab, X, src, emb = run.load_inputs(cfg0)
L = pd.read_csv(ROOT / "helical-ibd/results/gut_layer/gut_compartments.csv", index_col="ensembl_id").reindex(X.index).fillna(0.0)
L = L.loc[:, L.std() > 0]
circularity_check(L, {c: "gut_layer" for c in L.columns}, pd.Series(1, index=lab.ensembl_id), [])
XL = X.join(L)
pool = bucket.index[bucket == 1]
y = pd.Series(1, index=lab.ensembl_id); tier = lab.set_index("ensembl_id").tier
lc = cfg0["labels"]
kw = dict(cache=run.p(cfg0, "cache_dir"), min_stage=lc["min_stage"], max_targets_per_drug=lc["max_targets_per_drug"], weights=lc["weights"],
          min_trials=lc.get("min_trials", 1), min_disease_area_share=lc.get("min_disease_area_share", 0.3),
          exclude_common_essential=lc.get("exclude_common_essential", True))
dev = set(lab.ensembl_id)
held = {d: set(get_known_targets(disease_ids=[e], **kw)[0].ensembl_id) - dev for d, e in (("UC", "MONDO_0005101"), ("psoriasis", "MONDO_0005083"))}
GUT = ["MADCAM1", "ITGB7", "ITGA4", "CCR9", "NOD2", "ATG16L1", "MUC2", "HNF4A", "IL23R", "IL17A", "IFNG", "CD3E", "TNF", "IL1B", "LILRB2"]
sym = run.ensembl_to_symbol(cfg0); s2e = {}
for e in X.index:
    s2e.setdefault(sym.get(e, e), e)

def setting(Xs, trainable):
    cfg = copy.deepcopy(cfg0)
    cfg["labels"]["trainable_buckets"] = trainable; cfg["output"]["scored_buckets"] = sorted(set(trainable) | {1})
    S, _, _, _ = run.score(cfg, Xs, emb, bucket, lab, seeds, n_bags=nb)
    S.columns = range(S.shape[1])
    per = [learner.metrics(S[i], y, tier, pool) for i in S.columns]
    return S, np.array([m["recall_at_k"] for m in per]), np.array([m["imp_recall_at_k"] for m in per]), per[0]["n_pos"]

res = {}
for name, Xs, tr in (("A production", X, [1]), ("B + gut layer", XL, [1]), ("C trainable buckets 1+2", X, [1, 2]),
                     ("D + gut layer, trainable 1+2", XL, [1, 2])):
    res[name] = setting(Xs, tr)
    print(f"{name:32s} recall@100 {res[name][1].mean():.3f}  ({time.time() - t0:.0f}s)", flush=True)

A = res["A production"]
lines = ["# Gut-compartment layer: paired gate test (report only)", "",
         f"Same folds, {len(seeds)} seeds, {nb} bags, nested C; held-out set = the {A[3]} bucket-1 known targets (as gate_report.md). "
         f"Layer: {L.shape[1]} columns from `results/gut_layer/gut_compartments.csv`.", "",
         "| setting | recall@100 [95%] | Δ vs production [95%] (seeds > 0) | importance-weighted Δ | held-out UC / psoriasis recall@100 |",
         "|---|---|---|---|---|"]
for name, (S, r, ir, npos) in res.items():
    d, di = r - A[1], ir - A[2]
    sc = S.mean(axis=1); top = set(sc[sc.index.isin(pool)].sort_values(ascending=False).index[:100])
    hr = " / ".join(f"{len(top & (h & set(pool)))}/{len(h & set(pool))}" for h in held.values())
    lines.append(f"| {name} | {r.mean():.3f} [{np.percentile(r, 2.5):.3f}, {np.percentile(r, 97.5):.3f}] | "
                 + ("-" if name.startswith("A") else f"{d.mean():+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}] ({(d > 0).sum()}/{len(d)})")
                 + f" | {'-' if name.startswith('A') else f'{di.mean():+.3f}'} | {hr} |")
lines += ["", "## Rank of gut-mechanism and reference genes (mean out-of-fold score; within the scored pool of each setting)", "",
          "| gene | bucket | " + " | ".join(res) + " |", "|---|---|" + "---|" * len(res)]
for g in GUT:
    e = s2e.get(g)
    if e is None: continue
    cells = []
    for name, (S, *_r) in res.items():
        sc = S.mean(axis=1).sort_values(ascending=False)
        cells.append(str(int(sc.index.get_loc(e)) + 1) if e in sc.index else "not scored")
    lines.append(f"| {g} | {int(bucket.get(e, 0))} | " + " | ".join(cells) + " |")
lines += ["", "**Decision rule (EPMF):** a setting replaces production only if its paired Δ recall@100 95% CI is above 0."]
out = Path(__file__).parent / "gut_layer_test.md"; out.write_text("\n".join(lines) + "\n"); print("\n".join(lines))
