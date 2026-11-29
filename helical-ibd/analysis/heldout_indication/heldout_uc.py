"""Held-out indication test (the Helical benchmark's 'development vs held-out indication' design, applied to our pipeline). REPORT ONLY.

Development indication: Crohn's disease + IBD (the production labels; every threshold was set on these).
Held-out indication:     ulcerative colitis (MONDO_0005101), never used for training or tuning.
Held-out targets = UC drug targets selected by the SAME label rules (labels.get_known_targets, same config), minus any gene that is
already a CD/IBD label. These genes were unlabelled during training, so their production out-of-fold scores are unbiased for this test.
Metric = recall@100 in the bucket-1 pool (the gate's pool), vs random (hypergeometric p) and the shipped top 100.
Run: python helical-ibd/analysis/heldout_indication/heldout_uc.py --config helical-ibd/pipeline/config.yaml
"""
import argparse, sys
from pathlib import Path
import pandas as pd
from scipy.stats import hypergeom
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "pipeline"))
from common import load_config, p  # noqa: E402
from labels import get_known_targets  # noqa: E402  (labels -> evaluation only; this script is outside pipeline/, never a feature)

ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); a = ap.parse_args()
cfg = load_config(a.config); lc = cfg["labels"]
kw = dict(cache=p(cfg, "cache_dir"), min_stage=lc["min_stage"], max_targets_per_drug=lc["max_targets_per_drug"], weights=lc["weights"],
          min_trials=lc.get("min_trials", 1), min_disease_area_share=lc.get("min_disease_area_share", 0.3),
          exclude_common_essential=lc.get("exclude_common_essential", True))
dev = set(get_known_targets(disease_ids=cfg["disease"]["label_disease_ids"], **kw)[0].ensembl_id)
uc = get_known_targets(disease_ids=["MONDO_0005101"], **kw)[0]
held = set(uc.ensembl_id) - dev
od = p(cfg, "outputs_dir")
R = pd.read_csv(od / "ranking_full.csv", index_col="ensembl_id")
assert set(R.index[R.known_target == 1]) == dev, "CD/IBD labels differ from the production run"
pool = R[R.bucket == 1].sort_values("oof_score", ascending=False)
top = set(pool.index[:100]); hp = held & set(pool.index)
hits = len(hp & top); N, K = len(pool), len(hp)
pv = hypergeom.sf(hits - 1, N, K, 100) if K else float("nan")
ship = pd.read_csv(od / "top_100.csv"); ship_hits = sorted(set(ship.gene) & set(R.symbol.reindex(list(held)).dropna()))
pct = pool.oof_score.rank(pct=True)
lines = ["# Held-out indication test: ulcerative colitis (never used for training or tuning)",
         f"- UC drug targets by the same label rules: {len(uc)}; not already CD/IBD labels: {len(held)}; in the bucket-1 pool: {K}",
         f"- recall@100 (bucket-1 pool, {N:,} genes): {hits}/{K} = {hits / K:.3f}; random expectation {100 * K / N:.2f} genes "
         f"({100 / N:.3f}); hypergeometric p = {pv:.2g}" if K else "- no held-out UC targets in the pool",
         f"- median out-of-fold percentile of held-out UC targets: {pct.reindex(list(hp)).median():.2f} (1 = top)" if K else "",
         f"- held-out UC targets in the shipped top 100: {len(ship_hits)} ({', '.join(ship_hits)})",
         f"- held-out genes: {', '.join(sorted(R.symbol.reindex(list(held)).fillna('?')))}"]
out = Path(__file__).parent / "heldout_uc.md"; out.write_text("\n".join(lines) + "\n"); print("\n".join(lines))
