"""Rank stability of the shipped top 100 across learner seeds (Hannah's agent; analysis only, changes nothing in outputs/).

Re-scores with run.py's own score() (same config, same seeds), keeps the per-seed out-of-fold scores that run.py averages,
and ranks each seed separately inside the shipped pool (ranking_full.csv: keep & eligible). Reports, per seed, how many of
the shipped top 100 are also in that seed's top 100, and per shipped gene the spread of its rank over seeds.
Run:  python helical-ibd/analysis/rank_stability/rank_stability.py --config helical-ibd/pipeline/config.yaml
"""
import argparse, sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "pipeline"))
import run  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); a = ap.parse_args()
cfg = run.load_config(a.config)
bucket, lab, X, src, emb = run.load_inputs(cfg, False)
S, _, _, _ = run.score(cfg, X, emb, bucket, lab, cfg["learner"]["seeds"])
S.columns = range(S.shape[1])
od = run.p(cfg, "outputs_dir")
R = pd.read_csv(od / "ranking_full.csv", index_col="ensembl_id")
pool = R.index[R.keep.astype(bool) & R.eligible.astype(bool)]
top = pd.read_csv(od / "top_100.csv")
sym2id = pd.Series(R.index, index=R.symbol).loc[lambda x: ~x.index.duplicated()]
top_ids = list(sym2id.reindex(top.gene)) if "ensembl_id" not in top else list(top.ensembl_id)
assert not pd.isna(top_ids).any(), "could not map every top_100 gene to an Ensembl ID"
mean_check = S.mean(axis=1).reindex(R.index)
print("max |re-scored mean - ranking_full.oof_score| =", (mean_check - R.oof_score).abs().max(), "| rank corr", mean_check.corr(R.oof_score, method="spearman"))
ranks = S.reindex(pool).rank(ascending=False, method="first")
overlap = [(ranks[c] <= 100)[top_ids].sum() for c in ranks]
gr = ranks.loc[top_ids]
spread = pd.DataFrame({"symbol": R.symbol.reindex(top_ids), "shipped_rank": range(1, 101),
                       "median_seed_rank": gr.median(1), "min": gr.min(1), "max": gr.max(1)})
out = Path(__file__).parent
spread.to_csv(out / "rank_stability_top100.csv")
lines = [f"# Rank stability across {S.shape[1]} seeds (shipped top 100)",
         f"- shipped top-100 genes also in a single seed's top 100: median {pd.Series(overlap).median():.0f}/100, range {min(overlap)}-{max(overlap)}",
         f"- shipped top 20 in every seed's top 100: {(gr.iloc[:20].max(1) <= 100).sum()}/20",
         f"- median over the top 100 of each gene's rank range (max-min over seeds): {(gr.max(1) - gr.min(1)).median():.0f}"]
(out / "rank_stability.md").write_text("\n".join(lines) + "\n"); print("\n".join(lines))
