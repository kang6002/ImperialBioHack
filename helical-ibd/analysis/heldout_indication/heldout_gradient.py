"""Held-out indication gradient: the UC test plus controls further from IBD. REPORT ONLY.

For each indication: drug targets selected by the SAME label rules as production (labels.get_known_targets, same config), minus every
CD/IBD training label, so none was used for training or tuning. Scored with the production out-of-fold scores (bucket-1 pool, as the gate).
Expected pattern if the pipeline learned gut-inflammation biology rather than "any drug target":
  UC (same disease family) > other immune-mediated diseases (psoriasis, RA, asthma) > non-immune controls (Alzheimer's, T2D, schizophrenia).
Run: python helical-ibd/analysis/heldout_indication/heldout_gradient.py --config helical-ibd/pipeline/config.yaml
"""
import argparse, sys
from pathlib import Path
import pandas as pd
from scipy.stats import hypergeom
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "pipeline"))
from common import load_config, p  # noqa: E402
from labels import get_known_targets  # noqa: E402  (evaluation only; outside pipeline/)

IND = [("ulcerative colitis", "MONDO_0005101", "same disease family"),
       ("psoriasis", "MONDO_0005083", "immune-mediated"), ("rheumatoid arthritis", "MONDO_0008383", "immune-mediated"),
       ("asthma", "MONDO_0004979", "immune-mediated"),
       ("Alzheimer disease", "MONDO_0004975", "non-immune control"), ("type 2 diabetes", "MONDO_0005148", "non-immune control"),
       ("schizophrenia", "MONDO_0005090", "non-immune control")]
ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); a = ap.parse_args()
cfg = load_config(a.config); lc = cfg["labels"]
kw = dict(cache=p(cfg, "cache_dir"), min_stage=lc["min_stage"], max_targets_per_drug=lc["max_targets_per_drug"], weights=lc["weights"],
          min_trials=lc.get("min_trials", 1), min_disease_area_share=lc.get("min_disease_area_share", 0.3),
          exclude_common_essential=lc.get("exclude_common_essential", True))
R = pd.read_csv(p(cfg, "outputs_dir") / "ranking_full.csv", index_col="ensembl_id")
dev = set(R.index[R.known_target == 1])
pool = R[R.bucket == 1].sort_values("oof_score", ascending=False); N = len(pool); top = set(pool.index[:100])
pct = pool.oof_score.rank(pct=True)
lines = ["# Held-out indication gradient (report only; no indication below was used for training or tuning)", "",
         f"Targets by the production label rules, minus all CD/IBD labels; production out-of-fold scores; bucket-1 pool ({N:,} genes); "
         f"random recall@100 = {100 / N:.3f}.", "",
         "| indication | group | held-out targets | in focus-expressed pool | in top 100 | recall@100 | fold over random | p | median percentile |",
         "|---|---|---|---|---|---|---|---|---|"]
for name, efo, grp in IND:
    held = set(get_known_targets(disease_ids=[efo], **kw)[0].ensembl_id) - dev
    hp = held & set(pool.index); K = len(hp); hits = len(hp & top)
    if K:
        rec = hits / K; pv = hypergeom.sf(hits - 1, N, K, 100); med = pct.reindex(list(hp)).median()
        names = ", ".join(sorted(R.symbol[g] for g in hp & top))
        lines.append(f"| {name} | {grp} | {len(held)} | {K} | {hits}{' (' + names + ')' if names else ''} | {rec:.3f} | "
                     f"{rec / (100 / N):.0f}× | {pv:.1g} | {med:.2f} |")
    else:
        lines.append(f"| {name} | {grp} | {len(held)} | 0 | - | - | - | - | - |")
out = Path(__file__).parent / "heldout_gradient.md"; out.write_text("\n".join(lines) + "\n"); print("\n".join(lines))
