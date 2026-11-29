"""Novelty-weighted variant of the shipped ranking. REPORT ONLY: the shipped list is unchanged.

Rule (general, no gene named): every gene that is NOT a training label gets its production score multiplied by (1 + w).
Equivalently, training labels are down-weighted. Ranked inside the shipped pool (ranking_full.csv: keep & eligible).
For each w it reports:
  - training labels left in the top 100, and their ranks;
  - overlap with the shipped top 100, and which genes enter and leave;
  - held-out UC targets in the top 100 (never labels, so this is the one available check on NOVEL discovery);
  - Helical-blog benchmark recovery@100 (OT top 5% without RNA; needs the cache written by benchmark_ot/helical_style_benchmark.py).
Run: python helical-ibd/analysis/novelty_weighting/novelty_variant.py --config helical-ibd/pipeline/config.yaml
"""
import argparse, json, math, sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helical-ibd/pipeline"))
from common import load_config, p  # noqa: E402
from labels import get_known_targets  # noqa: E402  (evaluation only; this script is outside pipeline/)

ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); a = ap.parse_args()
cfg = load_config(a.config); lc = cfg["labels"]; od = p(cfg, "outputs_dir")
R = pd.read_csv(od / "ranking_full.csv", index_col="ensembl_id")
pool = R[R.keep.astype(bool) & R.eligible.astype(bool)].copy()
shipped = list(pool.sort_values("score", ascending=False).index[:100])
assert [R.symbol[g] for g in shipped] == list(pd.read_csv(od / "top_100.csv").gene), "pool does not reproduce the shipped top 100"

kw = dict(cache=p(cfg, "cache_dir"), min_stage=lc["min_stage"], max_targets_per_drug=lc["max_targets_per_drug"], weights=lc["weights"],
          min_trials=lc.get("min_trials", 1), min_disease_area_share=lc.get("min_disease_area_share", 0.3),
          exclude_common_essential=lc.get("exclude_common_essential", True))
dev = set(R.index[R.known_target == 1])
uc_held = set(get_known_targets(disease_ids=["MONDO_0005101"], **kw)[0].ensembl_id) - dev

W = {"europepmc": 0.2, "expression_atlas": 0.2, "impc": 0.2}
HALF = {"progeny", "slapenrich", "sysbio", "cancer_biomarkers", "ot_crispr", "ot_crispr_validation", "encore", "crispr_screen"}
def hsum(ds):
    v = sorted((W.get(x["id"], 0.5 if x["id"] in HALF else 1.0) * x["score"] for x in ds if x["id"] != "expression_atlas"), reverse=True)
    return sum(s / (k + 1) ** 2 for k, s in enumerate(v)) / (math.pi ** 2 / 6)
H = pd.read_csv(ROOT / "data/external/hgnc_complete_set.txt", sep="\t", usecols=["locus_group", "ensembl_gene_id"], dtype=str)
PC = set(H[(H.locus_group == "protein-coding gene")].ensembl_gene_id.dropna()); k = round(0.05 * len(PC))
gt = {}
for name, efo in (("CD", "MONDO_0005011"), ("IBD", "MONDO_0005265")):
    f = ROOT / f"data/opentargets_cache/assoc_{efo}.json"
    rows = json.loads(f.read_text())
    s = pd.Series({r["target"]["id"]: hsum(r["datasourceScores"]) for r in rows}); s = s[s.index.isin(PC)].sort_values(ascending=False)
    gt[name] = set(s.index[:k])

lines = ["# Novelty-weighted variant (report only; shipped list unchanged)", "",
         "Rule: score × (1 + w) for every non-training gene, ranked in the shipped pool. w = 0 is the shipped list.", "",
         "| w | labels in top 100 | label ranks | overlap with shipped | held-out UC targets in top 100 | blog benchmark CD / IBD |",
         "|---|---|---|---|---|---|"]
detail = []
for w in (0.0, 0.002, 0.005, 0.01, 0.02, 0.05):
    sc = pool.score * (1 + w * (pool.known_target == 0))
    top = list(sc.sort_values(ascending=False).index[:100])
    lab_ranks = [i + 1 for i, g in enumerate(top) if g in dev]
    uc = sorted(R.symbol[g] for g in top if g in uc_held)
    lines.append(f"| {w} | {len(lab_ranks)} | {', '.join(map(str, lab_ranks)) or '-'} | {len(set(top) & set(shipped))}/100 | "
                 f"{len(uc)} ({', '.join(uc)}) | {len(set(top) & gt['CD'])} / {len(set(top) & gt['IBD'])} |")
    if w:
        out_ = [R.symbol[g] for g in shipped if g not in top]; in_ = [R.symbol[g] for g in top if g not in shipped]
        detail.append(f"- **w = {w}:** leave: {', '.join(out_) or 'none'} | enter: {', '.join(in_) or 'none'}")
lines += ["", "## Genes leaving and entering, by w"] + detail + ["",
          "Note: held-out validation measures recovery of KNOWN targets, so it cannot choose w. The UC column is the only check on new "
          "discoveries, and it is small (18 genes in the pool)."]
out = Path(__file__).parent / "novelty_variant.md"; out.write_text("\n".join(lines) + "\n"); print("\n".join(lines))
