"""Prototype: BROADER training labels so the learner stops learning only "extracellular signalling molecule" (Hannah's request).
Owner: Hannah's agent. Uses Devin's pipeline code READ-ONLY (labels.get_known_targets, gate.run_setting); writes only to this folder.

Label sets (all programmatic, general rules; evidence enters ONLY as labels, never features; J1/J2):
  base      production labels (CD + IBD clinical targets; Devin's rules)
  +multi    + CD/IBD clinical targets of drugs hitting up to 4 targets (e.g. pan-JAK tofacitinib -> JAK2, JAK3), same graded weights
            (IBD evidence only; Hannah: no related diseases)
  +gen      + strong Open Targets GENETIC association with CD/IBD (datatype 'genetic_association' >= GEN_MIN), weight GEN_W
  +rel+gen  both
  x balanced  each label's weight / number of labels sharing its main protein class (so one mechanism class can't dominate)
Evaluation (TKER-3): trained on each set, scored ONLY on held-out production CD+IBD labels, family-grouped out-of-fold, SEEDS seeds.
Also reports the top-100 composition (ligand/receptor share, protein-class spread) and flagship ranks.

Usage: python broaden_labels.py build | eval [--seeds 5]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helical-ibd/pipeline"))
from common import http_json, load_config, p  # noqa: E402

HERE = Path(__file__).parent
GEN_W, GEN_MIN = 0.3, 0.5
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
GEN_Q = """query($id:String!,$i:Int!){disease(efoId:$id){name associatedTargets(page:{index:$i,size:500}){count
 rows{target{id approvedSymbol} datatypeScores{id score}}}}}"""
FLAGSHIP = ["TNF", "IL23A", "IL12B", "ITGB7", "ITGA4", "JAK1", "JAK2", "JAK3", "TYK2", "S1PR1", "PDE4B", "IL6", "IL1B", "NOD2", "RIPK2"]


def genetic(disease_ids, cache: Path) -> pd.DataFrame:
    rows = []
    for did in disease_ids:
        f = cache / f"ot_genetic_{did}.json"
        if f.exists():
            data = json.load(open(f))
        else:
            data, i = [], 0
            while True:
                d = http_json(OT_URL, {"query": GEN_Q, "variables": {"id": did, "i": i}})["data"]["disease"]["associatedTargets"]
                data += d["rows"]; i += 1
                if i * 500 >= d["count"] or i >= 20:
                    break
            json.dump(data, open(f, "w"))
        for r in data:
            g = {x["id"]: x["score"] for x in r["datatypeScores"]}.get("genetic_association", 0.0)
            rows.append({"ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"], "gen": g})
    return pd.DataFrame(rows).groupby(["ensembl_id", "symbol"], as_index=False).gen.max()


def build():
    from labels import get_known_targets
    cfg = load_config(ROOT / "helical-ibd/pipeline/config.yaml"); lc = cfg["labels"]; cache = p(cfg, "cache_dir"); cache.mkdir(parents=True, exist_ok=True)
    kw = dict(cache=cache, min_stage=lc["min_stage"], max_targets_per_drug=lc["max_targets_per_drug"], weights=lc["weights"],
              min_trials=lc.get("min_trials", 1), min_disease_area_share=lc.get("min_disease_area_share", 0.3),
              exclude_common_essential=lc.get("exclude_common_essential", True))
    base = pd.read_csv(ROOT / "helical-ibd/outputs/labels.csv")
    kw4 = {**kw, "max_targets_per_drug": 4}
    rel = get_known_targets(disease_ids=cfg["disease"]["label_disease_ids"], **kw4)[0]
    rel = rel[~rel.ensembl_id.isin(base.ensembl_id)].assign(source="multi-target IBD drugs")
    gen = genetic(cfg["disease"]["label_disease_ids"], cache)
    gen = gen[(gen.gen >= GEN_MIN) & ~gen.ensembl_id.isin(base.ensembl_id) & ~gen.ensembl_id.isin(rel.ensembl_id)]
    gen = pd.DataFrame({"ensembl_id": gen.ensembl_id, "tier": 3, "weight": GEN_W, "source": "genetics", "symbol": gen.symbol, "gen": gen.gen})
    base = base.assign(source="clinical CD/IBD")
    allr = pd.concat([base, rel, gen], ignore_index=True)
    allr.to_csv(HERE / "label_sets.csv", index=False)
    s2e = pd.read_csv(ROOT / "helical-ibd/outputs/ranking_full.csv").set_index("ensembl_id").symbol
    for src, t in allr.groupby("source"):
        print(f"{src}: {len(t)} genes | e.g. " + ", ".join(s2e.reindex(t.ensembl_id).dropna().head(25)))


def balanced(lab: pd.DataFrame, pc: pd.DataFrame) -> pd.DataFrame:
    """weight / n labels sharing the gene's main protein class (most specific = rarest column it belongs to); no class -> own group."""
    cols = [c for c in pc.columns if c.startswith("pc_")]
    size = pc[cols].sum()
    def main_cls(e):
        if e not in pc.index:
            return "none:" + e
        on = [c for c in cols if pc.at[e, c] == 1]
        return min(on, key=lambda c: size[c]) if on else "none:" + e
    cls = lab.ensembl_id.map(main_cls)
    n = cls.map(cls.value_counts())
    out = lab.copy(); out["weight"] = out.weight / n * n.mean()  # keep the average weight unchanged
    return out


def evaluate(seeds: int):
    import gate, run, learner  # noqa: F401
    import re
    cfg = load_config(ROOT / "helical-ibd/pipeline/config.yaml")
    cfg["output"]["scored_buckets"] = [1]
    pats = cfg["features"].get("exclude_column_patterns", [])
    bucket, lab, X, src, emb = run.load_inputs(cfg)
    prod = [c for c in X.columns if not any(re.search(pt, c) for pt in pats)]
    L = pd.read_csv(HERE / "label_sets.csv")
    pc = pd.read_csv(p(cfg, "features_dir") / "protein_class.csv").set_index("ensembl_id")
    xt = pd.read_csv(p(cfg, "features_dir") / "crosstalk.csv").set_index("ensembl_id")
    sym = pd.read_csv(ROOT / "helical-ibd/outputs/ranking_full.csv").set_index("ensembl_id").symbol
    sets = {"base": L[L.source == "clinical CD/IBD"], "+multi": L[L.source != "genetics"], "+gen": L[L.source != "multi-target IBD drugs"], "+multi+gen": L}
    strict = L[(L.source != "genetics") | (L.get("gen", 0) >= 0.8)]          # stricter genetics cut-off as a sensitivity, chosen by held-out eval
    sets["+multi+gen(>=0.8)"] = strict
    sets.update({k + " x balanced": balanced(v, pc) for k, v in list(sets.items())})
    rows = []
    for name, lt in sets.items():
        lt = lt[["ensembl_id", "tier", "weight"]].drop_duplicates("ensembl_id")
        r, s = gate.run_setting(cfg, name, X[prod], emb, bucket, lt, lab, list(range(seeds)), cfg["gate"]["n_bags"])
        top = s.sort_values(ascending=False).index[:100]
        lr = float(((xt.reindex(top).is_ligand > 0) | (xt.reindex(top).is_receptor > 0)).mean())
        pcs = pc.reindex(top)[[c for c in pc.columns if c.startswith("pc_")]].sum().gt(0).sum()
        rk = s.rank(ascending=False)
        fl = {g: int(rk[e]) for g in FLAGSHIP for e in sym[sym == g].index if e in rk.index}
        rows.append({**r, "n_train_labels": len(lt), "top100_ligand_receptor_share": lr, "top100_protein_classes": int(pcs),
                     **{f"rank_{g}": v for g, v in fl.items()}})
        print(f"{name:22s} n={len(lt):4d} recall@100 {r['recall_at_k']:.3f} [{r['recall_at_k_lo']:.3f},{r['recall_at_k_hi']:.3f}] "
              f"imp {r['imp_recall_at_k']:.3f} auprc {r['auprc']:.3f} | top100 L/R {lr:.0%}, classes {pcs} | "
              + " ".join(f"{g}:{v}" for g, v in fl.items() if g in ("TNF", "IL23A", "JAK1", "TYK2", "S1PR1", "PDE4B", "NOD2")), flush=True)
    pd.DataFrame(rows).to_csv(HERE / "eval_results.csv", index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["build", "eval"]); ap.add_argument("--seeds", type=int, default=5)
    a = ap.parse_args()
    build() if a.step == "build" else evaluate(a.seeds)
