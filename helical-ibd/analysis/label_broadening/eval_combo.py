"""Combination test (Hannah's question 05:55): broader IBD training targets x with/without the cross-talk file, on the CURRENT production
design (JCUA). Owner: Hannah's agent. Uses Devin's code read-only; writes only to this folder.

Label sets (from label_sets.csv, IBD evidence only): base | +multi+gen(>=0.8) | +multi+gen(>=0.5)
Feature sets: production (config) | production minus crosstalk.csv
Scored ONLY on held-out production CD+IBD labels (TKER-3), family-grouped OOF. Breadth = top-100 (bucket-1 pool) ligand/receptor share,
PANTHER class count, flagship ranks.
Usage: python eval_combo.py [--seeds 5]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helical-ibd/pipeline"))
from common import load_config, p  # noqa: E402

HERE = Path(__file__).parent
FLAG = ["TNF", "IL23A", "IL12B", "JAK1", "TYK2", "PDE4B", "S1PR1", "NOD2"]


def main():
    import gate, run  # noqa: F401
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", type=int, default=5); a = ap.parse_args()
    cfg = load_config(ROOT / "helical-ibd/pipeline/config.yaml"); cfg["output"]["scored_buckets"] = [1]
    pats = cfg["features"].get("exclude_column_patterns", [])
    bucket, lab, X, src, emb = run.load_inputs(cfg)
    pex = set(cfg["features"].get("production_exclude_files", []))
    prod = [c for c in X.columns if not any(re.search(pt, c) for pt in pats) and f"{src[c]}.csv" not in pex and src[c] not in pex]
    noxt = [c for c in prod if not src[c].startswith("crosstalk")]
    L = pd.read_csv(HERE / "label_sets.csv")
    sets = {"base labels": L[L.source == "clinical CD/IBD"],
            "+multi+gen(>=0.8)": L[(L.source != "genetics") | (L.gen >= 0.8)], "+multi+gen(>=0.5)": L}
    pc = pd.read_csv(p(cfg, "features_dir") / "protein_class.csv").set_index("ensembl_id")
    xt = pd.read_csv(p(cfg, "features_dir") / "crosstalk.csv").set_index("ensembl_id")
    sym = pd.read_csv(ROOT / "helical-ibd/outputs/ranking_full.csv").set_index("ensembl_id").symbol
    rows = []
    for fname, cols in (("with cross-talk", prod), ("WITHOUT cross-talk", noxt)):
        for lname, lt in sets.items():
            lt = lt[["ensembl_id", "tier", "weight"]].drop_duplicates("ensembl_id")
            name = f"{lname} | {fname}"
            r, s = gate.run_setting(cfg, name, X[cols], emb, bucket, lt, lab, list(range(a.seeds)), cfg["gate"]["n_bags"])
            top = s.sort_values(ascending=False).index[:100]
            lr = float(((xt.reindex(top).is_ligand > 0) | (xt.reindex(top).is_receptor > 0)).mean())
            ncls = int(pc.reindex(top)[[c for c in pc.columns if c.startswith("pc_")]].sum().gt(0).sum())
            rk = s.rank(ascending=False)
            fl = {g: int(rk[e]) for g in FLAG for e in sym[sym == g].index if e in rk.index}
            rows.append({**r, "labels": lname, "features": fname, "n_train": len(lt), "top100_LR": lr, "top100_classes": ncls,
                         **{f"rank_{g}": v for g, v in fl.items()}, "top10": ", ".join(sym.reindex(top[:10]).fillna("?"))})
            print(f"{name:42s} recall@100 {r['recall_at_k']:.3f} [{r['recall_at_k_lo']:.3f},{r['recall_at_k_hi']:.3f}] imp {r['imp_recall_at_k']:.3f} "
                  f"auprc {r['auprc']:.3f} | L/R {lr:.0%} classes {ncls} | " + " ".join(f"{g}:{v}" for g, v in fl.items()), flush=True)
    pd.DataFrame(rows).to_csv(HERE / "eval_combo_results.csv", index=False)


if __name__ == "__main__":
    main()
