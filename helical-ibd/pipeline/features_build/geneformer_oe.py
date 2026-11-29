"""FM-2 (BUILD_PLAN §3b): Geneformer single-gene overexpression -> features/geneformer_oe.csv. Owner: Hannah.

Inputs: per-gene shift tables written by `oe_control.py analyze` (control run, and the screen run once it exists). All runs share the same
seeded healthy panels and anchors, so their shifts are comparable and are simply merged (a gene perturbed in both keeps the control value).

Columns (rows = every gene in features/universe.csv):
  oe_shift_fib / oe_shift_mac / oe_shift_mono   mean per-cell shift toward the inflamed state on that cell type's Geneformer axis when the gene
                                                 is forced to the top of healthy cells' rank encoding (fibroblasts / CD163-hi macrophages /
                                                 S100A8/9+ monocytes, exploratory). NaN = gene not perturbed (NOT 0).
  oe_z_fib / oe_z_mac / oe_z_mono               the same shift as a z-score against that cell type's expression-matched RANDOM genes
                                                 (their mean and SD), so values are comparable across cell types. NaN if not perturbed.
  oe_z_max                                       max of the three z-scores (NaN if not perturbed)
  screened                                       1 if perturbed. Selection flag, NOT a learner feature (it encodes which genes were chosen;
                                                 excluded in config.yaml). The gate uses OE as a re-ranker inside the screened set (Kang's review).
No evidence-derived columns: the label status of control genes is not written here.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
CT = {"Fibroblasts": "fib", "Macrophages CD163-hi": "mac", "Monocytes S100A8/9+": "mono"}


def build(score_files: list[str], universe: pd.Series) -> pd.DataFrame:
    T = pd.concat([pd.read_csv(f).assign(_run=i) for i, f in enumerate(score_files)], ignore_index=True)
    T = T.sort_values("_run").drop_duplicates(["cell_type", "ensembl_id"], keep="first")  # earlier run (control) wins
    out = pd.DataFrame(index=pd.Index(universe, name="ensembl_id"))
    for ct, k in CT.items():
        t = T[T.cell_type == ct].set_index("ensembl_id")
        rnd = t[t.role == "random"].mean_shift
        out[f"oe_shift_{k}"] = t.mean_shift.reindex(out.index)
        out[f"oe_z_{k}"] = ((t.mean_shift - rnd.mean()) / rnd.std(ddof=1)).reindex(out.index)
    out["oe_z_max"] = out[[f"oe_z_{k}" for k in CT.values()]].max(axis=1, skipna=True)
    out["screened"] = out[[f"oe_shift_{k}" for k in CT.values()]].notna().any(axis=1).astype(int)
    return out.reset_index()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--scores", nargs="+", default=[str(ROOT / "helical-ibd/results/fm2/oe_control_scores.csv")])
    p.add_argument("--universe", default=str(ROOT / "helical-ibd/features/universe.csv"))
    p.add_argument("--out", default=str(ROOT / "helical-ibd/features/geneformer_oe.csv"))
    a = p.parse_args()
    X = build([s for s in a.scores if Path(s).exists()], pd.read_csv(a.universe, usecols=["ensembl_id"]).ensembl_id)
    X.to_csv(a.out, index=False, float_format="%.5g")
    print(f"wrote {a.out}: {len(X)} rows; screened genes: {int(X.screened.sum())}")


if __name__ == "__main__":
    main()
