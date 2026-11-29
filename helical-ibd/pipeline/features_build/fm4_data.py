"""FM-4 (BUILD_PLAN §3b; runs only because the FM-2 zero-shot OE control failed). Owner: Hannah.

Fine-tune Geneformer (gf-12L-40M-i2048-CZI-CellxGene) to tell HEALTHY from CD_INFLAMED focus cells, then repeat the SAME OE control
(same panels, anchors and genes as oe_control.py) with the fine-tuned model. The training label is a cell's disease state, never a drug
target, so no target evidence enters the model (circularity rule).

  donors      seeded split: 80% train donors, 20% held-out donors (validation + axis reference). Control-panel cells are excluded from training.
  train/val   all 7 focus labels, Healthy vs CD_inflamed only (CD_uninflamed dropped), balanced by condition within each label;
              capped at N_TRAIN / N_VAL cells (seeded)
  reference   held-out-donor cells of the 3 control cell types, Healthy + CD_inflamed, up to N_REF per type x condition: used to rebuild each
              cell type's healthy -> inflamed axis in the fine-tuned embedding space
  probe       the merged embedding file = the 38,100 control cells (unchanged order) + the reference cells + an exact copy of the 300 anchor
              cells. The copy must embed identically to the originals, which checks row order (the v1 reference embedding can't be used:
              it's a different model)

Usage: python fm4_data.py --counts <focus_69k.h5ad>
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[3]
FOCUS = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+", "Macrophages CCL3/4+ CXCL9/10+",
         "Monocytes S100A8/9+", "Monocytes SOD2+"]
REF_TYPES = ["Fibroblasts", "Macrophages CD163-hi", "Monocytes S100A8/9+"]
CONDS = ["Healthy", "CD_inflamed"]
N_TRAIN, N_VAL, N_REF, SEED = 20_000, 5_000, 2_500, 0
OUT = ROOT / "data/fm4"


def balanced(obs: pd.DataFrame, n: int, rng) -> pd.Index:
    """Equal cells per condition within each label, then a seeded subsample to n (keeping the per-label balance)."""
    keep = []
    for _, t in obs.groupby("label", observed=True):
        k = t.condition.value_counts().reindex(CONDS).fillna(0).min()
        for c in CONDS:
            idx = t.index[t.condition == c]
            keep.extend(rng.choice(idx, int(k), replace=False))
    keep = pd.Index(keep)
    return pd.Index(np.sort(rng.choice(keep, min(n, len(keep)), replace=False)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--control", default=str(ROOT / "data/fm2/oe_control_3types.h5ad"))
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)
    full = ad.read_h5ad(a.counts)
    obs = full.obs[["label", "condition", "individual_id", "cohort", "sex"]].astype(str)
    obs = obs[obs.label.isin(FOCUS) & obs.condition.isin(CONDS)]
    K = ad.read_h5ad(a.control)
    panel = set(K.obs.source_cell_id)
    obs = obs[~obs.index.isin(panel)]

    donors = np.array(sorted(obs.individual_id.unique()))
    held = set(rng.choice(donors, int(round(0.2 * len(donors))), replace=False))
    tr_obs, ho_obs = obs[~obs.individual_id.isin(held)], obs[obs.individual_id.isin(held)]
    tr, va = balanced(tr_obs, N_TRAIN, rng), balanced(ho_obs, N_VAL, rng)
    ref = []
    for ct in REF_TYPES:
        for c in CONDS:
            idx = ho_obs.index[(ho_obs.label == ct) & (ho_obs.condition == c)]
            ref.extend(rng.choice(idx, min(N_REF, len(idx)), replace=False))
    ref = pd.Index(np.sort(ref))
    OUT.mkdir(parents=True, exist_ok=True)

    def write(idx, name, extra=None):
        A = full[idx].copy()
        A.X = sp.csr_matrix(A.X).astype(np.int32)
        A.obs = A.obs[["label", "condition", "individual_id", "cohort", "sex"]].astype(str)
        if extra is not None:
            A.obs = A.obs.assign(**extra)
        A.write_h5ad(OUT / name, compression="gzip")
        print(f"{name}: {A.n_obs} cells | {A.obs.groupby(['label', 'condition'], observed=True).size().to_dict()}")
        return A

    write(tr, "fm4_train.h5ad")
    write(va, "fm4_val.h5ad")
    R = write(ref, "fm4_reference.h5ad", {"part": "reference"})

    # probe = control (unchanged order) + reference + copy of the anchors (row-order check)
    C = K.copy()
    C.obs = C.obs[["label", "condition", "individual_id", "cohort", "sex"]].astype(str).assign(
        part="control", arm=K.obs.arm.astype(str).values, arm_gene=K.obs.arm_gene.astype(str).values,
        source_cell_id=K.obs.source_cell_id.astype(str).values)
    R.obs = R.obs.assign(arm="", arm_gene="", source_cell_id=R.obs_names.astype(str))
    anc = C[C.obs.arm == "anchor"].copy()
    anc.obs = anc.obs.assign(part="anchor_copy")
    P = ad.concat([C, R, anc], join="outer", index_unique=None, merge="first")
    P.obs_names_make_unique()
    P.X = sp.csr_matrix(P.X).astype(np.int32)
    P.write_h5ad(OUT / "fm4_probe.h5ad", compression="gzip")
    print(f"fm4_probe.h5ad: {P.n_obs} cells = {P.obs.part.value_counts().to_dict()}")
    pd.Series(sorted(held)).to_csv(OUT / "heldout_donors.csv", index=False, header=["individual_id"])
    print(f"donors: {len(donors)} ({len(held)} held out)")


if __name__ == "__main__":
    main()
