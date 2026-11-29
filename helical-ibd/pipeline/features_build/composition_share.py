"""F12 input for Harrish's S5 filters -> results/filter_inputs/composition_share.csv. Owner: Hannah. (Ed's Claude, STATUS ~04:05 / EPMF.)

Question per gene: when the pooled focus compartment (all 7 focus labels together) goes from Healthy to CD_inflamed, how much of the gene's change
comes from CELL-TYPE COMPOSITION (e.g. more neutrophil-like cells in inflamed tissue) vs a change WITHIN cell types? A gene "up in
inflammation" only because its cell type expands is a composition marker, not a regulated disease gene. v1 found the DE baseline's top 100 was
88% neutrophil-like composition genes.

Exact two-factor (Kitagawa) decomposition, per gene. For condition c in {H = Healthy, I = CD_inflamed} and focus label k:
  w_ck  = share of the focus cells in condition c that belong to label k (atlas cell counts; every focus cell was kept in subsampling)
  mu_ck = pseudobulk CPM of the gene in label k, condition c (1e6 x summed counts / summed library size)
  pooled m_c = sum_k w_ck mu_ck
  delta = m_I - m_H = sum_k wbar_k (mu_Ik - mu_Hk)   [within-label]
                    + sum_k (w_Ik - w_Hk) mubar_k   [composition]       (bars = mean of the two conditions; the identity is exact)
  composition_share = |composition| / (|composition| + |within|)  in [0, 1]

RULE, FIXED BEFORE LOOKING AT ANY RESULT (committed before the first run):
  composition_driven = 1  if  composition_share >= 0.5  AND  |pooled_log2fc| >= 1
  - 0.5: most of the change is explained by cell mix (the majority cut-off);
  - |log2FC| >= 1: the gene actually changes (2-fold, the standard DE convention), so tiny, noisy changes aren't flagged.
Harrish's filter decides how to use it (remove vs flag; clinical labels are flagged, never removed, per EPMF).

Columns: ensembl_id, pooled_cpm_healthy, pooled_cpm_inflamed, pooled_log2fc, within_effect, composition_effect, composition_share,
composition_driven, top_composition_label (the label whose abundance change contributes most). Rows = every gene in features/universe.csv.

Usage: python composition_share.py --profiles <label_profiles.npz>
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
FOCUS = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+", "Macrophages CCL3/4+ CXCL9/10+",
         "Monocytes S100A8/9+", "Monocytes SOD2+"]
SHARE_MIN, LFC_MIN = 0.5, 1.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--universe", default=str(ROOT / "helical-ibd/features/universe.csv"))
    ap.add_argument("--out", default=str(ROOT / "helical-ibd/results/filter_inputs/composition_share.csv"))
    a = ap.parse_args()
    z = np.load(a.profiles, allow_pickle=False)
    grp = pd.Series(z["groups"]).str.split(r"\|\|", regex=True, expand=True); grp.columns = ["label", "condition"]
    ens = z["ensembl"].astype(str)
    sums, lib, ncell = z["sums"], z["lib"], z["ncell"]

    mu, w = {}, {}
    for c in ("Healthy", "CD_inflamed"):
        idx = {k: np.flatnonzero((grp.label == k).values & (grp.condition == c).values)[0] for k in FOCUS}
        n = np.array([ncell[idx[k]] for k in FOCUS], dtype=float)
        w[c] = n / n.sum()
        mu[c] = np.vstack([1e6 * sums[idx[k]] / lib[idx[k]] for k in FOCUS])  # labels x genes
    print("focus-cell composition (Healthy -> CD_inflamed):")
    for k, a_, b_ in zip(FOCUS, w["Healthy"], w["CD_inflamed"]):
        print(f"  {k:32s} {a_:.3f} -> {b_:.3f}")

    mH, mI = w["Healthy"] @ mu["Healthy"], w["CD_inflamed"] @ mu["CD_inflamed"]
    wbar, mubar = (w["Healthy"] + w["CD_inflamed"]) / 2, (mu["Healthy"] + mu["CD_inflamed"]) / 2
    within = wbar @ (mu["CD_inflamed"] - mu["Healthy"])
    comp_k = (w["CD_inflamed"] - w["Healthy"])[:, None] * mubar          # per-label composition contributions
    comp = comp_k.sum(0)
    assert np.allclose(within + comp, mI - mH)                            # exact identity
    tot = np.abs(comp) + np.abs(within)
    share = np.divide(np.abs(comp), tot, out=np.zeros_like(tot), where=tot > 0)
    lfc = np.log2((mI + 1) / (mH + 1))
    top = np.array(FOCUS)[np.argmax(np.abs(comp_k), axis=0)]

    D = pd.DataFrame({"ensembl_id": ens, "pooled_cpm_healthy": mH, "pooled_cpm_inflamed": mI, "pooled_log2fc": lfc,
                      "within_effect": within, "composition_effect": comp, "composition_share": share,
                      "composition_driven": ((share >= SHARE_MIN) & (np.abs(lfc) >= LFC_MIN)).astype(int),
                      "top_composition_label": top})
    U = pd.read_csv(a.universe, usecols=["ensembl_id"])
    D = U.merge(D, on="ensembl_id", how="left")
    D.loc[D.pooled_cpm_healthy.isna(), ["composition_share", "composition_driven"]] = [0.0, 0]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    D.to_csv(a.out, index=False, float_format="%.5g")
    print(f"wrote {a.out}: {len(D)} genes; composition_driven = {int(D.composition_driven.sum())} "
          f"(rule: share >= {SHARE_MIN} and |log2FC| >= {LFC_MIN}, fixed before running)")


if __name__ == "__main__":
    main()
