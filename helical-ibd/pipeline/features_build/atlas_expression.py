"""S1 universe + atlas expression features (BUILD_PLAN S1 / features/atlas_expression.csv). Owner: Hannah.

Input: the per (label x condition) profile cache built by archive/v1/helical-ibd/analysis/profiles.py
       (pseudobulk CPM = 1e6 * sum(counts) / sum(library sizes); detection = cells with count > 0 / cells).
Output:
  features/universe.csv          ensembl_id, bucket
      bucket 1 = >= CPM_MIN CPM or >= DET_MIN detection in any focus label (all donors or inflamed donors)
      bucket 2 = not bucket 1, but passes the same threshold in some non-focus label
      bucket 3 = detected in the atlas, below threshold everywhere
      (genes never detected are not in the universe)
  features/atlas_expression.csv  ensembl_id + numeric columns (data-derived only; no evidence)

General rules only: the focus labels and thresholds are arguments (from config), nothing is per gene.
Optional --labels reports the coverage ceiling (share of known-target labels per bucket); labels never enter the features.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

FOCUS_DEFAULT = [
    "Fibroblasts",
    "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+", "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+", "Monocytes SOD2+",
]
PATHOGENIC_DEFAULT = ["Macrophages CCL3/4+ CXCL9/10+"]  # inflammatory sub-state, scored in inflamed donors
INFLAMED = "CD_inflamed"


def load_profiles(path: str):
    z = np.load(path, allow_pickle=False)
    groups = pd.Series(z["groups"]).str.split(r"\|\|", regex=True, expand=True)
    groups.columns = ["label", "condition"]
    return z["ensembl"].astype(str), groups, z["sums"], z["det"], z["lib"], z["ncell"]


def per_label(sums, det, lib, ncell, mask):
    """CPM and detection for one label, pooling the groups selected by mask."""
    s = sums[mask].sum(0); d = det[mask].sum(0)
    return 1e6 * s / lib[mask].sum(), d / ncell[mask].sum()


def build(profiles: str, focus: list[str], pathogenic: list[str], cpm_min: float, det_min: float):
    ens, grp, sums, det, lib, ncell = load_profiles(profiles)
    labels = sorted(grp.label.unique())
    missing = [f for f in focus + pathogenic if f not in labels]
    if missing:
        raise SystemExit(f"focus/pathogenic labels not in atlas: {missing}")

    cpm_all, det_all, cpm_inf, det_inf = {}, {}, {}, {}
    for lab in labels:
        m = (grp.label == lab).values
        cpm_all[lab], det_all[lab] = per_label(sums, det, lib, ncell, m)
        mi = m & (grp.condition == INFLAMED).values
        if mi.any():
            cpm_inf[lab], det_inf[lab] = per_label(sums, det, lib, ncell, mi)

    def stack(d, labs):
        return np.vstack([d[l] for l in labs if l in d])

    nonfocus = [l for l in labels if l not in focus]
    F_cpm = np.maximum(stack(cpm_all, focus).max(0), stack(cpm_inf, focus).max(0))
    F_det = np.maximum(stack(det_all, focus).max(0), stack(det_inf, focus).max(0))
    N_cpm = np.maximum(stack(cpm_all, nonfocus).max(0), stack(cpm_inf, nonfocus).max(0))
    N_det = np.maximum(stack(det_all, nonfocus).max(0), stack(det_inf, nonfocus).max(0))
    detected = sums.sum(0) > 0

    bucket = np.where((F_cpm >= cpm_min) | (F_det >= det_min), 1,
                      np.where((N_cpm >= cpm_min) | (N_det >= det_min), 2, 3))
    uni = pd.DataFrame({"ensembl_id": ens, "bucket": bucket})[detected]

    # specificity tau across all labels (all donors, log1p CPM): 1 = specific to one label, 0 = ubiquitous
    A = np.log1p(stack(cpm_all, labels))
    mx = A.max(0)
    tau = np.where(mx > 0, (1 - A / np.where(mx == 0, 1, mx)).sum(0) / (len(labels) - 1), 0.0)

    lg = lambda x: np.log10(1 + x)
    fib = [l for l in focus if l.startswith("Fibroblast")]
    mac = [l for l in focus if l.startswith("Macrophage")]
    mono = [l for l in focus if l.startswith("Monocyte")]
    X = pd.DataFrame({
        "ensembl_id": ens,
        "focus_logcpm_all": lg(stack(cpm_all, focus).max(0)),
        "focus_logcpm_inflamed": lg(stack(cpm_inf, focus).max(0)),
        "focus_det_all": stack(det_all, focus).max(0),
        "focus_det_inflamed": stack(det_inf, focus).max(0),
        "fibro_logcpm": lg(stack(cpm_all, fib).max(0)),
        "macro_logcpm": lg(stack(cpm_all, mac).max(0)),
        "mono_logcpm": lg(stack(cpm_all, mono).max(0)),
        "pathogenic_logcpm_inflamed": lg(stack(cpm_inf, pathogenic).max(0)),
        "fibro_logcpm_inflamed": lg(stack(cpm_inf, fib).max(0)),
        "nonfocus_logcpm": lg(stack(cpm_all, nonfocus).max(0)),
        "specificity_tau": tau,  # (no bucket column here: the bucket is a gate in universe.csv, not a feature; Kang's review)
    })[detected]
    return uni, X


def ceiling(uni: pd.DataFrame, labels_csv: str):
    L = pd.read_csv(labels_csv)
    stage = L.get("max_stage_specific_inhibitory")
    if stage is not None:  # archived OT pull (prior_clinical_ot.csv)
        L = L[(stage >= 2) & (L.get("agonist_only", False) != True)]  # noqa: E712
    b = L[["ensembl_id"]].merge(uni, how="left").bucket.fillna(0).astype(int)
    n = len(b)
    rows = [("bucket 1 (focus cells, trainable)", (b == 1).sum()), ("bucket 2 (other atlas cells)", (b == 2).sum()),
            ("bucket 3 (detected, below threshold)", (b == 3).sum()), ("not detected in atlas", (b == 0).sum())]
    print(f"\ncoverage ceiling, {n} known-target labels ({labels_csv}):")
    for k, v in rows:
        print(f"  {k:40s} {v:4d}  ({v / n:.0%})")
    print(f"  ceiling_focus = {(b == 1).mean():.2f}   ceiling_atlas = {(b >= 1).mean():.2f}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--profiles", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--focus", nargs="+", default=FOCUS_DEFAULT)
    p.add_argument("--pathogenic", nargs="+", default=PATHOGENIC_DEFAULT)
    p.add_argument("--cpm-min", type=float, default=10.0)
    p.add_argument("--det-min", type=float, default=0.05)
    p.add_argument("--labels", help="optional known-target CSV with ensembl_id, for the coverage-ceiling report only")
    a = p.parse_args()

    uni, X = build(a.profiles, a.focus, a.pathogenic, a.cpm_min, a.det_min)
    out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    uni.to_csv(out / "universe.csv", index=False)
    X.to_csv(out / "atlas_expression.csv", index=False, float_format="%.5g")
    print(f"universe: {len(uni)} detected genes | bucket counts: {uni.bucket.value_counts().sort_index().to_dict()}")
    print(f"atlas_expression.csv: {X.shape[0]} rows x {X.shape[1] - 1} features")
    if a.labels:
        ceiling(uni, a.labels)


if __name__ == "__main__":
    main()
