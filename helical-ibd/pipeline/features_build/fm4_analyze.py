"""FM-4 readout: the FM-2 overexpression control repeated with the FINE-TUNED Geneformer (healthy vs CD_inflamed). Owner: Hannah.

Same genes, panels, anchors and pass rule as oe_control.py (fixed before results):
  PASS = in >= 1 cell type, known targets' per-gene mean shift toward inflamed > matched random genes', one-sided Mann-Whitney
         p < 0.05/3 = 0.0167 (Bonferroni); AUROC + stratified-bootstrap 95% CI per type; monocytes exploratory.
Differences from the zero-shot readout, both forced by the new model:
  row order  checked with the exact copy of the 300 anchor cells inside the probe file (copy vs original must embed identically, r ~ 1)
  axis       per cell type, healthy and inflamed donor centroids from HELD-OUT-donor reference cells in the probe file (never trained on);
             score = projection, healthy centroid 0, inflamed 1. Sanity: held-out cell-level AUROC of that score, healthy vs inflamed.

Usage: python fm4_analyze.py --npy <probe embedding .npy>
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[3]
PROBE = ROOT / "data/fm4/fm4_probe.h5ad"
GENES = ROOT / "helical-ibd/results/fm2/oe_control_genesets.csv"
OUT = ROOT / "helical-ibd/results/fm4"
CELL_TYPES = ["Fibroblasts", "Macrophages CD163-hi", "Monocytes S100A8/9+"]
MIN_CELLS, SEED = 5, 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--npy", required=True)
    a = ap.parse_args()
    O = ad.read_h5ad(PROBE, backed="r").obs.copy().reset_index(drop=True)
    E = np.load(a.npy, allow_pickle=False).astype(np.float64)
    assert E.shape[0] == len(O), f"rows {E.shape[0]} != {len(O)}"
    S = pd.read_csv(GENES).set_index("arm_gene")
    OUT.mkdir(parents=True, exist_ok=True)

    # row-order check: anchor copies vs original anchors (same cell, same label)
    ctrl_anc = O[(O.part == "control") & (O.arm == "anchor")]
    copy = O[O.part == "anchor_copy"]
    key = lambda d: d.label.astype(str) + "|" + d.source_cell_id.astype(str)
    pos = pd.Series(ctrl_anc.index, index=key(ctrl_anc))
    r = np.array([np.corrcoef(E[i], E[pos[k]])[0, 1] for i, k in zip(copy.index, key(copy))])
    print(f"row-order check (anchor copies vs originals, n={len(r)}): r median {np.median(r):.6f}, min {r.min():.6f}")
    if np.median(r) < 0.99:
        sys.exit("STOP: anchor copies don't match the originals; row order is wrong, nothing downstream is valid")

    rows, summ, verdict = [], [], []
    rng = np.random.default_rng(SEED)
    alpha = 0.05 / len(CELL_TYPES)
    for ct in CELL_TYPES:
        ref = O[(O.part == "reference") & (O.label == ct)]
        cents = {}
        for c in ("Healthy", "CD_inflamed"):
            t = ref[ref.condition == c]
            g = t.groupby("individual_id").groups
            dm = [E[np.asarray(ix)].mean(0) for d, ix in g.items() if len(ix) >= MIN_CELLS]
            cents[c] = (np.mean(dm, 0), len(dm))
        h, i = cents["Healthy"][0], cents["CD_inflamed"][0]
        ax = i - h
        s = (E - h) @ ax / (ax @ ax)
        sane = roc_auc_score((ref.condition == "CD_inflamed").astype(int), s[ref.index])
        print(f"{ct}: axis from held-out donors (healthy {cents['Healthy'][1]}, inflamed {cents['CD_inflamed'][1]}); "
              f"held-out cell AUROC healthy vs inflamed {sane:.3f}")
        m = (O.part == "control") & (O.label == ct)
        anc = O[m & (O.arm == "anchor")]
        base = pd.Series(s[anc.index], index=anc.source_cell_id.values)
        for gname, idx in O[m & (O.arm == "oe")].groupby("arm_gene").groups.items():
            idx = np.asarray(idx)
            sh = s[idx] - base[O.source_cell_id.values[idx]].values
            rows.append({"cell_type": ct, "ensembl_id": gname, "role": S.role[gname], "symbol": S.symbol[gname],
                         "mean_shift": sh.mean(), "median_shift": np.median(sh), "frac_changed": (np.abs(sh) > 1e-6).mean()})
        t = pd.DataFrame([x for x in rows if x["cell_type"] == ct])
        yb = (t.role == "positive").astype(int).values
        sc = t.mean_shift.values
        pv = mannwhitneyu(sc[yb == 1], sc[yb == 0], alternative="greater").pvalue
        auc = roc_auc_score(yb, sc)
        boot = []
        for _ in range(2000):
            ii = np.concatenate([rng.choice(np.flatnonzero(yb == 1), (yb == 1).sum()), rng.choice(np.flatnonzero(yb == 0), (yb == 0).sum())])
            boot.append(roc_auc_score(yb[ii], sc[ii]))
        lo, hi = np.percentile(boot, [2.5, 97.5])
        verdict.append(pv < alpha)
        summ.append({"cell_type": ct, "axis_heldout_auroc": sane, "median_pos": np.median(sc[yb == 1]), "median_rand": np.median(sc[yb == 0]),
                     "auroc": auc, "auroc_lo": lo, "auroc_hi": hi, "mwu_p_one_sided": pv, "pass": pv < alpha})
        flag = " (exploratory)" if ct.startswith("Monocytes") else ""
        print(f"  {ct + flag}: positives median {np.median(sc[yb == 1]):+.4f} | random {np.median(sc[yb == 0]):+.4f} | "
              f"AUROC {auc:.3f} [{lo:.3f}, {hi:.3f}] | p {pv:.3g} | {'PASS' if pv < alpha else 'no'} at {alpha:.4f}")
    pd.DataFrame(rows).to_csv(OUT / "fm4_oe_scores.csv", index=False)
    pd.DataFrame(summ).to_csv(OUT / "fm4_oe_summary.csv", index=False)
    print("VERDICT:", "PASS (>= 1 cell type, Bonferroni): fine-tuned OE separates known targets" if any(verdict)
          else "FAIL: fine-tuned OE does not separate known targets either")


if __name__ == "__main__":
    main()
