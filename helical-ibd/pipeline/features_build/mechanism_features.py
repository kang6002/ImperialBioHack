"""IBD-MECHANISM feature layer (EXTENDED_OPTIONS A2x + A4x; Hannah's request 05:45). Owner: Hannah.
All from our atlas, no evidence, no per-gene choices (J1/J2). Output is STAGED in results/mechanism/ until the gate decides (EPMF).

Unit = one donor x condition sample (individual_id, condition), using only focus cells (focus_69k.h5ad, raw counts).
Pseudobulk per (unit, label): summed counts -> CPM -> log1p; a unit enters a label only with >= MIN_CELLS cells of that label.

A2x  atlas_pathogenic_module.csv: does a gene's expression in a cell type track the donor's PATHOGENIC-STATE BURDEN?
     burden(unit) = (cells of 'Macrophages CCL3/4+ CXCL9/10+' + 'Monocytes S100A8/9+') / all focus cells in the unit
     (inflammatory macrophages + recruited monocytes: the GIMATS-like module, Martin et al. 2019 Cell).
     pm_rho_<label> = Spearman(gene expression in <label>, burden) across CD units only (uninflamed + inflamed), for the 4 primary labels
     (fibroblasts, CD163-hi, CD163-lo, ITGA4+ macrophages). The pathogenic labels themselves define the burden, so they're excluded here.
A4x  atlas_stage_trajectory.csv: does expression rise MONOTONICALLY with disease stage?
     traj_rho_<label> = Spearman(gene expression in <label>, stage) across all units, stage Healthy=0 < CD_uninflamed=1 < CD_inflamed=2, for
     every focus label with enough units (SOD2+ monocytes excluded: too few healthy donors).
Eligibility (fixed before running): a gene is tested in a label if detected (count > 0) in >= MIN_DET of that label's units; otherwise rho = 0
and tested = 0 (an explicit flag, never a silent zero). Summaries: pm_rho_max, traj_rho_max, traj_rho_min.
Rows = every gene in features/universe.csv.

Usage: python mechanism_features.py --counts <focus_69k.h5ad>
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[3]
PRIMARY = {"Fibroblasts": "fib", "Macrophages CD163-hi": "mac_cd163hi", "Macrophages CD163-lo": "mac_cd163lo", "Macrophages ITGA4+": "mac_itga4"}
TRAJ = {**PRIMARY, "Macrophages CCL3/4+ CXCL9/10+": "mac_cxcl910", "Monocytes S100A8/9+": "mono_s100a89"}
PATHOGENIC = ["Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+"]
STAGE = {"Healthy": 0, "CD_uninflamed": 1, "CD_inflamed": 2}
MIN_CELLS, MIN_DET = 10, 0.10


def spearman_matrix(Y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Spearman rho between each column of Y (units x genes) and x (units)."""
    Ry = rankdata(Y, axis=0); rx = rankdata(x)
    Ry = Ry - Ry.mean(0); rx = rx - rx.mean()
    den = np.sqrt((Ry ** 2).sum(0) * (rx ** 2).sum())
    return np.divide(Ry.T @ rx, den, out=np.zeros(Y.shape[1]), where=den > 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--universe", default=str(ROOT / "helical-ibd/features/universe.csv"))
    ap.add_argument("--out-dir", default=str(ROOT / "helical-ibd/results/mechanism"))
    a = ap.parse_args()
    A = ad.read_h5ad(a.counts)
    X = sp.csr_matrix(A.X)
    ens = A.var["gene_ids"].astype(str).values
    o = A.obs[["individual_id", "condition", "label"]].astype(str).reset_index(drop=True)
    o["unit"] = o.individual_id + "|" + o.condition
    U = pd.read_csv(a.universe, usecols=["ensembl_id"]).ensembl_id

    # donor-sample pathogenic burden (share of focus cells in the pathogenic states)
    tab = pd.crosstab(o.unit, o.label)
    burden = tab[PATHOGENIC].sum(1) / tab.sum(1)
    stage = pd.Series({u: STAGE[u.split("|")[1]] for u in tab.index})
    print(f"units: {len(tab)} | burden median by condition: "
          + ", ".join(f"{c} {burden[stage == s].median():.3f}" for c, s in STAGE.items()))

    def pseudobulk(label):
        m = (o.label == label).values
        units = o.unit[m]
        keep = units.value_counts(); keep = keep[keep >= MIN_CELLS].index
        rows = np.flatnonzero(m & o.unit.isin(keep).values)
        codes = pd.Categorical(o.unit.values[rows], categories=sorted(keep))
        G = sp.csr_matrix((np.ones(len(rows)), (codes.codes, np.arange(len(rows)))), shape=(len(codes.categories), len(rows)))
        S = (G @ X[rows]).toarray()
        cpm = S / S.sum(1, keepdims=True) * 1e6
        det = (S > 0).mean(0)
        return pd.Index(codes.categories), np.log1p(cpm), det

    out_pm = pd.DataFrame(index=pd.Index(U, name="ensembl_id"))
    out_tr = pd.DataFrame(index=pd.Index(U, name="ensembl_id"))
    for label, k in TRAJ.items():
        units, Y, det = pseudobulk(label)
        ok = det >= MIN_DET
        rho = np.zeros(len(ens)); rho[ok] = spearman_matrix(Y[:, ok], stage.reindex(units).values)
        out_tr[f"traj_rho_{k}"] = pd.Series(rho, index=ens).reindex(out_tr.index).fillna(0).values
        out_tr[f"traj_tested_{k}"] = pd.Series(ok.astype(int), index=ens).reindex(out_tr.index).fillna(0).astype(int).values
        msg = f"{label}: {len(units)} units, {ok.sum()} genes tested (stage)"
        if label in PRIMARY:
            cd = np.array([stage[u] > 0 for u in units])
            rho2 = np.zeros(len(ens)); rho2[ok] = spearman_matrix(Y[cd][:, ok], burden.reindex(units[cd]).values)
            out_pm[f"pm_rho_{k}"] = pd.Series(rho2, index=ens).reindex(out_pm.index).fillna(0).values
            out_pm[f"pm_tested_{k}"] = out_tr[f"traj_tested_{k}"].values
            msg += f"; {cd.sum()} CD units (pathogenic module)"
        print(msg)
    out_pm["pm_rho_max"] = out_pm[[c for c in out_pm if c.startswith("pm_rho_") and c != "pm_rho_max"]].max(1)
    rc = [c for c in out_tr if c.startswith("traj_rho_")]
    out_tr["traj_rho_max"] = out_tr[rc].max(1); out_tr["traj_rho_min"] = out_tr[rc].min(1)
    od = Path(a.out_dir); od.mkdir(parents=True, exist_ok=True)
    out_pm.reset_index().to_csv(od / "atlas_pathogenic_module.csv", index=False, float_format="%.5g")
    out_tr.reset_index().to_csv(od / "atlas_stage_trajectory.csv", index=False, float_format="%.5g")
    print(f"wrote {od}/atlas_pathogenic_module.csv ({out_pm.shape[1]} cols) and atlas_stage_trajectory.csv ({out_tr.shape[1]} cols), {len(U)} rows")


if __name__ == "__main__":
    main()
