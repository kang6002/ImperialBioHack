"""features/geneformer_axis.csv: donor-level association of each gene with the Geneformer healthy->inflamed disease axis
(owner: Ed's Claude; BUILD_PLAN HHYH-5).

Ported from archive/v1/helical-ibd/results/axis_gene_assoc.csv (Hannah's axis.py: Geneformer gf-12L-40M-i2048-CZI-CellxGene embedding of the
69k focus cells; per-label axis from per-donor centroids; held-out donor AUC 0.73-0.83; gene score = Spearman rho between donor pseudobulk
expression and donor-mean axis score). Per axis label:
  axis_rho_<label>      rho over all donors
  axis_rho_cd_<label>   rho within Crohn's donors only (guards against a pure disease-vs-healthy contrast)
  axis_tested_<label>   1 if the gene was tested in that label
plus axis_max_rho / axis_max_rho_cd over labels. Missing -> 0 with the tested flag. Note (Kang's prototype): redundant once other features are in;
kept so the Geneformer ablation is complete. No evidence-derived columns. Rows = every gene in features/universe.csv.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "archive/v1/helical-ibd/results/axis_gene_assoc.csv"
OUT = ROOT / "helical-ibd/features/geneformer_axis.csv"


def slug(l):
    return l.lower().replace("macrophages ", "mac_").replace("monocytes ", "mono_").replace("-", "").replace("+", "").replace("/", "").replace(" ", "_")


def main():
    uni = pd.read_csv(ROOT / "helical-ibd/features/universe.csv", usecols=["ensembl_id"]).ensembl_id
    a = pd.read_csv(SRC)
    out = pd.DataFrame(index=pd.Index(uni, name="ensembl_id"))
    for lab, t in a.groupby("label"):
        t = t.drop_duplicates("ensembl_id").set_index("ensembl_id")
        s = slug(lab)
        out[f"axis_rho_{s}"] = t.rho.reindex(out.index)
        out[f"axis_rho_cd_{s}"] = t.rho_cd.reindex(out.index)
        out[f"axis_tested_{s}"] = out.index.isin(t.index).astype(int)
    out = out.fillna(0.0)
    out["axis_max_rho"] = out[[c for c in out if c.startswith("axis_rho_") and "_cd_" not in c]].max(axis=1)
    out["axis_max_rho_cd"] = out[[c for c in out if c.startswith("axis_rho_cd_")]].max(axis=1)
    out.reset_index().to_csv(OUT, index=False, float_format="%.5g")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(out)} genes x {out.shape[1]} features; labels: {sorted(a.label.unique())}")


if __name__ == "__main__":
    main()
