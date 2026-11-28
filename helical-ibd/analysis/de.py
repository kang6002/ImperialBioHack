"""Pseudobulk DESeq2 (pydeseq2) for the focus labels, in two tiers.

  primary      the 4 well-powered labels  -> results/de/
  exploratory  the 3 low-power labels     -> results/de/exploratory/

Groups are single labels only. Pooled groups (all macrophages / monocytes / myeloid) are deliberately not run:
pooled pseudobulk conflates cell-type composition with expression change (see WORKFLOW A1).

Exploratory results are underpowered (few Healthy/uninflamed donors) and carry analysis_tier="exploratory".
They must NOT feed the primary DE column of the gene x evidence matrix (Step 3): read only results/de/*.csv for that.

Per label:
  * pseudobulk = sum of raw counts per individual_id, keeping donors with >= MIN_CELLS cells of that label
  * primary model: all donors pooled, design ~ cohort + sex + age_num + log_n_cells + condition
    (EXCEPT labels in NO_NCELLS_LABELS = ITGA4+, which drop log_n_cells; see that constant)
    (log_n_cells = log2 of the donor's cell count for that label, centred: adjusts for pseudobulk depth/precision)
  * cohort models: Discovery and Replication separately, same design without cohort
    (cohort is constant within a cohort, so the term is removed by construction, and that is logged)
  * contrasts: CD_inflamed vs Healthy, CD_inflamed vs CD_uninflamed, CD_uninflamed vs Healthy
  * replicated = same log2FC sign and nominal p < 0.1 in both cohort models
  * genes are keyed on Ensembl ID (var['gene_ids']); the atlas symbol is kept as a second column

Any design that is rank-deficient, or has no residual degrees of freedom, is reported as an error
and that model is skipped. Terms are never dropped silently.

Outputs (per tier directory):
  de_<group>_<contrast>.csv   one row per tested gene, incl. n_donors_<condition> for pooled and each cohort model
  models.csv                  one row per model: donors per condition, design, genes tested, status/error

Usage: python analysis/de.py [--tier primary|exploratory|all] [--h5ad data/focus_69k.h5ad] [--out results/de]
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import traceback
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from formulaic import model_matrix
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# group name -> labels whose cells are pooled per donor
TIERS = {
    "primary": {
        "Fibroblasts": ["Fibroblasts"],
        "Macrophages CD163-hi": ["Macrophages CD163-hi"],
        "Macrophages CD163-lo": ["Macrophages CD163-lo"],
        "Macrophages ITGA4+": ["Macrophages ITGA4+"],
    },
    "exploratory": {
        "Macrophages CCL3/4+ CXCL9/10+": ["Macrophages CCL3/4+ CXCL9/10+"],
        "Monocytes S100A8/9+": ["Monocytes S100A8/9+"],
        "Monocytes SOD2+": ["Monocytes SOD2+"],
    },
}
TIER_SUBDIR = {"primary": "", "exploratory": "exploratory"}
CONDITIONS = ["Healthy", "CD_uninflamed", "CD_inflamed"]
CONTRASTS = {"inflamed_vs_healthy": ("CD_inflamed", "Healthy"),
             "inflamed_vs_uninflamed": ("CD_inflamed", "CD_uninflamed"),
             "uninflamed_vs_healthy": ("CD_uninflamed", "Healthy")}
MIN_CELLS = 10
MIN_COUNT, ALPHA = 10, 0.05
REPL_P = 0.1  # nominal p threshold in each cohort for `replicated`
DESIGN_POOLED = "~ cohort + sex + age_num + log_n_cells + condition"
DESIGN_COHORT = "~ sex + age_num + log_n_cells + condition"
# Labels whose primary model drops log_n_cells: there the donor's cell count is itself a disease readout (ITGA4+ median
# cells/donor H 18 / U 30 / I 66), so adjusting for it removes real signal. Sensitivity run (29 Nov ~00:35): without it,
# 1,936 vs 415 genes at padj < 0.05, per-cohort 609/647 vs 42/40. Decided by Hannah, ~00:50.
NO_NCELLS_LABELS = {"Macrophages ITGA4+"}
N_CPUS = os.cpu_count()

# --- technical genes removed before any modelling ---------------------------------------------
# Dissociation / heat-shock immediate-early genes (core of the van den Brink 2017 signature).
# Inflammation-relevant genes that also respond to stress (e.g. SOCS3, KLF2/4/6, IER3, CCN2) are kept on purpose.
STRESS = {"FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "EGR1", "EGR2", "EGR3", "IER2", "IER5",
          "HSPA1A", "HSPA1B", "HSPA6", "HSPA8", "HSPH1", "HSP90AA1", "HSP90AB1", "HSPB1", "HSPD1",
          "HSPE1", "DNAJB1", "DNAJA1", "BAG3", "ZFP36", "DUSP1", "NR4A1", "PPP1R15A", "CCN1"}
SEX = {"XIST", "TSIX", "RPS4Y1", "RPS4Y2", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY",
       "NLGN4Y", "TXLNGY", "PRKY", "TMSB4Y", "SRY"}


def excluded(gene: str) -> bool:
    return (gene.startswith("MT-") or re.match(r"^RP[LS]\d", gene) is not None
            or gene in STRESS or gene in SEX)


def slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def pseudobulk(adata, labels: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum counts per donor over cells of `labels`; keep donors with >= MIN_CELLS such cells in total."""
    cells = adata.obs["label"].astype(str).isin(labels).values
    donors = adata.obs.loc[cells, "individual_id"].astype(str)
    n = donors.value_counts()
    keep = n[n >= MIN_CELLS].index.sort_values()
    idx = np.flatnonzero(cells)[donors.isin(keep).values]
    d = adata.obs["individual_id"].astype(str).values[idx]
    codes = pd.Categorical(d, categories=keep).codes
    ind = sp.csr_matrix((np.ones(len(idx)), (codes, np.arange(len(idx)))), shape=(len(keep), len(idx)))
    counts = np.asarray((ind @ adata.X[idx]).todense()).astype(np.int64)
    counts = pd.DataFrame(counts, index=keep, columns=adata.var["gene_ids"].astype(str).values)

    meta = (adata.obs.loc[adata.obs["individual_id"].astype(str).isin(keep),
                          ["individual_id", "sex", "age_binned_10", "cohort", "condition"]]
            .astype(str).drop_duplicates("individual_id").set_index("individual_id").loc[keep])
    meta["n_cells"] = n.loc[keep].values
    # age_binned_10 holds decade bins (20, 30, ..., 70); used as a numeric covariate in decades, centred.
    meta["age_num"] = meta["age_binned_10"].astype(float) / 10.0
    meta["age_num"] -= meta["age_num"].mean()
    meta["log_n_cells"] = np.log2(meta["n_cells"].astype(float))
    meta["log_n_cells"] -= meta["log_n_cells"].mean()
    meta["condition"] = pd.Categorical(meta["condition"], categories=CONDITIONS)
    meta["sex"] = pd.Categorical(meta["sex"])
    meta["cohort"] = pd.Categorical(meta["cohort"])
    return counts, meta


def check_rank(meta: pd.DataFrame, design: str) -> str | None:
    X = model_matrix(design, meta.assign(condition=meta["condition"].astype(str)))
    X = np.asarray(X, dtype=float)
    r = np.linalg.matrix_rank(X)
    if r < X.shape[1]:
        const = [c for c in ["sex", "cohort"] if c in design and meta[c].nunique() < 2]
        hint = f" (constant: {', '.join(const)})" if const else ""
        return f"rank-deficient design {design}: rank {r} < {X.shape[1]} columns{hint}"
    if X.shape[0] <= X.shape[1]:
        return f"no residual df for {design}: {X.shape[0]} donors <= {X.shape[1]} coefficients"
    return None


def select_genes(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.Index:
    """Expression filter: >= MIN_COUNT counts in at least as many donors as the smallest condition group.
    Applied ONCE, on the pooled model's donors; both cohort models then test exactly this gene set, so a strong pooled
    hit can't be dropped by one cohort's own filter (which previously made it look 'not replicated')."""
    n_by = meta["condition"].value_counts()
    min_group = int(n_by[n_by > 0].min())
    return counts.columns[(counts >= MIN_COUNT).sum(axis=0) >= min_group]


def fit(counts: pd.DataFrame, meta: pd.DataFrame, design: str, name: str, log: list,
        genes: pd.Index | None = None) -> dict[str, pd.DataFrame]:
    present = [c for c in CONDITIONS if (meta["condition"] == c).sum() > 0]
    meta = meta.copy()
    meta["condition"] = meta["condition"].cat.set_categories(present)
    n_by = meta["condition"].value_counts().reindex(CONDITIONS, fill_value=0)
    row = {"model": name, "design": design, "n_donors": len(meta),
           **{f"n_{c}": int(n_by[c]) for c in CONDITIONS},
           "n_female": int((meta["sex"] == "female").sum()), "n_male": int((meta["sex"] == "male").sum()),
           "median_cells_per_donor": float(meta["n_cells"].median())}

    row["gene_set"] = "own filter" if genes is None else "pooled model's"
    if genes is None:
        genes = select_genes(counts, meta)
    # genes with zero counts in every donor of this model can't be fitted at all; they stay NA in the output
    nonzero = genes[(counts[genes] > 0).any(axis=0).values]
    row["n_genes_tested"] = len(nonzero)
    row["n_genes_all_zero_here"] = len(genes) - len(nonzero)
    genes = nonzero

    err = None
    if len(present) < 2:
        err = f"only conditions {present} present"
    else:
        err = check_rank(meta, design)
    results = {}
    if err is None:
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                dds = DeseqDataSet(counts=counts[genes], metadata=meta, design=design,
                                   refit_cooks=True, n_cpus=N_CPUS, quiet=True)
                dds.deseq2()
                for cname, (case, ref) in CONTRASTS.items():
                    if case not in present or ref not in present:
                        row[f"{cname}_status"] = f"skipped: {ref if ref not in present else case} absent"
                        continue
                    st = DeseqStats(dds, contrast=["condition", case, ref], alpha=ALPHA,
                                    n_cpus=N_CPUS, quiet=True)
                    st.summary()
                    results[cname] = st.results_df
                    row[f"{cname}_n_padj05"] = int((st.results_df["padj"] < ALPHA).sum())
            msgs = sorted({str(x.message)[:200] for x in w
                           if not issubclass(x.category, (FutureWarning, DeprecationWarning))})
            row["warnings"] = " | ".join(msgs)
        except Exception as e:  # report, don't hide
            err = f"{type(e).__name__}: {e}"
            traceback.print_exc()
    row["status"] = "ok" if err is None else "ERROR"
    row["error"] = err or ""
    log.append(row)
    print(f"  {name:<45} donors {row['n_donors']:>3} "
          f"(H {row['n_Healthy']}, U {row['n_CD_uninflamed']}, I {row['n_CD_inflamed']})  "
          f"genes {row['n_genes_tested']}  {row['status']} {row['error']}", flush=True)
    return results


def run_tier(adata, tier: str, out: Path):
    symbol = dict(zip(adata.var["gene_ids"].astype(str), adata.var_names))
    out.mkdir(parents=True, exist_ok=True)
    log: list[dict] = []
    print(f"\n######## tier: {tier} -> {out}")

    for label, members in TIERS[tier].items():
        print(f"\n== {label}" + (f"  (pooled: {' + '.join(members)})" if len(members) > 1 else ""))
        counts, meta = pseudobulk(adata, members)
        n_models = {}
        n_models["pooled"] = meta["condition"].value_counts().reindex(CONDITIONS, fill_value=0)
        for coh in ["Discovery", "Replication"]:
            n_models[coh.lower()] = (meta.loc[meta["cohort"] == coh, "condition"]
                                     .value_counts().reindex(CONDITIONS, fill_value=0))
        gene_set = select_genes(counts, meta)
        dp, dc = DESIGN_POOLED, DESIGN_COHORT
        if label in NO_NCELLS_LABELS:
            dp, dc = dp.replace(" + log_n_cells", ""), dc.replace(" + log_n_cells", "")
        pooled = fit(counts, meta, dp, f"{label} | pooled", log, genes=gene_set)
        by_cohort = {}
        for coh in ["Discovery", "Replication"]:
            m = meta["cohort"] == coh
            sub_meta = meta[m].copy()
            for c in ["age_num", "log_n_cells"]:
                sub_meta[c] -= sub_meta[c].mean()
            by_cohort[coh] = fit(counts[m], sub_meta, dc, f"{label} | {coh}", log, genes=gene_set)

        for cname in CONTRASTS:
            if cname not in pooled:
                print(f"  !! no pooled result for {cname}; nothing written")
                continue
            df = pooled[cname][["baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]].copy()
            df.columns = ["baseMean", "log2FC", "lfcSE", "pvalue", "padj"]
            df.insert(0, "atlas_symbol", df.index.map(symbol))
            for coh in ["Discovery", "Replication"]:
                r = by_cohort[coh].get(cname)
                k = coh.lower()
                for src, dst in [("log2FoldChange", "log2FC"), ("pvalue", "pvalue"), ("padj", "padj")]:
                    df[f"{dst}_{k}"] = np.nan if r is None else r[src].reindex(df.index)
            same = np.sign(df["log2FC_discovery"]) == np.sign(df["log2FC_replication"])
            rep = (df["pvalue_discovery"] < REPL_P) & (df["pvalue_replication"] < REPL_P) & same
            # NA = a cohort could not give a p-value (all-zero there, or a Cook's outlier), i.e. "not testable",
            # which is different from "tested and not replicated"
            testable = df["pvalue_discovery"].notna() & df["pvalue_replication"].notna()
            df["replicated"] = pd.array(np.where(testable, rep, pd.NA), dtype="boolean")
            df["testable_both_cohorts"] = testable
            case, ref = CONTRASTS[cname]
            for model, n_by in n_models.items():
                suffix = "" if model == "pooled" else f"_{model}"
                for c in CONDITIONS:
                    df[f"n_donors_{c}{suffix}"] = int(n_by[c])
            df["label"], df["cells_pooled"], df["contrast"] = label, " + ".join(members), cname
            df["analysis_tier"] = tier
            df = df.sort_values(["padj", "pvalue"]).rename_axis("ensembl_id")
            f = out / f"de_{slug(label)}_{cname}.csv"
            df.to_csv(f)
            sig = df.padj < ALPHA
            print(f"  wrote {f}: {sig.sum()} padj<0.05 pooled, {int(df.replicated.sum())} replicated; "
                  f"padj<0.05 but untestable in a cohort: {int((sig & ~df.testable_both_cohorts).sum())}")

    m = pd.DataFrame(log)
    m.insert(0, "analysis_tier", tier)
    m.to_csv(out / "models.csv", index=False)
    print(f"\nwrote {out / 'models.csv'}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", choices=["primary", "exploratory", "all"], default="all")
    ap.add_argument("--h5ad", default="data/focus_69k.h5ad")
    ap.add_argument("--out", default="results/de")
    ap.add_argument("--labels", nargs="+", help="sensitivity run: only these labels, written straight to --out "
                    "(tier 'sensitivity'); never use the primary results/de/ folder for this")
    ap.add_argument("--no-ncells", action="store_true", help="drop the log_n_cells covariate (sensitivity check)")
    args = ap.parse_args()

    global DESIGN_POOLED, DESIGN_COHORT
    if args.no_ncells:
        DESIGN_POOLED = DESIGN_POOLED.replace(" + log_n_cells", "")
        DESIGN_COHORT = DESIGN_COHORT.replace(" + log_n_cells", "")
        print(f"sensitivity: designs without log_n_cells: {DESIGN_POOLED} | {DESIGN_COHORT}")

    adata = sc.read_h5ad(args.h5ad)
    drop = [g for g in adata.var_names if excluded(g)]
    print(f"removed {len(drop)} technical genes (MT-, RPL/RPS, stress, sex) before modelling")
    adata = adata[:, ~adata.var_names.isin(drop)].copy()
    if args.labels:
        out = Path(args.out)
        assert out.resolve() != Path("results/de").resolve(), "sensitivity runs must not overwrite results/de/"
        TIERS["sensitivity"] = {lab: [lab] for lab in args.labels}
        TIER_SUBDIR["sensitivity"] = ""
        run_tier(adata, "sensitivity", out)
        return
    tiers = ["primary", "exploratory"] if args.tier == "all" else [args.tier]
    for tier in tiers:
        run_tier(adata, tier, Path(args.out) / TIER_SUBDIR[tier])


if __name__ == "__main__":
    main()
