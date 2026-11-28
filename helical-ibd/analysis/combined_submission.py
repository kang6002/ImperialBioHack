"""Build Kang's submission-1 CSV and its evidence table from the committed analysis outputs."""
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from rank import core_metabolism, rnorm, tractability

ROOT = Path(__file__).resolve().parents[1]
AXIS_LABELS = ("Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo")
FLAGS = ["avoid", "clinical_failure", "broad_mechanism", "implausible", "lof_risk", "agonist_idea"]
BYSTANDERS = set("""TSPAN14 SMURF1 DLD B3GNT2 AKAP11 SLC39A11 DCBLD1 NDFIP1 BLTP1 GPSM1
                    SPRED2 TMCO4 PUS10 ERGIC1 LPP NXPE1 ADCY7 TET2 CDKAL1 GALC""".split())
# Predicted-only tractability needs an interpretable mechanism, not just a GWAS locus.
ROLE = {
    "BACH2": "lymphocyte differentiation", "GPR35": "myeloid and barrier signalling",
    "CCL20": "CCR6+ cell recruitment", "SMAD3": "stromal TGF-beta signalling",
    "CARD9": "myeloid microbial sensing", "CYLD": "regulation of NF-kappa-B signalling",
    "PLCG2": "immune-receptor signal transduction", "PTPN22": "immune-receptor signalling",
    "RASGRP1": "lymphocyte antigen-receptor signalling", "FCGR2A": "myeloid IgG receptor",
    "SH2B3": "haematopoietic cytokine signalling", "GPR65": "myeloid pH sensing",
    "PDGFB": "mesenchymal growth signalling", "NFKBIA": "regulation of NF-kappa-B signalling",
    "BANK1": "B-cell receptor signalling", "IFIH1": "innate RNA sensing",
    "IL27": "myeloid-to-lymphocyte cytokine", "IL18R1": "IL-18 receptor",
    "TNFSF8": "CD30 ligand", "CCRL2": "myeloid chemokine presentation",
    "IL18RAP": "IL-18 receptor accessory chain", "SP140": "leukocyte chromatin regulation",
    "GPR183": "immune-cell positioning", "ETS1": "lymphocyte differentiation",
    "CALHM6": "myeloid–lymphoid cell communication",
    "FOXO1": "lymphocyte differentiation and homing", "FOS": "AP-1 inflammatory transcription",
    "SNX20": "leukocyte surface-receptor trafficking", "TOM1": "endosomal immune-receptor trafficking",
}
# For this inhibitor-oriented list, avoid giving a slot to broad immune suppression
# or to a marker of a secondary response without a compelling direction of intervention.
C_DEPRIORITISED = {"IL2RG", "ITGB2", "IFNAR2", "IL4R", "CD52"}  # CD52: lymphocyte depletion (alemtuzumab)


def read(res, name):
    return pd.read_csv(res / f"{name}.csv", low_memory=False).set_index("ensembl_id", verify_integrity=True)


def same_label_evidence(res, data):
    axis = pd.read_csv(res / "axis_gene_assoc.csv")
    axis = axis[axis.label.isin(AXIS_LABELS) & axis.rho.ge(.3) & axis.q.lt(.05)
                & axis.rho_cd.gt(0) & axis.q_cd.lt(.05)]
    dfs = []
    for label in AXIS_LABELS:
        slug = label.replace(" ", "_").replace("-", "_")
        de = pd.read_csv(res / "de" / f"de_{slug}_inflamed_vs_healthy.csv")
        ok = (de.label.eq(label) & de.padj.lt(.05) & de.log2FC.gt(0) & de.replicated.eq(True)
              & de.log2FC_discovery.gt(0) & de.log2FC_replication.gt(0))
        clean = data.index[~data.ambient_suspect_labels.fillna("").str.contains(label, regex=False)]
        dfs.append(de.loc[ok & de.ensembl_id.isin(clean), ["ensembl_id", "label", "log2FC", "padj"]])
    matched = axis.merge(pd.concat(dfs), on=["ensembl_id", "label"], validate="one_to_one")
    return (matched.sort_values(["rho", "q", "label"], ascending=[False, True, True])
            .drop_duplicates("ensembl_id").set_index("ensembl_id")[["label", "log2FC", "padj", "rho", "q", "rho_cd", "q_cd"]])


def build(res=ROOT / "results"):
    p, lit, data = (read(res, n) for n in ("priors", "ranked_full_noatlas", "data_only_rank"))
    if len(lit["rank"].dropna()) != 100 or lit.data_support.ne(0).any():
        raise ValueError("expected the literature-only reference")
    p["stage"] = p.clinical_max_stage_specific_inhibitory.fillna(p.clinot_max_stage_specific_inhibitory).fillna(0)
    p["drug_score"] = tractability(p, p.stage)
    p["lit_rank"], p["lit_tier"], p["lit_score"] = lit["rank"], lit.tier, lit.score
    p["atlas_support"] = data.combined_score.div(3).reindex(p.index).fillna(0)
    if not p.atlas_support.between(0, 1).all():
        raise ValueError("unexpected atlas score scale")
    p = p.join(same_label_evidence(res, data))
    g = rnorm(p.genetics_score.fillna(0))
    ess = p.drug_frac_dependent_lines.fillna(0)
    p["penalty"] = np.where(ess >= .5, .5, 1.) * np.where(p.drug_has_safety_liabilities.eq(True), .9, 1.)
    p["atlas_bonus"] = .05 * p.atlas_support * p.penalty
    safe = (p.hgnc_symbol.notna() & p.locus_group.eq("protein-coding gene") & ~p[FLAGS].eq(True).any(axis=1)
            & ~core_metabolism(p.hgnc_symbol) & ~p.clinical_agonist_only.fillna(p.clinot_agonist_only).eq(True)
            & ess.lt(.9) & ~p.hgnc_symbol.isin(BYSTANDERS | {"S1PR1"}))
    # D: a gene whose forced expression moves healthy fibroblasts toward the inflamed state further than every
    # visible negative control. Perturbation evidence: no tractability or prior-evidence requirement, and a failed
    # or agonist programme does not bar entry. Harmful, loss-of-function-risk, broad and implausible targets stay out.
    oe = pd.read_csv(res / "oe_screen_fibroblasts_scores.csv")
    oe = oe[~oe.model_invisible.astype(bool)]
    hits = oe[oe.role.eq("candidate") & oe.mean_shift.gt(oe.loc[oe.role.eq("neg_control"), "mean_shift"].max())]
    hard = ["avoid", "lof_risk", "broad_mechanism", "implausible"]
    d = p.loc[p.index.intersection(hits.ensembl_id)].copy()
    d = d[d.locus_group.eq("protein-coding gene") & ~d[hard].eq(True).any(axis=1) & ~core_metabolism(d.hgnc_symbol)
          & d.drug_frac_dependent_lines.fillna(0).lt(.9)]
    d["base_score"], d["atlas_bonus"] = hits.set_index("ensembl_id").mean_shift.reindex(d.index), 0.
    d["reason"] = "Forced expression shifts healthy fibroblasts toward the inflamed state beyond all negative controls"
    d[["label", "log2FC", "padj", "rho", "q", "rho_cd", "q_cd"]] = np.nan
    p = p[safe].copy()

    ligand = read(res, "celltype_cpm").join(p[["hgnc_symbol"]], how="inner").set_index("hgnc_symbol")
    rescue = ligand.loc[["IL23A", "IL12B"], "Macrophages CCL3/4+ CXCL9/10+_inflamed"].ge(10).all()
    a = p[(p.lit_tier.eq(1) | (p.hgnc_symbol.eq("IL23R") & rescue)) & p.stage.ge(3) & ~p.not_tier1.eq(True)].copy()
    a["reason"] = "Specific late-stage IBD inhibitor; eligible focus-cell expression"
    a.loc[a.hgnc_symbol.eq("IL23R"), "reason"] = "Icotrokinra; receptor for IL-23 made by inflammatory macrophages"
    a["base_score"] = .4*a.stage/4 + .2*g.reindex(a.index) + .2*a.ot_overall

    # No Open Targets floor: a gene with little prior IBD evidence can enter on atlas and model evidence alone.
    c = p[p.rho.notna() & p.drug_score.ge(.8)
          & ~p.index.isin(a.index) & ~p.hgnc_symbol.isin(C_DEPRIORITISED)].copy()
    c["reason"] = "Replicated upregulation and disease-axis association in " + c.label
    c.loc[c.ot_overall.lt(.1), "reason"] += "; atlas-led, little prior IBD evidence"
    c["base_score"] = (.4*c.ot_overall + .3*c.genetics_score.fillna(0) + .3*c.drug_score) * c.penalty
    b = p[p.lit_tier.eq(2) & p.genetics_score.ge(.3) &
          (p.drug_score.ge(.8) | (p.drug_score.ge(.3) & p.hgnc_symbol.isin(ROLE)))].copy()
    b["reason"] = b.hgnc_symbol.map(ROLE).fillna("Human IBD genetics plus clinical-grade tractability")
    b["base_score"] = b.lit_score

    used, buckets = set(), Counter()

    def take(frame, section, limit):
        rows = []
        ordered = frame.assign(score=frame.base_score + frame.atlas_bonus).sort_values(
            ["score", "hgnc_symbol"], ascending=[False, True])
        if section == "C":
            # Spend reserved places on new members first; don't demote leading dual-eligible B genes.
            ordered = ordered.sort_values("lit_rank", ascending=False, na_position="first", kind="stable")
        for i, row in ordered.iterrows():
            groups = row.pathways.split(";") if pd.notna(row.pathways) else []
            if i in used or (section not in "AD" and any(buckets[k] >= 10 for k in groups)):
                continue
            rows.append(row)
            used.add(i)
            buckets.update(groups)
            if len(rows) == limit:
                break
        return pd.DataFrame(rows).assign(section=section).sort_values(["score", "hgnc_symbol"], ascending=[False, True])

    clinical = take(a, "A", len(a))
    model = take(c, "C", min(15, max(10, c.lit_rank.isna().sum())))
    knockin = take(d, "D", len(d))
    genetics = take(b, "B", 100-len(clinical)-len(model)-len(knockin))
    out = pd.concat([clinical, genetics, model, knockin]).rename_axis("ensembl_id").reset_index()
    if len(out) != 100 or not 10 <= len(model) <= 15 or not out.hgnc_symbol.is_unique:
        raise ValueError(f"incomplete or duplicate list: {out.section.value_counts().to_dict()}")
    out.insert(0, "rank", range(1, 101))
    return out.rename(columns={"hgnc_symbol": "gene"})[
        ["rank", "gene", "ensembl_id", "section", "reason", "lit_rank", "stage", "genetics_score", "drug_score",
         "ot_overall", "pathways", "label", "log2FC", "padj", "rho", "q", "rho_cd", "q_cd", "base_score",
         "atlas_bonus", "score"]]


if __name__ == "__main__":
    result = build()
    result.to_csv(ROOT / "results" / "combined_submission_evidence.csv", index=False)
    result[["rank", "gene"]].to_csv(ROOT / "submission" / "top100_combined.csv", index=False)
    print(result.section.value_counts().sort_index().to_string())
