"""Step 5: combine all evidence into a ranked list and the top-100 submission (owner: Ed).

Inputs (helical-ibd/results/): priors.csv (merge_priors.py), de/*.csv (primary tier only), markers.csv + abundance.csv,
plus ko_scores.csv / axis_scores.csv when they exist (added later, keyed on ensembl_id, column `score`).
Outputs: results/ranked_full.csv (every eligible gene, with every score component and the reason for its tier)
         submission/top100.csv (rank,gene; current HGNC symbols)

Method (WORKFLOW Step 5, as agreed in team/REVIEWS.md):
  Tier 1  clinical-stage IBD targets, unconditional on cell type: stage >= 2.5 with a specific inhibitory drug, corroborated
          (OT clinical > 0, >= 2 specific drugs, or CT.gov-verified recent programme). Excludes avoid / clinical_failure /
          broad_mechanism / agonist_only / lof_risk. Ordered by stage, then genetics + our data.
  Tier 2  strong human genetics (genetics_score >= 0.5) or phase-2 specific inhibitor, druggable, not avoid/agonist-only.
          lof_risk genes are penalised (--lof penalise) or dropped (--lof exclude).
  Tier 3  data-driven: replicated up-regulation in focus cells or an expanding-state marker, druggable, protein-coding.
  Pathway cap: <= --cap genes per curated bucket in Tiers 2-3. Essential genes (>= 50% DepMap lines) x0.5; >= 90% dropped.
Usage: python helical-ibd/analysis/rank.py [--lof penalise|exclude] [--n1 35] [--n12 75] [--cap 10] [--tag sub1]
"""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "helical-ibd" / "results"
SUB = ROOT / "helical-ibd" / "submission"
ATLAS = ROOT / "data" / "IBDverse_TI_atlas_300k_cells.h5ad"
PRIMARY_DE = ["Fibroblasts", "Macrophages_CD163_hi", "Macrophages_CD163_lo", "Macrophages_ITGA4"]


def atlas_sym2ens():
    with h5py.File(ATLAS, "r") as f:
        v = f["var"]
        idx = v[v.attrs.get("_index", "_index")][:].astype(str)
        ens = v["gene_ids"][:].astype(str)
    return dict(zip(idx, ens))


def de_score(s2e, shrink=False):
    """Per gene: best up-regulation in inflamed vs healthy across the primary focus-cell DE tests (0-1)."""
    rows = []
    for lab in PRIMARY_DE:
        f = RES / "de" / f"de_{lab}_inflamed_vs_healthy.csv"
        if not f.exists():
            continue
        d = pd.read_csv(f)
        if "ensembl_id" not in d:  # old symbol-keyed format
            d["ensembl_id"] = d.gene.map(s2e)
        up = d[(d.log2FC > 0) & (d.padj < 0.05)].copy()
        lfc = up.log2FC
        if shrink:
            # Normal likelihood with reported Wald SE and a fixed N(0, 1) prior on log2FC;
            # sensitivity only, not a PyDESeq2/apeglm refit.
            if not (np.isfinite(up.lfcSE) & (up.lfcSE >= 0)).all():
                raise ValueError(f"shrinkage requires finite non-negative lfcSE: {lab}")
            lfc = lfc / (1 + up.lfcSE ** 2)
        eff = np.clip(lfc / 2, 0, 1) * np.clip(np.log10(up.baseMean + 1), 0, 1)
        # replication: full credit if same sign + p<0.1 in both cohorts; half credit if one cohort couldn't test the
        # gene (per-cohort gene filtering leaves NaN) but the other cohort replicates it
        rep = up.replicated.fillna(False).astype(float)
        if "pvalue_discovery" in up:
            one_missing = up.log2FC_discovery.isna() ^ up.log2FC_replication.isna()
            other_ok = ((up.log2FC_discovery > 0) & (up.pvalue_discovery < 0.1)) | ((up.log2FC_replication > 0) & (up.pvalue_replication < 0.1))
            rep = rep.where(~(one_missing & other_ok), 0.5)
        up["replicated"] = rep
        # Kang (21:40): significance magnitude rewards statistical power (CD163-hi: 148 healthy donors), so padj < 0.05 is only a
        # gate; the score is effect size + replication, which is comparable across labels. (A per-label percentile was tried and
        # rejected: it gave weak hits in label-rich CD163-hi ~0.7 and readmitted implausible genes.)
        up["s"] = 0.75 * eff + 0.25 * rep
        up["label"] = lab
        rows.append(up[["ensembl_id", "s", "label", "log2FC", "padj", "replicated"]])
    d = pd.concat(rows).dropna(subset=["ensembl_id"]).sort_values("s", ascending=False).drop_duplicates("ensembl_id")
    d["s"] = d.s.clip(0, 1)
    return d.set_index("ensembl_id").rename(columns={"s": "de_score", "label": "de_best_label", "log2FC": "de_log2FC",
                                                     "padj": "de_padj", "replicated": "de_replicated"})


def marker_score(s2e):
    """Expanding-state markers: specificity to a focus label x that label's expansion in inflamed vs healthy donors."""
    m, a = pd.read_csv(RES / "markers.csv"), pd.read_csv(RES / "abundance.csv").set_index("label")
    exp = a.log2_ratio_mean_inflamed_vs_healthy.clip(lower=0)
    exp = exp / exp.max()
    m = m[m.label.isin(exp[exp > 0].index)].copy()
    # effect size x relative detection specificity (absolute pct difference under-scores low-UMI neutrophil genes like OSM)
    rel = ((m.pct_in_label - m.pct_in_other_focus) / m.pct_in_label.clip(lower=0.1)).clip(0, 1)
    m["marker_score"] = np.clip(m.log2FC / 3, 0, 1) * rel * m.label.map(exp)
    m["ensembl_id"] = m.gene.map(s2e)
    m = m.dropna(subset=["ensembl_id"]).sort_values("marker_score", ascending=False).drop_duplicates("ensembl_id")
    return m.set_index("ensembl_id")[["marker_score", "label"]].rename(columns={"label": "marker_label"})


# Direct ligand <-> receptor / adhesion partners for partner rescue (curated, both directions).
PARTNERS = [("TNF", "TNFRSF1A"), ("TNF", "TNFRSF1B"), ("IL23A", "IL23R"), ("IL12B", "IL23R"), ("IL12B", "IL12RB1"),
            ("IL12A", "IL12RB2"), ("IL23A", "IL12RB1"), ("ITGA4", "MADCAM1"), ("ITGB7", "MADCAM1"), ("ITGA4", "VCAM1"),
            ("TNFSF15", "TNFRSF25"), ("OSM", "OSMR"), ("OSM", "IL6ST"), ("IL6", "IL6R"), ("IL6", "IL6ST"), ("IL1B", "IL1R1"),
            ("IL1A", "IL1R1"), ("CCL2", "CCR2"), ("CXCL8", "CXCR1"), ("CXCL8", "CXCR2"), ("CCL25", "CCR9"), ("IL36G", "IL36R"),
            ("IL7", "IL7R"), ("CD40LG", "CD40"), ("TNFSF4", "TNFRSF4"), ("IL21", "IL21R"), ("IL18", "IL18R1"), ("IL18", "IL18RAP"),
            ("IL33", "IL1RL1"), ("EREG", "EGFR"), ("AREG", "EGFR"), ("TNFSF11", "TNFRSF11A"), ("CD80", "CD28"), ("CD86", "CD28"),
            ("IFNG", "IFNGR1"), ("IFNG", "IFNGR2"), ("ALCAM", "CD6"), ("ICAM1", "ITGAL"), ("CCL3", "CCR1"), ("CCL3", "CCR5"),
            ("CCL4", "CCR5"), ("IL2", "IL2RA"), ("TGFB1", "TGFBR1"), ("PLAU", "PLAUR"), ("CD200", "CD200R1")]


def focus_relevance(p):
    """Ed (22:55): very strong weight towards fibroblasts and macrophages; monocyte/neutrophil-like included within reason.
    Based on ABSOLUTE expression (Kang 23:20: share-based labels mislabel JAK1/TNF/TNFRSF1A), specificity only a tiebreak.
      rel_fm   = e(max CPM in Fibroblasts, Macrophages) x (0.85 + 0.15 x specificity)     e(cpm) = clip(log10(cpm+1)/2): 10->0.52, 100->1
      rel_mono = 0.6 x e(CPM in monocyte/neutrophil-like labels)
      rel_pair = 0.6 x best rel_fm of a direct ligand/receptor partner (e.g. MADCAM1 <- ITGA4 on macrophages)
      focus_rel = max of the three."""
    c = pd.read_csv(RES / "celltype_cpm.csv").drop_duplicates("ensembl_id").set_index("ensembl_id")
    other = ["Enterocyte", "Stem cell", "Secretory", "Plasma B cell", "B cell", "T cell", "Myeloid_other", "Mesenchymal_other"]
    # disease context: the higher of all-tissue and inflamed-tissue expression (IL12B: 3.4 -> 6.4 CPM in inflamed macrophages)
    # max over fibroblasts and every macrophage SUBTYPE, all donors and inflamed donors (pooling diluted IL23A/IL12B, Kang 00:05)
    # Ed (01:10): view cell types the same way as Hannah's data_only_rank.py, i.e. all 7 focus labels (fibroblasts, 4 macrophage,
    # 2 monocyte labels) weighted EQUALLY; max over every focus label, all donors and inflamed donors
    fm = c[[k for k in c.columns if k.startswith(("Fibroblasts", "Macrophages", "Monocytes", "Neutrophil_like"))]].max(axis=1)
    e = lambda x: np.clip(np.log10(x + 1) / 2, 0, 1)  # noqa: E731
    spec = ((fm + 1) / (c[other].max(axis=1) + 1)).clip(0, 1)
    rel_fm = (e(fm) * (0.85 + 0.15 * spec)).reindex(p.index).fillna(0)
    rel_mono = pd.Series(0.0, index=p.index)  # monocytes now inside rel_fm at full weight (Ed 01:10)
    sym2e = {s_: e_ for e_, s_ in p.hgnc_symbol.dropna().items()}
    rel_pair = pd.Series(0.0, index=p.index)
    for a_, b_ in PARTNERS:
        if a_ in sym2e and b_ in sym2e:
            ea, eb = sym2e[a_], sym2e[b_]
            rel_pair[ea] = max(rel_pair[ea], 0.6 * rel_fm[eb])
            rel_pair[eb] = max(rel_pair[eb], 0.6 * rel_fm[ea])
    out = pd.DataFrame({"focus_rel_fm": rel_fm, "focus_rel_mono": rel_mono, "focus_rel_pair": rel_pair})
    out["focus_rel"] = out.max(axis=1)
    out["focus_cpm_fib"] = c["Fibroblasts"].reindex(p.index)
    out["focus_cpm_mac"] = c["Macrophages"].reindex(p.index)
    out["focus_cpm_mono"] = c["Neutrophil_like"].reindex(p.index)
    return out


def optional(name):
    f = RES / name
    if f.exists():
        d = pd.read_csv(f).drop_duplicates("ensembl_id").set_index("ensembl_id")
        return d["score"]
    return None


def rnorm(x):
    return x.rank(pct=True).where(x > 0, 0.0)


def tractability(p, stage):
    clinical = p.drug_sm_clinical.notna() | p.drug_ab_clinical.notna()
    predicted = p.drug_sm_predictive_n.fillna(0) + p.drug_ab_predictive_n.fillna(0) > 0
    return np.select([p.drug_has_approved_drug.eq(True) | (stage >= 4), clinical | (stage >= 2),
                      predicted, p.drug_gene_type.isna()], [1., .8, .3, .2], 0.)


def core_metabolism(symbols):
    return symbols.fillna("").str.match(
        r"^(NDUF|ATP5|COX\d|UQCR|SDH[ABCD]|MRP[LS]|RPL|RPS|EIF\d|PSM[ABCD]|GART|ALAS|IDH[123]|GPD[12]|PGK|ENO\d|LDH[AB]|TPI1|GAPDH|POL[ADE]\d|PRIM\d|RRM\d|TYMS|DHFR)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lof", choices=["penalise", "exclude"], default="penalise")
    ap.add_argument("--lof-penalty", type=float, default=0.85,
                    help="score multiplier for loss-of-function-risk genes (judge: hidden list has known + novel targets)")
    ap.add_argument("--n1", type=int, default=35, help="max Tier 1 genes")
    ap.add_argument("--n12", type=int, default=75, help="max Tier 1 + Tier 2 genes in the top 100")
    ap.add_argument("--cap", type=int, default=10, help="max genes per pathway bucket (Tiers 2-3)")
    ap.add_argument("--tag", default="")
    ap.add_argument("--shrink-de", action="store_true", help="sensitivity run: shrink DE scoring LFCs using Wald SEs")
    ap.add_argument("--no-atlas", action="store_true",
                    help="ignore our atlas analysis (Hannah's DE + markers): priors only, for comparison")
    a = ap.parse_args()
    if a.shrink_de and (a.no_atlas or not a.tag or a.tag == "noatlas"):
        ap.error("--shrink-de needs atlas scoring and a separate output --tag")

    p = pd.read_csv(RES / "priors.csv", low_memory=False).drop_duplicates("ensembl_id").set_index("ensembl_id")
    if a.no_atlas:
        for c in ("de_score", "marker_score"):
            p[c] = np.nan
        for c in ("de_best_label", "de_log2FC", "de_padj", "de_replicated", "marker_label"):
            p[c] = np.nan
    else:
        s2e = atlas_sym2ens()
        p = p.join(de_score(s2e, shrink=a.shrink_de), how="left").join(marker_score(s2e), how="left")
    for name, col in (("ko_scores.csv", "ko_score"), ("axis_scores.csv", "axis_score")):
        s = None if a.no_atlas else optional(name)
        p[col] = s.reindex(p.index) if s is not None else np.nan
    num = ["genetics_score", "ot_overall", "ot_clinical", "de_score", "marker_score", "ko_score", "axis_score"]
    p[num] = p[num].fillna(0.0)
    for f in ("avoid", "lof_risk", "clinical_failure", "agonist_idea", "broad_mechanism", "implausible", "not_tier1"):
        p[f] = p[f].fillna(False).astype(bool)

    # clinical stage: OT U recent (prior_clinical) with OT-only fallback
    p["stage"] = p.clinical_max_stage_specific_inhibitory.fillna(p.clinot_max_stage_specific_inhibitory).fillna(0)
    p["stage_any_inhib"] = p.clinical_max_stage_inhibitory.fillna(p.clinot_max_stage_inhibitory).fillna(0)
    nspec = p.clinical_n_specific_drugs.fillna(p.clinot_n_specific_drugs).fillna(0)
    agon_only = p.clinical_agonist_only.fillna(p.clinot_agonist_only).fillna(False).astype(bool)
    recent = p.clinical_sources.fillna("").str.contains("recent", case=False)

    # graded druggability
    p["drug_score"] = tractability(p, p.stage)
    p["data_support"] = np.maximum.reduce([p.de_score, 0.8 * p.marker_score, p.ko_score.clip(0, 1), p.axis_score.clip(0, 1)])
    # Ed (01:20): the literature list must use the SAME cell-type context as Hannah's data_only_rank.py, so that the only
    # difference between the two lists is literature vs analysis. Gene universe = exactly Hannah's (genes detected in >=5% of
    # cells of >=1 of her 7 focus labels, technical genes removed: every gene in results/data_only_rank.csv).
    # No focus multiplier, no partner rescue, no monocyte weighting.
    hannah = pd.read_csv(RES / "data_only_rank.csv", usecols=["ensembl_id"]).ensembl_id
    # Fix 2 (02:25, Kang/Devin + Ed's Claude review): cytokines are burst-expressed (IL12B 63 CPM but 1% detection in inflamed
    # CXCL9/10+ macrophages), so the universe is Hannah's (>=5% detection) OR >=10 CPM in any focus label, all or inflamed donors.
    cpm = pd.read_csv(RES / "celltype_cpm.csv").drop_duplicates("ensembl_id").set_index("ensembl_id")
    fcols = [k for k in cpm.columns if k.startswith(("Fibroblasts", "Macrophages", "Monocytes", "Neutrophil_like"))]
    hi_cpm = set(cpm.index[cpm[fcols].max(axis=1) >= 10])
    p["in_hannah_universe"] = p.index.isin(set(hannah) | hi_cpm)
    p["focus_rel"] = p["focus_rel_fm"] = p["focus_rel_mono"] = p["focus_rel_pair"] = np.nan
    p["focus_cpm_fib"] = p["focus_cpm_mac"] = p["focus_cpm_mono"] = np.nan
    p["focus_mult"] = 1.0

    ess = p.drug_frac_dependent_lines.fillna(0)
    # core respiration / housekeeping metabolism: rises with immune activation, "druggable" only via unrelated drugs
    # (metformin, antifolates), not credible IBD targets
    core = core_metabolism(p.hgnc_symbol)
    p["core_metabolism"] = core
    protein = p.locus_group.eq("protein-coding gene") & p.hgnc_symbol.notna()
    base_ok = p.in_hannah_universe & protein & ~p.avoid & ~agon_only & ~p.agonist_idea & ~core & (ess < 0.9)  # agonist ideas go in the rationale, not the list
    # Ed decision: demote unless our data supports them. "Supports" = data >= 0.5 AND DE replicated in both cohorts
    supported = (p.data_support >= 0.5) & (p.de_replicated.fillna(0) >= 1)
    base_ok &= ~(p.implausible & ~supported)
    if a.lof == "exclude":
        base_ok &= ~p.lof_risk

    pen = pd.Series(1.0, index=p.index)
    pen *= np.where(ess >= 0.5, 0.5, 1.0)
    pen *= np.where(p.lof_risk, a.lof_penalty, 1.0)
    pen *= np.where(p.clinical_failure, 0.6, 1.0)
    pen *= np.where(p.broad_mechanism, 0.6, 1.0)
    pen *= np.where(p.drug_has_safety_liabilities.fillna(False).astype(bool), 0.9, 1.0)
    p["penalty"] = pen

    corroborated = (p.ot_clinical > 0) | (nspec >= 2) | recent
    # phase 3+ is enough; phase 2/3 also needs IBD biology (genetics, our data, or a CT.gov-verified recent programme)
    bio = (p.genetics_score >= 0.3) | (p.data_support >= 0.3) | recent
    t1 = base_ok & ((p.stage >= 3) | ((p.stage >= 2.5) & bio)) & corroborated & ~p.clinical_failure & ~p.broad_mechanism & ~p.lof_risk & ~p.not_tier1
    # focus-cell IBD genes (IRF5, PTGER4, LACC1, CCL2...) also enter Tier 2 on OT evidence
    # genetics-only / OT-only entries need clinical-grade tractability (fibroblasts express many structural genes with GWAS hits)
    # Fix 1 (02:25): a genetics-led arm for high-genetics IBD genes with predicted tractability (BACH2, GPR35, SMAD3, PTPN22, CCL20...),
    # and the OT-only arm now needs real IBD genetics, so oncology-only OT scores (TP53, AKT1, KIT, KMT2A, NOTCH1) can't qualify.
    t2 = base_ok & ~t1 & (((p.stage >= 2) & (p.drug_score >= 0.3)) |
                          ((p.genetics_score >= 0.5) & (p.drug_score >= 0.8)) |
                          ((p.genetics_score >= 0.75) & (p.drug_score >= 0.3)) |
                          # OT-only arm needs IBD genetics OR IBD-specific clinical evidence (keeps pan-JAK target JAK3; still blocks
                          # oncology-only OT scores, whose OT clinical score for IBD is ~0)
                          ((p.ot_overall >= 0.2) & ((p.genetics_score >= 0.3) | (p.ot_clinical >= 0.5)) & (p.drug_score >= 0.8)))
    # Tier 3 needs clinical-grade tractability (Kang review: predictive-only genes were filling Tier 3)
    t3 = base_ok & ~t1 & ~t2 & (p.data_support >= 0.3) & (p.drug_score >= 0.8)

    g, ot, ds, dr, st = rnorm(p.genetics_score), p.ot_overall, p.data_support, p.drug_score, p.stage / 4
    p["score_t1"] = (0.40 * st + 0.20 * g + 0.20 * ds + 0.20 * ot) * p.focus_mult
    # Fix 3 (02:25): raw genetics (the percentile compressed), and clinical stage enters directly (weight taken from drug_score)
    p["score_t2"] = (0.30 * p.genetics_score.clip(0, 1) + 0.25 * ot + 0.20 * ds + 0.10 * dr + 0.15 * st) * pen * p.focus_mult
    p["score_t3"] = (0.60 * ds + 0.20 * dr + 0.20 * ot) * pen * p.focus_mult
    p["tier"] = np.select([t1, t2, t3], [1, 2, 3], 0)
    p["score"] = np.select([t1, t2, t3], [p.score_t1, p.score_t2, p.score_t3], 0.0)
    elig = p[p.tier > 0].sort_values(["tier", "score"], ascending=[True, False]).copy()

    # assemble top 100: Tier 1 (<= n1), Tier 2 until n12, then Tier 3; pathway cap on Tiers 2-3
    picked, bucket_n = [], {}

    def take(df, limit):
        for e, r in df.iterrows():
            if len(picked) >= limit:
                return
            buckets = [b for b in str(r.pathways).split(";") if b and b != "nan"]
            if r.tier > 1 and any(bucket_n.get(b, 0) >= a.cap for b in buckets):
                continue
            picked.append(e)
            for b in buckets:
                bucket_n[b] = bucket_n.get(b, 0) + 1

    take(elig[elig.tier == 1], a.n1)
    take(elig[elig.tier == 2], a.n12)
    take(elig[elig.tier == 3], 100)
    if len(picked) < 100:  # backfill from remaining Tier 2 if Tier 3 ran short
        take(elig[(elig.tier == 2) & ~elig.index.isin(picked)], 100)

    elig["in_top100"] = elig.index.isin(picked)
    order = {e: i + 1 for i, e in enumerate(picked)}
    elig["rank"] = elig.index.map(order)
    cols = ["rank", "hgnc_symbol", "tier", "score", "focus_rel", "focus_rel_fm", "focus_rel_mono", "focus_rel_pair",
            "focus_cpm_fib", "focus_cpm_mac", "focus_cpm_mono", "stage", "genetics_score", "ot_overall", "ot_clinical", "data_support",
            "de_score", "de_best_label", "de_log2FC", "de_replicated", "marker_score", "marker_label", "ko_score", "axis_score",
            "drug_score", "penalty", "lof_risk", "clinical_failure", "broad_mechanism", "pathways", "clinical_drugs", "clinot_drugs"]
    full = elig.reset_index()[["ensembl_id"] + cols].sort_values(["rank", "tier", "score"], ascending=[True, True, False],
                                                                 na_position="last")
    sfx = f"_{a.tag}" if a.tag else ""
    full.to_csv(RES / f"ranked_full{sfx}.csv", index=False)
    SUB.mkdir(parents=True, exist_ok=True)
    top = full[full["rank"].notna()].sort_values("rank")
    top[["rank", "hgnc_symbol"]].rename(columns={"hgnc_symbol": "gene"}).astype({"rank": int}).to_csv(
        SUB / f"top100{sfx}.csv", index=False)
    print(f"eligible: T1 {int(t1.sum())}, T2 {int(t2.sum())}, T3 {int(t3.sum())}; top100 tiers:",
          top.tier.value_counts().sort_index().to_dict(), "| buckets:", dict(sorted(bucket_n.items())))
    print(", ".join(f"{int(r['rank'])}.{r.hgnc_symbol}" for _, r in top.iterrows()))


if __name__ == "__main__":
    main()
