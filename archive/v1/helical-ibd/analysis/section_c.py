"""Section C candidates: data- and model-led novelty for the three-section proposal (Hannah).

Candidate pool = the data-only top 1,000 (those have a drug_score in results/data_only_druggability.csv).
A gene enters section C only if it passes ALL gates:
  1 DATA    replicated up-regulation in a primary focus label (results/de/de_<label>_inflamed_vs_healthy.csv: padj < 0.05,
            log2FC > 0, replicated == True), OR a state-marker score in the top 10% of the data-only universe (by rank; > 0)
  2 MODEL   axis_score > 0 (results/axis_scores_sct.csv; ITGA4+ excluded), OR an overexpression hit
            (results/oe_screen_fibroblasts_scores.csv: z_vs_neg > 2 and not model_invisible)
  3 DRUG    drug_score >= 0.5 (no Open Targets association gate)
  4 EXCLUDE curated avoid / clinical_failure / broad_mechanism / implausible / agonist_idea (results/curated_lists.csv;
            agonist_idea as in rank.py's exclusions);
            core metabolism (rank.py's core_metabolism rule); negative-feedback brakes; generic interferon-response genes
            unless an OE hit with z > 3; DepMap-essential in >= 50% of lines;
            and (validity, required for submission) not a current HGNC protein-coding symbol.
  Order     by data_rank; OE z-score as the tiebreaker.
Flag (reported, not excluded, as rank.py only penalises it): lof_risk.

Output: results/section_c_candidates.csv: every evaluated gene, with per-gate evidence, pass/fail reason and in_ed_top100.
Usage: python analysis/section_c.py [--res results] [--hgnc ../data/external/hgnc_complete_set.txt]
"""
from __future__ import annotations

import argparse
import importlib.util
import re
from pathlib import Path

import numpy as np
import pandas as pd

PRIMARY = {"Fibroblasts": "Fibroblasts", "Macrophages CD163-hi": "Macrophages_CD163_hi",
           "Macrophages CD163-lo": "Macrophages_CD163_lo", "Macrophages ITGA4+": "Macrophages_ITGA4"}
BRAKES = {"IL10", "IL10RA", "IL10RB", "TNFAIP3", "PTPN2", "PTPN22", "SOCS1", "SOCS3"}
IFN = {"GBP1", "GBP2", "GBP3", "GBP4", "GBP5", "TAP1", "IRF1", "PARP9", "WARS", "WARS1", "PSME2", "LAP3", "PLSCR1", "ETV7",
       "ANKRD22", "IFIH1", "FCGR1A", "FCGR1B"}
# agonist_idea is excluded too: rank.py's base_ok removes it ("agonist ideas go in the rationale, not the list");
# an inhibition list must not contain a gene whose therapeutic hypothesis is agonism (e.g. CSF2RB / sargramostim).
EXCL_LISTS = ["avoid", "clinical_failure", "broad_mechanism", "implausible", "agonist_idea"]
FLAG_LISTS = ["lof_risk"]
SM_TOP_FRAC, OE_Z, OE_Z_IFN, DRUG_MIN, ESS_MAX = 0.10, 2.0, 3.0, 0.5, 0.5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default="results")
    ap.add_argument("--hgnc", default="../data/external/hgnc_complete_set.txt")
    ap.add_argument("--rank-py", default="analysis/rank.py")
    a = ap.parse_args()
    R = Path(a.res)

    d = pd.read_csv(R / "data_only_rank.csv")
    drug = pd.read_csv(R / "data_only_druggability.csv")
    pool = drug.merge(d[["ensembl_id", "state_marker_score", "state_marker_label", "axis_score", "axis_best_label"]],
                      on="ensembl_id", how="left").set_index("ensembl_id")

    # HGNC current symbols (Ed's validator uses the same file)
    h = pd.read_csv(a.hgnc, sep="\t", dtype=str, usecols=["symbol", "locus_group", "ensembl_gene_id"]).dropna(subset=["ensembl_gene_id"])
    h = h.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    pool["hgnc_symbol"] = h.symbol.reindex(pool.index)
    pool["protein_coding"] = h.locus_group.reindex(pool.index).eq("protein-coding gene")

    # gate 1: data
    rep = []
    for lab, s in PRIMARY.items():
        x = pd.read_csv(R / "de" / f"de_{s}_inflamed_vs_healthy.csv")
        x = x[(x.padj < 0.05) & (x.log2FC > 0) & x.replicated.astype(str).eq("True")]
        rep.append(x.assign(label=lab)[["ensembl_id", "label", "log2FC", "padj"]])
    rep = pd.concat(rep)
    rep_ev = rep.sort_values("log2FC", ascending=False).groupby("ensembl_id").apply(
        lambda g: "; ".join(f"{l} {fc:+.2f} (padj {p:.0e})" for l, fc, p in zip(g.label, g.log2FC, g.padj)), include_groups=False)
    sm_rank = d.state_marker_score.fillna(0).rank(ascending=False, method="min")
    sm_top = set(d.ensembl_id[(sm_rank <= SM_TOP_FRAC * len(d)) & (d.state_marker_score.fillna(0) > 0)])
    sm_strict = set(d.ensembl_id[d.state_marker_score.fillna(0) >= np.quantile(d.state_marker_score[d.state_marker_score > 0], 0.9)])
    pool["data_replicated_up"] = pool.index.isin(rep_ev.index)
    pool["data_replicated_evidence"] = rep_ev.reindex(pool.index)
    pool["data_state_marker_top10"] = pool.index.isin(sm_top)
    pool["data_state_marker_top10_strict"] = pool.index.isin(sm_strict)
    pool["gate_data"] = pool.data_replicated_up | pool.data_state_marker_top10

    # gate 2: model
    oe = pd.read_csv(R / "oe_screen_fibroblasts_scores.csv")
    oe = oe[oe.role.eq("candidate") & oe.ensembl_id.notna()].drop_duplicates("ensembl_id").set_index("ensembl_id")
    pool["oe_z"] = oe.z_vs_neg.reindex(pool.index)
    pool["oe_invisible"] = oe.model_invisible.reindex(pool.index).astype("boolean")
    pool["model_oe_hit"] = (pool.oe_z > OE_Z) & ~pool.oe_invisible.fillna(True).astype(bool)
    pool["model_axis"] = pool.axis_score.fillna(0) > 0
    pool["gate_model"] = pool.model_axis | pool.model_oe_hit

    # gate 3: druggable
    pool["gate_drug"] = pool.drug_score >= DRUG_MIN

    # gate 4: exclusions
    cur = pd.read_csv(R / "curated_lists.csv")
    spec = importlib.util.spec_from_file_location("rank", a.rank_py)
    rk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rk)
    sym = pool.hgnc_symbol.fillna(pool.symbol)
    reasons = {g: [] for g in pool.index}
    for lst in EXCL_LISTS:
        ids = set(cur.ensembl_id[cur.list == lst]) | set(sym.index[sym.isin(cur.symbol[cur.list == lst])])
        for g in pool.index.intersection(list(ids)):
            reasons[g].append(lst)
    for g in pool.index[rk.core_metabolism(sym).values]:
        reasons[g].append("core_metabolism")
    for g in pool.index[sym.isin(BRAKES).values]:
        reasons[g].append("negative-feedback brake")
    ifn = sym.isin(IFN) & ~(pool.oe_z.fillna(-np.inf) > OE_Z_IFN)
    for g in pool.index[ifn.values]:
        reasons[g].append("generic IFN-response")
    for g in pool.index[(pool.frac_dependent_lines.fillna(0) >= ESS_MAX).values]:
        reasons[g].append("DepMap essential >=50%")
    for g in pool.index[~pool.protein_coding.values]:
        reasons[g].append("not current HGNC protein-coding")
    pool["exclusion"] = pd.Series({g: "; ".join(r) for g, r in reasons.items()})
    pool["gate_exclusions_clear"] = pool.exclusion.eq("")
    for lst in FLAG_LISTS:
        ids = set(cur.ensembl_id[cur.list == lst]) | set(sym.index[sym.isin(cur.symbol[cur.list == lst])])
        pool[f"flag_{lst}"] = pool.index.isin(list(ids))

    pool["pass_all"] = pool.gate_data & pool.gate_model & pool.gate_drug & pool.gate_exclusions_clear
    ed = pd.read_csv(R / "ranked_full_noatlas.csv").drop_duplicates("ensembl_id").set_index("ensembl_id")
    pool["ed_rank"] = ed["rank"].reindex(pool.index)
    pool["in_ed_top100"] = pool.ed_rank.le(100).fillna(False)
    pool = pool.sort_values(["pass_all", "data_rank", "oe_z"], ascending=[False, True, False], na_position="last")
    pool["c_rank"] = np.where(pool.pass_all, np.cumsum(pool.pass_all), np.nan)
    cols = ["c_rank", "hgnc_symbol", "symbol", "data_rank", "pass_all", "gate_data", "data_replicated_up", "data_replicated_evidence",
            "data_state_marker_top10", "data_state_marker_top10_strict", "state_marker_score", "state_marker_label",
            "gate_model", "model_axis", "axis_score", "axis_best_label", "model_oe_hit", "oe_z", "oe_invisible",
            "gate_drug", "drug_score", "drug_basis", "target_class", "frac_dependent_lines",
            "gate_exclusions_clear", "exclusion", "flag_lof_risk", "ed_rank", "in_ed_top100"]
    pool[cols].rename_axis("ensembl_id").to_csv(R / "section_c_candidates.csv")

    P = pool[pool.pass_all]
    print(f"evaluated {len(pool)} genes (data-only top 1,000). Gates passed: data {int(pool.gate_data.sum())}, "
          f"model {int(pool.gate_model.sum())}, drug {int(pool.gate_drug.sum())}, exclusions clear {int(pool.gate_exclusions_clear.sum())}")
    print(f"PASS ALL: {len(P)} genes; NOT in Ed's top 100: {int((~P.in_ed_top100).sum())}; "
          f"lof_risk flags among passers: {', '.join(P.hgnc_symbol[P.flag_lof_risk]) or 'none'}")
    print(f"  (stricter state-marker reading, top 10% of positive scores only: would pass {int((P.data_replicated_up | P.data_state_marker_top10_strict).sum())})")
    print("exclusion reasons among genes that pass data+model+drug:",
          pool[pool.gate_data & pool.gate_model & pool.gate_drug & ~pool.gate_exclusions_clear].exclusion.str.split("; ").explode().value_counts().to_dict())
    print(P.head(30)[["c_rank", "hgnc_symbol", "data_rank", "drug_score", "axis_score", "oe_z", "in_ed_top100", "ed_rank"]].to_string())


if __name__ == "__main__":
    main()
