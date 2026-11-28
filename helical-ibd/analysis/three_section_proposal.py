"""Three-section 100-gene PROPOSAL for the submission-1 combination (Hannah). Writes results/three_section_proposal.csv only;
never touches rank.py, priors.csv or submission/.

  A  clinically validated (~10): Ed's Tier 1 in his top 100 with a phase >= 3 specific inhibitor (stage >= 3), in Ed's order,
     plus IL23R (Ed-approved, STATUS 03:10). Tier-1 genes below phase 3 (e.g. IL36R at 2.5) go to B.
  B  genetics / literature-led: Ed's remaining list in his order (ranked genes first, then his unranked eligible genes by
     score), minus A, minus C, minus the 20 GWAS bystanders Ed approved dropping (STATUS 03:10), minus any curated avoid /
     clinical_failure gene; truncated to fill exactly 100.
  C  data + model-led novelty (20 slots): the top 20 of results/section_c_candidates.csv (pass_all), in its order.
     If fewer than 20 qualify, the spare slots go to B.
  Final order: A, B, C.  `gene` = current HGNC symbol (via Ensembl ID).

Usage: python analysis/three_section_proposal.py [--res results] [--hgnc ../data/external/hgnc_complete_set.txt]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

N_TOTAL, N_C = 100, 20
IL23R = "ENSG00000162594"
BYSTANDERS = ["TSPAN14", "SMURF1", "DLD", "B3GNT2", "AKAP11", "SLC39A11", "DCBLD1", "NDFIP1", "BLTP1", "GPSM1", "SPRED2",
              "TMCO4", "PUS10", "ERGIC1", "LPP", "NXPE1", "ADCY7", "TET2", "CDKAL1", "GALC"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default="results")
    ap.add_argument("--hgnc", default="../data/external/hgnc_complete_set.txt")
    a = ap.parse_args()
    R = Path(a.res)

    h = pd.read_csv(a.hgnc, sep="\t", dtype=str, usecols=["symbol", "locus_group", "ensembl_gene_id"]).dropna(subset=["ensembl_gene_id"])
    h = h.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    ed = pd.read_csv(R / "ranked_full_noatlas.csv").drop_duplicates("ensembl_id")
    ed = ed.assign(_ranked=ed["rank"].notna()).sort_values(["_ranked", "rank", "score"], ascending=[False, True, False])
    priors = pd.read_csv(R / "priors.csv", low_memory=False).drop_duplicates("ensembl_id").set_index("ensembl_id")
    cur = pd.read_csv(R / "curated_lists.csv")
    bad_ids = set(cur.ensembl_id[cur.list.isin(["avoid", "clinical_failure"])])
    C = pd.read_csv(R / "section_c_candidates.csv")
    C = C[C.pass_all.astype(str).eq("True")].sort_values("c_rank")
    drug = pd.read_csv(R / "data_only_druggability.csv").set_index("ensembl_id")
    d = pd.read_csv(R / "data_only_rank.csv").set_index("ensembl_id")
    oe = pd.read_csv(R / "oe_screen_fibroblasts_scores.csv")
    oe = oe[oe.ensembl_id.notna()].drop_duplicates("ensembl_id").set_index("ensembl_id")
    ax = pd.read_csv(R / "axis_scores_sct.csv").drop_duplicates("ensembl_id").set_index("ensembl_id")

    # A
    top = ed[ed["rank"].le(100)]
    A = top[top.tier.eq(1) & top.stage.ge(3)]
    a_rows = [{"ensembl_id": e, "section": "A", "reason": f"Ed Tier 1: phase {s:g} specific inhibitor"} for e, s in zip(A.ensembl_id, A.stage)]
    il23r_stage = priors.clinical_max_stage_specific_inhibitory.get(IL23R, np.nan)
    a_rows.append({"ensembl_id": IL23R, "section": "A",
                   "reason": f"IL23R (Ed-approved, STATUS 03:10): phase {il23r_stage:g} (icotrokinra); receptor for IL-23 made by inflammatory macrophages"})
    a_ids = [r["ensembl_id"] for r in a_rows]
    demoted = top[top.tier.eq(1) & ~top.stage.ge(3)].hgnc_symbol.tolist()

    # C
    c_take = C[~C.ensembl_id.isin(a_ids)].head(N_C)
    n_c = len(c_take)

    def c_reason(r):
        parts = []
        if str(r.data_replicated_up) == "True":
            parts.append("replicated up: " + str(r.data_replicated_evidence).split(";")[0])
        if str(r.data_state_marker_top10) == "True":
            parts.append(f"state marker {r.state_marker_label} ({r.state_marker_score:.2f})")
        if str(r.model_axis) == "True":
            parts.append(f"Geneformer axis rho {r.axis_score:.2f} ({r.axis_best_label})")
        if str(r.model_oe_hit) == "True":
            parts.append(f"OE z {r.oe_z:.1f}")
        parts.append(f"druggable {r.drug_score:g} ({r.drug_basis})")
        return "; ".join(parts)

    c_rows = [{"ensembl_id": r.ensembl_id, "section": "C", "reason": c_reason(r)} for r in c_take.itertuples()]

    # B
    used = set(a_ids) | set(c_take.ensembl_id)
    byst = ed.hgnc_symbol.isin(BYSTANDERS)
    pool_b = ed[~ed.ensembl_id.isin(used) & ~byst & ~ed.ensembl_id.isin(bad_ids)]
    removed_bad = ed[ed.ensembl_id.isin(bad_ids) & ed["rank"].le(100)].hgnc_symbol.tolist()
    removed_byst = ed[byst & ed["rank"].le(100)].hgnc_symbol.tolist()
    n_b = N_TOTAL - len(a_rows) - n_c
    B = pool_b.head(n_b)
    assert len(B) == n_b, f"only {len(B)} B genes available, need {n_b}"
    b_rows = [{"ensembl_id": e, "section": "B",
               "reason": ("Ed literature list (genetics/clinical-led)" if rk == rk else "Ed eligible, below his top 100 (fills a freed slot)")}
              for e, rk in zip(B.ensembl_id, B["rank"])]

    P = pd.DataFrame(a_rows + b_rows + c_rows)
    P.insert(0, "rank", np.arange(1, len(P) + 1))
    P.insert(1, "gene", h.symbol.reindex(P.ensembl_id).values)
    edr = ed.set_index("ensembl_id")
    P["ed_rank"] = edr["rank"].reindex(P.ensembl_id).values
    P["data_rank"] = d.data_rank.reindex(P.ensembl_id).values
    P["drug_score"] = drug.drug_score.reindex(P.ensembl_id).values
    P["oe_z"] = oe.z_vs_neg.reindex(P.ensembl_id).values
    P["axis_score"] = ax.score.reindex(P.ensembl_id).values
    P = P[["rank", "gene", "ensembl_id", "section", "reason", "ed_rank", "data_rank", "drug_score", "oe_z", "axis_score"]]
    assert len(P) == N_TOTAL and P.ensembl_id.is_unique and P.gene.notna().all() and P.gene.is_unique
    P.to_csv(R / "three_section_proposal.csv", index=False)

    print(f"wrote {R/'three_section_proposal.csv'}: {len(P)} genes = A {len(a_rows)} / B {n_b} / C {n_c}")
    if n_c < N_C:
        print(f"  only {n_c} section-C genes qualified; {N_C - n_c} spare slots given to B")
    print("  Tier-1 below phase 3, moved to B:", ", ".join(demoted) or "none")
    print("  Ed top-100 genes dropped as approved GWAS bystanders:", ", ".join(removed_byst) or "none")
    print("  Ed top-100 genes dropped as avoid/clinical_failure:", ", ".join(removed_bad) or "none")
    print("  B filled from Ed's genes below his top 100:", ", ".join(B[B["rank"].isna()].hgnc_symbol) or "none")
    print("  A:", ", ".join(P[P.section == "A"].gene))
    print("  C:", ", ".join(P[P.section == "C"].gene))


if __name__ == "__main__":
    main()
