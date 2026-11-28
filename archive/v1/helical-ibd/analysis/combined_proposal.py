"""Optional combined ordering of the literature top 100. Never writes to submission/.

Usage (from helical-ibd): python analysis/combined_proposal.py
"""
import argparse
from pathlib import Path

import pandas as pd


DEFAULT_CAP = 0.01


def propose(ed, data, priors, cap=DEFAULT_CAP):
    if not 0 <= cap <= 0.10:
        raise ValueError("bonus cap must be between 0 and 0.10")
    top = ed[ed["rank"].between(1, 100)].copy()
    if sorted(top["rank"]) != list(range(1, 101)) or top.ensembl_id.duplicated().any():
        raise ValueError("expected the current 100 distinct ranked literature targets")
    if top.data_support.ne(0).any():
        raise ValueError("use the literature-only ranking to avoid counting atlas support twice")

    top = top.merge(data[["ensembl_id", "data_rank", "combined_score", "best_label"]],
                    on="ensembl_id", how="left", validate="one_to_one")
    top = top.merge(priors[["ensembl_id", "ot_animal_model"]], on="ensembl_id", how="left", validate="one_to_one")
    # data_only_rank sums three positive-component percentiles; no measurement gives no bonus.
    support = top.combined_score.fillna(0)
    if not support.between(0, 3).all():
        raise ValueError("unexpected scale for the sum of three atlas components")
    can_promote = top.tier.eq(2) & ~top[["clinical_failure", "lof_risk", "broad_mechanism"]].any(axis=1)
    top["atlas_bonus"] = (cap * support / 3 * top.penalty).where(can_promote, 0.)
    top["proposal_score"] = top.score + top.atlas_bonus
    top["proposal_rank"] = top["rank"].astype(int)
    t2 = top[top.tier.eq(2)].sort_values(["proposal_score", "rank"], ascending=[False, True])
    top.loc[t2.index, "proposal_rank"] = sorted(t2["rank"].astype(int))
    return top.sort_values("proposal_rank").rename(columns={"hgnc_symbol": "gene", "rank": "ed_rank"})[
        ["proposal_rank", "gene", "ensembl_id", "ed_rank", "tier", "score", "atlas_bonus", "proposal_score",
         "data_rank", "combined_score", "best_label", "ot_animal_model"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", type=Path, default=Path("results"))
    ap.add_argument("--ed-ranking", type=Path, help="defaults to ranked_full_noatlas.csv under --res")
    ap.add_argument("--bonus-cap", type=float, default=DEFAULT_CAP)
    a = ap.parse_args()
    out = propose(pd.read_csv(a.ed_ranking or a.res / "ranked_full_noatlas.csv"),
                  pd.read_csv(a.res / "data_only_rank.csv"),
                  pd.read_csv(a.res / "priors.csv", usecols=["ensembl_id", "ot_animal_model"]), a.bonus_cap)
    filename = "combined_proposal.csv" if a.bonus_cap == DEFAULT_CAP else f"combined_proposal_cap_{a.bonus_cap}.csv"
    out.to_csv(a.res / filename, index=False)
    print(f"{filename}: {len(out)} targets; {(out.ed_rank != out.proposal_rank).sum()} changed positions")


if __name__ == "__main__":
    main()
