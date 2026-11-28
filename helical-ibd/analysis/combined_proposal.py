"""Hannah's PROPOSAL for combining the literature list with the atlas data. Not a submission: it writes only
results/combined_proposal.csv and never touches rank.py, priors or submission/. Adopting it is Ed's call.

Block 1  Ed's Tier 1 in Ed's top 100 (approved / phase-3 IBD targets), unchanged and in Ed's order. These are the genes most
         likely on the hidden list, and expression data can't see most of them (drugs act on the protein, not its level).
Block 2  "Double-supported": in Ed's top 100 AND in the data-only top N_DATA (atlas + model evidence), excluding
         clinical_failure / avoid / broad_mechanism. In Ed's order, data rank as tiebreak.
Block 3  The rest of Ed's top 100, in Ed's order (the clinical failures keep their penalised positions here).
(Block 4, data-only novel druggable genes, is deferred until a druggability column exists for the data list.)

The membership is identical to Ed's top 100; only the order changes.

Usage: python analysis/combined_proposal.py [--res results] [--ed-ranking results/ranked_full_noatlas.csv] [--n-data 400]
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default="results")
    ap.add_argument("--ed-ranking", default="results/ranked_full_noatlas.csv")
    ap.add_argument("--n-data", type=int, default=400)
    a = ap.parse_args()
    R = Path(a.res)

    ed = pd.read_csv(a.ed_ranking).drop_duplicates("ensembl_id")
    top = ed[ed["rank"] <= 100].copy()
    d = pd.read_csv(R / "data_only_rank.csv")[["ensembl_id", "data_rank", "combined_score", "best_label"]]
    top = top.merge(d, on="ensembl_id", how="left")
    flag = lambda c: top[c].fillna(False).astype(bool) if c in top else pd.Series(False, index=top.index)
    bad = flag("clinical_failure") | flag("avoid") | flag("broad_mechanism")

    b1 = top.tier.eq(1)
    b2 = ~b1 & (top.data_rank <= a.n_data) & ~bad
    top["block"] = 3
    top.loc[b2, "block"] = 2
    top.loc[b1, "block"] = 1
    top["reason"] = "Ed Tier 1 (clinical-stage target)"
    top.loc[b2, "reason"] = f"in Ed top 100 AND data top {a.n_data}"
    top.loc[top.block.eq(3), "reason"] = "Ed top 100"
    top.loc[top.block.eq(3) & bad & (top.data_rank <= a.n_data),
            "reason"] = f"data top {a.n_data} but clinical failure / avoid: not promoted"
    top = top.sort_values(["block", "rank", "data_rank"]).reset_index(drop=True)
    top.insert(0, "proposal_rank", range(1, len(top) + 1))
    out = top.rename(columns={"rank": "ed_rank", "hgnc_symbol": "gene"})[
        ["proposal_rank", "gene", "ensembl_id", "block", "ed_rank", "data_rank", "tier", "reason", "combined_score",
         "best_label"]]
    out.to_csv(R / "combined_proposal.csv", index=False)

    print(f"wrote {R/'combined_proposal.csv'}: {len(out)} genes; blocks {out.block.value_counts().sort_index().to_dict()}")
    for b in (1, 2):
        print(f"  block {b}: " + ", ".join(f"{g} ({e:.0f}->{p})" for g, e, p in
                                           out.loc[out.block == b, ["gene", "ed_rank", "proposal_rank"]].values))
    print("  not promoted (clinical failure / avoid):", ", ".join(out.loc[out.reason.str.startswith("data top"), "gene"]))
    mv = (out.ed_rank - out.proposal_rank)
    print(f"  moved: {int((mv != 0).sum())} genes; biggest drops: " +
          ", ".join(f"{g} {e:.0f}->{p}" for g, e, p in out.loc[mv.nsmallest(5).index, ["gene", "ed_rank", "proposal_rank"]].values))


if __name__ == "__main__":
    main()
