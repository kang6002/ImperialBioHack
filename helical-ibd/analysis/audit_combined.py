"""Local proxies, not leaderboard scores. Run from helical-ibd after combined_submission.py."""
import numpy as np
import pandas as pd

from combined_submission import ROOT, read


def main():
    res = ROOT / "results"
    prior, data, lit, final = (read(res, n) for n in
                              ("priors", "data_only_rank", "ranked_full_noatlas", "combined_submission_evidence"))
    h = pd.read_csv(ROOT.parent / "data/external/hgnc_complete_set.txt", sep="\t", dtype=str,
                    usecols=["ensembl_gene_id", "locus_group"])
    pc = h.loc[h.locus_group.eq("protein-coding gene"), "ensembl_gene_id"]
    de = pd.concat(pd.read_csv(f) for f in sorted((res / "de").glob("de_*_inflamed_vs_healthy.csv")))
    raw = de[de.ensembl_id.isin(data.index.intersection(pc)) & de.padj.lt(.05) & de.log2FC.gt(0)]
    simple = raw.groupby("ensembl_id").log2FC.max().sort_values(ascending=False, kind="stable").head(100)
    reference = prior[prior.index.isin(pc)].ot_overall.nlargest(100)
    weights = 1 / np.log2(np.arange(2, 102))
    print("input,OT100_overlap,OT_nDCG_global,IBD_stage3plus,pathway_buckets,avoid,shared_with_final")
    for name, ids in [("DE", simple.index), ("atlas_model", data.nsmallest(100, "data_rank").index),
                      ("literature", lit.dropna(subset="rank").sort_values("rank").index),
                      ("combined", final.sort_values("rank").index)]:
        p = prior.reindex(ids)
        stage = p.clinical_max_stage_specific_inhibitory.fillna(p.clinot_max_stage_specific_inhibitory)
        # Linear OT relevance; common ideal DCG across lists (not their own sorted members).
        ndcg = np.dot(p.ot_overall.fillna(0), weights) / np.dot(reference, weights)
        print(name, ids.isin(reference.index).sum(), round(ndcg, 3), stage.ge(3).sum(),
              p.pathways.dropna().str.split(";").explode().nunique(), p.avoid.eq(True).sum(),
              ids.isin(final.index).sum(), sep=",")


if __name__ == "__main__":
    main()
