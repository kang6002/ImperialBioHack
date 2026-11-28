"""Opportunity A (TLRJ): experimental direction of effect from knockout-colitis papers (Amass BiomedCore).

Step 1 (this script, PAID ~5 credits/gene): for each gene, BiomedCore search "<SYMBOL> knockout colitis",
limit=20 (same price as 5), minCitationCount=20. Responses are cached (amass_client), so re-runs are free.
Writes results/exp_direction_evidence.jsonl: gene, query, and per paper PMID / title / year / citations / abstract.

Step 2 (Kang's Claude, by reading the abstracts): results/exp_direction.csv with
  ensembl_id, symbol, exp_direction ∈ {protects, worsens, context_dependent, no_evidence},
  exp_celltype (global/immune/epithelial/stromal), exp_model (DSS/TNBS/T-cell transfer/Il10-/-/...), exp_pmids, note.
Rule: the knocked-out gene must be the query gene, not an Il10-/- background strain.

Requires an approved AMASS REQUEST in team/STATUS.md. Usage: python exp_direction_search.py --max-credits 210
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import amass_client as A  # noqa: E402

RES = Path(__file__).resolve().parents[1] / "results"
GENES = ("ADAM17 ITGAL IL1R1 NOD2 HDAC7 EGFR CD6 CD28 PPP5C SYK RSPO3 IL6R TNFSF4 CD200 MUC1 IL33R ALOX5AP PRKCQ "
         "ERAP2 ERAP1 PDE4A SLC9A3 FAP PTGIR CCR1 CYLD RIPK2 AHR NFKBIA RORC TLR4 CD40LG TRAF3IP2 MAPK14 SH2B3 "
         "BACH2 GPR35 GPR183 STAT3").split()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-credits", type=int, required=True)
    ap.add_argument("--genes", nargs="*", default=GENES)
    ap.add_argument("--min-cites", type=int, default=20,
                    help="Ed's review: retry genes with no relevant KO paper at 0 (recent papers lack citations)")
    ap.add_argument("--out", default="exp_direction_evidence.jsonl")
    ap.add_argument("--query", default="{g} knockout colitis",
                    help='template; focus-cell version: "{g} myeloid macrophage fibroblast knockout colitis"')
    args = ap.parse_args()
    # amass_client's credit counter starts at 0 in every process, so --max-credits caps THIS run (Ed's check 1)
    pri = pd.read_csv(RES / "priors.csv", usecols=["ensembl_id", "hgnc_symbol"], low_memory=False).dropna()
    s2e = dict(zip(pri.hgnc_symbol, pri.ensembl_id))
    missing = [g for g in args.genes if g not in s2e]
    if missing:
        raise SystemExit(f"symbols not in priors.csv (fix before spending): {missing}")
    out = RES / args.out
    with out.open("w") as fh:
        for g in args.genes:
            if A.stats()["credits"] + 5 > args.max_credits:
                print(f"cap reached before {g}; re-run with a higher cap (cached genes are free)")
                break
            q = args.query.format(g=g)
            r = A.search("biomedcore", [("query", q), ("limit", 20), ("minCitationCount", args.min_cites)])
            papers = [{k: p.get(k) for k in ("pmid", "title", "publicationDate", "citationCount", "abstract")} for p in r]
            fh.write(json.dumps({"symbol": g, "ensembl_id": s2e[g], "query": q, "papers": papers}) + "\n")
            print(f"{g:9s} {len(papers):2d} papers | credits {A.stats()['credits']}")
    print("done:", A.stats())


if __name__ == "__main__":
    main()
