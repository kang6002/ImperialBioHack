"""Step-4 checks for results/three_section_proposal.csv. Never writes to submission/.

1. validate_submission.py on a scratch rank,gene copy (in a temp dir)
2. no curated avoid / clinical_failure gene; exactly 100 unique genes
3. how many genes differ from Ed's top 100; nDCG@100 proxy (relevance = OT overall), same definition as audit_combined.py:
   linear OT relevance from priors.csv, common ideal DCG = top 100 protein-coding genes by OT overall
4. section C one-line rationales
Usage (from helical-ibd/): python analysis/check_three_section.py
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

R = Path("results")
P = pd.read_csv(R / "three_section_proposal.csv")
ed = pd.read_csv(R / "ranked_full_noatlas.csv").drop_duplicates("ensembl_id")
E = ed[ed["rank"].le(100)].sort_values("rank")
cur = pd.read_csv(R / "curated_lists.csv")
pri = pd.read_csv(R / "priors.csv", low_memory=False).drop_duplicates("ensembl_id").set_index("ensembl_id")
h = pd.read_csv("../data/external/hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["ensembl_gene_id", "locus_group"])

# 1 validator on a scratch copy
with tempfile.TemporaryDirectory() as td:
    f = Path(td) / "three_section_top100.csv"
    P[["rank", "gene"]].to_csv(f, index=False)
    v = subprocess.run([sys.executable, "-I", "analysis/validate_submission.py", str(f)], capture_output=True, text=True)
    print("validate_submission.py:", v.stdout.strip().replace(str(f), "<scratch>/three_section_top100.csv"), v.stderr.strip()[-300:])

# 2 integrity
bad = cur[cur.list.isin(["avoid", "clinical_failure"])]
hit = P[P.ensembl_id.isin(bad.ensembl_id) | P.gene.isin(bad.symbol)]
print(f"rows {len(P)}, unique genes {P.gene.nunique()}, unique Ensembl {P.ensembl_id.nunique()}; "
      f"avoid/clinical_failure hits: {hit.gene.tolist() or 'none'}; sections {P.section.value_counts().to_dict()}")

# 3 difference vs Ed and nDCG proxy
new = P[~P.ensembl_id.isin(E.ensembl_id)]
gone = E[~E.ensembl_id.isin(P.ensembl_id)]
print(f"genes not in Ed's top 100: {len(new)} ({', '.join(new.gene)})")
print(f"Ed top-100 genes not in the proposal: {len(gone)} ({', '.join(gone.hgnc_symbol)})")
pc = set(h.ensembl_gene_id[h.locus_group.eq("protein-coding gene")])
ref = pri[pri.index.isin(pc)].ot_overall.nlargest(100).values
w = 1 / np.log2(np.arange(2, 102))
def ndcg(ids):
    rel = pri.ot_overall.reindex(list(ids)).fillna(0).values
    return float(np.dot(rel, w[: len(rel)]) / np.dot(ref, w))  # same 100-slot ideal for every list
comb = Path("submission/top100_combined.csv")
print(f"nDCG@100 proxy (OT overall): Ed top100 {ndcg(E.ensembl_id):.3f} | proposal {ndcg(P.ensembl_id):.3f}"
      f" | proposal sections A+B only, in order {ndcg(P[P.section != 'C'].ensembl_id):.3f}")
print(f"OT overall of section C genes (0 if absent from priors.csv): median "
      f"{pri.ot_overall.reindex(P[P.section == 'C'].ensembl_id).fillna(0).median():.3f}; "
      f"in priors.csv: {int(P[P.section == 'C'].ensembl_id.isin(pri.index).sum())}/20")

# 4 section C rationales
print("\nSECTION C (rank, gene: one-line rationale)")
for r in P[P.section == "C"].itertuples():
    print(f"  {r.rank:3d} {r.gene}: {r.reason}")
