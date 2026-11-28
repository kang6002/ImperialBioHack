"""Merge all 2B prior files into helical-ibd/results/priors.csv (owner: Ed).

Inputs (any may be missing; rerun when new ones land):
  prior_genetics.csv       (Ed, B2)       prior_clinical.csv      (Kang, B1)
  prior_druggability.csv   (Kang, B3)     prior_literature.csv    (Kang, B4)
  curated_lists.csv        (Ed, Step 4)
Output: one row per ensembl_id with a current HGNC symbol (hgnc_symbol), all prior columns prefixed by
source, plus flags: avoid, lof_risk, agonist_idea, broad_mechanism, pathways (';'-joined buckets).
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "helical-ibd" / "results"
HGNC = ROOT / "data" / "external" / "hgnc_complete_set.txt"
SOURCES = {"genetics": "prior_genetics.csv", "clinot": "prior_clinical_ot.csv", "clinical": "prior_clinical.csv",
           "drug": "prior_druggability.csv", "lit": "prior_literature.csv"}


def main():
    frames, present = [], []
    for tag, fn in SOURCES.items():
        p = RES / fn
        if not p.exists():
            print(f"missing (skipped): {fn}")
            continue
        d = pd.read_csv(p).dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id")
        d = d.drop(columns=[c for c in ("symbol",) if c in d]).set_index("ensembl_id")
        d.columns = [c if c.startswith(("ot_", "eqtl_", "genetics_", "monogenic")) else f"{tag}_{c}" for c in d.columns]
        frames.append(d)
        present.append(fn)
    df = pd.concat(frames, axis=1, join="outer")
    df.index.name = "ensembl_id"

    cur = pd.read_csv(RES / "curated_lists.csv")
    for flag in ("avoid", "lof_risk", "clinical_failure", "agonist_idea", "broad_mechanism", "implausible", "not_tier1"):
        sub = cur[cur["list"] == flag].set_index("ensembl_id")["reason"]
        df = df.reindex(df.index.union(sub.index))
        df[flag] = df.index.isin(sub.index)
        df[f"{flag}_reason"] = sub.reindex(df.index)
    pw = cur[cur["list"].str.startswith("pathway:")].assign(b=lambda x: x["list"].str[8:])
    pw = pw.groupby("ensembl_id")["b"].agg(";".join)
    df = df.reindex(df.index.union(pw.index))
    df["pathways"] = pw.reindex(df.index)
    for flag in ("avoid", "lof_risk", "clinical_failure", "agonist_idea", "broad_mechanism", "implausible", "not_tier1"):
        df[flag] = df[flag].fillna(False).astype(bool)

    h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id", "locus_group"])
    h = h.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    df.insert(0, "hgnc_symbol", h["symbol"].reindex(df.index))
    df.insert(1, "locus_group", h["locus_group"].reindex(df.index))
    no_hgnc = df["hgnc_symbol"].isna().sum()

    df = df.reset_index().sort_values("ot_overall", ascending=False, na_position="last")
    df.to_csv(RES / "priors.csv", index=False)
    print(f"priors.csv: {len(df)} genes, {df.shape[1]} columns; inputs: {present}; no current HGNC symbol: {no_hgnc}")


if __name__ == "__main__":
    main()
