"""B2 genetics prior (owner: Ed).

Outputs helical-ibd/results/prior_genetics.csv, one row per gene keyed on ensembl_id:
  - Open Targets association with Crohn's (MONDO_0005011) and IBD (MONDO_0005265):
    overall score + per-datatype scores, max taken over the two diseases.
  - IBDverse eQTL colocalisation (Nature 2026, Supp. Table 2): per-gene PPH4, number of
    genes at the locus, and a crowding-discounted weight (PPH4 / n_genes_at_locus);
    the max-PPH4 gene at each locus is flagged as the lead effector.
  - Monogenic IBD flag (from the same table): loss causes IBD -> never an inhibition target.

The eQTL table has NO risk-allele direction column, so direction of effect is not available here.

Run:  .venv/bin/python helical-ibd/analysis/b2_genetics.py
Needs: data/external/eqtl_supp2.tsv (see team/STATUS.md for the URL).
"""
import json
import re
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "helical-ibd" / "results"
CACHE = OUT / "opentargets_cache"
EQTL = ROOT / "data" / "external" / "eqtl_supp2.tsv"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"cd": "MONDO_0005011", "ibd": "MONDO_0005265"}  # Crohn disease, IBD (OT 26.09 uses MONDO IDs)
PAGE = 1000

QUERY = """
query($id: String!, $idx: Int!, $size: Int!) {
  disease(efoId: $id) {
    name
    associatedTargets(page: {index: $idx, size: $size}) {
      count
      rows { target { id approvedSymbol } score datatypeScores { id score } }
    }
  }
}"""


def ot_post(variables):
    req = urllib.request.Request(
        OT_URL, data=json.dumps({"query": QUERY, "variables": variables}).encode(),
        headers={"Content-Type": "application/json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def fetch_disease(key, efo):
    CACHE.mkdir(parents=True, exist_ok=True)
    cache = CACHE / f"{efo}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    rows, idx = [], 0
    while True:
        d = ot_post({"id": efo, "idx": idx, "size": PAGE})["data"]["disease"]["associatedTargets"]
        rows += d["rows"]
        print(f"  {key}: {len(rows)}/{d['count']}")
        if len(rows) >= d["count"] or not d["rows"]:
            break
        idx += 1
    cache.write_text(json.dumps(rows))
    return rows


def ot_table():
    frames = []
    for key, efo in DISEASES.items():
        recs = []
        for r in fetch_disease(key, efo):
            rec = {"ensembl_id": r["target"]["id"], "ot_symbol": r["target"]["approvedSymbol"],
                   f"ot_{key}_overall": r["score"]}
            for dt in r["datatypeScores"]:
                rec[f"ot_{key}_{dt['id']}"] = dt["score"]
            recs.append(rec)
        frames.append(pd.DataFrame(recs).set_index("ensembl_id"))
    df = frames[0].join(frames[1], how="outer", rsuffix="_ibdtab")
    df["ot_symbol"] = df["ot_symbol"].fillna(df.pop("ot_symbol_ibdtab"))
    # max over CD and IBD for each score type
    types = sorted({c.split("_", 2)[2] for c in df.columns if re.match(r"ot_(cd|ibd)_", c)})
    for t in types:
        cols = [c for c in (f"ot_cd_{t}", f"ot_ibd_{t}") if c in df]
        df[f"ot_{t}"] = df[cols].max(axis=1)
    return df.reset_index()


def eqtl_table():
    e = pd.read_csv(EQTL, sep="\t", dtype=str).fillna("")
    split = lambda s: [x.strip() for x in s.split(",") if x.strip()]
    rows, mono = [], set()
    for _, r in e.iterrows():
        genes, pph = split(r["symbol"]), [float(x) for x in split(r["max_PPH4"])]
        mono.update(split(r["monogenic_ibd_genes"]))
        otg = set(split(r["OTG_ibd_coloc_genes"]))
        lead = genes[pph.index(max(pph))] if pph else None
        for g, p in zip(genes, pph):
            rows.append({"eqtl_gene": g, "eqtl_locus": r["loci_ID"], "eqtl_traits": r["gwas_trait"],
                         "eqtl_pph4": p, "eqtl_n_genes_at_locus": len(genes),
                         "eqtl_weight": p / len(genes), "eqtl_lead_at_locus": g == lead,
                         "eqtl_in_otg": g in otg, "eqtl_disease_interaction": "disease_status" in r["interaction"]})
    t = pd.DataFrame(rows)
    # a gene can sit in several loci: keep its strongest entry
    t = t.sort_values("eqtl_weight", ascending=False).drop_duplicates("eqtl_gene")
    return t, mono


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("Open Targets ...")
    ot = ot_table()
    eq, mono = eqtl_table()

    # eQTL genes are symbols (some are bare Ensembl IDs): map via Open Targets symbols, then HGNC
    sym2ens = dict(zip(ot["ot_symbol"], ot["ensembl_id"]))
    hgnc_path = ROOT / "data" / "external" / "hgnc_complete_set.txt"
    if hgnc_path.exists():
        h = pd.read_csv(hgnc_path, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id", "prev_symbol", "alias_symbol"])
        for _, r in h.dropna(subset=["ensembl_gene_id"]).iterrows():
            sym2ens.setdefault(r["symbol"], r["ensembl_gene_id"])
            for col in ("prev_symbol", "alias_symbol"):
                for s in str(r[col]).split("|") if isinstance(r[col], str) else []:
                    sym2ens.setdefault(s, r["ensembl_gene_id"])
    eq["ensembl_id"] = [g if g.startswith("ENSG") else sym2ens.get(g) for g in eq["eqtl_gene"]]
    unmapped = eq["ensembl_id"].isna().sum()
    eq = eq.dropna(subset=["ensembl_id"])

    df = ot.merge(eq, on="ensembl_id", how="outer")
    mono_ens = {sym2ens.get(g, g) for g in mono}
    df["monogenic_ibd"] = df["ensembl_id"].isin(mono_ens)
    for c in [c for c in df if c.startswith("ot_") and c != "ot_symbol"] + ["eqtl_weight", "eqtl_pph4"]:
        df[c] = df[c].fillna(0.0)
    for c in ("eqtl_lead_at_locus", "eqtl_in_otg", "eqtl_disease_interaction"):
        df[c] = df[c].fillna(False).astype(bool)
    df["symbol"] = df["ot_symbol"].fillna(df["eqtl_gene"])

    # Single genetics score for ranking: OT genetic association, lifted by IBDverse coloc evidence.
    ga = "ot_genetic_association"
    # eQTL-only evidence (no OT/OTG genetic support) is capped at 0.4, and at 0.2 for essential genes
    # (>=50% DepMap lines dependent): single-gene loci otherwise lift housekeeping bystanders (Kang review pt 1).
    supported = df["eqtl_in_otg"] | (df[ga] > 0)
    eq = df["eqtl_weight"].clip(upper=1) ** 0.5
    eq = eq.where(supported, eq.clip(upper=0.4))
    essential = pd.Series(False, index=df.index)
    drug = OUT / "prior_druggability.csv"
    if drug.exists():
        ess = pd.read_csv(drug).drop_duplicates("ensembl_id").set_index("ensembl_id")["frac_dependent_lines"]
        essential = df["ensembl_id"].map(ess).fillna(0) >= 0.5
        eq = eq.where(~essential, eq.clip(upper=0.2))
    df["genetics_score"] = df[ga].combine(eq, max)
    # a clear, supported, non-essential lead effector at an uncrowded locus (<=3 genes) gets at least 0.5
    lead = df["eqtl_lead_at_locus"] & (df["eqtl_n_genes_at_locus"] <= 3) & supported & ~essential
    df.loc[lead, "genetics_score"] = df.loc[lead, "genetics_score"].clip(lower=0.5)

    keep = ["ensembl_id", "symbol", "genetics_score", "ot_overall", ga] + \
        sorted(c for c in df if c.startswith("ot_") and c not in ("ot_overall", ga, "ot_symbol")) + \
        ["eqtl_locus", "eqtl_traits", "eqtl_pph4", "eqtl_n_genes_at_locus", "eqtl_weight",
         "eqtl_lead_at_locus", "eqtl_in_otg", "eqtl_disease_interaction", "monogenic_ibd"]
    # eQTL aliases can map two symbols to one Ensembl ID: keep the strongest row per gene
    df = df[keep].sort_values(["genetics_score", "ot_overall"], ascending=False).drop_duplicates("ensembl_id")
    df = df.sort_values(["ot_overall", "genetics_score"], ascending=False)
    df.to_csv(OUT / "prior_genetics.csv", index=False)
    print(f"wrote {len(df)} genes; eQTL genes unmapped: {unmapped}; monogenic flagged: {df['monogenic_ibd'].sum()}")


if __name__ == "__main__":
    main()
