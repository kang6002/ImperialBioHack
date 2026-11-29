"""Functional-coherence check (J3, 'Functional' 25 pts). REPORT ONLY: nothing here feeds or tunes the ranking.
Owner: Ed's Claude. Writes helical-ibd/results/functional_check/.

For each ranked list (production top-N, and the DE baseline for comparison):
  1. Coverage of the predefined KEGG 'Inflammatory bowel disease' pathway (hsa05321): members in the list / members in the gene universe.
  2. Unbiased enrichment over all human KEGG pathways: one-sided hypergeometric test of the list vs the background, Benjamini-Hochberg FDR.
     Background = bucket-1 genes (expressed in the focus cells), the same universe the pipeline ranks, so enrichment isn't
     an artefact of "immune genes are expressed in immune cells".
  3. Breadth: number of distinct KEGG pathways significantly enriched (FDR < 0.05), as a coverage-of-biology summary.
Inputs (auto-downloaded once, public KEGG REST, no keys): data/external/kegg/{link_pathway,list_hsa,list_pathway}.tsv.
Gene mapping: KEGG Entrez IDs -> Ensembl via HGNC (data/external/hgnc_complete_set.txt).
Usage: python helical-ibd/analysis/functional_check.py [--top helical-ibd/outputs/top_100.csv]
"""
import argparse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[2]
KEGG = ROOT / "data/external/kegg"
OUT = ROOT / "helical-ibd/results/functional_check"
IBD_PATHWAY = "hsa05321"


def ensure_kegg():
    KEGG.mkdir(parents=True, exist_ok=True)
    for path, name in (("link/pathway/hsa", "link_pathway.tsv"), ("list/pathway/hsa", "list_pathway.tsv")):
        f = KEGG / name
        if not f.exists() or f.stat().st_size == 0:
            req = urllib.request.Request(f"https://rest.kegg.jp/{path}", headers={"User-Agent": "generic-client"})
            f.write_bytes(urllib.request.urlopen(req, timeout=60).read())


def kegg_sets():
    ensure_kegg()
    link = pd.read_csv(KEGG / "link_pathway.tsv", sep="\t", header=None, names=["gene", "pathway"])
    link["entrez"] = link.gene.str.replace("hsa:", "", regex=False)
    link["pathway"] = link.pathway.str.replace("path:", "", regex=False)
    names = pd.read_csv(KEGG / "list_pathway.tsv", sep="\t", header=None, names=["pathway", "name"])
    names["name"] = names.name.str.replace(" - Homo sapiens (human)", "", regex=False)
    h = pd.read_csv(ROOT / "data/external/hgnc_complete_set.txt", sep="\t", dtype=str,
                    usecols=["symbol", "entrez_id", "ensembl_gene_id"]).dropna(subset=["entrez_id", "ensembl_gene_id"])
    e2ens = dict(zip(h.entrez_id, h.ensembl_gene_id))
    link["ensembl_id"] = link.entrez.map(e2ens)
    link = link.dropna(subset=["ensembl_id"])
    return link.groupby("pathway").ensembl_id.apply(set).to_dict(), dict(zip(names.pathway, names.name))


def load_list(path, sym2ens):
    d = pd.read_csv(path)
    if "ensembl_id" in d:
        return list(dict.fromkeys(d.ensembl_id.dropna()))
    col = "gene" if "gene" in d else "symbol"
    return list(dict.fromkeys(d[col].map(sym2ens).dropna()))


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.clip(q, 0, 1)
    return out


def analyse(name, genes, background, sets, pnames):
    g = set(genes) & background
    M, n = len(background), len(g)
    rows = []
    for pw, members in sets.items():
        K = len(members & background)
        if K < 5:
            continue
        k = len(members & g)
        rows.append({"pathway": pw, "name": pnames.get(pw, pw), "k_in_list": k, "K_in_background": K,
                     "expected": round(n * K / M, 2), "p": hypergeom.sf(k - 1, M, K, n) if k else 1.0})
    df = pd.DataFrame(rows)
    df["fdr"] = bh(df.p)
    df = df.sort_values("p")
    ibd = sets.get(IBD_PATHWAY, set()) & background
    summ = {"list": name, "n_genes_in_background": n, "kegg_ibd_members_in_background": len(ibd),
            "kegg_ibd_hits": len(ibd & g), "kegg_ibd_coverage": round(len(ibd & g) / max(len(ibd), 1), 3),
            "kegg_ibd_fdr": float(df.loc[df.pathway == IBD_PATHWAY, "fdr"].iloc[0]) if (df.pathway == IBD_PATHWAY).any() else None,
            "n_pathways_fdr05": int((df.fdr < 0.05).sum())}
    return df, summ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", default=str(ROOT / "helical-ibd/outputs/top_100.csv"))
    ap.add_argument("--baseline", default=str(ROOT / "helical-ibd/results/prototype/top100_de_baseline.csv"))
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    sets, pnames = kegg_sets()
    uni = pd.read_csv(ROOT / "helical-ibd/features/universe.csv")
    background = set(uni[uni.bucket == 1].ensembl_id)
    h = pd.read_csv(ROOT / "data/external/hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id"]).dropna()
    sym2ens = dict(zip(h.symbol, h.ensembl_gene_id))
    summaries = []
    for name, path in (("production", a.top), ("de_baseline", a.baseline)):
        if not Path(path).exists():
            continue
        df, s = analyse(name, load_list(path, sym2ens), background, sets, pnames)
        df.to_csv(OUT / f"kegg_enrichment_{name}.csv", index=False)
        s["top_pathways_fdr05"] = "; ".join(df[df.fdr < 0.05].name.head(12))
        summaries.append(s)
    S = pd.DataFrame(summaries)
    S.to_csv(OUT / "summary.csv", index=False)
    print(S.drop(columns=["top_pathways_fdr05"]).to_string(index=False))
    for s in summaries:
        print(f"\n{s['list']} top enriched (FDR<0.05): {s['top_pathways_fdr05']}")


if __name__ == "__main__":
    main()
