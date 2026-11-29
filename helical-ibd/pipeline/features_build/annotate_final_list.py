"""Annotated final top 100 (descriptive, for humans; nothing feeds the pipeline). Owner: Hannah.

Columns: rank, gene, ensembl_id, annotation = UniProt function summary (reviewed human entry, first sentence) + IBD status:
  - "KNOWN IBD DRUG TARGET (approved | phase 3 | phase 2)": a production label (programmatic OT clinical targets);
  - "IBD-linked (literature/genetics), not a drug target": Open Targets CD or IBD literature score >= 0.3 or genetic association >= 0.5;
  - "Weak IBD evidence": any non-zero OT literature/genetic score below those cut-offs;
  - "NOVEL (no Open Targets IBD literature/genetic evidence)".
OT scores come from the cached disease.associatedTargets pulls (outputs/cache/ot_genetic_<disease>.json). Cut-offs are descriptive only.
Also reports filter flags (e.g. F12 composition-driven) and the bucket.
Writes results/final_list_annotated.csv and .md.
Usage: python annotate_final_list.py
"""
from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "helical-ibd/outputs"
TIER = {1: "approved", 2: "phase 3", 3: "phase 2"}


def uniprot_functions(symbols: list[str]) -> dict:
    res = {}
    for i in range(0, len(symbols), 50):
        q = " OR ".join(f"gene_exact:{s}" for s in symbols[i:i + 50])
        url = ("https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(
            {"query": f"({q}) AND organism_id:9606 AND reviewed:true", "fields": "gene_primary,cc_function", "format": "tsv", "size": 500}))
        req = urllib.request.Request(url, headers={"User-Agent": "generic-client"})
        for line in urllib.request.urlopen(req, timeout=120).read().decode().splitlines()[1:]:
            g, _, f = line.partition("\t")
            f = re.sub(r"\{ECO:[^}]*\}", "", f.replace("FUNCTION: ", ""))
            f = re.sub(r"\(PubMed:[^)]*\)", "", f)
            f = re.sub(r"\s+", " ", f).strip()
            f = re.sub(r"\s+([.,;:])", r"\1", f)
            first = re.split(r"(?<=[a-z0-9\)])\. ", f)[0].rstrip(". ")
            if g and g not in res:
                res[g] = (first[:170] + "…") if len(first) > 170 else first
    return res


def main():
    top = pd.read_csv(OUT / "top_100.csv")
    full = pd.read_csv(OUT / "ranking_full.csv").set_index("symbol")
    lab = pd.read_csv(OUT / "labels.csv").set_index("ensembl_id")
    ot = {}
    for did in ("MONDO_0005011", "MONDO_0005265"):
        for r in json.load(open(OUT / f"cache/ot_genetic_{did}.json")):
            d = {x["id"]: x["score"] for x in r["datatypeScores"]}
            e = r["target"]["id"]; lit, gen = d.get("literature", 0.0), d.get("genetic_association", 0.0)
            ot[e] = (max(ot.get(e, (0, 0))[0], lit), max(ot.get(e, (0, 0))[1], gen))
    fn = uniprot_functions(list(top.gene))
    rows = []
    for _, t in top.iterrows():
        g = t.gene; f = full.loc[g] if g in full.index else None
        e = f.ensembl_id if f is not None else ""
        lit, gen = ot.get(e, (0.0, 0.0))
        if e in lab.index:
            status = f"KNOWN IBD DRUG TARGET ({TIER.get(int(lab.at[e, 'tier']), 'clinical')})"
        elif lit >= 0.3 or gen >= 0.5:
            status = "IBD-linked (literature/genetics), not a drug target"
        elif lit > 0 or gen > 0:
            status = "Weak IBD evidence"
        else:
            status = "NOVEL (no Open Targets IBD literature/genetic evidence)"
        flag = f.flag if f is not None and isinstance(f.flag, str) else ""
        rows.append({"rank": int(t["rank"]), "gene": g, "ensembl_id": e,
                     "annotation": f"{fn.get(g, 'No reviewed UniProt function summary').rstrip('.')}{'' if fn.get(g, '').endswith('…') else '.'} **{status}**",
                     "ibd_status": status, "ot_literature_score": round(lit, 3), "ot_genetic_score": round(gen, 3),
                     "bucket": int(f.bucket) if f is not None else None, "filter_flag": flag})
    D = pd.DataFrame(rows)
    dst = ROOT / "helical-ibd/results/final_list_annotated.csv"
    D.to_csv(dst, index=False)
    md = ["# Final top 100 (KEEP, outputs 50e6887), annotated", "",
          "*`pipeline/features_build/annotate_final_list.py`. Function = UniProt (reviewed human) summary, first sentence. Status:*",
          "- *known target = a programmatic Open Targets clinical label;*",
          "- *IBD-linked = OT CD/IBD literature ≥ 0.3 or genetics ≥ 0.5;*",
          "- *novel = no OT IBD literature or genetic evidence.*",
          "", "*Descriptive only.*", "",
          f"**Summary:** " + ", ".join(f"{k}: {v}" for k, v in D.ibd_status.value_counts().items()), "",
          "| rank | gene | Ensembl ID | function / IBD status |", "|---|---|---|---|"]
    md += [f"| {r.rank} | {r.gene} | {r.ensembl_id} | {r.annotation} |" for r in D.itertuples()]
    (ROOT / "helical-ibd/results/final_list_annotated.md").write_text("\n".join(md) + "\n")
    print(D.ibd_status.value_counts().to_string()); print(f"wrote {dst} and .md")


if __name__ == "__main__":
    main()
