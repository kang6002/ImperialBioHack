"""B4: literature support per gene from Europe PMC hit counts (free API, no key).

Amass BiomedCore search returns no total hit count and is billed per result, so counts come from
Europe PMC instead. For each gene two title/abstract queries are run:
  ibd   = gene AND (Crohn* OR "inflammatory bowel" OR "ulcerative colitis")
  total = gene on its own (to tell IBD-specific genes from famous genes)

Gene set: every gene in prior_druggability.csv (the genes that could reach the top 100) plus
candidates.txt when the A3 shortlist exists. Symbols are current HGNC symbols from Amass.
Symbols that are also English words (e.g. MET, CAT) inflate counts, so use this column only
as a log-scaled tiebreaker.

Output: helical-ibd/results/prior_literature.csv (one row per gene, keyed on ensembl_id)
Cache:  helical-ibd/results/epmc_cache/ (gitignored)
"""
import hashlib
import json
import math
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from amass_client import _SSL  # same certificate fix as the Amass client

RES = Path(__file__).resolve().parents[1] / "results"
CACHE = RES / "epmc_cache"
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
IBD = ('(TITLE:"Crohn*" OR ABSTRACT:"Crohn*" OR TITLE:"inflammatory bowel" OR ABSTRACT:"inflammatory bowel" '
       'OR TITLE:"ulcerative colitis" OR ABSTRACT:"ulcerative colitis")')


def hit_count(query):
    f = CACHE / (hashlib.sha1(query.encode()).hexdigest() + ".json")
    if f.exists():
        return json.loads(f.read_text())["hitCount"]
    params = urllib.parse.urlencode({"query": query, "format": "json", "pageSize": 1, "resultType": "idlist"})
    for attempt in range(4):
        try:
            req = urllib.request.Request(f"{URL}?{params}", headers={"User-Agent": "generic-client"})
            with urllib.request.urlopen(req, timeout=30, context=_SSL) as r:
                n = json.loads(r.read())["hitCount"]
            CACHE.mkdir(parents=True, exist_ok=True)
            f.write_text(json.dumps({"query": query, "hitCount": n}))
            time.sleep(0.15)  # stay well under Europe PMC's request rate
            return n
        except Exception:
            time.sleep(2 * (attempt + 1))
    return None


def gene_counts(sym):
    g = f'(TITLE:"{sym}" OR ABSTRACT:"{sym}")'
    return sym, hit_count(f"{g} AND {IBD}"), hit_count(g)


def main():
    genes = pd.read_csv(RES / "prior_druggability.csv")[["ensembl_id", "symbol"]].dropna()
    if (RES / "candidates.txt").exists():
        extra = [x for x in (RES / "candidates.txt").read_text().split()]
        missing = [x for x in extra if x not in set(genes.ensembl_id) and x not in set(genes.symbol)]
        if missing:
            print(f"note: {len(missing)} shortlist genes are not in prior_druggability.csv yet; run B3 first")
    syms = sorted(set(genes.symbol))
    print(f"querying Europe PMC for {len(syms)} genes (2 queries each, cached)")
    with ThreadPoolExecutor(max_workers=4) as ex:
        res = {s: (a, b) for s, a, b in ex.map(gene_counts, syms)}
    genes["lit_ibd_hits"] = genes.symbol.map(lambda s: res[s][0])
    genes["lit_total_hits"] = genes.symbol.map(lambda s: res[s][1])
    genes["literature_log"] = genes.lit_ibd_hits.map(lambda n: round(math.log10(1 + n), 3) if n is not None else None)
    genes["lit_ibd_fraction"] = (genes.lit_ibd_hits / (genes.lit_total_hits + 1)).round(4)
    genes.sort_values("lit_ibd_hits", ascending=False).to_csv(RES / "prior_literature.csv", index=False)
    print(f"wrote {len(genes)} genes; failed queries: {int(genes.lit_ibd_hits.isna().sum())}")
    print(genes.sort_values("lit_ibd_hits", ascending=False).head(12)[["symbol", "lit_ibd_hits", "lit_total_hits"]].to_string(index=False))


if __name__ == "__main__":
    main()
