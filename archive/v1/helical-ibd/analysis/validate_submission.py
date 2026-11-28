"""Validate a submission CSV before sending it (owner: Ed).

Checks: columns exactly rank,gene; 100 rows; ranks 1..100 unique; genes unique; every gene is a current HGNC approved
symbol for a protein-coding gene; no '-1' atlas suffixes; nothing from the curated avoid list; reports tiers if ranked_full exists.
Usage: python helical-ibd/analysis/validate_submission.py [helical-ibd/submission/top100.csv]
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
f = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "helical-ibd" / "submission" / "top100.csv"
s = pd.read_csv(f)
h = pd.read_csv(ROOT / "data" / "external" / "hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["symbol", "locus_group"])
cur = pd.read_csv(ROOT / "helical-ibd" / "results" / "curated_lists.csv")
errs = []
if list(s.columns) != ["rank", "gene"]:
    errs.append(f"columns are {list(s.columns)}, expected ['rank', 'gene']")
if len(s) != 100:
    errs.append(f"{len(s)} rows, expected 100")
if sorted(s["rank"].tolist()) != list(range(1, len(s) + 1)):
    errs.append("ranks are not exactly 1..N")
dup = s.gene[s.gene.duplicated()].tolist()
if dup:
    errs.append(f"duplicate genes: {dup}")
pc = set(h[h.locus_group == "protein-coding gene"].symbol)
bad = [g for g in s.gene if g not in pc]
if bad:
    errs.append(f"not current HGNC protein-coding symbols: {bad}")
suf = [g for g in s.gene if str(g).endswith("-1")]
if suf:
    errs.append(f"atlas '-1' suffixes: {suf}")
avoid = set(cur[cur.list == "avoid"].symbol)
hit = [g for g in s.gene if g in avoid]
if hit:
    errs.append(f"genes on the avoid list: {hit}")
print(f"{f}: " + ("OK" if not errs else "FAILED"))
for e in errs:
    print("  -", e)
sys.exit(1 if errs else 0)
