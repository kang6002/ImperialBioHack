"""B1: known IBD drug targets from clinical trials (Amass TrialCore -> DrugCore -> GeneCore).

1. Search TrialCore for interventional phase 2-4 trials in Crohn's disease, ulcerative colitis and IBD.
   Searches cap at 300 results with no paging, so a saturated search is re-run in start-date windows.
2. Keep trials whose conditions name CD, UC or IBD, then follow their linked drugs into DrugCore.
3. Follow each drug's mechanism-of-action targets into GeneCore (symbol + Ensembl ID).
4. Aggregate per gene: highest IBD trial phase, number of trials and drugs, and trials stopped for
   efficacy or safety reasons.

Outputs (helical-ibd/results/):
  prior_clinical.csv        one row per target gene, keyed on ensembl_id
  prior_clinical_drugs.csv  one row per drug (for checking and for the rationale)

Every call goes through amass_client, which caches responses, so re-runs are free.
Usage: python b1_known_targets.py [--max-credits N]
"""
import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import amass_client as A  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
# NOTE: TrialCore full-text search matches the generic word "disease", so "Crohn's disease" and
# "inflammatory bowel disease" return ~every trial and saturate the 300 cap in every window (the
# first run spent 3,075 credits). The cached results are still usable: relevance puts IBD trials
# first and the conditions filter below removes the rest. A cheaper future query would be "Crohn".
QUERIES = ["Crohn's disease", "ulcerative colitis", "inflammatory bowel disease"]
PHASES = ["PHASE2", "PHASE2/PHASE3", "PHASE3", "PHASE4"]
PHASE_NUM = {"PHASE2": 2.0, "PHASE2/PHASE3": 2.5, "PHASE3": 3.0, "PHASE4": 4.0}
DATE_WINDOWS = [(None, "2009-12-31"), ("2010-01-01", "2015-12-31"), ("2016-01-01", "2020-12-31"), ("2021-01-01", None)]
IBD_RE = re.compile(r"crohn|ulcerative colitis|colitis,\s*ulcerative|inflammatory bowel|\bibd\b|ileitis|ileocolitis", re.I)
FAILED_RE = re.compile(r"efficac|futil|lack of (benefit|effect|response)|did not meet|primary endpoint|"
                       r"safety|adverse|toxic|worsen|exacerbat|death|risk.benefit|benefit.risk", re.I)
SANITY = ["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "S1PR1", "TNFSF15"]
AGONIST_RE = re.compile(r"\bagonist|activator|stimulat|analog(ue)? of|recombinant (human )?(interleukin|il-)", re.I)
INHIBIT_RE = re.compile(r"inhibit|antagonist|block|neutraliz|antibody against|anti-|depleting|modulator", re.I)


def budget_guard(limit):
    spent = A.stats()["credits"]
    if spent > limit:
        raise SystemExit(f"Stopped: spent {spent} credits, over the --max-credits limit of {limit}. "
                         "Re-run with a higher limit; cached calls won't be charged again.")


def search_trials(query, phase, limit):
    base = [("query", query), ("studyType", "INTERVENTIONAL"), ("phase", phase),
            ("include", "referencesDrugCore"), ("limit", 300)]
    hits = {t["amassId"]: t for t in A.search("trialcore", base)}
    budget_guard(limit)
    if len(hits) >= 300:  # saturated: re-run in start-date windows and union
        for lo, hi in DATE_WINDOWS:
            p = list(base)
            if lo:
                p.append(("minStartDate", lo))
            if hi:
                p.append(("maxStartDate", hi))
            res = A.search("trialcore", p)
            budget_guard(limit)
            if len(res) >= 300:
                print(f"  warning: {query} / {phase} / {lo}-{hi} still saturated at 300", file=sys.stderr)
            hits.update({t["amassId"]: t for t in res})
    return hits


def main():
    # DEPRECATED (Sat 28 Nov, team decision JUBP): replaced by b1_ot_clinical.py (free, structured action types)
    # + recent_clinical.py. This script spent ~3,060 credits on saturated searches; it also writes prior_clinical.csv,
    # which would overwrite the OT ∪ recent version. Don't run it.
    if "--i-really-mean-it" not in sys.argv:
        raise SystemExit("b1_known_targets.py is deprecated (see JUBP): use b1_ot_clinical.py + recent_clinical.py")
    sys.argv.remove("--i-really-mean-it")
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-credits", type=int, default=3000, help="abort if this run spends more (1 credit = $0.01)")
    ap.add_argument("--cached-searches-only", action="store_true",
                    help="use only trial searches already in the cache (no new $0.75 searches)")
    args = ap.parse_args()
    A.SEARCH_CACHE_ONLY = args.cached_searches_only

    # 1. Trials
    trials = {}
    for q in QUERIES:
        for ph in PHASES:
            hits = search_trials(q, ph, args.max_credits)
            trials.update(hits)
            print(f"{q:28s} {ph:14s} {len(hits):4d} trials | total unique {len(trials)} | credits {A.stats()['credits']}")
    ibd = {k: t for k, t in trials.items()
           if IBD_RE.search(" ; ".join((t.get("conditions") or []) + (t.get("conditionMeshTerms") or [])))}
    print(f"IBD trials kept: {len(ibd)} of {len(trials)}")

    # 2. Drugs
    drug_trials = defaultdict(list)
    for t in ibd.values():
        for d in t.get("referencesDrugCore") or []:
            drug_trials[d].append(t)
    drugs = {}
    for i, d in enumerate(drug_trials):
        drugs[d] = A.get("drugcore", d, include=("referencesGeneCore", "parent")) or {}
        if i % 50 == 0:
            budget_guard(args.max_credits)
    print(f"drugs: {len(drugs)} | credits {A.stats()['credits']}")

    # 3. Target genes
    gene_ids = sorted({g for d in drugs.values() for g in (d.get("referencesGeneCore") or [])})
    genes = {}
    for i, g in enumerate(gene_ids):
        genes[g] = A.get("genecore", g, include=("protein",)) or {}  # same call as B3, so the cache is shared
        if i % 50 == 0:
            budget_guard(args.max_credits)
    print(f"target genes: {len(genes)} | credits {A.stats()['credits']}")

    # 4. Aggregate
    drug_rows, per_gene = [], defaultdict(lambda: {"trials": {}, "drugs": set(), "failed": set(), "agonist": set()})
    for d, ts in drug_trials.items():
        rec = drugs.get(d, {})
        targets = [genes[g].get("symbol") for g in rec.get("referencesGeneCore") or [] if g in genes]
        failed = [t["amassId"] for t in ts if t.get("whyStopped") and FAILED_RE.search(t["whyStopped"])]
        # DrugCore has no structured action type; the free-text description usually names the mechanism.
        desc = (rec.get("description") or "").lower()
        action = ("agonist" if AGONIST_RE.search(desc) and not INHIBIT_RE.search(desc)
                  else "inhibitor" if INHIBIT_RE.search(desc) else "unknown")
        drug_rows.append({
            "drug_amass_id": d, "drug": rec.get("name"), "drug_type": rec.get("drugType"),
            "drug_max_stage_any_indication": rec.get("maxClinicalStage"), "action_hint": action,
            "max_ibd_trial_phase": max(PHASE_NUM.get(t.get("phase"), 0) for t in ts),
            "n_ibd_trials": len(ts), "n_trials_stopped_efficacy_or_safety": len(failed),
            "n_targets": len(targets), "targets": ";".join(sorted(filter(None, targets))),
            "description": (rec.get("description") or "")[:300],
        })
        for g in rec.get("referencesGeneCore") or []:
            if g not in genes:
                continue
            pg = per_gene[g]
            pg["drugs"].add(rec.get("name") or d)
            if action == "agonist":
                pg["agonist"].add(rec.get("name") or d)
            for t in ts:
                pg["trials"][t["amassId"]] = PHASE_NUM.get(t.get("phase"), 0)
            pg["failed"].update(failed)

    rows = []
    drug_n_targets = {r["drug"]: r["n_targets"] for r in drug_rows}
    for g, pg in per_gene.items():
        rec = genes[g]
        rows.append({
            "ensembl_id": rec.get("ensemblGeneId"), "symbol": rec.get("symbol"), "gene_amass_id": g,
            "max_ibd_trial_phase": max(pg["trials"].values()),
            "n_ibd_trials": len(pg["trials"]), "n_drugs": len(pg["drugs"]),
            # drugs hitting only a few targets are stronger evidence than promiscuous ones
            "min_targets_per_drug": min(drug_n_targets.get(x, 99) or 99 for x in pg["drugs"]),
            "n_trials_stopped_efficacy_or_safety": len(pg["failed"]),
            # agonist-only evidence should not promote a gene as an inhibition target
            "n_agonist_drugs": len(pg["agonist"]),
            "agonist_only": len(pg["agonist"]) == len(pg["drugs"]),
            "drugs": ";".join(sorted(map(str, pg["drugs"])))[:500],
        })
    df = pd.DataFrame(rows).sort_values(["max_ibd_trial_phase", "n_ibd_trials"], ascending=False)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "prior_clinical.csv", index=False)
    pd.DataFrame(drug_rows).sort_values("n_ibd_trials", ascending=False).to_csv(OUT / "prior_clinical_drugs.csv", index=False)

    found = set(df.symbol)
    print(f"\nwrote {len(df)} genes, {len(drug_rows)} drugs | {A.stats()}")
    print("sanity check:", {s: s in found for s in SANITY})
    rc = OUT / "b1_recall_check.csv"  # Ed's 49 genes with Open Targets clinical evidence >= 0.5
    if rc.exists():
        want = pd.read_csv(rc)
        hit = want.ensembl_id.isin(df.ensembl_id)
        print(f"recall vs Open Targets clinical >= 0.5: {hit.sum()}/{len(want)}; missing: {sorted(want[~hit].symbol)}")


if __name__ == "__main__":
    main()
