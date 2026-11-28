"""Free ClinicalTrials.gov check of the phase >= 2 IBD drugs that Open Targets has no target link for.

Input:  results/b1_drugs_without_target.csv   (from b1_ot_clinical.py)
Output: results/b1_recent_ctgov.csv           one row per drug: IBD trials on CT.gov, max phase, statuses,
        latest start date, intervention names seen. Kang/Ed then hand-map drug -> target gene(s) and action
        into results/recent_clinical.csv (columns: drug, ensembl_id, symbol, action, stage, source).
CT.gov API v2 is free, needs no key; responses cached in results/ctgov_cache/ (gitignored).
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
CACHE = RES / "ctgov_cache"
COND = "Crohn disease OR ulcerative colitis OR inflammatory bowel disease"
PHASE = {"EARLY_PHASE1": 0.5, "PHASE1": 1, "PHASE2": 2, "PHASE3": 3, "PHASE4": 4}
SKIP = ("IRON", "FERRIC", "FOLIC", "VITAMIN", "CHARCOAL", "HYALURONATE", "NIACINAMIDE", "HYDROXOCOBALAMIN",
        "-MYCIN", "FLOXACIN", "METRONIDAZOLE", "RIFA", "FLUCONAZOLE", "GANCICLOVIR", "NIFUROXAZIDE")


def studies(drug):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{drug.replace('/', '_')}.json"
    if f.exists():
        return json.loads(f.read_text())
    q = urllib.parse.urlencode({"query.cond": COND, "query.intr": drug, "pageSize": 100,
                                "fields": "NCTId,Phase,OverallStatus,StartDate,InterventionName,WhyStopped,Condition"})
    with urllib.request.urlopen(f"https://clinicaltrials.gov/api/v2/studies?{q}", timeout=60) as r:
        d = json.load(r).get("studies", [])
    f.write_text(json.dumps(d))
    time.sleep(0.2)
    return d


def main():
    drugs = pd.read_csv(RES / "b1_drugs_without_target.csv")
    rows = []
    for _, r in drugs.iterrows():
        name = str(r["drug"])
        junk = any(s in name.upper() for s in SKIP) or r["drug_type"] == "Cell"
        ss = [] if junk else studies(name)
        phases, stats, starts, ivs, why = [], [], [], set(), []
        for s in ss:
            p = s["protocolSection"]
            phases += [PHASE.get(x, 0) for x in (p.get("designModule", {}).get("phases") or [])]
            st = p["statusModule"]
            stats.append(st["overallStatus"])
            starts.append((st.get("startDateStruct") or {}).get("date") or "")
            if st.get("whyStopped"):
                why.append(st["whyStopped"][:80])
            ivs.update(i["name"] for i in p.get("armsInterventionsModule", {}).get("interventions", []))
        rows.append({"drug": name, "chembl_id": r["chembl_id"], "drug_type": r["drug_type"], "ot_stage": r["stage"],
                     "skipped_as_noise": junk, "ctgov_ibd_trials": len(ss),
                     "ctgov_max_phase": max(phases) if phases else None,
                     "ctgov_statuses": ";".join(sorted(set(stats))), "latest_start": max(starts) if starts else "",
                     "why_stopped": " | ".join(why)[:200], "interventions_seen": "; ".join(sorted(ivs))[:200]})
    out = pd.DataFrame(rows).sort_values(["skipped_as_noise", "ctgov_max_phase", "latest_start"], ascending=[True, False, False])
    out.to_csv(RES / "b1_recent_ctgov.csv", index=False)
    print(f"{len(out)} drugs; {(~out.skipped_as_noise).sum()} checked; with IBD trials on CT.gov: {(out.ctgov_ibd_trials > 0).sum()}")


if __name__ == "__main__":
    main()
