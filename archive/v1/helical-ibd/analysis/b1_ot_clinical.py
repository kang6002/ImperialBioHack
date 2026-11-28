"""B1 (replacement for the Amass trial chain): known IBD drug targets from Open Targets, free.

Source: OT 26.09 `disease.drugAndClinicalCandidates` (ChEMBL-derived) for Crohn's (MONDO_0005011),
IBD (MONDO_0005265) and UC (MONDO_0005101). Each row = drug + max clinical stage for that disease +
structured mechanisms of action (actionType + target genes).

Outputs (helical-ibd/results/):
  prior_clinical_ot.csv          one row per target gene (ensembl_id)
  prior_clinical_ot_drugs.csv    one row per drug x disease (for checking and the rationale)
  b1_drugs_without_target.csv    phase >= 2 drugs OT has NO target link for (e.g. tulisokibart, duvakitug).
                                 Kang hand-curates these into a recent_clinical list.

Rules from the Ed/Kang reviews:
  - S1P receptor drugs are functional antagonists even when ChEMBL says AGONIST/MODULATOR -> inhibition evidence.
  - Genes whose only drugs are agonists get agonist_only=True (not inhibition evidence).
  - n_specific_drugs counts drugs hitting <= 3 targets (promiscuous / broad drugs are weak evidence).
Usage: python helical-ibd/analysis/b1_ot_clinical.py
"""
import json
import urllib.request
from collections import defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "helical-ibd" / "results"
CACHE = RES / "opentargets_cache"
URL = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"cd": "MONDO_0005011", "ibd": "MONDO_0005265", "uc": "MONDO_0005101"}
STAGE = {"APPROVAL": 4.0, "PHASE_4": 4.0, "PHASE_3": 3.0, "PHASE_2_3": 2.5, "PHASE_2": 2.0, "PHASE_1_2": 1.5,
         "PHASE_1": 1.0, "EARLY_PHASE_1": 0.5, "PRECLINICAL": 0.0, "UNKNOWN": 0.0}
INHIBITORY = ("INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE", "ANTISENSE", "DEGRADER", "BINDING AGENT",
              "INVERSE AGONIST", "DISRUPTING", "RELEASING AGENT")
QUERY = """query($id: String!) { disease(efoId: $id) { name drugAndClinicalCandidates { count rows {
  maxClinicalStage drug { id name drugType
    mechanismsOfAction { rows { actionType mechanismOfAction targets { id approvedSymbol } } } } } } } }"""


def fetch(key, efo):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"drugs_{efo}.json"
    if f.exists():
        return json.loads(f.read_text())
    req = urllib.request.Request(URL, data=json.dumps({"query": QUERY, "variables": {"id": efo}}).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        d = json.load(r)
    dis = d["data"]["disease"]
    if dis is None:
        raise SystemExit(f"OT returned no disease for {efo}")
    f.write_text(json.dumps(dis))
    return dis


def main():
    drug_rows, no_target = [], []
    for key, efo in DISEASES.items():
        dis = fetch(key, efo)
        rows = dis["drugAndClinicalCandidates"]["rows"]
        print(f"{key} ({dis['name']}): {len(rows)} drugs")
        for x in rows:
            drug = x.get("drug") or {}
            stage = STAGE.get(x["maxClinicalStage"], 0.0)
            moas = ((drug.get("mechanismsOfAction") or {}).get("rows")) or []
            targets = {(t["id"], t["approvedSymbol"]) for m in moas for t in m["targets"]}
            if not targets:
                if stage >= 2:
                    no_target.append({"disease": key, "drug": drug.get("name"), "chembl_id": drug.get("id"),
                                      "drug_type": drug.get("drugType"), "stage": x["maxClinicalStage"]})
                continue
            for m in moas:
                for t in m["targets"]:
                    act = (m["actionType"] or "").upper()
                    s1p = t["approvedSymbol"].startswith("S1PR")
                    drug_rows.append({
                        "disease": key, "drug": drug.get("name"), "chembl_id": drug.get("id"),
                        "drug_type": drug.get("drugType"), "stage": stage, "stage_label": x["maxClinicalStage"],
                        "ensembl_id": t["id"], "symbol": t["approvedSymbol"], "action_type": act,
                        "mechanism": m["mechanismOfAction"], "n_targets_of_drug": len(targets),
                        "inhibitory": s1p or any(k in act for k in INHIBITORY) or act == "MODULATOR",
                        "agonist": (not s1p) and act in ("AGONIST", "PARTIAL AGONIST", "ACTIVATOR", "STABILISER", "OPENER"),
                    })
    d = pd.DataFrame(drug_rows).drop_duplicates(["disease", "chembl_id", "ensembl_id", "action_type"])
    d.to_csv(RES / "prior_clinical_ot_drugs.csv", index=False)
    nt = pd.DataFrame(no_target).drop_duplicates("chembl_id").sort_values("stage", ascending=False)
    nt.to_csv(RES / "b1_drugs_without_target.csv", index=False)

    out = []
    for (ens, sym), g in d.groupby(["ensembl_id", "symbol"]):
        inhib = g[g.inhibitory]
        spec = g[g.n_targets_of_drug <= 3]
        out.append({
            "ensembl_id": ens, "symbol": sym,
            "max_stage": g.stage.max(),
            "max_stage_inhibitory": inhib.stage.max() if len(inhib) else 0.0,
            "max_stage_specific_inhibitory": inhib[inhib.n_targets_of_drug <= 3].stage.max() if len(inhib) else 0.0,
            "max_cd_stage": g[g.disease == "cd"].stage.max() if (g.disease == "cd").any() else 0.0,
            "n_drugs": g.chembl_id.nunique(), "n_specific_drugs": spec.chembl_id.nunique(),
            "agonist_only": bool(g.agonist.all()),
            "drugs": ";".join(sorted(g.drug.dropna().unique()))[:400],
        })
    p = pd.DataFrame(out).sort_values(["max_stage_specific_inhibitory", "n_specific_drugs"], ascending=False)
    p.to_csv(RES / "prior_clinical_ot.csv", index=False)

    print(f"wrote {len(p)} target genes, {d.chembl_id.nunique()} drugs with targets; "
          f"{len(nt)} phase>=2 drugs without a target link -> b1_drugs_without_target.csv")
    want = RES / "b1_recall_check.csv"
    if want.exists():
        w = pd.read_csv(want)
        hit = w.ensembl_id.isin(p.ensembl_id)
        print(f"recall vs OT clinical >= 0.5: {hit.sum()}/{len(w)}; missing: {sorted(w[~hit].symbol)}")
    sanity = ["TNF", "IL12B", "IL23A", "ITGA4", "ITGB7", "JAK1", "S1PR1", "TNFSF15"]
    print("sanity:", {s: s in set(p.symbol) for s in sanity})


if __name__ == "__main__":
    main()
