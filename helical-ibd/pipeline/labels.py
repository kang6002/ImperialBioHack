"""S3 labels (owner: Kang). The ONLY place external disease evidence enters the pipeline, and only as training labels.

get_known_targets(disease_ids) queries Open Targets `disease.drugAndClinicalCandidates` (ChEMBL-derived drugs + mechanisms of action) for
each configured disease ID (TKER-1: programmatic only, no hand-mapped lists). Rules (general, apply to any gene / disease):
  - a gene is a known target if at least one drug that acts on it reaches phase >= min_stage for the disease,
    the drug hits <= max_targets_per_drug targets ("specific"), and its action type is not agonist-like
    (we rank targets to INHIBIT; agonist-only genes are not inhibition evidence);
  - tier = 1 approved / 2 phase 3 / 3 phase 2 (max over drugs and diseases);
  - weight = config weights per tier (graded, J5) or 1.0 for all (equal-weight sensitivity, HHYH-4).

Outputs (outputs_dir):
  labels.csv         contract: ensembl_id, tier, weight      (labels_full; trainable = ∩ trainable buckets, done by run.py)
  labels_detail.csv  symbol, max stage, drugs, mechanisms     (report only; never read by the learner)

Circularity: nothing in this module may be imported by a feature builder; contracts.circularity_check enforces it.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from common import http_json, load_config, p

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
STAGE = {"APPROVAL": 4.0, "PHASE_4": 4.0, "PHASE_3": 3.0, "PHASE_2_3": 2.5, "PHASE_2": 2.0, "PHASE_1_2": 1.5,
         "PHASE_1": 1.0, "EARLY_PHASE_1": 0.5, "PRECLINICAL": 0.0, "UNKNOWN": 0.0}
AGONIST_LIKE = {"AGONIST", "PARTIAL AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "STABILISER", "OPENER",
                "POSITIVE MODULATOR"}
QUERY = """query($id: String!) { disease(efoId: $id) { id name drugAndClinicalCandidates { count rows {
  maxClinicalStage drug { id name drugType
    mechanismsOfAction { rows { actionType mechanismOfAction targets { id approvedSymbol } } } } } } } }"""

# Evidence-derived column names. contracts.circularity_check fails the run if any feature column matches these.
EVIDENCE_COLUMNS = ("tier", "weight", "stage", "max_stage", "n_drugs", "drugs", "mechanisms", "phase", "approved")


def _fetch(disease_id: str, cache: Path) -> dict:
    f = cache / "opentargets_cache" / f"drugs_{disease_id}.json"
    if f.exists():
        return json.loads(f.read_text())
    d = http_json(OT_URL, {"query": QUERY, "variables": {"id": disease_id}})
    dis = (d.get("data") or {}).get("disease")
    if dis is None:
        raise SystemExit(f"Open Targets returned no disease for {disease_id}: {d.get('errors')}")
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(dis))
    return dis


def drug_target_rows(disease_ids: list[str], cache: Path) -> pd.DataFrame:
    rows = []
    for did in disease_ids:
        dis = _fetch(did, cache)
        for x in dis["drugAndClinicalCandidates"]["rows"]:
            drug = x.get("drug") or {}
            moas = ((drug.get("mechanismsOfAction") or {}).get("rows")) or []
            targets = {t["id"] for m in moas for t in m["targets"]}
            for m in moas:
                act = (m.get("actionType") or "").upper()
                for t in m["targets"]:
                    rows.append({"disease_id": did, "drug": drug.get("name"), "chembl_id": drug.get("id"),
                                 "stage": STAGE.get(x["maxClinicalStage"], 0.0), "ensembl_id": t["id"],
                                 "symbol": t["approvedSymbol"], "action_type": act,
                                 "mechanism": m.get("mechanismOfAction"), "n_targets_of_drug": len(targets),
                                 "agonist_like": act in AGONIST_LIKE})
    return pd.DataFrame(rows).drop_duplicates(["disease_id", "chembl_id", "ensembl_id", "action_type"])


def get_known_targets(disease_ids: list[str], cache: Path, min_stage: float = 2, max_targets_per_drug: int = 3,
                      weights: dict | None = None, weighting: str = "graded") -> tuple[pd.DataFrame, pd.DataFrame]:
    d = drug_target_rows(disease_ids, cache)
    q = d[(d.stage >= min_stage) & (d.n_targets_of_drug <= max_targets_per_drug) & (~d.agonist_like)]
    g = q.groupby("ensembl_id")
    det = pd.DataFrame({"symbol": g.symbol.first(), "max_stage": g.stage.max(), "n_drugs": g.chembl_id.nunique(),
                        "drugs": g.drug.apply(lambda s: ";".join(sorted(set(map(str, s))))[:300]),
                        "mechanisms": g.mechanism.apply(lambda s: ";".join(sorted(set(map(str, s))))[:300])})
    det["tier"] = det.max_stage.map(lambda s: 1 if s >= 4 else 2 if s >= 3 else 3).astype(int)
    weights = weights or {"approved": 1.0, "phase3": 0.8, "phase2": 0.6}
    wmap = {1: weights["approved"], 2: weights["phase3"], 3: weights["phase2"]}
    det["weight"] = det.tier.map(wmap) if weighting == "graded" else 1.0
    det = det.reset_index().sort_values(["tier", "n_drugs"], ascending=[True, False])
    return det[["ensembl_id", "tier", "weight"]], det


def build(cfg: dict) -> pd.DataFrame:
    lc = cfg["labels"]
    labels, det = get_known_targets(cfg["disease"]["label_disease_ids"], p(cfg, "cache_dir"), lc["min_stage"],
                                    lc["max_targets_per_drug"], lc["weights"], lc.get("weighting", "graded"))
    out = p(cfg, "outputs_dir"); out.mkdir(parents=True, exist_ok=True)
    labels.to_csv(out / "labels.csv", index=False)
    det.to_csv(out / "labels_detail.csv", index=False)
    print(f"labels: {len(labels)} known targets (tier counts {labels.tier.value_counts().sort_index().to_dict()})")
    return labels


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(Path(__file__).with_name("config.yaml")))
    build(load_config(ap.parse_args().config))
