"""Druggability for the data-only list (top N of results/data_only_rank.csv) from the free Open Targets `target` query.

Same query and the same fixed surface/secreted logic as Kang's analysis/b3_ot_druggability.py (ITGA4/MADCAM1/OSMR count as
surface via "single-pass"/"multi-pass"; "exosome"/"vesicle" do NOT count). Kept as a separate column; never mixed into data_rank.

Graded drug_score (same top grades as Ed's rank.py; Hannah's spec for the lower grades):
  1.0  an approved drug, any indication               (tractability label "Approved Drug", any modality)
  0.8  clinical-stage drug                            ("Advanced Clinical" or "Phase 1 Clinical", any modality)
  0.5  predicted tractable:
         small molecule: SM "Druggable Family" or SM "High-Quality Ligand"
         antibody: secreted/surface (Kang's location logic) AND AB "UniProt loc high conf" or "GO CC high conf"
                   AND AB "UniProt SigP or TMHMM" (a predicted signal peptide or transmembrane helix, i.e. the protein really
                   reaches the outside of the cell). Without this, cytosolic proteins with membrane annotations (MEFV/pyrin,
                   LITAF, BASP1, GBP1) were graded antibody-accessible.
  0.2  druggable-genome class only: an Open Targets/ChEMBL target class (not "Unclassified protein"), or only SM pocket /
       ligand-structure evidence ("High-Quality Pocket", "Med-Quality Pocket", "Structure with Ligand")
  0    none of the above
drug_basis names the evidence used. frac_dependent_lines = DepMap fraction of lines with gene effect < -0.5 (Kang's definition).

Output: results/data_only_druggability.csv. Cache: data/opentargets_cache/ (local, gitignored).
Usage: python analysis/data_only_druggability.py [--res results] [--top 1000]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import ssl
import time
import urllib.request
from pathlib import Path

import pandas as pd

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
QUERY = """query($ids: [String!]!) { targets(ensemblIds: $ids) {
  id approvedSymbol biotype isEssential
  tractability { modality label value }
  safetyLiabilities { event }
  depMapEssentiality { screens { geneEffect } }
  geneticConstraint { constraintType oeUpper score }
  targetClass { label level }
  subcellularLocations { location } } }"""
SURFACE = re.compile(r"secreted|cell membrane|plasma membrane|cell surface|single-pass|multi-pass|extracellular space", re.I)
NOT_SURFACE = re.compile(r"exosome|vesicle", re.I)
CACHE = Path("data/opentargets_cache")


def ctx():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def fetch(ids):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"targets_{hashlib.sha1(','.join(ids).encode()).hexdigest()[:16]}.json"
    if f.exists():
        return json.loads(f.read_text())
    body = json.dumps({"query": QUERY, "variables": {"ids": ids}}).encode()
    for attempt in range(4):
        try:
            req = urllib.request.Request(OT_URL, data=body, headers={"Content-Type": "application/json", "User-Agent": "generic-client"})
            with urllib.request.urlopen(req, timeout=120, context=ctx()) as r:
                d = json.load(r)
            if "errors" in d:
                raise RuntimeError(d["errors"])
            f.write_text(json.dumps(d["data"]["targets"]))
            return d["data"]["targets"]
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def grade(t):
    tr = {(x["modality"], x["label"]) for x in (t.get("tractability") or []) if x.get("value")}
    labels = {l for _, l in tr}
    locs = [x["location"] for x in (t.get("subcellularLocations") or [])]
    surface = any(SURFACE.search(l) and not NOT_SURFACE.search(l) for l in locs)
    classes = sorted(t.get("targetClass") or [], key=lambda c: c.get("level", ""))
    cls = [c["label"] for c in classes if c["label"] != "Unclassified protein"]
    sm_fam = ("SM", "Druggable Family") in tr
    sm_lig = ("SM", "High-Quality Ligand") in tr
    ab_ok = (surface and (("AB", "UniProt loc high conf") in tr or ("AB", "GO CC high conf") in tr)
             and ("AB", "UniProt SigP or TMHMM") in tr)
    pocket = any(("SM", l) in tr for l in ("High-Quality Pocket", "Med-Quality Pocket", "Structure with Ligand"))
    mods = lambda lab: "/".join(sorted(m for m, l in tr if l == lab))
    if "Approved Drug" in labels:
        s, basis = 1.0, f"approved drug ({mods('Approved Drug')})"
    elif labels & {"Advanced Clinical", "Phase 1 Clinical"}:
        lab = "Advanced Clinical" if "Advanced Clinical" in labels else "Phase 1 Clinical"
        s, basis = 0.8, f"{lab.lower()} ({mods(lab)})"
    elif sm_fam or sm_lig or ab_ok:
        parts = (["SM druggable family"] if sm_fam else []) + (["SM high-quality ligand"] if sm_lig else []) + \
                (["antibody-accessible surface/secreted"] if ab_ok else [])
        s, basis = 0.5, "predicted: " + "; ".join(parts)
    elif cls or pocket:
        s, basis = 0.2, "druggable-genome class only: " + (cls[0] if cls else "SM pocket/structure only")
    else:
        s, basis = 0.0, "none"
    screens = [x["geneEffect"] for r in (t.get("depMapEssentiality") or []) for x in (r.get("screens") or [])
               if x.get("geneEffect") is not None]
    lof = next((c for c in (t.get("geneticConstraint") or []) if c["constraintType"] == "lof"), {})
    safety = t.get("safetyLiabilities") or []
    return {"ensembl_id": t["id"], "ot_symbol": t["approvedSymbol"], "biotype": t.get("biotype"),
            "drug_score": s, "drug_basis": basis, "target_class": cls[0] if cls else None,
            "target_class_path": " > ".join(c["label"] for c in classes), "secreted_or_surface": surface,
            "frac_dependent_lines": round(sum(g < -0.5 for g in screens) / len(screens), 4) if screens else None,
            "n_depmap_screens": len(screens), "has_safety_liabilities": bool(safety), "loeuf": lof.get("oeUpper"),
            "tractability_labels": ";".join(sorted(f"{m}:{l}" for m, l in tr))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default="results")
    ap.add_argument("--top", type=int, default=1000)
    a = ap.parse_args()
    R = Path(a.res)
    d = pd.read_csv(R / "data_only_rank.csv").sort_values("data_rank").head(a.top)
    ids = d.ensembl_id.tolist()
    rows = []
    for i in range(0, len(ids), 100):
        rows += [grade(t) for t in (fetch(ids[i:i + 100]) or [])]
    D = pd.DataFrame(rows).drop_duplicates("ensembl_id")
    out = d[["ensembl_id", "symbol", "data_rank"]].merge(D, on="ensembl_id", how="left")
    out["in_open_targets"] = out.ot_symbol.notna()
    out.loc[~out.in_open_targets, ["drug_score", "drug_basis"]] = [0.0, "not in Open Targets (non-coding / retired ID)"]
    out.to_csv(R / "data_only_druggability.csv", index=False)
    print(f"wrote {R/'data_only_druggability.csv'}: {len(out)} genes (top {a.top} by data_rank); "
          f"not in Open Targets: {int((~out.in_open_targets).sum())}")
    print("drug_score:", out.drug_score.value_counts().sort_index(ascending=False).to_dict(),
          "| essential in >=50% of DepMap lines:", int((out.frac_dependent_lines >= 0.5).sum()))
    chk = out.set_index("symbol").reindex(["JAK2", "PDE4B", "CD274", "GBP1", "STAT1", "FCGR3A", "CSF2RB", "IDO1", "CXCL10", "SOCS3"])
    print(chk[["data_rank", "drug_score", "drug_basis", "frac_dependent_lines"]].to_string())


if __name__ == "__main__":
    main()
