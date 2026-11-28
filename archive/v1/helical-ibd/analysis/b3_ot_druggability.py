"""B3: druggability, safety and essentiality per gene from the free Open Targets `target` query (team decision JUBP).

Replaces b3_druggability.py (Amass GeneCore, $0.01/gene). GeneCore's target-intelligence fields are Open Targets data,
so values are identical (checked on TNFSF15/ITGA4: same DepMap fraction, LOEUF, tractability), and OT also gives
structured subcellular locations. Same output schema as before, plus `drug_score` and `source`.

Gene set = every gene that could reach the top 100:
  prior_clinical.csv  ∪  prior_genetics.csv (genetics_score > 0.3 or ot_overall > 0.2)  ∪  b3_topup_genes.csv
  ∪  curated_lists.csv  ∪  results/candidates.txt (A3 shortlist, when it exists)
Output: helical-ibd/results/prior_druggability.csv (one row per gene, keyed on ensembl_id)
Cache:  helical-ibd/results/opentargets_cache/b3_targets_*.json (gitignored)
"""
import hashlib
import json
import re
import time
import urllib.request
from pathlib import Path

import pandas as pd

from amass_client import _SSL  # certifi context for python.org builds on macOS

RES = Path(__file__).resolve().parents[1] / "results"
CACHE = RES / "opentargets_cache"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
QUERY = """query($ids: [String!]!) { targets(ensemblIds: $ids) {
  id approvedSymbol biotype isEssential
  tractability { modality label value }
  safetyLiabilities { event }
  depMapEssentiality { screens { geneEffect } }
  geneticConstraint { constraintType oeUpper score }
  targetClass { label level }
  subcellularLocations { location } } }"""
CLINICAL = ("Approved Drug", "Advanced Clinical", "Phase 1 Clinical")
# Ed's B3 review: UniProt often says "Membrane; Single-pass type I membrane protein" for surface receptors (ITGA4,
# MADCAM1, OSMR); "extracellular exosome / vesicle" made ENO1 look secreted.
SURFACE = re.compile(r"secreted|cell membrane|plasma membrane|cell surface|single-pass|multi-pass|extracellular space", re.I)
NOT_SURFACE = re.compile(r"exosome|vesicle", re.I)


def gene_set():
    ens = {}

    def add(ids, src):
        for e in ids:
            if isinstance(e, str) and e.startswith("ENSG"):
                ens.setdefault(e, set()).add(src)

    add(pd.read_csv(RES / "prior_clinical.csv").ensembl_id, "clinical")
    g = pd.read_csv(RES / "prior_genetics.csv")
    add(g[(g.genetics_score > 0.3) | (g.ot_overall > 0.2)].ensembl_id, "genetics")
    for f, src in [("b3_topup_genes.csv", "topup"), ("curated_lists.csv", "curated")]:
        if (RES / f).exists():
            add(pd.read_csv(RES / f).ensembl_id, src)
    if (RES / "candidates.txt").exists():
        add((RES / "candidates.txt").read_text().split(), "A3")
    return ens


def fetch(ids):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"b3_targets_{hashlib.sha1(','.join(ids).encode()).hexdigest()[:16]}.json"
    if f.exists():
        return json.loads(f.read_text())
    body = json.dumps({"query": QUERY, "variables": {"ids": ids}}).encode()
    for attempt in range(4):
        try:
            req = urllib.request.Request(OT_URL, data=body, headers={"Content-Type": "application/json", "User-Agent": "generic-client"})
            with urllib.request.urlopen(req, timeout=120, context=_SSL) as r:
                d = json.load(r)
            if "errors" in d:
                raise RuntimeError(d["errors"])
            f.write_text(json.dumps(d["data"]["targets"]))
            return d["data"]["targets"]
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def row(t, sources):
    tr = [x for x in (t.get("tractability") or []) if x.get("value")]
    sm_c = [x["label"] for x in tr if x["modality"] == "SM" and x["label"] in CLINICAL]
    ab_c = [x["label"] for x in tr if x["modality"] == "AB" and x["label"] in CLINICAL]
    sm_p = [x for x in tr if x["modality"] == "SM" and x["label"] not in CLINICAL]
    ab_p = [x for x in tr if x["modality"] == "AB" and x["label"] not in CLINICAL]
    any_clin = [x["label"] for x in tr if x["label"] in CLINICAL]
    screens = [s["geneEffect"] for r in (t.get("depMapEssentiality") or []) for s in (r.get("screens") or [])
               if s.get("geneEffect") is not None]
    lof = next((c for c in (t.get("geneticConstraint") or []) if c["constraintType"] == "lof"), {})
    locs = [x["location"] for x in (t.get("subcellularLocations") or [])]
    surface = any(SURFACE.search(l) and not NOT_SURFACE.search(l) for l in locs)
    safety = t.get("safetyLiabilities") or []
    tclass = sorted(t.get("targetClass") or [], key=lambda c: c.get("level", ""))
    # Ed's graded score: approved 1.0, clinical-stage 0.8, predictive only 0.3, none 0
    drug_score = 1.0 if "Approved Drug" in any_clin else 0.8 if any_clin else 0.3 if (sm_p or ab_p) else 0.0
    return {
        "ensembl_id": t["id"], "symbol": t["approvedSymbol"], "gene_type": t.get("biotype"),
        "target_class": tclass[0]["label"] if tclass else None,
        "target_class_path": " > ".join(c["label"] for c in tclass),
        "sm_clinical": ";".join(sm_c), "ab_clinical": ";".join(ab_c),
        "sm_predictive_n": len(sm_p), "ab_predictive_n": len(ab_p),
        "has_approved_drug": "Approved Drug" in any_clin, "is_druggable": bool(sm_c or ab_c or sm_p or ab_p),
        "drug_score": drug_score, "secreted_or_surface": surface,
        "is_essential_any_line": t.get("isEssential"),
        "frac_dependent_lines": round(sum(g < -0.5 for g in screens) / len(screens), 4) if screens else None,
        "mean_gene_effect": round(sum(screens) / len(screens), 4) if screens else None,
        "has_safety_liabilities": bool(safety), "n_safety_events": len(safety),
        "safety_events": ";".join(sorted({s["event"] for s in safety if s.get("event")}))[:300],
        "loeuf": lof.get("oeUpper"), "pli": lof.get("score"),
        "input_sources": ";".join(sorted(sources)), "source": "opentargets",
    }


def main():
    ens = gene_set()
    ids = sorted(ens)
    print(f"gene set: {len(ids)} Ensembl IDs")
    rows = []
    for i in range(0, len(ids), 100):
        for t in fetch(ids[i:i + 100]) or []:
            rows.append(row(t, ens.get(t["id"], set())))
    df = pd.DataFrame(rows).drop_duplicates("ensembl_id")
    df.to_csv(RES / "prior_druggability.csv", index=False)
    missing = set(ids) - set(df.ensembl_id)
    print(f"wrote {len(df)} genes; not in OT (mostly non-coding/retired IDs): {len(missing)}")
    print("drug_score counts:", df.drug_score.value_counts().sort_index().to_dict(),
          "| surface/secreted:", int(df.secreted_or_surface.sum()),
          "| >=50% lines dependent:", int((df.frac_dependent_lines >= 0.5).sum()))
    chk = df.set_index("symbol").reindex(["ITGA4", "MADCAM1", "OSMR", "ENO1", "TNFSF15", "JAK1", "MYC"])
    print(chk[["drug_score", "secreted_or_surface", "frac_dependent_lines", "loeuf"]].to_string())


if __name__ == "__main__":
    main()
