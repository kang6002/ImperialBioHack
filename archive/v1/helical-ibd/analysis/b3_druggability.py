"""B3: druggability and safety per gene (Amass GeneCore, Open Targets-derived fields).

Gene list = union of whatever exists, so the script can be re-run as inputs arrive:
  - helical-ibd/results/prior_clinical.csv   (B1, column ensembl_id)
  - helical-ibd/results/prior_genetics.csv   (B2, column ensembl_id)
  - helical-ibd/results/b3_topup_genes.csv   (Ed's list of genes that can reach the top 100)
  - helical-ibd/results/candidates.txt       (A3 shortlist: one Ensembl ID or symbol per line)
  - the IBDverse eQTL effector-gene table, if present locally (data/external/...)
  - SEED: well-known IBD targets and genes to avoid, so they are covered before B1 runs.

Each gene costs one lookup share plus one GET ($0.01); responses are cached, so only new genes cost money.
Output: helical-ibd/results/prior_druggability.csv (one row per gene, keyed on ensembl_id)
Usage: python b3_druggability.py [--max-credits N]
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import amass_client as A  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
EQTL = HERE.parent / "data" / "external" / "nature2026_suppT2_coloc_effector_genes.tsv"
SEED = """TNF TNFRSF1A TNFRSF1B IL12B IL23A IL23R IL12RB1 ITGA4 ITGB7 MADCAM1 ITGAE ITGB1 CCR9 S1PR1 S1PR5
JAK1 JAK2 JAK3 TYK2 STAT3 STAT1 TNFSF15 TNFRSF25 OSM OSMR IL6 IL6R IL6ST IL1B IL1A IL1R1 IL36A IL36G IL1RL2
IL18 IL18R1 IL18RAP IL10 IL10RA IL10RB IL17A IL17RA IL22 IL22RA1 IFNG TREM1 CXCL8 CXCR1 CXCR2 CCL2 CCR2 CCR6
TGFB1 TGFBR1 TGFBR2 IL11 IL11RA SMAD7 PDE4B NR3C1 NOD2 ATG16L1 IRGM CARD9 RIPK2 LRRK2 PTGER4 MAP3K8 CD40
CD40LG IL7R IL2RA IL13 IL4R CSF2 CSF2RB MMP9 FUT2 HNF4A NFKB1 RELA IKBKB""".split()


def collect_inputs():
    ens, sym, source = set(), set(), {}

    def add(kind, value, src):
        if not isinstance(value, str) or not value or value == "nan":
            return
        (ens if kind == "ens" else sym).add(value)
        source.setdefault(value, set()).add(src)

    if (RES / "prior_clinical.csv").exists():
        for e in pd.read_csv(RES / "prior_clinical.csv")["ensembl_id"].dropna():
            add("ens", e, "B1")
    if (RES / "prior_genetics.csv").exists():
        # prior_genetics.csv covers ~11k genes (~$110 to look up); keep only those that could reach the top 100
        g = pd.read_csv(RES / "prior_genetics.csv")
        g = g[(g.genetics_score > 0.3) | (g.ot_overall > 0.2)]
        for e in g["ensembl_id"].dropna():
            add("ens", e, "B2")
    if (RES / "b3_topup_genes.csv").exists():  # Ed's list of genes that can reach the top 100
        for e in pd.read_csv(RES / "b3_topup_genes.csv")["ensembl_id"].dropna():
            add("ens", e, "topup")
    if (RES / "candidates.txt").exists():
        for line in (RES / "candidates.txt").read_text().split():
            add("ens" if line.startswith("ENSG") else "sym", line, "A3")
    if EQTL.exists():
        t = pd.read_csv(EQTL, sep="\t")
        for s in t.symbol.dropna():
            for g in str(s).split(","):
                g = g.strip()
                add("ens" if g.startswith("ENSG") else "sym", g, "eQTL")
    for s in SEED:
        add("sym", s, "seed")
    return ens, sym, source


def summarise(rec, inputs):
    tr = rec.get("tractability") or {}
    sm, ab = tr.get("smallMolecule") or {}, tr.get("antibody") or {}
    clin = lambda m: (m.get("clinical") or [])  # noqa: E731
    pred = lambda m: (m.get("predictive") or [])  # noqa: E731
    dep = rec.get("depmapEssentiality") or {}
    lof = (rec.get("gnomadConstraint") or {}).get("lossOfFunction") or {}
    safety = rec.get("safetyLiabilities") or []
    prot = rec.get("protein") or {}
    locs = " ".join(((prot.get("function") or {}).get("subcellularLocations") or [])).lower()
    tested = dep.get("cellLinesTested") or 0
    return {
        "ensembl_id": rec.get("ensemblGeneId"), "symbol": rec.get("symbol"), "gene_amass_id": rec.get("amassId"),
        "gene_type": rec.get("geneType"),
        "target_class": ((rec.get("targetClass") or {}).get("path") or [None])[0],
        "target_class_path": " > ".join((rec.get("targetClass") or {}).get("path") or []),
        "sm_clinical": ";".join(clin(sm)), "ab_clinical": ";".join(clin(ab)),
        "sm_predictive_n": len(pred(sm)), "ab_predictive_n": len(pred(ab)),
        "has_approved_drug": any("Approved" in b for m in tr.values() if m for b in clin(m)),
        "is_druggable": bool(clin(sm) or clin(ab) or pred(sm) or pred(ab)),
        "secreted_or_surface": any(k in locs for k in ("secreted", "cell membrane", "extracellular")),
        "is_essential_any_line": dep.get("isEssential"),
        # "essential in >=1 of ~1,200 cancer lines" is too loose; use the dependent fraction instead
        "frac_dependent_lines": round((dep.get("dependentCellLines") or 0) / tested, 4) if tested else None,
        "mean_gene_effect": dep.get("meanGeneEffect"),
        "has_safety_liabilities": bool(safety),
        "n_safety_events": len(safety),
        "safety_events": ";".join(sorted({s.get("event") for s in safety if s.get("event")}))[:300],
        "loeuf": lof.get("loeuf"), "pli": lof.get("pli"),
        "input_sources": ";".join(sorted(inputs)),
    }


def main():
    # DEPRECATED (team decision JUBP): replaced by b3_ot_druggability.py (free Open Targets query, identical
    # upstream data, structured subcellular locations). This script costs $0.01 per gene; don't run it.
    if "--i-really-mean-it" not in sys.argv:
        raise SystemExit("b3_druggability.py is deprecated (see JUBP): use b3_ot_druggability.py (free)")
    sys.argv.remove("--i-really-mean-it")
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-credits", type=int, default=800, help="abort if this run spends more (1 credit = $0.01)")
    args = ap.parse_args()

    ens, sym, source = collect_inputs()
    items = [{"ensemblGeneId": e} for e in sorted(ens)] + [{"symbol": s} for s in sorted(sym)]
    print(f"inputs: {len(ens)} Ensembl IDs + {len(sym)} symbols")
    res = A.lookup("genecore", items)
    ids, unresolved, id_inputs = [], [], {}
    for r in res:
        key = next(iter(r["input"].values()))
        if r.get("amassIds"):
            a = r["amassIds"][0]
            ids.append(a)
            id_inputs.setdefault(a, set()).update(source.get(key, set()))
        else:
            unresolved.append(key)
    ids = list(dict.fromkeys(ids))
    print(f"resolved {len(ids)} genes, unresolved {len(unresolved)}: {unresolved[:15]}")

    rows = []
    for i, a in enumerate(ids):
        rec = A.get("genecore", a, include=("protein",))
        if rec:
            rows.append(summarise(rec, id_inputs.get(a, set())))
        if i % 50 == 0 and A.stats()["credits"] > args.max_credits:
            raise SystemExit(f"Stopped at {A.stats()['credits']} credits (--max-credits {args.max_credits}); re-run to resume from cache.")
    df = pd.DataFrame(rows).drop_duplicates("ensembl_id")
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / "prior_druggability.csv", index=False)
    if unresolved:
        (RES / "prior_druggability_unresolved.txt").write_text("\n".join(unresolved) + "\n")
    print(f"wrote {len(df)} genes | {A.stats()}")
    print("druggable:", int(df.is_druggable.sum()), "| approved drug:", int(df.has_approved_drug.sum()),
          "| safety flag:", int(df.has_safety_liabilities.sum()), "| >=50% lines dependent:",
          int((df.frac_dependent_lines >= 0.5).sum()))


if __name__ == "__main__":
    main()
