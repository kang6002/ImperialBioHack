"""Helical-benchmark-style evaluation (helical.bio blog, 2026-07-13). REPORT ONLY: nothing here feeds or tunes the ranking.

Ground truth, as in the blog: protein-coding genes whose Open Targets indication-specific association score is in the top 5%, with the RNA
expression component removed (datasource `expression_atlas`). Metric: recovery@100 = ground-truth genes in a list's top 100.
The RNA-free score is recomputed from OT's per-datasource scores with OT's harmonic sum (weights below); the script first checks that the
same formula reproduces OT's published overall score, and stops if it does not.
Sensitivity variant: also drop literature (`europepmc`), leaving genetics, clinical and other experimental evidence.
Usage: python helical-ibd/analysis/benchmark_ot/helical_style_benchmark.py
"""
import json, math, sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helical-ibd/pipeline"))
from common import http_json  # noqa: E402

OT = "https://api.platform.opentargets.org/api/v4/graphql"
DISEASES = {"Crohn's disease": "MONDO_0005011", "IBD": "MONDO_0005265"}
LOW = {"europepmc": 0.2, "expression_atlas": 0.2, "impc": 0.2}  # OT default weights below 1 (others checked against the published score)
HALF = {"progeny", "slapenrich", "sysbio", "cancer_biomarkers", "ot_crispr", "ot_crispr_validation", "encore", "crispr_screen"}
CACHE = ROOT / "data/opentargets_cache"
OUT = Path(__file__).parent
Q = """query($id:String!,$i:Int!){ disease(efoId:$id){ associatedTargets(page:{index:$i,size:1000}){ count
      rows{ score target{id approvedSymbol} datasourceScores{id score} } } } }"""


def weight(i): return LOW.get(i, 0.5 if i in HALF else 1.0)


def hsum(ds, drop=()):
    v = sorted((weight(x["id"]) * x["score"] for x in ds if x["id"] not in drop), reverse=True)
    return sum(s / (k + 1) ** 2 for k, s in enumerate(v)) / (math.pi ** 2 / 6)


def fetch(efo):
    f = CACHE / f"assoc_{efo}.json"
    if f.exists(): return json.loads(f.read_text())
    rows, i = [], 0
    while True:
        a = http_json(OT, {"query": Q, "variables": {"id": efo, "i": i}})["data"]["disease"]["associatedTargets"]
        rows += a["rows"]; i += 1
        if len(rows) >= a["count"] or not a["rows"]: break
    CACHE.mkdir(parents=True, exist_ok=True); f.write_text(json.dumps(rows)); return rows


H = pd.read_csv(ROOT / "data/external/hgnc_complete_set.txt", sep="\t", usecols=["symbol", "locus_group", "ensembl_gene_id"], dtype=str)
pc = H[(H.locus_group == "protein-coding gene") & H.ensembl_gene_id.notna()]
PC = set(pc.ensembl_gene_id); sym2id = dict(zip(pc.symbol, pc.ensembl_gene_id))
k = round(0.05 * len(PC))

hel = ROOT / "helical-ibd"
labels = set(pd.read_csv(hel / "outputs/ranking_full.csv", usecols=["ensembl_id", "known_target"]).query("known_target == 1").ensembl_id)
def ids(path, col="gene"):
    t = pd.read_csv(path); return list(t.ensembl_id) if "ensembl_id" in t else [sym2id.get(g) for g in t[col]]
LISTS = {"v2 shipped top 100": ids(hel / "outputs/top_100.csv"),
         "v1 submission (OT-informed)": ids(ROOT / "archive/v1/helical-ibd/submission/top100_combined.csv"),
         "DE baseline (pooled DESeq2)": ids(hel / "results/prototype/top100_de_baseline.csv")}

lines = ["# Helical-benchmark-style evaluation (report only)", "",
         f"Ground truth = top 5% of {len(PC):,} HGNC protein-coding genes (k = {k}) by OT association score without the RNA component. "
         f"Random expectation for 100 protein-coding genes = 5.0.", ""]
for dname, efo in DISEASES.items():
    rows = fetch(efo)
    err = max(abs(hsum(r["datasourceScores"]) - r["score"]) for r in rows)
    assert err < 1e-4, f"{dname}: recomputed OT score differs from the published score by {err} (datasource weights wrong)"
    for variant, drop in (("no RNA (blog definition)", ("expression_atlas",)), ("no RNA, no literature", ("expression_atlas", "europepmc"))):
        s = pd.Series({r["target"]["id"]: hsum(r["datasourceScores"], drop) for r in rows})
        s = s[s.index.isin(PC)].sort_values(ascending=False)
        gt = set(s.index[:k]) if len(s) >= k else set(s.index)
        lines.append(f"## {dname} ({efo}), {variant}: {len(gt)} ground-truth genes (score cut-off {s.iloc[min(k, len(s)) - 1]:.4f}; "
                     f"published-score check max error {err:.1e})")
        lines.append("| list | recovery@100 | of which training labels | novel (non-label) hits |")
        lines.append("|---|---|---|---|")
        for lname, L in LISTS.items():
            hit = [g for g in L[:100] if g in gt]
            lab = [g for g in hit if g in labels]
            lines.append(f"| {lname} | {len(hit)} | {len(lab)} | {len(hit) - len(lab)} |")
        lines.append("")
(OUT / "helical_style_benchmark.md").write_text("\n".join(lines) + "\n"); print("\n".join(lines))
