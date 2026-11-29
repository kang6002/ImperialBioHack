"""S5 filters (owner: Harrish). apply_filters(df) -> DataFrame[ensembl_id, keep, reason, flag]; writes outputs/filter_audit.csv.

Every rule is general: gene sets come from named public sources (filters.yaml, downloaded on first use), matched by Ensembl ID.
No gene is named in this file. Remove-vs-flag is decided by a rule fixed before results (filters.yaml header):
  action "auto"  -> REMOVE, unless the rule is enriched for programmatic known targets (one-sided hypergeometric, p < alpha),
                    in which case FLAG-ONLY; within removing rules, known-target genes are flagged instead of removed;
  action "flag"  -> flag only;  action "fixed" -> the rule's own stated behaviour (F13).
Known targets are used ONLY for this audit, after scoring; they never enter features (circularity rule).
"""
from __future__ import annotations

import datetime as _dt
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import ROOT, http_get, http_json  # noqa: E402

CFG = yaml.safe_load((HERE / "filters.yaml").read_text())


# ---------------------------------------------------------------- sources
def _src(key: str) -> Path:
    s = CFG["sources"][key]
    path = ROOT / CFG["data_dir"] / s["file"]
    if not path.exists():
        print(f"[filters] downloading {key} -> {path}")
        http_get(s["url"], path)
    return path


def _version(key: str) -> str:
    s = CFG["sources"][key]
    if "file" not in s:
        return f"queried {_dt.date.today().isoformat()}"
    path = ROOT / CFG["data_dir"] / s["file"]
    if path.suffix == ".obo":
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("data-version:"):
                    return line.split(":", 1)[1].strip()
    return f"downloaded {_dt.date.fromtimestamp(path.stat().st_mtime).isoformat()}"


def _hgnc() -> pd.DataFrame:
    h = pd.read_csv(_src("hgnc"), sep="\t", dtype=str,
                    usecols=["symbol", "entrez_id", "ensembl_gene_id", "location", "gene_group", "locus_group", "locus_type"])
    return h.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")


def _descendants(obo: Path, roots) -> set[str]:
    """All terms at or below the given ontology terms (is_a only)."""
    children: dict[str, list[str]] = {}
    cur = None
    with open(obo, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("id: "):
                cur = line[4:].strip()
            elif line.startswith("is_a: ") and cur:
                children.setdefault(line[6:].split("!")[0].strip(), []).append(cur)
    out, todo = set(), list(roots)
    while todo:
        t = todo.pop()
        if t not in out:
            out.add(t); todo += children.get(t, [])
    return out


def _hpo_genes(terms) -> set[str]:
    """Entrez IDs of genes annotated (via a Mendelian disease) to any of the terms or their descendants."""
    keep = _descendants(_src("hpo_obo"), terms)
    g = pd.read_csv(_src("hpo_genes"), sep="\t", dtype=str, usecols=["ncbi_gene_id", "hpo_id"])
    return set(g.loc[g.hpo_id.isin(keep), "ncbi_gene_id"])


def _mgi_genes(terms) -> set[str]:
    """Human symbols whose mouse orthologue's knockout carries any of the MP terms (or descendants)."""
    keep = _descendants(_src("mp_obo"), terms)
    m = pd.read_csv(_src("mgi_hmd"), sep="\t", header=None, dtype=str).iloc[:, [0, 4]]
    m.columns = ["human_symbol", "mp"]
    hit = m.mp.fillna("").map(lambda s: any(x.strip() in keep for x in s.split(",")))
    return set(m.loc[hit, "human_symbol"])


def _essential(ids) -> set[str]:
    f = ROOT / CFG["cache_dir"] / "opentargets_cache" / "essential.json"
    known = json.loads(f.read_text()) if f.exists() else {}
    todo = [i for i in ids if i not in known]
    for i in range(0, len(todo), 200):
        d = http_json(CFG["sources"]["ot_api"]["url"],
                      {"query": "query($ids:[String!]!){targets(ensemblIds:$ids){id isEssential}}",
                       "variables": {"ids": todo[i:i + 200]}})
        got = {t["id"]: bool(t.get("isEssential")) for t in d["data"]["targets"]}
        for x in todo[i:i + 200]:
            known[x] = got.get(x, False)
    f.parent.mkdir(parents=True, exist_ok=True); f.write_text(json.dumps(known))
    return {i for i in ids if known.get(i)}


# ---------------------------------------------------------------- rules: each returns a boolean Series over df.ensembl_id
def rule_hits(df: pd.DataFrame) -> dict[str, pd.Series]:
    ids = pd.Index(df.ensembl_id)
    h = _hgnc().reindex(ids)
    R = CFG["rules"]
    loc, grp = h.location.fillna(""), h.gene_group.fillna("")
    pc = h.locus_group.eq("protein-coding gene")
    hits = {
        "F1": ~pc,
        "F2": loc.str.lower().eq("mitochondria"),
        "F3": grp.map(lambda g: any(x in g.split("|") for x in R["F3"]["groups"])),
        "F5": h.locus_type.isin(R["F5"]["locus_types"]),
        "F6": loc.str.match(r"^Y") & ~loc.str.contains("X"),
        "F7": pd.Series(ids.isin(sorted(_essential(list(ids[pc.values])))), index=ids),
        "F8": h.entrez_id.isin(_hpo_genes(R["F8"]["hpo_terms"])) | h.symbol.isin(_mgi_genes(R["F8"]["mp_terms"])),
        "F10": h.entrez_id.isin(_hpo_genes(R["F10"]["hpo_terms"])),
        "F11": grp.str.contains(R["F11"]["group_pattern"], case=False, regex=False),
    }
    comp = pd.read_csv(ROOT / R["F12"]["file"], usecols=["ensembl_id", "composition_driven"]).set_index("ensembl_id")
    hits["F12"] = comp.composition_driven.reindex(ids).fillna(0).astype(int).eq(1)
    b = pd.Series(df.bucket.values, index=ids)
    hits["F13_remove"], hits["F13_flag"] = b.eq(3), b.eq(2)
    return {k: pd.Series(np.asarray(v, dtype=bool), index=ids) for k, v in hits.items()}


# ---------------------------------------------------------------- apply + audit
def apply_filters(df: pd.DataFrame) -> pd.DataFrame:
    ids = pd.Index(df.ensembl_id)
    lab = pd.read_csv(ROOT / CFG["labels_file"])
    is_lab = pd.Series(ids.isin(lab.ensembl_id), index=ids)
    tier = lab.set_index("ensembl_id").tier
    hits = rule_hits(df)
    sym = pd.Series(df.symbol.values, index=ids)
    order = pd.Series(df.score.values, index=ids).rank(ascending=False, method="first")
    N, K = len(ids), int(is_lab.sum())
    remove = pd.Series(False, index=ids); reasons = pd.Series("", index=ids); flags = pd.Series("", index=ids)

    def add(s: pd.Series, mask: pd.Series, text: str):
        s[mask] = np.where(s[mask] == "", text, s[mask] + "; " + text)

    rows = []
    for rid, r in CFG["rules"].items():
        if rid == "F13":
            rm, fl = hits["F13_remove"], hits["F13_flag"]
            decision, p = "fixed: remove bucket 3, flag bucket 2 (trainable labels are bucket 1 by construction: enrichment test not applicable)", np.nan
            rm = rm & ~is_lab; fl = fl | (hits["F13_remove"] & is_lab)
        else:
            m = hits[rid]; n, k = int(m.sum()), int((m & is_lab).sum())
            p = float(hypergeom.sf(k - 1, N, K, n)) if n and K else 1.0
            if r["action"] == "flag":
                decision, rm, fl = "flag (configured)", m & False, m
            elif p < CFG["alpha"]:
                decision, rm, fl = f"flag-only (enriched for known targets, p={p:.2g})", m & False, m
            else:
                decision, rm, fl = "remove (known-target genes flagged)", m & ~is_lab, m & is_lab
        text = r.get("flag_text", f"{rid}: {r['what']}")
        remove |= rm; add(reasons, rm, f"{rid}: {r['what']}"); add(flags, fl, f"{rid} " + text if not text.startswith(rid) else text)
        m_all = rm | fl
        top = order[m_all & (order <= 100)].sort_values()
        rows.append({
            "rule": rid, "what": r["what"], "why": r["why"],
            "source": ", ".join(r["source"]) if isinstance(r["source"], list) else r["source"],
            "version": "; ".join(_version(s) for s in (r["source"] if isinstance(r["source"], list) else [r["source"]])
                                 if s in CFG["sources"]) or "pipeline file",
            "genes_hit": int(m_all.sum()), "universe_rate": round(m_all.mean(), 4),
            "known_targets_hit": int((m_all & is_lab).sum()), "known_target_rate": round((m_all & is_lab).sum() / max(K, 1), 4),
            "p_enrichment": p, "decision": decision, "removed": int(rm.sum()), "flagged": int(fl.sum()),
            "known_targets_hit_genes": ", ".join(f"{sym[e]}(t{int(tier[e])})" for e in ids[(m_all & is_lab).values]),
            "top100_hit_genes": ", ".join(sym[top.index]),
        })
    A = pd.DataFrame(rows)
    out = ROOT / CFG["audit_file"]; out.parent.mkdir(parents=True, exist_ok=True); A.to_csv(out, index=False)
    print(f"[filters] {int(remove.sum())} removed, {int((flags != '').sum())} flagged; audit -> {out.relative_to(ROOT)}")
    return pd.DataFrame({"ensembl_id": ids, "keep": (~remove).values.astype(bool), "reason": reasons.values, "flag": flags.values})


if __name__ == "__main__":   # standalone audit on the latest full ranking
    R = pd.read_csv(ROOT / "helical-ibd/outputs/ranking_full.csv")
    F = apply_filters(R[["ensembl_id", "symbol", "score", "bucket"]])
    print(pd.read_csv(ROOT / CFG["audit_file"])[["rule", "genes_hit", "known_targets_hit", "p_enrichment", "decision", "removed", "flagged"]]
          .to_string(index=False))
