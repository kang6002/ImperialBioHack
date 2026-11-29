"""A1 protein class feature (owner: Kang) -> features/protein_class.csv. Systematic (Ed TKER-2): no hand-picked classes.

Source: PANTHER 19.0 human sequence classification (disease-agnostic protein annotation, joined to Ensembl via HGNC id).
Columns are chosen by a SIZE RULE only, never by name:
  pc_<term>   one binary column per PANTHER protein class with >= MIN_PC genes in the human proteome; each gene carries its
              leaf classes AND all their ancestor classes (PANTHER class hierarchy), filled in before the size rule
  cc_<term>   one binary column per PANTHER GO-slim cellular component (location) with >= MIN_CC genes
  panther_annotated, protein_coding (HGNC locus group)
Thresholds give ~1-2% of the proteome per column at minimum so each column has enough genes to be learnable;
they are stated, not tuned on labels.
Download: curl -o data/external/panther/PTHR19.0_human
  https://data.pantherdb.org/ftp/sequence_classifications/current_release/PANTHER_Sequence_Classification_files/PTHR19.0_human
"""
from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path

import pandas as pd

<<<<<<< Updated upstream
from common import ensure, hgnc_table, load_config, p, panther_table
=======
from common import hgnc_table, http_get, load_config, p, panther_table
>>>>>>> Stashed changes

MIN_PC = 200
MIN_CC = 500
# PANTHER protein-class hierarchy (child -> parent). Sequence-classification records are inconsistent: some genes list their leaf class AND its
# parents (MAPK14: kinase + "protein modifying enzyme"), others only the leaf (JAK1: "non-receptor tyrosine protein kinase"; PDE4B:
# "phosphodiesterase"). A leaf below the size rule then left the gene with NO class. General fix (Hannah's agent, REVIEWS ~03:55): give every
# gene all ancestor classes of its listed classes BEFORE the size rule. Applies to every gene identically (J1).
PC_RELATION_URL = "https://data.pantherdb.org/PANTHER19.0/ontology/Protein_class_relationship"
PC_ROOT = "PC00000"


def _terms(s) -> list[str]:
    return [t.split("#")[0].strip() for t in s.split(";")] if isinstance(s, str) else []


<<<<<<< Updated upstream
def _pc_ancestors(cfg: dict):
    """PANTHER protein-class hierarchy (child -> parent). Returns a function: class names -> names plus all ancestors.
    The sequence file lists parents for some genes and only the leaf for others, so ancestors are filled in for every gene
    BEFORE the size rule (otherwise a gene whose leaf class is small ends up with no class at all)."""
    rel = pd.read_csv(ensure(cfg, "panther_pc_rel"), sep="\t", header=None, comment="!", dtype=str).iloc[:, :4]
    rel.columns = ["child", "child_name", "parent", "parent_name"]
    parent = {c: (pn if pid != "PC00000" else None) for c, pn, pid in zip(rel.child_name, rel.parent_name, rel.parent)}

    def up(ts):
        out = list(ts)
        for t in ts:
            while parent.get(t) and parent[t] not in out:
                t = parent[t]; out.append(t)
        return out
    return up
=======
def _pc_hierarchy(cfg: dict) -> tuple[dict, dict]:
    """child id -> parent id, and id -> class name, from PANTHER's Protein_class_relationship file (downloaded next to the PANTHER table)."""
    path = p(cfg, "panther").parent / "Protein_class_relationship"
    if not path.exists():
        print(f"downloading PANTHER protein-class hierarchy -> {path}")
        http_get(PC_RELATION_URL, path)
    parent, name = {}, {}
    for line in open(path):
        if line.startswith("!") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 4:
            parent[f[0]] = f[2]; name[f[0]] = f[1].strip(); name[f[2]] = f[3].strip()
    return parent, name


def _pc_terms_with_ancestors(s, parent: dict, name: dict) -> list[str]:
    """Listed PANTHER protein classes plus all their ancestors (root excluded), as class names."""
    if not isinstance(s, str):
        return []
    out = set(_terms(s))
    for pid in re.findall(r"#(PC\d+)", s):
        while pid in parent and parent[pid] != PC_ROOT:
            pid = parent[pid]
            out.add(name.get(pid, pid))
    return sorted(out)
>>>>>>> Stashed changes


def _slug(t: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", t.lower()).strip("_")[:40]


def build(cfg: dict) -> pd.DataFrame:
    fd = p(cfg, "features_dir")
    U = pd.read_csv(fd / "universe.csv").ensembl_id
    pt = panther_table(cfg).set_index("ensembl_id")
    F = pd.DataFrame(index=pd.Index(U, name="ensembl_id"))
    parent, name = _pc_hierarchy(cfg)
    for col, prefix, mn in (("pc", "pc_", MIN_PC), ("cc", "cc_", MIN_CC)):
<<<<<<< Updated upstream
        terms = pt[col].map(_terms)
        if col == "pc":
            terms = terms.map(_pc_ancestors(cfg))
=======
        terms = pt[col].map(lambda s: _pc_terms_with_ancestors(s, parent, name)) if col == "pc" else pt[col].map(_terms)
>>>>>>> Stashed changes
        cnt = Counter(t for ts in terms for t in set(ts))
        keep = sorted(t for t, n in cnt.items() if n >= mn)
        for t in keep:
            F[prefix + _slug(t)] = terms.map(lambda ts, t=t: float(t in ts)).reindex(U).fillna(0).values
        print(f"{col}: {len(keep)} terms with >= {mn} genes")
    F["panther_annotated"] = U.isin(pt.index).astype(float).values
    h = hgnc_table(cfg).set_index("ensembl_gene_id")
    F["protein_coding"] = (h.locus_group.reindex(U) == "protein-coding gene").astype(float).values
    F = F.loc[:, ~F.columns.duplicated()]
    F.astype("int8").reset_index().to_csv(fd / "protein_class.csv", index=False)
    print(f"protein_class.csv: {len(F)} genes x {F.shape[1]} columns")
    return F


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--config", default=str(Path(__file__).with_name("config.yaml")))
    build(load_config(ap.parse_args().config))
