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

from common import ensure, hgnc_table, load_config, p, panther_table

MIN_PC = 200
MIN_CC = 500


def _terms(s) -> list[str]:
    return [t.split("#")[0].strip() for t in s.split(";")] if isinstance(s, str) else []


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


def _slug(t: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", t.lower()).strip("_")[:40]


def build(cfg: dict) -> pd.DataFrame:
    fd = p(cfg, "features_dir")
    U = pd.read_csv(fd / "universe.csv").ensembl_id
    pt = panther_table(cfg).set_index("ensembl_id")
    F = pd.DataFrame(index=pd.Index(U, name="ensembl_id"))
    for col, prefix, mn in (("pc", "pc_", MIN_PC), ("cc", "cc_", MIN_CC)):
        terms = pt[col].map(_terms)
        if col == "pc":
            terms = terms.map(_pc_ancestors(cfg))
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
