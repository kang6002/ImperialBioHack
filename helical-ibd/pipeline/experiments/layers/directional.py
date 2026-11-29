"""A3x: same-edge sender induction × receiver expression, not independent partner maxima."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PIPELINE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PIPELINE))
from common import SOURCES, ensure, http_get, load_config, p, symbol_to_ensembl

ROLE_URL = "https://omnipathdb.org/intercell?categories=ligand,receptor&entity_types=protein&format=tsv"
DEFAULT_GROUPS = {"fib": (("fib",), ("fibro_logcpm",)),
                  "myeloid": (("mac", "mono"), ("macro_logcpm", "mono_logcpm"))}


def directed_pairs(edges, roles, symbols, universe):
    roles = roles[(roles.source == "composite") & roles.entity_type.eq("protein")]
    ligands = roles.loc[roles.category.eq("ligand"), "uniprot"]
    receptors = roles.loc[roles.category.eq("receptor"), "uniprot"]
    e = edges.loc[edges.is_directed.eq(True) & edges.source.isin(ligands) & edges.target.isin(receptors)]
    pairs = pd.DataFrame({"ligand": e.source_genesymbol.map(symbols),
                          "receptor": e.target_genesymbol.map(symbols)})
    pairs = pairs[pairs.ligand.isin(universe) & pairs.receptor.isin(universe) & pairs.ligand.ne(pairs.receptor)]
    if pairs.empty:
        raise ValueError("No valid mapped directed ligand→receptor edges")
    return pairs.drop_duplicates().sort_values(["ligand", "receptor"]).reset_index(drop=True)


def make_features(index, pairs, de, expression, groups, z_min, receiver_min_cpm):
    if not index.is_unique or not de.index.is_unique or not expression.index.is_unique:
        raise ValueError("Gene identifiers must be unique")
    if set(index) != set(de.index) or set(index) != set(expression.index):
        raise ValueError("DE and expression must cover the universe")
    if len(groups) != 2 or z_min <= 0 or receiver_min_cpm <= 0:
        raise ValueError("Two distinct cell groups and positive cutoffs are required")
    induced, receiver = {}, {}
    for group, (de_prefixes, expr_cols) in groups.items():
        states = [c[2:-4] for c in de if c.startswith("z_") and c.endswith("_ivh")
                  and c[2:-4].split("_")[0] in de_prefixes]
        if not states:
            raise ValueError(f"No inflamed-vs-healthy contrast matched {group}")
        z = pd.concat([de[f"z_{s}_ivh"].where(de[f"tested_{s}"].eq(1), 0) for s in states], axis=1).max(axis=1)
        induced[group] = z.where(z >= z_min, 0)
        expr = expression[list(expr_cols)].max(axis=1)
        receiver[group] = expr.where(expr >= np.log10(1 + receiver_min_cpm), 0)
    F = pd.DataFrame(index=index)
    for sender in groups:
        other = next(g for g in groups if g != sender)
        support = pairs.ligand.map(induced[sender]) * pairs.receptor.map(receiver[other])
        for role in ("ligand", "receptor"):
            F[f"a3x_{sender}_to_{other}_{role}"] = support.groupby(pairs[role]).max().reindex(index, fill_value=0)
    return F


def build(config, out, role_file=None, mapped_edges=None):
    cfg = load_config(config)
    fd = p(cfg, "features_dir")
    index = pd.Index(pd.read_csv(fd / "universe.csv").ensembl_id)
    if mapped_edges:
        pairs = pd.read_csv(mapped_edges)
        if (pairs.empty or list(pairs.columns) != ["ligand", "receptor"] or pairs.duplicated().any()
                or not pairs.isin(index).all().all() or pairs.ligand.eq(pairs.receptor).any()):
            raise ValueError("Invalid directed edge snapshot")
        sources = [mapped_edges]
    else:
        role_file = role_file or out / "intercell.tsv"
        if not role_file.exists():
            http_get(ROLE_URL, role_file)
        edge_file = ensure(cfg, "omnipath_lr")
        pairs = directed_pairs(pd.read_csv(edge_file, sep="\t"), pd.read_csv(role_file, sep="\t"),
                               symbol_to_ensembl(cfg), index)
        sources = [edge_file, role_file, ensure(cfg, "hgnc")]
    spec = cfg.get("directional_experiment", {})
    F = make_features(index, pairs, pd.read_csv(fd / "atlas_de.csv", index_col=0),
                      pd.read_csv(fd / "atlas_expression.csv", index_col=0),
                      spec.get("groups", DEFAULT_GROUPS), spec.get("sender_min_z", 1.96),
                      spec.get("receiver_min_cpm", 10))
    F.to_csv(out / "directional.csv", index_label="ensembl_id")
    pairs.to_csv(out / "mapped_edges.csv.gz", index=False)
    metadata = {"input_urls": [SOURCES["omnipath_lr"], ROLE_URL, SOURCES["hgnc"]],
                "sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sources},
                "n_edges": len(pairs), "genes_with_nonzero_by_feature": (F > 0).sum().to_dict()}
    (out / "directional_provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(metadata, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    sources = ap.add_mutually_exclusive_group()
    sources.add_argument("--role-file", type=Path)
    sources.add_argument("--mapped-edges", type=Path)
    ap.add_argument("--config", type=Path, default=PIPELINE / "config.yaml")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    build(args.config, args.out, args.role_file, args.mapped_edges)
