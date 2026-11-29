"""Shared helpers for the v2 pipeline (owner: Kang). No gene names anywhere in this package."""
from __future__ import annotations

import json
import ssl
import urllib.request
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]


def load_config(path: str | Path) -> dict:
    cfg = yaml.safe_load(Path(path).read_text())
    cfg["_path"] = str(path)
    return cfg


def p(cfg: dict, key: str) -> Path:
    """Resolve a repo-relative path from cfg['paths']."""
    return ROOT / cfg["paths"][key]


def http_json(url: str, body: dict | None = None, timeout: int = 120):
    try:
        import certifi
        ctx = ssl.create_default_context(cafile=certifi.where())
    except ImportError:  # pragma: no cover
        ctx = ssl.create_default_context()
    data = json.dumps(body).encode() if body is not None else None
    req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json",
                                                          "User-Agent": "generic-pipeline-client"})
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
        return json.load(r)


def http_get(url: str, dest: Path, timeout: int = 300) -> Path:
    try:
        import certifi
        ctx = ssl.create_default_context(cafile=certifi.where())
    except ImportError:  # pragma: no cover
        ctx = ssl.create_default_context()
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "generic-pipeline-client"})
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
        dest.write_bytes(r.read())
    return dest


SOURCES = {  # public, disease-agnostic reference files; downloaded on first use so a fresh clone runs (Ed's Claude review)
    "hgnc": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "panther_pc_rel": "https://data.pantherdb.org/PANTHER19.0/ontology/Protein_class_relationship",
    "panther": "https://data.pantherdb.org/ftp/sequence_classifications/current_release/"
               "PANTHER_Sequence_Classification_files/PTHR19.0_human",
    "omnipath_lr": "https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=yes&format=tsv",
}


def ensure(cfg: dict, key: str) -> Path:
    path = p(cfg, key)
    if not path.exists():
        print(f"downloading {key} -> {path}")
        http_get(SOURCES[key], path)
    return path


def hgnc_table(cfg: dict) -> pd.DataFrame:
    h = pd.read_csv(ensure(cfg, "hgnc"), sep="\t", dtype=str,
                    usecols=["hgnc_id", "symbol", "ensembl_gene_id", "prev_symbol", "alias_symbol",
                             "gene_group", "locus_group", "locus_type"])
    return h.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id")


def symbol_to_ensembl(cfg: dict) -> dict[str, str]:
    """Approved symbol first, then previous and alias symbols (never overriding an approved one)."""
    h = hgnc_table(cfg)
    s2e = dict(zip(h.symbol, h.ensembl_gene_id))
    for col in ("prev_symbol", "alias_symbol"):
        for s, e in zip(h[col], h.ensembl_gene_id):
            for x in (s.split("|") if isinstance(s, str) else []):
                s2e.setdefault(x, e)
    return s2e


def ensembl_to_symbol(cfg: dict) -> dict[str, str]:
    h = hgnc_table(cfg)
    e2s = dict(zip(h.ensembl_gene_id, h.symbol))
    genes = ROOT / cfg["atlas"]["pseudobulk_dir"] / "genes.csv"
    if genes.exists():
        g = pd.read_csv(genes)
        for s, e in zip(g.symbol, g.gene_ids):
            e2s.setdefault(e, s)
    return e2s


def panther_table(cfg: dict) -> pd.DataFrame:
    """PANTHER human sequence classification joined to Ensembl via HGNC id.
    Columns: ensembl_id, family, mf, bp, cc, pc (';'-separated 'term#ID' strings)."""
    t = pd.read_csv(ensure(cfg, "panther"), sep="\t", header=None, dtype=str)
    t.columns = ["id", "uniprot", "symbol", "subfamily", "family_name", "subfamily_name",
                 "mf", "bp", "cc", "pc", "pathway"]
    t["hgnc_id"] = "HGNC:" + t.id.str.extract(r"HGNC=(\d+)", expand=False)
    h = hgnc_table(cfg)[["hgnc_id", "ensembl_gene_id"]]
    t = t.merge(h, on="hgnc_id", how="inner").rename(columns={"ensembl_gene_id": "ensembl_id"})
    t["family"] = t.subfamily.str.split(":").str[0]
    return t.drop_duplicates("ensembl_id")
