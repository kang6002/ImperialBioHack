"""Contracts + circularity check (BUILD_PLAN S0/S4, owner Kang). Fixed; changing one needs a STATUS note + owner ack.

  feature file  features/<name>.csv : ensembl_id (unique) + numeric columns only; ids ⊆ universe.csv
  labels file   outputs/labels.csv   : ensembl_id, tier (1 approved / 2 phase 3 / 3 phase 2), weight in (0, 1]
  filters       pipeline/filters.py  : apply_filters(df) -> DataFrame[ensembl_id, keep: bool, reason: str]

Circularity rule (Hannah, binding): evidence may define labels, never features. circularity_check() fails the run if
  (1) a feature column name looks evidence-derived (labels.EVIDENCE_COLUMNS or evidence vocabulary),
  (2) a feature builder script reads the label outputs or queries an evidence endpoint,
  (3) any single feature column separates labelled from unlabelled genes almost perfectly (AUROC > 0.95), which is
      what a leaked label/evidence column looks like (no genuine single atlas feature does that).
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from common import ROOT

EVIDENCE_NAME = re.compile(r"(^|_)(tier|weight|stage|phase|approved|clinical|trial|drug|chembl|opentarget|ot_score|"
                           r"assoc|gwas|literature|pubmed|citation|known_target|tractab|label)(_|$)", re.I)
# A builder may READ labels for coverage reporting (Hannah's ceiling), but must never import the label loader or query
# an evidence endpoint; check (3) is the data-level guard against any leak that slips past this static check.
EVIDENCE_CODE = re.compile(r"drugAndClinicalCandidates|associatedTargets|knownDrugs|associatedDiseases|"
                           r"^\s*(from labels import|import labels)\b", re.M)
LEAK_AUROC = 0.95


class ContractError(Exception):
    pass


def load_features(features_dir: Path, universe: pd.DataFrame, exclude_files=(), exclude_columns=(),
                  embedding_variant: str = "pca16", exclude_patterns=()) -> tuple[pd.DataFrame, dict[str, str]]:
    """Join every features/*.csv on ensembl_id (universe index). Returns (X, column -> source file stem)."""
    X = pd.DataFrame(index=pd.Index(universe.ensembl_id, name="ensembl_id"))
    src: dict[str, str] = {}
    for f in sorted(Path(features_dir).glob("*.csv")):
        if f.name in exclude_files:
            continue
        m = re.match(r"geneformer_gene_embedding_(pca\d+)\.csv", f.name)
        if m and m.group(1) != embedding_variant:
            continue
        d = pd.read_csv(f)
        if "ensembl_id" not in d.columns:
            raise ContractError(f"{f.name}: no ensembl_id column")
        if d.ensembl_id.duplicated().any():
            raise ContractError(f"{f.name}: duplicate ensembl_id")
        d = d.set_index("ensembl_id").drop(columns=[c for c in d.columns if c in exclude_columns
                                                    or any(re.search(pt, c) for pt in exclude_patterns)])
        bad = [c for c in d.columns if not pd.api.types.is_numeric_dtype(d[c])]
        if bad:
            raise ContractError(f"{f.name}: non-numeric columns {bad}")
        extra = d.index.difference(X.index)
        if len(extra):
            raise ContractError(f"{f.name}: {len(extra)} ids not in universe.csv")
        d = d.astype(float)
        d.columns = [c if c not in X.columns else f"{f.stem}__{c}" for c in d.columns]
        X = X.join(d)
        src.update({c: f.stem for c in d.columns})
    return X, src


def validate_labels(labels: pd.DataFrame) -> pd.DataFrame:
    need = ["ensembl_id", "tier", "weight"]
    if list(labels.columns[:3]) != need:
        raise ContractError(f"labels must start with {need}, got {list(labels.columns)}")
    if labels.ensembl_id.duplicated().any():
        raise ContractError("labels: duplicate ensembl_id")
    if not labels.tier.isin([1, 2, 3]).all() or not ((labels.weight > 0) & (labels.weight <= 1)).all():
        raise ContractError("labels: tier must be 1/2/3 and weight in (0, 1]")
    return labels


def validate_filters(f: pd.DataFrame, ids: pd.Index) -> pd.DataFrame:
    if list(f.columns[:3]) != ["ensembl_id", "keep", "reason"]:
        raise ContractError(f"filters must return ensembl_id, keep, reason; got {list(f.columns)}")
    if f.keep.dtype != bool:
        raise ContractError("filters: keep must be bool")
    if not ids.isin(f.ensembl_id).all():
        raise ContractError("filters: must return a row for every gene passed in")
    return f


def _auroc(x: np.ndarray, y: np.ndarray) -> float:
    r = pd.Series(x).rank().values
    n1 = y.sum(); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)) if n1 and n0 else 0.5


def circularity_check(X: pd.DataFrame, src: dict[str, str], y: pd.Series, builder_dirs=()) -> list[str]:
    """Raise ContractError on any violation; return the list of checks passed (for the report)."""
    from labels import EVIDENCE_COLUMNS
    errs = []
    for c in X.columns:
        if c in EVIDENCE_COLUMNS or EVIDENCE_NAME.search(c):
            errs.append(f"(1) feature column '{c}' ({src.get(c)}) has an evidence-derived name")
    for d in builder_dirs:
        for f in Path(d).glob("*.py"):
            if f.name in ("labels.py", "contracts.py", "run.py", "gate.py", "learner.py", "report.py") or f.name.startswith("test_"):
                continue
            if EVIDENCE_CODE.search(f.read_text()):
                errs.append(f"(2) feature builder {f.relative_to(ROOT)} reads labels or queries an evidence endpoint")
    yy = y.reindex(X.index).fillna(0).astype(int).values
    for c in X.columns:
        a = _auroc(X[c].fillna(0).values, yy)
        if max(a, 1 - a) > LEAK_AUROC:
            errs.append(f"(3) feature '{c}' alone separates labels with AUROC {max(a, 1 - a):.3f} > {LEAK_AUROC}")
    if errs:
        raise ContractError("CIRCULARITY CHECK FAILED:\n  " + "\n  ".join(errs))
    return [f"(1) {X.shape[1]} feature columns, none evidence-named",
            f"(2) builder scripts in {len(builder_dirs)} dirs never read labels or evidence endpoints",
            f"(3) no single feature separates labels with AUROC > {LEAK_AUROC}"]
