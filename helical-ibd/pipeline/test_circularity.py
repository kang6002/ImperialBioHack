"""Circularity test. Run: .venv/bin/python -m pytest helical-ibd/pipeline/test_circularity.py
(or plain python). Checks the real features/ directory, plus that the check actually catches a planted leak."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from common import ROOT, load_config, p  # noqa: E402
from contracts import ContractError, circularity_check, load_features  # noqa: E402

CFG = load_config(Path(__file__).with_name("config.yaml"))


def _load():
    u = pd.read_csv(p(CFG, "features_dir") / "universe.csv")
    X, src = load_features(p(CFG, "features_dir"), u, CFG["features"]["exclude_files"],
                           CFG["features"]["exclude_columns"], CFG["features"]["embedding_variant"])   # incl. columns production leaves out
    lab = pd.read_csv(p(CFG, "outputs_dir") / "labels.csv")
    y = pd.Series(1, index=lab.ensembl_id)
    return X, src, y


def _dirs():
    return [Path(__file__).parent, Path(__file__).parent / "features_build", Path(__file__).parent / "features_build/upstream"]


def test_real_features_pass():
    X, src, y = _load()
    circularity_check(X, src, y, _dirs())


def test_planted_leak_is_caught():
    X, src, y = _load()
    X = X.copy()
    X["harmless_name"] = y.reindex(X.index).fillna(0).values + np.random.default_rng(0).normal(0, 0.01, len(X))
    src["harmless_name"] = "planted"
    try:
        circularity_check(X, src, y, _dirs())
    except ContractError as e:
        assert "(3)" in str(e)
        return
    raise AssertionError("planted label copy was not caught")


def test_evidence_name_is_caught():
    X, src, y = _load()
    X = X.copy(); X["max_clinical_stage"] = 0.0; src["max_clinical_stage"] = "planted"
    try:
        circularity_check(X, src, y, _dirs())
    except ContractError as e:
        assert "(1)" in str(e)
        return
    raise AssertionError("evidence-named column was not caught")


if __name__ == "__main__":
    for t in (test_real_features_pass, test_planted_leak_is_caught, test_evidence_name_is_caught):
        t(); print("PASS", t.__name__)
