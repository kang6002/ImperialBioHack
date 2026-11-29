"""A5 cross-talk feature (owner: Kang) -> features/crosstalk.csv. Ported from analysis/prototypes/build_features.py.

Source: OmniPath `ligrecextra` ligand-receptor pairs (curated, disease-agnostic). For each gene, from the ATLAS only:
  is_ligand, is_receptor                 member of any ligand-receptor pair (as source / target)
  lr_has_focus_partner                   1 if >= 1 L-R partner is expressed in focus cells (bucket 1); yes/no, never a count
  lr_partner_focus_logcpm                max focus-cell expression (log CPM) of its partners
  lr_partner_up_ivh                      max inflamed-vs-healthy DE z of its partners in focus labels (partner switched on)
  lr_partner_up_fib / lr_partner_up_mac  same, restricted to fibroblast / macrophage-monocyte partners (stromal-myeloid circuit)
No disease evidence is read. The bucket-2 partner rule (TKER-5) uses lr_has_focus_partner + lr_partner_up_ivh at output time.
Download: curl -o data/external/omnipath/lr.tsv "https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=yes&format=tsv"
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from common import ensure, load_config, p, symbol_to_ensembl


def build(cfg: dict) -> pd.DataFrame:
    fd = p(cfg, "features_dir")
    u = pd.read_csv(fd / "universe.csv").set_index("ensembl_id").bucket
    ex = pd.read_csv(fd / "atlas_expression.csv").set_index("ensembl_id")
    de = pd.read_csv(fd / "atlas_de.csv").set_index("ensembl_id")
    s2e = symbol_to_ensembl(cfg)
    lr = pd.read_csv(ensure(cfg, "omnipath_lr"), sep="\t")
    lr["s"] = lr.source_genesymbol.map(s2e); lr["t"] = lr.target_genesymbol.map(s2e)
    lr = lr.dropna(subset=["s", "t"]); lr = lr[lr.s != lr.t]
    U = u.index
    pairs = pd.concat([lr[["s", "t"]].rename(columns={"s": "g", "t": "q"}),
                       lr[["t", "s"]].rename(columns={"t": "g", "s": "q"})]).drop_duplicates()
    zcols = [c for c in de.columns if c.startswith("z_") and c.endswith("_ivh")]
    fib = [c for c in zcols if "_fib_" in c]; mye = [c for c in zcols if "_mac_" in c or "_mono_" in c]
    pairs["q_b1"] = (pairs.q.map(u) == 1).astype(float)
    pairs["q_cpm"] = pairs.q.map(ex.focus_logcpm_all).fillna(0)
    pairs["q_up"] = pairs.q.map(de[zcols].max(axis=1)).fillna(0)
    pairs["q_up_fib"] = pairs.q.map(de[fib].max(axis=1)).fillna(0)
    pairs["q_up_mac"] = pairs.q.map(de[mye].max(axis=1)).fillna(0)
    g = pairs.groupby("g")
    F = pd.DataFrame(index=pd.Index(U, name="ensembl_id"))
    F["is_ligand"] = U.isin(lr.s).astype(float)
    F["is_receptor"] = U.isin(lr.t).astype(float)
    # yes/no, not a count: curated partner COUNTS encode how well studied a gene is (Hannah's review, PLAN_EXPLAINED §2a)
    F["lr_has_focus_partner"] = (g.q_b1.sum().reindex(U).fillna(0) > 0).astype(float)
    F["lr_partner_focus_logcpm"] = g.q_cpm.max().reindex(U).fillna(0)
    for c, col in [("q_up", "lr_partner_up_ivh"), ("q_up_fib", "lr_partner_up_fib"), ("q_up_mac", "lr_partner_up_mac")]:
        F[col] = g[c].max().reindex(U).fillna(0).clip(lower=0)
    F.reset_index().to_csv(fd / "crosstalk.csv", index=False, float_format="%.4g")
    print(f"crosstalk.csv: {len(F)} genes, ligands {int(F.is_ligand.sum())}, receptors {int(F.is_receptor.sum())}")
    return F


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--config", default=str(Path(__file__).with_name("config.yaml")))
    build(load_config(ap.parse_args().config))
