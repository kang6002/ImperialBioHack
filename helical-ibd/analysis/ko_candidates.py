"""Assemble the A4 knockout-screen gene list.

Union of:
  data         top 400 of results/data_only_rank.csv (atlas + model only)
  literature   Ed's prior-knowledge top 100 (results/ranked_full_noatlas.csv, rank <= 100; `rank.py --no-atlas`)
  pos_control  cell-intrinsic positive controls: JAK1, STAT1, NFKB1 (read out in CD163-hi); OSMR, STAT3 (Fibroblasts).
               No secreted ligands (TNF, IL1B, OSM): deleting a ligand from its producer barely changes that cell's own
               transcriptome, so a weak score there is expected, not a failed screen.
  neg_control  150 random genes from the rest of the universe, sampled to match the candidates' JOINT expression-bin
               distribution in CD_inflamed Fibroblasts x CD_inflamed CD163-hi (expression level is the main confounder
               of knockout effects). Excludes ambient-suspect and agonist-routed genes. Seed fixed.

source = pos_control > both > literature | data; neg_control is disjoint. `in_literature` / `in_data` keep the overlap
visible (e.g. a positive control that is also a data candidate). Carry `source` and the bins into results/ko_scores.csv.

Expression bins (per label, CD_inflamed cells, from data/label_profiles.npz):
  0 = detected in < 1% of cells (a knockout would change nothing: Geneformer only sees expressed genes)
  1-5 = quintile of log CPM among universe genes detected in >= 1% of that label's CD_inflamed cells

Output: results/ko_candidates.csv
Usage: python analysis/ko_candidates.py [--res results] [--ed-ranking <path to ranked_full_noatlas.csv>]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import profiles  # noqa: E402

KO_LABELS = {"Fibroblasts": "fibroblasts", "Macrophages CD163-hi": "cd163hi"}
POS = {"JAK1": "Macrophages CD163-hi", "STAT1": "Macrophages CD163-hi", "NFKB1": "Macrophages CD163-hi",
       "OSMR": "Fibroblasts", "STAT3": "Fibroblasts"}
N_DATA, N_LIT, N_NEG, MIN_DET, SEED = 400, 100, 150, 0.01, 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default="results")
    ap.add_argument("--ed-ranking", default="results/ranked_full_noatlas.csv")
    ap.add_argument("--atlas", default="data/IBDverse_TI_atlas_300k_cells.h5ad")
    ap.add_argument("--profiles", default="data/label_profiles.npz")
    a = ap.parse_args()
    R = Path(a.res)

    prof = profiles.load(a.atlas, a.profiles)
    sym = prof["symbol"]
    cpm, det, n = profiles.agg(prof, ["CD_inflamed"])
    d = pd.read_csv(R / "data_only_rank.csv").set_index("ensembl_id")
    ed = pd.read_csv(a.ed_ranking).drop_duplicates("ensembl_id").set_index("ensembl_id")
    universe = d.index  # data_only_rank already = universe minus agonist-routed genes

    # expression bins in CD_inflamed cells of each KO label
    bins = pd.DataFrame(index=sym.index)
    for lab, k in KO_LABELS.items():
        expressed = det[lab] >= MIN_DET
        ref = np.log10(cpm.loc[universe.intersection(expressed[expressed].index), lab])
        edges = np.quantile(ref, [0.2, 0.4, 0.6, 0.8])
        b = pd.Series(0, index=sym.index)
        b[expressed] = 1 + np.searchsorted(edges, np.log10(cpm.loc[expressed, lab]), side="right")
        bins[f"bin_{k}"] = b
        bins[f"cpm_{k}"] = cpm[lab].round(2)
        bins[f"pct_expr_{k}"] = det[lab].round(4)
        bins[f"n_expr_cells_{k}"] = (det[lab] * n[lab]).round().astype(int)

    data_ids = d.index[d.data_rank <= N_DATA]
    lit_ids = ed.index[ed["rank"] <= N_LIT]
    s2e = pd.Series(sym.index, index=sym.values)
    pos_ids = pd.Index([s2e[g] for g in POS])

    C = pd.DataFrame(index=data_ids.union(lit_ids).union(pos_ids))
    C["in_data"], C["in_literature"] = C.index.isin(data_ids), C.index.isin(lit_ids)
    C["source"] = np.select([C.index.isin(pos_ids), C.in_data & C.in_literature, C.in_literature], ["pos_control", "both", "literature"], "data")
    C["ko_label"] = [POS.get(sym[g], "Fibroblasts; Macrophages CD163-hi") for g in C.index]

    # negative controls: match the candidates' joint (fibro bin, CD163-hi bin) distribution
    amb = d["ambient_suspect_labels"].fillna("")
    pool = universe.difference(C.index)
    pool = pool[~amb.reindex(pool).str.contains("Fibroblasts|CD163-hi").values]
    key = lambda ids: list(zip(bins.loc[ids, "bin_fibroblasts"], bins.loc[ids, "bin_cd163hi"]))
    cand_ids = C.index[C.source != "pos_control"]
    target = pd.Series(key(cand_ids)).value_counts()
    quota = target / target.sum() * N_NEG
    alloc = np.floor(quota).astype(int)
    alloc[(quota - alloc).sort_values(ascending=False).index[: N_NEG - alloc.sum()]] += 1
    pool_keys = pd.Series(key(pool), index=pool)
    rng = np.random.default_rng(SEED)
    neg, short = [], 0
    for kb, k in alloc.items():
        avail = pool_keys.index[pool_keys == kb]
        take = min(k, len(avail))
        short += k - take
        neg += list(rng.choice(avail, take, replace=False))
    if short:  # top up from the closest bins by total bin distance
        left = pool_keys.drop(neg)
        dist = pd.Series([min(abs(a - x) + abs(b - y) for (x, y) in alloc[alloc > 0].index) for a, b in left], index=left.index)
        extra = dist.sort_values(kind="stable").index[:short]
        neg += list(extra)
        print(f"  note: {short} negative controls taken from neighbouring bins (exact bins too small)")
    N = pd.DataFrame(index=pd.Index(neg), data={"in_data": False, "in_literature": False, "source": "neg_control",
                                               "ko_label": "Fibroblasts; Macrophages CD163-hi"})

    out = pd.concat([C, N]).rename_axis("ensembl_id")
    out.insert(0, "symbol", sym.reindex(out.index).values)
    out["data_rank"] = d["data_rank"].reindex(out.index)
    out["ed_rank"] = ed["rank"].reindex(out.index)
    out = out.join(bins)
    out["knockout_testable"] = (out.bin_fibroblasts > 0) | (out.bin_cd163hi > 0)
    order = {"pos_control": 0, "both": 1, "literature": 2, "data": 3, "neg_control": 4}
    out = out.sort_values(["source", "data_rank", "ed_rank"], key=lambda s: s.map(order) if s.name == "source" else s)
    out.to_csv(R / "ko_candidates.csv")

    print(f"wrote {R/'ko_candidates.csv'}: {len(out)} genes")
    print("genes per source:", out.source.value_counts().reindex(list(order)).to_dict())
    print("not testable (detected in <1% of CD_inflamed cells in BOTH KO labels):",
          out[~out.knockout_testable].groupby("source").size().to_dict())
    print("untestable literature/both genes:", ", ".join(out[~out.knockout_testable & out.in_literature].symbol))
    cmp = pd.DataFrame({"candidates": pd.Series(key(cand_ids)).value_counts(normalize=True),
                        "neg_controls": pd.Series(key(pd.Index(neg))).value_counts(normalize=True)}).fillna(0)
    print("bin match (fraction, candidates vs neg controls), top bins:\n", cmp.sort_values("candidates", ascending=False).head(8).round(3).to_string())


if __name__ == "__main__":
    main()
