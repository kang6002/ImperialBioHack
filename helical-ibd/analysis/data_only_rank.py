"""Data-only gene ranking: atlas + Helical model evidence ONLY.

Deliberately reads NO priors.csv / ranked_full*.csv and uses NO genetics, clinical, druggability or literature evidence,
so the list is independent of Ed's prior-knowledge ranking.

Inputs (results/):
  de/de_<label>_inflamed_vs_healthy.csv, de/de_<label>_uninflamed_vs_healthy.csv  (4 primary labels, analysis/de.py)
  axis_scores_sct.csv     (analysis/axis.py; ITGA4+ excluded from its score)
  abundance.csv           (expansion per focus label; analysis/abundance_markers.py)
  markers.csv             (annotation only: is the gene a top-100 focus marker of its state-marker label)
  + data/label_profiles.npz (per-label CPM / detection for all 57 labels; analysis/profiles.py)

Universe: genes detected in >= 5% of cells of at least one focus label (WORKFLOW Step 1, minus the 2B add-ons, which would
be prior knowledge), after the technical filter from de.py (MT-, RPL/RPS, dissociation/stress, sex genes).

Ambient-suspect (per focus label): pooled CD_inflamed CPM of an ambient-source lineage (Enterocyte, Secretory, Stem cell,
Plasma B cell, the dominant sources of ambient RNA in gut biopsies) > 10x the label's own CD_inflamed CPM.
An ambient-suspect gene contributes nothing from that label (DE or axis). Immune lineages are not used as sources,
because many inflammation genes really are shared across immune and stromal cells.

Components (per gene, keyed on ensembl_id):
  de_score            per primary label: up-regulated genes gated on padj < 0.05, percentile of log2FC WITHIN the label
                      (so CD163-hi, the best-powered label, can't dominate), x 0.9, + 0.1 if `replicated` AND padj < 0.05.
                      Tested-but-not-up = 0; not tested in a label = missing (CD163-lo tested only ~3k genes).
                      Max over labels.
  axis_score          axis_scores_sct.csv `score` (0 if ambient-suspect in its best label; missing if not tested).
  state_marker_score  per expanding label (abundance.csv: padj_bh < 0.05, log2 expansion > 0):
                      specificity vs all 57 labels x log2 fold-expansion. specificity = 2 * (CPM_L / (CPM_L + CPM_max_other)) - 0.5*2,
                      i.e. 0 when the gene is no higher than the next label, 1 when exclusive; requires detection >= 10% in L.
                      "Other" excludes the other expanding labels: a gene marking several expanding states still marks expansion.
                      Max over labels.
Combine: each component rank-normalised to (0, 1] among genes with a positive value (0 / missing -> 0), equal-weight sum.

Direction: only up-regulation scores. Genes strongly DOWN (padj < 0.05, log2FC <= -1 in a primary label, not ambient)
with no up-regulation anywhere go to results/agonist_ideas.csv and are excluded from the main ranking.

Outputs: results/data_only_rank.csv (every universe gene except agonist-routed ones), results/agonist_ideas.csv
Usage: python analysis/data_only_rank.py [--res results] [--atlas data/IBDverse_TI_atlas_300k_cells.h5ad]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import profiles  # noqa: E402
from de import excluded  # noqa: E402

PRIMARY = ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+"]
FOCUS = PRIMARY + ["Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+"]
AMBIENT_SOURCES = ["Enterocyte", "Secretory", "Stem cell", "Plasma B cell"]
AMBIENT_RATIO, UNIVERSE_PCT, MARKER_MIN_PCT = 10.0, 0.05, 0.10
ALPHA, DOWN_LFC, REP_BONUS = 0.05, -1.0, 0.1


def slug(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def rank01(s: pd.Series) -> pd.Series:
    """Rank-normalise positive values to (0, 1]; zero / missing -> 0."""
    out = pd.Series(0.0, index=s.index)
    pos = s > 0
    out[pos] = s[pos].rank(method="average") / pos.sum()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default="results")
    ap.add_argument("--atlas", default="data/IBDverse_TI_atlas_300k_cells.h5ad")
    ap.add_argument("--profiles", default="data/label_profiles.npz")
    a = ap.parse_args()
    R = Path(a.res)

    prof = profiles.load(a.atlas, a.profiles)
    sym = prof["symbol"]
    cpm_all, pct_all, _ = profiles.agg(prof)
    cpm_inf, _, _ = profiles.agg(prof, ["CD_inflamed"])
    cat = prof["category"]

    # ---------------- universe + technical filter
    tech = sym.map(excluded).astype(bool)
    universe = pct_all[FOCUS].max(axis=1) >= UNIVERSE_PCT
    U = sym.index[universe & ~tech]
    print(f"universe: {universe.sum()} genes detected in >=5% of a focus label; {int((universe & tech).sum())} technical "
          f"removed -> {len(U)}")

    # ---------------- ambient-suspect per focus label
    # pooled CPM per source lineage (all its labels' CD_inflamed cells together) approximates the ambient soup; a max over
    # individual sub-labels would flag genes that are merely high in one niche subtype (e.g. proliferating stem cells)
    cols = prof["sums"].columns
    src_cpm = {}
    for c in AMBIENT_SOURCES:
        sel = cols[(cols.get_level_values("condition") == "CD_inflamed")
                   & cols.get_level_values("label").map(lambda l: cat.get(l) == c)]
        src_cpm[c] = prof["sums"][sel].sum(axis=1) / prof["lib"][sel].sum() * 1e6
    src_max = pd.DataFrame(src_cpm).max(axis=1)
    ambient = pd.DataFrame({l: src_max > AMBIENT_RATIO * (cpm_inf[l] + 0.1) for l in FOCUS})
    print("ambient-suspect genes in universe, per primary label: "
          + ", ".join(f"{l} {int(ambient.loc[U, l].sum())}" for l in PRIMARY))

    # ---------------- 1. de_score
    per_label, rep_any, graded_any, down = {}, pd.Series(False, index=U), pd.Series(False, index=U), []
    for lab in PRIMARY:
        d = pd.read_csv(R / "de" / f"de_{slug(lab)}_inflamed_vs_healthy.csv").set_index("ensembl_id")
        u = pd.read_csv(R / "de" / f"de_{slug(lab)}_uninflamed_vs_healthy.csv").set_index("ensembl_id")
        d = d[d.index.isin(U) & ~ambient.reindex(d.index)[lab].fillna(False).values]
        up = (d.padj < ALPHA) & (d.log2FC > 0)
        s = pd.Series(0.0, index=d.index)  # tested -> 0 unless up
        pctl = d.loc[up, "log2FC"].rank(pct=True)
        rep = up & d.replicated.fillna(False).astype(bool)
        s[up] = 0.9 * pctl + REP_BONUS * rep[up].astype(float)
        per_label[lab] = s
        rep_any.loc[rep[rep].index] = True
        uu = u.reindex(d.index)
        graded = up & (uu.padj < ALPHA) & (uu.log2FC > 0) & (d.log2FC > uu.log2FC)
        graded_any.loc[graded[graded].index] = True
        dn = d[(d.padj < ALPHA) & (d.log2FC <= DOWN_LFC)]
        down.append(pd.DataFrame({"ensembl_id": dn.index, "label": lab, "log2FC": dn.log2FC.values,
                                  "padj": dn.padj.values, "replicated": dn.replicated.values}))
        print(f"  DE {lab:<22} tested {len(d):>5}, up (padj<0.05) {int(up.sum()):>5}, of which replicated {int(rep.sum())}, "
              f"graded {int(graded.sum())}")
    DE = pd.DataFrame(per_label).reindex(U)  # NaN = not tested in that label
    de_score = DE.max(axis=1, skipna=True)  # NaN only if untested everywhere
    de_best = DE.fillna(-1).idxmax(axis=1).where(de_score > 0)

    # ---------------- 2. axis_score
    ax = pd.read_csv(R / "axis_scores_sct.csv").set_index("ensembl_id")
    ax = ax[~ax.index.duplicated()].reindex(U)
    amb_ax = pd.Series([bool(ambient.at[g, l]) if isinstance(l, str) else False for g, l in zip(ax.index, ax.best_label)],
                       index=ax.index)
    axis_score = ax["score"].where(~amb_ax, 0.0)
    axis_best = ax["best_label"].where(axis_score > 0)

    # ---------------- 3. state_marker_score
    ab = pd.read_csv(R / "abundance.csv").set_index("label")
    expanding = ab[(ab.padj_bh < ALPHA) & (ab.log2_ratio_mean_inflamed_vs_healthy > 0)]
    print("expanding labels (log2 expansion): " + ", ".join(f"{l} {v:.2f}" for l, v in
                                                          expanding.log2_ratio_mean_inflamed_vs_healthy.items()))
    sm = {}
    for lab, e in expanding.log2_ratio_mean_inflamed_vs_healthy.items():
        others = [c for c in cpm_all.columns if c != lab and c not in expanding.index]
        cl, co = cpm_all.loc[U, lab], cpm_all.loc[U, others].max(axis=1)
        spec = (2 * cl / (cl + co + 1e-9) - 1).clip(lower=0)  # 0 if not above the next label, 1 if exclusive
        spec[pct_all.loc[U, lab] < MARKER_MIN_PCT] = 0
        sm[lab] = spec * e
    SM = pd.DataFrame(sm)
    state_marker_score = SM.max(axis=1)
    sm_best = SM.idxmax(axis=1).where(state_marker_score > 0)
    mk = pd.read_csv(R / "markers.csv")
    s2e = pd.Series(sym.index, index=sym.values)
    mk_pairs = set(zip(mk.gene.map(s2e), mk.label))

    # ---------------- direction: agonist ideas
    D = pd.concat(down)
    D = D[D.ensembl_id.isin(U)]
    agon_ids = sorted(set(D.ensembl_id) - set(de_score[de_score > 0].index))
    ag = (D[D.ensembl_id.isin(agon_ids)].sort_values("log2FC").groupby("ensembl_id")
          .agg(symbol=("ensembl_id", lambda x: sym[x.iloc[0]]), most_down_label=("label", "first"),
               log2FC=("log2FC", "first"), padj=("padj", "first"), n_labels_down=("label", "nunique"),
               labels_down=("label", lambda x: "; ".join(sorted(set(x))))).sort_values("log2FC"))
    ag.reset_index().to_csv(R / "agonist_ideas.csv", index=False)

    # ---------------- combine
    T = pd.DataFrame(index=U)
    T["symbol"] = sym.reindex(U)
    T["de_score"], T["axis_score"], T["state_marker_score"] = de_score, axis_score, state_marker_score
    T["de_rank01"], T["axis_rank01"], T["state_marker_rank01"] = (rank01(T.de_score.fillna(0)), rank01(T.axis_score.fillna(0)),
                                                                 rank01(T.state_marker_score.fillna(0)))
    T["combined_score"] = T[["de_rank01", "axis_rank01", "state_marker_rank01"]].sum(axis=1)
    T["n_components"] = (T[["de_rank01", "axis_rank01", "state_marker_rank01"]] > 0).sum(axis=1)
    contrib = T[["de_rank01", "axis_rank01", "state_marker_rank01"]]
    best_comp = contrib.idxmax(axis=1)
    T["best_label"] = np.select([best_comp.eq("de_rank01"), best_comp.eq("axis_rank01")],
                                [de_best.reindex(U), axis_best.reindex(U)], sm_best.reindex(U))
    T.loc[T.combined_score == 0, "best_label"] = np.nan
    T["replicated_flag"], T["graded_flag"] = rep_any.reindex(U), graded_any.reindex(U)
    T["de_best_label"], T["axis_best_label"], T["state_marker_label"] = de_best, axis_best, sm_best
    T["is_focus_marker"] = [(g, l) in mk_pairs for g, l in zip(T.index, T.state_marker_label)]
    T["de_tested_labels"] = DE.notna().sum(axis=1)
    T["ambient_suspect_labels"] = ambient.loc[U, PRIMARY].apply(lambda r: "; ".join(r.index[r]), axis=1)
    T = T.drop(index=agon_ids, errors="ignore")
    T = T.sort_values(["combined_score", "n_components", "de_score"], ascending=False, na_position="last")
    T.insert(1, "data_rank", np.arange(1, len(T) + 1))
    cols = ["symbol", "data_rank", "combined_score", "de_score", "axis_score", "state_marker_score", "best_label",
            "replicated_flag", "graded_flag", "n_components", "de_best_label", "axis_best_label", "state_marker_label",
            "is_focus_marker", "de_tested_labels", "ambient_suspect_labels"]
    T[cols].rename_axis("ensembl_id").to_csv(R / "data_only_rank.csv")

    print(f"\nwrote {R/'data_only_rank.csv'}: {len(T)} genes ranked ({len(agon_ids)} agonist-routed genes excluded); "
          f"wrote {R/'agonist_ideas.csv'}: {len(ag)} genes")
    print("genes by number of supporting components:",
          {k: int(v) for k, v in T.n_components.value_counts().sort_index().items()})
    print("top-100 by number of components:", {k: int(v) for k, v in T.head(100).n_components.value_counts().sort_index().items()})
    print("top-100 best_label:", T.head(100).best_label.value_counts().to_dict())
    print("\nTop 40:")
    print(T.head(40)[["symbol", "combined_score", "de_score", "axis_score", "state_marker_score", "best_label",
                      "replicated_flag", "graded_flag"]].round(2).to_string())


if __name__ == "__main__":
    main()
