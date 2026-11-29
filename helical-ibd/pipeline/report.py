"""S7 outputs (owner: Kang): outputs/report.md + outputs/example_target.md, generated from the run, never hand-written.

Example-target rule (BUILD_PLAN S7, written before looking at the list): the highest-ranked gene that
  (a) is NOT a training positive, (b) passes all filters, is eligible and carries no filter flag, and
  (c) has above-median (over the top N) contribution from BOTH atlas-derived features (atlas_*, crosstalk) AND Geneformer features.
Fallback (TKER-6): if none qualifies, the highest-ranked non-training eligible gene, and the report says which evidence it rests on.
Contribution of a feature block for a gene = sum over its columns of (standardised coefficient x standardised value), from the
production model's mean coefficients; Geneformer similarity is recomputed against all training positives for this explanation only.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

ATLAS = ("atlas_", "crosstalk")
GF = ("geneformer_",)


def block_of(src_stem: str) -> str:
    if src_stem.startswith(GF):
        return "geneformer"
    if src_stem.startswith(ATLAS):
        return "atlas"
    return "protein_class" if src_stem == "protein_class" else "other"


def contributions(X: pd.DataFrame, src: dict, coef: pd.Series, extra: pd.DataFrame | None = None) -> pd.DataFrame:
    Z = X.copy()
    if extra is not None:
        Z = Z.join(extra)
    Z = Z[[c for c in coef.index if c in Z.columns]].fillna(0)
    Z = (Z - Z.mean()) / Z.std().replace(0, 1)
    contrib = Z * coef.reindex(Z.columns).values
    blocks = pd.Series({c: block_of(src.get(c, "geneformer_gene_embedding")) for c in Z.columns})
    return contrib.T.groupby(blocks).sum().T, contrib


def pick_example(R: pd.DataFrame, blocks: pd.DataFrame, N: int) -> tuple[str, str]:
    top = R[R.in_top] if "in_top" in R else R[R.eligible].head(N)
    b = blocks.reindex(top.index)
    med = b.median()
    unflagged = (top.flag.fillna("") == "") if "flag" in top else pd.Series(True, index=top.index)
    cand = top[(top.known_target == 0) & unflagged & (b["atlas"] > med["atlas"]) & (b["geneformer"] > med["geneformer"])]
    if len(cand):
        return cand.index[0], "rule (non-training, eligible, above-median atlas AND Geneformer contribution)"
    nt = top[(top.known_target == 0) & unflagged]
    return nt.index[0], "fallback TKER-6 (no gene met both above-median conditions; highest-ranked non-training gene)"


def write(cfg, od, R, X, src, coef, emb_sim, gate_md, N, labels_detail):
    blocks, contrib = contributions(X.reindex(R.index), src, coef, emb_sim)
    gid, why = pick_example(R, blocks, N)
    top = R[R.in_top] if "in_top" in R else R[R.eligible].head(N)
    g = R.loc[gid]
    c = contrib.loc[gid].sort_values(key=abs, ascending=False).head(12)
    feat = X.reindex([gid]).T.iloc[:, 0]
    pct = X.reindex(R.index[R.bucket == 1]).rank(pct=True).reindex([gid]).T.iloc[:, 0]
    lines = [f"# Example target (auto-selected): {g.symbol}\n",
             f"- **Selection:** {why}.",
             f"- **Rank** {int(top.index.get_loc(gid)) + 1} of the top {N}; score {g.score:.3f} "
             f"(sd over seeds {g.score_sd:.3f}); bucket {int(g.bucket)}; not a training label.",
             f"- **Block contributions** (standardised coef × value): " +
             ", ".join(f"{k} {v:+.2f}" for k, v in blocks.loc[gid].sort_values(ascending=False).items()),
             "\n| top contributing feature | value | percentile in bucket 1 | contribution |", "|---|---|---|---|"]
    for f_, v in c.items():
        val = feat.get(f_, np.nan); pc = pct.get(f_, np.nan)
        lines.append(f"| {f_} | {val:.3g} | {pc:.2f} | {v:+.3f} |" if pd.notna(val) else f"| {f_} (in-fold similarity) | | | {v:+.3f} |")
    lines.append("\n*Humans only check that this is presentable; they do not choose it (J1, J6).*")
    (od / "example_target.md").write_text("\n".join(lines) + "\n")
    top = R[R.in_top] if "in_top" in R else R[R.eligible].head(N)
    ship = cfg["output"].get("ship_scores", "oof"); cap = cfg["output"].get("module_cap")
    from run import class_mix
    mix = class_mix(cfg, top.index)
    L = [f"# Run report: {cfg['disease']['name']}, {cfg['atlas']['name']}\n",
         f"- Ranked list: `top_{N}.csv`; full ranking with scores, buckets, filters: `ranking_full.csv`.",
         f"- Top {N}: **{int(top.known_target.sum())} programmatic known targets**{' (scored out of fold)' if ship == 'oof' else ''}, "
         f"{int((top.known_target == 0).sum())} novel (non-label) genes. By universe bucket: " +
         ", ".join(f"bucket {int(k)}: {v}" for k, v in top.bucket.value_counts().sort_index().items()) + ".",
         f"- Class mix of the top {N} (reporting only; protein class and ligand/receptor flags are not features of the score): " +
         ", ".join(f"{k} {v}" for k, v in list(mix.items())[:9]) + f", no PANTHER class {mix['no PANTHER class']}.",
         f"- Filters: {int((~R.keep).sum())} genes removed; reasons: " +
         (", ".join(f"{k} ({v})" for k, v in R.loc[~R.keep, 'filter_reason'].value_counts().items()) or "none") + ".",
         "- Ranking score: " + ("out of fold (every gene is scored by a model that never saw its gene family)." if ship == "oof" else
                                "one final model fit on all labels; validation is out of fold (gate below) and each gene's out-of-fold "
                                "score is kept in `ranking_full.csv` (`oof_score`). Known targets in this list were seen in training.") ,
         "- Module cap: " + ("none." if cap is None else f"at most {cap} genes per Geneformer-embedding module; "
                             f"{int(R.cap_skipped.sum())} higher-scoring genes were skipped by this rule (`cap_skipped` in `ranking_full.csv`).") ,
         f"- Example target: **{g.symbol}** (`example_target.md`).",
         "\n## Feature-block weight in the production model (sum |standardised coef|)\n",
         "| block | Σ|coef| |", "|---|---|"]
    bw = coef.abs().groupby(pd.Series({c: block_of(src.get(c, 'geneformer_gene_embedding')) for c in coef.index})).sum()
    L += [f"| {k} | {v:.2f} |" for k, v in bw.sort_values(ascending=False).items()]
    flag = top.flag.fillna("") if "flag" in top else pd.Series("", index=top.index)
    L += [f"\n## Top {N}\n", "| rank | gene | score | known target (tier) | bucket | flag |", "|---|---|---|---|---|---|"]
    for i, (e, r) in enumerate(top.iterrows(), 1):
        L.append(f"| {i} | {r.symbol} | {r.score:.3f} | {'tier ' + str(int(r.tier)) if r.known_target else ''} | {int(r.bucket)} | {flag[e]} |")
    L += [f"\n## Filter flags in the top {N} (kept at their rank; never the example target)\n"]
    L += [f"- {k}: {', '.join(v)}" for k, v in top.symbol[flag != ""].groupby(flag[flag != ""]).apply(list).items()] or ["- none"]
    rem = R[~R.keep & (R.score >= top.score.min())]
    L += [f"\n## Genes removed by a filter that would otherwise be in the top {N}\n"]
    L += [f"- {k}: {', '.join(v)}" for k, v in rem.symbol.groupby(rem.filter_reason).apply(list).items()] or ["- none"]
    audit = od / "filter_audit.csv"
    if audit.exists():
        A = pd.read_csv(audit).fillna("")
        L += ["\n## Filter audit (`filter_audit.csv`): known targets hit by each rule\n", "| " + " | ".join(A.columns) + " |", "|" + "---|" * A.shape[1]]
        L += ["| " + " | ".join(str(v) for v in row) + " |" for row in A.values]
    if gate_md.exists():
        L += ["\n---\n", gate_md.read_text()]
    (od / "report.md").write_text("\n".join(L) + "\n")
    return g.symbol
