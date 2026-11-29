"""S6 gate report (BUILD_PLAN §4; owner Kang) -> outputs/gate_report.md + outputs/gate_results.csv.

Every setting is scored the same way: out-of-fold, PANTHER-family-grouped StratifiedGroupKFold, PU-bagged L2 logistic regression,
`gate.seeds` seeds (each seed = new folds + new bags). Pool = bucket-1 genes. Metrics: recall@100 of held-out programmatic labels,
importance-weighted recall (approved 3x, ph3 2x, ph2 1x; J5), AUPRC; mean and 95% interval over seeds.
Optional label sets are always EVALUATED on the plan's programmatic CD+IBD labels only (TKER-3).

  python helical-ibd/pipeline/gate.py [--seeds 20] [--quick]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from common import ROOT, ensembl_to_symbol, hgnc_table, load_config, p  # noqa: E402
from contracts import circularity_check  # noqa: E402
import learner  # noqa: E402
from run import load_inputs, score  # noqa: E402

GF_FILES = ("geneformer_axis", "geneformer_gene_embedding", "geneformer_oe", "geneformer_context_shift")


def is_gf(stem: str) -> bool:
    return stem.startswith(GF_FILES)


def de_summary_cols(X, src):
    return [c for c in X.columns if src.get(c) == "atlas_de" and not (c.startswith("de_max") or c == "de_n_rep"
                                                                       or c.startswith("tested_"))]


def run_setting(cfg, name, X, emb, bucket, lab_train, lab_eval, seeds, n_bags, C=None, weighting=None):
    c0 = cfg["learner"]["C"]
    if C is not None:
        cfg["learner"]["C"] = C
    S, Cf, _, _ = score(cfg, X, emb, bucket, lab_train, seeds, n_bags=n_bags, weighting=weighting)
    cfg["learner"]["C"] = c0
    pool = S.index[bucket.reindex(S.index) == 1]
    y = pd.Series(1, index=lab_eval.ensembl_id)
    tier = lab_eval.set_index("ensembl_id").tier
    per = [learner.metrics(S.iloc[:, i], y, tier, pool) for i in range(S.shape[1])]
    row = {"setting": name, "n_features": X.shape[1] + (2 if emb is not None else 0)}
    for k in ("recall_at_k", "imp_recall_at_k", "auprc", "hits_at_k"):
        v = np.array([m[k] for m in per])
        row[k] = v.mean(); row[k + "_lo"] = np.percentile(v, 2.5); row[k + "_hi"] = np.percentile(v, 97.5)
    row["n_pos"] = per[0]["n_pos"]
    return row, S.mean(axis=1)


def fixed_rank_row(name, s, bucket, lab_eval):
    pool = bucket.index[bucket == 1]
    m = learner.metrics(s, pd.Series(1, index=lab_eval.ensembl_id), lab_eval.set_index("ensembl_id").tier, pool)
    return {"setting": name, "n_features": 1, **{k: m[k] for k in ("recall_at_k", "imp_recall_at_k", "auprc", "hits_at_k")},
            **{k + s_: m[k] for k in ("recall_at_k", "imp_recall_at_k", "auprc", "hits_at_k") for s_ in ("_lo", "_hi")},
            "n_pos": m["n_pos"]}


def oe_reranker(cfg, prod_score: pd.Series, lab: pd.DataFrame, groups: pd.Series, seeds) -> list[str]:
    """FM-2 test (Kang/Hannah agreement): inside the SCREENED genes only, does adding Geneformer overexpression shifts to the
    production out-of-fold score improve held-out recovery of known targets? Family-grouped CV, L2 logistic stacker."""
    f = p(cfg, "features_dir") / "geneformer_oe.csv"
    if not f.exists():
        return ["- `geneformer_oe.csv` not yet in `features/`: FM-2 re-ranker test pending."]
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import average_precision_score, roc_auc_score
    from sklearn.model_selection import StratifiedGroupKFold
    oe = pd.read_csv(f).set_index("ensembl_id")
    oe = oe[oe.get("screened", 1) == 1]
    cols = [c for c in oe.columns if c.startswith("oe_z_")] or [c for c in oe.columns if c.startswith("oe_shift_")]
    ids = oe.index.intersection(prod_score.index)
    y = pd.Series(ids.isin(lab.ensembl_id).astype(int), index=ids)
    base = prod_score.reindex(ids)
    Xo = oe.loc[ids, cols].fillna(0)
    out = [f"- Screened genes: {len(ids)} ({int(y.sum())} known targets). OE columns: {', '.join(cols)}."]
    for c in cols:
        a = roc_auc_score(y, Xo[c]) if 0 < y.sum() < len(y) else float("nan")
        out.append(f"  - OE alone `{c}`: AUROC known vs other screened genes {a:.3f}")
    ap_b, ap_s = [], []
    for sd in seeds:
        skf = StratifiedGroupKFold(5, shuffle=True, random_state=sd)
        stack = pd.Series(0.0, index=ids)
        Z = np.column_stack([base.rank(pct=True).values, Xo.values])
        for tr, te in skf.split(Z, y.values, groups.reindex(ids).values):
            m = LogisticRegression(C=0.1, max_iter=2000, class_weight="balanced").fit(Z[tr], y.values[tr])
            stack.iloc[te] = m.predict_proba(Z[te])[:, 1]
        ap_b.append(average_precision_score(y, base)); ap_s.append(average_precision_score(y, stack))
    out.append(f"- AUPRC within the screened set: production score alone {np.mean(ap_b):.3f} vs + OE {np.mean(ap_s):.3f} "
               f"[{np.percentile(ap_s, 2.5):.3f}, {np.percentile(ap_s, 97.5):.3f}] (stacker, family-grouped 5-fold, {len(seeds)} seeds).")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(Path(__file__).with_name("config.yaml")))
    ap.add_argument("--seeds", type=int)
    ap.add_argument("--quick", action="store_true", help="core settings only")
    a = ap.parse_args()
    cfg = load_config(a.config); t0 = time.time()
    cfg["output"]["scored_buckets"] = [1]            # the gate evaluates within bucket 1 (where labels are trainable)
    G = cfg["gate"]; seeds = list(range(a.seeds or G["seeds"])); nb = G["n_bags"]
    od = p(cfg, "outputs_dir")
    variants = {}
    prod_patterns = cfg["features"].get("exclude_column_patterns", [])
    cfg["features"]["exclude_column_patterns"] = []          # load everything; production column set is rebuilt below
    for v in ("pca16", "pca64"):
        cfg["features"]["embedding_variant"] = v
        variants[v] = load_inputs(cfg)
    bucket, lab, X, src, emb16 = variants["pca16"]
    emb64 = variants["pca64"][4]
    circularity_check(X, src, pd.Series(1, index=lab.ensembl_id), [Path(__file__).parent, Path(__file__).parent / "features_build"])
    from labels import get_known_targets
    lc = cfg["labels"]
    def alt(**kw):
        a = dict(disease_ids=cfg["disease"]["label_disease_ids"], cache=p(cfg, "cache_dir"), min_stage=lc["min_stage"],
                 max_targets_per_drug=lc["max_targets_per_drug"], weights=lc["weights"], min_trials=lc.get("min_trials", 1),
                 min_disease_area_share=lc.get("min_disease_area_share", 0.3),
                 exclude_common_essential=lc.get("exclude_common_essential", True))
        a.update(kw); return get_known_targets(**a)[0]
    lab_uc = alt(disease_ids=cfg["disease"]["label_disease_ids"] + ["MONDO_0005101"])
    alt_labels = {"labels v0 (no intent/essential rules)": alt(min_disease_area_share=0.0, exclude_common_essential=False),
                  "labels: keep common-essential targets": alt(exclude_common_essential=False),
                  "labels: disease-area share >= 0.2": alt(min_disease_area_share=0.2),
                  "labels: disease-area share >= 0.4": alt(min_disease_area_share=0.4),
                  "labels: >= 2 phase-2 trials (or approved)": alt(min_trials=2),
                  "labels: <= 4 targets per drug": alt(max_targets_per_drug=4)}
    files = sorted(set(src[c] for c in X.columns))
    cols = lambda keep: [c for c in X.columns if keep(src[c])]
    de_full = de_summary_cols(X, src)
    rows, scores = [], {}

    def add(name, Xs, emb=None, **kw):
        r, s = run_setting(cfg, name, Xs, emb, bucket, kw.pop("lab_train", lab), lab, seeds, nb, **kw)
        rows.append(r); scores[name] = s
        print(f"{name:55s} recall@100 {r['recall_at_k']:.3f} [{r['recall_at_k_lo']:.3f},{r['recall_at_k_hi']:.3f}] "
              f"imp {r['imp_recall_at_k']:.3f} auprc {r['auprc']:.3f}  ({time.time() - t0:.0f}s)", flush=True)

    # --- baselines
    pool = bucket.index[bucket == 1]
    rows.append({"setting": "random (expected)", "n_features": 0, "recall_at_k": 100 / len(pool), "imp_recall_at_k": 100 / len(pool),
                 "auprc": len(set(lab.ensembl_id) & set(pool)) / len(pool), "hits_at_k": 100 / len(pool) * len(set(lab.ensembl_id) & set(pool)),
                 "n_pos": len(set(lab.ensembl_id) & set(pool))})
    rows.append(fixed_rank_row("DE baseline: max focus inflamed-vs-healthy Wald z", X.de_max_z_ivh, bucket, lab))
    deb = ROOT / "helical-ibd/results/prototype/top100_de_baseline.csv"
    if deb.exists():
        b = pd.read_csv(deb); s = pd.Series(0.0, index=pool); s[s.index.isin(b.ensembl_id)] = 1 + 1 / b.set_index("ensembl_id")["rank"].reindex(s.index).fillna(1e9)
        rows.append(fixed_rank_row("DE baseline: pooled focus DESeq2 top 100 (leaderboard-style)", s, bucket, lab))
    # --- core ladder
    C_prod = cfg["learner"]["C"]; cfg["learner"]["C"] = 0.01   # ladder: fixed C (speed); production rows: nested
    atlas = cols(lambda f: f.startswith("atlas_"))
    atlas_sum = [c for c in atlas if c not in de_full]
    add("atlas only (expression + DE)", X[atlas])
    add("atlas only, DE summary columns", X[atlas_sum])
    add("atlas + A1 protein class", X[atlas + cols(lambda f: f == "protein_class")])
    add("atlas + A1 + A5 cross-talk", X[atlas + cols(lambda f: f in ("protein_class", "crosstalk"))])
    nongf = cols(lambda f: not is_gf(f))
    add("NO GENEFORMER: atlas + A1 + A5", X[nongf])   # same as above unless more non-GF files exist
    add("+ Geneformer axis", X[nongf + cols(lambda f: f == "geneformer_axis")])
    import re as _re
    prod = [c for c in X.columns if not any(_re.search(pt, c) for pt in prod_patterns)]
    cfg["learner"]["C"] = C_prod
    add("PRODUCTION (config): DE summaries + A1 + A5 + axis + A2 pca16 sim, nested C", X[prod], emb16)
    add("PRODUCTION minus ALL Geneformer (axis, A2), nested C", X[[c for c in prod if not is_gf(src[c])]])
    for C in (0.01, 0.003):
        add(f"PRODUCTION, fixed C={C} (instead of nested)", X[prod], emb16, C=C)
    add("PRODUCTION, equal label weights", X[prod], emb16, weighting="equal")
    add("PRODUCTION, labels + UC (eval on CD+IBD only)", X[prod], emb16, lab_train=lab_uc)
    for nm, L_ in alt_labels.items():
        add(f"PRODUCTION, train on {nm} (eval on production labels)", X[prod], emb16, lab_train=L_)
    cfg["learner"]["C"] = 0.01   # exploratory/ablation settings below use a fixed C (speed); production uses nested C
    full = list(X.columns)
    add("FULL: + axis + A2 pca16 (in-fold similarity)", X[full], emb16)
    if not a.quick:
        add("FULL with A2 pca64 (in-fold similarity)", X[full], emb64)
        add("FULL with A2 pca16 raw PCs + similarity", X[full].join(emb16), emb16)
        add("FULL with A2 pca64 raw PCs + similarity", X[full].join(emb64), emb64)
        add("FULL, DE summary columns only", X[[c for c in full if c not in de_full]], emb16)
        add("Geneformer ONLY (axis + A2 pca16 sim + raw)", X[cols(is_gf)].join(emb16), emb16)
        add("A1 only (no atlas, no Geneformer)", X[cols(lambda f: f == "protein_class")])
        for f in files:
            add(f"FULL minus {f}", X[[c for c in full if src[c] != f]], emb16)
        add("FULL minus A2 similarity", X[full])
        for C in (0.3, 0.05):
            add(f"FULL, C={C}", X[full], emb16, C=C)

    R = pd.DataFrame(rows)
    R.to_csv(od / "gate_results.csv", index=False)
    from common import hgnc_table as _h, panther_table as _p
    groups = learner.family_groups(bucket.index, _p(cfg), _h(cfg))
    oe_lines = oe_reranker(cfg, scores["PRODUCTION (config): DE summaries + A1 + A5 + axis + A2 pca16 sim, nested C"], lab, groups, seeds)
    write_report(cfg, R, scores, bucket, lab, X, src, emb16, seeds, nb, t0, oe_lines)


def write_report(cfg, R, scores, bucket, lab, X, src, emb16, seeds, nb, t0, oe_lines=()):
    od = p(cfg, "outputs_dir")
    e2s = ensembl_to_symbol(cfg)
    pool = bucket.index[bucket == 1]
    n_lab = len(lab); n_tr = int(lab.ensembl_id.isin(pool).sum())
    L = [f"# Gate report (S6): what ships is decided here\n",
         f"*Generated by `pipeline/gate.py` ({time.strftime('%Y-%m-%d %H:%M')}, {time.time() - t0:.0f}s). All numbers out of fold, "
         f"PANTHER-family-grouped {cfg['learner']['n_folds']}-fold CV, PU-bagged L2 logistic regression ({nb} bags), "
         f"{len(seeds)} seeds; [2.5%, 97.5%] over seeds. Pool = {len(pool):,} bucket-1 genes.*\n",
         f"**Labels:** {n_lab} programmatic known targets (OT `drugAndClinicalCandidates`, CD + IBD; phase ≥2, ≤3 targets per drug, "
         f"non-agonist); **{n_tr} trainable (bucket 1) → coverage ceiling {n_tr / n_lab:.2f}.** Random recall@100 = {100 / len(pool):.4f}.\n",
         "| Setting | # features | recall@100 [95%] | importance-weighted recall@100 | AUPRC | hits/positives |",
         "|---|---|---|---|---|---|"]
    for _, r in R.iterrows():
        ci = f" [{r.recall_at_k_lo:.3f}, {r.recall_at_k_hi:.3f}]" if pd.notna(r.get("recall_at_k_lo")) else ""
        L.append(f"| {r.setting} | {int(r.n_features)} | {r.recall_at_k:.3f}{ci} | {r.imp_recall_at_k:.3f} | {r.auprc:.3f} | "
                 f"{r.hits_at_k:.1f}/{int(r.n_pos)} |")
    # model-use ablation
    def g(n):
        x = R[R.setting == n]
        return x.iloc[0] if len(x) else None
    full, nogf = g("PRODUCTION (config): DE summaries + A1 + A5 + axis + A2 pca16 sim, nested C"), g("PRODUCTION minus ALL Geneformer (axis, A2), nested C")
    de = g("DE baseline: max focus inflamed-vs-healthy Wald z")
    L += ["\n## Model-use ablation (with vs without all Geneformer features), reported whatever it shows\n"]
    if full is not None and nogf is not None:
        L.append(f"- With Geneformer: recall@100 {full.recall_at_k:.3f} [{full.recall_at_k_lo:.3f}, {full.recall_at_k_hi:.3f}], "
                 f"importance-weighted {full.imp_recall_at_k:.3f}, AUPRC {full.auprc:.3f}.")
        L.append(f"- Without: recall@100 {nogf.recall_at_k:.3f} [{nogf.recall_at_k_lo:.3f}, {nogf.recall_at_k_hi:.3f}], "
                 f"importance-weighted {nogf.imp_recall_at_k:.3f}, AUPRC {nogf.auprc:.3f}.")
        L.append(f"- Δ recall@100 = {full.recall_at_k - nogf.recall_at_k:+.3f}; Δ AUPRC = {full.auprc - nogf.auprc:+.3f}. "
                 "FM-2 (overexpression) is not yet in `features/`; this ablation is rerun when `geneformer_oe.csv` lands.")
    L += ["\n### FM-2 overexpression (Geneformer reads our cells): re-ranker test inside the screened set\n", *oe_lines]
    # controls
    hg = hgnc_table(cfg).set_index("ensembl_gene_id").gene_group.fillna("")
    ribo = [e for e in pool if "ribosomal protein" in hg.get(e, "").lower()]
    s = scores.get("PRODUCTION (config): DE summaries + A1 + A5 + axis + A2 pca16 sim, nested C")
    L += ["\n## Controls\n"]
    if s is not None:
        pct = s.reindex(pool).rank(pct=True)
        L.append(f"- **Negative control:** {len(ribo)} ribosomal-protein genes (HGNC group) sit at median percentile "
                 f"{pct.reindex(ribo).median():.2f} (1 = top); {int((s.reindex(pool).rank(ascending=False).reindex(ribo) <= 100).sum())} in the top 100.")
        L.append(f"- **Known targets' median percentile:** {pct.reindex(lab.ensembl_id).median():.2f} (out of fold).")
    if de is not None and full is not None:
        L.append(f"- **Ship-rule check vs DE baseline:** production model recall@100 lower 95% bound {full.recall_at_k_lo:.3f} "
                 f"vs DE baseline {de.recall_at_k:.3f} → {'CLEARS' if full.recall_at_k_lo > de.recall_at_k else 'DOES NOT CLEAR'}.")
    # module concentration (HHYH-1): k-means on Geneformer embeddings, data-derived modules
    if s is not None and emb16 is not None:
        from sklearn.cluster import KMeans
        E = emb16.reindex(pool).fillna(0); has = (E.abs().sum(1) > 0)
        km = KMeans(20, n_init=5, random_state=0).fit(E[has])
        mod = pd.Series(-1, index=pool); mod[has[has].index] = km.labels_
        top = s.reindex(pool).sort_values(ascending=False).index[:100]
        share = mod.reindex(top).value_counts(normalize=True); bg = mod.value_counts(normalize=True)
        conc = pd.DataFrame({"top100": share, "background": bg}).fillna(0).sort_values("top100", ascending=False).head(5)
        L += ["\n## Module concentration of the top 100 (HHYH-1; k-means k=20 on Geneformer pca16 embeddings, −1 = no embedding)\n",
              "| module | share of top 100 | share of bucket 1 |", "|---|---|---|"]
        L += [f"| {i} | {r.top100:.2f} | {r.background:.2f} |" for i, r in conc.iterrows()]
    # bucket thresholds (HHYH-4): coverage at 5/10/20 CPM from atlas_expression (log10(CPM+1))
    if "focus_logcpm_all" in X.columns:
        cpm = np.maximum(10 ** X.focus_logcpm_all - 1, 10 ** X.get("focus_logcpm_inflamed", X.focus_logcpm_all) - 1)
        det = np.maximum(X.focus_det_all, X.get("focus_det_inflamed", X.focus_det_all))
        L += ["\n## Bucket-1 threshold sensitivity (HHYH-4): coverage ceiling by CPM threshold (detection ≥5% kept)\n",
              "| CPM threshold | bucket-1 genes | labels in bucket 1 |", "|---|---|---|"]
        for t in (5, 10, 20):
            b1 = X.index[(cpm >= t) | (det >= 0.05)]
            L.append(f"| {t} | {len(b1):,} | {int(lab.ensembl_id.isin(b1).sum())}/{n_lab} ({lab.ensembl_id.isin(b1).mean():.2f}) |")
    # top genes of the full setting
    if s is not None:
        top = s.reindex(pool).sort_values(ascending=False).head(30)
        L += ["\n## Production setting: top 30 (out of fold; ★ = known target, scored by a model that never saw its label)\n",
              ", ".join(f"{e2s.get(e, e)}{'★' if e in set(lab.ensembl_id) else ''}" for e in top.index)]
    (od / "gate_report.md").write_text("\n".join(L) + "\n")
    print(f"wrote {od / 'gate_report.md'}")


if __name__ == "__main__":
    main()
