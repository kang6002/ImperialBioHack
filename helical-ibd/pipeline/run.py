"""v2 target-discovery pipeline, one command (BUILD_PLAN §2; owner Kang).

  python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml [--refresh-labels]

S0 config -> S1 universe/buckets -> S2 features/*.csv (atlas + Geneformer + protein class + cross-talk; NO evidence)
-> S3 labels (programmatic OT query; labels only) -> circularity check -> S4 PU-bagged learner, family-grouped CV,
out-of-fold score for every gene -> S5 filters (Harrish's filters.py) -> bucket-2 partner rule (TKER-5)
-> S7 outputs/top_N.csv, ranking_full.csv, report.md, example_target.md. S6 gate report: pipeline/gate.py.
Nothing in this code names a gene: every inclusion, exclusion and ordering comes from the learned score + general rules.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from common import ROOT, ensembl_to_symbol, hgnc_table, load_config, p, panther_table  # noqa: E402
from contracts import circularity_check, load_features, validate_filters, validate_labels  # noqa: E402
import learner  # noqa: E402

EMB_PREFIX = "geneformer_gene_embedding"


def production_columns(cfg: dict, cols, src: dict) -> list:
    """Columns of the production score: everything loaded minus the config's production_exclude_* and exclude_column_patterns."""
    import re
    F = cfg["features"]
    stems = {Path(f).stem for f in F.get("production_exclude_files", [])}
    drop = set(F.get("production_exclude_columns", []))
    pats = F.get("exclude_column_patterns", [])
    return [c for c in cols if src[c] not in stems and c not in drop and not any(re.search(pt, c) for pt in pats)]


def class_mix(cfg: dict, ids) -> dict:
    """Reporting only (never a feature of the production score): how many of `ids` are ligands/receptors, and per PANTHER class."""
    fd = p(cfg, "features_dir"); out = {}
    ct = pd.read_csv(fd / "crosstalk.csv", index_col=0)
    if {"is_ligand", "is_receptor"} <= set(ct.columns):
        out["ligand or receptor"] = int(((ct.is_ligand + ct.is_receptor) > 0).reindex(ids).fillna(False).sum())
    pc = pd.read_csv(fd / "protein_class.csv", index_col=0)
    pc = pc[[c for c in pc.columns if c.startswith("pc_")]].reindex(ids).fillna(0)
    out.update({c[3:].replace("_", " "): int(v) for c, v in pc.sum().sort_values(ascending=False).items() if v > 0})
    out["no PANTHER class"] = int((pc.sum(axis=1) == 0).sum())
    return out


def load_inputs(cfg: dict, refresh_labels: bool = False, label_file: Path | None = None, all_features: bool = False):
    fd, od = p(cfg, "features_dir"), p(cfg, "outputs_dir")
    uni = pd.read_csv(fd / "universe.csv")
    lab_path = label_file or od / "labels.csv"
    if refresh_labels or not lab_path.exists():
        import labels as labels_mod  # the ONLY import of the evidence loader, outside any feature builder
        labels_mod.build(cfg)
    lab = validate_labels(pd.read_csv(lab_path))
    F = cfg["features"]   # all_features=True (gate): also load what production leaves out, so the comparison can be shown
    X, src = load_features(fd, uni, F["exclude_files"] + ([] if all_features else F.get("production_exclude_files", [])),
                           F["exclude_columns"] + ([] if all_features else F.get("production_exclude_columns", [])),
                           F.get("embedding_variant", "pca16"), () if all_features else F.get("exclude_column_patterns", ()))
    emb_cols = [c for c in X.columns if src[c].startswith(EMB_PREFIX) and c != "has_embedding"]
    emb = X[emb_cols] if emb_cols else None
    X = X.drop(columns=emb_cols)
    X = X.loc[:, X.std() > 0]                                # constant columns carry nothing
    return uni.set_index("ensembl_id").bucket, lab, X, src, emb


def score(cfg: dict, X: pd.DataFrame, emb, bucket: pd.Series, lab: pd.DataFrame, seeds, n_bags=None,
          weighting: str | None = None):
    lc, ln = cfg["labels"], cfg["learner"]
    scored = bucket.index[bucket.isin(cfg["output"]["scored_buckets"])]
    Xs = X.loc[scored]
    train = pd.Series(bucket.reindex(scored).isin(lc["trainable_buckets"]).values, index=scored)
    y = pd.Series(1, index=lab.ensembl_id).reindex(scored).fillna(0).astype(int)
    w = lab.set_index("ensembl_id").weight
    if (weighting or lc.get("weighting", "graded")) == "equal":
        w = w * 0 + 1.0
    groups = learner.family_groups(scored, panther_table(cfg), hgnc_table(cfg))
    S, C = [], []
    chosen = cfg.setdefault("_chosen_C", [])
    for sd in seeds:
        s, c = learner.oof_scores(Xs, y, w, train, groups, emb=None if emb is None else emb.loc[scored],
                                  n_folds=ln["n_folds"], n_bags=n_bags or ln["n_bags"], ratio=ln["unlabelled_per_positive"],
                                  C=ln["C"], k=cfg["features"]["embedding_similarity_k"], seed=sd,
                                  C_grid=ln.get("C_grid", (0.003, 0.01, 0.03, 0.1)), chosen_C=chosen)
        S.append(s); C.append(c)
    return pd.concat(S, axis=1), pd.concat(C, axis=1), y, train


def gene_modules(emb: pd.DataFrame, pool: pd.Index, k: int = 20) -> pd.Series:
    """Data-derived modules (HHYH-1): k-means on the Geneformer gene embeddings of the pool; -1 = no embedding."""
    from sklearn.cluster import KMeans
    E = emb.reindex(pool).fillna(0); has = E.abs().sum(1) > 0
    mod = pd.Series(-1, index=pool)
    mod[has[has].index] = KMeans(k, n_init=5, random_state=0).fit(E[has]).labels_
    return mod


def capped_top(s: pd.Series, mod: pd.Series, cap, k=100) -> list:
    """Top k by score with at most `cap` genes per module (general rule; module -1 = no embedding is never capped)."""
    if cap is None:
        return list(s.sort_values(ascending=False).index[:k])
    out, n = [], {}
    for e in s.sort_values(ascending=False).index:
        m = mod.get(e, -1)
        if m != -1 and n.get(m, 0) >= cap:
            continue
        out.append(e); n[m] = n.get(m, 0) + 1
        if len(out) == k:
            break
    return out


def apply_filters(df: pd.DataFrame) -> pd.DataFrame:
    """Harrish's S5 module if present; otherwise keep everything and say so."""
    try:
        from filters import apply_filters as f  # pipeline/filters.py (owner Harrish)
        return validate_filters(f(df.copy()), pd.Index(df.ensembl_id))
    except ImportError:
        return pd.DataFrame({"ensembl_id": df.ensembl_id, "keep": True, "reason": "filters.py not yet provided", "flag": ""})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=str(Path(__file__).with_name("config.yaml")))
    ap.add_argument("--refresh-labels", action="store_true")
    ap.add_argument("--seeds", type=int, help="override number of seeds (quick runs)")
    a = ap.parse_args()
    cfg = load_config(a.config); t0 = time.time()
    od = p(cfg, "outputs_dir"); od.mkdir(parents=True, exist_ok=True)
    bucket, lab, X, src, emb = load_inputs(cfg, a.refresh_labels)
    y_all = pd.Series(1, index=lab.ensembl_id)
    checks = circularity_check(X, src, y_all, [Path(__file__).parent, Path(__file__).parent / "features_build"])
    print("circularity check passed:", *checks, sep="\n  ")
    seeds = cfg["learner"]["seeds"][: a.seeds] if a.seeds else cfg["learner"]["seeds"]
    S, C, y, train = score(cfg, X, emb, bucket, lab, seeds)
    e2s = ensembl_to_symbol(cfg)
    R = pd.DataFrame({"score": S.mean(axis=1), "score_sd": S.std(axis=1), "bucket": bucket.reindex(S.index)})
    R["oof_score"] = R.score                      # always kept: the validated, out-of-fold score
    ship = cfg["output"].get("ship_scores", "oof")
    if ship == "full_fit":                        # Ed's decision: validate out of fold, rank with ONE model fit on all labels
        ln = cfg["learner"]
        C_full = float(pd.Series(cfg.get("_chosen_C", [0.01])).mode().iloc[0]) if ln["C"] == "auto" else ln["C"]
        w = lab.set_index("ensembl_id").weight
        FF = pd.concat([learner.full_fit_scores(X.loc[S.index], y, w, train, emb=None if emb is None else emb.loc[S.index],
                                                n_bags=ln["n_bags"], ratio=ln["unlabelled_per_positive"], C=C_full,
                                                k=cfg["features"]["embedding_similarity_k"], seed=sd) for sd in seeds], axis=1)
        R["score"] = FF.mean(axis=1); R["score_sd"] = FF.std(axis=1)
        print(f"shipped ranking uses the full-fit model (C = {C_full}); out-of-fold scores are kept in `oof_score`")
    R["symbol"] = R.index.map(lambda e: e2s.get(e, e))
    R["known_target"] = y.reindex(R.index).values
    R["tier"] = lab.set_index("ensembl_id").tier.reindex(R.index)
    # S5 filters
    F = apply_filters(R.reset_index()[["ensembl_id", "symbol", "score", "bucket"]]).set_index("ensembl_id")
    R["keep"] = F.keep.reindex(R.index).fillna(True); R["filter_reason"] = F.reason.reindex(R.index)
    # optional `flag` column (S5 plan): a flagged gene keeps its rank, is listed in the report and cannot be the example target
    R["flag"] = (F["flag"].reindex(R.index) if "flag" in F else pd.Series("", index=R.index)).fillna("").astype(str)
    # TKER-5 (only if output.bucket2_partner_gate): bucket 2 only via a bucket-1 ligand/receptor partner UP in inflamed focus cells
    if not cfg["output"].get("bucket2_partner_gate", False):
        partner = pd.Series(True, index=R.index)      # XXKF: every scored gene is eligible; no bucket-specific rule
    elif {"lr_has_focus_partner", "lr_partner_up_ivh"} <= set(X.columns):
        partner = ((X.lr_has_focus_partner > 0) &
                   (X.lr_partner_up_ivh >= cfg["output"].get("bucket2_partner_min_z", 1.96))).reindex(R.index).fillna(False)
    else:
        partner = pd.Series(False, index=R.index)
    R["eligible"] = R.keep & ((R.bucket == 1) | partner)
    R = R.sort_values("score", ascending=False)
    N = cfg["output"]["N"]
    cap = cfg["output"].get("module_cap")
    R["module"] = gene_modules(emb, R.index[R.bucket == 1]).reindex(R.index).fillna(-1).astype(int) if emb is not None else -1
    R["in_top"] = False
    R.loc[capped_top(R.score[R.eligible], R.module, cap, N), "in_top"] = True
    R["cap_skipped"] = R.eligible & ~R.in_top & (R.score >= R.score[R.in_top].min())   # displaced by the module cap, kept with the reason
    R.to_csv(od / "ranking_full.csv")
    top = R[R.in_top]
    pd.DataFrame({"rank": np.arange(1, len(top) + 1), "gene": top.symbol.values}).to_csv(od / f"top_{N}.csv", index=False)
    # importances per feature and per file
    coef = C.mean(axis=1)
    imp = pd.DataFrame({"coef": coef, "file": [src.get(c, "geneformer_gene_embedding (in-fold similarity)") for c in coef.index]})
    imp.sort_values("coef", key=abs, ascending=False).to_csv(od / "feature_importance.csv")
    pool = R.index[(R.bucket == 1)]
    m = learner.metrics(R.oof_score, y, R.tier, pool, cfg["gate"]["top_k"])
    ms = learner.metrics(R.oof_score, y, R.tier, R.index[R.eligible], cfg["gate"]["top_k"])   # the SHIPPED list (Hannah's review)
    m.update({f"shipped_{k}": v for k, v in ms.items()})
    print(f"shipped list (all scored buckets, after filters): recall@100 {ms['recall_at_k']:.3f} ({ms['hits_at_k']}/{ms['n_pos']}), "
          f"importance-weighted {ms['imp_recall_at_k']:.3f}; nested C choices {pd.Series(cfg.get('_chosen_C', [])).value_counts().to_dict()}")
    # bucket-1-only top 300 (+ the FM-2 screen list)
    b1 = R[R.eligible & (R.bucket == 1)].head(300)[["symbol", "score", "known_target"]]
    b1.insert(0, "rank", np.arange(1, len(b1) + 1)); b1.to_csv(od / "top300_bucket1.csv")
    print(f"out-of-fold (bucket 1, {len(seeds)} seeds): recall@100 {m['recall_at_k']:.3f} ({m['hits_at_k']}/{m['n_pos']}), "
          f"importance-weighted {m['imp_recall_at_k']:.3f}, AUPRC {m['auprc']:.3f}; random ≈ {100 / len(pool):.4f}")
    print(f"top {N}: {int(top.known_target.sum())} known targets, {int((top.bucket == 2).sum())} bucket-2 via partner; "
          f"{time.time() - t0:.0f}s")
    print("file importance (sum |coef|):", imp.groupby("file").coef.apply(lambda s: s.abs().sum()).round(2).to_dict())
    # S7: report + auto example target (explanation only: A2 similarity vs ALL training positives)
    import report
    sim = None
    if emb is not None:
        E = emb.reindex(R.index).fillna(0).values.astype(float); has = np.linalg.norm(E, axis=1) > 0
        E[has] /= np.linalg.norm(E[has], axis=1, keepdims=True)
        posrows = np.where((R.known_target == 1).values & R.bucket.isin(cfg["labels"]["trainable_buckets"]).values)[0]
        sim = pd.DataFrame(learner.embedding_similarity(E, has, posrows, cfg["features"]["embedding_similarity_k"]),
                           index=R.index, columns=["gf_emb_sim_centroid", "gf_emb_sim_knn"])
    ex = report.write(cfg, od, R, X, src, coef, sim, od / "gate_report.md", N, od / "labels_detail.csv")
    print(f"example target: {ex}")
    return R, m


if __name__ == "__main__":
    main()
