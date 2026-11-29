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
from contracts import circularity_check, load_features  # noqa: E402
import learner  # noqa: E402
from run import apply_filters, capped_top, class_mix, gene_modules, load_inputs, production_columns, score  # noqa: E402

GF_FILES = ("geneformer_axis", "geneformer_gene_embedding", "geneformer_oe", "geneformer_context_shift")


FULLFIT: dict = {}           # full-fit vs out-of-fold comparison of the shipped ranking (report only)
PER_SEED: dict = {}          # setting name -> per-seed out-of-fold scores (used by the module-cap curve)
AREA_GRID = (0.2, 0.3, 0.4, 0.5)   # label rule 1 candidates; 0.5 = "the majority of the drug's development is in the disease area"
AREA_PRINCIPLED = 0.5


def nested_area_share(cfg, X, emb, bucket, labs: dict, groups, seeds, n_bags, C=0.01, n_inner=3, inner_bags=10):
    """Choose label rule 1's disease-area-share threshold INSIDE nested CV (Ed's Claude review, point 1).

    Outer: family-grouped 5-fold over bucket 1. Within each outer TRAINING split, each candidate threshold's label set is scored
    by inner family-grouped CV; the criterion is importance-weighted recall@k of the inner-held-out CONSENSUS positives (genes
    that are labels under every candidate threshold, so the reference set does not depend on the threshold being judged).
    Ties go to AREA_PRINCIPLED, then to the stricter rule. The outer held-out fold is then scored by a model trained with the
    chosen threshold, giving an unbiased estimate for 'threshold chosen by this procedure'. Returns (per-seed scores, choices)."""
    from sklearn.model_selection import StratifiedGroupKFold
    ln = cfg["learner"]; k = cfg["features"]["embedding_similarity_k"]; ratio = ln["unlabelled_per_positive"]
    pool = bucket.index[bucket == 1]
    Xp = X.loc[pool]; Ep = None if emb is None else emb.loc[pool]
    g = groups.reindex(pool)
    strict = labs[max(labs)]
    y_ref = pd.Series(1, index=strict.ensembl_id).reindex(pool).fillna(0).astype(int)
    tier_ref = strict.set_index("ensembl_id").tier
    Xv = Xp.fillna(0).values.astype(float)
    if Ep is not None:
        E = Ep.fillna(0).values.astype(float); has = np.linalg.norm(E, axis=1) > 0
        E[has] /= np.linalg.norm(E[has], axis=1, keepdims=True)
    S, choices = [], []
    for sd in seeds:
        rng = np.random.default_rng(sd)
        sc = np.zeros(len(pool))
        skf = StratifiedGroupKFold(n_splits=ln["n_folds"], shuffle=True, random_state=sd)
        for tr, te in skf.split(Xv, y_ref.values, g.values):
            ids_tr = pool[tr]; crit = {}
            for t, L_ in labs.items():
                y = pd.Series(1, index=L_.ensembl_id); w = L_.set_index("ensembl_id").weight
                s_in, _ = learner.oof_scores(Xp.loc[ids_tr], y, w, pd.Series(True, index=ids_tr), g, emb=None if Ep is None else Ep.loc[ids_tr],
                                             n_folds=n_inner, n_bags=inner_bags, ratio=ratio, C=C, k=k, seed=sd + 1000)
                k_in = max(1, int(round(cfg["gate"].get("top_k", 100) * len(ids_tr) / len(pool))))
                crit[t] = learner.metrics(s_in, y_ref, tier_ref, ids_tr, top_k=k_in)["imp_recall_at_k"]
            best = max(crit.values())
            tied = [t for t in crit if np.isclose(crit[t], best)]
            t_star = AREA_PRINCIPLED if AREA_PRINCIPLED in tied else max(tied)
            choices.append(t_star)
            L_ = labs[t_star]
            yv = pd.Series(1, index=L_.ensembl_id).reindex(pool).fillna(0).astype(int).values
            wv = L_.set_index("ensembl_id").weight.reindex(pool).fillna(1.0).values.astype(float)
            Xf = Xv
            if Ep is not None:
                Xf = np.hstack([Xv, learner.embedding_similarity(E, has, tr[yv[tr] == 1], k)])
            mu, sdv, models, _ = learner._fit_bags(Xf[tr], yv[tr], wv[tr], n_bags, ratio, C, rng)
            sc[te] = np.mean([m.predict_proba((Xf[te] - mu) / sdv)[:, 1] for m in models], 0)
        S.append(pd.Series(sc, index=pool))
    return pd.concat(S, axis=1), choices


def seed_row(name, S, lab_eval, pool, n_features):
    y = pd.Series(1, index=lab_eval.ensembl_id); tier = lab_eval.set_index("ensembl_id").tier
    per = [learner.metrics(S.iloc[:, i], y, tier, pool) for i in range(S.shape[1])]
    row = {"setting": name, "n_features": n_features}
    for k in ("recall_at_k", "imp_recall_at_k", "auprc", "hits_at_k"):
        v = np.array([m[k] for m in per])
        row[k] = v.mean(); row[k + "_lo"] = np.percentile(v, 2.5); row[k + "_hi"] = np.percentile(v, 97.5)
    row["n_pos"] = per[0]["n_pos"]
    return row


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
    PER_SEED[name] = S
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
    ship_buckets = cfg["output"]["scored_buckets"]
    cfg["output"]["scored_buckets"] = [1]            # the gate evaluates within bucket 1 (where labels are trainable)
    G = cfg["gate"]; seeds = list(range(a.seeds or G["seeds"])); nb = G["n_bags"]
    od = p(cfg, "outputs_dir")
    variants = {}
    prod_patterns = cfg["features"].get("exclude_column_patterns", [])
    for v in ("pca16", "pca64"):
        cfg["features"]["embedding_variant"] = v
        variants[v] = load_inputs(cfg, all_features=True)   # load everything; the production column set is rebuilt below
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
                  **{f"labels: disease-area share >= {t}": alt(min_disease_area_share=t) for t in AREA_GRID
                     if t != lc.get("min_disease_area_share", 0.3)},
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
    old_prod = [c for c in X.columns if not any(_re.search(pt, c) for pt in prod_patterns)]
    prod = production_columns(cfg, X.columns, src)
    cfg["learner"]["C"] = C_prod
    add(PROD_NAME, X[prod], emb16)
    add(OLD_NAME, X[old_prod], emb16)
    add("PRODUCTION minus ALL Geneformer (axis, A2), nested C", X[[c for c in prod if not is_gf(src[c])]])
    ubiq = [c for c in prod if c in ("specificity_tau", "nonfocus_logcpm") or c.startswith("ubiq_")]
    add(f"PRODUCTION minus specificity/ubiquity columns ({', '.join(ubiq)}), nested C", X[[c for c in prod if c not in ubiq]], emb16)
    add(NOXT_NAME, X[[c for c in prod if src[c] != "crosstalk"]], emb16)
    # --- candidate feature files staged outside features/ (config: gate.candidate_feature_dirs): paired rows, same folds
    cand_cols = []
    for d_ in G.get("candidate_feature_dirs", []):
        Xc, src_c = load_features(ROOT / d_, pd.DataFrame({"ensembl_id": X.index}), (), cfg["features"]["exclude_columns"])
        Xc = Xc.reindex(X.index).fillna(0); Xc = Xc.loc[:, Xc.std() > 0]
        Xc.columns = [c if c not in X.columns else f"cand__{c}" for c in Xc.columns]
        circularity_check(Xc, {c: "candidate" for c in Xc.columns}, pd.Series(1, index=lab.ensembl_id), [])
        X = X.join(Xc); src.update({c: "candidate" for c in Xc.columns}); cand_cols += list(Xc.columns)
    if cand_cols:
        CAND["cols"] = cand_cols; CAND["dirs"] = list(G["candidate_feature_dirs"])
        add(CAND_NAME, X[prod + cand_cols], emb16)
        add(CAND_NOXT_NAME, X[[c for c in prod if src[c] != "crosstalk"] + cand_cols], emb16)
    for C in (0.01, 0.003):
        add(f"PRODUCTION, fixed C={C} (instead of nested)", X[prod], emb16, C=C)
    add("PRODUCTION, equal label weights", X[prod], emb16, weighting="equal")
    add("PRODUCTION, labels + UC (eval on CD+IBD only)", X[prod], emb16, lab_train=lab_uc)
    for nm, L_ in alt_labels.items():
        add(f"PRODUCTION, trained on {nm}, scored on the same clean held-out set", X[prod], emb16, lab_train=L_)
    cfg["learner"]["C"] = 0.01   # exploratory/ablation settings below use a fixed C (speed); production uses nested C
    full = [c for c in X.columns if c not in cand_cols]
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

    from common import hgnc_table as _h, panther_table as _p
    groups = learner.family_groups(bucket.index, _p(cfg), _h(cfg))
    # --- label rule 1 (disease-area share): threshold chosen inside nested CV, all rows scored on the consensus held-out set
    labs_t = {t: alt(min_disease_area_share=t) for t in AREA_GRID}
    strict = labs_t[max(labs_t)]
    area = []
    for t, L_ in labs_t.items():
        S_t, _, _, _ = score(cfg, X[prod], emb16, bucket, L_, seeds, n_bags=nb)
        r = seed_row(f"area share >= {t} (fixed)", S_t, strict, pool, len(prod) + 2)
        r.update(n_labels=len(L_), n_trainable=int(L_.ensembl_id.isin(pool).sum())); area.append(r)
        print(f"{r['setting']:55s} imp {r['imp_recall_at_k']:.3f}  ({time.time() - t0:.0f}s)", flush=True)
    S_n, choices = nested_area_share(cfg, X[prod], emb16, bucket, labs_t, groups, seeds, nb)
    r = seed_row("area share chosen inside nested CV", S_n, strict, pool, len(prod) + 2)
    r.update(n_labels=np.nan, n_trainable=np.nan); area.append(r)
    area = pd.DataFrame(area); area.attrs["choices"] = pd.Series(choices).value_counts().sort_index().to_dict()
    print("nested area-share choices:", area.attrs["choices"], flush=True)
    area.to_csv(od / "gate_area_share.csv", index=False)
    # --- full-fit vs out-of-fold for the shipped ranking (report only; Ed decides which one ships)
    Cs = pd.Series(cfg.get("_chosen_C", [0.01])); C_full = float(Cs.mode().iloc[0])
    yb = pd.Series(1, index=lab.ensembl_id); wb = lab.set_index("ensembl_id").weight
    trm = pd.Series(True, index=pool)
    ff = pd.concat([learner.full_fit_scores(X.loc[pool, prod], yb, wb, trm, emb=emb16.loc[pool], n_bags=cfg["learner"]["n_bags"],
                                            ratio=cfg["learner"]["unlabelled_per_positive"], C=C_full,
                                            k=cfg["features"]["embedding_similarity_k"], seed=sd) for sd in seeds[:5]], axis=1).mean(axis=1)
    oof = scores[PROD_NAME].reindex(pool)
    labs_in = [e for e in lab.ensembl_id if e in set(pool)]
    FULLFIT.update(C=C_full, n_lab=len(labs_in))
    for nm, sc_ in (("out-of-fold (current production)", oof), ("full fit on all labels", ff)):
        rk = sc_.rank(ascending=False); top = set(rk.index[rk <= 100])
        FULLFIT[nm] = dict(labels_top100=len(top & set(labs_in)), median_label_rank=float(rk.reindex(labs_in).median()),
                           novel_top100=len(top - set(labs_in)), top=top)
    # --- the shipped universe: production scored over every configured bucket, before and after the S5 filters
    cfg["output"]["scored_buckets"] = ship_buckets
    S_all, _, _, _ = score(cfg, X[prod], emb16, bucket, lab, seeds, n_bags=nb)
    cfg["output"]["scored_buckets"] = [1]
    S_all.to_pickle(p(cfg, "cache_dir") / "gate_shipped_scores.pkl")
    shipped_rows(cfg, S_all, bucket, lab, len(prod) + 2)
    rows += SHIPPED["rows"]
    R = pd.DataFrame(rows)
    R.to_csv(od / "gate_results.csv", index=False)
    oe_lines = oe_reranker(cfg, scores[PROD_NAME], lab, groups, seeds)
    write_report(cfg, R, scores, bucket, lab, X, src, emb16, seeds, nb, t0, oe_lines, area)


def shipped_rows(cfg, S_all, bucket, lab, nfeat):
    """Recall of the list as shipped: all scored buckets, with and without the S5 filters (filters only remove genes, the
    scores are untouched). Also label vs novel counts and the class mix of the mean-score top 100."""
    e2s = ensembl_to_symbol(cfg); m = S_all.mean(axis=1)
    F = apply_filters(pd.DataFrame({"ensembl_id": m.index, "symbol": [e2s.get(e, e) for e in m.index], "score": m.values,
                                    "bucket": bucket.reindex(m.index).values})).set_index("ensembl_id")
    keep = F.keep.reindex(m.index).fillna(True).astype(bool)
    allp, kept = m.index, m.index[keep.values]
    SHIPPED["rows"] = [seed_row(f"SHIPPED UNIVERSE (buckets {sorted(set(bucket.reindex(allp)))}), before S5 filters", S_all, lab, allp, nfeat),
                       seed_row("SHIPPED UNIVERSE, after S5 filters", S_all, lab, kept, nfeat)]
    labs = set(lab.ensembl_id); N = cfg["output"]["N"]
    for nm, pool_ in (("before filters", allp), ("after filters", kept)):
        top = m.reindex(pool_).sort_values(ascending=False).index[:N]
        SHIPPED[nm] = dict(n_pool=len(pool_), labels=len(set(top) & labs), novel=len(set(top) - labs), mix=class_mix(cfg, top),
                           buckets=bucket.reindex(top).value_counts().sort_index().to_dict())
    SHIPPED["removed"] = int((~keep).sum()); SHIPPED["labels_removed"] = len(labs & set(m.index[~keep.values]))
    SHIPPED["reasons"] = F.reason[~keep].value_counts().to_dict() if SHIPPED["removed"] else {}


def write_report(cfg, R, scores, bucket, lab, X, src, emb16, seeds, nb, t0, oe_lines=(), area=None):
    od = p(cfg, "outputs_dir")
    e2s = ensembl_to_symbol(cfg)
    pool = bucket.index[bucket == 1]
    n_lab = len(lab); n_tr = int(lab.ensembl_id.isin(pool).sum())
    L = [f"# Gate report (S6): what ships is decided here\n",
         f"*Generated by `pipeline/gate.py` ({time.time() - t0:.0f}s). All numbers out of fold, "
         f"PANTHER-family-grouped {cfg['learner']['n_folds']}-fold CV, PU-bagged L2 logistic regression ({nb} bags), "
         f"{len(seeds)} seeds; [2.5%, 97.5%] over seeds. Pool = {len(pool):,} bucket-1 genes.*\n",
         f"**Labels (the same clean held-out set scores every row):** {n_lab} programmatic known targets (OT `drugAndClinicalCandidates`, "
         f"CD + IBD; phase ≥2, ≤3 targets per drug, non-agonist, disease-area share ≥ {cfg['labels'].get('min_disease_area_share')}, "
         f"not common-essential); **{n_tr} trainable (bucket 1) → coverage ceiling {n_tr / n_lab:.2f}.** Random recall@100 = {100 / len(pool):.4f}.\n",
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
    full, nogf = g(PROD_NAME), g("PRODUCTION minus ALL Geneformer (axis, A2), nested C")
    de = g("DE baseline: max focus inflamed-vs-healthy Wald z")
    L += ["\n## Model-use ablation (with vs without all Geneformer features), reported whatever it shows\n"]
    if full is not None and nogf is not None:
        L.append(f"- With Geneformer: recall@100 {full.recall_at_k:.3f} [{full.recall_at_k_lo:.3f}, {full.recall_at_k_hi:.3f}], "
                 f"importance-weighted {full.imp_recall_at_k:.3f}, AUPRC {full.auprc:.3f}.")
        L.append(f"- Without: recall@100 {nogf.recall_at_k:.3f} [{nogf.recall_at_k_lo:.3f}, {nogf.recall_at_k_hi:.3f}], "
                 f"importance-weighted {nogf.imp_recall_at_k:.3f}, AUPRC {nogf.auprc:.3f}.")
        NOGF = "PRODUCTION minus ALL Geneformer (axis, A2), nested C"
        yy_ = pd.Series(1, index=lab.ensembl_id); tt_ = lab.set_index("ensembl_id").tier
        A, B = PER_SEED.get(PROD_NAME), PER_SEED.get(NOGF)
        zero_in = {}
        if A is not None and B is not None:
            L.append("- Paired difference per seed (same folds; with minus without), mean [2.5%, 97.5%]:")
            for k, nm in (("recall_at_k", "recall@100"), ("imp_recall_at_k", "importance-weighted recall@100"), ("auprc", "AUPRC")):
                d = np.array([learner.metrics(A.iloc[:, i], yy_, tt_, pool)[k] - learner.metrics(B.iloc[:, i], yy_, tt_, pool)[k]
                              for i in range(A.shape[1])])
                lo, hi = np.percentile(d, 2.5), np.percentile(d, 97.5); zero_in[nm] = lo <= 0 <= hi
                L.append(f"  - Δ {nm} = {d.mean():+.3f} [{lo:+.3f}, {hi:+.3f}]; positive in {int((d > 0).sum())}/{len(d)} seeds.")
        gain = [k for k, z in zero_in.items() if not z]
        L.append("- **Plain statement:** on these labels the Geneformer features (disease axis + static-embedding similarity) "
                 + ("do not measurably change held-out recovery of known targets: every interval above includes zero."
                    if not gain else "change only " + ", ".join(gain) + " beyond seed noise; the other intervals include zero.")
                 + " They stay in the model as features; we do not claim more than this.")
    A, B = PER_SEED.get(PROD_NAME), PER_SEED.get(OLD_NAME)
    if A is not None and B is not None:
        yy_ = pd.Series(1, index=lab.ensembl_id); tt_ = lab.set_index("ensembl_id").tier
        L += ["\n## Old production vs the transcriptome-driven production (Ed's direction XXKF/JCUA), reported whatever it shows\n",
              "The production score now uses transcriptome and Geneformer features only. The old production also used PANTHER protein class "
              "and the bare ligand/receptor flags. Paired difference per seed (same folds; new minus old), mean [2.5%, 97.5%]:\n"]
        for k, nm in (("recall_at_k", "recall@100"), ("imp_recall_at_k", "importance-weighted recall@100"), ("auprc", "AUPRC")):
            d = np.array([learner.metrics(A.iloc[:, i], yy_, tt_, pool)[k] - learner.metrics(B.iloc[:, i], yy_, tt_, pool)[k]
                          for i in range(A.shape[1])])
            L.append(f"- Δ {nm} = {d.mean():+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}]; positive in {int((d > 0).sum())}/{len(d)} seeds.")
        for nm_, key in (("new", PROD_NAME), ("old", OLD_NAME)):
            top_ = scores[key].reindex(pool).sort_values(ascending=False).index[:100]
            mx = class_mix(cfg, top_)
            L.append(f"- Class mix of the {nm_} bucket-1 top 100: " + ", ".join(f"{k} {v}" for k, v in list(mx.items())[:8])
                     + f", no PANTHER class {mx['no PANTHER class']}.")
    A, B = PER_SEED.get(PROD_NAME), PER_SEED.get(NOXT_NAME)
    if A is not None and B is not None:
        L += ["\n## Cross-talk partner columns: effect on recovery and on the class mix\n",
              "The `lr_partner_*` columns are measured expression of a gene's ligand/receptor partner, so they are non-zero only for "
              "ligands and receptors. Paired difference per seed (production minus production-without-cross-talk):\n"]
        for k, nm in (("recall_at_k", "recall@100"), ("imp_recall_at_k", "importance-weighted recall@100"), ("auprc", "AUPRC")):
            d = np.array([learner.metrics(A.iloc[:, i], yy_, tt_, pool)[k] - learner.metrics(B.iloc[:, i], yy_, tt_, pool)[k]
                          for i in range(A.shape[1])])
            L.append(f"- Δ {nm} = {d.mean():+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}]; positive in {int((d > 0).sum())}/{len(d)} seeds.")
        mx = class_mix(cfg, scores[NOXT_NAME].reindex(pool).sort_values(ascending=False).index[:100])
        L.append("- Class mix of the bucket-1 top 100 without cross-talk: " + ", ".join(f"{k} {v}" for k, v in list(mx.items())[:8])
                 + f", no PANTHER class {mx['no PANTHER class']}.")
    A = PER_SEED.get(CAND_NAME)
    if A is not None:
        L += ["\n## Candidate feature layer (staged outside `features/`): paired test, reported whatever it shows\n",
              f"Files in {', '.join('`' + d + '`' for d in CAND['dirs'])} ({len(CAND['cols'])} columns). They enter production only if the paired "
              "held-out gain is positive with an interval above zero (the same rule as every other feature). Same folds and seeds.\n"]
        for ttl, a_, b_ in (("production + layer minus production", CAND_NAME, PROD_NAME),
                            ("without cross-talk: + layer minus not", CAND_NOXT_NAME, NOXT_NAME)):
            A_, B_ = PER_SEED.get(a_), PER_SEED.get(b_)
            if A_ is None or B_ is None:
                continue
            L.append(f"- **{ttl}:**")
            for k, nm in (("recall_at_k", "recall@100"), ("imp_recall_at_k", "importance-weighted recall@100"), ("auprc", "AUPRC")):
                d = np.array([learner.metrics(A_.iloc[:, i], yy_, tt_, pool)[k] - learner.metrics(B_.iloc[:, i], yy_, tt_, pool)[k]
                              for i in range(A_.shape[1])])
                L.append(f"  - Δ {nm} = {d.mean():+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}]; positive in {int((d > 0).sum())}/{len(d)} seeds.")
            mx = class_mix(cfg, scores[a_].reindex(pool).sort_values(ascending=False).index[:100])
            L.append(f"  - Class mix of the bucket-1 top 100 with the layer: " + ", ".join(f"{k} {v}" for k, v in list(mx.items())[:8])
                     + f", no PANTHER class {mx['no PANTHER class']}.")
    if SHIPPED:
        L += ["\n## The list as shipped: whole scored universe, before and after the S5 filters\n",
              f"Same production model, scored over every configured bucket ({SHIPPED['before filters']['n_pool']:,} genes; labels still train on "
              "bucket 1). Filters only remove genes, they do not change a score. Recall rows are in the table above (SHIPPED UNIVERSE).\n",
              f"- Filters removed {SHIPPED['removed']:,} genes ({SHIPPED['labels_removed']} of them labels)"
              + (": " + ", ".join(f"{k} ({v})" for k, v in list(SHIPPED['reasons'].items())[:12]) if SHIPPED["reasons"] else "") + ".",
              "\n| Top 100 of the mean out-of-fold score | labelled known targets | novel (non-label) genes | by bucket | class mix (reporting only) |",
              "|---|---|---|---|---|"]
        for nm_ in ("before filters", "after filters"):
            d = SHIPPED[nm_]
            L.append(f"| {nm_} | {d['labels']} | {d['novel']} | " + ", ".join(f"{int(k)}: {v}" for k, v in d["buckets"].items()) + " | "
                     + ", ".join(f"{k} {v}" for k, v in list(d["mix"].items())[:8]) + f", no PANTHER class {d['mix']['no PANTHER class']} |")
    L += ["\n### FM-2 overexpression (Geneformer reads our cells): re-ranker test inside the screened set\n", *oe_lines]
    # controls
    hg = hgnc_table(cfg).set_index("ensembl_gene_id").gene_group.fillna("")
    ribo = [e for e in pool if "ribosomal protein" in hg.get(e, "").lower()]
    s = scores.get(PROD_NAME)
    L += ["\n## Controls\n"]
    if s is not None:
        pct = s.reindex(pool).rank(pct=True)
        L.append(f"- **Negative control:** {len(ribo)} ribosomal-protein genes (HGNC group) sit at median percentile "
                 f"{pct.reindex(ribo).median():.2f} (1 = top); {int((s.reindex(pool).rank(ascending=False).reindex(ribo) <= 100).sum())} in the top 100.")
        L.append(f"- **Known targets' median percentile:** {pct.reindex(lab.ensembl_id).median():.2f} (out of fold).")
    if de is not None and full is not None:
        de2 = g("DE baseline: pooled focus DESeq2 top 100 (leaderboard-style)")
        de_best = max(de.recall_at_k, de2.recall_at_k if de2 is not None else 0.0)
        L.append(f"- **Ship-rule check vs DE baseline:** production model recall@100 lower 95% bound {full.recall_at_k_lo:.3f} "
                 f"vs the better of the DE baselines {de_best:.3f} → {'CLEARS' if full.recall_at_k_lo > de_best else 'DOES NOT CLEAR'}.")
    # module concentration (HHYH-1): k-means on Geneformer embeddings, data-derived modules
    if s is not None and emb16 is not None:
        mod = gene_modules(emb16, pool)
        top = s.reindex(pool).sort_values(ascending=False).index[:100]
        share = mod.reindex(top).value_counts(normalize=True); bg = mod.value_counts(normalize=True)
        conc = pd.DataFrame({"top100": share, "background": bg}).fillna(0).sort_values("top100", ascending=False).head(5)
        L += ["\n## Module concentration of the top 100 (HHYH-1; k-means k=20 on Geneformer pca16 embeddings, −1 = no embedding)\n",
              "| module | share of top 100 | share of bucket 1 |", "|---|---|---|"]
        L += [f"| {i} | {r.top100:.2f} | {r.background:.2f} |" for i, r in conc.iterrows()]
        # module-cap trade-off (report only; HHYH-1: no cap is applied unless Ed decides)
        Sp = PER_SEED.get(PROD_NAME)
        if Sp is not None:
            yy = pd.Series(1, index=lab.ensembl_id); tr_ = lab.set_index("ensembl_id").tier
            imp = tr_.reindex(pool).map({1: 3.0, 2: 2.0, 3: 1.0}).fillna(0.0)
            L += ["\n## Module-cap trade-off (report only; no cap is applied, → Ed decides)\n",
                  "Rule tested: walk down the out-of-fold ranking and skip a gene once its module already has `cap` genes in the list. "
                  f"Mean over {Sp.shape[1]} seeds; same held-out labels as above.\n",
                  "| cap per module | recall@100 | importance-weighted recall@100 | distinct modules in top 100 | largest module's share |",
                  "|---|---|---|---|---|"]
            curve = []
            for cap in (None, 20, 15, 10, 5):
                rc, ir, nm, mx = [], [], [], []
                for i in range(Sp.shape[1]):
                    t_ = capped_top(Sp.iloc[:, i].reindex(pool), mod, cap)
                    rc.append(yy.reindex(t_).fillna(0).sum() / max(1, yy.reindex(pool).fillna(0).sum()))
                    ir.append(imp.reindex(t_).sum() / imp.sum())
                    vc = mod.reindex(t_).value_counts(); nm.append(vc.size); mx.append(vc.max() / len(t_))
                curve.append((cap, np.mean(rc), np.mean(ir), np.mean(nm), np.mean(mx)))
                L.append(f"| {'none' if cap is None else cap} | {np.mean(rc):.3f} | {np.mean(ir):.3f} | {np.mean(nm):.1f} | {np.mean(mx):.2f} |")
            b = curve[0]; best = max(curve[1:], key=lambda c: c[3])
            L.append(f"\nWithout a cap the top 100 covers {b[3]:.1f} of 21 modules at importance-weighted recall {b[2]:.3f}; the widest "
                     f"coverage tested (cap {best[0]}) reaches {best[3]:.1f} modules at {best[2]:.3f}, so the cost of the cap in held-out "
                     f"recovery is {best[2] - b[2]:+.3f}.")
    if FULLFIT:
        a_, b_ = FULLFIT["out-of-fold (current production)"], FULLFIT["full fit on all labels"]
        L += ["\n## Out-of-fold ranking vs a final model fit on all labels (report only; Ed's decision JCUA: out of fold ships)\n",
              f"Bucket 1 only, {FULLFIT['n_lab']} trainable labels. The full-fit model uses C = {FULLFIT['C']} (the most frequent nested choice), "
              "5 seeds of bags. In the full-fit column every label is scored by a model that was trained on it, so its label counts "
              "are NOT a validation result; the out-of-fold rows above remain the only performance estimate.\n",
              "| Ranking | labels in top 100 | median label rank | non-label genes in top 100 |", "|---|---|---|---|"]
        for nm in ("out-of-fold (current production)", "full fit on all labels"):
            d = FULLFIT[nm]
            L.append(f"| {nm} | {d['labels_top100']}/{FULLFIT['n_lab']} | {d['median_label_rank']:.0f} | {d['novel_top100']} |")
        labs_set = set(lab.ensembl_id)
        L.append(f"\nOf the out-of-fold top 100, {len(a_['top'] & b_['top'])} stay in the full-fit top 100 "
                 f"({len((a_['top'] - labs_set) & (b_['top'] - labs_set))} of its {a_['novel_top100']} non-label genes).")
    if area is not None:
        ch = area.attrs.get("choices", {})
        L += ["\n## Label rule 1 (disease-area share): threshold chosen inside nested CV\n",
              "Rule: a drug counts as developed for the disease only if at least this share of its phase ≥2 indications lies in the "
              "disease's own therapeutic areas. Every row below is scored on the **consensus** held-out positives (labels under every "
              "candidate threshold), so rows are comparable. The last row is the unbiased estimate: the threshold is picked on inner "
              "folds of each outer training split (criterion: inner held-out importance-weighted recall; ties → "
              f"{AREA_PRINCIPLED}, the majority rule), and the outer fold is scored by that model.\n",
              "| Setting | labels (trainable) | recall@100 [95%] | importance-weighted recall@100 [95%] | AUPRC |", "|---|---|---|---|---|"]
        for _, r in area.iterrows():
            nl = f"{int(r.n_labels)} ({int(r.n_trainable)})" if pd.notna(r.n_labels) else "chosen per fold"
            L.append(f"| {r.setting} | {nl} | {r.recall_at_k:.3f} [{r.recall_at_k_lo:.3f}, {r.recall_at_k_hi:.3f}] | "
                     f"{r.imp_recall_at_k:.3f} [{r.imp_recall_at_k_lo:.3f}, {r.imp_recall_at_k_hi:.3f}] | {r.auprc:.3f} |")
        n = sum(ch.values()) or 1
        L.append("\nInner-CV choices over outer folds × seeds: " + ", ".join(f"{t}: {c} ({c / n:.0%})" for t, c in ch.items())
                 + f". Value in `config.yaml`: {cfg['labels'].get('min_disease_area_share')}.")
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


PROD_NAME = "PRODUCTION (config): transcriptome (atlas + cross-talk partner expression) + Geneformer (axis + A2 pca16 sim), nested C"
OLD_NAME = "OLD PRODUCTION (before XXKF): production + protein class + bare ligand/receptor flags, nested C"
CAND_NAME = "PRODUCTION + candidate layer (gate.candidate_feature_dirs), nested C"
CAND_NOXT_NAME = "PRODUCTION minus the cross-talk file + candidate layer, nested C"
CAND = {}
NOXT_NAME = "PRODUCTION minus the cross-talk file (atlas expression + DE + Geneformer only), nested C"
SHIPPED: dict = {}           # whole-universe production scores: before/after S5 filters, label vs novel counts, class mix


if __name__ == "__main__":
    main()
