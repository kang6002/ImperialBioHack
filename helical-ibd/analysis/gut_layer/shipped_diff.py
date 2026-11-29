"""What the shipped top 100 would look like with the gut-compartment layer added. REPORT ONLY (the layer failed the one rule).
Production settings exactly (config seeds, bags, nested C, scored buckets); filters and eligibility are score-independent, so they are taken
from outputs/ranking_full.csv. Check: re-scoring WITHOUT the layer must reproduce the shipped top 100 exactly, otherwise the script stops.
Run (pinned env, as the fresh-clone check; other envs differ in the last digits and the check stops): python helical-ibd/analysis/gut_layer/shipped_diff.py --config helical-ibd/pipeline/config.yaml
"""
import argparse, sys
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helical-ibd/pipeline"))
import run  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); a = ap.parse_args()
cfg = run.load_config(a.config)
bucket, lab, X, src, emb = run.load_inputs(cfg)
L = pd.read_csv(ROOT / "helical-ibd/results/gut_layer/gut_compartments.csv", index_col="ensembl_id").reindex(X.index).fillna(0.0)
L = L.loc[:, L.std() > 0]
R = pd.read_csv(run.p(cfg, "outputs_dir") / "ranking_full.csv", index_col="ensembl_id")
pool = R.index[R.keep.astype(bool) & R.eligible.astype(bool)]
shipped = list(pd.read_csv(run.p(cfg, "outputs_dir") / "top_100.csv").gene)
tops = {}
for name, Xs in (("without", X), ("with", X.join(L))):
    cfg.pop("_chosen_C", None)
    S, _, _, _ = run.score(cfg, Xs, emb, bucket, lab, cfg["learner"]["seeds"])
    sc = S.mean(axis=1).reindex(pool).sort_values(ascending=False)
    tops[name] = sc
    print(name, "done", flush=True)
base = [R.symbol[g] for g in tops["without"].index[:100]]
assert base == shipped, "re-scoring without the layer does not reproduce the shipped top 100"
new = tops["with"]; new_top = [R.symbol[g] for g in new.index[:100]]
rank_new = {R.symbol[g]: i + 1 for i, g in enumerate(new.index)}
rank_old = {g: i + 1 for i, g in enumerate(shipped)}
old_full = {R.symbol[g]: i + 1 for i, g in enumerate(tops["without"].index)}
lab_sym = set(R.symbol[R.known_target == 1])
leave = [g for g in shipped if g not in new_top]; enter = [g for g in new_top if g not in shipped]
moves = sorted(((g, rank_old[g], rank_new[g]) for g in shipped if g in new_top), key=lambda t: t[2] - t[1])
L_ = ["# Shipped top 100 with vs without the gut layer (report only; production settings; baseline reproduces the shipped list exactly)", "",
      f"- Shared genes: {100 - len(leave)}/100; same top 10: {new_top[:10] == shipped[:10]}",
      f"- Known training targets in top 100: {len(lab_sym & set(shipped))} → {len(lab_sym & set(new_top))}",
      f"- Leave ({len(leave)}), with new rank: " + ", ".join(f"{g} ({rank_new.get(g)})" for g in leave),
      f"- Enter ({len(enter)}), with old rank: " + ", ".join(f"{g} ({old_full.get(g)})" + ("★" if g in lab_sym else "") for g in enter),
      "- Biggest risers within the list: " + ", ".join(f"{g} {o}→{n}" for g, o, n in moves[:10]),
      "- Biggest fallers within the list: " + ", ".join(f"{g} {o}→{n}" for g, o, n in moves[::-1][:10]),
      "", "| rank | shipped | with gut layer |", "|---|---|---|"] + [f"| {i + 1} | {shipped[i]} | {new_top[i]} |" for i in range(20)]
L_ += ["", "★ = training label."]
out = Path(__file__).parent / "shipped_diff.md"; out.write_text("\n".join(L_) + "\n"); print("\n".join(L_))
