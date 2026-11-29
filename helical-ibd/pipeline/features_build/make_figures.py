"""P4: figures for the demo video and rationale (BUILD_PLAN Hannah checklist). Owner: Hannah. Reads outputs only; rerun after the final run.

  fig1_feature_importance.png   sum |standardised coef| per feature file (what drives the ranking)
  fig2_gate_ladder.png          out-of-fold recall@100 with 95% CI: random, DE baseline, atlas -> +protein class -> +cross-talk ->
                                production, and production WITHOUT Geneformer (the model-use ablation, shown whatever it says)
  fig3_foundation_model_tests.png  the pre-registered perturbation controls (zero-shot FM-2, fine-tuned FM-4): AUROC known targets vs
                                matched random genes per cell type, with 95% CI; plus the fine-tuned model's held-out disease-state AUROC
  fig4_disease_axis.png         Geneformer healthy -> inflamed axis: donor-level scores by condition per focus label (v1 axis.py output)

Usage: python make_figures.py [--out helical-ibd/results/figures]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "helical-ibd/outputs"
INK, MUTED, ACCENT, GOOD, WARN = "#1f2933", "#9aa5b1", "#3d5afe", "#2e7d32", "#c62828"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "figure.dpi": 150})


def fig_importance(dst: Path):
    fi = pd.read_csv(OUT / "feature_importance.csv", index_col=0)
    s = fi.coef.abs().groupby(fi.file).sum().sort_values()
    lab = {"protein_class": "Protein class (PANTHER)", "crosstalk": "Ligand-receptor cross-talk", "atlas_expression": "Atlas expression",
           "atlas_de": "Atlas DE (donor pseudobulk)", "geneformer_axis": "Geneformer disease axis",
           "geneformer_gene_embedding (in-fold similarity)": "Geneformer gene similarity (FM-1)",
           "geneformer_gene_embedding_pca16": "Geneformer gene PCs (FM-1)"}
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    cols = [ACCENT if "geneformer" in k else INK for k in s.index]
    ax.barh([lab.get(k, k) for k in s.index], s.values, color=cols)
    ax.set_xlabel("sum of |standardised coefficient|")
    ax.set_title("What drives the ranking (blue = Geneformer)", loc="left", fontsize=11)
    fig.tight_layout(); fig.savefig(dst); plt.close(fig)


def fig_ladder(dst: Path):
    g = pd.read_csv(OUT / "gate_results.csv")
    # final (JCUA) design: protein class is not in production, so the ladder shows production and its two ablations
    want = [("random (expected)", "Random"), ("DE baseline: pooled focus DESeq2", "DE baseline"),
            ("atlas only (expression + DE)", "Atlas only"), ("PRODUCTION minus the cross-talk file (", "Production − cross-talk"),
            ("PRODUCTION minus ALL Geneformer", "Production − Geneformer"), ("PRODUCTION (config)", "Production")]
    rows = []
    for key, name in want:
        m = g[g.setting.str.startswith(key)]
        if len(m):
            rows.append((name, m.iloc[0]))
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    for i, (name, r) in enumerate(rows):
        c = ACCENT if name == "Production" else (MUTED if name in ("Random", "DE baseline") else INK)
        ax.bar(i, r.recall_at_k, color=c)
        if pd.notna(r.get("recall_at_k_lo")):
            ax.errorbar(i, r.recall_at_k, yerr=[[r.recall_at_k - r.recall_at_k_lo], [r.recall_at_k_hi - r.recall_at_k]], color=INK, capsize=3, lw=1)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels([n for n, _ in rows], rotation=25, ha="right")
    ax.set_ylabel("held-out targets in top 100 (recall)")
    ax.set_title("Out-of-fold, gene-family-grouped validation (95% CI)", loc="left", fontsize=11)
    fig.tight_layout(); fig.savefig(dst); plt.close(fig)


def fig_fm_tests(dst: Path):
    z = pd.read_csv(ROOT / "helical-ibd/results/fm2/oe_control_summary.csv").assign(readout="zero-shot (FM-2)")
    f = pd.read_csv(ROOT / "helical-ibd/results/fm4/fm4_oe_summary.csv").assign(readout="fine-tuned (FM-4)")
    T = pd.concat([z, f], ignore_index=True)
    types = list(dict.fromkeys(T.cell_type))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.2, 3.3), gridspec_kw={"width_ratios": [2, 1]})
    for j, (rd, c) in enumerate((("zero-shot (FM-2)", MUTED), ("fine-tuned (FM-4)", ACCENT))):
        t = T[T.readout == rd].set_index("cell_type").reindex(types)
        x = [i + (j - 0.5) * 0.3 for i in range(len(types))]
        a1.errorbar(x, t.auroc, yerr=[t.auroc - t.auroc_lo, t.auroc_hi - t.auroc], fmt="o", color=c, capsize=3, label=rd)
    a1.axhline(0.5, color=WARN, lw=1, ls="--"); a1.set_xticks(range(len(types)))
    a1.set_xticklabels([t.replace("Macrophages ", "Mac ").replace("Monocytes ", "Mono ") for t in types])
    a1.set_ylabel("AUROC: known targets vs random"); a1.set_ylim(0.3, 0.8); a1.legend(frameon=False, fontsize=8)
    a1.set_title("Single-gene overexpression (both FAIL the pre-set rule)", loc="left", fontsize=10)
    a2.bar(range(len(types)), f.set_index("cell_type").reindex(types).axis_heldout_auroc, color=GOOD)
    a2.axhline(0.5, color=WARN, lw=1, ls="--"); a2.set_ylim(0.4, 1.0); a2.set_xticks(range(len(types)))
    a2.set_xticklabels(["Fib", "Mac", "Mono"]); a2.set_ylabel("held-out AUROC")
    a2.set_title("Fine-tuned: healthy vs inflamed", loc="left", fontsize=10)
    fig.tight_layout(); fig.savefig(dst); plt.close(fig)


def fig_axis(dst: Path):
    d = pd.read_csv(ROOT / "archive/v1/helical-ibd/results/axis_donor_scores.csv")
    labs = [l for l in ["Fibroblasts", "Macrophages CD163-hi", "Macrophages CD163-lo"] if l in set(d.label)]
    conds = ["Healthy", "CD_uninflamed", "CD_inflamed"]
    fig, axs = plt.subplots(1, len(labs), figsize=(8.2, 3.0), sharey=True)
    for ax, l in zip(axs, labs):
        t = d[d.label == l]
        ax.boxplot([t[t.condition == c].axis_score_loo.dropna() for c in conds], widths=0.6, showfliers=False,
                   medianprops={"color": ACCENT}, boxprops={"color": INK}, whiskerprops={"color": INK}, capprops={"color": INK})
        ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["Healthy", "CD unifl.", "CD infl."], fontsize=8); ax.set_title(l, fontsize=10)
    axs[0].set_ylabel("Geneformer axis score\n(held-out donor; 0 healthy, 1 inflamed)")
    fig.suptitle("Geneformer embeddings separate disease states per cell type", x=0.01, ha="left", fontsize=11)
    fig.tight_layout(); fig.savefig(dst); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "helical-ibd/results/figures"))
    o = Path(ap.parse_args().out); o.mkdir(parents=True, exist_ok=True)
    for fn, name in ((fig_importance, "fig1_feature_importance.png"), (fig_ladder, "fig2_gate_ladder.png"),
                     (fig_fm_tests, "fig3_foundation_model_tests.png"), (fig_axis, "fig4_disease_axis.png")):
        fn(o / name); print("wrote", o / name)


if __name__ == "__main__":
    main()
