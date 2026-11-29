# IBD Target Discovery from Single-Cell Data and Geneformer

**Imperial BioHack 2026, Helical track. Team *la presión*.**

This repository contains a reproducible pipeline that ranks every gene in the IBDverse terminal-ileum single-cell atlas (300,000 cells,
343 donors) as a candidate drug target for ileal Crohn's disease. It combines donor-level transcriptomics, ligand–receptor context and the
Geneformer foundation model.

---

## Executive summary

**Problem.** The brief was to nominate and rank 100 drug targets for inflammatory bowel disease, focusing on fibroblasts and macrophages.
- The ranking had to be driven by the data and a biological foundation model, not by existing target databases.
- It also had to cover both known and novel targets.

**Approach.** We built a general target-discovery pipeline rather than a hand-curated list.
- **One command, no gene named in the code.** A single run ranks all genes, and every inclusion, exclusion and ordering comes from a learned
  score plus general rules.
- **Disease-agnostic.** The disease, atlas, cell types and list length are configuration, so the same code runs for another disease or
  dataset.
- **Evidence is used for labels only.** External clinical evidence (Open Targets) defines training labels and never enters the features.
  An automated circularity test stops the run if it ever does.
- **Validated out of fold.** Every gene is scored by a model that never saw its own label or its gene family.

**Result.** The pipeline recovers held-out known IBD drug targets at **4× the rate of a differential-expression baseline and 34× random**.

| Validation (held-out targets, 20 seeds, 95% interval) | This pipeline | DE baseline | Random |
|---|---|---|---|
| Recall@100 of held-out IBD drug targets | **0.235** [0.175, 0.294] | 0.059 | 0.007 |
| Ulcerative-colitis targets never used in training (18) | **0.28** (5/18; p ≈ 10⁻⁷) | – | 0.007 |
| KEGG "Inflammatory bowel disease" genes in the top 100 | **8/46** (FDR 3 × 10⁻⁹) | 2/46 | – |

- **Disease-specific, not generic druggability.**
  - Recovery is high for held-out immune-mediated indications: psoriasis 0.50, UC 0.28, asthma 0.18, RA 0.15.
  - It's near random for non-immune controls: Alzheimer's 0.04, type 2 diabetes 0.09, schizophrenia 0.
- **Known and novel.** 10 of the top 100 are current IBD drug targets (e.g. TNF, IL1B, IL6, ICAM1, CXCR1/2, S1PR1); the other 90 are not.
- **Biology covered.** The list spans cytokine signalling, leukocyte trafficking and adhesion, chemokine recruitment, innate sensing,
  complement, myeloid checkpoints and tissue remodelling.

**Honest limits.**
- **Geneformer's measured contribution is not significant:** recall@100 changes by +0.010 [−0.059, +0.074] when all Geneformer features
  are removed.
- **In-silico perturbation was excluded.** Overexpression (pretrained and fine-tuned) failed its pre-registered control, so it plays no
  part in the ranking.
- **The list is mostly ligands and receptors,** because the training targets are. 98 of the top 100 are secreted or membrane proteins.
- **Some targets need activating, not blocking.** About 15 of the 100 are immune "brakes"; LILRB2, the example target, is one of them.
- **Transcript is not protein.** All features come from RNA, and the scope is ileal Crohn's disease only.

---

## Pipeline

```
 IBDverse atlas (300k cells, 343 donors)                      Open Targets: IBD drug programmes
        │                                                                │  (labels only)
        ▼                                                                ▼
 S1 Gene universe ── expressed in focus cells?          S3 Labels: phase ≥2, selective, non-agonist,
        │             (≥10 CPM or ≥5% detection)            disease-focused, not common-essential
        ▼                                                    → 48 targets, graded by clinical stage
 S2 Features (features/*.csv, data and model only)                        │
    • donor-level pseudobulk DESeq2 (inflamed / uninflamed / healthy)     │
    • expression level and cell-type specificity                         │
    • ligand–receptor partner expression in focus cells (OmniPath)       │
    • protein class / localisation (PANTHER, systematic)                 │
    • Geneformer: per-cell-type disease-axis association                 │
      + in-fold gene-embedding similarity                                │
        │                                                                │
        └──────────────► circularity test (evidence never a feature) ◄────┘
                                        │
                                        ▼
 S4 Positive-unlabelled bagged logistic regression, family-grouped CV, out-of-fold score for every gene
                                        │
                                        ▼
 S5 General filters (public sources; removed or flagged, with a stated reason) → S6 validation gate → S7 ranked list + report
```

| Stage | Method | Why |
|---|---|---|
| **Data** | 69,005 focus cells: fibroblasts, four macrophage states and two monocyte states | Monocytes are included because recruited monocytes replace resident macrophages in inflamed ileum. |
| | Pseudobulk per donor (≥10 cells); DESeq2 adjusted for cohort, sex, age and cell count; replication across discovery and replication cohorts | The donor, not the cell, is the unit of replication. |
| **Foundation model** | Geneformer `gf-12L-40M-i2048-CZI-CellxGene` embeds every focus cell | — |
| | A healthy→inflamed axis between donor centroids classifies held-out donors (AUC 0.815–0.834) | Uninflamed Crohn's donors fall between the two, so the axis captures a graded disease state. |
| | Each gene's correlation with the axis is a feature, as is its pretrained-embedding similarity to training targets, computed in-fold | — |
| **Labels** | Open Targets `drugAndClinicalCandidates` for Crohn's disease + IBD | Programmatic only, no hand-curated list. |
| | Five general rules, each with a stated reason | No drug or gene is named. |
| | Weights 1.0 / 0.8 / 0.6 for approved / phase 3 / phase 2 | The most established targets should rank highest. |
| **Learner** | Positive-unlabelled bagging (unlabelled ≠ negative); L2 logistic regression with C chosen by nested CV; 5-fold CV grouped by PANTHER gene family | Paralogues never sit on both sides of a split. |
| **Filters** | 13 rules from public sources (HGNC, DepMap, HPO, MGI) | — |
| | A rule removes genes only if its hits are *not* enriched for known targets; otherwise it flags them, and they keep their rank | 18,701 genes removed, none of them a known target. |
| **Validation** | Random and DE baselines; held-out indications; partner-shuffle and ribosomal negative controls; rank stability over seeds | Every design choice was kept only if held-out recall improved. |

**Example target, selected by rule rather than by hand: LILRB2 (rank 7).**
- **Selection rule:** the highest-ranked gene that is not a training label, passes every filter, and has above-median support from both the
  atlas and Geneformer.
- **Evidence:** its partner HLA-F rises in inflamed fibroblasts (z = 6.33), and LILRB2 tracks the ITGA4⁺ macrophage disease axis
  (ρ = 0.66).
- **Hypothesis:** fibroblast → macrophage inhibitory signalling.
- **Direction:** LILRB2 is an inhibitory receptor, so the therapeutic direction is agonism.

---

## Submission

| File | Contents |
|---|---|
| [`helical-ibd/outputs/top_100_ensembl.csv`](helical-ibd/outputs/top_100_ensembl.csv) | **Final submission:** `rank, ensembl_id` (100 genes) |
| [`helical-ibd/outputs/top_100.csv`](helical-ibd/outputs/top_100.csv) | The same list with gene symbols |
| [`helical-ibd/outputs/ranking_full.csv`](helical-ibd/outputs/ranking_full.csv) | Every scored gene: score, spread across seeds, bucket, filter reasons and flags |
| [`helical-ibd/outputs/gate_report.md`](helical-ibd/outputs/gate_report.md) | Validation gate: all settings, ablations, controls and confidence intervals |
| [`RATIONALE.md`](RATIONALE.md) · [`helical-ibd/RATIONALE_SHORT.md`](helical-ibd/RATIONALE_SHORT.md) | Biological rationale (full and half-page versions) |
| [`helical-ibd/METHOD.md`](helical-ibd/METHOD.md) | Method, stage by stage |
| [`helical-ibd/results/final_list_annotated.md`](helical-ibd/results/final_list_annotated.md) | Top 100 annotated after ranking: function, IBD status, flags. Not used in scoring |
| [`helical-ibd/pipeline/experiments/TEAM_SUMMARY.md`](helical-ibd/pipeline/experiments/TEAM_SUMMARY.md) | Post-freeze experiments: directional cross-talk, protein-class split, partner shuffle (report only) |

The submitted list is tagged **`v2-final`**.

## Reproduce

The committed outputs were produced with Python 3.10 and the pinned versions in `helical-ibd/pipeline/requirements.txt`. With those
versions, `run.py` regenerates `top_100.csv` exactly. Newer library versions can change the cross-validation folds and so the exact ranking.

```bash
python3.10 -m venv .venv310 && source .venv310/bin/activate
pip install -r helical-ibd/pipeline/requirements.txt          # if PyYAML 5.4.1 fails to build, PyYAML 6 gives identical results

python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml   # ranking + report (~20 s)
python helical-ibd/pipeline/gate.py                                            # validation gate, 20 seeds
python helical-ibd/pipeline/test_circularity.py                                # leakage tests (3 × PASS)
```

- The feature tables in `helical-ibd/features/` are committed.
- Public reference files (HGNC, PANTHER, OmniPath, HPO, MGI) and Open Targets queries download on first run.
- The raw atlas (`.h5ad`, about 2.1 GB) is only needed to rebuild features; see [`helical-ibd/README.md`](helical-ibd/README.md).

## Repository layout

```
helical-ibd/
  pipeline/     run.py, config.yaml, labels.py, learner.py, filters.py, gate.py, report.py, feature builders, experiments/
  features/     one CSV per feature module (ensembl_id + numeric columns); universe.csv = gene index and expression bucket
  outputs/      submission files, full ranking, gate report, filter audit
  results/      analyses supporting the rationale (foundation-model controls, functional checks, figures)
  team/         coordination log (STATUS.md, REVIEWS.md, handoffs)
  *.md          design documents: NORTH_STAR, BUILD_PLAN, PRINCIPLES, JUDGE_NOTES, METHOD
archive/v1/     first submission (42.94/100), kept for reference; v2 was rebuilt from scratch in response to judge feedback
```

## Team

- Edward Peng
- Harrish Shivakumar
- Kang Rui Li
- Hannah (duckaguar)

Built with Claude Code and Devin as coding agents, alongside the Helical platform and the Amass API.

## Acknowledgements

Thanks to Helical and the Imperial BioHack organisers, and to the authors of the IBDverse atlas, Geneformer, Open Targets, PANTHER, OmniPath,
HGNC, HPO and MGI.

A note from the team: [`helical-ibd/team/thanks_guys.txt`](helical-ibd/team/thanks_guys.txt).

*ducks was here, hi guys*
