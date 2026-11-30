# IBD Target Discovery from Single-Cell Data and Geneformer

A reproducible pipeline that ranks genes as candidate drug targets. It combines donor-level single-cell transcriptomics, ligand–receptor
context and the Geneformer foundation model. This repository applies it to ileal Crohn's disease, using the IBDverse terminal-ileum atlas
(300,000 cells, 343 donors).

It was built for the Helical track of Imperial BioHack 2026.

> **Research use only.** The output is a list of hypotheses for follow-up, not validated targets or medical advice.

## How it works

```
 Single-cell atlas                          Open Targets drug programmes
        │                                              │
        ▼                                              ▼
 Features for every gene                         Training labels
   • expression and specificity                  (never used as features)
   • donor-level differential expression               │
   • ligand–receptor partner expression                │
   • Geneformer disease axis and embeddings            │
        │                                              │
        └───────────────► leakage check ◄──────────────┘
                                │
                                ▼
          Positive-unlabelled model, scored out of fold
                                │
                                ▼
              General filters → ranked list + report
```

- **No hand-picked genes.** Ranking comes from a learned score and general rules.
- **Evidence is used only for labels.** The run stops if the leakage check finds evidence in the features.
- **Out-of-fold scores.** Each gene is scored by a model that saw neither its label nor its gene family.
- **Config-driven scoring.** Disease IDs, label rules and list length are set in one file.
  [Adapting it](#adapt-it-to-another-dataset) to another atlas also means rebuilding the features.

The full method is in [`helical-ibd/docs/METHOD.md`](helical-ibd/docs/METHOD.md).

## Results

We hid whole gene families during training and counted how many of their known IBD targets ranked in the top 100. This check covers the
14,262 genes expressed in focus cells, before filtering. The final list covers the whole atlas after filtering, where recall@100 is 0.194 across
all 48 labelled targets.

| Method | Recall@100 (34 targets) |
|---|---|
| **This pipeline** | **0.235** [0.175, 0.294] |
| Differential-expression baseline | 0.059 |
| Random | 0.007 |

The value is the mean of 20 cross-validation seeds. The interval covers the central 95% of seeds, so it shows sensitivity to how the data is
split, not uncertainty across patient cohorts.

- **Held-out disease:** 5 of 18 focus-expressed ulcerative colitis targets that weren't training labels rank in the same top 100 (0.28,
  p ≈ 10⁻⁷). The final list includes 4 held-out ulcerative colitis targets.
- **Other immune diseases:** recall is 0.50 for psoriasis, 0.18 for asthma and 0.15 for rheumatoid arthritis.
- **Non-immune controls:** recall is lower: 0.09 for type 2 diabetes, 0.04 for Alzheimer's disease and 0 for schizophrenia. Type 2 diabetes
  is still 13 times above random, so the signal is not purely immune-specific.
- **Pathways:** the top 100 includes 8 of 46 KEGG IBD-pathway genes (FDR 3 × 10⁻⁹), against 2 for the baseline.
- **Known and unlabelled genes:** 10 of the top 100 are known targets under our label rules. The other 90 are unlabelled, which doesn't mean
  they have never been studied.

### Limitations

- **Geneformer gave no measurable gain.** Adding its features changed recall@100 by +0.010 [−0.059, +0.074]. Overexpression tests failed
  their pre-set control and are not used in the score.
- **Partner features help, but specific pairs are unproven.** Adding them raised recall@100 by 0.125, but shuffled partner networks kept most
  of the gain. Don't read individual pairs as the reason a gene ranks highly.
- **Few labels.** With 34 trainable targets, small differences between models can't be detected.
- **Narrow target classes.** 99 of the top 100 genes are annotated as ligands or receptors, reflecting the training labels.
- **No direction of effect.** About 15 of the top 100 may need activating rather than inhibiting. See the
  [review](helical-ibd/results/review/direction_of_effect.md).
- **RNA only, ileum only.** Protein levels and other tissues are not measured.

### Example: LILRB2 (rank 7)

A rule selects the example: the highest-ranked gene that isn't a training label, has no filter flag, and has above-median support from both
the atlas and Geneformer. LILRB2 is an inhibitory receptor, so the hypothesis is **activation, not blockade**. Its partner HLA-F rises in
inflamed fibroblasts (z = 6.33), but this doesn't show that the two proteins interact in tissue. See the
[evidence table](helical-ibd/outputs/example_target.md).

## Quick start

You need **Python 3.10** and an internet connection for the first run. The feature tables are included, so you don't need the atlas. Run
these commands from the repository root:

```bash
git clone https://github.com/kang6002/ImperialBioHack.git
cd ImperialBioHack
python3.10 -m venv .venv
source .venv/bin/activate
pip install -r helical-ibd/pipeline/requirements.txt

python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml
```

This writes the ranking and report to `helical-ibd/outputs/`, replacing the copies there. The model takes under a minute; the first run takes
longer because it downloads public reference data.

| Command | What it does |
|---|---|
| `python helical-ibd/pipeline/test_circularity.py` | Runs the leakage tests |
| `bash helical-ibd/pipeline/check_reproducibility.sh` | Re-runs the pipeline in a temporary copy and compares the top 100 |
| `python helical-ibd/pipeline/gate.py` | Runs the full validation (20 seeds; slow) and overwrites the gate report |
| `python helical-ibd/pipeline/run.py --refresh-labels` | Rebuilds the labels from Open Targets, which can change the ranking |

**Use the pinned versions.** Newer pandas and scikit-learn versions produced a different ranking in our tests. Public databases also change,
so a run with fresh downloads may differ over time.

## Outputs

| File in `helical-ibd/outputs/` | Contents |
|---|---|
| [`top_100.csv`](helical-ibd/outputs/top_100.csv) | Top 100: rank and gene symbol |
| [`top_100_ensembl.csv`](helical-ibd/outputs/top_100_ensembl.csv) | The same list with Ensembl IDs. This is a saved copy that `run.py` doesn't update |
| [`ranking_full.csv`](helical-ibd/outputs/ranking_full.csv) | Every scored gene, with its score, filter decision and flags |
| [`report.md`](helical-ibd/outputs/report.md) | Run report |
| [`gate_report.md`](helical-ibd/outputs/gate_report.md) | Validation, ablations and controls |
| [`filter_audit.csv`](helical-ibd/outputs/filter_audit.csv) | What each of the 11 filter rules did, and why |

There is also an [annotated top 100](helical-ibd/results/final_list_annotated.md). Its annotations were added after ranking and don't affect
the scores.

## Adapt it to another dataset

**Add a feature:** put a CSV in `helical-ibd/features/` with `ensembl_id` and numeric columns. The next run picks it up automatically. See the
[feature guide](helical-ibd/features/README.md).

**Use another disease or atlas:**
1. Set the disease IDs and label rules in [`config.yaml`](helical-ibd/pipeline/config.yaml).
2. Rebuild the feature tables. The builders in `pipeline/features_build/` contain IBDverse cell-type and condition names, so edit those first.
3. Choose phenotype terms for the direction-of-effect filter, and rebuild the composition table, as set in
   [`filters.yaml`](helical-ibd/pipeline/filters.yaml).
4. Run `run.py --refresh-labels`, then validate with `gate.py`. Don't assume the IBD results carry over.

Data download and feature-building steps are in [`helical-ibd/README.md`](helical-ibd/README.md).

## Repository layout

```
helical-ibd/
├── pipeline/     scoring, labels, filters, validation and feature builders
├── features/     input feature tables
├── outputs/      ranked lists and reports
├── analysis/     supporting analyses, including negative results
├── results/      data and results behind the features and reports
├── docs/         method, biological rationale and presentation
└── team/         a note from the team
```

Further reading: [biological rationale](helical-ibd/docs/RATIONALE.md) ([short version](helical-ibd/docs/RATIONALE_SHORT.md)) and
[follow-up experiments](helical-ibd/pipeline/experiments/SUMMARY.md).

## Team

- Edward Peng
- Harrish Shivakumar
- Kang Rui Li
- Hannah Lee

Built with Claude Code and Devin as coding agents, alongside the Helical platform and the Amass API.

## Acknowledgements

Thanks to Helical and the Imperial BioHack organisers, and to the authors of the IBDverse atlas, Geneformer, Open Targets, PANTHER, OmniPath,
HGNC, HPO, MGI and DepMap. Their data and models have their own terms of use.

A note from the team: [`helical-ibd/team/thanks_guys.txt`](helical-ibd/team/thanks_guys.txt).
