# v2 prototype findings: what actually predicts known IBD targets in our data

*Kang (with Claude), Sun 29 Nov. Quick prototypes run on the **v1 archived outputs** to inform Ed's PSRC decision gate and the add-on order.
These are evidence for design choices, not the production pipeline. Scripts: `analysis/prototypes/`. Results: `results/prototype/`.*

## TL;DR
1. **Training data:** 102 known IBD targets (specific inhibitor, phase ≥2); **76 are expressed in focus cells** (14 approved, 16 phase 3, 46 phase 2). Enough to train on.
2. **DE alone doesn't find targets.** The core DE + Geneformer-axis features give AUROC 0.72 and ~4% of hidden targets in the top 100. DE features get *negative* weights.
3. **A1 (protein class) and A5 (cross-talk) are the big wins.** All useful features together: **AUROC 0.86, 24% of hidden targets in the top 100** (random: 0.7%).
4. **Honest caveat:** protein class alone (no IBD data) gets much of the gain, but **our atlas data adds +46% top-100 recall and +66% for the important (approved) targets**.
5. **The Geneformer disease axis adds ~nothing once the other features are in.** A2 (gene embedding) and/or the knockout feature are needed for "model use".
6. **The richer model hasn't plateaued at 61 positives,** so more labels would help. The best free source is targets from related immune diseases (down-weighted).

## 1. Training labels
- Positives = specific inhibitor drug at phase ≥2 in IBD (OT ∪ curated recent, from `archive/v1/.../prior_clinical.csv`), not agonist-only: **102 genes**.
- **All 102 are in the atlas gene list**; 92% are expressed ≥1 CPM somewhere, and **76 (75%) are expressed ≥5 CPM in a focus cell state** (approved 14/16, phase 3 16/19, phase 2 46/67). Only 60 pass the DE expression filter, so **expression-level features must cover genes without a DE result.**
- **The 26 not expressed in focus cells are of two kinds:**
  - **T-cell-acting real targets** the data can't see: IL23R, CCR9, IL12A, S1PR5, IL13, IL21, IL17A, IFNG, KLRK1, PDCD1, CD40LG, TLR9. State this as a limitation.
  - **Label noise** from drugs trialled in IBD patients for other reasons: CNR1, ATP4A/B (PPIs), SLC6A2/3/4 (antidepressants), SLC5A2 (SGLT2), OPRK1/OPRD1, TPH1/2, NTSR1, REN.
- **Rule:** train only on positives expressed in the target tissue/cells. A general rule removes the noise without hand curation (J1).

## 2. Learning curve, core features (9: DE inflamed vs healthy, uninflamed vs healthy, inflamed-state DE, replication, expression, specificity, Geneformer axis)
| Training positives | AUROC | Hidden targets in top 100 |
|---|---|---|
| 15 | 0.64 | 4.0% |
| 30 | 0.68 | 3.1% |
| 46 | 0.72 | 4.2% |
| 61 | 0.72 | 4.4% |

- **It plateaus at ~46 positives, so the features, not the labels, are the limit.**
- **DE-only: AUROC 0.57**, recall 0.4% (≈ the leaderboard DE baseline). **Geneformer axis alone: AUROC 0.66**, recall 5.6%.
- **Weights:** expression level +0.81, Geneformer axis +0.45; DE significance −0.28, inflamed-state DE −0.34, specificity −0.34. Known targets are well-expressed, broadly expressed, and **not** the most up-regulated genes.

## 3. Candidate features (each added to the core; 30 repeated splits; 20% of targets held out)
| Feature (≈ PSRC add-on) | AUROC | Hidden targets in top 100 | Importance-weighted\* | Better than core in | Verdict |
|---|---|---|---|---|---|
| Core (9) | 0.72 | 4.4% | 3.0% | — | — |
| **A1 protein class + location + ubiquity** (HGNC families; OT/UniProt location; tau) | **0.83** | **19.8%** | 13.5% | 97% of splits | **keep (strongest)** |
| **A5 cross-talk** (OmniPath ligand–receptor: is ligand/receptor, partner expression and DE in focus cells) | **0.82** | **10.9%** | 8.4% | 93% | **keep** |
| Upstream-driver score (mean DE of OmniPath downstream targets) | 0.77 | 4.2% | 3.2% | 90% | modest, AUROC only |
| A10-like donor consistency (fraction of inflamed donors above the healthy 75th pct) | 0.71 | 3.8% | 2.6% | 60% | **drop** |
| A9 co-expression degree (inflamed focus pseudobulk) | 0.74 | 5.1% | 3.4% | 77% | marginal |
| **All of the above** | **0.86** | **24.0%** | **18.4%** | 97% | best |
| *Random* | *0.50* | *0.7%* | — | — | — |

\*Approved 3×, phase 3 2×, phase 2 1×, as a proxy for the judges' "most important targets" in ranking quality (J5).

## 4. Controls: is it our data, or generic druggability?
| Model | AUROC | Top-100 recall | Weighted |
|---|---|---|---|
| A1 only (**no atlas/Geneformer data**) | 0.85 | 16.4% | 11.1% |
| Data only (everything except A1) | 0.84 | 9.3% | 8.2% |
| **All** | **0.86** | **24.0%** | **18.4%** |
| All minus the Geneformer axis | 0.87 | 22.9% | 16.8% |

- **A1 captures tractability** ("what any drug target looks like"). It's legitimate and disease-agnostic (not a disease prior, so J2 is OK), but alone it isn't IBD-specific.
- **Our atlas data decides which tractable genes matter in IBD:** +46% top-100 recall and **+66% for important targets**. That's the rationale's data-use story.
- **The Geneformer axis is redundant once the rest is in.** For J6 "model use", **A2 (gene embedding) and the in-silico knockout must carry real weight.** Test them the same way and report honestly.

## 5. Should we get more labels?
Learning curve of the full model (28 features, 40 repeats):

| Training positives | 15 | 30 | 46 | 61 |
|---|---|---|---|---|
| AUROC | 0.67 | 0.78 | 0.84 | **0.86** |
| Top-100 recall | 13% | 16% | 19% | **22%** |

- **Still rising, so more positives should help.**
- **Proposed (free, programmatic):** add clinical targets of related immune diseases (RA, psoriasis, ankylosing spondylitis, SLE, MS, atopic dermatitis) from Open Targets at **reduced weight (~0.3)**. Judge success only on held-out **IBD** recall. Risk: drift towards generic immune targets (e.g. IL-17 works in psoriasis but worsens CD), which the A4 direction gate handles.
- **Not recommended:** Amass for labels (low yield: the recency check found 2 genes for 135 credits; drug→gene links are often missing; manual mapping breaks J1).

## 6. DE contrasts and replication (Kang's assessment)
- **Inflamed vs healthy:** core. **Inflamed vs uninflamed ("flare")** and **uninflamed vs healthy ("trait")** = PSRC A3: test as continuous features, never thresholded.
- **Uninflamed vs healthy is underpowered** (fibroblasts: 1 gene at padj < 0.05) and possibly treatment-confounded.
- **Replication = a soft feature, never a hard filter.** Chance "replication" is ~0.5% per file.

## 7. DE baseline reproduced (for the gate's "DE baseline" setting)
- Pooled focus cells, inflamed vs healthy, DESeq2 (~cohort + sex + age), top 100 = log2FC ≥ 1 ranked by padj (`results/prototype/top100_de_baseline.csv`).
- **Only 6 known IBD clinical targets** (PDE4B, JAK3, PTGS2, CSF2RB, CXCR2, IL1B).
- **88/100 genes are highest in the neutrophil-like cells** (composition), mostly effectors: interferon response, chemokines, stress genes.
- Consistent with the leaderboard baseline (overlap 0.7/35, ~2 hits).

## Reproduce
```bash
mkdir -p helical-ibd/results/prototype/ext && cd helical-ibd/results/prototype/ext
curl -sS -o lr.tsv "https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=yes&format=tsv"
curl -sS -o signal.tsv "https://omnipathdb.org/interactions?datasets=omnipath,collectri&genesymbols=yes&fields=is_stimulation,type&format=tsv"
cd - && .venv/bin/python helical-ibd/analysis/prototypes/learning_curve.py      # base features + base learning curve (writes features.csv)
.venv/bin/python helical-ibd/analysis/prototypes/build_features.py              # adds A1/A5/driver/consistency/centrality (queries OT for locations)
.venv/bin/python helical-ibd/analysis/prototypes/compare_features.py            # the comparison + controls
```
Inputs: `archive/v1/helical-ibd/results/` (DE, axis, celltype_cpm, prior_clinical), `data/processed/` (pseudobulk), `data/external/hgnc_complete_set.txt`.
