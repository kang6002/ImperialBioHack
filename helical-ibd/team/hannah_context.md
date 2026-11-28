# Hannah's work: full context for handover (Claude Code → Devin)

Everything Hannah has done on the Helical IBD track (stream **2A, "our data"**), in enough detail for a new agent to continue
without the original chat. Written Sat 28 Nov 2026 ~22:30. **Read with:** `../METHOD.md` (how the ranking works, authoritative),
`../WORKFLOW.md` (plan), `STATUS.md` (log, newest first), `REVIEWS.md` (critiques of this work), `TRACKER.md` (one-page status).

---

## 0. TL;DR for the next agent

- **Done:**
  - A1 pseudobulk DE (to spec);
  - abundance + marker tables (first pass);
  - Helical Geneformer embedding of the 69k focus cells;
  - A2 disease-axis scores (standalone file; **ITGA4+ excluded from the score** since ~23:50);
  - **A2b data-only ranking** (`data_only_rank.csv`, no priors);
  - **A3 KO candidate list** (`ko_candidates.csv`);
  - **A4:** deletion pilot + readout check **negative**; overexpression gate **passed**; per-gene OE screen in healthy fibroblasts
    (§5.13);
  - **Three-section proposal** for the submission-1 combination (§5.14): A clinical (10) / B Ed's list minus bystanders (70) /
    C data + model novelty (20).
- **Not done (Hannah's stream), in priority order:**
  1. ~~A4 knockout screen~~: deletion doesn't work zero-shot. Optional: an OE screen in CD163-hi macrophages, where most OE hits'
     biology lives;
  2. ~~per-cohort NaN fix in `de.py`~~ **done (00:35)**;
  3. ~~ITGA4+ sensitivity run without `log_n_cells`~~ **done, and swapped (01:05)**: ITGA4+'s primary model drops the covariate.
     Fibro / CD163-hi / CD163-lo were checked and keep it (§7 item 5);
  4. `ambient_suspect` flag inside `de.py` outputs (it exists in `data_only_rank.py` only);
  5. focus-only abundance denominator;
  6. biology filters on the data-only list.

  Details in §7.
- **Update (~23:50, `top100.csv` deleted):** Ed deleted the combined (atlas + priors) ranking. The live list is
  `submission/top100_noatlas.csv` (priors only, with Ed's fibroblast/macrophage focus weighting). The data-only list overlaps it by
  7/100 (PDE4B, ICAM1, PLAU, IL1B, CD40, INHBA, CCR1). Ed: "Hannah's redone analysis will be combined later."
- **Hard rules:**
  - never commit `*.h5ad`, `data/`, `.venv/`, `.env` or files >50 MB;
  - join on **Ensembl ID**;
  - update `STATUS.md` at the end of every run with a `Stage:` line;
  - get a quote and an explicit human "yes" before any Helical job;
  - `rank.py` is Ed's: don't change ranking inputs without his decision.
- **`axis_scores_sct.csv` is intentionally not named `axis_scores.csv`.** `rank.py` auto-reads `results/axis_scores.csv`, and wiring the
  axis in as-is swaps 15 genes in the top 100. Hannah chose to keep it separate. Don't rename it.

---

## 1. Project, people, deadline

- **Goal:** a ranked top 100 Crohn's disease drug targets (`submission/top100.csv`, `rank,gene`) + ½-page rationale. The hidden
  answer list mixes genetic, clinical and experimental evidence. Scoring: hit recovery 50, functional coverage 25, rationale 25.
  We must beat the DE baseline.
- **Deadline:** Sun 29 Nov 12:00. Two submissions:
  - **Submission 1:** the CSV only.
  - **Submission 2:** CSV + demo video + rationale.
- **Repo:** `https://github.com/kang6002/ImperialBioHack`, track folder `helical-ibd/`.
- **Team:**
  - **Ed (Edward Peng):** `rank.py`, METHOD, TRACKER; makes the decisions.
  - **Kang (Kang Rui Li):** 2B priors, Amass; reviews.
  - **Hannah:** 2A atlas + Helical.
  - Harrish Shivakumar is also listed in the README.
- **Hannah's GitHub commits (author `duckaguar`):**
  - `ec4d009`: created the `helical-ibd/` folder (README, STATUS, .gitignore note).
  - `ac92cda`: WORKFLOW.md v1 + the "update STATUS with stage every run" rule.
  - `07f2981`: 2A first pass (DE at ≥20 cells, abundance, markers, embedding scripts).
  - `b68170f`: A1 DE re-run to spec; pooled groups removed from WORKFLOW A1.
  - `da9b081`: A2 disease axis (standalone `axis_scores_sct.csv`).
  - this commit: WORKFLOW/TRACKER/METHOD/STATUS fixes + this file.

---

## 2. Environment (Hannah's Mac) and how to rebuild it anywhere

| Thing | Where | Notes |
|---|---|---|
| Repo clone | `~/Documents/imperialbiohack` | `git pull` first; STATUS.md conflicts are common (see §8) |
| Working dir | `~/biohack-helical` | Scripts are developed in `analysis/` here and **copied** into the repo. The copies are identical as of this commit |
| Python venv | `~/biohack-helical/.venv` | Python 3.13.9, made with `uv` |
| Atlas | `~/biohack-helical/data/IBDverse_TI_atlas_300k_cells.h5ad` | 2.16 GB. Download URL is in WORKFLOW "Data" |
| Focus subset | `~/biohack-helical/data/focus_69k.h5ad` | 333 MB; rebuilt by `subset_focus.py` |
| Raw embedding | `~/biohack-helical/data/helical_runs/gf-12L-40M-i2048-CZI-CellxGene.npy` | 69,005 × 512 float32, 141 MB |
| Embedding + obs | `~/biohack-helical/results/embeddings_gf12L.h5ad` | 153 MB, gitignored; rebuilt by `attach_embedding.py` |
| 57-label profiles | `~/biohack-helical/data/label_profiles.npz` | 16 MB cache, built automatically by `profiles.py` on first use (one pass over the atlas) |

**Package versions used:** scanpy 1.13.0, anndata 0.13.4, pydeseq2 0.7.0, formulaic 1.2.2, statsmodels 0.15.0,
scikit-learn 1.9.1, scipy 1.18.1, numpy 2.5.5, pandas 3.1.1, h5py 3.16.0.

**Rebuild from scratch (any machine):**
```bash
uv venv .venv && uv pip install --python .venv/bin/python scanpy==1.13.0 pydeseq2==0.7.0 statsmodels scikit-learn
mkdir -p data && curl -fL -o data/IBDverse_TI_atlas_300k_cells.h5ad \
  https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad
.venv/bin/python helical-ibd/analysis/subset_focus.py data/IBDverse_TI_atlas_300k_cells.h5ad data/focus_69k.h5ad
.venv/bin/python helical-ibd/analysis/donor_counts.py data/IBDverse_TI_atlas_300k_cells.h5ad results/donor_counts.csv
.venv/bin/python helical-ibd/analysis/de.py --tier all --h5ad data/focus_69k.h5ad --out helical-ibd/results/de
.venv/bin/python helical-ibd/analysis/abundance_markers.py data/IBDverse_TI_atlas_300k_cells.h5ad data/focus_69k.h5ad helical-ibd/results
# embedding: download the .npy from the Helical run (section 3), then
.venv/bin/python helical-ibd/analysis/attach_embedding.py <npy> data/focus_69k.h5ad results/embeddings_gf12L.h5ad
.venv/bin/python helical-ibd/analysis/axis.py --emb results/embeddings_gf12L.h5ad --counts data/focus_69k.h5ad --out helical-ibd/results
.venv/bin/python helical-ibd/analysis/data_only_rank.py --res helical-ibd/results     # builds data/label_profiles.npz if missing
.venv/bin/python helical-ibd/analysis/ko_candidates.py --res helical-ibd/results --ed-ranking helical-ibd/results/ranked_full_noatlas.csv
```
Hannah ran the scripts from `~/biohack-helical` with relative `data/` and `results/` paths, and with `python -I`.
`axis.py` imports `excluded()` from `de.py`, so keep the two in the same folder.
**`rank.py` (Ed's) expects the atlas at `data/IBDverse_TI_atlas_300k_cells.h5ad` relative to the repo root** (for symbol→Ensembl).
To run it in another checkout, symlink `data/` there.

---

## 3. Helical platform (account, dataset, run)

- **Account:** Hannah's own Helical account (sign-in at `https://console.helical.bio/`; credentials are not in the repo).
  - **Balance at handover:** 32.217 credits (4.217 free, renewing 2026-12-01, + 28 paid). 1 credit = 1 USD.
  - **Spent so far:** 0.783 credits (one embedding).
  - Claude Code reached it through the `helical-platform` MCP plugin. Devin needs its own access to that account (ask Hannah);
    never put credentials in the repo.
- **Dataset:** `IBDverse_TI_focus_69k`, id **`1ab88eda-e7d2-4d4a-b97b-bb3b07903728`**.
  - 69,005 cells × 33,538 genes; `.X` raw int32 counts.
  - Registered metadata columns: `celltypeColumn=label`, `celltypeColumnLv2=category`, `diseaseColumn=condition`,
    `donorColumn=individual_id`, `sexColumn=sex`, `batchColumns=[cohort]`, donorCount 343.
  - Uploaded via `initiateDatasetUpload` → curl PUT (1 part) → `completeDatasetUpload` → `registerDataset`.
- **Embedding run:** model **`gf-12L-40M-i2048-CZI-CellxGene`** (Geneformer 12-layer, 40M, input 2048, CZI-CellxGene).
  - Run id **`mcp-2026-11-28T16-26-10-944Z-63gr32`**; artifact id `bd6f1349-0ae4-4144-9f5a-ecd1e9944fcb`
    (`gf-12L-40M-i2048-CZI-CellxGene.npy`, 141,322,368 bytes).
  - Quoted ≤0.7831 credits for 1 job; it ran in ~4 min (16:26 → 16:30 UTC).
  - To re-download: `downloadArtifact(artifactId)` returns a presigned URL that expires in ≤15 min; fetch it with curl.
- **Row order:** the `.npy` has no cell ids, so its rows were **assumed** to follow `focus_69k.h5ad` obs order.
  - Row count matches exactly.
  - kNN-15 label accuracy is 0.944 vs 0.193 chance (shuffled rows would be ~chance), so the alignment holds.
  - kNN condition accuracy is 0.608 vs 0.375 chance.
- **Helical workflow rule:** `trigger*` only queues a run and returns a price. `resolveConfirmation(approve)` is what spends credits,
  and needs an explicit human yes each time. Batch knockouts into **one** dataset and **one** job (~0.3 credit fixed fee per job).
  Rates: see `listModels`. For gf-12L-40M-*: 0.3/job + 7e-6/cell.

---

## 4. Data facts Hannah established

- **Atlas:** 300,000 cells × 33,538 genes; `X` float32 holding integer UMI counts.
  - `var_names` are symbols (Ensembl 93, unique); `var['gene_ids']` are Ensembl IDs (unique).
  - Biopsies are all terminal ileum.
- **`obs` columns:** `individual_id, sanger_sample_id, disease_status, ti_ses_inflamed, condition, sex, age_binned_10, cohort,
  category, label, atlas, biopsy_type, bead_version, bead_lot, chip_version, chip_lot, enzyme_lot_BLP, gem_lot, f2_f1_ratio`.
- **Exact strings:**
  - `condition` ∈ {`Healthy`, `CD_uninflamed`, `CD_inflamed`} (cells 104,694 / 87,463 / 107,843);
  - `cohort` ∈ {`Discovery`, `Replication`};
  - `label`: 57 values.
- **Donors:** 343 (H 232, U 47, I 64). Each donor has exactly one sex, age bin, cohort and condition.
  - Donors by cohort, Discovery / Replication: H 114/118, U 28/19, I 29/35.
  - `age_binned_10` ∈ {20, …, 70}.
- **Many labels are capped at exactly 5,742 cells**, which means donor-balanced subsampling. The 7 focus labels are kept in full.
  Non-focus labels in the same categories (cDC1, mast cells, endothelium, pericytes) are capped. **This biases any proportion whose
  denominator includes them** (Kang's review).
- **The 7 focus labels (69,005 cells):** Fibroblasts; Macrophages CCL3/4+ CXCL9/10+, CD163-hi, CD163-lo, ITGA4+;
  Monocytes S100A8/9+, SOD2+.
  - **Kang's QC:** "Monocytes S100A8/9+" and "SOD2+" are mostly **neutrophils** (77% / 61% FCGR3B+, 0% FCN1+). ITGA4+ is a
    DC + monocyte-like mix (46% DC markers, 45% FCN1+).
- **Median UMIs/cell:**

  | Label | Median UMIs |
  |---|---|
  | Fibroblasts | 5.6k |
  | CXCL9/10+ macrophages | 8.9k |
  | CD163-hi | 12.8k |
  | **CD163-lo** | **1.2k** |
  | ITGA4+ | 13.6k |
  | S100A8/9+ | 0.8k |
  | SOD2+ | 0.8k |

  CD163-lo's very low depth makes its DE low-sensitivity.

**Donors per label × condition (H / U / I) at ≥20 cells and at ≥10 cells** (`results/donor_counts.csv` holds the ≥20 version):

| label | ≥20 | ≥10 |
|---|---|---|
| Fibroblasts | 59 / 22 / 33 | 104 / 35 / 48 |
| Macrophages CCL3/4+ CXCL9/10+ | 3 / 3 / 12 | 6 / 5 / 26 |
| Macrophages CD163-hi | 88 / 36 / 46 | 148 / 41 / 57 |
| Macrophages CD163-lo | 129 / 40 / 55 | 177 / 45 / 60 |
| Macrophages ITGA4+ | 38 / 31 / 55 | 93 / 42 / 60 |
| Monocytes S100A8/9+ | 5 / 8 / 38 | 9 / 13 / 43 |
| Monocytes SOD2+ | 3 / 4 / 11 | 4 / 5 / 19 |

---

## 5. Scripts (all in `helical-ibd/analysis/`) and their outputs

### 5.1 `subset_focus.py` → `data/focus_69k.h5ad` (local only)
- Backed read; keeps the 7 focus labels.
- Asserts `.X` values are non-negative integers, casts to int32 CSR, drops unused categories, writes gzip h5ad.

### 5.2 `donor_counts.py` → `results/donor_counts.csv`
- Prints the exact unique strings of `label` / `condition` / `cohort`.
- Writes donors per focus label × condition at ≥20 cells (the CSV) and prints the ≥10 table.

### 5.3 `de.py` → `results/de/` (primary) and `results/de/exploratory/`
- **Technical genes removed first (152):** `MT-*`, `RP[LS]\d*`.
  - **Stress set:** FOS, FOSB, JUN, JUNB, JUND, ATF3, EGR1–3, IER2, IER5, HSPA1A/1B/6/8, HSPH1, HSP90AA1/AB1, HSPB1, HSPD1, HSPE1,
    DNAJB1, DNAJA1, BAG3, ZFP36, DUSP1, NR4A1, PPP1R15A, CCN1.
  - **Sex set:** XIST, TSIX, RPS4Y1/2, DDX3Y, UTY, KDM5D, EIF1AY, USP9Y, ZFY, NLGN4Y, TXLNGY, PRKY, TMSB4Y, SRY.
  - **Kept deliberately:** SOCS3, KLF2/4/6, IER3 and CCN2. They're stress-responsive but also inflammation genes, and SOCS3 is the top
    fibroblast hit.
- **Pseudobulk:** sum raw counts per `individual_id` per label; keep donors with **≥10 cells**.
- **Design (pooled):** `~ cohort + sex + age_num + log_n_cells + condition`.
  - `age_num` = `age_binned_10`/10, centred.
  - `log_n_cells` = log2(donor's cells of that label), centred.
  - Condition levels: Healthy (reference), CD_uninflamed, CD_inflamed.
- **Cohort models:** the same design without `cohort`, fitted within Discovery and within Replication. Covariates are re-centred.
- **Guards:** design rank check, a no-residual-df check, and pydeseq2 warnings captured into `models.csv`. **No term is ever dropped
  silently.** All 21 models ran OK; 5 fell back to a mean dispersion trend (listed in `models.csv`).
- **Gene filter (per model):** ≥10 counts in at least as many donors as the smallest condition group.
- **Contrasts:** `inflamed_vs_healthy` (main), `inflamed_vs_uninflamed`, `uninflamed_vs_healthy`.
- **`replicated`** = same log2FC sign **and** nominal p < 0.1 in both cohort models.
  - ~0.5% of genes are flagged by chance (≈37–49 per file).
  - `rank.py` uses it only as a bonus on top of pooled padj < 0.05.
- **Output columns:** `ensembl_id, atlas_symbol, baseMean, log2FC, lfcSE, pvalue, padj`, then `log2FC/pvalue/padj` × `_discovery` and
  `_replication`, then `replicated`, then `n_donors_<Healthy|CD_uninflamed|CD_inflamed>` for the pooled model and `…_discovery` /
  `…_replication` for the cohort models, then `label, cells_pooled, contrast, analysis_tier`. One file per label × contrast:
  `de_<label_slug>_<contrast>.csv`. `models.csv` holds one row per model.
- **Tiers:**
  - **primary:** Fibroblasts, CD163-hi, CD163-lo, ITGA4+;
  - **exploratory:** CXCL9/10+, S100A8/9+, SOD2+, `analysis_tier=exploratory`, **kept out of `de_score`**.
  - **No pooled groups.** They were removed by Hannah's decision; see §6.

**Results (pooled model, padj < 0.05 / replicated):**

| Label | Donors H/U/I | Genes tested | Inflamed vs healthy | Inflamed vs uninflamed | Uninflamed vs healthy |
|---|---|---|---|---|---|
| Fibroblasts | 104/35/48 | 7,342 | 1,323 / 820 | 409 / 361 | 1 / 58 |
| CD163-hi | 148/41/57 | 9,717 | 3,435 / 2,245 | 576 / 517 | 195 / 304 |
| CD163-lo | 177/45/60 | 3,047 | 658 / 406 | 60 / 100 | 27 / 71 |
| ITGA4+ | 93/42/60 | 9,707 | 415 / 446 | 35 / 249 | 331 / 454 |
| *CXCL9/10+ (expl.)* | 6/5/26 | 7,216 | 89 / 177 | 27 / 163 | 55 / 97 |
| *S100A8/9+ (expl.)* | 9/13/43 | 3,563 | 20 / 67 | 2 / 19 | 13 / 47 |
| *SOD2+ (expl.)* | 4/5/19 | 1,749 | 48 / 48 | 0 / 7 | 35 / 37 |

- **Top fibroblast hits (inflamed vs healthy):** SOCS3, STAT1, NAMPT, GBP1, VMP1, all replicated.
- **OSMR** (fibroblasts): log2FC +0.84, padj 1.1e-10, replicated.
- **TNFSF15** (CD163-hi): +0.48, padj 0.012, not replicated. It was padj 3e-4 under the older ≥20-cell spec.
- **History:** first run (`07f2981`) used ≥20 cells, 2 contrasts, padj<0.05 replication and symbol keys. The current spec is from
  `b68170f`. An "All monocytes" pooled exploratory group existed briefly; its files were deleted.

### 5.4 `abundance_markers.py` → `results/abundance.csv`, `abundance_per_donor.csv`, `markers.csv`
- **Abundance:**
  - per donor (all 343), each focus label's share of that donor's **Myeloid + Mesenchymal** cells;
  - test: Mann-Whitney CD_inflamed (64) vs Healthy (232); BH over 7 labels;
  - also reported: medians/means per condition, log2 ratio of means, rank-biserial.
  - **The team decided (Ed) to switch to a focus-cells-only denominator; not yet done** (§7).

  | Label | Median share, healthy | Median share, inflamed | log2 ratio of means |
  |---|---|---|---|
  | S100A8/9+ | 0.37% | 9.97% | +3.22 |
  | SOD2+ | 0.00% | 0.42% | +2.93 |
  | CXCL9/10+ | 0.00% | 1.17% | +2.15 |
  | ITGA4+ | 8.96% | 16.76% | +0.80 |
  | Fibroblasts | 9.45% | 3.89% | −0.74 |
  | CD163-hi | 16.67% | 8.42% | −0.84 |
  | CD163-lo | 27.10% | 18.93% | −0.45 |

  All 7 labels are q ≤ 0.004.
- **Markers:**
  - scanpy `rank_genes_groups` (Wilcoxon, tie-corrected, `pts=True`) on normalize_total 1e4 + log1p;
  - genes in ≥1% of cells; each label vs the **other 6 focus labels** (not all 57);
  - top 100 per label: `label, rank, gene, scores, log2FC, pvalue, padj, pct_in_label, pct_in_other_focus`.
  - Ed's `rank.py` turns this into `marker_score` (now effect × relative specificity × expansion).

### 5.5 `attach_embedding.py` → `results/embeddings_gf12L.h5ad` (local)
- Loads the `.npy` (`allow_pickle=False`) and asserts the row count.
- Runs the kNN alignment check.
- Saves the embedding as `.X` with focus obs, plus `uns['embedding']` provenance (model, run id, dataset id, row-order assumption).

### 5.6 `axis.py` (A2) → `results/axis_*.csv`
- **Per focus label:**
  1. Donor centroids (≥10 cells).
  2. Healthy centroid = mean of Healthy donor centroids; inflamed centroid = mean of CD_inflamed donor centroids.
     CD_uninflamed donors are not used.
  3. Cell score = `(x − h)·(i − h) / |i − h|²`, so 0 = healthy and 1 = inflamed; not clipped.
- **Validation:** leave-one-donor-out AUC (each donor scored on an axis built without it).

  | Label | Donors H/U/I | LOO AUC | Median LOO score H / U / I |
  |---|---|---|---|
  | Fibroblasts | 104/35/48 | 0.815 | 0.03 / 0.47 / 0.80 |
  | CD163-hi | 148/41/57 | 0.834 | −0.02 / 0.38 / 0.95 |
  | CD163-lo | 177/45/60 | 0.831 | −0.05 / 0.24 / 0.94 |
  | ITGA4+ | 93/42/60 | 0.732 | −0.20 / 0.13 / 0.90 |
  | CXCL9/10+ (expl.) | 6/5/26 | 0.814 | 0.21 / 0.27 / 1.01 |
  | S100A8/9+ (expl.) | 9/13/43 | 0.793 | 0.53 / 0.37 / 0.86 |
  | SOD2+ (expl.) | 4/5/19 | 0.816 | 0.40 / 0.78 / 0.87 |

  Held-out CD_uninflamed donors sit between healthy and inflamed for all 4 primary labels.
- **Gene association (per donor, no pseudoreplication):**
  - partial Spearman of pseudobulk log1p-CPM vs donor-mean axis score, adjusted for sex, age, log2(n_cells) and cohort;
  - genes kept if CPM ≥ 1 in ≥ 20% of donors;
  - computed across all donors (`rho, p, q`) **and within CD donors only** (`rho_cd, p_cd, q_cd`), BH per label.
- **`axis_scores_sct.csv`:**
  - `score` = max over **Fibroblasts, CD163-hi and CD163-lo** (`SCORE_LABELS`; **ITGA4+ excluded** since ~23:50, per Kang's
    review) of `rho` where rho > 0, q < 0.05, rho_cd > 0 and q_cd < 0.05; else 0;
  - columns `ensembl_id, atlas_symbol, score, best_label, rho, q`;
  - **1,467** of 18,957 genes are > 0 (CD163-hi 1,055 / CD163-lo 235 / Fibroblasts 177);
  - with ITGA4+ included it was 2,498, and without the within-CD condition 4,715.
- **Positive controls** (best primary label, rho / rho_cd):

  | Gene | Label | rho / rho_cd |
  |---|---|---|
  | STAT1 | CD163-hi | 0.78 / 0.77 |
  | CXCL9 | CD163-hi | 0.62 / 0.61 |
  | SOCS3 | Fibroblasts | 0.54 / 0.63 |
  | OSMR | Fibroblasts | 0.48 / 0.54 (fibroblast-specific) |
  | OSM | ITGA4+ | 0.42 / 0.51 |
  | IL6 | CD163-hi | 0.36 / 0.52 |
  | IL1B | CD163-hi | 0.32 / 0.41 |
  | TNF, JAK1, IL23R, ITGA4 | — | flat (they act through signalling or trafficking, not expression level) |

- **Ranking impact test** (in a scratch copy, not pushed; measured **before** ITGA4+ was excluded, against the since-deleted
  combined ranking):
  - with the file named `axis_scores.csv`, 15 genes swap in the top 100;
  - out: B3GNT2, CALHM6, ELMO1, ERAP1, ERAP2, FAP, FUCA2, IL18R1, PDE4A, PRKCQ, SHC1, SKAP2, SLC9A3, SNX20, TGFB1;
  - in: ACVR2A, COXFA4, KRAS, LNPEP, NOTCH2, PPP3CA, PRKAA1, PTK2B, S1PR3, SCN3A, SLC22A4, SMAD3, TLR4, TLR8, TNFRSF9;
  - 57 of the top 100 would get axis > 0;
  - control: without the file, `rank.py` reproduced the committed `top100.csv` exactly.
- **Kang's review (22:20):**
  - The ITGA4+ axis is **compositional** (monocyte-like cells; CD14 +0.71 only there).
  - It supplies 1,400/2,498 positive genes, 39 of the top 50, and 26/34 axis-only genes.
  - Spearman(axis, de_score) = 0.61.
  - **Suggestions:** drop ITGA4+ from `score` (~1,100 genes stay positive); use the axis as corroboration only; use the
    Fibroblast / CD163-hi axes as the A4 readout.

### 5.7 `profiles.py` → `data/label_profiles.npz` (local cache)
- One chunked pass over all 300k cells.
- Per (label × condition) group: summed counts, detection counts, library sizes and cell counts.
- `load()` + `agg(prof, conditions)` give gene × label CPM and detection fraction.
- Strings are saved as numpy unicode, so the cache loads with `allow_pickle=False`.

### 5.8 `data_only_rank.py` (A2b) → `results/data_only_rank.csv`, `results/agonist_ideas.csv`
- **Independence:** atlas + Helical model only. It reads no `priors.csv` / `ranked_full*` and uses no genetics, clinical, druggability or
  literature evidence.
- **Universe:** 13,402 genes (≥5% detection in a focus label; `de.excluded()` technical genes removed).
- **Ambient-suspect (per focus label):** pooled CD_inflamed CPM of Enterocyte / Secretory / Stem cell / Plasma B > 10 × (label CPM + 0.1).
  - Flagged per label: Fibro 350, CD163-hi 981, CD163-lo 1,491, ITGA4+ 1,039.
  - An ambient gene contributes nothing from that label.
  - A first version used the max over individual sub-labels; it flagged ~45% of the fibroblast up-genes, so it was replaced by pooled
    lineages.
- **`de_score`:** per primary label, up genes with padj < 0.05.
  - Score = 0.9 × percentile of log2FC within the label + 0.1 × (replicated & padj < 0.05).
  - Tested-but-not-up = 0; untested = NaN. Max over labels.
- **`axis_score`:** from `axis_scores_sct.csv`; 0 if ambient in its best label.
- **`state_marker_score`:**
  - Expanding labels = `abundance.csv` padj_bh < 0.05 and log2 expansion > 0: CXCL9/10+ 2.14, ITGA4+ 0.80, S100A8/9+ 3.22, SOD2+ 2.93.
  - Specificity = clip(2·CPM_L/(CPM_L + CPM_max_other) − 1, 0), where "other" = the 56 labels minus the other expanding labels.
  - Requires ≥10% detection in L. Score = specificity × expansion; max over labels.
  - `markers.csv` is used only for the `is_focus_marker` annotation.
- **Combine:** each component rank-normalised to (0,1] among positive values (0/NaN → 0), then an equal-weight sum.
  Sorted by combined, then n_components, then de_score.
- **Direction:** genes with padj < 0.05 and log2FC ≤ −1 in a primary label and never up → `agonist_ideas.csv` (58 genes), excluded
  from the ranking.
- **Output columns:** `ensembl_id, symbol, data_rank, combined_score, de_score, axis_score, state_marker_score, best_label,
  replicated_flag, graded_flag, n_components, de_best_label, axis_best_label, state_marker_label, is_focus_marker,
  de_tested_labels, ambient_suspect_labels`.
- **Results:**
  - 13,344 ranked. Components: 0: 9,955 / 1: 2,029 / 2: 1,004 / 3: 356; the whole top 100 has all 3.
  - Top 10: SOD2, GBP1, NAMPT, GBP5, LIMK2, FCGR1A, CEBPB, LITAF, PDE4B, SOCS3.
  - Top-100 best_label: CD163-hi 62, S100A8/9+ 12, Fibro 11, SOD2+ 11, CD163-lo 3, ITGA4+ 1.
  - The list is dominated by interferon/inflammation-response genes.
  - **No biology filters yet**, so CD274 (avoid list) and ICAM1 (clinical failure) are in the top 20.
  - `graded_flag` is 0 in fibroblasts (only 1 gene is significant there for uninflamed vs healthy).
- **Overlap with `top100_noatlas.csv` (Ed's 23:40 version, after the focus decision): 7/100**: PDE4B 9/40, ICAM1 17/86, PLAU 43/19,
  IL1B 54/93, CD40 81/32, INHBA 82/41, CCR1 100/21 (data rank / Ed rank).
  - Of Ed's 100, 84 are in the universe and 21 are in the data top 400.
  - Against Ed's earlier pre-focus list the overlap was 5.

### 5.9 `ko_candidates.py` (A3) → `results/ko_candidates.csv`
- **Union of:**
  - data-only top 400;
  - Ed's `ranked_full_noatlas.csv` rank ≤ 100;
  - positive controls JAK1, STAT1, NFKB1 (`ko_label` CD163-hi) and OSMR, STAT3 (Fibroblasts). No secreted ligands.
  - 150 negative controls from the remaining universe (not ambient in Fibro / CD163-hi).
- **Negative-control matching:** sampled to match the candidates' joint (fibro bin, CD163-hi bin) distribution with largest-remainder
  allocation, seed 0. Neighbouring bins fill any shortfall.
- **Expression bins:** per KO label in CD_inflamed cells. 0 = <1% detection (untestable); 1–5 = log-CPM quintiles among expressed
  universe genes.
- **Columns:** `ensembl_id, symbol, in_data, in_literature, source, ko_label, data_rank, ed_rank`, then `bin_/cpm_/pct_expr_/
  n_expr_cells_` × {fibroblasts, cd163hi}, then `knockout_testable`.
  - `source` precedence: pos_control > both > literature | data.
- **Current result** (against Ed's 00:20 list, `23c62a3`): 630 genes = pos 5 / both 18 / literature 79 / data 378 / neg 150.
  Untestable: CXCR1, IL12B, IL21.
- **Rerun whenever Ed's `ranked_full_noatlas.csv` changes.** It changed at 23:40 and 00:20, and was rerun both times.

### 5.10 `combined_proposal.py` → `results/combined_proposal.csv` (proposal for Ed, ~01:45)
- **Blocks:**
  - Block 1: Ed's Tier 1 (unchanged).
  - Block 2: Ed top 100 ∩ data top 400, minus clinical_failure / avoid / broad_mechanism, in Ed's order.
  - Block 3: the rest of Ed's top 100.
- Same 100 genes as `top100_noatlas.csv`, reordered.
- Current block 2 (17): JAK2, OSMR, PRKCB, PLAU, IL7R, BIRC3, CCR1, CD40, CCL2, PTPRC, PDE4B, INHBA, IL4R, PIM3, JAK3, CD52, IL1B.
- Not promoted: IL2RA, MMP9, ICAM1.
- **Why not "overlap first" above everything:** Ed's Tier 1 (ITGA4, TNFSF15, TNF, IL23A, ITGB7, S1PR4, JAK1) are the likeliest hidden-list
  hits, and expression data can't see them.
- Block 4 (novel druggable data genes) needs a druggability column. Plan: Open Targets tractability via Kang's
  `b3_ot_druggability.py` on the data top ~1,000; graded drug_score kept as a column, never mixed into data_rank.

### 5.11 `known_ibd_genes_check.py` → `results/known_ibd_genes_check.csv`
- 37 classic IBD genes × 7 labels, inflamed vs healthy.
- 17/29 tested are UP in ≥1 primary label vs 23% background (p 4e-5).
- NOD2, ATG16L1, CARD9, LACC1, IRF5 and TYK2 are flat, as expected for loss-of-function / constitutive genes.
- IL23R, IRGM and MST1 are untestable (not expressed in focus cells).

### 5.12 Why the data and literature lists overlap little (sanity check, ~01:40)
- The overlap is far above chance: 6.7× in the data top 400, 8× in the top 100.
- The lists differ because drug targets often act on protein activity without mRNA change (ITGA4, TNF, JAK1, ITGB7 flat), while the
  data top is rich in interferon-response consequence genes (21/100).
- Not a bug.

### 5.13 A4 in-silico perturbation (all on Helical, gf-12L-40M-i2048-CZI-CellxGene; anchors exact in every run, r = 1.000000)

| Run | Script | Cells | Credits | Result |
|---|---|---|---|---|
| KO pilot, 20 genes, CD_inflamed fibroblasts | `ko_pilot.py` | 4,300 | 0.33 | negative: shifts ≤0.03; OSMR/STAT3 positive controls not separated |
| KO readout check, up50/down50/random50 | `ko_sanity.py` | 2,000 | 0.31 | negative: up50 vs random50 +0.009, p 0.73 |
| OE readout check, healthy fibroblasts | `oe_check.py` | 2,000 | 0.31 | **PASS**: up50 +1.73, down50 −0.52, random50 +0.04 (p 3e-83) |
| OE per-gene screen: data top 200 + 150 negatives | `oe_screen.py` | 70,600 | 0.79 | 16/190 z>2 vs 2.5% of negatives; top ETV7, FTH1, CSF2RB, SRGN, CXCL10 |

Run ids are in STATUS.
- 41 genes are invisible to the model (e.g. SOD2, WARS, PSMB9); flagged `model_invisible`.
- OE hits measure sufficiency to "look inflamed" and are mostly IFN / immune genes; they are not targets on their own.

### 5.14 Three-section proposal (~20:05, for Kang/Ed)
- **`data_only_druggability.py`** (OT tractability, top 1,000):
  - grades 1.0 / 0.8 / 0.5 / 0.2 / 0;
  - antibody access = Kang's surface logic + OT "UniProt SigP or TMHMM" (excludes cytosolic MEFV, LITAF, BASP1, GBP1).
- **`section_c.py`:** data, model, drug ≥ 0.5 and exclusion gates (incl. agonist_idea, so CSF2RB is out). 308 pass, 290 not in Ed's top 100.
- **`three_section_proposal.py`:**
  - A = Ed Tier 1 at phase ≥3 + IL23R;
  - B = Ed's list minus the 20 approved bystanders;
  - C = top 20 of section_c.
  - Order A → B → C.
- **`check_three_section.py`:** validator OK on a scratch copy; nDCG proxy 0.773 (Ed 0.849, Kang's combined 0.805).
- C genes: NAMPT, LIMK2, PDE4B, SRGN, LILRA5, SLC2A3, IFITM2, DYSF, FCGR2A, CXCL9, NFKBIA, SLC1A3, PLAUR, STAT1, LILRB3, PLAU,
  HBEGF, GLUL, CASP4, ACSL1.
- Judgement calls left open: STAT1, CXCL9 and IFITM2 are IFN-pathway genes; GLUL is metabolic.
- The validator needs `../data/external/hgnc_complete_set.txt` (HGNC public download, gitignored).

---

## 6. Decisions Hannah made (and why)

1. **≥10 cells per donor** (was 20). At 20, the expanding myeloid labels lose almost all healthy donors.
2. **No pooled DE groups** (all macrophages / monocytes / myeloid). Pooled pseudobulk conflates cell-type composition with expression
   change, and the monocyte (really neutrophil) signal is covered by abundance + markers. Ed accepted this (REVIEWS 20:05).
3. **Low-power labels are exploratory, kept out of `de_score`.** They have only 4–9 healthy donors.
4. **`log2(n_cells)` covariate** (log, centred, rather than the raw count). Ed flagged it may absorb real signal in ITGA4+; see §7.
5. **Replication = same sign + p < 0.1 in both cohorts** (team spec). Hannah documented the ~0.5% chance rate.
6. **Ensembl keys everywhere**; `atlas_symbol` is for display only.
7. **The axis score requires within-CD association too**, so it measures what the embedding adds beyond the condition label.
8. **The axis stays standalone** (`axis_scores_sct.csv`) and is not wired into `rank.py`. Ed's ranking is primarily prior
   knowledge; wiring and weighting are Ed's call.
9. **ITGA4+ is excluded from the axis gene score** (Kang: compositional).
10. **The data-only ranking is built completely independently of the priors**, so it can be compared with Ed's list and fed into the
    KO screen: equal weights, no biology filters for now, ambient filter via pooled lineages.
11. **The KO screen input** = data top 400 ∪ literature top 100 ∪ cell-intrinsic positive controls ∪ 150 expression-matched negative
    controls.

---

## 7. Open work (Hannah's stream), in priority order

1. **A4 in-silico knockout screen**: top priority for submission 2; currently unassigned. Spec is in WORKFLOW A4.
   - Knock out each shortlisted gene in ~200 CD_inflamed cells that express it.
   - Re-embed with the **same checkpoint + preprocessing** as the platform run (`gf-12L-40M-i2048-CZI-CellxGene`).
   - Score = shift toward healthy on the **Fibroblast / CD163-hi axes** (not ITGA4+), as a z-score vs ≥100 expression-bin-matched
     random controls; hits are z > 2.
   - Positive controls must be cell-intrinsic (JAK1, STAT1, NFKB1, OSMR in fibroblasts), not secreted ligands.
   - **Option 1 (Modal):** open-source `helical` 3.1.9 ships this checkpoint (needs Python 3.12). Embed a few hundred
     unperturbed cells there too and check they land where the platform run put them.
   - **Option 2 (Helical):** all perturbed cells in **one** dataset and **one** job (≈ 60k cells ≈ 0.7–1 credit).
   - Output: `results/ko_scores.csv` (keyed on `ensembl_id`, column `score`; `rank.py` reads `ko_score` from it).
   **The gene list is ready:** `results/ko_candidates.csv` (629 genes with source + expression-bin tags).
2. ~~ITGA4+ in the axis score~~ **done (~23:50)**: the score now uses Fibroblasts / CD163-hi / CD163-lo only.
3. **`ambient_suspect` flag in DE** (already applied inside `data_only_rank.py`; still missing from `de.py` outputs, which Ed's
   `de_score` would read): flag genes with epithelium CPM / label CPM > 10 (WORKFLOW Step 1 rule) and exclude them from
   `de_score`. Known examples: DMBT1, REG1A, PIGR, AGR2, SERPINA1, IFI27. Needed before submission 2.
4. ~~`de.py` per-cohort NaN bug~~ **FIXED (29 Nov ~00:35).**
   - `select_genes()` runs once on the pooled donors, and both cohort models test that set (`fit(..., genes=gene_set)`).
   - `replicated` is a nullable boolean: NA when a cohort p-value is missing; new column `testable_both_cohorts`.
   - padj<0.05 genes untestable in a cohort: 109 / 96 / 53 → 0.
   - Replicated & padj<0.05 gained 67 / 52 / 33 (Fibro / CD163-hi / CD163-lo) and lost 8 / 2 / 0 (dispersion-trend shifts).
   - Pooled results are bit-identical. SOCS3 is now replicated.
   - The old files are in git history (`b68170f`).
5. ~~ITGA4+ sensitivity~~ **DONE (00:35)**, run as
   `de.py --labels "Macrophages ITGA4+" --no-ncells --out results/de/sensitivity_no_ncells`
   (`analysis_tier=sensitivity`; an assert stops it from writing into `results/de/`). Inflamed vs healthy:
   - padj<0.05: 415 with the covariate vs **1,936** without (Jaccard 0.15; log2FC Spearman 0.64);
   - per-cohort padj<0.05: 42/40 vs **609/647**;
   - replicated & padj<0.05: 293 vs 1,325;
   - uninflamed vs healthy: 331 → 19 (Ed's "uninflamed ≈ inflamed" oddity disappears);
   - median ITGA4+ cells/donor: H 18 / U 30 / I 66, so `log_n_cells` ≈ condition;
   - only without the covariate: SOCS1/3, JAK2/3, TAP1, PARP9, FCGR1A, TNFSF10, PDCD1LG2, TNFSF13B;
   - only with it: housekeeping-like (OGDH, TAF10, MRPS28).

   **Verdict: the no-covariate model is better for ITGA4+.**
   - **Swapped at 01:05:** `NO_NCELLS_LABELS = {"Macrophages ITGA4+"}` in `de.py`. Kang's check `af6cecd` agrees.
   - **Other labels checked** (`sensitivity_no_ncells/` now holds all 4):
     - Fibroblasts: cells/donor 23/31/28; Jaccard 0.92, ρ 1.00. Keep.
     - CD163-hi: 25/44/38; Jaccard 0.90, ρ 0.99. Keep.
     - CD163-lo: 33/70/72; 658 → 464 without it, replicated 429 → 317. The genes gained look like noise (IGHM, HIST1H4C), so the
       covariate adds power for these shallow (~1.2k UMI) cells. Keep.
   - **Downstream after the swap:** data-only top 100 changed by 7 genes; overlap with `top100_noatlas.csv` is now 6 (CCR1 out);
     `ko_candidates.csv` has 631 genes; 68 agonist ideas.
6. **Abundance denominator → focus cells only** (Ed's decision), then build **A1b `results/state_marker_scores.csv`**: specificity
   vs all 57 labels × log fold-expansion (cells per donor, inflamed vs healthy), max over expanding labels.
7. ~~A3 shortlist~~ **done** as `results/ko_candidates.csv`.
   - **New:** add biology filters to the data-only list (avoid list, clinical failures, druggability), if it is to be used as a
     target list rather than as KO input.
8. **Treat CD163-lo DE as low-sensitivity** (1.2k UMIs/cell; 3,047 genes tested). Consider a CPM-based gene filter.

---

## 8. Gotchas learned the hard way

- **STATUS.md merge conflicts are routine:** everyone prepends at the top. Resolve by keeping both entries, newest first. Never drop
  someone's entry. Use `git pull --rebase`, then resolve, then `git rebase --continue`.
- **`rank.py` auto-reads `results/axis_scores.csv` and `results/ko_scores.csv` by exact name.** File names change the submission.
- **Don't change git config or hooks:** a safety check blocked setting `core.hooksPath` for a >50 MB pre-commit hook. Size is checked
  by hand (README command).
- **Untracked `.Rhistory` files** in `helical-ibd/` and `helical-ibd/team/` aren't Hannah's. Don't commit them.
- **Presigned URLs** (Helical uploads/downloads) expire (6 h upload, ≤15 min download). Never commit them.
- **Downloaded data is untrusted:** keep scripts separate from data dirs, and load `.npy` with `allow_pickle=False`.
- **pydeseq2 0.7.0:** pass the `design="~ ..."` formula string; contrasts are `["condition", case, ref]`.
- **The atlas `obs` categoricals carry unused categories.** Cast to `str` before `value_counts` / `groupby`, or use `observed=True`.
