# Helical IBD Target Discovery: Workflow (v2)

**Goal:** a ranked list of the top 100 drug targets for Crohn's disease (CSV: `rank,gene`), plus a half-page biological rationale.
**Deadline:** hacking ends Sunday 12:00. Two submissions allowed; the best one counts.

> **v2 (Sat 28 Nov, Edward + Claude):** revised after review against the data. The main changes are a lower cells-per-donor
> minimum, pooled myeloid groups (**since dropped from A1**: see A1), a replication rule based on direction, a knockout design that runs as one batched job (or on Modal),
> mapping genes to current HGNC symbols, a filled-in list of genes to avoid, an expansion-marker column and a default ranking method.
> The original v1 is commit `ac92cda` (`git show ac92cda:helical-ibd/WORKFLOW.md`). Kang's companion plan is `PIPELINE_PLAN.md`.
>
> **Confirmed with the organisers:** external databases (Open Targets, Amass, GWAS) **are allowed** for ranking.
>
> **Organiser answer, Sat ~17:00:**
> - Genes are scored on **how good each one is as an IBD target, not on which cell type it comes from**. Monocyte targets are fine
>   (e.g. through monocyte recruitment and turnover in the gut) if the rationale explains why. Fibroblasts and macrophages are
>   a suggested focus, not a requirement.
> - The leaderboard only takes **1–5 scores**, so the real /100 scores (three categories) may come **privately by email or
>   message** after submitting. A live spreadsheet will follow once a handful of teams have submitted.
> - ~~Attach the rationale to every submission~~ **Superseded (Ed, Sat ~20:15):** submission 1 is **the ranking CSV only**.
>   Submission 2 includes the CSV + a **demo video** + the biological rationale and everything else.

Two evidence streams run **in parallel** and merge into one gene × evidence matrix. This is not a funnel: a known target with weak DE signal must not be cut early.

```
 2A. Your data (atlas + Helical)        2B. Prior knowledge (Amass + genetics)
 DE per donor ──┐                       Known IBD drug targets (Trial/DrugCore)
 Expansion mkrs ┤                       Human genetics (Open Targets, GWAS, eQTL)
 Disease axis ──┼→ shortlist ~300 ──┐   Safety + druggability (GeneCore)
                │   KO screen       │   Failed / harmful targets (TrialCore)
                │                   └─→ Literature support (BiomedCore)
                └──────────────┬─────────────────┘
                    3. gene × evidence matrix (keyed on Ensembl ID)
                    4. filters → 5. tiered score → 6. HGNC symbols → top 100 + rationale
```

---

## Data

- File: `data/IBDverse_TI_atlas_300k_cells.h5ad` (2.1 GB, **never commit**; download from
  `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`)
- 300,000 cells × 33,538 genes, `X` = raw UMI counts. `var_names` = gene symbols from **Ensembl 93 (2018)**; `var['gene_ids']` = Ensembl IDs.
  24 duplicated symbols carry a `-1` suffix (e.g. `RGS5-1`). These are not real symbols.
- Crohn's terminal ileum only (no UC). 343 donors, one biopsy each.
- Key `obs` columns:
  - `condition`: `Healthy` (232 donors), `CD_uninflamed` (47), `CD_inflamed` (64). Inflamed = macroscopic inflammation by SES-CD
    (the data README gives no numeric threshold).
  - `cohort`: `Discovery` / `Replication`
  - `individual_id`: the donor. **Donor is the unit of replication, not the cell.**
  - `label`: 57 fine cell types. `category`: 8 lineages.
  - `sex`, `age_binned_10`: DE covariates. Checked mean age: Healthy 49.3, CD_uninflamed 44.3, CD_inflamed 39.7.
    Use age as a **numeric** covariate. CD_uninflamed is 64% female.
- No smoking or treatment data. Controls were on no immune-modulating therapy; CD patients may be treated. State this as a limitation.

**Focus cell labels (kept in full, 69,005 cells), with donors that pass each cells-per-donor minimum:**

| label | cells H / U / I | donors ≥20 cells (H / U / I) | donors ≥5 cells (H / U / I) |
|---|---|---|---|
| Fibroblasts | 3,698 / 2,060 / 1,980 | 59 / 22 / 33 | 159 / 41 / 56 |
| Macrophages CCL3/4+ CXCL9/10+ | 333 / 169 / 1,871 | **3** / 3 / 12 | 8 / 9 / 33 |
| Macrophages CD163-hi | 5,411 / 2,768 / 3,157 | 88 / 36 / 46 | 184 / 45 / 63 |
| Macrophages CD163-lo | 8,871 / 4,294 / 7,178 | 129 / 40 / 55 | 206 / 46 / 64 |
| Macrophages ITGA4+ | 3,098 / 2,516 / 6,684 | 38 / 31 / 55 | 168 / 45 / 64 |
| Monocytes S100A8/9+ | 561 / 1,499 / 10,436 | **5** / 8 / 38 | 26 / 18 / 44 |
| Monocytes SOD2+ | 162 / 208 / 2,051 | **3** / 4 / 11 | 4 / 7 / 25 |

(H = Healthy, U = CD_uninflamed, I = CD_inflamed.) The cell types that expand most in disease have almost no healthy donors at
≥20 cells. That is why A1 uses a ≥10-cell threshold and runs per-label DE only, and why expansion is scored separately in A1b.

---

## Step 1. Define the gene universe (~10k genes) · scanpy · free

- Include genes detected in ≥5% of cells in any focus label, **plus** all known IBD targets and GWAS/eQTL genes from 2B, even if
  lowly expressed. Lowly expressed cytokines (IL23A, TNFSF15, OSM) must not fall out.
- Remove technical noise: `MT-*`, `RPL*`/`RPS*`, dissociation/stress genes (FOS, FOSB, JUN, JUNB, HSPA1A, HSPA1B, etc.),
  sex genes (XIST, RPS4Y1, DDX3Y, etc.).
- Remove ambient contamination in the focus cells: genes more than 10× higher in another lineage (e.g. IGHG1, from Kang's plan).
- Key every gene on **Ensembl ID** from here on. Symbols are for display only.
- Output: `results/gene_universe.csv` (ensembl_id, atlas_symbol)

## Step 2A. Your data (sequential)

### A1. Pseudobulk differential expression · pydeseq2 · free
- Script: `analysis/de.py`. Sum raw counts per `individual_id` × label. **Minimum 10 cells per donor per label.** 20 removes
  almost every healthy donor from the expanding myeloid types (see the table above).
- **Groups (per label, no pooling):** Fibroblasts, Macrophages CD163-hi, CD163-lo and ITGA4+ → `results/de/`. The 3 low-power
  labels (CXCL9/10+ macrophages, S100A8/9+ and SOD2+ monocytes) → `results/de/exploratory/`, `analysis_tier=exploratory`;
  these are kept out of `de_score`.
- **No pooled groups** (all macrophages / monocytes / myeloid): pooled pseudobulk conflates cell-type composition with
  expression change, and the monocyte signal is already covered by the abundance and marker analysis (A1b).
- DESeq2 design: `~ cohort + sex + age + log2(n_cells) + condition` on **all donors**, for full power. `n_cells` = the donor's
  cell count for that label (log2, centred), adjusting for pseudobulk depth.
- Contrasts: `CD_inflamed vs Healthy` (main), `CD_inflamed vs CD_uninflamed`, `CD_uninflamed vs Healthy` (early changes).
- **Replication = direction agreement**, not significance in both cohorts. Refit within each cohort, and flag `replicated` when
  the log2FC sign matches and nominal p < 0.1 in each. Significance in both cohorts separately is too strict at 29–35 inflamed
  donors per cohort and drops real targets.
- **Both cohort models test the pooled model's gene set** (fixed 29 Nov ~00:35). `replicated` is **NA** when a cohort can't give a
  p-value (`testable_both_cohorts=False`), which is not the same as "not replicated".
- **Sensitivity check (all 4 labels):**
  `de.py --labels <4 labels> --no-ncells --out results/de/sensitivity_no_ncells`.

  | Label | Median cells/donor H/U/I | Sig. genes, inflamed vs healthy (with → without) | Overlap | Decision |
  |---|---|---|---|---|
  | Fibroblasts | 23/31/28 | 1,323 → 1,337 | Jaccard 0.92 | keep |
  | CD163-hi | 25/44/38 | 3,435 → 3,474 | Jaccard 0.90 | keep |
  | CD163-lo | 33/70/72 | 658 → 464 | Jaccard 0.56; covariate gives more replicated genes, 429 vs 317 | keep |
  | **ITGA4+** | **18/30/66** | **415 → 1,936** | Jaccard 0.15; per-cohort 42/40 → 609/647; recovers SOCS1/3, JAK2/3, TAP1 | **dropped** |

- **ITGA4+'s primary model now drops `log_n_cells`** (`NO_NCELLS_LABELS` in `de.py`; Hannah ~00:50, Kang's check `af6cecd`
  agrees). The other 3 keep it.
- Rationale line: *"For ITGA4+ macrophages, whose numbers expand ~3.7× in inflamed tissue, the cell-count covariate absorbed the
  disease signal, so it was removed for that label only."*
- Output: `results/de/de_<label>_<contrast>.csv` (ensembl_id, atlas_symbol, log2FC, padj, log2FC/p/padj per cohort,
  replicated, testable_both_cohorts, n_donors per condition per model, label); `results/de/models.csv` has donors, genes tested and
  status per model.

### A1b. Expansion-marker score · scanpy · free
- The strongest signal here is a change in cell numbers (S100A8/9+ monocytes ~67× per donor, CXCL9/10+ macrophages ~20×,
  SOD2+ monocytes ~45×), not within-label DE. A gene that marks an expanding population can look flat in within-label DE.
- Per gene: `state_marker_score` = specificity to each expanding label (vs all 57 labels) × that label's log fold-expansion
  in inflamed vs healthy donors (cells per donor). Take the max over labels.
- Support: the IBDverse paper reports that genes specific to these expanding myeloid states are enriched for Crohn's heritability.
- Output: `results/state_marker_scores.csv`

### A2. Disease-axis score · Helical · ~0.8 credits
- **Prerequisite:** the atlas is not on the platform. Upload a focus-cell subset (69k cells) and register it.
- Embed the 69k focus cells with `gf-12L-40M-i2048-CZI-CellxGene`. Show the quoted price before running.
- Per cell type: build the healthy and inflamed centroids from **per-donor centroids**, so donors with many cells don't dominate.
  Axis = vector from the healthy to the inflamed centroid. Project every cell, giving a score from 0 (healthy-like) to 1
  (inflamed-like).
- Gene association is **per donor**: donor-mean axis score vs pseudobulk expression. Correlating per cell treats thousands of
  cells from the same donors as independent (pseudoreplication).
- **Done (Hannah, `analysis/axis.py`).** Leave-one-donor-out AUC 0.82 / 0.83 / 0.83 / 0.73 (Fibroblasts / CD163-hi / CD163-lo /
  ITGA4+). Gene `score` = rho if rho > 0 and q < 0.05 across all donors **and** within CD donors only, max over
  **Fibroblasts, CD163-hi and CD163-lo. ITGA4+ is excluded from `score`** (Kang's review: compositional axis). 1,467 genes > 0
  (was 2,498 with ITGA4+). ITGA4+ keeps its axis and gene associations in `axis_gene_assoc.csv`.
- Output: `results/embeddings_gf12L.h5ad` (gitignored, local), **`results/axis_scores_sct.csv`** (per gene), plus
  `axis_gene_assoc.csv`, `axis_validation.csv`, `axis_donor_scores.csv`, `axis_cell_scores.csv.gz`.
- **Deliberately not named `axis_scores.csv`, so `rank.py` does not read it.** Wired in as-is, it swaps 15 genes in the top 100.
  (That 15-gene figure was measured with ITGA4+ still in the score.) If it is ever wired in, use it as corroboration only (≤ 0.5× in
  `data_support`). The decision is Ed's.

### A2b. Data-only ranking · free · **done (Hannah, `analysis/data_only_rank.py`)**
- A gene ranking from the atlas + Helical model **only**. It reads no `priors.csv` / `ranked_full*`, and uses no genetics, clinical,
  druggability or literature evidence. It is independent of the prior-knowledge list, for comparison and for the KO shortlist.
- **Universe:** 13,402 genes (≥5% detection in a focus label, technical genes removed).
- **Ambient-suspect flag (per focus label):** pooled CD_inflamed CPM in an epithelial or plasma lineage > 10× the label's own CPM.
  It removes that label's contribution. Catches PIGR, REG1A, DMBT1, AGR2, IGHG1, JCHAIN, SERPINA1.
- **Components, each rank-normalised to 0–1, equal-weight sum:**
  - `de_score`: inflamed vs healthy, up only, padj < 0.05 gate, log2FC percentile **within** each label, +0.1 if replicated; max
    over labels; untested = missing;
  - `axis_score`: from A2;
  - `state_marker_score`: specificity vs all 57 labels × log2 expansion, max over the expanding labels.
  - Flags: `replicated_flag`, `graded_flag` (also up in uninflamed vs healthy).
- Strongly down genes (padj < 0.05, log2FC ≤ −1, never up) → `results/agonist_ideas.csv` (58).
- Per-label CPM for all 57 labels: `analysis/profiles.py` → `data/label_profiles.npz` (local cache, gitignored).
- Output: `results/data_only_rank.csv` (13,344 genes, untruncated).
- **No biology filters yet:** the top includes CD274 (PD-L1, avoid list) and ICAM1 (clinical failure).
- **Overlap with the prior-knowledge top 100 (`top100_noatlas.csv`, after Ed's focus decision): 7 genes** (PDE4B, ICAM1, PLAU,
  IL1B, CD40, INHBA, CCR1).

### A3. Shortlist + KO candidates · free · **done as `results/ko_candidates.csv` (Hannah, `analysis/ko_candidates.py`)**
- **Union of:**
  - data-only top 400;
  - prior-knowledge top 100 (`ranked_full_noatlas.csv`);
  - cell-intrinsic positive controls JAK1, STAT1, NFKB1 (CD163-hi) and OSMR, STAT3 (Fibroblasts). No secreted ligands.
  - **150 negative controls** matched to the candidates' joint expression-bin distribution (CD_inflamed Fibroblasts × CD163-hi).
- Every gene carries `source` ∈ {literature, data, both, pos_control, neg_control}, `in_data` / `in_literature`, expression bins
  0–5 per KO label, and `knockout_testable`. **Carry `source` and the bins through to `ko_scores.csv`.**
- Current counts: 629 genes (pos 5, both 19, literature 78, data 377, neg 150). 4 literature genes are untestable (CXCR1, IL12B,
  IL21, IFNG: <1% detection in both KO labels).
- **Rerun `ko_candidates.py` whenever `ranked_full_noatlas.csv` changes.**
- (The old `results/candidates.txt` output is replaced by this file.)

### A4. In silico knockout screen · Modal (preferred) or Helical · get a quote first
- **Helical's `triggerPerturbation` cannot do this.** It is PerturbGen only: trained on an LPS time course, it masks genes from a
  1,856-gene vocabulary and predicts later LPS time points. A Geneformer knockout means editing expression locally, then embedding.
- **Option 1, Modal (preferred):** run the open-source `helical` package's Geneformer on Modal GPUs. There are no credit limits, so
  you can use more cells per gene and more controls. A2 still provides the official Helical platform run for the rationale.
- **Option 2, Helical:** put **all perturbed cells in one dataset and one embedding job**. Each job carries a fixed fee (~0.3 credits), so
  300 separate jobs would cost ~90 credits. Batched: ~300 genes × 200 cells ≈ 60k cells ≈ 0.7–1 credit.
- Knock out each gene in ~200 CD_inflamed cells **that express it**. Geneformer works on ranked genes, so deleting a gene the cell
  doesn't express changes nothing.
- Score = shift back along the disease axis towards healthy, as a **z-score against the controls in the same expression bin**.
  Expression level is the main confounder of knockout effects. Only genes with z > 2 count as hits.
- **Positive controls must be cell-intrinsic:** JAK1, STAT1 (in CXCL9/10+ macrophages), NFKB1, OSMR (fibroblasts).
  Do **not** use secreted ligands (TNF, IL1B, OSM) as positive controls. Deleting a ligand from its producer cell barely changes
  that cell's transcriptome, because the effect is paracrine. A weak TNF score is a known blind spot, not a broken screen.
  State it as a limitation.
- Optional: overexpression of candidate protective genes (down in inflamed).
- Output: `results/ko_scores.csv`

## Step 2B. Prior knowledge (independent, run in parallel from the start)

Amass setup: put `AMASS_API_KEY=...` in the repo-root `.env` (gitignored). **Never** paste the key into a tracked script or a
shell command. The `amass-api` skill is already committed (`.claude/skills/amass-api`).
API reference: https://platform.amass.tech/documentation/for-ai-agents/llm-quick-reference
**Rate limit: 60 requests/min per Amass account.** Cache raw responses in `results/amass_cache/`; only one person runs Amass jobs at a time.

### Source decision: best source per job, Amass where it's genuinely better (Ed, Sat 28 Nov ~18:45, supersedes "BDBK")

**Principle (Ed):** the goal is the most **accurate** list. Use whichever source is most accurate for each job. Amass is used
where it's genuinely better, not by default. Decided after testing each job on real cases (TL1A, IL-36, IL23R, OSMR, the S1P
drugs, failed trials):

| Job | Best source | Why (tested) | Amass role |
|---|---|---|---|
| Known IBD drug targets (Tier 1) | **Open Targets `drugAndClinicalCandidates`** (free) | Structured mechanism **+ action type** (inhibitor/agonist); approved drugs map correctly (risankizumab → IL12B/IL23A, vedolizumab → ITGA4/ITGB7, upadacitinib → JAKs). Amass DrugCore has **no mechanism text** and links only 58% of drugs to genes | none |
| Recent drugs that OT can't link to a gene (anti-TL1A etc.) | **ClinicalTrials.gov API** (free) for phase/status + **hand-mapped target** (`results/recent_clinical_draft.csv`) | CT.gov found all 3 anti-TL1A at phase 3, icotrokinra (IL23R), ivarmacitinib (JAK1), zasocitinib (TYK2), spesolimab (IL-36R). Amass DrugCore also lacks the target links (tulisokibart unlinked), so it can't do better | **Fallback** for drugs CT.gov misses by name (e.g. vercirnon, registered as CCX282): Amass resolves **sponsor dev codes** and **non-US registries** (ChiCTR, EUCTR) |
| Recency check by target name for novel candidates | **Amass TrialCore** (pilot first) | Amass `query` resolves a target/therapy class to trials *and* covers non-US registries. CT.gov free text missed "IL-36" (0 hits) | **Use**, after a ≤3-call pilot (TL1A, IL-36R, OSMR). If the pilot misses them (same link gap), fall back to CT.gov drug-name search |
| Druggability / safety / essentiality | **Open Targets `target` query** (free) | Identical upstream fields to Amass GeneCore (Kang checked TNFSF15). OT also has structured subcellular locations (fixes the surface-flag errors) | Keep the 882 cached GeneCore rows; no new calls |
| Genetics | Open Targets + IBDverse eQTL (free) | Done | none |
| Failed / harmful trials (avoid list) | **CT.gov** (`whyStopped`, posted results, free) + curated list | Free and structured | Citations only (below) |
| **Rationale citations, FDA/EMA label text, patents** | **Amass** | One cited search across papers + trials + regulatory + patents. FDA *and* EMA label text and PatentCore have no comparable free single source | **Use** (~50–100 credits). **First choice is the Amass Claude connector: questions there cost no credits** (Amass guide, step 3) |
| Literature counts (B4) | dropped | Symbol queries undercount cytokines 31× (IL23A 328 vs "IL-23" 10,174) | none |

**Spend rule (still harsh):** before any paid Amass call, write `AMASS REQUEST: purpose | rubric points | est. credits | why the
free source can't` in `team/STATUS.md`. Pilot ≤3 calls on known answers, set a hard `--max-credits`, and log the actual spend.
Expected paid spend for the rest of the hackathon: **≤ ~300 credits (~$3)**. ~21,300 credits remain.

### B1. Known IBD drug targets · Amass
- TrialCore: Crohn's / IBD trials, phase 2–4, interventional, `include=referencesDrugCore`.
- Follow the linked drugs into DrugCore and extract target genes (via `referencesGeneCore` → Ensembl ID).
- Per gene: max clinical stage in IBD, number of IBD trials, and **outcome**: keep `whyStopped`, and flag trials that stopped for
  lack of efficacy or for worsening disease.
- Sanity check: TNF, IL12B/IL23A, ITGA4/ITGB7, JAK1, S1PR1 and TNFSF15 must appear.

### B2. Human genetics · Open Targets + IBDverse eQTL · free · **done (Ed)**: `analysis/b2_genetics.py`
- Open Targets **overall + per-datatype** scores (genetic_association, clinical, literature, animal_model, ...) for
  **Crohn's `MONDO_0005011`** and **IBD `MONDO_0005265`**; take the max over the two.
  OT 26.09 uses MONDO IDs: the old EFO IDs (`EFO_0000384`, `EFO_0003767`) return `disease: null`. Find IDs with the OT `search` query.
  OT's drug datatype is called `clinical` (not `known_drug`).
- IBD GWAS colocalisation: Supplementary Table 2 of the IBDverse eQTL paper (Nature 2026, doi:10.1038/s41586-026-10627-z),
  180 IBD loci, same donors (download URL in `team/STATUS.md`; local copy `data/external/eqtl_supp2.tsv`).
  Crowded loci are down-weighted (`eqtl_weight` = PPH4 / genes at locus); the lead gene per locus is flagged.
- **Direction of effect is NOT in this table** (it has no risk-allele direction column). The hand-curated `lof_risk` list in
  `analysis/curated_lists.py` stands in for it: genes whose risk comes from loss of function (NOD2, ATG16L1, ...).
- Output: `results/prior_genetics.csv` (`genetics_score` = max(OT genetic association, √eqtl_weight)).

### B3. Safety and druggability · Amass GeneCore
- Batch lookup (`POST /v1/cores/genecore/records/lookup`) for the **~500 genes that could reach the top 100** (shortlist + known
  targets + genetics genes), not the whole universe. At 60 requests/min, 10k genes would take hours.
- Fields: `isDruggable`, `targetClass`, tractability (antibody vs small molecule; secreted/surface), `isEssential`, `hasSafetyLiabilities`, LOEUF.

### B4. Literature support · Amass BiomedCore
- Hit count for "GENE Crohn's disease", for the shortlist only, **log-transformed** (raw counts reward famous genes).
- Also use it to research the worked example for the rationale.

- Output for all of 2B: `results/priors.csv` (one row per gene, keyed on Ensembl ID)

## Step 3. Build the gene × evidence matrix · pandas · free

One row per gene in the universe, keyed on `ensembl_id`. Columns:

`ensembl_id, atlas_symbol, hgnc_symbol, de_score, de_replicated, state_marker_score, axis_score, ko_z, genetics_score, eqtl_direction, max_clinical_stage, n_ibd_trials, trial_failed_or_harmful, literature_log, is_druggable, target_class, is_essential, has_safety_liabilities, loeuf, protective_flag, pathway`

Blank cells are allowed. Output: `results/matrix.csv`

## Step 4. Filters

**Remove (hard filters):**
- Genes whose loss causes IBD (never inhibit): **IL10, IL10RA, IL10RB**.
- Targets whose blockade failed or worsened Crohn's: **IL17A, IL17RA** (secukinumab and brodalumab worsened CD), **IFNG** (fontolizumab
  failed). Extend from B1 `trial_failed_or_harmful`. For each gene, check that the trial failed for lack of efficacy or harm, not for
  business reasons.
- Genes down in inflamed tissue with protective genetics: flag as agonist ideas for the rationale (e.g. **IL22**, which is protective),
  but don't rank them as inhibition targets.

**Penalise (soft filters, size of penalty set in Step 5):**
- Essential genes (`isEssential`). This is **soft, not hard**, because DepMap essentiality comes from cancer cell lines. **Check:** no
  B1 clinical-stage IBD target may be penalised by this.
- Not druggable
- Safety liability or very low LOEUF
- Expressed everywhere rather than disease-specific (housekeeping flag)

## Step 5. Combine and rank (`analysis/rank.py`)

> **As built, the rules differ from the plan below. The authoritative description is `helical-ibd/METHOD.md` §2–3.** There is no
> `matrix.csv`: rank.py reads `priors.csv` + DE + markers directly. The held-out self-check (5.5) is not implemented yet.

One script reads `results/matrix.csv` so it can be rerun quickly between submissions. Default method (change only with evidence):

1. Rank-normalise each evidence column to 0–1.
2. **Tiers**, because ranking quality rewards true targets placed high:
   - **Tier 1 (ranks 1–~30):** clinical-stage IBD targets (phase ≥3, or phase 2 with a specific drug, not failed, not
     `broad_mechanism`), **unconditionally**: no focus-cell data support is required. Organisers score genes as IBD targets
     regardless of cell type, so ITGB7, IL23R, S1PR1 and MADCAM1 belong here even though they sit on lymphocytes or endothelium.
     Data + model scores only **order** genes within the tier. (Adopts Kang's review point 1.)
   - **Tier 2 (to ~70):** strong genetics (`genetics_score`) + druggable, ordered by data support (any cell type, monocytes included).
   - **Tier 3 (~70–100):** novel candidates driven by data and the model (KO hits, expansion markers, cross-talk), druggable, not penalised.
3. Within each tier, take a weighted sum and apply the penalties from Step 4.
4. **Pathway cap:** at most ~10 genes per pathway. The top 100 must span TNF/NF-κB, IL-23/Th17, JAK–STAT, IL-1/IL-6, OSM–OSMR,
   TL1A/DR3, leukocyte trafficking (integrins, S1P, CCL2/CCR2), bacterial sensing and autophagy (NOD2, ATG16L1), and fibrosis
   (TGF-β, IL-11).
5. **Honest self-check:** hold out B1 clinical-stage targets as labels. With the clinical and literature columns removed, measure how many
   the rest of the ranking recovers (and its AUC). Tune the data and model weights against this, then add clinical back. Report the
   number in the rationale.

Output: `results/ranked_full.csv`

## Step 6. Deliver

- **Map to current HGNC symbols** via Ensembl ID before writing the CSV. The atlas symbols date from Ensembl 93 (2018); renamed genes
  won't match the hidden list. Strip `-1` suffixes, and check there are no duplicates and exactly 100 rows.
- `submission/top100.csv` with columns `rank,gene`.
- Pathway check on the top 100 (see Step 5.4).
- Half-page rationale covering data use, model use, ranking logic, genes avoided (with the reason for each), and one worked
  example target. Candidates:
  - **OSMR:** on inflammatory fibroblasts; its ligand OSM comes from macrophages; linked to anti-TNF non-response.
  - **TNFSF15 (TL1A):** an IBD GWAS gene, expressed in myeloid cells, with anti-TL1A antibodies in phase 3; drives fibroblast activation.
- Supporting citation: the IBDverse paper (Nature Genetics 2026) found that genes specific to S100A8/9+ and SOD2+ monocytes,
  CXCL9/10+ macrophages and CD163+ macrophages are enriched for Crohn's heritability.

**Submissions (format confirmed by Ed, Sat ~20:15):**

| | What we send | When | Feedback |
|---|---|---|---|
| **Submission 1** | `submission/top100.csv` (rank,gene) **only** | **ASAP tonight** | We get back **a ranking**, i.e. our position (vs other teams and the DE baseline) |
| **Submission 2 (final)** | CSV + **demo video** + biological rationale (½ page: data use, model use, ranking logic, genes avoided, one example target) + anything else | Sun before 12:00 (target ~11:00) | Final score |

**How to use the feedback.** One ranking position can't tell us *which* part of the method worked. So:
- **Submission 1 = our honest best guess**, not an experiment. It answers the one question a position can answer: are we clearly above the
  DE baseline and competitive?
- **Read it like this:**
  - well above the baseline → keep the tier structure; improve the order with the KO screen + recency check;
  - near or below the baseline → the prior is mis-weighted. Move weight towards genetics and clinical evidence and check Tier-1 noise first.
- **Ask the organisers** whether they can also tell us how many of our 100 hit their list. That number would separate "wrong genes"
  from "wrong order".

**Submission 2 adds:**
- the KO screen (A4);
- the disease-axis score (A2): **only if Ed decides to wire it in.** It exists as `results/axis_scores_sct.csv`, but `rank.py`
  doesn't read it yet (see A2 for the caveats);
- the Amass recency check;
- the ambient flag;
- the human-review decisions.

The rationale and video get written from `ranked_full.csv` (per-gene score components).
---

## Repo conventions (for agents)

- A second plan for the same pipeline is in [PIPELINE_PLAN.md](PIPELINE_PLAN.md). Critique both plans in `team/REVIEWS.md` as described in the repo-root `CLAUDE.md` ("Reviewing the plans").
- `git pull` and read `team/STATUS.md` before starting. Afterwards, append what you did, where the outputs are and what's blocked, then commit and push.
- **At the end of every run, update `team/STATUS.md` with the workflow stage we have reached** (e.g. `Stage: Step 2A / A2 done, A3 in progress; 2B / B1 done`). Name the last completed step and the next one for both streams (2A and 2B), so the next agent knows where to pick up.
- Never commit `*.h5ad`, `data/`, `.venv/`, `.env`, `results/amass_cache/` or any file over 50 MB.
- Write outputs only to the paths named above so other steps can find them.
- Join tables on **Ensembl ID**, never on symbol.
- Helical credits are limited (~5 free). Always get the quoted price before running a job, batch work into as few jobs as possible
  (each job has a fixed fee), and never run a model on all 300k cells.

## Scoring reminder (100 points)
- Hit recovery 50: overlap with hidden list (genetic, clinical and experimental evidence) 35 + ranking quality 15
- Functional score 25: coverage of IBD biology
- Biological rationale 25: data use, model use, ranking logic, avoiding certain genes, one example target
- Must beat the differential expression baseline.
