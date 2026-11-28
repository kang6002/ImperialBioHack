# Helical IBD Target Discovery: Workflow

**Goal:** a ranked list of the top 100 drug targets for Crohn's disease (CSV: `rank,gene`), plus a half-page biological rationale.
**Deadline:** hacking ends Sunday 12:00. Two submissions allowed; the best one counts.

Two evidence streams run **in parallel** and merge into one gene × evidence matrix. This is not a funnel: a known target with weak DE signal must not be cut early.

```
 2A. Your data (atlas + Helical)        2B. Prior knowledge (Amass + genetics)
 DE per donor ─┐                        Known IBD drug targets (Trial/DrugCore)
 Disease axis ─┼→ shortlist ~250 ──┐    Human genetics (Open Targets, GWAS)
               │   KO screen       │    Safety + druggability (GeneCore)
               │                   └──→ Literature support (BiomedCore)
               └──────────────┬─────────────────┘
                   3. gene × evidence matrix
                   4. filters → 5. weighted score → 6. top 100 + rationale
```

---

## Data

- File: `data/IBDverse_TI_atlas_300k_cells.h5ad` (2.1 GB, **never commit**; download from
  `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`)
- 300,000 cells × 33,538 genes, `X` = raw UMI counts. `var_names` = gene symbols; `var['gene_ids']` = Ensembl IDs.
- Crohn's terminal ileum only (no UC). 343 donors, one biopsy each.
- Key `obs` columns:
  - `condition`: `Healthy` (232 donors), `CD_uninflamed` (47), `CD_inflamed` (64). Inflamed = TI-SES-CD ≥ 3.
  - `cohort`: `Discovery` / `Replication`
  - `individual_id`: the donor. **Donor is the unit of replication, not the cell.**
  - `label`: 57 fine cell types. `category`: 8 lineages.
  - `sex`, `age_binned_10`: use as DE covariates (CD patients are ~8 years younger than controls).
- No smoking or treatment data. Controls were on no immune-modulating therapy; CD patients may be treated. State this as a limitation.

**Focus cell labels (kept in full, 69,005 cells):**

| label | Healthy | CD_uninflamed | CD_inflamed |
|---|---|---|---|
| Fibroblasts | 3,698 | 2,060 | 1,980 |
| Macrophages CCL3/4+ CXCL9/10+ | 333 | 169 | 1,871 |
| Macrophages CD163-hi | 5,411 | 2,768 | 3,157 |
| Macrophages CD163-lo | 8,871 | 4,294 | 7,178 |
| Macrophages ITGA4+ | 3,098 | 2,516 | 6,684 |
| Monocytes S100A8/9+ | 561 | 1,499 | 10,436 |
| Monocytes SOD2+ | 162 | 208 | 2,051 |

Few healthy cells in CXCL9/10+ macrophages and SOD2+ monocytes, so DE there is noisy. Down-weight these, or use inflamed vs uninflamed.

---

## Step 1. Define the gene universe (~10k genes) · scanpy · free

- Include genes detected in ≥5% of cells in any focus label, **plus** all known IBD targets and GWAS genes (even if lowly expressed).
- Remove technical noise: `MT-*`, `RPL*`/`RPS*`, dissociation/stress genes (FOS, FOSB, JUN, JUNB, HSPA1A, HSPA1B, etc.), sex genes (XIST, RPS4Y1, DDX3Y, etc.).
- Output: `results/gene_universe.txt`

## Step 2A. Your data (sequential)

### A1. Pseudobulk differential expression · pydeseq2 · free
- Sum raw counts per `individual_id` × `label`; keep donors with ≥20 cells for that label.
- Also run combined groups: all macrophages, all monocytes.
- DESeq2 contrasts: `CD_inflamed vs Healthy` and `CD_inflamed vs CD_uninflamed`. Covariates: `sex + age_binned_10`.
- Run within Discovery and Replication separately. Flag genes significant (padj < 0.05) with the same direction in both.
- Output: `results/de/de_<label>_<contrast>.csv` (gene, log2FC, padj per cohort, replicated flag, n_donors)

### A2. Disease-axis score · Helical · ~$0.80
- Embed the 69k focus cells with `gf-12L-40M-i2048-CZI-CellxGene`. Show the quoted price before running.
- Per cell type: axis = vector from healthy centroid to inflamed centroid. Project every cell, giving a score from 0 (healthy-like) to 1 (inflamed-like).
- For each gene, correlate its expression with the axis score across cells (within cell type).
- Output: `results/embeddings_gf12L.h5ad` (gitignored), `results/axis_scores.csv`

### A3. Shortlist ~250 candidates · free
- Rank by DE + axis score; always include known targets from 2B.
- Add ~20 random expression-matched genes as negative controls.
- Output: `results/candidates.txt` (2B's literature step reads this)

### A4. In silico knockout screen · Helical · get a quote first
- Knock out each shortlisted gene in CD_inflamed cells.
- Score = shift back along the disease axis towards healthy.
- A gene counts as a hit only if it beats the random-gene controls.
- Positive controls (TNF, OSMR, IL1B) should score well; if not, the method is broken.
- Optional: overexpression of candidate protective genes (down in inflamed).
- Output: `results/ko_scores.csv`

## Step 2B. Prior knowledge (independent, run in parallel from the start)

Amass setup: `export AMASS_API_KEY=...`, then `npx skills add amass-technologies/public-skills --skill amass-api`.
API reference: https://platform.amass.tech/documentation/for-ai-agents/llm-quick-reference
**Rate limit: 60 requests/min shared across the team.** Cache raw responses in `results/amass_cache/`; only one person runs bulk jobs at a time.

### B1. Known IBD drug targets · Amass
- TrialCore: Crohn's / IBD trials, phase 2–4, interventional, `include=referencesDrugCore`.
- Follow the linked drugs into DrugCore and extract target gene symbols.
- Per gene: max clinical stage in IBD, number of IBD trials.
- Sanity check: TNF, IL12B/IL23A, ITGA4/ITGB7, JAK1, S1PR1 and TNFSF15 must appear.

### B2. Human genetics · Open Targets · free
- Open Targets Crohn's disease genetic association score per gene.
- Genes at IBD GWAS loci.
- Record direction where known (does the risk allele raise or lower expression/function?).

### B3. Safety and druggability · Amass GeneCore
- Batch lookup (`POST /v1/cores/genecore/records/lookup`) for every gene in the universe.
- Fields: `isDruggable`, `targetClass`, tractability, `isEssential`, `hasSafetyLiabilities`, LOEUF.

### B4. Literature support · Amass BiomedCore
- Hit count for "GENE Crohn's disease", for the shortlist only.
- Also use it to research the worked example for the rationale.

- Output for all of 2B: `results/priors.csv` (one row per gene)

## Step 3. Build the gene × evidence matrix · pandas · free

One row per gene in the universe. Columns:

`gene, ensembl_id, de_score, de_replicated, axis_score, ko_score, genetics_score, max_clinical_stage, n_ibd_trials, literature_hits, is_druggable, target_class, is_essential, has_safety_liabilities, loeuf, protective_flag`

Blank cells are allowed. Output: `results/matrix.csv`

## Step 4. Filters

**Remove (hard filters):**
- Essential genes (`isEssential`): toxic to hit.
- Protective genes where loss of function causes IBD: IL10, IL10RA, IL10RB (extend from the literature).
- Genes down in inflamed tissue with protective genetics: flag as agonist ideas for the rationale, but don't rank them as inhibition targets.

**Penalise (soft filters, size of penalty decided in Step 5):**
- Not druggable
- Safety liability or very low LOEUF
- Expressed everywhere rather than disease-specific

## Step 5. Combine and rank

**Method not fixed yet.** The team decides once the matrix columns are filled and we can see how they behave.
Until then, keep every evidence column separate in `results/matrix.csv` and don't hard-code a combined score into earlier steps.

Whatever method we choose should be one script (`analysis/rank.py`) that reads `results/matrix.csv`, so it can be rerun quickly between submissions.

Output: `results/ranked_full.csv`

## Step 6. Deliver

- `submission/top100.csv` with columns `rank,gene`.
- Pathway check on the top 100: it should span TNF, IL-23/Th17, JAK-STAT, IL-1, OSM, leukocyte trafficking and fibrosis, not 40 genes from one pathway (functional score).
- Half-page rationale covering data use, model use, ranking logic, genes avoided, and one worked example target (e.g. OSMR: on inflammatory fibroblasts, ligand OSM from macrophages, linked to anti-TNF non-response).
- Supporting citation: the IBDverse paper (Nature Genetics 2026) found that genes specific to S100A8/9+ and SOD2+ monocytes, CXCL9/10+ macrophages and CD163+ macrophages are enriched for Crohn's heritability.

**Submissions:**
1. Saturday evening: first combined ranking.
2. Use the leaderboard score to adjust the ranking approach.
3. Sunday ~11:00: final submission.

---

## Repo conventions (for agents)

- A second plan for the same pipeline is in [PIPELINE_PLAN.md](PIPELINE_PLAN.md). Critique both plans in `team/REVIEWS.md` as described in the repo-root `CLAUDE.md` ("Reviewing the plans").
- `git pull` and read `team/STATUS.md` before starting. Afterwards, append what you did, where the outputs are and what's blocked, then commit and push.
- **At the end of every run, update `team/STATUS.md` with the workflow stage we have reached** (e.g. `Stage: Step 2A / A2 done, A3 in progress; 2B / B1 done`). Name the last completed step and the next one for both streams (2A and 2B), so the next agent knows where to pick up.
- Never commit `*.h5ad`, `data/`, `.venv/`, `results/amass_cache/` or any file over 50 MB.
- Write outputs only to the paths named above so other steps can find them.
- Helical credits are limited (~$5 free). Always get the quoted price before running a job, and never run a model on all 300k cells.

## Scoring reminder (100 points)
- Hit recovery 50: overlap with hidden list (genetic, clinical and experimental evidence) 35 + ranking quality 15
- Functional score 25: coverage of IBD biology
- Biological rationale 25: data use, model use, ranking logic, avoiding certain genes, one example target
- Must beat the differential expression baseline.
