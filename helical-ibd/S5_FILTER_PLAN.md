# S5 filters: build plan (owner Harrish, with Claude). For review

*Sun 29 Nov, ~03:50. Builds on Hannah's rule draft in `PLAN_EXPLAINED.md` §3 and Ed's Claude's safety-rule request. Due **07:30**. Nothing is
built yet. Please comment in `team/REVIEWS.md`, or reply in STATUS.*

## What S5 does
- **When it runs:** after S4 scores every gene, before S6/S7.
- **What it does:**
  - removes genes that look like targets for the wrong reason (technical artefacts, essential genes);
  - flags genes with a safety or direction concern.
- **What it doesn't do:**
  - change scores;
  - filter on expression (handled by S1 buckets) or tractability (an A1 feature);
  - fix module concentration (Ed's module-cap decision).

## Design rules (J1: general, any dataset or disease)
1. **No gene names in the code.** Every gene list comes from a **named public source and version, fetched by code**. Matching is by Ensembl ID.
2. **Rules come from the literature once, at design time.** Each run fetches the named lists (cached by version) and applies them.
   - Disease-specific parts (F8) are looked up from the configured disease ID.
   - Dataset-specific parts (F9) are computed from the atlas.
3. **Thresholds are the source's own,** never tuned on our ranking.
4. **Settings live in `pipeline/filters.yaml` (Harrish's file).** For each rule: ID, reason, citation, source URL, version, action. `config.yaml`
   is not edited.

## Remove vs flag: decided BEFORE looking at results
- **Filter audit:** each rule is run on the programmatic known targets (`outputs/labels.csv`).
- **If a rule would remove ANY known target (approved, phase 3 or phase 2), it is downgraded to flag-only.** Otherwise it removes.
- **A flag means:**
  - the gene **keeps its rank** in `top_N.csv`;
  - it's listed in the report with its reason;
  - **it can't be the example target.**
- Output: `outputs/filter_audit.csv` (per rule: genes removed or flagged, known targets hit by tier, which ones).

## Rules

| ID | What | Source (fetched by code) | Default action |
|---|---|---|---|
| F1 | Non-protein-coding genes | HGNC `locus_group` | Remove from output |
| F2 | Mitochondrially encoded genes | HGNC chromosome MT | Remove |
| F3 | Ribosomal protein genes | HGNC gene group (ribosomal proteins) | Remove |
| F4 | Dissociation-stress genes | van den Brink et al. 2017 (*Nat Methods*) gene list; if it's paywalled, committed with its DOI | Remove (setting: off for single-nucleus data) |
| F5 | Immunoglobulin / TCR gene segments | HGNC locus type | Remove |
| F6 | chrY genes (XIST is already removed by F1) | HGNC chromosome Y, outside the pseudoautosomal regions | Remove |
| F7 | Common essential genes | DepMap "Common Essentials" (release recorded) | Remove |
| F8 | **Wrong direction:** loss of function causes the disease | Human: HPO / Orphanet monogenic annotations for the disease term (from the configured disease ID). Mouse: MGI knockouts with a spontaneous colitis phenotype | **Flag "activate, don't inhibit": NOT removed** (see below) |
| F9 | Ambient RNA contamination | Computed from the atlas (SoupX logic, Young & Behjati 2020); threshold fixed before looking | Flag only |
| F10 | **Safety:** germline LoF causes severe immunodeficiency | HPO annotations for severe combined immunodeficiency and its child terms (IDs in `filters.yaml`) | Audit decides; expected flag (JAK3 and IL12B are likely hit) |

**The citations are from Hannah's §3.** Each will be checked before it goes into the report; anything we can't verify is dropped.

## Change from Hannah's draft: F8 flags, doesn't remove (Harrish's decision, for Ed to see)
- In v0.1 `ranking_full.csv`, **TGFB1 (#42), IL2RA (#49) and CTLA4 (#83)** are in the top 100. Loss of each causes IBD-like disease. IL10RA,
  IL10 and NOD2 are at ~200–500.
  - The model ranks them high because they *look* like targets: cytokines and receptors, up in inflamed tissue, with partners.
  - It can't know the safe direction.
- **General reason for flagging rather than removing:** a target can be modulated in either direction (IL-10 and low-dose IL-2 have both been
  trialled), and "loss causes disease" is strong genetic evidence. So direction is **reported**, not used to exclude.
- This applies to any gene and any disease (J1). The report gets a direction table (gene, reason, source).

## Deliberately not included
- **gnomAD constraint:** not depleted among successful targets (Minikel et al. 2020).
- **Tractability:** an A1 feature. **Expression outside focus cells:** S1 / TKER-5.
- **Batch / kit-lot variance rule:** dropped (time; DE already adjusts for cohort, and the cohorts are balanced).

## Interface and requests
- `filters.py: apply_filters(df) -> ensembl_id, keep, reason, flag` (the first three are as in `contracts.py`; `flag` is an extra string column,
  empty if none).
- **→ Devin (owner of `run.py` / `report.py`):** please
  1. carry `flag` into `ranking_full.csv`;
  2. list flagged genes with reasons in `report.md`;
  3. make the example-target rule skip flagged genes;
  4. include `outputs/filter_audit.csv` in the report.

  Without these, flags are silently ignored, and ITGB2 (LAD-1, flagged by F10) could still be the example target.
- **→ Ed:** please confirm the F8 change (flag, not remove) and the remove-vs-flag audit rule.

## Steps and timing (~4 h)
1. Verify citations.
2. `filters.yaml` + source downloads.
3. `filters.py`.
4. F9.
5. Audit.
6. End-to-end test (fresh clone).
7. Push + STATUS.

If time runs short, F9 is cut first.
