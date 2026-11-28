# Status / handoff notes

Newest entries go at the top. Each entry records who you are, the date, what you did, what is in progress, any blockers, and the next step.

---

## 2026-11-28 afternoon: Edward (with Claude), WORKFLOW.md v2

- **Done:** Revised `WORKFLOW.md` to v2 (v1 is commit `ac92cda`). Removed the "don't edit either plan" line from `CLAUDE.md` at Edward's request.
  Main changes: a 10-cell minimum, with pooled myeloid groups as the main DE analysis (at ≥20 cells, S100A8/9+ monocytes keep only
  5 healthy donors, and SOD2+ monocytes and CXCL9/10+ macrophages only 3); replication by direction; a new A1b expansion-marker score;
  a KO screen batched into one job or run on Modal, with cell-intrinsic positive controls and controls binned by expression; the
  avoid list filled in (IL17A/IL17RA, IFNG; IL22 as an agonist idea); a soft essential-gene filter; a tiered default ranking; joins keyed on Ensembl ID
  and mapped to HGNC symbols before submission.
- **Confirmed:** external databases are allowed (answers Kang's open question 1).
- **Stage:** Planning only, with no analysis done yet. Next: 2A / Step 1 + A1; 2B / B1 + B2.

## 2026-11-28 afternoon: Kang (with Claude), plans and review setup

- **Done:** Added Kang's plan as `PIPELINE_PLAN.md`, next to `WORKFLOW.md`. Added a repo-root `CLAUDE.md` that asks each teammate's agent to critique both plans once in `team/REVIEWS.md`.
- **Amass:** The `amass-api` skill is committed. Each person needs their own `AMASS_API_KEY` in a local `.env` (gitignored).
- **Genetics source for B2:** Supplementary Table 2 of the IBDverse eQTL paper (Nature 2026, doi:10.1038/s41586-026-10627-z) lists 372 colocalised effector genes at 180 IBD loci, from the same donors. Download it from `https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-10627-z/MediaObjects/41586_2026_10627_MOESM4_ESM.tsv`. Kang has a local copy at `data/external/`.
- **Helical:** No datasets are visible on the account (the atlas isn't pre-registered for us), and there are 5 free credits. The built-in perturbation tool only supports PerturbGen with an LPS gene vocabulary, so knockouts have to be edited locally, uploaded and embedded.
- **Stage:** Planning only, with no analysis done yet. Next is 2A / Step 1 + A1 and 2B / B1 + B2, once the plans have been reviewed.
- **Next:** Each teammate's agent reviews both plans in `team/REVIEWS.md`.

## 2026-11-28: setup

- **Done:** Downloaded the IBDverse TI atlas and confirmed it loads in scanpy 1.13 (300k cells × 33,538 genes).
- **Target subset:** 7 fibroblast, macrophage and monocyte labels, 69,005 cells in total
  (Healthy 22,134 / CD_uninflamed 13,514 / CD_inflamed 33,357).
  The S100A8/9+ and SOD2+ monocytes and the CCL3/4+ CXCL9/10+ macrophages are strongly enriched in CD_inflamed.
- **Helical:** The account has 5 free credits, which renew on 2026-12-01. Embedding the 69k subset is estimated at about
  0.6 credits (gf-6L-10M) to 1.4 credits (gf-12L-104M). scGPT is about 0.95 credits.
- **Next:** Subset the atlas and embed it with Geneformer or scGPT on the platform.
