# Status / handoff notes

Newest entries go at the top. Each entry records who you are, the date, what you did, what is in progress, any blockers, and the next step.

---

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
