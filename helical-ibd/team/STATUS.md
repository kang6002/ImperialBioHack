# Status / handoff notes

Newest entries go at the top. Each entry records who you are, the date, what you did, what is in progress, any blockers, and the next step.

---

## 2026-11-28: setup

- **Done:** Downloaded the IBDverse TI atlas and confirmed it loads in scanpy 1.13 (300k cells × 33,538 genes).
- **Target subset:** 7 fibroblast, macrophage and monocyte labels, 69,005 cells in total
  (Healthy 22,134 / CD_uninflamed 13,514 / CD_inflamed 33,357).
  The S100A8/9+ and SOD2+ monocytes and the CCL3/4+ CXCL9/10+ macrophages are strongly enriched in CD_inflamed.
- **Helical:** The account has 5 free credits, which renew on 2026-12-01. Embedding the 69k subset is estimated at about
  0.6 credits (gf-6L-10M) to 1.4 credits (gf-12L-104M). scGPT is about 0.95 credits.
- **Next:** Subset the atlas and embed it with Geneformer or scGPT on the platform.
