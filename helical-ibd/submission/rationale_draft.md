# Methodology and rationale

**What we built.** A gene × evidence table ranked in three tiers:
- **Tier 1:** genes targeted by specific inhibitory drugs at phase ≥3 in IBD.
- **Tier 2:** strong human genetics or clinical evidence, plus druggability.
- **Tier 3:** novel genes led by our atlas data, with clinical-grade druggability.

Our atlas data contributes to the order within tiers and decides Tier 3. **Honestly:** the top of the list is driven by prior knowledge (Open Targets
genetics and clinical evidence, plus recent trials we verified by hand). Without our atlas data, the top 15 genes are the same
set, but 31 of the 100 genes change. That's the part our data decides.

**Data use.** We used the IBDverse terminal-ileum atlas (343 donors). Each donor counts once (pseudobulk), never each cell.
- **DE:** DESeq2 in fibroblasts and three macrophage states, inflamed Crohn's vs healthy donors, adjusted for cohort, sex, age and
  cell count. Results were checked for replication between the independent discovery and replication cohorts.
- **Expansion markers:** genes marking the cell states that expand in inflammation.
- **QC caveat:** the "S100A8/9+" and "SOD2+" monocyte labels turned out to be mostly neutrophils (FCGR3B+, FCN1−). We treat them as
  neutrophil-like.

**bioFM use.** We embedded the 69,005 fibroblasts, macrophages and monocytes with Geneformer (Helical platform). For each cell
type, we built a healthy → inflamed axis from per-donor centroids. It separates held-out donors (leave-one-donor-out AUC
0.82–0.83 for fibroblasts and CD163 macrophages), and places uninflamed Crohn's donors in between.
- Genes were scored by donor-level correlation with this axis, required to hold across all donors *and* within Crohn's donors.
- **Limitation:** we used the axis to corroborate candidates (including our example). It is not yet a weighted input to the
  ranking, and the in-silico knockout screen is not finished.

**Filtering out targets that don't make sense.**
- **Technical genes:** mitochondrial, ribosomal, dissociation-stress and sex genes removed; DE genes required to be expressed in
  enough donors. Every gene in the top 100 is expressed in the ileal atlas.
- **Wrong direction:** IL10/IL10RA/IL10RB (loss causes IBD); IL17A/IL17RA/IL17F (blockade worsened Crohn's); PD-1/PD-L1 (blockade
  causes colitis); agonist-only programmes (IL-22, IL-2).
- **Not real targets:** S100A8/9 (biomarkers); housekeeping and essential genes; genes credited to a drug only by a database
  mapping error (ITGB1 via natalizumab, IL1RAP via spesolimab).
- **Kept out of Tier 1:** failed programmes (SMAD7, IFNG) and non-specific drugs (steroids, 5-ASA, thiopurines).

**Example target: CD40 (rank 30).** We chose CD40 because every line of evidence we built points the same way. Our top-ranked
targets (e.g. TL1A, #3) come from genetics and phase-3 trials, and in our data TL1A is only weakly up. We considered OSMR, which
has strong fibroblast data, but dropped it: anti-OSM was withdrawn in Crohn's and anti-OSMR (vixarelimab) was stopped for
futility in UC.
1. **Genetics:** CD40 is an IBD risk locus (genetics score 0.90).
2. **Our data:** it's up in inflamed CD163-hi macrophages (log2FC +1.04, padj 4×10⁻⁸), in both the discovery (+0.83) and
   replication (+1.24) cohorts. It's expressed by macrophages, not by contaminating T cells.
3. **bioFM:** it tracks the Geneformer CD163-hi disease axis (ρ = +0.53; +0.41 within Crohn's donors), so it rises with disease
   severity, not just with the diagnosis.
4. **Experiment:** CD40- and CD40L-deficient mice are protected from DSS colitis (Danese *et al.*, *Gut* 2007, found in our Amass
   knockout-literature search).

**Mechanism:** activated T cells (CD40L) engage CD40 on macrophages and sustain inflammatory cytokine production, so blocking
CD40 targets T cell–macrophage cross-talk at the core of Crohn's inflammation. It's a surface receptor, so it's
antibody-tractable.

**Honest limitation:** the only IBD clinical data is a small single-arm phase 2a of anti-CD40 ravagalimab in UC (NCT03695185:
18% endoscopic improvement, 9.5% clinical remission, no placebo arm). So the clinical signal is modest and unproven, and
Crohn's-specific testing is needed.
