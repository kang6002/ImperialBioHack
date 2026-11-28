# Methodology and rationale

```mermaid
flowchart LR
  subgraph A["Lane A: our data (IBDverse atlas)"]
    A1["A1 Pseudobulk DE<br/>(fibroblasts + 3 macrophage states)"]
    A2["A2 Disease-axis score<br/>(Geneformer, Helical)"]
    A3["Expanding-state markers"]
  end
  subgraph B["Lane B: prior knowledge"]
    B1["B1 Known IBD targets<br/>(Open Targets + recent trials)"]
    B2["B2 Genetics<br/>(Open Targets + IBDverse eQTL)"]
    B3["B3 Druggability + safety"]
  end
  A1 --> M["Gene × evidence matrix"]
  A3 --> M
  A2 -.-> M
  KO["A4 Knockout pilot<br/>(controls did not separate)"] -.-> M
  B1 --> M
  B2 --> M
  B3 --> M
  M --> F["Filters"] --> R["Tiered score + rank"] --> T["Top 100"]
  style KO stroke-dasharray: 5 5
```
The diagram shows the evidence streams available for an atlas-assisted ranking. The literature candidate uses atlas expression for eligibility, but not DE, markers, the disease axis or knockout scores for ordering.

**Ranking.** Three tiers:
1. targets of specific inhibitory drugs at phase ≥3 in IBD;
2. strong genetics or clinical evidence, plus druggability;
3. novel, atlas-led genes with clinical-grade druggability.

The literature candidate contains 10 Tier-1 and 90 Tier-2 targets. A separate submission-2 proposal keeps those genes and uses a small atlas bonus within Tier 2; it cannot trade away clinical or functional coverage to promote an inflammation marker.

**Data use.** IBDverse terminal ileum (343 donors), with the donor as the unit of replication.
- Pseudobulk DESeq2 in fibroblasts and three macrophage states (inflamed Crohn's vs healthy donors), adjusted for cohort, sex, age in decades and cell count (except ITGA4+). Cross-cohort replication limits sampling noise; decade bins do not rule out residual confounding by age.
- Markers of expanding cell states. QC showed the "S100A8/9+" and "SOD2+" monocyte labels are mostly neutrophils (FCGR3B+, FCN1−).

**bioFM use.** We embedded the 69,005 focus cells with Geneformer (Helical) and built a healthy → inflamed axis per cell type from
donor centroids. In the three scored labels it separates held-out donors (AUC 0.82–0.83). Gene associations, including the within-Crohn's check, use the full-data axis: they are not held-out predictions of drug response. The proposed bonus uses this signal. The initial fibroblast knockout pilot did not separate positive controls from negatives, so it earns no ranking weight.

**Removing targets that don't make sense.**
- **Technical:** mitochondrial, ribosomal, stress and sex genes removed, plus genes too lowly expressed to test. All top-100 genes
  are expressed in the atlas.
- **Wrong direction:** IL10 and its receptors (loss causes IBD), IL-17 (blockade worsened Crohn's), PD-1/PD-L1, and agonist-only
  programmes.
- **Not real targets:** biomarkers (S100A8/9), essential and housekeeping genes, and drug-mapping artefacts (ITGB1, IL1RAP).
- **Kept out of Tier 1:** failed programmes (SMAD7, IFNG) and non-specific drugs (steroids, 5-ASA, thiopurines).

**Backup example: CD40 (#18 in the literature candidate).**
1. **Genetics:** an IBD risk locus (score 0.90).
2. **Data:** up in inflamed CD163-hi macrophages (log2FC +1.04, padj 4×10⁻⁸, replicated in both cohorts); expressed by
   macrophages, not contaminating T cells.
3. **bioFM:** tracks the CD163-hi disease axis (ρ = +0.53; +0.41 within Crohn's donors); this is association, not evidence of response to blockade.
4. **Experiment:** CD40- and CD40L-deficient mice are protected from DSS colitis (Danese *et al.*, *Gut* 2007, found via Amass).

**Mechanism:** T-cell CD40L drives macrophage inflammation through CD40, an antibody-tractable surface receptor.
**Limitation:** the only IBD trial is a single-arm phase 2a of ravagalimab in UC (18% endoscopic improvement, no placebo).

Comparison with other examples:
- **TL1A (#3):** the lead example in the v2 rationale rests on genetics and phase-3 trials, not strong DE.
- **OSMR:** strong fibroblast data, but anti-OSM was withdrawn in Crohn's and anti-OSMR was stopped for futility in UC.
