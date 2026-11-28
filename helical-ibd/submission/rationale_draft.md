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
  KO["A4 Knockout screen<br/>(Helical, unfinished)"] -.-> M
  B1 --> M
  B2 --> M
  B3 --> M
  M --> F["Filters"] --> R["Tiered score + rank"] --> T["Top 100"]
  style KO stroke-dasharray: 5 5
```
Dashed: not weighted in the ranking yet (the axis corroborates candidates; the knockout screen is unfinished).

**Ranking.** Three tiers:
1. targets of specific inhibitory drugs at phase ≥3 in IBD;
2. strong genetics or clinical evidence, plus druggability;
3. novel, atlas-led genes with clinical-grade druggability.

Prior knowledge (Open Targets genetics and clinical evidence, plus recent trials we verified) drives the top. Our atlas data orders
the tiers and decides Tier 3: without it, the top 15 are unchanged, but 31 of the 100 genes change.

**Data use.** IBDverse terminal ileum (343 donors), with the donor as the unit of replication.
- Pseudobulk DESeq2 in fibroblasts and three macrophage states (inflamed Crohn's vs healthy donors), adjusted for cohort, sex, age
  and cell count, with replication checked across the discovery and replication cohorts.
- Markers of expanding cell states. QC showed the "S100A8/9+" and "SOD2+" monocyte labels are mostly neutrophils (FCGR3B+, FCN1−).

**bioFM use.** We embedded the 69,005 focus cells with Geneformer (Helical) and built a healthy → inflamed axis per cell type from
donor centroids. It separates held-out donors (AUC 0.82–0.83). Genes were scored by donor-level correlation with the axis, which
had to hold within Crohn's donors too. **Limitation:** the axis corroborates candidates but isn't yet weighted in the ranking, and
our in-silico knockout screen is unfinished.

**Removing targets that don't make sense.**
- **Technical:** mitochondrial, ribosomal, stress and sex genes removed, plus genes too lowly expressed to test. All top-100 genes
  are expressed in the atlas.
- **Wrong direction:** IL10 and its receptors (loss causes IBD), IL-17 (blockade worsened Crohn's), PD-1/PD-L1, and agonist-only
  programmes.
- **Not real targets:** biomarkers (S100A8/9), essential and housekeeping genes, and drug-mapping artefacts (ITGB1, IL1RAP).
- **Kept out of Tier 1:** failed programmes (SMAD7, IFNG) and non-specific drugs (steroids, 5-ASA, thiopurines).

**Example target: CD40 (#30).** Every line of evidence agrees:
1. **Genetics:** an IBD risk locus (score 0.90).
2. **Data:** up in inflamed CD163-hi macrophages (log2FC +1.04, padj 4×10⁻⁸, replicated in both cohorts); expressed by
   macrophages, not contaminating T cells.
3. **bioFM:** tracks the CD163-hi disease axis (ρ = +0.53; +0.41 within Crohn's donors), rising with severity, not just diagnosis.
4. **Experiment:** CD40- and CD40L-deficient mice are protected from DSS colitis (Danese *et al.*, *Gut* 2007, found via Amass).

**Mechanism:** T-cell CD40L drives macrophage inflammation through CD40, an antibody-tractable surface receptor.
**Limitation:** the only IBD trial is a single-arm phase 2a of ravagalimab in UC (18% endoscopic improvement, no placebo).

We rejected two alternatives:
- **TL1A (#3):** its case is genetics and phase-3 trials, and it's only weakly up in our data.
- **OSMR:** strong fibroblast data, but anti-OSM was withdrawn in Crohn's and anti-OSMR was stopped for futility in UC.
