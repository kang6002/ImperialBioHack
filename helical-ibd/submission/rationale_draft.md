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
  A2 --> M
  KO["A4 Knockout pilot"] -.-> H["Controls did not separate: not scored"]
  B1 --> M
  B2 --> M
  B3 --> M
  M --> F["Safety and tractability filters"] --> R["A: Clinical · B: Genetics · C: Atlas + model"] --> T["Top 100"]
  style KO stroke-dasharray: 5 5
```
**Why three sections?** A target can drive disease without being strongly upregulated; a transcript can rise without being a useful target. We therefore rank ten specific, late-stage IBD drug targets first, followed by 80 genes with human IBD genetics and either clinical-grade tractability or a known immune/stromal role. The last ten earn their place through replicated upregulation **and** association with a Geneformer disease axis in the same macrophage or fibroblast state. We require clinical-grade tractability but no prior IBD evidence, so two targets enter on atlas and model evidence alone. Atlas evidence adds at most 0.05 within a section and cannot move a target across sections.

**Example: TL1A (TNFSF15), rank 4.** A strong human IBD genetic association and specific phase-3 anti-TL1A programmes support targeting this cytokine. Its expression in inflamed fibroblasts links it to the stromal response; differential expression alone would not have put it this high. Conversely, IL23R qualifies despite low receptor expression in focus cells: a direct antagonist reached phase 3 and inflammatory macrophages produce both IL-23 subunits.

**What the model contributes.** In 343 terminal-ileum donors we analysed pseudobulk expression rather than treating cells as replicates. Geneformer embeddings of 69,005 focus cells distinguish inflamed from healthy held-out donors in the three scored labels (AUC 0.82–0.83). INHBA, for example, is up in fibroblasts in both cohorts and tracks the fibroblast axis (ρ = 0.34). Gene associations use the full-data axis, not held-out treatment responses; age adjustment in decades does not remove all confounding.

**Why not just take the strongest DE hits?** The combined list covers 12 curated pathways compared with six for our simple DE baseline. We exclude harmful or wrong-direction targets such as IL17A and NOD2 and failed programmes such as anti-CXCL10. Single-gene deletion did not distinguish positive from negative controls, so it contributes no ranking evidence. Neither expression nor an axis association establishes that inhibiting a gene will help.
