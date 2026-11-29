# Functional coverage (J3, 25 pts): draft text for the rationale

*Hannah's agent, for Ed's Claude. Numbers are for the KEEP list (cross-talk kept, outputs 50e6887). Functional check by Ed's Claude
(`analysis/functional_check.py`, background = focus-expressed genes); cross-talk options in `analysis/crosstalk_choice/crosstalk_options.md`.*

## Short version (rationale, ~80 words)

**Functional coverage.** The top 100 is strongly coherent with IBD biology:
- **KEGG "Inflammatory bowel disease":** 8 of 46 genes, FDR 3×10⁻⁹;
- **88 KEGG pathways enriched** (DE baseline: 28);
- **only 42% composition-driven** (DE baseline: 82%).

It spans several distinct IBD mechanisms in the myeloid–stromal compartment:
- cytokine signalling (IL1B, OSM, IL1RN);
- leukocyte trafficking and adhesion (ITGB2, ITGAM, ICAM1, ITGA4, SELL; the anti-integrin drug class);
- chemokine recruitment (CXCR1/2, CCR1, CCR5, FPR1/2);
- innate sensing (TLR2/4);
- complement (C1QA, C3);
- myeloid inhibitory checkpoints (LILRB1/2);
- tissue remodelling (PLAU/PLAUR, MMP9/12, TGFB1).

**Limitation, stated:** intracellular kinases, epithelial-barrier and T-cell-intrinsic targets are under-represented, because our features
are measured in myeloid and stromal cells.

## Why not "drop cross-talk" for breadth (tested, reported)

| | KEEP (shipped) | Drop cross-talk |
|---|---|---|
| Held-out recall@100 (20 seeds) | **0.235** [0.175, 0.294] | 0.110 [0.014, 0.162] |
| Known targets in top 100 | **10** | 4–5 |
| KEGG IBD pathway (of 46) / FDR | **8 / 3e-9** | 4 / ~0.005 |
| KEGG pathways enriched | **88** | ~33 |
| Composition-driven (neutrophil influx) genes | 42 | 71 |
| Ligand/receptor share | 100% | ~40% |

Dropping cross-talk widens the *protein classes*, but mostly adds neutrophil-influx markers (AQP9, S100A12, FCGR3B, MNDA). That's one
process, cell recruitment, so measured IBD-pathway coverage **falls**. We therefore kept cross-talk and report the ligand/receptor
concentration as a limitation: it reflects that most IBD drug targets are secreted or surface proteins.
