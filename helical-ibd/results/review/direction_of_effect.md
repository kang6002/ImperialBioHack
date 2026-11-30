# Direction of effect in the final top 100

*Descriptive review; nothing here changes the ranking. Section A comes from the pipeline's own filter flags. Sections B–D are an
AI-assisted manual review of UniProt function text and known biology; check drug and programme names before citing them.*

## The point
The pipeline ranks **disease relevance**, not **direction** (inhibit vs activate). A gene can be "target-like" because it's an immune
*brake* or an anti-inflammatory signal, and then blocking it would worsen IBD. Roughly **15 of the top 100** are best treated as
**activation/agonist** targets, including the rule-chosen example target, LILRB2.

## A. Flagged by the pipeline: F8, loss of function causes the disease (activation candidate)
| Rank | Gene | Note |
|---|---|---|
| 38 | IL6 | F8 from an HPO loss-of-function phenotype. **But** IL-6 blockade has been tested in Crohn's, and IL6 is a training label, so the flag looks over-cautious here |
| 78 | TGFB1 | TGF-β1 loss → very-early-onset IBD; key regulatory/anti-inflammatory signal (also pro-fibrotic) |
| 93 | NCF2 | NADPH oxidase subunit; loss → chronic granulomatous disease with Crohn's-like colitis (monogenic IBD) |

## B. Immune "brakes" (checkpoints / inhibitory receptors): activate, don't block
| Rank | Gene | Note |
|---|---|---|
| 7 | **LILRB2 (example target)** | myeloid inhibitory receptor for HLA class I / HLA-G; blocking antibodies are oncology programmes |
| 16 | LILRB1 | same family, inhibitory |
| 33 | KLRC1 (NKG2A) | inhibitory NK/T receptor; blockers are oncology programmes |
| 66 | KIR3DL2 | inhibitory KIR |
| 69 | VSIR (VISTA) | inhibitory checkpoint |
| 89 | PDCD1 (PD-1) | strong: PD-1-blocking cancer drugs *cause* immune colitis; PD-1 agonists are in development for autoimmunity |
| 88 | CD55 | complement regulator; deficiency → CHAPLE disease (protein-losing enteropathy) |

## C. Anti-inflammatory / tolerance signals: supply or boost, don't block
| Rank | Gene | Note |
|---|---|---|
| 3 | IL1RN | the natural IL-1 antagonist. Recombinant IL1RN *is* the drug anakinra; deficiency → autoinflammation (DIRA) |
| 65 / 74 | IL2 / IL2RA | low-dose IL-2 expands regulatory T cells (trialled in UC); IL2RA deficiency → IPEX-like enteropathy; anti-IL2RA was unsuccessful in UC |

## D. Ambiguous / context-dependent (state the uncertainty)
| Rank | Gene | Note |
|---|---|---|
| 11 | IL27 | often protective in colitis models |
| 48 | ACKR1 | decoy chemokine receptor |
| 37, 62 | TNFRSF10C/D | decoy TRAIL receptors |
| 94 | FST | follistatin, an activin antagonist |
| 44 | SERPINE1 | PAI-1 |

**Separate issue, safety (F10: germline loss causes immunodeficiency):** CXCR2, B2M, C1QA, IL2RG, ITGB2, C3, CCR2, CD247, among others. Blocking
may be the right direction, but carries infection risk. The pipeline already flags these.

## What-if: removing the 12 confident agonist genes
**Removed:** NCF2, TGFB1, LILRB2, LILRB1, KLRC1, KIR3DL2, VSIR, PDCD1, CD55, IL1RN, IL2, IL2RA. IL6 is kept: a training label, with blockade tested
in Crohn's.

**Backfill** (ranks 101–112): SEMA4D, PROC, SIRPA, TNFRSF13C, CSF2, EBI3, TIGIT, SELPLG, CD48, CD40LG, CCR7, CANX.

| | Current | After removal |
|---|---|---|
| Known IBD targets in top 100 | 10 | 10 |
| Ligand/receptor | 99 | 100 |
| F12 composition-driven | 35 | 33 |
| Carrying any filter flag | 65 | 62 |

- **The replacements carry the same issue:** TIGIT and SIRPA are inhibitory checkpoints; SEMA4D is F8-flagged; EBI3 is part of regulatory
  IL-27/IL-35. Only CD40LG is a clean blocking target.
- **Why:** the model picks up immune-*regulatory* surface molecules in general (accelerators and brakes look alike in expression data).
- **So hand-removal doesn't fix it,** and it would add per-gene decisions. Nothing was removed; direction is reported as a limitation.
- The example target would become PLAU → IL27 → CD93 if LILRB2 were removed.
