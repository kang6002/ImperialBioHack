# Biological rationale: FINAL DRAFT (≤½ page; Ed's Claude, 07:40; outputs 50e6887; every number from `outputs/gate_report.md` / `results/functional_check/`)

**Approach.** We built a disease-agnostic target-discovery pipeline: one command, one learned scoring function, applied to all 32,233 genes of
the IBDverse ileal atlas.
- **Data use:** each gene is described only by our transcriptome:
  - donor-level pseudobulk DE (healthy → uninflamed → inflamed Crohn's) in fibroblasts, macrophage subsets and monocytes;
  - expression and specificity;
  - macrophage/monocyte ↔ fibroblast ligand–receptor partner expression.
- **Model use:** Geneformer gene embeddings and a Geneformer disease axis add to that description.
- **Labels only:** known IBD drug targets (queried programmatically, phase ≥2) are used only as training labels, never as score inputs. A
  circularity test enforces this.

**Ranking logic.**
- A positive-unlabelled classifier scores every gene **out of fold**, by a model that never saw that gene's family. So known and novel genes
  compete on equal terms.
- Every design choice follows one pre-stated rule: keep the default unless held-out recall improves.
- **Result:** held-out recall of known targets in the top 100 is **0.235 [0.175, 0.294]**, vs 0.059 for a DESeq2 list and 0.007 for random.
- Removing annotation priors (protein class) cost nothing (0.234 → 0.235).

**Expression filter.** Thirteen general rules from versioned public sources: non-coding, mitochondrial, ribosomal, Ig/TCR, essential, MHC,
undetected, wrong direction, immunodeficiency, composition-driven change.
- A rule removes genes only if it doesn't hit known targets more than chance. Otherwise it flags.
- 18,701 genes removed, none a known target.

**Model use (honest).**
- Geneformer learns the disease state: fine-tuned held-out AUROC 0.73–0.89, and its axis separates held-out donors.
- Its embeddings carry target signal alone (~17× random), but add no measurable gain over our transcriptome (Δ +0.010 [−0.059, +0.074]).
- Two pre-registered in-silico overexpression tests failed, so perturbation scores aren't used.

**Biology.** The top 100 is coherent with IBD:
- KEGG IBD pathway: 8/46, FDR 3×10⁻⁹;
- 88 pathways enriched, vs 28 for DE.

It spans cytokines (IL1B, OSM), leukocyte trafficking and adhesion (ITGAM, ICAM1, ITGA4), chemokine recruitment (CXCR1/2, CCR1, FPR1/2),
innate sensing (TLR2/4), complement (C1QA, C3), myeloid checkpoints (LILRB1/2) and tissue remodelling (PLAU/PLAUR, MMP9).
- **90/100 are not current IBD drug targets.**
- The most novel tier is myeloid checkpoint and complement receptors (LILRB1/2, VSIR, C5AR1, CD93).

**Example target, LILRB2 (rule-selected, rank 7, not a training label):**
- LILRB2 (ILT4) is an inhibitory receptor on monocytes and macrophages.
- In our atlas, its ligand partners are up in inflamed macrophages and fibroblasts.
- Geneformer places it close to known targets (in-fold similarity, top contributor).
- **The therapeutic hypothesis is agonism**, to restrain myeloid activation in inflamed ileum. LILRB2 is antibody-tractable: blocking antibodies
  are in oncology trials.

**Limitations.** Labels are mostly ligands and receptors, so the list is too. Intracellular kinases and epithelial/T-cell targets are
under-represented. Ileal Crohn's only; transcript ≠ protein.
