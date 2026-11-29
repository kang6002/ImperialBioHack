# Biological rationale: DRAFT (≤½ page; Ed's Claude, 07:05; every number from `outputs/gate_report.md` / `results/functional_check/`)

**Approach.** We built a disease-agnostic target-discovery pipeline. It ran end-to-end on the IBDverse ileal atlas, scoring all 32,233 genes.
- **Each gene is described only by our transcriptome and a foundation model:** donor-level pseudobulk DE across healthy, uninflamed and
  inflamed Crohn's tissue in fibroblasts, macrophage subsets and monocytes; expression and specificity; macrophage/monocyte↔fibroblast
  ligand–receptor partner expression; Geneformer gene embeddings and a Geneformer-derived disease axis.
- **Known IBD drug targets (queried programmatically, phase ≥2) are used only as training labels.** They're never a score input, which a
  circularity test enforces.
- A positive-unlabelled classifier scores every gene out of fold, by a model that never saw that gene's family. So the 90 novel genes in our
  top 100 compete on equal terms with known ones.

**Ranking logic and validation.**
- Every choice follows one pre-stated rule: change the default only for a held-out gain.
- Held-out recall of known targets in the top 100: **0.235 [0.175, 0.294]**, vs 0.059 for a DESeq2 differential-expression list and 0.007 for
  random.
- Removing annotation priors cost nothing (0.234 vs 0.235).

**Expression filter.** Thirteen general rules from versioned public sources: non-coding, mitochondrial, ribosomal, Ig/TCR, essential, MHC,
undetected, wrong direction (LoF → colitis), inborn errors of immunity, composition-driven change.
- A rule removes genes only if it doesn't hit known targets more than chance. Otherwise it flags.
- Result: 18,701 genes removed, none a known target; recall rises to 0.194 on the shipped whole-transcriptome list.

**Model use (honest).**
- Geneformer learns the disease state: fine-tuned held-out AUROC 0.73–0.89; its axis separates held-out donors.
- Its gene embeddings carry target signal alone (~17× random), but add no measurable gain over our transcriptome features (Δ +0.010
  [−0.059, +0.074]).
- Two pre-registered in-silico overexpression tests failed, so perturbation scores aren't used.

**Biology.**
- The top 100 is enriched for the KEGG IBD pathway (8/46, FDR 3×10⁻⁹) and 88 pathways in total (DE baseline: 28, IBD pathway n.s.).
- It's dominated by the recruited-myeloid ↔ stromal circuit of inflamed ileum: CXCR1/2, CCR1, FPR2, OSM, PLAUR/PLAU, IL1RN, TLR2.

**Example target, LILRB2 (rule-selected, rank 7):** ⟨Ed: 2–3 lines: myeloid inhibitory receptor up in inflamed macrophages/monocytes; partner
expression in fibroblasts; therapeutic direction = agonism (cf. checkpoint-agonist logic); tractable antibody class⟩.

**Limitations:** labels are mostly ligands/receptors, so the list is too (99/100); ileal Crohn's only; transcript ≠ protein.
