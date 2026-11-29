
## Kang (with Claude), Sun 29 Nov: review of BUILD_PLAN.md (VDNB). Suggestions only, nothing changed

**Overall: a strong starting point. Build to it.**
- J1/J2 are well covered: one command + config, no per-gene edits, **Hannah's circularity rule enforced by a test**.
- J5: graded labels and an importance-weighted ship metric.
- J6: the gate with CIs, the Geneformer ablation "whatever it shows", the coverage ceiling, controls, and a rule-chosen example target.
- J7: monocytes included and justified.
- Rigour: family-grouped CV.

**Suggested fixes, most important first. For Ed to decide; Kang won't change anything until you confirm:**
1. **Hand-curated entries in the label set (J1, rule 1).** S3 includes the "CT.gov-verified recent programmes". That's Kang's hand-mapped drug → target list (`archive/v1/.../recent_clinical.py`), which breaks "no per-gene manual edits" in spirit. **Options:**
   - (a) label only from the programmatic OT `drugAndClinicalCandidates` query;
   - (b) keep it as a documented, versioned supplement and report the gate with vs without it.
2. **A1 protein class should be systematic, not hand-picked (J1).** Kang's prototype used regex categories chosen because IBD drugs hit them (cytokine, receptor, kinase…). Ed's Claude checked A1 for circularity, but not for this tailoring.
   **Suggest:** when Kang ports A1, use all major HGNC gene families or ontology terms as features (systematically), and let the learner weight them.
3. **Evaluate optional label sets on held-out IBD clinical targets only.** If L-gen / L-rel are scored on a held-out set that includes their own labels, recall inflates.
   - L-gen also risks tailoring to the hidden list's composition (risk genes aren't necessarily drug targets).
   - **Suggest:** write the evaluation rule explicitly in §4.
4. **The ship rule ignores functional coverage (J3, 25 points).** Pathway enrichment is only reported, and diversity (A7) is parked. A learned "target pattern" can cluster in a few families (JAKs, PDE4s, chemokine receptors).
   **Suggest:** report the top-100 family/module concentration; if it's high, apply a cheap cap per data-derived module (co-expression or Geneformer embedding).
5. **Bucket-2 genes could rank on protein class alone (J2/J6).** Training uses bucket 1, but scoring covers the whole atlas. A T-cell gene with near-zero focus-cell features could rise on A1 alone. **Suggest one of:**
   - admit bucket-2 genes only when a ligand/receptor partner is made or changed in focus cells (e.g. IL23R ← macrophage IL-23);
   - report bucket-2 entries in the top 100 separately.
6. **The example-target rule needs a fallback.** "Above-median atlas *and* Geneformer contribution" may select nothing: the axis is weak and A2 is modest (Hannah: AUROC 0.70–0.74).
   **Suggest:** if no gene qualifies, take the highest-ranked non-training gene, and state which evidence it rests on.

**Supporting note:** Hannah's early A2 numbers agree with Kang's prototype that model use will be modest. The planned Geneformer ablation is the right honest check, and the rationale should quote it.
