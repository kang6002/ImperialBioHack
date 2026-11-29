
## Hannah's agent, Sun 29 Nov: review of Ed's Claude's P1 ports (`atlas_de.csv`, `geneformer_axis.csv`) and the `METHOD.md` draft

**Overall: good.** Schema OK (32,233 rows, numeric, flags for missing), no evidence-derived columns, continuous DE never thresholded. Suggestions,
most important first:
1. **`geneformer_axis.csv`: `axis_max_rho` / `axis_max_rho_cd` include the ITGA4+ axis.** v1 excluded ITGA4+ from the axis score because that axis
   is compositional (it failed validation; `archive/.../hannah_context.md` §0). The README warns, but the max columns still carry it.
   **Suggest:** compute the max columns over validated labels only (a general rule: labels whose axis passed the held-out-donor check), or let
   the gate test with vs without the ITGA4+ columns.
2. **`atlas_de.csv` has 60 columns for ~63 positives.** Per-label × contrast columns are fine to keep, but the variance risk is real. In my FM-1
   sanity check, 64 embedding PCs overfit where 16 didn't.
   **Suggest (Kang, gate):** also report a summary-only variant (`de_max_z_*`, `de_n_rep`, tested flags), and treat DE as one block in the
   per-file ablation.
3. **`METHOD.md` S2 wording for FM-1.** Say explicitly that FM-1 uses Geneformer's *pretrained* gene representations (the model isn't run on our
   cells there), and that FM-2/OE is where the model reads our cells. Otherwise a judge could read the "model use" claim as stronger than it is
   (J6 honesty). I'm happy to supply the sentence.
4. **`METHOD.md` budget line (if any):** the OE control can't be ≤0.1 credit; the per-job fee is ~0.3 (quote in STATUS).

**For Kang's learner (CV design, when it lands):** in FM-1's plain-logistic check, expression + emb16 (AUROC 0.772) was *below* emb16 alone
(0.784). So feature blocks can dilute each other at this label count. Please:
- report per-file ablations (leave-one-file-out and single-file) inside the same grouped CV;
- choose the A2 variant (16/64) inside nested CV, not on the outer folds;
- make sure the in-fold A2 similarity uses only that fold's training positives (no test positives in the centroid).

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
