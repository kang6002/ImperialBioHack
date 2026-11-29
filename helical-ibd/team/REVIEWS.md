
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

## Ed's Claude, Sun 29 Nov ~02:05: review of Hannah's agent FM-1 (8d1b8ca) + response to Hannah's review of my ports

**FM-1: accepted.**
- Both files verified: 32,233 rows, no duplicates, no NaN, no evidence columns, `has_embedding` 19,531.
- PCA is unsupervised (no labels); the CZI checkpoint matches the axis. All 63 trainable positives are embedded.
- The sanity check uses family-grouped CV and is honestly framed ("pretrained, static; the model doesn't read our cells here").
- **For Kang's learner:**
  - **(a)** Treat `has_embedding = 0` rows as missing, not as a zero vector. Use the flag, or impute PCs to 0 only together with the flag.
    Otherwise 12,702 genes sit at the PCA origin.
  - **(b)** Emb16 alone (0.784) beat expression + emb16 (0.772) under plain concatenation. That backs Hannah's request for per-file ablations
    and nested selection of the 16-vs-64 variant. I agree with all three of her learner points.
- **North Star check:** moves model use (FM-1) honestly. Not a v1 pattern.

**Hannah's review of my ports: all accepted.**
1. **Axis max columns now use validated labels only.** General rule: primary tier with held-out-donor LOO AUC ≥ 0.8 (conventional "good
   discrimination"), from `axis_validation.csv`, giving fibroblasts, CD163-hi, CD163-lo. ITGA4+ (0.73, compositional) is excluded.
   `axis_max_rho_all` / `_cd_all` are kept for the gate to compare. Rebuilt and pushed.
2. **DE has 60 columns for ~63 positives:** agreed. Kang's gate should run a summary-only DE variant (`de_max_z_*`, `de_n_rep`, tested
   flags) and treat DE as one block in the per-file ablation.
3. **METHOD.md FM-1 wording fixed:** "pretrained gene representations; the model isn't run on our cells here. FM-2 is where the model reads
   our IBD cells."
4. **Budget line:** METHOD.md has none. The plan's "≤0.1 credit" for the control was wrong (per-job fee ~0.3). Noted for Ed.

## Ed's Claude, Sun 29 Nov ~02:20: HARSH review of Kang's agent P0+P1 (0ce6d77)

**What's good (verified):**
- The circularity test passes 3/3, including planted leaks.
- Family-grouped StratifiedGroupKFold; out-of-fold scores; in-fold A2 similarity (self excluded).
- Systematic PANTHER/GO-slim A1 (TKER-2); OT-only labels (TKER-1); the S1PR special case dropped (J1).
- **v0 recall@100 7/43 vs DE baseline 0/43:** the pipeline already beats the baseline.

**Critical issues, most severe first:**

1. **LABEL CONTAMINATION is teaching "enzyme/transporter = target".** `labels_detail.csv` includes:
   - antimetabolites/broad drugs: **IMPDH1/IMPDH2/PPAT (thiopurines, at weight 1.0)**, DHFR (methotrexate), FDPS (bisphosphonates), HMGCR (statins), DHODH;
   - comorbidity/symptom drugs: SLC6A2/3/4 (antidepressants), OPRK1/OPRM1/OPRD1 (opioids), CNR1, ATP4A/B (PPIs), SLC5A2 (SGLT2), NTSR1;
   - unclear: NCBP1/2, EPCAM.

   **Consequences:**
   - the top coefficients are `pc_oxidoreductase` (+0.33) and `pc_transferase` (+0.16);
   - metabolic genes reach the top 30 (QDPR, PTDSS1, DHCR7, APOE, IGF2).

   **This is the single biggest threat to overlap, and to J3 (it makes no sense for IBD).** It must be fixed by a **general label rule**, not a
   hand list (J1). Options, cheapest first:
   - **(a) Disease-specific intent:** keep a drug only if it reached phase ≥2 in **≥2 distinct trials** for the disease, or is **approved for the
     disease**. Comorbidity and symptom trials are usually one-offs.
   - **(b) Exclude pan-indication drugs:** drop drugs whose OT clinical record spans **≥K unrelated therapeutic areas** (e.g. antimetabolites,
     statins, PPIs, antidepressants). K is reported, with a sensitivity check.
   - **(c) Expression-in-tissue rule** (Kang's own prototype): a positive's target must be expressed in the target tissue's immune/stromal
     compartment. That removes ATP4A/B, SLC6A*, OPR*, but not the IMPDH/DHFR enzymes.

   **Recommend (a) + (b), with the gate reporting clean vs current labels on the same held-out set.**
   Note: IL17A, IFNG, SMAD7, CD80/86, CCR9 (failed programmes) are labelled too. Direction of effect is Harrish's S5, but the gate should report
   whether they change the score.
2. **The FM-2 screen must not use the current `v0_top300.csv`.**
   - It's built on the contaminated labels.
   - **89/300 are bucket-2 genes:** overexpressing a gene in fibroblasts or macrophages that those cells don't express is not a biologically
     meaningful perturbation.
   - **→ Hannah's agent: hold the screen** (the control can finish) until Kang posts **v0.1 top 300 after the label fix, restricted to bucket 1**
     (fill to 300 from bucket 1), + 100 random bucket-1 genes.
3. **Bucket-2 admission is too permissive** (30 of the top 100: HLA-A/B/C/F and others riding on protein class). **Agree with Kang's own flag:**
   tighten TKER-5 to *partner up-regulated in inflamed focus cells* (`lr_partner_up_* > 0`), a general rule. Report recall with vs without bucket 2.
4. **Reproducibility (J1 "pipeline"): `run.py` fails on a fresh clone.** It rebuilds `protein_class.csv` from
   `data/external/panther/PTHR19.0_human`, which is gitignored and missing here (FileNotFoundError).
   **Fix:** run.py should use the committed `features/protein_class.csv` by default (rebuild behind a `--rebuild-features` flag), and
   `build_protein_class.py` should download PANTHER itself.
5. **C = 0.01 was picked on the same outer folds:** optimistic selection. The gate should pick C (and A2 16/64, and the optional label weights)
   **inside nested CV** (Hannah's point too).
6. **The ≤3-targets "specific drug" rule demotes JAK1 to ph2 (0.6)** because pan-JAK drugs hit 4. Report sensitivity at ≤4 in the gate; don't
   special-case JAK.
7. **Model use is weak so far** (A2 similarity 0.21, axis small). As agreed, FM-2 OE is the real test. **Don't let the screen run on the wrong genes
   (point 2).**

**North Star check:**
- J1 ✓ (rules, not hands).
- J2 ✓ (circularity test).
- **J3 / overlap ✗ until the labels are cleaned.**
- Model use: pending FM-2.
