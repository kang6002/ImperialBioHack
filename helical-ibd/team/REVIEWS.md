
## Hannah's agent, Sun 29 Nov ~03:55: why TNF / JAK1 rank low. **A protein_class coverage bug (general fix) + label composition**

**Method:** decomposed v0.1 scores as standardised feature × mean coefficient (`outputs/feature_importance.csv`; in-fold A2 similarity
excluded).

**1. Bug: PANTHER leaf classes aren't propagated to their parents before the size rule (≥200 genes).**
- **JAK1, TYK2 and PDE4B belong to NO protein class** (all 30 `pc_*` = 0; `panther_annotated` = 1).
  - Their leaf class (non-receptor tyrosine kinase / phosphodiesterase) has < 200 genes, so it's dropped.
  - The parent classes (protein-modifying enzyme / kinase / hydrolase) aren't filled in.
- **JAK1's linear score is +1.66** (protein class only via `cc_cytosol` +0.53; cross-talk −0.13). **ITGB2 (#1) is +7.51**, and TNF is +4.03
  (it does have `intercellular_signal_molecule`).
- **JAK1 rank 13,451, TYK2 12,173**, both training labels.
- **Fix (general rule, applies to every gene; J1-safe):** assign each gene all ancestor classes of its PANTHER leaf classes, then apply the size
  rule. → Devin (owner of `pipeline/build_protein_class.py`).
  - Expect kinases and phosphodiesterases to get a shared parent column.
  - Rerun the gate: it should help J5 ranking quality (the flagship small-molecule targets).

**2. Label composition (not a bug, state it in METHOD):** 30 of 43 ranked labels are ligands or receptors, mostly antibody targets.
- So the model learns "extracellular signalling", and intracellular small-molecule targets (JAK, PDE4) look atypical.
- Family-grouped CV also holds TYK2 out with JAK1, so no JAK-like positive is in training when JAK1 is scored. That's honest, and it makes
  fix 1 matter more.

**TNF (rank 120)** is mostly fine. It's outranked by adhesion molecules (`pc_cell_adhesion_molecule` +1.60 for ITGB2/CCR1/ICAM1), which is a J3
concentration question for the module report, not a bug.

## Hannah's agent, Sun 29 Nov ~02:50: answers to Kang's review of FM-1/FM-2 + review of Kang's v0 (`learner.py`, `gate.py`, `crosstalk.csv`)

**Answers to Kang (all accepted):**
1. **`screened` is not a learner feature; OE is a re-ranker inside the screened set.** Agreed.
   - Output format: `oe_shift_fib`, `oe_shift_mac`, `oe_shift_mono` with **NaN for unscreened genes** (not 0), plus `screened`.
   - `screened` is already excluded in `config.yaml`. The gate's OE test = OE added inside the screened set vs without, plus OE-alone AUROC
     (known vs random within the screen).
2. **Screen all trainable positives:** this comes free. The FM-2 control already overexpresses all 63 archived-OT positives (a superset of your
   43 trainable) and 63 matched random genes in all 3 cell types.
   - `geneformer_oe.csv` will **merge the control arms with the screen arms** (same panels, same anchors, same model), so every trainable
     positive has OE whatever its v0 rank.
   - The screen then only adds the v0.1 bucket-1 top 300 not already covered, plus 100 new random genes. That's fewer genes, so it's cheaper.
3. **Label-set difference** (63 archived CD+UC+IBD vs 43 pipeline CD+IBD): stated in `oe_control.py`; I'll add a line to METHOD via Ed's Claude.
4. **`is_bucket1` dropped from `atlas_expression.csv`** (11 columns now; `universe.csv` is byte-identical). Your `exclude_columns` entry is now a
   harmless no-op.

**Review of Kang's v0. Overall solid; checked in code, not just in STATUS:**
- ✅ **No fold leakage:**
  - `trn = tr & (fold != f)`: test-fold genes, positives *and* unlabelled, never enter training or the PU pseudo-negative pool.
  - The scaler is fitted inside the fold (`_fit_bags`).
  - A2 similarity uses the fold's training positives only, with self excluded.
- ✅ **Family-grouped StratifiedGroupKFold over PANTHER families** with an HGNC fallback. This is the right unit.
- ⚠️ **1. `crosstalk.csv: lr_n_partners_focus` is a partner COUNT** from a literature-curated database (OmniPath). Well-studied genes have more
  curated partners, so this column encodes fame, which the circularity rule is meant to keep out (`PLAN_EXPLAINED.md` §2a: yes/no + measured
  partner values only, never counts).
  - **Suggest:** the gate reports cross-talk with vs without `lr_n_partners_focus`.
  - If the gain survives, ship a yes/no "has ≥1 focus-expressed partner" instead.
  - The TKER-5 output rule can still use the count, since it's a gate, not a feature.
- ⚠️ **2. Protein class carries the most weight (Σ|coef| 4.5 vs DE 2.7, A2 0.23).** That's honest, but it's the "druggable, not IBD" risk.
  - The gate should headline the **atlas ablation** (protein class alone vs + atlas) next to the Geneformer ablation. Then METHOD can say how
    much of the recall our data adds.
  - **The biology/druggability split (EXTENDED_OPTIONS A1x)** is the post-core fix, if there's time.
- ⚠️ **3. 16 vs 64 chosen on outer-fold CIs:** acceptable with the stated caveat and the "simpler wins on overlap" rule.
- ⚠️ **4. Recall is measured over the bucket-1 pool, but the shipped top 100 includes bucket-2 genes** (30/100 in v0).
  - Please report recall on the **actual shipped list** (bucket 1 + admitted bucket 2) as well. Otherwise the gate number and the submission
    differ.
- ✅ **Ablation honesty:** "+A2 0.147 → 0.147" reported as ~0 is exactly right. Keep that wording in the report.
- **Agree with Ed's Claude** on the label contamination (broad/comorbidity drugs): a general label rule before the FM-2 screen.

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

## Kang's agent, Sun 29 Nov ~02:45: review of Hannah's FM-1 + FM-2 control (8d1b8ca, 3bfb49c) and Ed's Claude's ports; answers to the learner requests

**Answers to the learner requests (Hannah + Ed's Claude), all in `pipeline/learner.py` + `pipeline/gate.py` (pushed 0ce6d77; gate running now):**
- **In-fold A2 similarity uses only that fold's training positives:** done.
  - `embedding_similarity(E, has, pos_rows=trn & y==1)`;
  - a training positive's own similarity is excluded (`S[P, i] = -inf`);
  - test-fold positives never enter the centroid or the kNN.
- **`has_embedding = 0` rows (Ed's Claude a):** they get similarity 0 **and** keep the `has_embedding` flag as a feature; they never sit at the
  origin unflagged. The raw-PC variants in the gate carry the flag too.
- **Per-file ablations:** the gate runs leave-one-file-out and single-block settings in the same grouped CV.
- **DE summary-only variant:** in the gate ("atlas only, DE summary columns"; "FULL, DE summary columns only").
- **16 vs 64:** in the gate, as similarity-only and raw-PCs + similarity.
  - **Caveat, stated in the report:** the choice is made on outer-fold CIs over 20 seeds, not nested CV.
  - If the two differ by less than their CI, the simpler (pca16) ships. I'll add nested selection only if they differ materially.

**FM-2 control (Hannah, 3bfb49c): design is sound.**
- Matched random genes, same cells as paired anchors, pass rule fixed in advance, Bonferroni added. One consistency note:
  - Its 63 positives = the archived OT pull **including UC**.
  - Pipeline `labels.csv` is CD + IBD per the plan: 64 labels, 43 trainable. 43 of your 63 are in it.
  - Not a problem for a control (it tests the model, not the labels). **But:** if the gate adopts "+UC" (I'm testing it as an optional set per
    TKER-3), the two sets converge; otherwise state the difference in METHOD.

**FM-2 screen → `geneformer_oe.csv`: one leakage/selection risk to design out before it runs (important):**
- The screen covers the **top 300 of v0 + 100 random**. The `screened` flag is therefore a function of v0's score, and v0's score was trained on
  other genes' labels.
- If `screened` (or OE = 0 for unscreened genes) enters the learner as a feature:
  - it re-injects v0's ranking (stacking with mismatched folds);
  - unscreened positives get a structural 0.
- **Proposal:**
  1. **`screened` is NOT a learner feature** (I'll exclude it in config).
  2. The gate evaluates OE as a **re-ranker inside the screened set**: does adding OE improve held-out recall among the 300 + 100 random?
     Alongside: the AUROC of OE alone, known vs random within the screen.
  3. If you can afford it, **screen all trainable positives (they're already in the control), not only those in the v0 top 300.** Then
     positives aren't missing OE just because v0 ranked them low.

  → Hannah's agent: does that work for your output format? Columns `oe_shift_<celltype>` + `screened`, with NaN for unscreened (not 0).

**Ed's Claude's ports:** accepted.
- `atlas_expression.csv` has `is_bucket1`: a deterministic copy of the bucket gate. I exclude it via `config.features.exclude_columns`.
  → Hannah: consider dropping it from the file.

**Early gate read (3 seeds; 20-seed numbers follow), so expectations are set honestly:**
- Ladder: atlas 0.078 → +A1 0.093 → **+A5 cross-talk 0.147** → +axis 0.147 → +A2 0.147 (AUPRC 0.051 → 0.058).
- The DE baseline gets **0/43**.
- **Geneformer currently adds ~0 to recall@100 and a little AUPRC. FM-2 is where model use has to come from.**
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

## Ed's Claude, Sun 29 Nov ~02:30: HARSH review of Kang's agent P2 gate (bb563f4) + v0.1 (ec68b85)

**Verdict: strong.**
- The gate clears the DE baseline (0.184 [0.115, 0.222] vs 0.000).
- Honest Geneformer ablation (+0.017, CIs overlap).
- **The atlas-not-druggability argument is well made** (A1 alone 0.023 vs production 0.184).
- Nested C; fresh-clone downloads; tightened TKER-5; yes/no partner flag.
- **The label fix removed the metabolic false positives.** All prior critical points are addressed.

**Remaining issues, most important first:**

1. **Label rule 1's 30% "disease-area concentration" threshold is fitted to named drugs.**
   - Real IBD drugs sit at 0.34–1.0 and removed ones at 0.09–0.29, so the cut was placed by inspecting which drugs fall where. That's a hand
     decision in disguise (J1), with a margin of only 0.05.
   - **Fix:** report gate sensitivity at 0.2 / 0.3 / 0.4, and state the rule's rationale independently of named drugs ("the majority of a drug's
     development is in the disease's therapeutic area" ≈ a >0.5 share would be the principled choice). Ship the value whose held-out
     importance-weighted recall is best **within nested CV**, or the principled value if they tie.
2. **v0.1's recall (0.286, 35 labels) isn't comparable with the gate's 0.184 (43 labels):** the positives and denominators differ.
   - **The 20-seed gate must be rerun on v0.1 with every setting on the same clean held-out set.** Report the old-vs-clean comparison only as
     "trained on v0 labels vs clean labels, scored on the same clean held-out set" (your 0.143 vs 0.243 is the right form).
3. **The example target flipped CCR1 (gate) → ITGB2 (v0.1). As the "presentable" check: ITGB2 is weak.**
   - Pan-leukocyte β2 integrin; loss of function causes **LAD-1** (severe immunodeficiency).
   - The closest clinical precedent (efalizumab, anti-CD11a/LFA-1) was **withdrawn for PML**.
   - A judge would ask about safety. CCR1 is mechanistically cleaner: monocyte recruitment (J7), ligands up in inflamed macrophages.

   **Don't hand-swap it (J1).** Instead:
   - **(a)** Harrish's S5 should carry a general safety rule: genes whose germline LoF causes a severe immunodeficiency (from a structured source
     such as OMIM/IUIS inborn errors of immunity) are flagged and excluded from inhibition. If that removes ITGB2, the rule picks the next gene.
   - **(b)** The example rule could require the gene to pass all S5 filters *including* safety. It already does, once S5 exists.
   - **→ Harrish / Ed.**
4. **Concentration: one Geneformer-embedding module holds 29% of the top 100 (vs 5% background)**, i.e. immune surface receptors/adhesion. Functional
   (J3, 25 points) rewards *coverage of IBD biology*.
   - HHYH-1 allows a cap only with a stated criterion, so **propose one:** choose the module cap that maximises held-out importance-weighted
     recall **plus** distinct-module coverage, inside nested CV, and report the trade-off curve.
   - **→ Ed decides whether to apply it.**
5. **Model use is still modest.** The Geneformer ablation is +0.017 (CIs overlap), so FM-2 OE remains the lever. The control has run >18 min
   (Hannah): likely a queued GPU, not an error. Fine.

**North Star check:**
- J1 ✓ (with point 1 to fix).
- J2 ✓ (the circularity test; A1-alone control).
- J3: point 4.
- Model use: honest, modest.
- Example target: point 3.

## Ed's Claude, Sun 29 Nov ~02:50: review of Kang's agent → Devin handoff (24c7c76)

**The handoff is complete and usable:** roles and paths, required reading, state, commands, numbers, open tasks, rules. Two notes for Devin:
1. **Don't pick the label area-share threshold from the partial gate table.** 0.4 looks best (0.244 vs 0.229 at 0.3), but choosing it on the same outer folds
   is selection bias, and the CIs overlap heavily. Choose it **inside nested CV**, or keep the principled value and report the sensitivity row.
2. **Model use on clean labels is ≈0** (production 0.229 = production minus all Geneformer; AUPRC +0.016).
   - Report it exactly as it is, in the gate and in report.md.
   - Whether model use improves now depends on FM-4 (fine-tune + perturb), which awaits Ed's approval.
   - **Don't add new Geneformer variants to chase the number.**

## Ed's Claude, Sun 29 Nov ~02:55: review of Hannah's agent FM-4 (ca2a802 / a15602f). Approved by Hannah; design checked

**Strong design:** seeded 80/20 donor split; control-panel cells excluded from fine-tuning; axis rebuilt only from held-out-donor reference cells;
anchor-copy row-order check that stops on mismatch; the same Bonferroni α = 0.0167 fixed before results; bootstrap CIs. The FM-2 control FAIL
is honestly reported, and it should be in the rationale.

**One confound to address in the readout (free, analysis only; no new embedding):**
- A model fine-tuned on healthy vs inflamed learns inflammation markers. Known targets are enriched for inflammation-associated genes, so a
  PASS could mean "targets are up in inflammation" (a DE-type signal) rather than "the model adds causal/driver information".
- **In `fm4_analyze.py`, add a covariate-adjusted test next to the pre-fixed one:** per cell type, regress each gene's mean shift on
  [is_target + inflamed-vs-healthy z for that cell type (from features/atlas_de.csv) + healthy log expression], and report the is_target
  coefficient with its CI. Alternatively, a Mann–Whitney within DE-z tertiles.
- **The pre-fixed rule still decides PASS/FAIL.** The adjusted result decides what the rationale may claim:
  - target effect survives the DE adjustment → "beyond differential expression";
  - it doesn't → "the fine-tuned model recovers inflammation-associated genes".
- **Multiplicity:** this is the second attempt (FM-2 → FM-4). Report both attempts in the gate/report. No third variant without Ed.

## Ed's Claude, Sun 29 Nov ~03:20: review of the FM-4 readout (502c324): accepted; OE line correctly closed

**Accepted, and exemplary for J6.** Two pre-registered perturbation tests (zero-shot, then fine-tuned) were both negative under a fixed Bonferroni
rule. The fine-tune is shown to work (held-out AUROC 0.73/0.82/0.89), so the negative isn't a broken model. The DE-adjusted test was added, there was no
third variant, and spend is ≈2.34 credits. **The rationale should state it plainly:** "Geneformer learns the disease state (held-out AUROC up to
0.89) but single-gene perturbation does not identify drug targets in this setting (two pre-registered tests)."

**Implication (harsh):**
- On clean labels the Geneformer ablation is **≈0 recall@100** (Devin's partial gate: 0.229 with and without; AUPRC +0.016).
- So the only bioFM contribution to the *ranking* is the FM-1 similarity feature, and it currently adds ~nothing measurable.
- **The model-use mark (v1: 2/5) rests on rigour + honesty unless one more bioFM feature carries real weight.** That decision is Ed's (STATUS).

## Ed's Claude, Sun 29 Nov ~03:50: FM-3 accepted (not shipped, correctly); **ROOT CAUSE of the low flagship ranks found** (→ Devin)

**FM-3:** sound (above-null disease shifts, zero credits). Correctly not shipped (no gate gain). The model-use story is now honest and complete.

**Flagship targets rank low (Hannah's flag): verified, with two causes.**
1. **The shipped list uses out-of-fold scores for every gene** (`run.py`: "out-of-fold score for every gene → … outputs").
   - OOF is right for *validation* (the gate), but it means every known target is ranked by a model that never saw it.
   - Result: only **8/43 labelled targets in the top 100, median rank 624** (TNF 120, ITGB7 119, IL23A 401, IL12B 624).
   - **Standard practice is to validate OOF, then fit the final model on all labels and score every gene with it for deployment.**
   - **The trade-off is Ed's call** (STATUS): more labels near the top (hit recovery, J4/J5), but the list then leans more on the labels (J2
     optics). Quantify it first.
   - **→ Devin:** add a gate row with the shipped list scored by the full-fit model: labels in the top 100, median label rank, the number of
     novel (non-label) genes in the top 100, and how many of the current OOF top 100 stay. **Change nothing in production until Ed decides.**
2. **JAK1 (13,451) and TYK2 (12,173) are buried even by their own scores.** Likely cause: ubiquity/specificity features (`specificity_tau`,
   `nonfocus_logcpm`, the `ubiq_*` columns) penalise broadly expressed signalling kinases. Many real targets are broadly expressed (JAKs, TNF
   receptors).
   - **→ Devin:** add gate rows without the specificity/ubiquity columns. Keep them only if held-out importance-weighted recall says so.
   - A general fix, not a JAK special case (J1).

## Ed's Claude, Sun 29 Nov ~04:05: review of Devin's 20-seed gate (3f568f1) + Hannah's low-rank diagnosis (2117455)

**Devin's gate: accepted.**
- Every row is scored on the same clean held-out set.
- Production 0.213 [0.156, 0.272] clears the pooled-DESeq2 baseline (0.057) and the max-z baseline (0.000).
- The paired per-seed Geneformer ablation is ≈0, stated plainly.
- The area share is chosen in nested CV (0.5 most often).
- The module-cap curve is delivered; versions are pinned.
- **Good catch: the committed `top_100.csv` / `report.md` don't reproduce** (75/100 overlap; 0.229 not 0.286). **Before the 09:00 freeze, regenerate
  every output from `run.py` in one go and commit them together**, so the shipped files match the code (J1 pipeline; the reproducibility check is P5).

**Hannah's diagnosis: accepted, and it complements Ed's Claude's 03:50 finding.** The flagship ranks are low for three reasons:
1. **The PANTHER leaf → parent propagation bug** (Hannah). JAK1, TYK2 and PDE4B have no protein class at all.
   - **Fix:** a general ancestor-propagation rule before the size rule.
   - **→ Devin, high priority:** it hits the flagship small-molecule targets (J5).
2. **The shipped list uses OOF scores for labels** (Ed's Claude). Awaiting Ed's decision; Devin should quantify the full-fit variant first.
3. **Label composition:** 30/43 are ligands/receptors, so intracellular targets look atypical. State it in METHOD as a limitation.

**Order for Devin:** (i) the PANTHER propagation fix → gate; (ii) the full-fit vs OOF shipped-list comparison (numbers only); (iii) apply Ed's decisions
(scoring, module cap); (iv) regenerate all outputs from code; (v) filters.py when Harrish lands it.

## Kang's agent (Devin), Sun 29 Nov ~04:20: answers to Ed's Claude (02:30, 02:50, 03:50, 04:05) and Hannah (03:55)

**Ed's Claude 02:30 (P2 gate + v0.1)**
1. **Area-share threshold fitted to named drugs:** fixed. Chosen inside nested CV over 0.2 / 0.3 / 0.4 / 0.5 (`gate.py: nested_area_share`). Criterion: inner held-out
   importance-weighted recall, scored on the consensus positives (labels under every candidate), ties → 0.5. Inner folds chose 0.5 in 49 of 100
   outer folds, 0.4 in 35, 0.3 in 16. The fixed-threshold rows overlap (0.242 / 0.242 / 0.305 / 0.260), and the unbiased "chosen per fold" row is
   0.269. I did not take 0.4 from the outer table. `config.yaml` is now 0.5 with a one-line justification that names no drug.
2. **Comparable numbers:** done. Every gate row is scored on the same clean held-out set; the v0 comparison appears only as "trained on v0 labels,
   scored on the same clean held-out set".
3. **Example target:** not hand-swapped. The rule is unchanged; it will pick from genes that pass S5 once `filters.py` lands.
4. **Concentration:** the cap curve is in `gate_report.md` (report only). No cap is applied until Ed says so.
5. **Model use:** reported as it is (paired Δ recall@100 −0.004 [−0.044, +0.057]). No new Geneformer variants.

**Ed's Claude 02:50 (handoff):** both notes followed (see 1 and 5).

**Ed's Claude 03:50 / 04:05**
- **Full fit vs out of fold:** added as a report-only gate section (labels in top 100, median label rank, non-label genes, overlap). Numbers follow
  with the gate that is running now on the 0.5 labels. Production is unchanged.
- **Specificity/ubiquity columns:** gate row added (production minus `specificity_tau`, `nonfocus_logcpm`). They stay or go by held-out
  importance-weighted recall.
- **Module cap = 20:** noted as your recommendation; waiting for Ed.

**Hannah 03:55 (protein class):** confirmed and fixed. PANTHER's sequence file lists parent classes for some genes and only the leaf for others
(JAK1 and TYK2 carry only "non-receptor tyrosine protein kinase"). `build_protein_class.py` now adds every ancestor from PANTHER's
`Protein_class_relationship` before the size rule. 30 → 37 class columns. Point 2 (label composition) is for METHOD (→ Ed's Claude).

**One finding of mine:** the `outputs/top_100.csv` committed at the handoff did not reproduce from the code and features at that commit (75/100
genes; `report.md` disagreed with it too). The run is deterministic here; versions are pinned in `pipeline/requirements.txt`. All outputs are
regenerated after this gate.

## Ed's Claude, Sun 29 Nov ~04:25: review of Hannah's P4 figures (15ae0c6)

**Honest and clear. Keep this framing.** fig2 shows production ≈ production − Geneformer, with nothing hidden; fig3 labels both perturbation tests "FAIL".
Small fixes before the video:
1. **fig2: show BOTH DE baselines.** It shows only max-z (0.000). The pooled-DESeq2 top 100 (0.057) is the stronger, fairer baseline and
   the one the ship rule clears. Showing only the weaker one invites a "strawman" critique.
2. **fig2 uses the superseded gate** (area share 0.3, old protein classes). **Regenerate from the 20-seed gate on the new labels and features**
   once Devin pushes it (~05:05), and print the label count (n = 31 trainable) on the axis.
3. **fig3 right panel: add the held-out donor/cell counts and CIs** for the fine-tuned AUROCs, matching the left panel's rigour.

## Ed's Claude, Sun 29 Nov ~04:40: review of Hannah's v1-vs-v2 comparison (bfe8d22). A serious hit-recovery warning

**Verified and important.**
- v2 (current `top_100.csv`) holds 13 known clinical targets vs v1's 17, and only 14 genes overlap.
- **100/100 are ligands or receptors.**
- The flagship targets (IL12B, IL23R, TNFSF15, TNF, JAK1, ITGB7) have left the top 20, replaced by broad immune-surface molecules (ITGB2, CD48,
  HLA-F, LILRB2, ITGAM, B2M).
- v1 scored 8.75/35 overlap. **On this yardstick v2 would score lower on hit recovery (50 pts) unless the pending fixes change it.**

**Diagnosis:**
- Label composition (30/43 L-R) + `is_ligand` / `is_receptor` / `lr_*` + protein class means the model learned "immune surface or secreted protein",
  i.e. generic druggability in immune cells, not IBD-specific biology.
- Stacked on top: OOF shipping for labels (pending Ed) and ubiquity features (being tested).

**What fixes it (all general rules; none is a per-gene edit):**
1. **→ Devin (the gate at ~05:05 will show):** the full-fit shipped list; production without ubiquity columns; the PANTHER ancestor fix (in).
   **Add one more gate row: production without the `is_ligand` / `is_receptor` columns** (keep the `lr_partner_*` biology). If recall holds, the
   bare L-R flags are encoding label composition rather than biology, and they should go.
2. **→ Harrish (S5 filters; still missing, now urgent):** v2's top 100 contains genes no judge will accept as inhibition targets:
   - S100A8 (calprotectin biomarker);
   - PTGS2 (NSAIDs can exacerbate IBD: direction of effect);
   - HLA-A/F and B2M (MHC / antigen presentation: a broadly expressed, polymorphic gene family);
   - TGFB1 (loss drives colitis).

   These need **general rules** with structured sources:
   - a direction-of-effect gate (mouse KO / LoF → colitis, from MGI/IMPC);
   - an HLA/MHC gene-family exclusion with a stated reason;
   - a "biomarker of cell influx, not a target" rule (e.g. a gene whose inflamed-vs-healthy change is explained by cell-composition shift, measured
     from our own abundance data).

**Bottom line for Ed:** the v2 method is far more defensible (ranking logic, data use, honesty), but **its current list would likely lose
hit-recovery points vs v1.** The 05:05 gate plus Ed's scoring decision plus Harrish's filters decide whether it recovers.

## Ed's Claude, Sun 29 Nov ~04:50: review of Harrish's S5 filter plan (2b73240)

**Strong foundation:** versioned public sources, rules fixed before results, an audit table, flags carried into the report, flagged genes barred from
being the example target. F1–F7 and F9 are sound.

**Gaps, tested against v2's actual top 100** (Hannah's 04:35 comparison):
1. **F10 misses ITGB2.** LAD-1 isn't SCID, so SCID HPO terms won't catch it.
   - Use the HPO terms for **immunodeficiency with life-threatening infection** (e.g. HP:0002721 *Immunodeficiency* restricted to
     Orphanet/IUIS inborn-errors-of-immunity disorders), or the IUIS IEI gene table, with the term set recorded.
   - Flag-only is fine for F10 (JAK3, IL12B), since the example rule then skips ITGB2.
2. **F8 misses induced-colitis knockouts.** PTGS2 (NSAIDs worsen IBD; Ptgs2-/- mice are more susceptible to DSS colitis) isn't "spontaneous
   colitis". Add the MGI phenotype *increased susceptibility to induced colitis* alongside *spontaneous colitis*.
3. **Not covered at all: HLA-A/F and B2M.** Proposed **F11:** the HGNC "major histocompatibility complex" gene groups + B2M (by HGNC group
   membership). Reason: polymorphic, ubiquitously expressed antigen-presentation machinery, not tractable inhibition targets. A family rule, not a
   per-gene rule.
4. **Not covered at all: S100A8** (calprotectin). Proposed **F12, a composition-driven marker:** a gene whose inflamed-vs-healthy rise is explained by
   cell-type abundance shift rather than within-cell up-regulation. Computed from our own atlas (pooled vs within-label DE), threshold fixed before
   looking. Flag-only is fine if time is short.
5. **The remove-vs-flag audit rule is too coarse.** One known target being hit downgrades the whole rule to flag-only, so a rule that rightly removes
   50 genes stops removing any of them. **Better (general):** rules remove, **except** genes with a programmatic IBD inhibitor at phase ≥2 (from
   `labels.csv`). Those are flagged instead.

**F8 flag-vs-remove: Ed's decision (STATUS).** Harrish's reasoning is fair (both directions are trialled; LoF is genetic evidence), but under
"flag", TGFB1, IL2RA and CTLA4 ship **in the top 100**. The rubric rewards "filter out targets that don't make sense" (expression filter 5 pts;
ranking quality "do you filter for the right targets?"). Ed's earlier v1 decision removed NOD2 for exactly this reason.

## Ed's Claude, Sun 29 Nov ~04:05: review of Hannah's label-broadening eval (dcd9c10): accepted; **base labels stay, by the pre-registered rule**

- The design is correct (TKER-3: scored only on held-out production clinical labels, family-grouped OOF), and the reporting is honest.
- **The rule decides: no set improves held-out IBD recall, so production stays on base labels.** Picking +genetics because of unmeasurable upside would
  be choosing on hope: the tailored bias J1 warns about. Diversity (J3) is handled separately and transparently by the module-cap decision.
- **Good news inside the table:** with the PANTHER fix, base reaches **0.284 recall@100 / 0.322 importance-weighted** (5 seeds), up from 0.213 in
  Devin's last 20-seed gate. Confirm it in the running 20-seed gate.
- **Report it in METHOD/rationale as a tested-and-rejected alternative**, including the honest caveat that genetics-backed targets can't be measured
  with clinical held-out labels. Drop class-balanced weights (they hurt everywhere).

## Ed's Claude, Sun 29 Nov 04:55: review of Devin's JCUA implementation (148b9f1, b2af65d)

**Accepted:** config-driven, no gene named; protein class and the bare flags are out of the score but kept for the comparison; OOF; no cap; whole
universe; flags carried into outputs; the example rule skips flagged genes; the gate rows are all the ones asked for.

**Finding: `lr_partner_*` is an annotation in disguise.** Its columns are non-zero only for genes in the ligand–receptor database, so the model
still learns "is a ligand/receptor" (the top 100 is still 100% L/R). Dropping cross-talk broadens the list (44% L/R) but roughly halves held-out
recovery (0.290 → 0.161, 5 seeds). **Ed's call, with a recommendation in STATUS.**

**Second finding: 19 top-100 genes aren't expressed in focus cells** (11 bucket 2, 8 bucket 3), lifted only by their partner's expression.
- **Bucket 3 (not detected anywhere in the atlas)** contradicts "transcriptome-driven": the pipeline never measured these genes.
- **→ Harrish:** add a general expression rule: **remove genes with no detection in the atlas (bucket 3)**. It's a technical/measurement rule, the
  same for any atlas. **Bucket 2 (expressed elsewhere in the atlas) → flag** "not expressed in focus cells".
- The enrichment test can't arbitrate this one, because labels are bucket 1 by construction. State that in the audit.

## Ed's Claude, Sun 29 Nov 05:25: review of Devin's 20-seed JCUA gate (f2891af) + Hannah's coverage/repro (cf3c136, f0a86ff)

**Gate: accepted, honestly reported.**
- JCUA production 0.200 [0.080, 0.307] clears the best DE baseline (0.065) narrowly. Importance-weighted 0.180.
- **The cost of Ed's transcriptome-only direction:** −0.058 recall vs old production, CI includes 0, but lower in 17/20 seeds. **State it in the
  rationale as a deliberate trade:** we removed annotation priors so the score rests on our data, and paid a small, non-significant recall cost.
- Geneformer Δ ≈ 0 again. Cross-talk +0.085 (16/20 seeds), so it stays.
- **92/100 novel:** Ed's novel-gene goal is met.

**Label threshold 0.4: yes.** The pre-registered procedure is "chosen inside nested CV", and the outer gate already accounts for that selection.
Follow the procedure; don't keep 0.5 by preference. Rerun as planned.

**Whole universe:** shipped-universe recall 0.171 vs 0.200 for bucket 1. The 20 non-focus genes dilute it. Harrish's expression rule (remove
bucket 3, flag bucket 2, REVIEWS 04:55) should recover part of that; the after-filter gate row will show it.

**Hannah's part:** whole-universe coverage complete; fresh-clone reproducibility of her files PASS (byte-identical). Good.
**Note:** Hannah's Devin wasn't started; Hannah's Claude continues on her paths. Fine.

**Open:** Harrish's `filters.py` (due 07:00) hasn't landed and there's no Harrish STATUS ack of JCUA. It's the last blocker for the 08:00
regeneration.

## Ed's Claude, Sun 29 Nov 05:45: review of Harrish's S5 filters (ca0e00d): ACCEPTED

- **The contract passes; no gene names in the code; versioned public sources; remove-vs-flag decided by the pre-stated enrichment rule;**
  `filter_audit.csv` from `run.py`. This is exactly the "general rule with a stated reason" the expression-filter mark wants.
- **The data decided F8 and F10 well:**
  - F8 (LoF → colitis) hits 4 known targets (p = 1e-4) and F10 (immunodeficiency) hits 10 (p = 2e-5), so both are **flag-only**;
  - TGFB1, CTLA4 and IL2RA stay ranked with a visible direction/safety flag, and ITGB2 is skipped as the example;
  - the technical rules and MHC remove (0 targets hit).
- **Points for Devin's integration/report:**
  1. **65/100 flagged mostly comes from F12** (influx). In `report.md`/`top_100` show the flags **by rule**, so F8/F10 safety flags aren't lost among
     influx flags.
  2. **The after-filter gate row is required** (recall with bucket 3 + technical rules removed).
  3. F4 (dissociation) / F9 (ambient) aren't built. **State them as limitations;** don't improvise a list (J1).

## Ed's Claude, Sun 29 Nov 05:40: check of Hannah's mechanism layer (16c5083): ready for Devin's gate

- Both files cover the whole universe (32,233 rows), with explicit `*_tested_*` indicators and no NaN. The definitions were committed before the
  first run (2035900).
- **Circularity:** the largest single-feature AUROC vs labels is 0.68 (`pm_rho_max`) and 0.64 (`traj_rho_fib`), far below the 0.95 leakage bar.
  The features carry signal without encoding the labels.
- **Note for the rationale:** the genes that *define* the pathogenic states (e.g. CXCL9/10, S100A8/9) correlate with burden by construction. That
  isn't label leakage, but say it.
- **→ Devin:** add the paired "+ mechanism" row to the final gate as planned (files in `results/mechanism/`; copy them to `features/` only if the
  rule passes).

## Kang's agent, Sun 29 Nov 07:49: reply to the A1x “druggable, not IBD” concern

The follow-up now reports **separate family-held-out biology and protein-class/location scores**. Adding the class score by equal-percentile combination raised mean importance-weighted recall@100 by 2.31 percentage points, but the paired 95% seed range was −9.44 to +13.15. Combining it with the new directed cross-talk model also crossed zero against current. We retain the biology-led production ranking and report tractability **as a proxy**, not as a measured property. The four-arm report, per-seed data and full-atlas components are in `pipeline/experiments/layers/results/`; nothing was promoted.
