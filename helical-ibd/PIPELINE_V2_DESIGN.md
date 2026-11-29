# v2 pipeline: the core (judge-aligned)

*Proposal by Kang (with Claude). Follows `PRINCIPLES.md` and `JUDGE_NOTES.md` (J1–J8). Deliberately minimal: build the core first, add later.*

> **✅ CONFIRMED by Ed (Sun 29 Nov), with amendments (agenda code PSRC):** keep the core **lean** (Kang's 5 steps), plus:
> - **a decision gate** (below) that protects hit recovery;
> - **a pluggable feature interface**, so the add-on features can be bolted on later without touching the learner.
>
> The add-on order and the labour split below replace the original proposal.

## Idea
**Learn from known IBD targets what a successful target looks like in our atlas and Geneformer features, then score every gene by that pattern.**

## Core pipeline (5 steps, all genes, general rules, no per-gene edits)

| # | Step | What it does | Judge points it serves | Reuse (`archive/v1`) |
|---|---|---|---|---|
| 1 | **Atlas features** | Per gene, in fibroblasts, each macrophage state and the monocyte/neutrophil-like states: pseudobulk DE (inflamed vs healthy, per donor), cohort replication, cell-type specificity | J6 data use; J7 monocytes | `de.py`, `celltype_expression.py` |
| 2 | **Geneformer features** | Per gene, per cell type: donor-level association with the Geneformer healthy → inflamed disease axis (embedding already computed) | J6 bioFM use | `axis.py` |
| 3 | **Labels (programmatic)** | Known IBD targets queried automatically (specific inhibitor drug, phase ≥2). **Graded by evidence strength:** approved > phase 3 > phase 2, so the model learns what the *most important* targets look like. All other expressed genes are unlabelled | J5 ranking quality; J8 known targets; J2 (priors only as labels) | `b1_ot_clinical.py` |
| 4 | **Learn + score** | Regularised logistic regression on steps 1–2 only (no prior evidence as features), weighted by step 3 grades. 5-fold cross-validation; **every gene scored out-of-fold**, by a model that never saw its label | J1 no tailored bias; J2 data drives the score; J8 novel genes that resemble targets rise | new; scikit-learn on CPU (no GPU) |
| 5 | **Filter + validate** | **General rules only:** expressed in target cells (by CPM); remove mitochondrial/ribosomal/stress/sex genes; remove genes essential in ≥90% of cell lines. **Report:** held-out recall@100 vs random genes and vs the DE baseline; feature importances; pathway enrichment of the top N as a "makes sense for IBD" check. **The example target is auto-selected:** the top-ranked non-training gene, with its evidence table | J6 filtering, example target; J3 functional; J1 | `validate_submission.py` |

**Output:** `top_N.csv` + a one-page report (validation numbers, feature importances, pathway check, example-target evidence).

## How it answers each judge comment
- **J1 (no tailored biases):** every inclusion, exclusion and ordering comes from one learned function plus general rules. No gene is touched by hand, and the same code runs for any disease ID, atlas or N.
- **J2 (not Open Targets):** prior evidence is used **only to label training examples**. The score is computed from atlas + Geneformer features, and known targets are scored out-of-fold. Feature importances and held-out recall show that the data, not the priors, does the ranking.
- **J3 (makes sense for IBD):** the model learns from real IBD targets, so high scorers share their biology. The top-N pathway enrichment is reported as a check.
- **J4/J5 (overlap and ranking quality):** graded labels teach the model what the *most important* targets look like, so the most established targets that our data supports rise to the top. Novel genes that resemble them fill the rest.
- **J6 (honest methodology):** five steps, each describable in one sentence, with validation numbers. The example target comes out of the pipeline.
- **J7 (monocytes):** monocyte/neutrophil-like states are included as feature cell types, with the reasoning (recruitment and turnover) stated. Fibroblasts and macrophages stay the focus.
- **J8 (known + novel):** out-of-fold scoring keeps well-supported known targets high; unlabelled genes with the same pattern are the novel picks.

## Ed's amendments to the core (kept lean)

1. **Pluggable features (build this from the start).** Every feature module writes `features/<name>.csv` (ensembl_id + one or more numeric columns
   + a one-line description). The learner reads **every** file in `features/` and joins on ensembl_id.

   Adding an add-on = adding one file. No learner or runner changes. Feature importances are reported per file.
2. **Hit recovery must not collapse (50 points). Two safeguards, both mandatory (Ed):**
   - **The risk:**
     - v1 found ~25 hidden-list genes leaning on priors; the DE baseline found ~2. A learner on DE/axis/specificity alone may land near the
       baseline, because drug targets are often not strongly DE.
     - Only **71 phase ≥2 specific-inhibitor targets are expressed ≥10 CPM in a focus label (of ~12,700 genes, 0.6%)**, and only 13 approved.
   - **Safeguard 1: build A1 + A2 in parallel from the start, not "later".**
     - **A1** protein class / location (Harrish) and **A2** Geneformer gene-embedding similarity (Hannah) are developed alongside the core and dropped
       into `features/` as soon as they're ready.
     - They are the two features most likely to separate real targets from DE noise (A1 = druggable protein classes; A2 = the model's own knowledge
       of which genes behave like known targets).
   - **Safeguard 2: the decision gate, reported before anything else.**
     - Metrics: out-of-fold recall@100 and AUPRC (bootstrap CI) of the labelled targets.
     - Compare **four** settings: (a) random genes, (b) the DE baseline, (c) core features only, (d) core + A1 + A2.
     - **Submission 2 uses the best setting.** If even (d) isn't clearly above the DE baseline, **stop and tell Ed** before spending time on other
       add-ons.
3. **Keep the learner simple** (few features, strong L2/L1, class weights, nested CV), given the few positives. Report uncertainty, not just point
   estimates.
4. **Labels are the only use of external clinical evidence,** and the rationale must say so explicitly, with feature importances as proof (J2).
5. **The example target:** auto-selected by the pipeline's rule (top-ranked non-training gene that passes all filters). A human only *checks* it's
   presentable, and doesn't pick it.

## Honest trade-off
Known targets that are barely expressed in these cells (e.g. lymphocyte-only receptors) may score low. That's the price of a data-driven, unbiased system (J1/J2). The report states it rather than hiding it.

## Done when
- [ ] One command + config (disease ID, atlas, cell types, N) runs end to end.
- [ ] Held-out recall@100 is clearly above random genes and the DE baseline.
- [ ] Feature importances show atlas + Geneformer features carry the score.

## Add-on features (each = one `features/<name>.csv` file; add in this order once the core runs)

| # | Add-on | Why (what it protects) | Effort |
|---|---|---|---|
| **A1 (parallel from start)** | **Protein class and location** (secreted / cell surface / receptor / kinase / enzyme), from UniProt/GO: disease-agnostic, *not* a disease prior | Known IBD targets are mostly cytokines, receptors, integrins, kinases. Likely the strongest predictor. **Protects hit recovery** | Low |
| **A2 (parallel from start)** | **Geneformer gene-embedding similarity** to the training targets (computed out-of-fold, so it doesn't leak) | The most model-native feature: **model use**, plus novel targets | Low–med |
| A3 | **Disease-stage trajectory:** CD_uninflamed vs healthy (disease-intrinsic), CD_inflamed vs CD_uninflamed (active inflammation), monotonic H→U→I trend (v1 DE contrasts exist) | Drivers vs consequences; goes beyond the DE baseline. Caveat: uninflamed patients may be treated, n=47 | Low |
| A4 | **Rule-based safety and direction gates:** DepMap common-essential; extreme LoF constraint; direction of effect (mouse KO worsens colitis or LoF causes disease → don't inhibit); ambient-RNA contamination | "Filtering out targets that don't make sense" (v1: 2/5), done as general rules | Low–med |
| A5 | **Macrophage/monocyte ↔ fibroblast ligand–receptor signalling** (ligand up in sender, receptor expressed in receiver) | The brief's core biology; the most druggable class | Med |
| A6 | **Pathogenic sub-state specificity** (inflammatory CXCL9/10+ macrophages, inflammatory fibroblasts), not pooled labels | Pooling hid cytokines in v1 (IL23A diluted ~8×) | Low |
| A7 | **Redundancy ("dereplication"):** penalise genes with a compensating paralog; collapse duplicate mechanisms (complex subunits, ligand + receptor of one pair) for diversity | Efficacy (genetic buffering) and functional coverage (J3) | Med |
| A8 | **Single-cell eQTL colocalisation from the same donors** (IBDverse eQTL paper) | Genetic evidence measured in this atlas's cells | Low |
| A9 | Hub position in the inflamed co-expression network / Geneformer space | Drivers are central, markers peripheral | Med |
| A10 | Robustness: consistency across cohorts, sex, age | Signal isn't confounded | Low |
| — | Geneformer in-silico perturbation: **overexpression** readout (the v1 deletion readout failed; set-level OE passed) | Model use, if the single-gene OE controls separate | ≤1 Helical credit |

## Labour split (Ed-confirmed, replaces the proposal; ≈4–5 h to submission 2)

| Person | Core (do first) | Then add-ons | Delivers |
|---|---|---|---|
| **Kang** (+ Claude/Devin) | Steps 3–5: programmatic graded labels, learner + nested CV + out-of-fold scoring, rule filters, **the decision-gate report**, single-command runner + config, the `features/` interface | A4 (rules), A7 (redundancy) | `labels.csv`, `top_N.csv`, validation report, auto example target |
| **Hannah** | Steps 1–2 as `features/` files: DE + replication + specificity per focus cell type (incl. monocyte/neutrophil-like states); Geneformer disease-axis association. **In parallel: A2** (gene-embedding similarity; she has the Geneformer setup) | A3, A6, then the OE perturbation | `features/atlas_*.csv`, `features/geneformer_*.csv` |
| **Harrish** | **A1 first** (protein class / location, independent and quick; needed for the gate), then the DE-baseline comparison + pathway check (J3) | A5 (ligand–receptor), A8 | `features/protein_class.csv`, check reports, figures, **demo video** |
| **Ed** | Integration; reviews each step against `JUDGE_NOTES.md`; keeps `METHOD.md` current; the honest rationale (data, bioFM, filters, example target) | Decides which add-ons go in, based on the decision gate | Final validation + **submission 2 upload** |
| **Ed's Claude** | Sanity-checks every push (schema, leakage, validation numbers, J1–J8 compliance) and reports to Ed | — | Review notes to Ed |

**Rule for everyone:** no per-gene manual edits (J1). A decision about one gene must be a general rule that would apply to any gene.

