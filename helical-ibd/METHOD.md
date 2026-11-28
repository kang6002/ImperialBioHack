# How the ranking is generated (as built). **Required reading for every agent**

**This file describes what the code actually does today.** `WORKFLOW.md` is the plan and history; where the two differ, **this file and
the code win**. Whoever changes a rule in the code updates this file in the same commit.
**Current list: `submission/top100_combined.csv`** (evidence: `results/combined_submission_evidence.csv`; rationale notes: `submission/biological_rationale_notes.md`). Submission 1 uses the A/B/C/D combination (10/74/10/6; D = knock-in hits, see the table) below. The `rank.py --no-atlas --tag noatlas` literature ranking is an input, not the submission.

## 1. Pipeline (run in this order; every table is joined on Ensembl ID, never on symbol)

| Step | Script (`analysis/`) | Output (`results/`) | Source | Owner |
|---|---|---|---|---|
| Genetics | `b2_genetics.py` | `prior_genetics.csv` | Open Targets (Crohn's `MONDO_0005011`, IBD `MONDO_0005265`) + IBDverse eQTL Supp. Table 2 | Ed |
| Known drug targets | `b1_ot_clinical.py` | `prior_clinical_ot.csv` | OT `drugAndClinicalCandidates` (CD, IBD, UC), with structured action type | Ed |
| Recent drugs OT can't link | `b1_ctgov_recent.py` → `recent_clinical.py` | `recent_clinical.csv` → `prior_clinical.csv` (OT ∪ recent) | ClinicalTrials.gov API + hand-mapped targets (5 rows also confirmed by Amass TrialCore: 3 anti-TL1A, spesolimab, rocatinlimab) | Ed + Kang |
| Druggability / safety | `b3_ot_druggability.py` (`b3_druggability.py` = old Amass version, disabled) | `prior_druggability.csv` (1,285 genes) | OT `target` query (free; replaced the Amass GeneCore pull) | Kang |
| Curated lists | `curated_lists.py` | `curated_lists.csv` | Human judgement, with reasons in the file | Ed + Kang (decisions: Ed) |
| Merge | `merge_priors.py` | `priors.csv` | All of the above | Ed |
| Our data: DE | `de.py` | `de/de_<label>_<contrast>.csv` | Atlas pseudobulk DESeq2, ≥10 cells/donor, `~cohort+sex+age+log2(n_cells)+condition`; **ITGA4+ without `log2(n_cells)`** (its cell count ≈ condition; see WORKFLOW A1); cohort models share the pooled gene set | Hannah |
| Our data: expansion markers | `abundance_markers.py` | `markers.csv`, `abundance.csv` | Atlas | Hannah |
| Helical embedding | `subset_focus.py`, `attach_embedding.py` | `embeddings_gf12L.h5ad` (local) | Helical platform, `gf-12L-40M-i2048-CZI-CellxGene`, 69k focus cells | Hannah |
| Disease axis (A2) | `axis.py` | `axis_scores_sct.csv` (+ `axis_gene_assoc.csv`, `axis_validation.csv`, …) | The embedding above + raw counts; score from Fibroblasts / CD163-hi / CD163-lo (ITGA4+ excluded). **Not read by rank.py** (the name is deliberately not `axis_scores.csv`) | Hannah |
| Data-only ranking (A2b) | `profiles.py` → `data_only_rank.py` | `data_only_rank.csv`, `agonist_ideas.csv` | DE + axis + state markers only. `rank.py` uses its IDs for eligibility, not its scores. | Hannah |
| KO candidates (A3) | `ko_candidates.py` | `ko_candidates.csv` | Data-only top 400 ∪ `ranked_full_noatlas.csv` top 100 ∪ positive controls ∪ 150 expression-matched negative controls | Hannah |
| **Rank** | `rank.py` | `ranked_full.csv`, `submission/top100.csv` | `priors.csv` + DE + markers (+ `ko_scores.csv` / `axis_scores.csv` when they exist) | Ed |
| Validate | `validate_submission.py` | none | Format, current HGNC symbols, no avoid-list genes | Ed |

**Rerun after any input changes:** `curated_lists.py` → `merge_priors.py` → `rank.py` → `validate_submission.py`.

### Submission 1: combined release candidate

From `helical-ibd`, rebuild the literature input with `python analysis/rank.py --no-atlas --tag noatlas`, then run `python analysis/combined_submission.py`. The upload-format file is `submission/top100_combined.csv`; `results/combined_submission_evidence.csv` gives each row's evidence, section, original literature rank and score components. Run `python analysis/test_ranking_proposal.py`, `python analysis/validate_submission.py submission/top100_combined.csv` and `python analysis/audit_combined.py`.

| Section | What earns a place | Base order inside section |
|---|---|---|
| A: late-stage clinical (10) | Literature Tier 1 **and** a specific inhibitory IBD programme at phase ≥3. One exception to the *expression* filter: IL23R has a direct phase-3 antagonist (icotrokinra) and both ligand subunits reach ≥10 CPM in inflammatory macrophages. S1PR1 has no such exception. Phase alone does not establish efficacy. | Literature Tier-1 formula without atlas; same formula for IL23R. |
| B: human genetics (80) | Literature Tier 2, genetics ≥0.3, and either clinical-grade tractability (≥0.8) or at least predicted tractability (≥0.3) plus a documented immune/stromal role. All eight of Ed’s named mechanistic examples remain. Genetic association does not establish that inhibiting the gene helps. | Literature Tier-2 score including its penalties. |
| C: atlas + model (10) | Replicated positive inflamed-vs-healthy DE (pooled FDR <0.05, positive in both cohorts) **and** Geneformer partial ρ ≥0.3, q <0.05 in the **same** fibroblast/CD163-hi/CD163-lo label; also positive within CD at q <0.05. Must be in the data universe, not ambient-suspect in that label, have drug score ≥0.8. **No Open Targets floor** (removed so that genes with little prior IBD evidence can enter on atlas + model evidence alone: FCGR3A and CASP1, OT <0.1, no genetics). CD52 is deprioritised (lymphocyte depletion). | (0.4·OT + 0.3·genetics + 0.3·drug) × penalty; the atlas/model evidence determines eligibility. |
| D: knock-in (6, ranks 95–100) | Added at Kang's request. Forced expression of the gene alone (`oe_screen_fibroblasts_scores.csv`, visible to the model) shifts healthy fibroblasts toward inflamed further than **every** visible negative control. Returns ETV7, FTH1, CSF2RB, SRGN, CXCL10, SLAMF7; they replace the six lowest B genes (FAP, NOTCH2, INPP5D, IL6ST, PTGIR, YES1). **No tractability or prior-evidence requirement, and `clinical_failure` / `agonist_idea` do not bar entry** (so CXCL10 and CSF2RB are in, against the rule for A–C). Avoid, LoF-risk, broad and implausible still exclude. Not subject to the pathway cap when taken, but B is filled after D so the cap of ten holds overall. Evidence is sufficiency to look inflamed, not that inhibition helps. | Mean knock-in shift; no atlas bonus. |

A, B and C use a within-section bonus of `0.05 × (data_only combined_score / 3) × penalty` (missing = zero); essentiality ≥50% multiplies the bonus by 0.5 and a recorded safety liability by 0.9. Ties sort by symbol. A is fixed first; reserve 10–15 C slots, preferring qualifying *new* members, then the lowest-ranked qualifying literature members if needed. Fill remaining B slots by score, honoring the ten-per-pathway cap across sections. Emit in A/B/C order. The seven new C genes are PDE4B, IL1B, INHBA, JAK3, CTSS, IL18 and ITGAV; PLAU, BIRC3 and CCL2 already appeared in the literature list.

No section admits a curated avoid, LoF-risk, clinical-failure, broad-mechanism, implausible or agonist-idea gene, agonist-only programme, core-housekeeping gene, or gene essential in ≥90% of cell lines. Exclude Ed's 20 designated bystanders. For C, hold IL4R, IFNAR2, ITGB2 and IL2RG out: pathway activation or broad immune suppression is insufficient evidence for choosing inhibition. CXCL10 is a *clinical failure*, not a proven harmful target: [the phase 2b UC eldelumab trial missed its primary endpoint](https://pubmed.ncbi.nlm.nih.gov/26721935/). No per-gene perturbation or animal-model score was used.

**Combined-order proposal (not the release CSV):** run `python analysis/combined_proposal.py` from `helical-ibd` after rebuilding the literature input to Kang's combination. It keeps the same members, tier slots and Tier-1 order. Tier 2 sorts by `literature score + 0.01 × (data_only combined_score / 3) × penalty`; ties retain literature order. Each of DE, axis and state markers contributes at most one to the three-component sum. Missing atlas support adds nothing, not evidence against a gene. No bonus for LoF-risk, failed or broad mechanisms. `ot_animal_model` is shown for review only: it is directionless and already contributes to OT overall. Do not treat it as independent evidence that inhibition helps.

`python analysis/ko_candidates.py --pilot` writes a separate `results/ko_pilot.csv`: 5 positives, 35 testable Tier-2 genes nearest rank 100 from inside the list, 20 joint expression-bin-matched negatives. Candidates exclude flagged mechanisms and known ambient-suspect KO contexts. Restrict the readout to the indicated fibroblast/CD163-hi labels. **Hold, do not launch:** Hannah's initial 20-gene fibroblast pilot did not separate positive from negative controls. If a revised readout passes calibration, check model vocabulary/token coverage in each label and get a batched quote first. Only then consider a within-tier tie-break. Do not penalise untested genes or infer a ligand effect from its producer's transcriptome.

## 2. Scores used by rank.py (all 0–1)

- **stage:** highest IBD trial phase of a *specific* (≤3 targets), *inhibitory* drug. S1P modulators count as inhibitory (functional antagonists).
  From OT ∪ recent_clinical.
- **genetics_score:** max(OT genetic association, √(eQTL PPH4 / genes at locus)). eQTL-only evidence is capped at 0.4 (0.2 if essential).
- **ot_overall:** Open Targets overall association (max of CD/IBD).
- **de_score:** best up-regulation, inflamed vs healthy, over the 4 primary labels (Fibroblasts, CD163-hi, CD163-lo, ITGA4+ macrophages).
  padj < 0.05 is a **gate only** (significance magnitude rewards the best-powered label). Score = 0.75 x clip(log2FC/2) x clip(log10(baseMean+1))
  + 0.25 x replication (half credit if one cohort couldn't test the gene). Exploratory labels are not used. (Sat ~21:55, Kang review)
  Optional `--shrink-de --tag sensitivity_shrunk` uses `log2FC / (1 + lfcSE²)` in the effect-size term only (normal/Wald likelihood, fixed N(0, 1) prior in log2 units; **not** apeglm). Raw estimates, FDR and replication remain unchanged. Sensitivity run only; not used for the literature list or the capped proposal.
- **marker_score:** clip(log2FC/3) × relative detection specificity × that label's expansion in inflamed tissue (focus labels only).
- **data_support:** max(de_score, 0.8·marker_score, ko_score, axis_score). `--no-atlas` zeros all four, even if optional scores exist later; the focus-expression eligibility rule still applies.
- **Cell-type context (Ed 01:20; widened 02:25):** Hannah's universe (≥5% detection in ≥1 of her 7 focus labels, i.e. every gene in
  `results/data_only_rank.csv`) **OR ≥10 CPM in any focus label (all or inflamed donors)**. The second arm keeps burst-expressed cytokines
  (IL12B: 63 CPM but 1% detection in inflamed CXCL9/10+ macrophages).
  **No focus multiplier, no partner rescue, no monocyte weighting.** The only difference between the two lists is literature vs analysis.
- **drug_score:** 1.0 approved drug or IBD stage ≥4 · 0.8 clinical-stage tractability or IBD stage ≥2 · 0.3 predicted only · 0.2 unknown · 0.

## 3. Eligibility, tiers and order

**Excluded from the list entirely:**
- not a protein-coding gene with a current HGNC symbol;
- `avoid`;
- agonist-only clinical evidence;
- `agonist_idea`;
- core metabolism / housekeeping (NDUF*, ATP5*, COX*, MRPL/S*, RPL/RPS, PSM*, POL*, GART, IDH*, …);
- essential in ≥90% of DepMap lines;
- `implausible` unless our data supports it: data_support ≥ 0.5 **and** DE replicated in both cohorts.

| Tier | Rule | Score inside the tier |
|---|---|---|
| **1** (≤35) | stage ≥3, **or** stage ≥2.5 with IBD biology (genetics ≥0.3, data ≥0.3, or a CT.gov-verified recent programme); corroborated (OT clinical >0, ≥2 specific drugs, or recent); **not** clinical_failure / broad_mechanism / lof_risk / not_tier1 | (0.40·stage + 0.20·genetics(pct-rank) + 0.20·data + 0.20·OT overall) |
| **2** (up to rank 75) | stage ≥2 & drug ≥0.3; **or** genetics ≥0.5 & drug ≥0.8; **or** genetics ≥0.75 & drug ≥0.3; **or** OT ≥0.2 & (genetics ≥0.3 or OT clinical ≥0.5) & drug ≥0.8 | (0.30·genetics(raw) + 0.25·OT + 0.20·data + 0.10·drug + 0.15·stage/4) × penalty |
| **3** (rest) | data_support ≥0.3; drug_score ≥0.8 | (0.60·data + 0.20·drug + 0.20·OT) × penalty |

**Penalties (multiplied together):**
- essential ≥50% of lines ×0.5;
- lof_risk ×0.85 (`--lof-penalty`);
- clinical_failure ×0.6;
- broad_mechanism ×0.6;
- safety liabilities ×0.9.

**Pathway cap:** ≤10 genes per curated bucket in Tiers 2–3.

**Not implemented yet** (WORKFLOW Step 5.5): the held-out self-check.

## 4. Human decisions baked in (details and reasons in `TRACKER.md` §3 and `curated_lists.py`)

| Decision | By | When |
|---|---|---|
| External databases allowed; any cell type counts; submission 1 = CSV only, submission 2 = CSV + video + rationale | organisers / Ed | Sat |
| NOD2 and the other LoF genes: kept with a mild penalty (judge: "hidden list contains both novel and known targets") | Ed | 20:35 |
| Implausible genes demoted unless data supports them (DNMT3A, KCNH8, CACNA1C, MYL2, ESR1, NRXN1, GABRA2; + GRIA4, CDYL2, SHC1, TMEM163, CPEB4 by precedent) | Ed (+ precedent) | 20:35 / 21:00 |
| ITGB1, ELANE, IL1RAP out of Tier 1 (mapping artefacts) | Ed (+ precedent) | 20:35 / 21:00 |
| Avoid: IL10/IL10RA/IL10RB, IL17A/IL17RA/IL17F, PD-1/PD-L1, S100A8/9. Clinical failure: IFNG, IL13, IL2RA, MS4A1, SMAD7, CD80/86, ICAM1, MMP9, CD3E | Ed + Kang | afternoon |
| NOD2 → avoid (direction of effect: LoF risk variants; NOD2 deficiency → abnormal macrophage/fibroblast activation) | Ed | Sun 02:00 |
| TGFB1 → avoid; CCR9 → clinical_failure; OSMR no penalty | Ed | Sun 00:50 |
| **Open:** TGFBR1 (#70), example target (OSMR vs TL1A), neutrophil labels, owners for upload / video / rationale | **Ed** | TRACKER §3 |

## 5. Where the signal comes from (honest accounting)

- Clinical and genetic priors drive A/B; losing evidence from either DE or the Geneformer axis makes a gene ineligible for C. State markers, DE and axis also contribute to the bounded bonus. The earlier same-membership proposal is only a comparator.
- Donor holdout validates disease-state separation, not gene associations or drug efficacy. The deletion pilot was negative. The later positive *set-level* overexpression check is a readout control, not per-gene evidence; neither perturbation determines rank.

## 6. Amass rules (current)

- **Spend:** ~4,300 credits (~$43) of 25,472. ~74% was lost to a "disease" search bug on the first bulk run.
- **Bulk Amass scripts are disabled.** `b1_known_targets.py` refuses to run; B3 uses OT. The recency check is **done**: 26 genes, 135 credits,
  low yield. **No more recency checks.**
- **Remaining use:** rationale and video citations, FDA/EMA label text, patents. **Use the free Amass Claude connector first.** Paid API calls
  need an `AMASS REQUEST` line in `team/STATUS.md` (purpose | rubric points | est. credits | why free can't) **and approval from the other
  person** before running.
- **Search costs ≥5 credits regardless of `limit`.** Use target-name-only queries with a local IBD filter. Adding "Crohn" to the query hurt
  precision. Never use generic words ("disease", "patients").
