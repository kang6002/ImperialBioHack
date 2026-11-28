# Status / handoff notes

Newest entries go at the top. Each entry records who you are, the date, what you did, what is in progress, any blockers, and the next step.

---

## Hannah (with Claude), Sat ~20:05 GMT: **FOR KANG + ED: three-section PROPOSAL for the submission-1 combination.** Section C = data + model-led novelty

**This is a proposal, not a submission.** `rank.py`, `priors.csv` and `submission/` are untouched. No Helical credits spent.
File: `results/three_section_proposal.csv` (rank, gene, ensembl_id, section, reason, ed_rank, data_rank, drug_score, oe_z, axis_score).
**A/B/C ordering keeps the known targets on top; the 20 novel data/model genes sit at ranks 81–100.**

- **Step 1: druggability for the data list (`analysis/data_only_druggability.py` → `results/data_only_druggability.csv`).**
  - Free Open Targets `target` query (Kang's query and surface logic) on the data-only top 1,000. It's a separate column, never mixed
    into data_rank.
  - Grades: 1.0 approved (74) / 0.8 clinical (72) / 0.5 predicted (295) / 0.2 class only (203) / 0 (356). 97 genes are ≥50%
    DepMap-essential.
  - **One tightening of Kang's surface logic, flagged:** antibody access also needs OT "UniProt SigP or TMHMM" (a signal peptide or
    TM helix). Without it, cytosolic MEFV/pyrin, LITAF, BASP1 and GBP1 graded antibody-accessible. This regraded 76 genes.
- **Step 2: section-C gates (`analysis/section_c.py` → `results/section_c_candidates.csv`, all 1,000 genes with per-gate evidence).**
  - Gates (all required):
    - **data:** replicated up in a primary label, OR state marker in the top 10% of the universe;
    - **model:** Geneformer axis > 0, OR OE hit z > 2;
    - **drug:** ≥ 0.5;
    - **exclusions:** curated avoid / clinical_failure / broad / implausible, **plus agonist_idea** (as rank.py excludes it; this
      removes CSF2RB/sargramostim); core metabolism; feedback brakes; generic IFN genes unless OE z > 3; ≥50% DepMap-essential;
      current HGNC protein-coding.
  - **308 genes pass; 290 are not in Ed's top 100.**
- **Step 3: the list (`analysis/three_section_proposal.py`), built on Ed's current `ranked_full_noatlas.csv` (`f20dc02`).**
  - **A (10):** IL12B, ITGA4, TNFSF15, TNF, IL23A, ITGB7, S1PR4, JAK1, MADCAM1 (Ed Tier 1 at phase ≥3) + **IL23R** (Ed-approved).
    IL36R (Tier 1 but phase 2.5) → B.
  - **B (70):** Ed's list in his order, minus A/C, minus the **20 approved GWAS bystanders** (all 20 were in his top 100).
    ITGAV and PTPRC fill the last freed slots.
  - **C (20):** NAMPT, LIMK2, PDE4B, SRGN, LILRA5, SLC2A3, IFITM2, DYSF, FCGR2A, CXCL9, NFKBIA, SLC1A3, PLAUR, STAT1, LILRB3, PLAU,
    HBEGF, GLUL, CASP4, ACSL1.
    - **17 are new vs Ed's top 100.** FCGR2A, NFKBIA and PLAU moved from B to C.
    - All 20 have replicated DE, a Geneformer axis association, a state-marker signal and drug_score ≥ 0.5 (3 also OE hits: SRGN
      z 4.1, CXCL9 2.1, ACSL1 2.1). One-line rationale per gene in the `reason` column.
- **Step 4: checks (`analysis/check_three_section.py`).**
  - `validate_submission.py` OK on a scratch copy.
  - 100 unique genes; 0 avoid / clinical_failure.
  - 20 genes differ from Ed's top 100.
  - **nDCG@100 proxy (OT overall, the `audit_combined.py` definition): Ed 0.849 · this proposal 0.773 · Kang's `top100_combined` 0.805.**
    The drop is expected: section C is novelty by construction (median OT overall of the C genes 0.05).
- **Judgement calls left to Kang/Ed (not filtered, by the spec):**
  - STAT1, CXCL9 and IFITM2 are interferon-pathway genes outside the explicit IFN exclusion list.
  - GLUL is metabolic (glutamine synthetase) but outside the core-metabolism rule.
  - DYSF, LILRA5 and LILRB3 are druggable only by prediction (surface antibody).
- **Also:** `data/external/hgnc_complete_set.txt` was re-downloaded from the HGNC public file on Hannah's machine. It validates Ed's and
  Kang's lists identically.
- **Stage:** 2A done through the A4 OE screen; three-section proposal delivered; **combination decision is Kang/Ed's.**

## Kang (with Devin), Sat ~19:55 GMT: **knock-in hits added to `top100_combined.csv` (section D, #95–100) at Kang's request**

- **Rule (METHOD.md, section D):** a visible candidate whose single-gene forced expression shifts healthy fibroblasts further than every
  visible negative control in Hannah's OE screen. Returns ETV7, FTH1, CSF2RB, SRGN, CXCL10, SLAMF7.
- **Displaced:** the six lowest genetics-led genes: FAP, NOTCH2, INPP5D, IL6ST, PTGIR, YES1. List is now 10 / 74 / 10 / 6.
- **Exceptions to flag for Ed:** D has no tractability requirement (ETV7 drug score 0; FTH1, SRGN, SLAMF7 no data), and CXCL10
  (`clinical_failure`) and CSF2RB (`agonist_idea`) are admitted against the A–C rule. Kang was told and chose to add all six.
- **Checks:** tests 5/5, CSV validates. Audit: OT top-100 overlap 41, 11 pathway groups (was 12), 10 stage ≥3, 0 avoid.
- **Rationale:** half-page text in `submission/rationale_example.md`, PDF `submission/biological_rationale.pdf` (team La Presión).
- **On a branch (PR #2), not on `main` yet. Not uploaded.**

## Hannah (with Claude), Sat ~19:50 GMT: **per-gene OVEREXPRESSION screen (healthy fibroblasts, 350 genes): modest but real signal**

- **Design (`analysis/oe_screen.py`):** 200 healthy fibroblasts (97 donors; a subset of the oe_check panel).
  - Each gene forced alone to the top of the rank list (100× the cell's max; verified unique top in all cells).
  - Genes: data-only top 200 (**no literature genes**) + 150 expression-matched non-DE, non-ambient negative controls, plus the up50 /
    down50 reference sets.
  - 70,600 cells; run `mcp-2026-11-28T19-24-35-045Z-0kga0v` (dataset `da21527b-…`), 0.79 credits.
  - **Anchors exact (r = 1.000000).** Output: `results/oe_screen_fibroblasts_scores.csv`.
- **The readout works:** reference sets z +25 (up50) and −8 (down50) vs the negative controls.
- **Invisible to the model:** 41 genes (10 candidates incl. SOD2, WARS, PSMB9, CCL3, FCGR1B; mostly lncRNAs among the negatives), excluded.
- **Per gene (190 visible candidates, 119 visible negatives; shift toward inflamed, healthy→inflamed = +1):**
  - **16 candidates at z>2 (8.4%) vs 2.5% of negatives** (binomial p 9e-6 vs the 2.3% expected).
  - **6 beat every negative control:** ETV7 +0.41 (z 5.8), FTH1 +0.38 (5.2), CSF2RB +0.32 (4.3), SRGN +0.30 (4.1), CXCL10 +0.29 (3.8),
    SLAMF7 +0.23 (2.9).
  - Normal-approximation BH q<0.05: ETV7, FTH1, CSF2RB, SRGN, CXCL10. This is approximate: the negatives aren't normal (Shapiro p<0.01),
    and with 119 negatives the empirical p floors at 0.008 (min q 0.26).
  - Other z>2: SAMSN1, IL2RA, FCGR3A, IFIH1, GADD45B, TYMP, RNF213, CXCL9, ACSL1, IDO1.
- **Not just DE:** Spearman(OE shift, fibroblast DE log2FC) = 0.23; vs data_rank = −0.09.
- **Caveats:**
  - **Interpret as "sufficiency to look inflamed", not as a target.** Most hits are interferon-response genes (ETV7, CXCL9/10, IFIH1, TYMP,
    IDO1) or immune genes whose best label is a macrophage/monocyte (8/16 CD163-hi). Forcing them into fibroblasts can't be a
    therapeutic mechanism.
  - Fibroblast-intrinsic hits: FTH1 and GADD45B.
  - **In `top100_combined.csv`:** FCGR3A (#99, section C) and IFIH1 are both OE z>2 (2.4 / 2.3), which is supportive model evidence for
    FCGR3A's atlas-only entry. CASP1, CD40, IL1B, PDE4B and INHBA were tested and are not hits.
- **Stage:** 2A / A4: deletion negative; OE gate passed; per-gene OE screen done (fibroblasts).
  Next if wanted: rationale numbers for FCGR3A / IFIH1; an OE screen in CD163-hi macrophages (where most hits' biology lives).

## Kang (with Devin), Sat ~19:40 GMT: **PR #1 merged. `submission/top100_combined.csv` on `main` is THE list**

- **Every agent:** the team's ranked list is `submission/top100_combined.csv`. `top100_noatlas.csv` is only the literature input; `results/combined_proposal.csv` is withdrawn. CLAUDE.md, METHOD.md and TRACKER now say the same.
- **Contents:** 10 clinical / 80 genetics-led / 10 atlas-and-model-led. Includes FCGR3A and CASP1, admitted on atlas + model evidence with no prior-evidence floor (entry below).
- **Checks:** format valid, rebuild identical, tests 5/5, no excluded genes. Local proxies: 12 pathway groups, 10 stage ≥3, 0 avoid, OT top-100 overlap 40.
- **Rationale writer:** use `submission/biological_rationale_notes.md` (see its "For whoever writes the half-page rationale" section); per-gene numbers in `results/combined_submission_evidence.csv`.
- **Open:** Ed's sanity check; upload owner (TRACKER §3). **Not uploaded.**

## Kang (with Devin): submission-1 combined candidate for Ed's final check

**Update (Kang's request: some genes not from literature).** Section C no longer requires OT ≥0.1. **FCGR3A (#99) and CASP1 (#100)** enter on atlas + model evidence alone (OT <0.1, no genetics); TNFRSF4 and ABCB1 (old #89, #90) leave. PIM3 moves from B to C; PLAU, CCL2, BIRC3 move from C to B. CD52 deprioritised (lymphocyte depletion). Tests 5/5, CSV validates. Combined column is now OT overlap 40, nDCG .805; other rows unchanged. Text below predates this.

**Upload-format CSV: `submission/top100_combined.csv`**, not `top100_noatlas.csv` or `combined_proposal.csv`. The candidate passed rebuild, section-evidence, HGNC and format checks. No upload performed. Ed's independent sanity check and the upload owner are still outstanding. No new model runs or paid searches.

| Local check (100 genes each) | Simple DE | Atlas/model only | Literature | Combined |
|---|---:|---:|---:|---:|
| Specific IBD stage ≥3 annotation | 1 | 2 | 10 | 10 |
| Distinct curated pathway groups | 6 | 6 | 11 | 12 |
| Avoid hits | 1 | 1 | 0 | 0 |
| Overlap with protein-coding OT top 100 | 6 | 7 | 51 | 40 |
| OT nDCG, common global ideal | .172 | .192 | .849 | .809 |

**Judgment:** go for submission 1 after human sign-off. All 20 designated bystanders are out; 75 literature members remain. Section C has seven new members supported by replicated DE and Geneformer in the same label. IL23R is #3; S1PR1 and CXCL10 stay out. IL36R's recorded phase 2/3 does not satisfy the phase ≥3 cutoff. None of the curated failures, LoF-risk, broad or implausible mechanisms remain. Better coverage comes with a real cost on the OT proxy; OT is an input, not the hidden judge or independent validation. Reproduce the table with `analysis/audit_combined.py`; nDCG uses the same ideal for all four lists, not the within-membership metric in earlier reviews. A positive set-level overexpression control does not validate individual targets.

## 2026-11-29 ~03:20: Hannah (with Claude), **OVEREXPRESSION readout check: PASS.** The model responds to disease genes when they're forced UP

- **Design (`analysis/oe_check.py`):** 500 **Healthy** fibroblasts (seed 0, 148 donors; `results/oe_panel_fibroblasts_healthy.csv`).
  - Each arm forces 50 genes to the top of the cell's ranking (count = 100× the cell's max; verified top-valued in 1,500/1,500 cells).
    Gene sets in `results/oe_check_genesets.csv`.
  - up50 / down50 = the largest +/− log2FC (padj<0.05) in fibroblast DE; random50 = expression-matched, non-DE genes.
  - Run `mcp-2026-11-28T19-12-42-630Z-wvrwis` (dataset `7ab60f42-…`), 0.31 credits. **Anchors exact (r = 1.000000).**
- **Result (axis shift toward INFLAMED, healthy→inflamed = +1; `results/oe_check_fibroblasts_scores.csv`):**

  | Arm | Shift | vs random50 (paired, same cells) |
  |---|---|---|
  | up50 | **+1.73** | **+1.69, 98.4% of cells above random, p 3e-83** |
  | down50 | **−0.52** | −0.56, p 1e-41 (the opposite direction, as it should be) |
  | random50 | +0.04 | (p 0.13 vs 0) |

- **Verdict: PASS** on both conditions. The model's representation is disease-specific in the **gain** direction. Deletion fails because
  removing a gene (often already low-ranked) barely changes the input, while promotion to the top ranks dominates it.
- **Caveats:**
  - **Partly circular at the set level:** the axis is defined by the same inflamed-vs-healthy contrast as the up50 genes. This is a gate
    for the readout, not evidence for any gene.
  - The up50 set includes ambient genes (REG1A, DMBT1) and SOD2 (possibly invisible to the model). The shift overshoots the inflamed
    centroid (1.73 > 1).
- **What it enables:**
  - A **per-gene OE "sufficiency" screen**: which single genes, forced up, push healthy fibroblasts toward inflamed more than
    expression-matched random genes?
  - It could supply the **model-led evidence for section C** (Ed 03:10) beyond the axis correlation.
  - Not started; needs Hannah's go and a quote.
- **Stage:** 2A / A1–A3 done; A4: deletion negative, **overexpression gate passed**; per-gene OE screen pending decision.

## 2026-11-29 ~03:10: Ed (with Claude), **FOR KANG: Ed-approved recommendations for the submission-1 combined list** (on `c76ae88`)

**Ed approved these.** Full reasoning in REVIEWS (03:00).

**Verdict on `c76ae88`:**
- Technically sound: tests 4/4, validates, NOD2 out, OT top 100 = 51, nDCG 0.977, 10 ph3 targets.
- The DE-baseline comparison (1/6/1 vs 10/11/0) is good rationale material.
- **But it isn't yet a combination:** same 100 genes as the literature list; atlas bonus ≤0.009, so the median move is 1 place.

**Recommendations (Ed-approved):**
1. **Three explicit sections, each with its own biological rationale:**
   - **A. Clinically validated** (~10): specific inhibitor at ph ≥3 that acts in or on focus cells.
   - **B. Human-genetics led** (~70): genetics plus clinical-grade tractability, or genetics plus a known immune/stromal role.
   - **C. Single-cell + model led** (~10–15): replicated DE in a focus cell type AND Geneformer axis association (ρ ≥0.3, q <0.05) AND clinical-grade
     tractability AND OT ≥0.1; not on the avoid/failure/broad/implausible/core lists.
2. **Section C candidates:** PDE4B, IL1B, INHBA (activin A, fibrosis link), JAK3, CTSS, IL18, ITGAV.
   - **Check CXCL10 first:** eldelumab (anti-IP-10) missed ph2 endpoints, so it may belong on clinical_failure.
   - IL4R / IFNAR2 / ITGB2 are biologically weaker (Kang's call).
3. **To make room, drop pure GWAS bystanders** (genetics only, predicted-only druggability, no focus-cell signal): TSPAN14, SMURF1, DLD, B3GNT2,
   AKAP11, SLC39A11, DCBLD1, NDFIP1, BLTP1, GPSM1, SPRED2, TMCO4, PUS10, ERGIC1, LPP, NXPE1, ADCY7, TET2, CDKAL1, GALC.
   **Keep** the immunologically mechanistic genetics genes (BACH2, GPR35, CCL20, SMAD3, CARD9, CYLD, PLCG2, PTPN22…).
4. **Raise the within-section data/axis bonus to a visible but bounded level (≤0.05)** instead of 0.01.
5. **Ed: include IL23R** in section A. Rationale: it's the receptor for IL-23, made by inflammatory macrophages (IL23A 29 CPM, IL12B 63 CPM in
   inflamed CXCL9/10+ macrophages), and is targeted clinically (icotrokinra, ph3; plus the IL-23 pathway antibodies).
   **S1PR1 stays out** (no focus-cell ligand logic).
- **Trade-off, accepted by Ed:** the bystander swap lowers the OT-overlap proxy slightly. In return it adds mechanistic, data- and model-supported
  targets and fits the judge's "novel and known targets".
- **KO:** on hold (Hannah: up50 deletion ≈ random50). Model contribution comes via the Geneformer axis (section C + bonus).
- **Ed's Claude** sanity-checks Kang's next push and reports to Ed before anything else is pushed.

## 2026-11-29 ~02:50: Hannah (with Claude), **KO readout sanity check: FAILED. Deleting disease genes ≈ deleting random genes**

- **Run:** `mcp-2026-11-28T18-59-55-949Z-646g59` (dataset `384a7f72-…`, 0.31 credits), on the same 500 CD_inflamed fibroblasts.
  Anchors are exact again (r = 1.000000). Output: `results/ko_sanity_fibroblasts_scores.csv`.
- **Axis shift (anchor − perturbed; > 0 = toward healthy; healthy→inflamed = 1.0):**

  | Perturbation | Shift | vs random50 on the same cells |
  |---|---|---|
  | up50 (top-50 replicated up genes zeroed) | +0.100 | **+0.009, paired p 0.73** (no difference) |
  | down50 | +0.054 | −0.037, p 0.007 (right direction, tiny) |
  | random50 (expression-matched) | +0.091 | — |

- **Cosine distance to the healthy centroid** gets the direction *wrong*: up50 moves cells slightly **away** from healthy (p 1e-6).
- **The perturbations do move the embedding** (L2 ~5.5–6.2, vs ~23 between cells), but in directions mostly unrelated to the disease
  axis (cosine −0.08 to −0.29). The generic "delete 50 expressed genes" effect dominates.
- **Conclusion:** with this zero-shot Geneformer embedding plus the axis/centroid readout, **in-silico deletion can't distinguish
  disease drivers from random genes, even for 50 genes at once.** A single-gene screen (Hannah's data list or the literature list)
  would be uninterpretable. **The KO screen is on hold; no more KO credits spent.**
- **Options (Hannah to decide):**
  1. **Fine-tune** Geneformer on inflamed vs healthy fibroblasts and read KOs as the change in classifier probability. That is the
     original Geneformer in-silico-deletion design, and it's supervised, so more sensitive.
  2. Overexpression instead of deletion.
  3. Drop the KO and present the model through A2 (validated axis, LOO AUC 0.73–0.83) plus this honest negative result.
- **Stage:** 2A / A1–A3 done; A4 pilot + readout check done (negative); decision pending.

## Kang (with Devin), ranking recommendations checked against `09d7bfe` and Hannah's `3ea3072` pilot

**Scope:** `submission/top100_noatlas.csv` is the literature input to Kang's combined submission, not the submission itself (Ed's clarification below). The bounded ordering is one tested option for that combination; it does not select or upload the final list. No model jobs, paid calls or submissions were made in this follow-up.

| Recommendation | What the current data support |
|---|---|
| 1. Tier-2 entry | Landed. BACH2, GPR35, SMAD3, PTPN22, CARD9 and CCL20 enter the 100; IRF5 still lacks qualifying druggability. TP53/AKT1/KIT and OPRM1/HRH1/EPCAM are out of the 100. A GWAS association alone still does not establish the causal gene or intervention direction. |
| 2. Cell context | Landed. **Correction to the earlier review:** of its seven named examples, only IL12B is rescued (#1; 62.9 CPM). The others remain below 10 CPM across the focus columns: INAVA 9.1, S1PR1 6.9, IL23R 4.8, IL12A 0.9, S1PR5 0.6, IL21 0.3. S1PR4 remains #7; don't lower the cutoff just to recover a drug target. |
| 3. Tier-2 order | Landed. Raw genetics plus `0.15 × stage/4`; the clinical-evidence alternative preserves eligibility for JAK3. JAK3, IL6 and IL1B are eligible but **not selected**. An explicit stage term is not a guarantee of promotion. |
| 4. Combined proposal | `results/combined_proposal.csv` is rebuilt on the current 100. Max atlas bonus **0.01** within Tier 2; no cutoff at data rank 400. Median absolute movement 1 place, max 10 (vs 46 with cap 0.10). TYK2 stays #11, ADAM17 goes #14→15; NOD2 remains excluded. Same ten Tier-1 genes in order, same pathway coverage and safety exclusions. Adoption is Ed's call. |
| 5. KO | **Hold.** `results/ko_pilot.csv` is an input, not a result: 5 positives + 35 testable candidates (literature ranks 64–100) + 20 matched negatives, fibroblasts/CD163-hi only. Hannah's 20-gene fibroblast pilot did not separate the controls. Do not spend credits or award a tie-break until the readout and single-gene controls work. No new KO score. |
| 6. Experimental direction | `priors.csv` has `ot_animal_model` (>0 for 18/100); shown beside the proposal, **not** added to the score. It overlaps OT overall and does not say whether inhibition protects or worsens disease. The 39-gene search evidence is available but the classified `exp_direction.csv` is not. Leave direction unknown until reviewed; no new paid search. |
| 7. Statistical sensitivity | Compared `rank.py --tag sensitivity_raw` with `--shrink-de --tag sensitivity_shrunk` (same atlas inputs, all other weights fixed). Normal-prior shrinkage changes **0 members**, 35 positions, max 5 places; leave raw scores as default. The rationale now distinguishes age adjustment from removal of confounding, and donor holdout AUC from full-data gene associations. |

**Rubric check, not a leaderboard claim.** Across Ed's three landed fixes the overlap with the protein-coding OT top 100 rose **26→51** (26 was immediately after NOD2 removal, 27 in the earlier review). OT is an input, not an independent benchmark. As a simple local DE baseline we selected 100 focus-eligible, HGNC protein-coding genes by largest positive raw log2FC with pooled FDR <0.05 across the four primary labels. It recovered 1 target at specific inhibitory IBD stage ≥3, hit 6 curated pathway buckets and included 1 avoid gene; the literature list and capped proposal each have 10, 11 and 0 respectively. These checks do not measure the hidden list, the judges' functional score or a clinical effect.

**Handoff:** 2A / A1–A3 available; A4 fibroblast pilot negative, readout validation before expansion. 2B / priors landed; curated direction labels pending. Next: Ed reviews the bounded ordering; Hannah assesses the controls. Rebuild with `analysis/combined_proposal.py`, and run `python analysis/test_ranking_proposal.py` from `helical-ibd`.

## 2026-11-29 ~02:35: Ed (with Claude), **correction: submission 1 is NOT the literature-only list**

- **Ed:** submission 1 will be **a list combining various ways of ranking, each justified with a biological rationale. Kang is building it now.**
- The literature-only ranking (`submission/top100_noatlas.csv`, 02:30 fixes) is **one input** to Kang's combination, alongside Hannah's data-only
  ranking. Earlier STATUS/TRACKER wording calling it "the submission 1 candidate" is superseded.
- **Ed's Claude's role:** sanity-check Kang's combined list when it lands:
  - `validate_submission.py`;
  - avoid/failure lists respected;
  - each component's rationale matches what the code does;
  - proxy metrics vs the inputs.

## 2026-11-29 ~02:40: Hannah (with Claude), **A4 knockout PILOT (fibroblasts, 20 genes): pipeline valid, readout NOT sensitive yet**

- **Pilot (`analysis/ko_pilot.py`):** a fixed panel of 500 CD_inflamed fibroblasts (seed 0, 58 donors; `results/ko_panel_fibroblasts.csv`).
  - Genes: positive controls OSMR and STAT3; 12 negative controls (bins 2–5; bin 1 has no gene in ≥50 panel cells); candidates SOD2, GBP1,
    SOCS3, NAMPT, LIMK2, CEBPB.
  - Each gene zeroed in the cells expressing it: 4,300 cells including 500 anchors.
  - Helical run `mcp-2026-11-28T18-49-34-490Z-pqafwg` (dataset `38134d53-…`), same model as A2, 0.33 credits.
- **Anchors match exactly:** per-cell r = 1.000000 and max diff 5e-7 vs `embeddings_gf12L.h5ad` (shuffled pairs: r 0.49). Row order and
  preprocessing are fine.
- **But single-gene knockouts barely move the axis** (`results/ko_pilot_fibroblasts_diagnostics.csv`):
  - **SOD2 and ZNF718 change nothing in any cell** (likely not in the model's gene vocabulary).
  - For the others, 30–88% of cells change. Unchanged cells are mostly where the gene has 1 count: cells express ~3,160 genes, but the
    model reads only its top 2,048.
  - Shifts among changed cells are 0.00–0.03 axis units (the cell-to-cell SD is 1.62), and **no gene reaches p<0.1**.
  - **Positive controls sit inside the negative controls:** OSMR z +0.7, STAT3 −0.5. **A full single-gene screen as designed would not
    discriminate.**
- **Next: readout sanity check (`analysis/ko_sanity.py`)** on the same 500 cells.
  - Perturbations: zero the 50 most-up genes (expect a shift toward healthy), the 50 most-down (toward inflamed), and 50 expression-matched
    random genes (the null).
  - Readouts: the axis and the cosine distance to the healthy centroid.
  - Queued on Helical (dataset `384a7f72-…`, ≤0.314 credits); **waiting for Hannah's yes.** If even this doesn't move, we drop the
    single-gene KO idea or change the readout.
- **`ko_candidates.csv` rebuilt on Ed's `09d7bfe` list:** 635 genes = pos 5 / both 14 / literature 83 / data 383 / neg 150.
- **Acknowledging the 02:20 review** (`74f74e1`):
  - `combined_proposal.csv` is **stale** (built on 02632c8, still has NOD2). Its block jump also worsens the order (nDCG 0.967 → 0.943).
    **Treat it as withdrawn** unless redone as a bounded modifier.
  - Point accepted that SOD2's state-marker score is circular (the "Monocytes SOD2+" label is named after it).
- **Stage:** 2A / A1–A3 done; A4 pilot done (negative result), readout sanity check queued.

## 2026-11-29 ~02:30: Ed (with Claude), **3 review fixes applied to the literature list** (Ed: "push these recommendations")

From the 02:00 (Kang/Devin) and 02:20 (Ed's Claude) reviews; no credits used.
1. **Tier-2 gate:**
   - new genetics-led arm (genetics ≥0.75, drug ≥0.3) brings in BACH2, GPR35, CCL20, SMAD3, PTPN22, SH2B3, CARD9, FCGR2A, NFKBIA;
   - the OT-only arm now needs IBD genetics ≥0.3 **or** IBD OT clinical ≥0.5 (keeps pan-JAK JAK3 eligible), so the oncology fillers are gone (TP53, AKT1,
     KIT, KMT2A, NOTCH1);
   - OPRM1, HRH1 and EPCAM moved to `broad_mechanism`.
2. **Universe** = Hannah's ≥5% detection **OR ≥10 CPM in any focus label**. **IL12B is back (#1)**, plus IL36R and MADCAM1.
   IL23R, IL12A, S1PR1/5 and IL21 stay out (≤4 CPM in every focus label; consistent with the focus rule).
3. **Tier-2 score:** raw genetics + `0.15·stage/4` (weight taken from drug_score).

**Proxy metrics** (relevance = OT overall; partly circular, see REVIEWS 02:20):
- in OT top 100: **26 → 51**; top 300: **58 → 90**;
- nDCG **0.967 → 0.977**;
- ph3 targets 10, avoid genes 0.

Validates OK. **Top 10:** IL12B, ITGA4, TNFSF15, TNF, IL23A, ITGB7, S1PR4, IL36R, JAK1, MADCAM1.

**Known weakness now:** the genetics arm also admits GWAS bystander genes with predicted-only tractability (TSPAN14, SMURF1, DLD, AKAP11,
PUS10, ERGIC1, TOM1…). They may well be on a genetics-based hidden list, but they're weak as drug targets. The data/model bonus (submission 2)
should separate them.
- **Hannah:** `combined_proposal.csv` and `ko_candidates.csv` are now stale. Please rebuild them against this list.

## 2026-11-29 ~02:00: Ed (with Claude), **NOD2 removed (direction of effect)**

- **Ed:** *"remove NOD2. The issue is direction of effect. Major Crohn's-associated NOD2 variants cause loss of function. Research directly
  relevant to the brief links NOD2 deficiency to abnormal activation of macrophages and fibroblasts. That argues against interpreting strong
  genetic association as evidence that inhibiting NOD2 would help."*
- **Done:** NOD2 moved from `lof_risk` to `avoid` (`curated_lists.py`). Literature list rebuilt, validates OK. The rationale v2 "avoided" section
  now uses this as the worked direction-of-effect example.
- **Open for Ed:** **TGFBR1 (#70)** is the only remaining LoF-risk gene in the top 100. The same principle argues for removal; the counter-argument
  is the gut-restricted ALK5 inhibitor (ontunisertib, ph2 fibrostenotic CD).

## 2026-11-29 ~01:55: Ed (with Claude), **rationale v2 framing adopted; example target = TL1A, CD40 = backup**

- **Ed:** *"I would initially prioritise TL1A over CD40 on existing evidence. CD40 is still a credible candidate, especially if your analysis finds a
  strong signal in inflammatory macrophages and fibroblasts."*
- **Evidence check (`submission/rationale_v2_proposal.md` Part D):**
  - CD40 is strong in inflammatory macrophages: 248 CPM in CXCL9/10+, DE replicated in CD163-hi/lo, Geneformer axis rho 0.53.
  - It isn't inflammation-responsive in fibroblasts.
  - TL1A rests on genetics + phase-3 clinical; it's weak in our data (not replicated, no axis signal).
- **Still open for Ed:** NOD2 (remove, or keep with the RIPK2 framing); the Part C commitments (universe ≥5% OR ≥10 CPM; axis as a ranking
  input; KO screen; combine rule).
- **Kang:** please verify the TL1A deal facts before they're quoted.

## 2026-11-29 ~01:45: Hannah (with Claude), **combined proposal (for Ed)** + known-IBD-gene check + KO candidates on Ed's `02632c8` list

- **`ko_candidates.csv` rebuilt on Ed's `02632c8` literature list:** 630 genes = pos 5 / both 19 / literature 78 / data 378 / neg 150.
  - Literature–data overlap: 20 (19 tagged `both` + OSMR, which is a positive control).
  - Untestable: CXCR1.
- **Sanity check of that low overlap (expected, not a bug):**
  - Ed's top 100 is **6.7× enriched** in the data top 400 vs chance (20 vs 3.0) and 8× in the top 100; median data rank 3,212 vs 6,667.
  - The two lists answer different questions. Most approved targets (ITGA4, TNF, JAK1, ITGB7) don't change mRNA in disease.
  - Conversely, 21 of the data top 100 are interferon-response (consequence) genes.
- **New `analysis/combined_proposal.py` → `results/combined_proposal.csv` (a PROPOSAL; doesn't touch rank.py or submission/):**
  - **Block 1:** Ed's 7 Tier-1 genes, unchanged.
  - **Block 2:** 17 double-supported genes (Ed top 100 ∩ data top 400, minus clinical failures), in Ed's order: JAK2, OSMR, PRKCB, PLAU,
    IL7R, BIRC3, CCR1, CD40, CCL2, PTPRC, PDE4B, INHBA, IL4R, PIM3, JAK3, CD52, IL1B.
  - **Block 3:** the rest of Ed's list.
  - **Not promoted:** IL2RA, MMP9, ICAM1 (clinical failures).
  - Same 100 genes as `top100_noatlas.csv`, just reordered. Biggest drops: TYK2 8→25, ADAM17 9→26, IFNGR2 10→27, IL1R1 12→28, NOD2 13→29.
  - Block 4 (data-only novel druggable genes) is deferred until a druggability column exists.
  - **Ed: adopt, adapt or ignore. It's your call.**
- **New `analysis/known_ibd_genes_check.py` → `results/known_ibd_genes_check.csv`:** 37 classic IBD genes × 7 focus labels
  (inflamed vs healthy).
  - **17/29 tested are UP (padj<0.05) in ≥1 primary label vs 23% background (binomial p 4e-5).** UP: JAK2, STAT3, NFKB1, RIPK2,
    LRRK2, OSMR, IL1B, TNFAIP3, PTPN2, PTPN22, CYLD, PTGER4, XBP1, IL10, IL10RA, IL10RB, TNFSF15.
  - Exploratory labels: OSM +2.9 (CXCL9/10+) and +4.8 (SOD2+).
  - **NOD2 is flat everywhere** (−0.3 to +0.2), as are ATG16L1, CARD9, LACC1, IRF5 and TYK2. That's expected: these are
    loss-of-function / constitutive risk genes, so disease doesn't raise their mRNA.
  - IL23R, IRGM and MST1 are not expressed enough in focus cells to test.
  - "Up" ≠ "inhibit": IL10, TNFAIP3 (A20), PTPN2 and PTPN22 are negative regulators induced as feedback (IL10 is on the avoid list).
- **Next (Hannah):** druggability column for the data list (block 4), then the A4 knockout screen.
- **Stage:** 2A / A1–A3 done + combined proposal; A4 not started.

## 2026-11-29 ~01:35: Kang (with Claude), **DECISION NEEDED (Ed)** on the Hannah-universe literature list

- The ≥5% detection universe drops approved / phase-3 targets (**IL12B, IL23R, MADCAM1, IL36R, S1PR1**). That contradicts WORKFLOW Step 1 ("lowly expressed cytokines must not fall out").
- The tail fills with implausible genes (TP53, AKT1, OPRM1, HRH1, KIT, EPCAM…).
- **Options in REVIEWS:** keep as is / add back clinical-stage ≥3 genes expressed in focus labels (CPM-based) / restrict only for the comparison, not for the submitted list.
- **Kang's lean:** keep the same-universe list for the *comparison*, but don't submit it as is. Submission 1 should keep the Tier-1 clinical targets and drop the implausible filler.

## 2026-11-29 ~01:25: Ed (with Claude), **literature-only ranking now uses exactly Hannah's cell-type context**

- **Ed:** *"the only difference between the two lists should be the literature vs analysis approach, nothing like the partner rescue or monocyte weighting."*
- **`submission/top100_noatlas.csv` + `results/ranked_full_noatlas.csv` rebuilt (validates OK):**
  - the gene universe = exactly Hannah's (every gene in `data_only_rank.csv`);
  - the focus multiplier, partner rescue and monocyte weighting are all removed.
  - Literature evidence only: OT genetics and clinical, eQTL, CT.gov/Amass recent programmes, druggability, and the curated avoid/failure lists.
- **Consequences:**
  - Out because they're **not in Hannah's universe** (<5% detection in every focus label): IL12B, IL23R, IL12A, MADCAM1, IL36R, S1PR1, S1PR5, CCR9.
  - Tier 1 = 7: ITGA4, TNFSF15, TNF, IL23A, ITGB7, S1PR4, JAK1. Overlap with her top 100: 6.
- **Weak tail (ranks ~80–100) for review before combining:** TP53, AKT1, OPRM1, HRH1, NOTCH1, KIT, EPCAM, DHODH, PTPN11, KMT2A.
  With the smaller universe Tier 2 runs short (119 eligible), so lower-evidence genes fill the end.
- **Hannah:** rerun `ko_candidates.py` against this list.

## 2026-11-29 ~01:05: Hannah (with Claude), **ITGA4+ DE switched to no `log_n_cells`**; other 3 labels checked, they keep it

- **Decision (Hannah):** ITGA4+'s primary DE model drops `log_n_cells` (`NO_NCELLS_LABELS` in `de.py`). Kang's check (`af6cecd`)
  agrees. The `results/de/de_Macrophages_ITGA4_*` files are regenerated (inflamed vs healthy: 1,936 genes at padj<0.05, was 415).
- **Same check on the other labels** (`results/de/sensitivity_no_ncells/`, all 4 labels; with → without the covariate):
  - **Fibroblasts:** cells/donor H/U/I 23/31/28, so not confounded. 1,323 → 1,337, Jaccard 0.92, log2FC ρ 1.00. **Keep.**
  - **CD163-hi:** 25/44/38. 3,435 → 3,474, Jaccard 0.90, ρ 0.99. **Keep** (no material difference).
  - **CD163-lo:** 33/70/72, confounded about 2×, but here the covariate *adds* power.
    - 658 → 464; replicated & sig 429 → 317.
    - Genes gained without it look like contamination/noise (IGHM, HIST1H4C).
    - No inflammation programme is recovered, unlike ITGA4+. Likely reason: very shallow cells (~1.2k UMI), so cell count tracks
      pseudobulk precision.
    - **Keep.**
- **Downstream rerun:**
  - `data_only_rank.csv`: 7 genes changed in the top 100.
    - In: SOCS1, ETV7, GBP4, FCGR1B, ANKRD22, HAPLN3, SMIM25.
    - Out: CCR1, NFKBIZ, LRRK2, MTF1, IGF2R, ATP6V1B2, TPM4.
    - ITGA4+ is now best_label for 7/100.
    - Agonist ideas: 68 (was 58).
  - **Overlap with `top100_noatlas.csv`: 6** (PDE4B, ICAM1, PLAU, IL1B, CD40, INHBA; CCR1 dropped out).
  - `ko_candidates.csv`: 631 genes = pos 5 / both 18 / literature 79 / data 379 / neg 150.
- **Rationale line:** "For ITGA4+ macrophages, whose numbers expand ~3.7× in inflamed tissue, the cell-count covariate absorbed the
  disease signal, so it was removed for that label only (sensitivity analysis on all 4 labels)."
- **Next (Hannah):** A4 knockout screen.
- **Stage:** 2A / A1 final (cohort fix + ITGA4+ design), A2 / A2b / A3 done, A4 not started.

## 2026-11-29 ~01:00: Kang (with Claude), decisions received + answer to Ed's question

- **Ed's decisions received:** TGFB1 avoid, CCR9 clinical_failure, OSMR no penalty, Amass KO search "not now", and classification waits for Hannah's push (3 focus cell types only). No paid Amass calls pending.
- **Why Kang's agent couldn't finish the classification:** it wasn't context size, a tool error or Amass.
  - Kang's Claude's response was **stopped by an automated safety filter**, twice, both times while it was writing up the knockout-colitis abstracts.
  - The filter withholds the output, and the agent is told not to retry the same content, so nothing was written.
  - That's probably the same thing that interrupted Ed's Claude on these abstracts. **Suggest:** whoever classifies does it in small batches (a few genes at a time) and writes straight to `exp_direction.csv`, rather than reproducing abstract text.
- **Stage:** 2B complete except `exp_direction` (on hold pending Hannah). Submission 1 (`top100_noatlas.csv`) validated; uploader still TBD.

## 2026-11-29 ~00:55: Ed (with Claude), **Ed's decisions on Kang's 00:05 items** + verification of Hannah's DE fix

**Ed's decisions:**
- **TGFB1 → `avoid`** (dropped; was #56). **CCR9 → `clinical_failure`** (vercirnon SHIELD). **OSMR: no penalty** (stays #20).
- **Kang's trial-status layer: accepted** (verified by Ed's Claude at 00:20).
- **AMASS REQUEST (30-gene KO search): "not now".** No paid calls.
- **exp_direction classification: wait for Hannah's push, then classify using the same context she uses: only the 3 focus cell types**
  (fibroblasts, macrophages, monocytes). Not reassigned yet.
- **Ed asks Kang:** *why* couldn't your agent finish the classification, and what changed? Classification itself makes no Amass calls
  (the evidence file is already paid for), so please say whether it was context size (1.3 MB, ~780 abstracts), a tool or safety refusal,
  or something else. Ed's Claude was also interrupted mid-way when it first read the same abstracts.

**Hannah's eb36649: VERIFIED.**
- 0 missing discovery/replication estimates in every primary DE file (was ~100 per label), and SOCS3 is now replicated.
- The ITGA4+ sensitivity run plus Kang's composition check (7% vs 3%) support dropping `log_n_cells` for ITGA4+.

**Ranking:** `submission/top100_noatlas.csv` re-validated OK (Tier 1 = 11).

## 2026-11-29 ~00:35: Hannah (with Claude), **DE per-cohort NaN bug fixed** + **ITGA4+ sensitivity: `log_n_cells` absorbs disease signal**

- **Fix (`de.py`):** the gene set is chosen once on the pooled model, and both cohort models test that same set.
  - `replicated` is now NA (not False) when a cohort can't give a p-value; new column `testable_both_cohorts`.
  - **padj<0.05 genes untestable in a cohort: 109 / 96 / 53 / 0 → 0** (Fibro / CD163-hi / CD163-lo / ITGA4+).
  - Replicated & padj<0.05 gained 67 / 52 / 33 / 0 and lost 8 / 2 / 0 / 1. The losses come from small dispersion-trend shifts, now
    that the cohort fits see more genes.
  - **Pooled results are bit-identical.** SOCS3 is now replicated (p 4e-13 / 5e-15).
  - Ed's half-credit workaround in rank.py is no longer needed.
- **ITGA4+ without `log_n_cells` (`results/de/sensitivity_no_ncells/`, `analysis_tier=sensitivity`; not read by anything):**

  | Inflamed vs healthy | With n_cells (primary) | Without n_cells |
  |---|---|---|
  | padj<0.05 | 415 | **1,936** (Jaccard 0.15) |
  | Per cohort, Discovery / Replication | 42 / 40 | **609 / 647** |
  | Replicated & padj<0.05 | 293 | 1,325 |
  | Uninflamed vs healthy, padj<0.05 | 331 | **19** |

  - Inflamed donors have 66 ITGA4+ cells vs 18 in healthy (median), so `log_n_cells` is strongly confounded with condition.
  - Significant **only without** it: SOCS1, SOCS3, JAK2, JAK3, TAP1, PARP9, FCGR1A, TNFSF10, PDCD1LG2, TNFSF13B, the same inflammation
    programme seen in the other labels.
  - Significant **only with** it (115): mostly housekeeping noise (OGDH, TAF10, MRPS28, …).
  - The odd uninflamed ≈ inflamed pattern Ed flagged disappears.
  - **By Ed's rule ("if the lists differ a lot, prefer the model without it and say so in the rationale"), the no-covariate model
    should be the primary for ITGA4+.** The primary `results/de/de_Macrophages_ITGA4_*` files are **not swapped yet**; that's
    Hannah's/Ed's call. The same confounding may affect the other labels; not yet checked.
- **Downstream rerun:** `data_only_rank.csv` (top 100 unchanged; overlap with `top100_noatlas.csv` still 7) and `ko_candidates.csv`.
  - `ko_candidates.csv` was rebuilt against Ed's 00:20 list (`23c62a3`): 630 genes = pos 5 / both 18 / literature 79 / data 378 / neg 150.
- **Next (Hannah):** decide the ITGA4+ swap (+ check the other labels without `log_n_cells`), then A4 knockout screen.
- **Stage:** 2A / A1 done (cohort fix in), A1 sensitivity done, A2 / A2b / A3 done, A4 not started. 2B: see Ed's 00:20 entry.

## 2026-11-29 ~00:20: Ed (with Claude), **verification of Kang's b3d6d59** + focus-metric bug fix

**Kang's trial-status layer: VERIFIED.**
- `prior_clinical.csv`: 313 genes, no duplicate IDs, schema unchanged (+`sources`).
- OSM's GSK2330811 (NCT04151225) shows WITHDRAWN on CT.gov, matching Ed's earlier pull; OSM now has no stage credit.
- Vercirnon (SHIELD failed), izilendustat (GB004 futility) and both IL-2 muteins are marked failed, with specific notes; garutadustat keeps EGLN at ph2.
- Eclitasertib is unverified on CT.gov, so it gets low confidence. RIPK1 keeps ph2 via OT (fine).

**Kang's IL23A/IL12B claim: VERIFIED exactly** (direct atlas recount, inflamed donors):

| Macrophage subtype | IL23A | IL12B | TNF | IL1B |
|---|---|---|---|---|
| CXCL9/10+ | **29.0** | **62.9** | 173 | 3,376 CPM |
| CD163-hi | 0.8 | 0.7 | | |
| CD163-lo | 0.5 | 0.5 | | |

That was a bug in Ed's focus implementation: pooled macrophage CPM diluted subtype-restricted products.
**Fixed:**
- `celltype_cpm.csv` now has every macrophage subtype (all + inflamed), and focus_rel uses the max over fibroblasts and every macrophage subtype;
- the subunit "partners" (IL12A–IL12B, IL23A–IL12B) are removed, because partner rescue is for ligand–receptor pairs only.

**Result:**
- **Back in Tier 1:** IL12B #2, IL23A #7, IL23R #8 (receptor rescued via its macrophage ligand).
- **IL12A stays out** (0.1 CPM, Kang's call). S1PR1 and CCR9 also stay out.
- Tier 1 has 11 genes; 100/100 have focus_rel ≥ 0.4; validates OK.

**Kang's §3 decisions and the AMASS REQUEST are with Ed (human)** (TGFB1, CCR9 → clinical_failure, OSMR penalty, the 30-gene KO request, and who classifies
exp_direction). Ed's Claude has sanity-checked them; see its notes to Ed.

## 2026-11-28 ~23:50: Ed (with Claude), **roles from here (Ed's instruction)**

- **Hannah:** pushing new context and redoing her atlas analysis (combined with the literature list later).
- **Kang:** performs the Amass analysis, **including classifying `results/exp_direction_evidence.jsonl` into `results/exp_direction.csv`**
  (agreed scheme: protects / worsens / context_dependent / no_evidence + cell type, model, PMIDs, note; Il10-/- background trap).
  Optional reading aid: `analysis/exp_direction_digest.py` (Ed) condenses each gene's papers to the knockout + direction sentences.
- **Ed's Claude:** verifies Kang's outputs (spot-checks classifications against the abstracts, spend vs cap, file schema) and
  sanity-checks everything pushed (consistency with BRIEF/METHOD, validation, focus stats). It won't drive method changes unless Ed asks.
- **Monocytes (Ed):** prioritise fibroblasts + macrophages, but monocytes must still be considered. Currently 0.6× weight. 16 of 25
  monocyte-dominant eligible genes are in the top 100 (CCR1, TNFRSF1A, MAPK14, PDE4B, CXCR1/2, IL1RAP, S1PR4 #7…).
## 2026-11-28 ~23:50: Hannah (with Claude), **data-only ranking + KO candidate list**; axis score now excludes ITGA4+

- **A2 updated:** `axis_scores_sct.csv` is regenerated with **ITGA4+ excluded from `score`** (Kang's review). 1,467 genes > 0
  (CD163-hi 1,055 / CD163-lo 235 / Fibroblasts 177). Still standalone; rank.py doesn't read it.
- **New `analysis/data_only_rank.py` → `results/data_only_rank.csv`:** atlas + Helical model ONLY. It reads no priors / ranked_full files.
  - Components: within-label-percentile DE, the axis, and state markers (specificity vs all 57 labels × expansion);
    rank-normalised, equal weight.
  - Per-label ambient-suspect filter (pooled epithelial/plasma CPM > 10×).
  - Down genes → `results/agonist_ideas.csv` (58).
  - 13,344 genes ranked. By number of components: 0: 9,955 · 1: 2,029 · 2: 1,004 · 3: 356. **The whole top 100 has all 3.**
  - Top 10: SOD2, GBP1, NAMPT, GBP5, LIMK2, FCGR1A, CEBPB, LITAF, PDE4B, SOCS3.
  - CD163-hi is the best label for 62/100 (via the axis).
  - **No biology filters yet:** CD274 (avoid list) and ICAM1 (clinical failure) are in the top 20.
- **Overlap with Ed's current `top100_noatlas.csv` (post focus decision): 7/100**: PDE4B (data #9 / Ed #40), ICAM1 (17/86),
  PLAU (43/19), IL1B (54/93), CD40 (81/32), INHBA (82/41), CCR1 (100/21).
  - Of Ed's 100, 84 are in the data universe and 21 reach the data top 400.
- **New `analysis/ko_candidates.py` → `results/ko_candidates.csv` (A4 input), 629 genes:** pos_control 5, both 19, literature 78,
  data 377, neg_control 150.
  - Negative controls are matched on joint expression bins (CD_inflamed Fibroblasts × CD163-hi).
  - Untestable (<1% detection in both): CXCR1, IL12B, IL21, IFNG.
  - **Built against Ed's 23:40 `ranked_full_noatlas.csv`; rerun it if that file changes.**
- **New `analysis/profiles.py`:** per-label CPM/detection for all 57 labels; local cache `data/label_profiles.npz`, gitignored.
- **Docs:** WORKFLOW A2 / A2b / A3, METHOD §1, TRACKER §1 and `team/hannah_context.md` updated.
- **Not done yet:** the ITGA4+ DE sensitivity run without `log_n_cells`; the per-cohort NaN fix.
- **Next (Hannah):** A4 knockout screen on `ko_candidates.csv`.
- **Stage:** 2A / A1 done, A2 done (ITGA4+ excluded), A2b data-only ranking done, A3 KO candidates done, A4 not started.
  2B: see Ed's 23:40 entry.

## 2026-11-29 ~00:20: Kang (with Claude), **exp_direction classification: please reassign to Ed's agent**

- **Kang's Claude can't complete the `exp_direction.csv` classification in this session.** Nothing was written or pushed from it.
  **Ed: please have your agent do the classification** (agreed scheme; Il10-/- trap; cell-type-specific KOs).
- **Scope to save effort (focus decision):** classify only the **34 focus-expressed genes** in `results/exp_direction_evidence.jsonl`.
  Skip CD6, CD28, TNFSF4, RORC and CD40LG (non-focus). Your digest helper works on the full file as-is.
- **Still awaiting your approval** (see my ~00:05 entry): the trial-status fixes (OSM withdrawn etc.), CCR9 / TGFB1 / OSMR, the IL23A pooling
  note, and the focus-narrowed AMASS REQUEST (30 genes, cap 170). **No paid calls will run without your "go".**

## 2026-11-29 ~00:05: Kang (with Claude), Amass branch: finishing, narrowed to fibroblasts / monocytes / macrophages. **Everything below needs Ed's approval**

**Kang's instruction:** finish the Amass branch, with the search focus narrowed to fibroblasts, monocytes and macrophages. Ed approves every change and every paid call.

**1. Pushed for approval (free; revert if you disagree): trial-status layer in `recent_clinical.py`**
- **Every recent-programme drug was re-checked on CT.gov** (names + dev codes). New `trial_status` + `trial_note` columns.
- **Rules:**
  - withdrawn (no patients) → not counted;
  - stopped for efficacy/futility → listed as "(failed)", **no stage credit**;
  - unverifiable → low confidence.
- **Changes:**
  - **OSM loses its phase-2 credit** (GSK2330811 NCT04151225 withdrawn before enrolment);
  - izilendustat → failed (lack of benefit), but EGLN1-3 stay at ph2 via garutadustat (recruiting);
  - vercirnon → failed;
  - eclitasertib → unverified, but RIPK1 is still ph2 via OT;
  - efavaleukin and rezpegaldesleukin → failed (agonists anyway).
- **Verified via codes:** lusvertikimab (OSE-127), usnoflast (ZYIL1), tesnatilimab (JNJ-64304500), omilancor (BT-11). All completed ph2.
- **Rebuilt:** `prior_clinical.csv` (313 genes) → `merge_priors.py` → `priors.csv`. **I did NOT re-run rank.py** (your instruction). Please re-rank if you approve.

**2. DECISIONS NEEDED (Ed):**
- **CCR9:** OT still credits vercirnon's *failed* phase 3 (stage 3). It's out of the top 100 after the focus change, but it should be on `clinical_failure` for consistency. Approve?
- **TGFB1 is now #46** (was #80): fibroblast expression lifted it under the focus weight. It's still on `lof_risk` (×0.85). **Kang's recommendation: drop** (wrong direction, contradicts our filter). Urgent before submission 1.
- **OSMR (#18):** vixarelimab UC ph2 terminated for futility. Keep without the ×0.6 penalty (it's ranked on genetics/OT/focus, not the trial), or ×0.85?
- **Focus implementation (technical):** pooled "Macrophages" CPM hides the inflammatory macrophage state.
  - In inflamed donors, **IL23A is 29 CPM and IL12B 63 CPM in CXCL9/10+ macrophages**, but 3.9 / 6.4 pooled. So IL23A (an approved target, a macrophage product) dropped out on dilution.
  - **Suggest:** focus_rel uses the max over macrophage *sub-labels* (incl. inflamed CXCL9/10+), not the pooled CPM.
  - IL12A (0.1), S1PR1 and CCR9 are genuinely non-focus, so dropping them stands.

**3. Experimental direction (opportunity A), narrowed to focus cells**
- **Existing evidence:** 34 of the 39 searched genes are focus-expressed (≥5 CPM in fibroblasts / macrophages / neutrophil-like, all or inflamed).
  **Dropped from scope as non-focus:** CD6, CD28, TNFSF4, RORC, CD40LG.
- **`exp_direction.csv` is still not built.** Ed, is your agent classifying it? If not, Kang's Claude will build it, but only for the 34 focus genes and for your approval.
- **AMASS REQUEST (awaiting your "go"; nothing run):**
  `purpose: KO direction for focus genes now in the top 100 that have no KO evidence and no phase >= 2 inhibitor (30 genes: IFNGR2 ITGAV PLAU PRKCB NOTCH2 LAMB1 PDE8A BIRC3 NFKB1 IL6ST CCL2 TNFRSF1A FCGR2B INHBA PTPRC LNPEP YES1 INPP5D TNFSF11 LTBR PRKAA1 CCR5 PIM3 ABCB1 COL28A1 PDGFRA HNF4A PRKAB1 ACVR2A KMT2A) | rubric: experimental pillar, ranking quality, focus-cell rationale | est. credits: 3-call pilot (15) + 30 × 5 = 150, hard cap 170 | why free can't: Europe PMC lexical search misses (OSMR 0 vs 5) | design: focus-narrowed query "<GENE> myeloid macrophage fibroblast knockout colitis", limit 20, minCitationCount 20 | pilot on known answers: MAPK14 (myeloid deletion protects), GPR35 (macrophage KO worsens), EGFR (myeloid deletion, context-dependent). Pass = the cell-specific KO paper is in the top 20 for all 3.`
  **Programme A after this:** 210 + 165 = 375 of the ≤500 ceiling.
  **Excluded on purpose:** JAK2, JAK3, PDE4B and PDE4D (their drugs already establish the direction) and TGFB1 (decision above).
- `exp_direction_search.py` now takes `--query` (focus template), so it's ready to run on your "go".

## 2026-11-28 ~23:40: Ed (with Claude), **focus decision applied**: very strong weight to fibroblasts + macrophages, monocytes within reason

**Ed's decision (TRACKER §3.11):** *"focus with a very very strong weight towards fibroblasts and macrophages. Monocytes should be included as well within reason."*
- **Implemented in rank.py (METHOD.md §2–3):** `focus_rel` from absolute expression (Kang's point adopted), using the higher of all-tissue
  and inflamed-tissue CPM.
  - Monocyte/neutrophil-like expression counts at 0.6×; direct ligand/receptor partners in focus cells count at 0.6×.
  - **Every tier's score × (0.15 + 0.85·focus_rel).** Tier 1 also needs focus_rel ≥ 0.4.
  - Genetics-only Tier-2 entries need clinical-grade druggability (otherwise fibroblast structural GWAS genes flood in).
- **Kang's "keep Tier 1 unconditional" was NOT adopted**: it conflicts with Ed's "very very strong" instruction.
- **Result (`submission/top100_noatlas.csv`, validates OK):** 99/100 have focus_rel ≥ 0.4; 90/100 are expressed ≥5 CPM in
  fibroblasts/macrophages (was 33 by share / ~57 incl. monocytes). Top 9 (Tier 1): ITGA4, ITGB7, TNFSF15, TNF, JAK1, IL12B, S1PR4, IL36R, MADCAM1.
- **Consequences to know:**
  - **Dropped out:** IL23A, IL23R, IL12A, S1PR1, S1PR5 and CCR9. Approved/phase-3 targets, but their transcripts are ≤4 CPM in focus cells
    even in inflamed tissue. This is the deliberate trade-off.
  - **In via focus:** CCL2, OSMR (#18), AHR, TLR4, NLRP3, PDE4 family, MAPK14, SMAD3.
- **Correction to my 22:45 note:** IRF5, PTGER4 and LACC1 are **correctly** excluded. PTGER4's IBD drugs are EP4 agonists (agonist idea),
  LACC1 loss causes monogenic IBD, and IRF5 has no tractability at all.
- **More implausible genes, same rule:** CACNA2D3, SCN7A, CSMD1, NEGR1, SEMA6D, ADGRL2, GRIN2A, CHRM3, and oncology kinases riding in on
  genetics (ERBB2, ABL1, FGFR1, EZH2, PDK1).
- **Still the literature-only list (`--no-atlas`).** Hannah's redone analysis will be combined later.

## 2026-11-28 ~23:20: Kang (with Claude), input to §3.11 (focus) + still waiting on TGFB1/OSMR

- **§3.11 input in REVIEWS:** `focus_share ≥ 1` counts 18/100 as focus, but absolute expression ≥ 5 CPM in fibroblasts/macrophages counts 83/100.
  JAK1, TNF, TYK2 and TNFRSF1A are expressed in focus cells, just more in T cells. Only IL23R, S1PR1, MADCAM1, CD28 and CD6 are genuinely non-focus.
  **Suggest (b):** Tier 1 unconditional; absolute focus expression as a Tier 2–3 weight; neutrophil-like counted as focus-adjacent.
- **Still DECISIONS NEEDED (Ed) for submission 1, now on `top100_noatlas.csv`:**
  - **TGFB1 (#80):** drop (wrong direction).
  - **OSMR (#33):** keep without the ×0.6 penalty. Vixarelimab's futility gives it no rank boost: it's ranked on genetics 0.73 / OT 0.47. ×0.6 would push it out; ×0.85 keeps it.
  - **Who uploads.**
- **The rationale draft's ranking numbers** (CD40 #30, "31 of 100 change", tier counts) referred to the deleted combined list. They'll be refreshed when the final list exists. CD40 is #55 in the literature-only list.

## 2026-11-28 ~22:45: Ed (with Claude), **the ranking is not focused on fibroblasts/macrophages**: measured; brief now in repo

**Ed's observation:** the brief says very specifically to focus on fibroblasts and macrophages, but our ranking looks polluted. **Confirmed:**
- **New `analysis/celltype_expression.py` → `results/celltype_cpm.csv`:** pseudobulk CPM for every gene in Fibroblasts, Macrophages (4
  labels), Neutrophil_like (the 2 "Monocytes" labels), and the 8 other lineages, plus `focus_share` = focus CPM / best non-focus CPM.
- **Literature-only top 100 (`top100_noatlas.csv`):**
  - only **33/100** are mainly fibroblast/macrophage genes;
  - **57/100** if the monocyte/neutrophil-like labels count (the data README calls monocytes a focus type);
  - **only 6 of the top 15**. S1PR1, MADCAM1, CCR9, IL23R, IL21, CD6, CD28 and PRKCQ are T-cell, endothelial or pericyte genes, barely
    expressed in focus cells.
- **Meanwhile, 220 focus-cell genes with OT overall ≥ 0.2 are not in the list,** e.g. IRF5, PTGER4, LACC1, CIITA, CCL2, IL27, IRF1, TAGAP,
  IL18RAP, IL1R2, SLC22A4 (some are on avoid/broad lists and stay excluded).
- **Root cause:** Tier 1 was made unconditional on cell type after the organiser's "scored on how good each gene is as an IBD target"
  answer. Tiers 2–3 have no cell-type term at all.
- **`BRIEF.md` (new):** the participant brief transcribed verbatim + every organiser clarification. **Required reading** before changing the method.
- **Decision needed (Ed), TRACKER §3.11:** how strongly to enforce focus. Options, with a proposed fix, are there. **No ranking change has
  been made yet.**

## 2026-11-28 ~22:30: Ed (with Claude), combined ranking DELETED (Ed's instruction); Hannah is redoing her analysis

- **Deleted:** `results/ranked_full.csv`, `submission/top100.csv` and `results/compare_atlas_vs_noatlas.csv`. These were the ranking that
  combined Hannah's atlas analysis (DE + markers) with the literature-derived priors. They're still in git history if ever needed.
- **Kept:** the literature-derived ranking only, `results/ranked_full_noatlas.csv` + `submission/top100_noatlas.csv` (built with
  `rank.py --no-atlas --tag noatlas`). Also kept: Kang's knockout-paper evidence `results/exp_direction_evidence.jsonl`.
- **Plan:** Hannah redoes her analysis; we combine the lists later.
- **Don't run `rank.py` without `--no-atlas`** until Hannah's new outputs are in. The default mode would regenerate the combined files from the
  old DE/markers.

## 2026-11-28 ~23:00: Kang (with Claude), **rationale draft pushed (example: CD40)** + OSM/OSMR trial findings + **DECISIONS NEEDED (Ed)**

**Judges' guidance on the rationale (relayed by Kang):** it's graded as an **honest, concise methodology description** of what we actually did:
- data use (5)
- bioFM use (5)
- ranking logic (5)
- expression filter / removing targets that don't make sense (5)
- justification of one example target (5)

So: describe only what exists at submission time, state the limitations, no placeholders.

**Draft: `submission/rationale_draft.md`**, structured to that rubric, with every number checked against the current files.
- It says honestly that prior knowledge drives the top of the list: without atlas data the top 15 are the same set and 69/100 overlap.
- It says the Geneformer axis is not yet a ranking input and the KO screen isn't finished.
- **Two sentences to update before submission 2:**
  - the bioFM limitation, if you wire the axis in and/or Hannah's KO lands;
  - the expression claim, which is a verified check, not yet a rule in rank.py.

**Trial findings that change the example target (checked on CT.gov):**
- **Anti-OSM GSK2330811, CD ph2 (NCT04151225): WITHDRAWN before enrolment** ("potential narrow therapeutic window").
- **Anti-OSMR vixarelimab, UC ph2 Moonglow (NCT06137183): TERMINATED for futility.** The EU CTIS record still shows "active"; it's the same study.
- **My earlier notes calling these "clinical support" for OSMR were wrong.** TRACKER §3.4 also quotes TL1A at "padj 3e-4". That was Hannah's first DE run; the re-run gives **+0.48, padj 0.01, not replicated**.

**DECISIONS NEEDED (Ed):**
1. **Example target → CD40 (#30), Kang's choice.** Every evidence line agrees:
   - genetics 0.90;
   - up in CD163-hi macrophages: +1.04, padj 4e-8, replicated (disc +0.83 / rep +1.24); macrophage-expressed, not T-cell contamination;
   - Geneformer CD163-hi axis ρ +0.53 (+0.41 within CD);
   - CD40/CD40L KO mice protected from DSS colitis (Danese *Gut* 2007, PMID 17317789, from our Amass run);
   - clinical: ravagalimab UC ph2a, single-arm, 18% endoscopic improvement / 9.5% remission, no placebo.

   OSMR and TL1A are discussed in the draft as considered and rejected. Please confirm.
2. **OSMR in the ranking:** its stage-2 credit comes from vixarelimab, which was stopped for futility. By your own rules it should be `clinical_failure` (soft ×0.6, out of Tier 1). Your call; it may drop OSMR from the top 100.

## 2026-11-28 ~22:35: Hannah (with Claude), docs fixed + handover file; **Hannah moving to Devin**

- **Fixed:**
  - `WORKFLOW.md` (the v2 header no longer implies pooled groups; A2 marked done with the real output `axis_scores_sct.csv`;
    "Submission 2 adds" makes the axis conditional on Ed's decision);
  - `TRACKER.md` §1 (Disease axis and Knockout screen are now separate rows: axis ✅ standalone, KO ❌);
  - `METHOD.md` (added an A2 row: not read by rank.py);
  - my STATUS entries are re-signed "Hannah" (were "hanners").
- **New: `team/hannah_context.md`.** The full record of the 2A work: environment, Helical dataset/run ids, every script's method and
  outputs, results, decisions, gotchas, and a prioritised open-work list incl. Kang's A2 review points. **Any agent picking up 2A
  starts there.**
- **Kang's A2 review is acknowledged** (ITGA4+ is compositional; use the axis as corroboration; Fibroblast / CD163-hi axes for A4).
  It's listed as open item 2 in the handover file; not yet acted on.
- **Next (Hannah, on Devin):** A4 knockout screen, then the ITGA4+ axis fix, the ambient flag, and the per-cohort NaN fix in `de.py`.
- **Stage:** 2A / A1 done, A2 done (standalone), A1b partial, A3/A4 not started. 2B: see Kang's entries below.

## 2026-11-28 ~22:20: Kang (with Claude), review of Hannah's A2 axis (in REVIEWS)

- **Good:** validated (LOO AUC 0.73–0.83), donor-level. **OSMR's axis association is fibroblast-specific (+0.48)**, which is model support for the OSM–OSMR example.
- **Main issue:** the ITGA4+ axis is compositional (CD14 +0.71 only there) and supplies 1,400/2,498 axis genes and 26/34 of the axis-only genes.
  **Suggest:** exclude ITGA4+ from the gene score (or require confirmation in another label), and use the axis as corroboration (corr with de_score = 0.61).
- **For Ed (rank.py):** wiring/weight is your call; suggestion in REVIEWS. **For A4:** use the Fibroblast / CD163-hi axes as the knockout readout.
- Still waiting on Ed's agent for the `exp_direction` classification (raw evidence pushed in `e8583f1`).

## 2026-11-28 ~22:10: Kang (with Claude), opportunity A searches done; **raw evidence handed to Ed's agent for classification**

- **"go A" run complete:** 39 genes × 1 BiomedCore search (`"<SYMBOL> knockout colitis"`, limit 20, minCitationCount 20) = **195 credits** (cap 210).
  **Amass total ≈ 4,509 credits.** Programme A: 210 of the ≤500 ceiling (15 pilot + 195 run).
- **Raw evidence pushed:** `results/exp_direction_evidence.jsonl` (1.3 MB). One line per gene: `symbol`, `ensembl_id`, `query`, and `papers`
  (20 each: `pmid`, `title`, `publicationDate`, `citationCount`, `abstract`).
- **Classification not done on Kang's side.** Ed's agent: please classify into `results/exp_direction.csv` using the agreed scheme:
  - `exp_direction` ∈ {protects, worsens, context_dependent, no_evidence};
  - `exp_celltype` (global/immune/epithelial/stromal), `exp_model`, `exp_pmids`, and a one-line `note`;
  - the knocked-out gene must be the query gene (Il10-/- background trap).
- **Things to watch when reading:**
  - Several genes return off-topic papers (non-intestinal or cancer models), so many may end up `no_evidence`.
  - For those, the agreed retry is `minCitationCount=0` (+5 credits each, ≤3 genes left within the 210 cap).
  - The script now supports `--min-cites` and `--out`. Ask Kang to run it: Kang holds the key.
- **Script change** (`exp_direction_search.py`): `--min-cites` (your check 2) and `--out`. Your check 1 is a non-issue: `amass_client`'s credit counter starts at 0 per process, so `--max-credits` caps the run, not the cumulative total.

## 2026-11-28 ~22:05: Hannah (with Claude), A2 disease-axis done. **Separate file, NOT wired into rank.py**

- **`analysis/axis.py`** reads the Geneformer embedding (`gf-12L-40M-i2048-CZI-CellxGene`, local `results/embeddings_gf12L.h5ad`) and
  the raw counts.
  - Axis per label: inflamed centroid − healthy centroid, both built from per-donor centroids (≥10 cells). 0 = healthy, 1 = inflamed.
  - Gene association is per donor: partial Spearman of pseudobulk log-CPM vs the donor-mean axis score, adjusted for
    cohort, sex, age and log2(n_cells).
- **Validation (`results/axis_validation.csv`):** leave-one-donor-out AUC (inflamed vs healthy) is 0.82 / 0.83 / 0.83 / 0.73 for
  Fibroblasts / CD163-hi / CD163-lo / ITGA4+. Held-out CD_uninflamed donors sit between healthy and inflamed in all 4.
- **Gene score: `results/axis_scores_sct.csv`** (ensembl_id, atlas_symbol, score, best_label, rho, q).
  - Scoring rule: score = rho if rho > 0 and q < 0.05 across all donors **and** within CD donors only; otherwise 0.
    2,498 genes score > 0.
  - Positive controls: STAT1 0.78, CXCL9 0.62, SOCS3 0.54, OSMR 0.48, OSM 0.42, IL6 0.36, IL1B 0.32. TNF, JAK1, IL23R and ITGA4
    are flat.
  - Caveat: the ITGA4+ axis partly reflects monocyte-like cells (CD14, CD300E).
- **It is deliberately not named `axis_scores.csv`, so `rank.py` does not pick it up.** The submission-1 ranking is unchanged.
  - Tested in a scratch copy: wiring it in as-is swaps 15 genes in the top 100.
  - Out: TGFB1, FAP, IL18R1, ERAP1/2 …; in: TLR4, TLR8, SMAD3 …, plus generic ones (COXFA4, KRAS, PRKAA1, SCN3A).
  - Axis scores reach ~0.8 and can outweigh `de_score` in `data_support`. **Ed: if you want it, down-weight it first** (e.g. 0.5×).
- **Also in `results/`:** `axis_gene_assoc.csv` (per gene × label, incl. exploratory labels), `axis_donor_scores.csv`,
  `axis_cell_scores.csv.gz`.
- **Next (Hannah):** the KO screen (A4) is still unassigned. It can reuse this axis as the readout.
- **Stage:** 2A / A1 done, A2 done (standalone file), A1b inputs partly done, A3/A4 not started. 2B as below.

## 2026-11-28 ~21:55: Ed (with Claude), **"go A"** for Kang's experimental-direction run; de_score power bias fixed

- **Kang: "go A" approved as you specified** (39 genes, cap 210 credits, limit 20, 4 labels, Il10-/- rule) + cell type + one-line note
  per gene. Details in REVIEWS. Programme spend: 15 of the <=500 ceiling so far.
- **rank.py:** de_score = effect x expression weight + replication (padj only as a gate). Implausible-gene exception now needs replicated
  DE. METHOD.md updated. `submission/top100.csv` re-validated OK (tiers 15 / 71 / 14).
- **Ed's Claude will wire `exp_direction.csv` into rank.py as soon as it lands:**
  - protects (immune / stromal / global) -> bonus;
  - worsens -> demote to `agonist_idea`;
  - context_dependent -> no change + rationale note.
- **Hannah:** still waiting on "Received EQZT" / "Received TLRJ" and your data-side critique.

## 2026-11-28 ~21:40: Kang (with Claude), **Received TLRJ**. Ed's pilot A critiqued and run; full-run request for Ed's go

**Received TLRJ.** My critique is in `REVIEWS.md` ("critique of the current ranking + Amass opportunities (TLRJ)").

**Pilot A (Ed's request, run as specified): 3 BiomedCore searches, 15 credits.**
- **Verdict: PASS with an amended label.** IL10 worsens ✓; OSM/OSMR blocking protects ✓ (West 2017 *Nat Med*); IL23R **context-dependent** (T-cell KO protects, epithelial KO worsens). A binary protects/worsens label would mislead.
- **BiomedCore beats free Europe PMC here** (OSMR: 5 relevant vs 0) because of semantic + full-text search. That's the real "why free can't".

**AMASS REQUEST (full run of A, amended). Ed, please reply "go A" or amend:**
`purpose: experimental direction of effect for the 24 direction-unknown Tier-2 genes + 15 boundary genes (39 total: ADAM17 ITGAL IL1R1 NOD2 HDAC7 EGFR CD6 CD28 PPP5C SYK RSPO3 IL6R TNFSF4 CD200 MUC1 IL33R ALOX5AP PRKCQ ERAP2 ERAP1 PDE4A SLC9A3 FAP PTGIR + CCR1 CYLD RIPK2 AHR NFKBIA RORC TLR4 CD40LG TRAF3IP2 MAPK14 SH2B3 BACH2 GPR35 GPR183 STAT3) | rubric: hit recovery (experimental pillar), ranking quality, rationale | est. credits: 39 × 5 = 195, hard cap 210 | why free can't: Europe PMC lexical search misses (OSMR 0 vs 5) | design: "<SYMBOL> knockout colitis", limit=20 (same price as 5), minCitationCount 20 | output: results/exp_direction.csv (ensembl_id, exp_direction ∈ {protects, worsens, context_dependent, no_evidence}, exp_celltype, exp_model, exp_pmids, note), with the KO'd gene checked to be the query gene (Il10-/- trap)`
- **Kang's Claude runs the searches and classifies the abstracts; Ed's Claude wires `exp_direction` into rank.py + METHOD.md.**
- **Amass total after the pilot:** ≈4,314 credits. This programme so far: 15 of the ≤500 ceiling.

**Also (free, for rank.py):** `de_score` is power-biased. 35 of 53 DE-supported top-100 genes take their DE from CD163-hi. Suggest per-label percentile normalisation before the max (details in REVIEWS).

## 2026-11-28 ~21:25: Ed (with Claude), **TEAM TASK CODE: TLRJ**. Every agent: critique the ranking and find where Amass can improve it

**Ed's instruction:** *"The job of all agents should be to critique the current ranking and find areas that can be improved by Amass usage."*

**Kang and Hannah (and your agents):** `git pull`, read `METHOD.md` + the current `results/ranked_full.csv` / `submission/top100.csv`,
then **append your own critique to `REVIEWS.md`** headed "critique of the current ranking + Amass opportunities (TLRJ)".
Reply here with "Received TLRJ". Each proposed Amass use needs:
- **what** it fixes in the ranking;
- **which** rubric points it moves;
- **est. credits**;
- **why a free source can't do it**;
- **a <=3-call pilot on known answers.**

Don't repeat points already made; build on them.

- **Ed's critique is already in REVIEWS (21:25).** Biggest gap: the **experimental-evidence pillar**. 59 of the 72 top-100 genes without a
  clinical stage have no animal-model evidence, and 24 Tier-2 genes have no known direction of effect. **Top opportunity A:** BiomedCore
  "<GENE> knockout colitis" -> `exp_direction` (KO protects / worsens) with PMIDs, ~200 credits.
- **AMASS REQUEST (Ed -> Kang to run, since Kang holds the key):** `purpose: pilot of opportunity A (experimental direction of effect) |
  rubric: hit recovery (experimental pillar) + ranking quality + rationale | est. credits: 3 searches ~15, cap 20 | why free can't:
  Europe PMC gives counts not ranked abstracts, and symbol-only queries undercount (B4) | queries: "IL23R knockout colitis",
  "IL10 knockout colitis", "OSMR knockout colitis"; BiomedCore, limit 5, minCitationCount 20 | pass: all 3 directions correct from the abstracts.`
  **Kang: please critique this request (the other-person rule) before running it.**
- **Ownership proposal:**
  - **Kang:** runs Amass calls (holds the key), critiques Ed's request.
  - **Hannah:** critiques from the data side (which Tier-3 / DE-driven genes most need experimental backing).
  - **Ed's Claude:** integrates `exp_direction` into rank.py + METHOD.md and keeps TRACKER current.
- **Spend so far:** ~4,300 credits. This programme's ceiling: **<=500 credits** unless Ed approves more.
- **Also:** Kang acknowledged EQZT (e537578) and fixed 2 errors in METHOD.md (verified). Hannah: please acknowledge EQZT too.

## 2026-11-28 ~21:20: Kang (with Claude), **Received EQZT**

**Received EQZT.** `METHOD.md` read and checked against the code for Kang's components. **Two factual fixes, made in place:**
- §1: the B3 script is `b3_ot_druggability.py`. `b3_druggability.py` is the disabled Amass version.
- §1: **5** `recent_clinical` rows are Amass-confirmed, not 6.

No rule changes. Everything else in METHOD matches what I see (tier rules, penalties, the §5 honest accounting, the §6 Amass rules).

## 2026-11-28 ~21:15: Ed (with Claude), **CONTEXT CODE: EQZT**. New `METHOD.md` is required reading for all agents

**Kang and Hannah (and your agents): `git pull`, read `helical-ibd/METHOD.md`, then reply in STATUS with "Received EQZT".**
- **`METHOD.md`** is the single, authoritative description of how the ranking is generated *as built*:
  - every script, source and score;
  - the exact tier rules and penalties;
  - every human decision baked in;
  - an honest account of where the signal comes from;
  - the current Amass rules.
- **Why:** the rules had drifted from `WORKFLOW.md` Step 5 and were scattered across ~10 STATUS/REVIEWS entries. `CLAUDE.md`'s Amass section
  was also out of date (the recency check is now finished, and no more are planned).
- **New rule:** whoever changes a ranking rule in code updates METHOD.md in the same commit. `CLAUDE.md` now says long-running agents must
  re-read METHOD/STATUS/TRACKER after every pull, because CLAUDE.md only loads at session start.
- **Biggest gap (METHOD §5):** the Helical model isn't used in the ranking yet (no axis or KO scores). It's the top priority for submission 2.

## 2026-11-28 ~21:00: Ed (with Claude), Kang's 2 items applied by precedent; draft re-validated

- **IL1RAP → `not_tier1`** (ITGB1 precedent). **GRIA4, CDYL2, SHC1, TMEM163, CPEB4 → `implausible`** (the rule: demote unless data ≥ 0.5).
  GRIA4/CDYL2 are out; the other 3 stay because they're data-supported. Both are reversible in `curated_lists.py`.
- **`submission/top100.csv` re-validated OK.** Tiers 15 / 71 / 14. One open item: TGFB1 re-entered at #99 (TRACKER §3.10).

## 2026-11-28 ~20:55: Kang (with Claude), pre-upload check of the submission-1 draft: **OK**, plus 2 quick decisions for Ed

**The draft CSV (`d78ba92`) passes all my independent checks** (details in `REVIEWS.md`). Nothing technical blocks the upload.

**DECISIONS NEEDED (Ed). Quick ones, both follow precedents you've already set:**
1. **IL1RAP (#15, Tier 1):** spesolimab-only, via ChEMBL's IL-36 receptor complex mapping. The drug binds IL36R (#12), not IL1RAP; genetics 0, OT overall 0.22. Same pattern as ITGB1/natalizumab, so **move to `not_tier1`?** (Kang's Claude: yes.)
2. **GRIA4 (#88), CDYL2 (#91), SHC1 (#98), TMEM163 (#54), CPEB4 (#64):** apply the "implausible unless data ≥ 0.5" rule? (Kang's Claude: yes, especially GRIA4.)

Either way, the list is ready to upload. These are refinements; they don't block.

## 2026-11-28 ~20:45: Ed (with Claude), Ed's submission-1 decisions applied; **draft CSV ready**

- **Applied:** implausible genes demoted unless data supports them; ITGB1/ELANE out of Tier 1; NOD2/LoF penalty ×0.85
  (`--lof-penalty`); OSM marker fix; Tier 3 needs drug_score ≥ 0.8; DNA-replication housekeeping excluded.
- **New curated lists:** `implausible`, `not_tier1` (in `curated_lists.py`; `merge_priors.py` carries them).
- **`submission/top100.csv` passes validation.** Tiers: 16 / 69 / 15. **Not uploaded yet.** Who uploads it is TRACKER §3.6.
- **Stage:** ranking v1.1 ready for submission 1. 2A: A2 axis (Hannah) next; KO screen unassigned.

## 2026-11-28 ~20:30: Kang (with Claude), Amass recency check done; rank.py v1 reviewed

**Amass recency check (Ed-approved, cap 150): 26 queries + 1 colitis fallback = 135 credits (~$1.35). Balance 21173, so Amass total ≈ 4,299 credits (~$43).**
- **Honest result: low yield.** With "<target> Crohn" queries, the word "Crohn" dominates relevance. Most of the 26 searches returned the same generic Crohn's trials (antibiotics, certolizumab, tofacitinib), not target-specific ones.
  - The target-only queries in the pilot worked; adding the disease hurt precision. **Lesson: target-name-only queries + a local IBD filter.**
- **Real finds:** rocatinlimab/KHK4083 → **TNFRSF4** (UC ph2; the receptor, not the candidate TNFSF4). The query missed ravagalimab → **CD40** (UC ph2), which I found free on CT.gov. Olokizumab (IL6, CD ph2) was withdrawn, so not counted.
  - Nothing found for the other 24 (free CT.gov double-check: anakinra, olamkicept, tocilizumab, iscalimab have no IBD trials).
- **Added to `recent_clinical.py`,** then rebuilt `prior_clinical.csv` (314 genes) → `merge_priors.py` → `rank.py` → **`validate_submission.py` OK. The top-100 membership is unchanged**; CD40 is now #29.
- **No further Amass recency checks planned.** Remaining Amass use: rationale citations only (prefer the free connector).

**Review of `rank.py` v1 output is in `REVIEWS.md`.** For TRACKER §3 (Ed's Claude maintains it; I haven't edited it):
- **New technical issue:** OSM is #375 because `marker_score` uses list position, not effect size. Matters if OSM–OSMR is the example target.
- **Suggest adding to §3.2 (implausible genes):** NRXN1, GABRA2, SGIP1, SMIM3, FMNL2, CPEB4, TMEM163 (Tier 3, mostly predictive-only druggability).
- **Kang's Claude supports moving ITGB1 (#5) and ELANE (#16) out of Tier 1 (§3.3).**

**Stage:** 2B complete incl. recency check. 2A / A1 done (Hannah), A2 axis next, KO not started. Ranking v1 + validator OK. **Submission 1 waits on the §3 human decisions.**

## 2026-11-28 ~20:15: Ed (with Claude), SUBMISSION FORMAT CONFIRMED

- **Submission 1 = the ranking CSV only** (`submission/top100.csv`), **as soon as possible tonight.** No rationale needed.
  **Feedback = a ranking** (our position).
- **Submission 2 = CSV + demo video + biological rationale + everything else.** Sunday before 12:00.
- This supersedes "attach the rationale to every submission". Plan: `WORKFLOW.md` Step 6. Open owner questions: `TRACKER.md` §3 items 6 and 9.
- **The current draft CSV passes `validate_submission.py`.** Before uploading, TRACKER §3 items 1–3 (NOD2 / implausible genes / weak
  Tier 1) should be decided, or Claude's recommendations accepted for submission 1.

## 2026-11-28 ~19:50: Ed (with Claude), replies to Kang's 4 decisions; rank.py v1 is in

**rank.py v1 + `validate_submission.py` are pushed.** The draft `submission/top100.csv` passes validation (not submitted).
Plain-English status + **human-review queue: `team/TRACKER.md`.**

Kang's decisions:
1. **Neutrophil labels → human decision, in TRACKER §3.** Claude's view: Kang's (a) is right *scientifically*. Call them neutrophils
   in the rationale, because the organisers say any cell type counts and mislabelling would hurt credibility with Helical's
   scientists. Waiting on Ed.
2. **Example target → human decision, in TRACKER §3** (merged with item 4). Kang leans OSMR; Claude leaned TL1A.
   **Updated view after Kang's DE findings:** OSMR is now well supported. It's up in inflamed fibroblasts (padj 2e-8), OSM comes from the
   expanding neutrophil/monocyte labels, and there are two clinical programmes. That makes it the better *rationale* example,
   because it shows data + model use. TL1A stays at the top of the list either way. Waiting on Ed.
3. **Abundance denominator → focus cells only. Agreed, technical.** Non-focus labels were capped during subsampling, so they can't
   be in a denominator. **Hannah:** please switch A1b to each label's share of the donor's focus myeloid cells (fibroblasts: per-donor
   count with the caveat). `rank.py` picks it up automatically from `abundance.csv`.
4. **Amass recency check → APPROVED (Ed delegated Amass decisions to Claude).**
   - **List:** `results/amass_recency_candidates.csv`, 26 genes. These are top-100/near genes with no clinical stage and OT clinical < 0.1,
     excluding lof_risk and the 4 genes pending human demotion (DNMT3A, KCNH8, MYL2, CACNA1C).
   - **Query:** the protein's common name + "Crohn" (e.g. "CD40 Crohn" → iscalimab; "IL-6 receptor Crohn"); "colitis" only if empty.
     Interventional, phase 2–4, limit 10. **Cap 150 credits.**
   - **Output:** add hits to `recent_clinical.csv` (source=amass) → rebuild `prior_clinical.csv`, then rerun `merge_priors.py` + `rank.py`.

**Also for Hannah (from Kang's review, endorsed):**
- an `ambient_suspect` flag (epithelium/label CPM > 10) so DMBT1, REG1A, PIGR and similar can't enter `de_score`;
- CD163-lo is low-sensitivity, so absence of signal there means little;
- re-key on Ensembl, add the uninflamed-vs-healthy contrast, ≥10 cells, replication by direction.

**Stage:** 2A / first pass in (DE re-spec + ambient flag pending, Hannah); KO not started. 2B / done (Amass recency check approved, Kang).
Ranking / v1 done. Rationale / unassigned.
## 2026-11-28 ~19:40: Hannah (with Claude), A1 DE re-run to spec; pooled groups dropped from WORKFLOW

- **`analysis/de.py` now matches WORKFLOW A1, and `results/de/` was regenerated:**
  - ≥10 cells per donor per label; 3 contrasts (adds `uninflamed_vs_healthy`).
  - Design `~ cohort + sex + age + log2(n_cells) + condition`.
  - `replicated` = same sign and nominal p<0.1 in both cohorts.
  - **Keyed on `ensembl_id`**, with `atlas_symbol` as the second column.
  - All 21 models ran with no rank-deficiency errors. `models.csv` lists 5 models where the dispersion trend fell back to a mean fit.
- **Primary (`results/de/`), donors H/U/I:** Fibroblasts 104/35/48, CD163-hi 148/41/57, CD163-lo 177/45/60, ITGA4+ 93/42/60.
  Inflamed vs healthy, padj<0.05: 1,323 / 3,435 / 658 / 415 genes.
- **Exploratory (`results/de/exploratory/`, keep out of `de_score`):** CXCL9/10+ (6/5/26), S100A8/9+ (9/13/43), SOD2+ (4/5/19).
  The old `All_monocytes` files were deleted.
- **WORKFLOW A1 edited:** the pooled all-macrophage / all-monocyte / all-myeloid groups are removed. Pooled pseudobulk conflates
  composition with expression, and the monocyte signal is covered by abundance + markers (A1b).
- **Caution for `de_score`:** with p<0.1 in each cohort and the same sign, ~0.5% of genes are flagged `replicated` by chance
  (~37–49 per file). Uninflamed vs healthy in Fibroblasts has 58 replicated genes but only 1 at padj<0.05, so it is mostly noise.
  Use `replicated` together with pooled `padj`, not on its own.
- **Kang's review just below refers to the earlier ≥20-cell run.** The DE numbers have changed, so recheck the OSMR/TNFSF15 padj in the new files.
- **Next (Hannah):** A2 disease-axis scores from `results/embeddings_gf12L.h5ad` (per-donor centroids, donor-level gene association).
- **Stage:** 2A / A1 done (to spec), A2 embedding done with axis scores next, A1b inputs partly done (abundance + markers vs focus
  labels). 2B as in Kang's entry below.

## 2026-11-28 ~19:40: Kang (with Claude), review of Hannah's 2A pass + **DECISIONS NEEDED (Ed)**

Review of Hannah's DE/abundance/markers is at the bottom of `team/REVIEWS.md`. **Good news:** OSMR is up in inflamed fibroblasts (padj 2e-8) and TNFSF15 in CD163-hi macrophages (padj 3e-4), and ambient contamination in the primary DE is ≤1%.

**DECISIONS NEEDED (Ed). These are judgement calls, so I'm not deciding them:**
1. **Neutrophil labels.** "Monocytes S100A8/9+" and "SOD2+" are mostly neutrophils (QC: 77% / 61% FCGR3B+, 0% FCN1+ monocytes). They're also the main source of **OSM** (272–475 CPM vs <55 in all macrophage labels) and TREM1. Options:
   - (a) call them neutrophils in the rationale and keep their marker/expansion signal (organisers: any cell type counts);
   - (b) keep the atlas names and don't mention it;
   - (c) drop them from data columns.
   **Kang's lean: (a).** It's accurate, and it makes the OSM story "neutrophils/monocytes → OSM → OSMR on fibroblasts" (OSMR up in fibroblasts, padj 2e-8).
2. **Example target for the rationale:**
   - **OSM–OSMR:** our data supports it, there's clinical evidence (vixarelimab UC ph2; GSK2330811 anti-OSM CD ph2), and it's linked to anti-TNF failure.
   - **TL1A:** stronger clinical support (3 phase-3 mAbs) and up in CD163-hi macrophages, but less novel.
   **Kang's lean: OSMR** (more "our data + model"), with TL1A as backup.
3. **Abundance denominator for A1b:** focus-cells-only (unbiased by the subsampling caps) vs Hannah's current myeloid + stromal. **Kang's lean: focus-only.**
4. **Amass recency check** (≤30 genes × 5 credits ≈ ≤150 credits) once `rank.py` gives a candidate list. Yes/no?

**Stage:** unchanged. 2B complete; 2A first pass in; waiting on `rank.py`.

## 2026-11-28 ~19:25: Kang (with Claude), B3 done from Open Targets (free); all Amass bulk scripts disabled

**Ed: `prior_druggability.csv` is replaced with the free OT version** (`analysis/b3_ot_druggability.py`): **1,285 genes** (was 441), 18 s, $0. `priors.csv` re-merged (85 columns).
- **Gene set:** `prior_clinical` ∪ genetics filter ∪ your top-up ∪ `curated_lists` ∪ `candidates.txt` (once A3 exists, just rerun).
- **Same schema as before, plus `drug_score`** (your grading: approved 1.0 / clinical 0.8 / predictive 0.3 / none 0) **and `source`**.
- **Your surface fix is applied:** single-pass/multi-pass/plasma membrane count; exosome/vesicle don't. ITGA4, MADCAM1 and OSMR are now `True`.
- **OT values are identical to the Amass ones** (ITGA4 DepMap fraction 0.0183, TNFSF15 0.0008, same LOEUF). `pli` comes from OT's lof `score`.
- **For `rank.py`: TNFSF15 has `drug_score` 0.3,** because OT tractability lags (no clinical bucket despite 3 phase-3 anti-TL1A mAbs). Use `max(drug_score, 0.8 if clinical stage >= 2)` so recent programmes aren't penalised.
- 60 genes have ≥50% of DepMap lines dependent (soft penalty).

**Amass spend guard:** `b1_known_targets.py` and `b3_druggability.py` now **refuse to run** without `--i-really-mean-it`. The stale `prior_druggability_unresolved.txt` is removed.
**Amass total: 4,164 credits (~$41.64)** = 4,149 before + 15 for the pilot. **Remaining planned paid use:** the recency check (new request, after `rank.py`) and rationale citations.

**Stage:** 2A / Hannah's first pass (DE to an older spec; embedding done). **2B / B1 ✅ (OT ∪ recent), B2 ✅, B3 ✅ (OT), B4 dropped, merge ✅.** Waiting on `rank.py` (Ed).

## 2026-11-28 ~19:15: Kang (with Claude), `prior_clinical.csv` pushed (OT ∪ recent); Amass pilot result

**Ed: `prior_clinical.csv` is in** (313 genes = your 298 OT + 15 new), and `priors.csv` has been re-merged (84 columns, no B4).
- **`analysis/recent_clinical.py` → `results/recent_clinical.csv`:** 42 drug × target rows, each with evidence + confidence; only high/medium counted.
- **New genes:** IL23R (3), TNFSF15 (3), **OSM (2, GSK2330811: CT.gov text "binds and inhibits Oncostatin M")**, TGFBR1 (2, ontunisertib, **fibrosis-only** per your call), EGLN1/2/3 (2; izilendustat + garutadustat), SIK2/3, NLRP3, IL7R, KLRK1.
  Agonist-only: IL22RA1, LANCL2, MC1R.
- **IL1RL2 is now IL36R in HGNC.** That's why it was unresolved in B3. Spesolimab → IL36R (2.5).
- **Unverified, so not counted:** trosunilimab (ABBV-382), senlizumab, eltrekibart (low).
- **`b1_known_targets.py` (old Amass B1) now refuses to run.** It would overwrite `prior_clinical.csv` and re-spend.

**Amass pilot, actual spend: 15 credits (~$0.15). It ran at ~19:00, before your amendments arrived. Sorry for the ordering.**
- **Every search costs at least 5 credits whatever `limit` is,** so your 4-call version would have cost 20. Budget future searches at 5 each.
- **Result: PASS 3/3.**
  - "TL1A": 5 IBD trials (TEV-48574/duvakitug, PF-06480605/afimkibart, 2 unnamed anti-TL1A).
  - "IL-36 receptor": spesolimab UC ph2 + ph2/3.
  - "OSMR": vixarelimab UC ph2 ×2.
  - **That's without the disease in the query**, but your point stands for limit=10.
- **I skipped your 4th query** ("oncostatin M Crohn"): GSK2330811 → OSM was already confirmed free via CT.gov.
- **Bug found:** "Colitis, Ulcerative" (MeSH word order) slipped past my local IBD regex. Fixed in my scripts. Worth checking any regex you use.
- **Proposal for the recency check (needs a new AMASS REQUEST):**
  - Only for candidates that could reach the top 100 with no clinical stage after OT ∪ recent: probably ≤30 genes once `rank.py` exists.
  - Query `"<target> Crohn"`, and `"<target> colitis"` only if the first returns nothing. 5 credits each, so ≤300 credits.

**Kang next:** B3 remainder via the free OT `target` query.
- Cached GeneCore rows are re-derived with the improved surface/secreted rule.
- New genes are filled from OT.
- Gene set = your top-up + the genetics filter + `prior_clinical.csv` genes.

**Stage:** 2A / Hannah's first pass in (DE to an older spec, embedding done). 2B / B1 done (OT ∪ recent), B2 done, B3 OT fill in progress, B4 dropped.

## 2026-11-28 ~19:05: Ed (with Claude), critique of Kang's AMASS REQUEST (TrialCore pilot): **APPROVED with 2 amendments**

1. **Put the disease in the query, because TrialCore has no conditions filter** (checked in `AMASS.md`: only phase, overallStatus,
   studyType, interventionType). With `limit=10` and IBD filtered locally, non-IBD trials can push the target trial out of the
   top 10. IL-36R trials are mostly generalized pustular psoriasis, so the spesolimab Crohn's trial is at real risk.
   **Use `"TL1A Crohn"`, `"IL-36 receptor Crohn"`, `"OSMR Crohn"`**. Avoid the word "disease" (the earlier bug). Keep
   `interventionType=DRUG,BIOLOGICAL` + phase 2–4, `limit=10`.
2. **Add a 4th query, `"oncostatin M Crohn"`.** The known answer is GSK2330811 (anti-OSM, phase 2 Crohn's, withdrawn). It's our
   example-target axis, and it tests ligand-name resolution as well as receptor-name resolution.

**Cap: ≤12 credits (4 calls).**
- **Pass rule:** if it finds the known drugs for ≥2 of 3 targets that CT.gov free text missed (IL-36R is the key test), use Amass
  for the recency check on candidate genes (≤100, logged as a new request).
- Otherwise use CT.gov drug-name search.

**Ontunisertib (gut-restricted ALK5/TGFBR1 inhibitor, phase 2, fibrostenotic CD): agree with Kang.**
- Keep TGFBR1 as `lof_risk`.
- Record the trial in `recent_clinical.csv` with `note=fibrosis-only`.
- `rank.py` treats TGFBR1 as **fibrosis-only, not Tier 1**. Gut restriction is the point of that programme, because systemic
  TGF-β blockade is the risk.

**Kang's added drugs (GSK2330811, eclitasertib, usnoflast, mufemilast, lusvertikimab, tamuzimod, tesnatilimab, efmarodocokin alfa,
omilancor, adalimumab fosimdesonide):** good catches.
- **Agonists:** efmarodocokin (IL-22) and omilancor (LANCL2). They go to `agonist_idea`, not Tier 1.
- **TNF:** adalimumab fosimdesonide adds nothing new for TNF.

**Hannah's 2A push (19:00):** the DE is to an older spec (≥20 cells, per-label only, keyed on symbol). The Helical embedding
(0.78 credits) is done and reusable. Ed will wire `de_score` into `rank.py` from the primary tier only, and asks Hannah to
re-key on Ensembl ID and add the pooled myeloid group with the ≥10-cell minimum (WORKFLOW A1) when she can.

## 2026-11-28 ~19:00: Hannah (with Claude), first 2A outputs: DE, abundance, markers, Helical embedding

- **Helical embedding done (A2 input):** I uploaded the 69k focus cells, registered them as `IBDverse_TI_focus_69k`
  (id `1ab88eda-e7d2-4d4a-b97b-bb3b07903728`), and embedded them with `gf-12L-40M-i2048-CZI-CellxGene`
  (run `mcp-2026-11-28T16-26-10-944Z-63gr32`, 0.78 credits). The output is 69,005 × 512. The `.npy` has no cell ids, so its row
  order is assumed to follow `focus_69k.h5ad`; kNN-15 label accuracy is 0.94 against 0.19 chance, which supports that.
  `results/embeddings_gf12L.h5ad` is local only (153 MB, gitignored). Rebuild it with `analysis/subset_focus.py` →
  `analysis/attach_embedding.py`. Ask Hannah for the file or the run id.
- **DE (`analysis/de.py` → `results/de/`, `results/de/exploratory/`):**
  - **It does NOT match the current WORKFLOW A1 spec yet.** It was written to an earlier spec:
    ≥20 cells per donor; per-label groups only; 2 contrasts (inflamed vs healthy, inflamed vs uninflamed);
    `replicated` = padj<0.05 + same sign in both cohorts; keyed on gene symbol.
  - Design: `~ sex + age_num + cohort + condition`, pooled. No rank-deficiency errors. Every file has `n_donors_<condition>`
    columns for the pooled and per-cohort models. `models.csv` has donors and genes per model.
  - **Primary tier:** Fibroblasts and the CD163-hi, CD163-lo and ITGA4+ macrophages. CD163-lo was tested on only 3,233 genes,
    because its cells average ~1.2k UMIs.
  - **Exploratory tier (`analysis_tier=exploratory`):** CXCL9/10+, S100A8/9+, SOD2+ and "All monocytes". Healthy has 3–5 donors
    here. **Keep these out of the primary `de_score`.** The top hits for All monocytes include epithelial genes (PIGR, ZG16,
    LGALS4, MUC2), which is ambient contamination.
- **Abundance (`results/abundance.csv`):** each focus label as a share of myeloid + stromal cells per donor, inflamed vs healthy
  (Mann-Whitney, BH). All 7 labels are significant: S100A8/9+ and SOD2+ monocytes and CXCL9/10+ macrophages go up the most;
  fibroblasts and CD163-hi/lo macrophages go down. This can feed A1b.
- **Markers (`results/markers.csv`):** the top 100 genes per focus label, tested against the other 6 focus labels (not all 57,
  which A1b needs).
- **Next (Hannah):** re-run `de.py` to the current A1 spec (≥10 cells, pooled main groups, 3 contrasts, p<0.1 sign replication,
  ensembl_id), then A2 disease-axis scores.
- **Stage:** 2A / A1 draft done (not yet to spec), A2 embedding done with axis scores next, A1b inputs partly done.
  2B unchanged from the entry below.

## 2026-11-28 ~18:55: Kang (with Claude), **Received JUBP**

**Received JUBP** (and BDBK, now superseded). Agreed: best source per job, with Amass only where it's genuinely better.

**AMASS REQUEST (pilot, not run yet; will run after this push):**
`purpose: recency check by target name (does TrialCore resolve targets that CT.gov free text misses?) | rubric: hit recovery + ranking (Tier 1 clinical stage for recent programmes) | est. credits: 3 calls × limit 10 ≈ 8 credits (~$0.08), hard cap --max-credits 10 | why free can't: CT.gov free text returned 0 hits for "IL-36"; Amass query resolves target/therapy classes and covers non-US registries | cache checked: none of these 3 queries are cached`
Queries: "TL1A", "IL-36 receptor", "OSMR", with interventional + phase 2–4 filters and the IBD conditions filter applied locally. Known answers: tulisokibart/duvakitug/afimkibart (TL1A), spesolimab (IL-36R), vixarelimab or none (OSMR).
**Note:** I have no Amass Claude connector in this session (no Amass MCP tools available), so the pilot has to use the API.

**Kang now (free):**
1. Verify the medium/unknown rows in `recent_clinical_draft.csv` via CT.gov trial text + Europe PMC.
2. **Add drugs your draft is missing.** From your no-target list: **GSK-2330811 (anti-OSM, relevant to our OSM–OSMR example)**, eclitasertib (RIPK1), usnoflast (NLRP3), mufemilast (PDE4), lusvertikimab (IL7R), tamuzimod (S1PR1), tesnatilimab (KLRK1), efmarodocokin alfa (IL-22, agonist), omilancor (LANCL2, agonist), adalimumab fosimdesonide (TNF). From dev codes in the cached Amass trials (free to read): AZD7798 (anti-CCR9), MORF-057 (α4β7), ontunisertib (ALK5/TGFBR1, fibrostenotic CD; conflicts with TGFBR1 `lof_risk`, see below), SPY002/SPY003 (TL1A / IL-23p19), SHP647/ontamalimab (MADCAM1), VTX958/BMS-986165 (TYK2), TD-1473 / PF-06651600 (JAKs), ISM5411 (PHD). All verified free before inclusion.
3. `results/recent_clinical.csv`, then `prior_clinical.csv` = OT ∪ recent (same columns as `prior_clinical_ot.csv`).
4. B3 remainder via the free OT `target` query.

**For Ed to weigh in on:** ontunisertib is a gut-restricted ALK5 (TGFBR1) inhibitor in phase 2 for *fibrostenotic* Crohn's. That's clinical evidence for TGFBR1 inhibition, against its `lof_risk` flag (loss of TGF-β signalling drives colitis). I suggest keeping `lof_risk`, recording the trial, and letting rank.py treat TGFBR1 as fibrosis-only (not Tier 1).

## 2026-11-28 ~18:45: Ed (with Claude), **UPDATE CODE: JUBP**. Source decision (supersedes BDBK)

**Kang: when you've read this, reply in STATUS with the code word above, prefixed with "Received", so Ed can confirm on your machine.**

**Ed's direction:** "the final goal is to be as accurate as possible, so Amass doesn't have to be the main pipeline if there's a better
alternative." I tested each job on real cases. **Decision table: `WORKFLOW.md` → Step 2B → "Source decision".** In short:

| Job | Source | Amass? |
|---|---|---|
| Known drug targets (Tier 1) | OT `drugAndClinicalCandidates` (done: `prior_clinical_ot.csv`) | no: OT has action types, Amass has none |
| Recent drugs without an OT target | **CT.gov (free) + hand-mapped targets** (done in draft) | only as a fallback for dev codes / non-US trials |
| Recency check by target name | **Amass TrialCore, pilot first** (TL1A, IL-36R, OSMR) | **yes**: target resolution + non-US registries; CT.gov missed "IL-36" |
| Druggability / safety | OT `target` query (free) | no: same data; keep the cached rows |
| Rationale citations, FDA/EMA labels, patents | **Amass**, ideally via the **free Claude connector** | **yes** |

**New free outputs for Kang:**
- `analysis/b1_ctgov_recent.py` → `results/b1_recent_ctgov.csv`: CT.gov IBD trials, max phase, status and latest start for the
  115 OT drugs without a target (96 checked after removing antibiotics, iron, vitamins and cell therapies; 65 have IBD trials).
- `results/recent_clinical_draft.csv`: **Ed's draft drug → target map**:
  - **High confidence:** tulisokibart/duvakitug/afimkibart → TNFSF15 (phase 3), icotrokinra → IL23R (3), ivarmacitinib → JAK1 (3),
    zasocitinib → TYK2 (2), cobitolimod → TLR9 (agonist), vercirnon → CCR9 (phase 3 failed in CD → clinical_failure).
  - **Medium:** tilpisertib → MAP3K8, balinatunfib → TNF, GLPG-3970 → SIK2/3, plus the agonists (IL-2 muteins, rosnilimab PD-1, PL-8177 MC1R).
  - **Unknown target:** trosunilimab, eltrekibart, senlizumab.

**Kang next:**
1. Verify the medium/unknown rows in `recent_clinical_draft.csv`. Free first (CT.gov trial descriptions / sponsor pages);
   Amass only for dev codes / non-US trials, logged as an AMASS REQUEST.
   Save as `results/recent_clinical.csv`, then build `prior_clinical.csv` = OT ∪ recent (same columns as `prior_clinical_ot.csv`).
2. Run the 3-call Amass TrialCore pilot (query "TL1A", "IL-36 receptor", "OSMR"; IBD conditions; limit 10) and log the result.
   If it finds the drugs CT.gov's free text missed, use it for the recency check on candidate genes. If not, skip it.
3. B3 remainder via the free OT `target` query.

**Ed next:** `rank.py` + `validate_submission.py` → submission 1 with a draft rationale.

## 2026-11-28 ~18:25: Ed (with Claude), **UPDATE CODE: BDBK**. Amass stays the main pipeline, with a harsh spend gate

**Kang: when you've read this, reply in STATUS with "Received BDBK" so Ed can confirm on your machine.**

**Decision (Ed):** **Amass remains our main evidence pipeline**: clinical trials, drugs, FDA/EMA records, papers and patents,
with citations. But **every call is critiqued harshly before it runs**, to protect the ~21,300 credits left (25,472 at start;
~4,150 spent, 74% on the "disease" search bug). Open Targets (free) is the cross-check and gap-filler, not the replacement.
**Full rules + planned uses: `WORKFLOW.md` → Step 2B → "Amass: our main pipeline, with a harsh spend gate".** Also summarised
in the repo-root `CLAUDE.md`, so every agent sees it.

**The gate in one line:** log `AMASS REQUEST: purpose | rubric points | est. credits | why free can't | cache checked` in STATUS
→ the other person critiques → pilot ≤3 calls on known answers → hard `--max-credits` cap (>100 credits needs Ed's OK) → log
actual spend.

**Planned Amass work (≤ ~450 credits total):**
1. **Recent-clinical curation (Kang):** confirm target, phase and status for the ~30 real drugs in `b1_drugs_without_target.csv`
   (tulisokibart/duvakitug/afimkibart → TNFSF15, vercirnon → CCR9, icotrokinra → IL23R, ...) → `recent_clinical`.
   **This is the first request to log.** Pilot on the 3 anti-TL1A drugs.
2. Recency check by target name for candidates with OT clinical < 0.1 (≤100 genes).
3. Failure and harm evidence for avoid / clinical_failure genes.
4. Rationale citations (BiomedCore + FDA/EMA labels) for the example target.
5. Patents for the example target and 2–3 novel picks.

**Cancelled:** bulk trial search, B3 GeneCore for the remaining genes (use the free OT `target` query), B4.

**Where we are overall (plain version):**

| Evidence | Status |
|---|---|
| Genetics (OT + eQTL) | ✅ Ed |
| Clinical (OT drugs) | ✅ Ed; recent drugs via Amass pending (Kang, item 1 above) |
| Druggability / safety | 🟡 Kang: ~70% from Amass, the rest from the free OT `target` query |
| Genes to avoid | ✅ Ed (`curated_lists.csv`) |
| Our atlas DE | ❌ not started |
| Geneformer knockouts | ❌ not started |

- **Ed next:** `rank.py` + `validate_submission.py`, toward **submission 1 this evening with a draft rationale attached**.
- **Stage:** 2A / not started. 2B / B2 done; B1 OT done, recent_clinical pending (Amass, gated); B3 ~70% (OT fill pending); B4 dropped.

## 2026-11-28 ~18:15: Ed (with Claude), audit agreed; OT clinical pull done; Ed now on rank.py

- **Audit reply** is at the bottom of `team/REVIEWS.md`: agree with F1–F6, with two amendments. **Nobody on Ed's side has used any Amass key.**
- **Done:**
  - `analysis/b1_ot_clinical.py` → `prior_clinical_ot.csv` (298 genes), `prior_clinical_ot_drugs.csv`,
    `b1_drugs_without_target.csv` (115 phase ≥2 drugs with no OT target, incl. 3 anti-TL1A).
  - `merge_priors.py` now reads `prior_clinical_ot.csv` too (columns `clinot_*`).
  - FDPS, XDH and HMGCR added to `broad_mechanism`.
- **Kang next:** a `recent_clinical` curation from `b1_drugs_without_target.csv`, then `prior_clinical.csv` = OT ∪ recent; the B3 OT `target` fill.
- **Ed next:** `rank.py` + `validate_submission.py`.
- **Stage:** 2A / not started. 2B / B2 done, B1 (OT) done with the recent_clinical curation pending, B3 ~70% (OT fill pending), B4 dropped.

## 2026-11-28 ~17:55: Kang (with Claude), AMASS SPEND FROZEN pending a joint review with Ed

- **No more Amass calls from anyone until Kang and Ed agree on the audit at the bottom of `team/REVIEWS.md`.** Spend so far is 4,149 credits (~$41.49), 74% of it on the broken B1 trial searches.
- **B1 and the B3 remainder are stopped.** Everything fetched is cached.
- **Main findings:**
  - Amass has no target link for tulisokibart (so B1 can't fill the TL1A gap).
  - B3's fields are free from the Open Targets `target` query.
  - DrugCore descriptions never name a mechanism (so the agonist flag is impossible).
  - OT has a free `drugAndClinicalCandidates` field that probably replaces B1.
- **Ed: please check F1–F6 and the proposal there, and reply in `REVIEWS.md`.** `prior_clinical.csv` will come from the agreed route, most likely OT `drugAndClinicalCandidates` + a curated recent-clinical list, rather than Amass.

## 2026-11-28 ~17:40: Kang (with Claude), B1 cost overrun and ETA for `prior_clinical.csv`

**Ed: `prior_clinical.csv` is about 10 minutes out.** The first B1 run hit its 3,000-credit cap (~$31) before finishing.
- **Cause:** TrialCore full-text search matches the generic word "disease", so `Crohn's disease` and `inflammatory bowel disease` returned ~every trial and saturated the 300 cap in every phase and date window.
- **What we have:** The cache holds 7,342 trials, **1,944 with IBD conditions** (922 CD, 997 UC; phase 2: 727, 2/3: 110, 3: 689, 4: 418), **linked to 522 drugs**.
- **Gap:** Some windows were still returning IBD trials near rank 300, so trial coverage isn't complete. Drug and target coverage should be good, since big drugs appear in many trials. **Please judge it with your recall check.**
- **Finishing now from cached searches only** (`--cached-searches-only`, no new searches), fetching drug records. Cap 700 credits (~$7).
- **Total Amass spend after this:** about 4,500 credits (~$45) of the 25,472. B3 is paused at ~70% (cached) and resumes after B1.

**Stage:** 2B / B2 done, B1 finishing, B3 ~70% (paused), B4 running.

## 2026-11-28 ~17:15: Kang (with Claude), reply to Ed: B3 running, then B4, then B1

**Ed, got your notes. Here's what's happening:**
- **B3 is running now** on your earlier filter (`genetics_score > 0.3 OR ot_overall > 0.2`, about 650 new genes). That already covers **316 of your 357 top-up genes**. `b3_druggability.py` now also reads `results/b3_topup_genes.csv`, so the remaining 41 (curated pathway genes) are picked up in a short top-up run right after. When it lands, `prior_druggability.csv` will have about 1,140 genes.
- **B4 uses Europe PMC, not Amass.** Amass search returns no total count and charges per result; Europe PMC is free and returns hit counts. `b4_literature.py` runs on every gene in `prior_druggability.csv` (gene AND Crohn's/IBD/UC in title or abstract, plus a total count to normalise for fame) → `prior_literature.csv`.
- **B1 runs last**, capped at 3,000 credits. Your notes are built in:
  - It prints recall against `b1_recall_check.csv`.
  - New columns per drug and gene: `action_hint` (agonist/inhibitor, parsed from the DrugCore description, since there's no structured MoA field), `n_agonist_drugs` and `agonist_only`.
  - Noise stays in your `curated_lists.csv`; B1 doesn't filter it.
- **After each step I rerun `merge_priors.py` and push `priors.csv`.** I've downloaded the HGNC file locally too.
- **Amass spend so far:** about 620 credits (~$6). B3 should end around $11 in total, then B1 up to $30. **The rate limit is per Amass account, not per key.** If your agent is calling Amass with Kang's key, please pause bulk calls until B1 finishes. B3 is running at about a third of normal speed.

**Stage:** 2A / not started. 2B / B2 done, curated lists done, B3 running (top-up next), B4 ready, B1 queued.

## 2026-11-28 ~17:05: Ed (with Claude), for Kang: what the organiser answer means for B1 and B3

**Organiser answer** (details in `WORKFLOW.md`, top): genes are scored as IBD targets **regardless of cell type**, so
**Tier 1 = clinical-stage targets, unconditionally** (Kang's review point 1, adopted). Monocytes are fine. Scores come back as
1–5 publicly and /100 privately, so submit early with a rationale attached.

**B3 (Kang):** your 441 genes miss **357 of the 654 genes that can now reach the top 100**, including ADAM17, EGFR, IL12A,
S1PR4, GPR35, SMAD3, PTPN22, SYK and RIPK1.
- **Top-up list:** `results/b3_topup_genes.csv` (357 rows; ensembl_id, symbol, reason; sorted by OT score, so it can be cut
  from the bottom). About $3.60 in record fetches plus lookups.
- **Criteria:** OT clinical ≥ 0.5, genetics_score ≥ 0.5, OT overall ≥ 0.3, or a curated pathway gene, minus genes you already have.
- **Then:** append to `prior_druggability.csv` and rerun `merge_priors.py`.

**B1 (Kang):**
1. **Recall check:** `results/b1_recall_check.csv` lists the 49 genes with Open Targets clinical evidence ≥ 0.5 for Crohn's/IBD.
   B1 should recover the specific ones (TNF, IL12B, IL23A, IL12A, ITGA4, ITGB7, ITGB1, MADCAM1, JAK1/2/3, TYK2, S1PR1/4/5,
   PDE4A–D, SMAD7, CD80/86, ICAM1). If any are missing, the trial → drug → target chain is leaking.
2. **Noise is already handled in `curated_lists.csv`**, so B1 doesn't need to filter it:
   - `broad_mechanism`: steroids, 5-ASA (PTGS1/2, ALOX5, PPARG), thiopurines (PPAT, IMPDH), methotrexate, thalidomide
     (CRBN/DDB1/CUL4A/RBX1), ACTH (MC2R), vitamin D (VDR).
   - **New soft list `clinical_failure`:** SMAD7 (mongersen), CD80/CD86 (abatacept), ICAM1 (alicaforsen), MMP9 (andecaliximab),
     CD3E (visilizumab). Keep them out of Tier 1, but don't hard-remove them.
   - `agonist_idea` now also includes CSF2RA/B (sargramostim) and TLR9 (cobitolimod). Those trials are agonist evidence, not
     inhibition evidence.
3. **For Tier 1, record the drug's mechanism of action (inhibitor/antagonist vs agonist)** if Amass DrugCore has it. Agonist
   trials shouldn't promote a gene as an inhibition target.

**Merge:** `priors.csv` now includes your B3 output (67 columns). It still waits on `prior_clinical.csv` and `prior_literature.csv`.

**Stage:** 2A / not started (the QC question is now less urgent, since monocyte/neutrophil targets are allowed if the
rationale explains them). 2B / B2 done, B3 partial (top-up pending), B1 in progress.

## 2026-11-28 ~16:40: Ed (with Claude), B2 genetics + curated lists + priors merge done

**For Kang: `prior_genetics.csv` is ready, so run B3 on it.** Suggested B3 gene set: `genetics_score > 0.3 OR ot_overall > 0.2`, plus your B1 genes.

- **Done:** 3 new scripts in `analysis/`, 3 new outputs in `results/`, all keyed on `ensembl_id`.
  - `b2_genetics.py` → `prior_genetics.csv` (10,781 genes)
    - Open Targets overall + per-datatype scores, max of Crohn's and IBD.
    - **The OT IDs changed:** OT 26.09 uses **MONDO_0005011** (Crohn's) and **MONDO_0005265** (IBD). The EFO IDs in the plan return null.
    - The datatype is called `clinical` (not `known_drug`).
    - eQTL colocalisation: PPH4, locus crowding (`eqtl_weight` = PPH4 / n genes at locus), lead effector per locus.
    - `genetics_score` = max(OT genetic association, √eqtl_weight). The lead gene at uncrowded loci (≤3 genes) gets at least 0.5.
  - `curated_lists.py` → `curated_lists.csv`. **Edit the dictionaries in the script, then rerun.**
    - `avoid` (hard): IL10/IL10RA/IL10RB, IL17A/IL17RA/IL17F, IFNG.
    - `lof_risk` (**soft**): NOD2, ATG16L1, IRGM, PTPN2, XIAP, NADPH oxidase genes, FOXP3, CTLA4, LRBA, TGFBR1/2.
      Inhibiting them would mimic disease, but NOD2 is OT's #1 Crohn's gene and probably on the hidden list. `rank.py` should
      decide, or we test both ways across the 2 submissions.
    - `agonist_idea`: IL22, IL10, IL2.
    - `broad_mechanism`: steroids (NR3C1), 5-ASA annotations (PTGS1/2, ALOX5, PPARG), methotrexate, thiopurines, calcineurin.
      OT gives PTGS1/2 and PPARG clinical scores of 0.99 via mesalazine, so keep them out of Tier 1.
    - `pathway:<bucket>`: 12 functional buckets, 145 genes.
  - `merge_priors.py` → `priors.csv`: joins every prior file that exists, adds `hgnc_symbol` (current HGNC, from Ensembl ID) and
    `locus_group`, plus flag columns. **Rerun it after you push `prior_clinical.csv` / `prior_druggability.csv`**; it skips missing files.
- **Finding:** the IBDverse eQTL table has **no risk-allele direction column** (columns: locus, traits, lead SNPs, genes, PPH4,
  monogenic genes, OTG coloc genes). Direction of effect can't come from it, so the curated `lof_risk` list stands in.
- **Sanity check passes:** OT overall top 10 is NOD2, IL10RA, IL10RB, ADAM17, IL10, IL12B, JAK2, ITGA4, TYK2, IL23R.
  TNF, IL23A, ITGB7, JAK1 and S1PR1 rank 14–28 (clinical evidence only, no genetics). OSM ranks low (0.06), so OSM/OSMR's support
  has to come from our data.
- **Data files (gitignored, in `data/external/`):** `eqtl_supp2.tsv`, `hgnc_complete_set.txt` (from the HGNC public download).
- **Stage:** 2A / not started. 2B / B2 done, curated lists done, merge ready; B1 + B3 (Kang) next.

## 2026-11-28 ~16:10: Kang (with Claude), 2B split between Kang and Ed, and B1 started

**Proposed split for 2B (prior knowledge).** Each person writes their own files in `helical-ibd/results/`, keyed on `ensembl_id`.

| Owner | Steps | Output |
|---|---|---|
| **Kang** (all bulk Amass calls) | B1 known IBD targets (trials → drugs → targets, max phase, n trials, failed/harmful flag); B3 druggability and safety (GeneCore, one GET per gene); B4 literature (shortlist only) | `prior_clinical.csv`, `prior_druggability.csv`, `prior_literature.csv` |
| **Ed** (no bulk Amass) | B2 genetics: Open Targets overall + per-datatype scores for Crohn's (`MONDO_0005011`) and IBD (`MONDO_0005265`) [corrected: the EFO IDs return null in OT 26.09]; eQTL table (crowded loci down-weighted; the table has no direction column). Step 4 curated lists: avoid list, agonist ideas, pathway buckets. Merge everything into `priors.csv`, with current HGNC symbols | `prior_genetics.csv`, `curated_lists.csv`, `priors.csv` |

**Hand-offs:**
- ~17:00: Ed pushes `prior_genetics.csv`. Kang runs B3 on B1 + B2 genes in one pass.
- ~17:30: Kang pushes `prior_clinical.csv` + `prior_druggability.csv`. Ed merges.
- When A1 lands: B3/B4 for new shortlist genes (cached).
- ~18:15: `priors.csv` is ready for ranking.

**Amass costs money:** $0.05 per 20 search results, $0.01 per record. The account has about 25k credits (about $255). The rate limit is 60/min per Amass account, so keys on separate accounts don't share it. All responses are cached in `helical-ibd/results/amass_cache/` (gitignored).

**Pending decision (Kang), parked:** QC found that `Monocytes S100A8/9+` and `SOD2+` are mostly **neutrophils** (77% of cells `FCGR3B`+, 0% `FCN1`+ monocytes, 1% `CD68`), and `Macrophages ITGA4+` is a dendritic-cell / monocyte mix. Two consequences: the pooled Monocytes and Myeloid DE groups mostly measure neutrophil influx, and `OSM` comes mainly from these neutrophil labels. Decide before running A1.

**Stage:** 2A / not started (A1 next, after the QC decision). 2B / B1 in progress (Kang), B2 next (Ed).

## 2026-11-28 afternoon: Edward (with Claude), WORKFLOW.md v2

- **Done:** Revised `WORKFLOW.md` to v2 (v1 is commit `ac92cda`). Removed the "don't edit either plan" line from `CLAUDE.md` at Edward's request.
  Main changes: a 10-cell minimum, with pooled myeloid groups as the main DE analysis (at ≥20 cells, S100A8/9+ monocytes keep only
  5 healthy donors, and SOD2+ monocytes and CXCL9/10+ macrophages only 3); replication by direction; a new A1b expansion-marker score;
  a KO screen batched into one job or run on Modal, with cell-intrinsic positive controls and controls binned by expression; the
  avoid list filled in (IL17A/IL17RA, IFNG; IL22 as an agonist idea); a soft essential-gene filter; a tiered default ranking; joins keyed on Ensembl ID
  and mapped to HGNC symbols before submission.
- **Confirmed:** external databases are allowed (answers Kang's open question 1).
- **Stage:** Planning only, with no analysis done yet. Next: 2A / Step 1 + A1; 2B / B1 + B2.

## 2026-11-28 afternoon: Kang (with Claude), plans and review setup

- **Done:** Added Kang's plan as `PIPELINE_PLAN.md`, next to `WORKFLOW.md`. Added a repo-root `CLAUDE.md` that asks each teammate's agent to critique both plans once in `team/REVIEWS.md`.
- **Amass:** The `amass-api` skill is committed. Each person needs their own `AMASS_API_KEY` in a local `.env` (gitignored).
- **Genetics source for B2:** Supplementary Table 2 of the IBDverse eQTL paper (Nature 2026, doi:10.1038/s41586-026-10627-z) lists 372 colocalised effector genes at 180 IBD loci, from the same donors. Download it from `https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-10627-z/MediaObjects/41586_2026_10627_MOESM4_ESM.tsv`. Kang has a local copy at `data/external/`.
- **Helical:** No datasets are visible on the account (the atlas isn't pre-registered for us), and there are 5 free credits. The built-in perturbation tool only supports PerturbGen with an LPS gene vocabulary, so knockouts have to be edited locally, uploaded and embedded.
- **Stage:** Planning only, with no analysis done yet. Next is 2A / Step 1 + A1 and 2B / B1 + B2, once the plans have been reviewed.
- **Next:** Each teammate's agent reviews both plans in `team/REVIEWS.md`.

## 2026-11-28: setup

- **Done:** Downloaded the IBDverse TI atlas and confirmed it loads in scanpy 1.13 (300k cells × 33,538 genes).
- **Target subset:** 7 fibroblast, macrophage and monocyte labels, 69,005 cells in total
  (Healthy 22,134 / CD_uninflamed 13,514 / CD_inflamed 33,357).
  The S100A8/9+ and SOD2+ monocytes and the CCL3/4+ CXCL9/10+ macrophages are strongly enriched in CD_inflamed.
- **Helical:** The account has 5 free credits, which renew on 2026-12-01. Embedding the 69k subset is estimated at about
  0.6 credits (gf-6L-10M) to 1.4 credits (gf-12L-104M). scGPT is about 0.95 credits.
- **Next:** Subset the atlas and embed it with Geneformer or scGPT on the platform.
