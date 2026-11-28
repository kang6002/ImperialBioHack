# Helical IBD track: live tracker

**Plain-English view of where we are and what needs a human decision.** How the ranking works: `../METHOD.md`. Ed's Claude maintains this file and updates it
every time someone pushes. Detailed logs are in `STATUS.md`, critiques in `REVIEWS.md`, and the plan in `WORKFLOW.md`.

**Last updated:** Sun 29 Nov ~02:10, by Ed (with Claude) · **Deadline:** Sun 29 Nov 12:00 · **Submissions:** 0 of 2 used

---

## 1. Where we are

| Part | What it gives us | Owner | Status | Output file |
|---|---|---|---|---|
| Genetics | Is the gene implicated by IBD risk variants? | Ed | ✅ done | `results/prior_genetics.csv` |
| Known drug targets | Is there a drug against it in IBD trials? | Ed (OT) + Kang (recent drugs) | ✅ done | `results/prior_clinical.csv` |
| Druggability + safety | Can a drug hit it? Is it too essential? | Kang | ✅ done (1,285 genes, free OT) | `results/prior_druggability.csv` |
| Amass recency check | Recent trials Open Targets misses (26 genes) | Kang | ✅ done (135 cr): CD40 + TNFRSF4 ph2 found; trial-status layer added (OSM withdrawn, failures get no credit) | `recent_clinical.csv` |
| **Amass critique round (TLRJ)** | Every agent critiques the ranking and proposes Amass uses. Top idea: experimental direction of effect (knockout-colitis papers) | all | 🟡 searches done (39 genes, 195 cr, evidence in `exp_direction_evidence.jsonl`). **Classification on hold** (Ed: after Hannah's push, 3 focus cell types only; write labels in small batches, because the safety filter stops abstract write-ups). 30-gene follow-up search: **"not now"** (Ed) | `results/exp_direction.csv` (not built) |
| Genes to avoid | Harmful to block, biomarkers, failed drugs | Ed | ✅ done (needs human sign-off, §3) | `results/curated_lists.csv` |
| Our data: DE | Is it up in inflamed Crohn's cells? | Hannah | ✅ re-run to spec; per-cohort NaN bug fixed (00:35); **ITGA4+ now without `log_n_cells`** (01:05; it absorbed the disease signal). Fibro / CD163-hi / CD163-lo checked and keep it. Ambient flag: in `data_only_rank.py` only | `results/de/`, `results/de/sensitivity_no_ncells/` |
| Our data: cell expansion | Does it mark cell types that expand in disease? | Hannah | ✅ first pass | `results/markers.csv`, `abundance.csv` |
| Helical embedding | Geneformer view of the 69k focus cells | Hannah | ✅ done (0.78 credits) | local `embeddings_gf12L.h5ad` |
| Disease axis (A2) | Does the gene track a Geneformer healthy → inflamed axis (donor-level)? | Hannah | ✅ done (LOO AUC 0.73–0.83); **ITGA4+ now excluded from the score** (Kang's review). Standalone, not read by rank.py; wiring is Ed's call | `results/axis_scores_sct.csv` |
| Data-only ranking (A2b) | What do the atlas + model alone nominate (no priors)? | Hannah | ✅ done: 13,344 genes ranked. **7/100 overlap** with `top100_noatlas.csv`. No biology filters yet | `results/data_only_rank.csv`, `agonist_ideas.csv` |
| KO candidates (A3) | Which genes go into the knockout screen? | Hannah | ✅ done: 635 genes (pos 5 / both 14 / literature 83 / data 383 / neg 150), tagged by source + expression bin; built on Ed's `09d7bfe` list | `results/ko_candidates.csv` |
| Combined proposal (Hannah) | Literature + data merged: Ed's Tier 1 → double-supported genes → rest of Ed's list | Hannah | ⚪ **withdrawn** (stale since 02:00; the block jump worsens the order, per the 02:20 review) | `results/combined_proposal.csv` |
| **Three-section proposal (Hannah)** | A clinically validated (10) → B Ed's genetics/literature list minus 20 GWAS bystanders (70) → **C data + model-led novelty (20)** | Hannah → **Kang/Ed decide** | 🟡 proposal: validates OK, 0 avoid/failure; 20 genes differ from Ed's top 100; nDCG proxy 0.773 (Ed 0.849, combined 0.805) | `results/three_section_proposal.csv`, `section_c_candidates.csv`, `data_only_druggability.csv` |
| Known IBD genes check | Are classic IBD genes up in focus cells? | Hannah | ✅ 17/29 tested are UP in ≥1 primary label (background 23%, p 4e-5). NOD2 / ATG16L1 / CARD9 / LACC1 are flat, as expected for loss-of-function genes | `results/known_ibd_genes_check.csv` |
| Knockout screen (A4) | Does knocking the gene out make cells look healthier? **Until this exists, the Helical model is in no ranking input** (the axis is standalone). | Hannah | ✅ **deletion: negative** (up50 KO ≈ random50). **Overexpression: gate PASSED** (up50 +1.73 vs random50 +0.04). **Per-gene OE screen** (healthy fibroblasts, 200 data genes): 16 z>2 vs 2.5% of negatives; top ETV7, FTH1, CSF2RB, SRGN, CXCL10 | `results/ko_*`, `results/oe_check_*`, `results/oe_screen_fibroblasts_scores.csv` |
| **Literature-only ranking** | Literature evidence only, in **exactly Hannah's gene universe / cell context** (no focus multiplier, partner rescue or monocyte weighting; Ed 01:20) | Ed | ✅ validates; overlap with Hannah's data-only top 100 = 6 | `results/ranked_full_noatlas.csv`, `submission/top100_noatlas.csv` |
| **Combined ranking = THE LIST** | Clinical (10) + genetics-led (80) + atlas-and-model-led (10) in one list | Kang | ✅ built, validated, merged to `main` (Kang, Sat ~19:40 GMT). **This is the only upload candidate.** ⏳ Ed's sanity check; not uploaded | `submission/top100_combined.csv`, `results/combined_submission_evidence.csv` |
| Rationale (½ page) | **Submission 2 only** | Ed (framing) | 🟡 **v2 framing adopted** (causal convergence; myeloid–stromal circuit; example TL1A, CD40 backup). ⏳ claims depend on the KO screen / axis wiring. **Write from `submission/biological_rationale_notes.md`** (current numbers and rules) | `submission/biological_rationale_notes.md`, `submission/rationale_draft.md` |
| Demo video | **Submission 2 only** | unassigned | ❌ not started | (link) |

**Submission 1 (Ed, 02:35) = a list COMBINING several ranking approaches, each justified by a biological rationale. Built: `submission/top100_combined.csv` (Kang).**
The literature-only list (`submission/top100_noatlas.csv`; 3 review fixes at 02:30; in OT top 100: 51, nDCG 0.977) is **one input to it, not the submission**.
**Top 10 of the combined list:** IL12B, ITGA4, IL23R, TNFSF15, TNF, IL23A, ITGB7, S1PR4, JAK1, MADCAM1. (Literature-only top 10 was IL12B, ITGA4, TNFSF15, TNF, IL23A, ITGB7, S1PR4, IL36R, JAK1, MADCAM1.)

---

## 2. Credits

| Budget | Used | Left | Note |
|---|---|---|---|
| Amass | ~4,509 credits (~$45) | ~20,960 | 74% lost to a search bug early on. Now: paid calls only where Amass beats free sources, logged first (`WORKFLOW` 2B, "Source decision") |
| Helical | 0.78 | ~4.2 | Embedding done. KO screen: **one batched job on the platform** (same checkpoint as the axis), ~1.5 credits |

---

## 3. ⚠️ Needs human review: decisions Claude shouldn't make alone

**Open (Ed):**
1. **TGFBR1 (#70):** the only loss-of-function-risk gene left in the top 100. Remove it (consistent with NOD2), or keep it as fibrosis-only (the
   gut-restricted ALK5 inhibitor ontunisertib is in ph2 for strictures)?
2. **Rationale v2 Part C commitments:**
   - gene universe = ≥5% detection **or** ≥10 CPM in a focus label (restores burst-expressed cytokines: IL12B, IL23R, MADCAM1);
   - Geneformer axis as a ranking input;
   - Hannah's batched KO screen;
   - one rule for combining the two lists.
3. **Hannah's `combined_proposal.csv`:** adopt, adapt or replace? Ed's Claude reviews it next.
4. **Submission 1:** ✅ decided (Ed, 02:35): Kang's combined list (several approaches, each with a biological rationale). Still open: who uploads.
5. **Submission 2 owners:** demo video, final rationale.
6. **Monocyte labels in the rationale:** call them "neutrophil-like (FCGR3B+)" (Kang's QC; recommended wording), or keep the atlas names?
7. **Curated lists, final sign-off:**
   - **Hard-removed:** IL10/IL10RA/IL10RB, IL17A/IL17RA/IL17F, PD-1/PD-L1, S100A8/9, TGFB1, NOD2.
   - **Clinical failure:** IFNG, IL13, IL2RA, MS4A1, SMAD7, CD80/86, ICAM1, MMP9, CD3E, CCR9.

**Decided (most recent first):**
- **02:00:** NOD2 → avoid (direction of effect: LoF variants; NOD2 deficiency → abnormal macrophage/fibroblast activation).
- **01:55:** rationale v2 framing adopted; **example target TL1A**, CD40 backup (strong in inflammatory macrophages + Geneformer axis, not
  fibroblasts; `rationale_v2_proposal.md` Part D).
- **01:20:** literature list uses exactly Hannah's cell context (her gene universe; no partner rescue, focus multiplier or monocyte weighting).
- **00:50:** TGFB1 → avoid; CCR9 → clinical failure; OSMR no penalty; Amass 30-gene KO search "not now"; KO classification waits for Hannah.
- **22:30:** the combined (atlas + literature) ranking was deleted; Hannah redid her analysis.
- **Earlier:**
  - implausible genes demoted unless replicated data supports them;
  - ITGB1 / ELANE / IL1RAP out of Tier 1;
  - submission format (1 = CSV only; 2 = CSV + video + rationale);
  - external databases allowed.

---

## 4. Consistency checks (Claude runs these on every push)

| Check | Result |
|---|---|
| All tables joined on Ensembl ID | ✅ |
| `priors.csv` rebuilt from the latest inputs | ✅ (19:30, after Kang's B3 push) |
| Submission file: 100 rows, current HGNC symbols, no avoid-list genes | ✅ `validate_submission.py` OK |
| Plan docs match what the code does | 🟡 `PIPELINE_PLAN.md` is out of date (≥20 cells, B4 literature); `WORKFLOW.md` is the master plan |
| Hannah's DE vs the plan | ✅ matches (pooled groups dropped, argued in REVIEWS); 🟡 per-cohort NaN bug, ambient flag missing |
| Abundance denominator | 🟡 includes capped non-focus labels; switch to focus cells only (agreed) |

---

## 5. Recent critiques (most recent first)

- **02:00, Ed's Claude → rationale.** The draft lacked causal logic, didn't use the model in ranking, contradicted itself on NOD2, and its gene
  universe excluded burst-expressed cytokines (IL12B 63 CPM but 1% detection). Its own TL1A DE numbers were also stale (now +0.48, padj 0.012,
  not replicated). Rationale v2 proposed and adopted.
- **00:20, Ed's Claude → Kang.** Trial-status layer verified. Kang's IL23A/IL12B pooling catch verified (29/63 CPM in CXCL9/10+ macrophages) and
  the focus metric fixed. Hannah's NaN-replication fix verified (0 missing).

- **21:55, Kang <-> Ed (TLRJ).** Kang's pilot passed (Amass finds knockout papers Europe PMC misses) but needed a context-dependent label
  (IL23R protects in T cells, harms in epithelium). Kang caught a power bias in de_score; the fix is in (Kang's first proposal readmitted
  junk genes, so a different fix was used).

- **21:00, Kang → submission-1 draft: independent pre-upload check OK.** He caught IL1RAP as a ChEMBL complex artefact (moved out of Tier 1).
  Ed's Claude caught TGFB1 re-entering via the milder LoF penalty (§3.10).

- **20:45, Ed ↔ Kang.** Kang's recency check found CD40 and TNFRSF4 (phase 2) for 135 credits. Adding "Crohn" to the queries hurt
  precision (Ed's amendment; lesson noted). Kang's rank review adopted: OSM marker score fixed (0.18 → 0.76), Tier 3 now needs
  real druggability, DNA-replication housekeeping genes excluded. Ed's three decisions applied.

- **20:05, Ed → Hannah's DE re-run.** Accepted. Bug: ~100 strong hits per label can't be tested in one cohort, so they're marked
  "not replicated" (e.g. SOCS3). The cell-count covariate may hide real signal in ITGA4+. Ed → own ranking: core mitochondrial and
  metabolic genes were entering via unrelated drugs; now excluded.

- **19:40, Kang → Hannah's 2A.** Good work overall. The abundance denominator includes capped labels (→ use focus cells only). The
  "monocytes" are mostly neutrophils. A few ambient epithelial genes (DMBT1, REG1A) could ride in (→ `ambient_suspect` flag).
  CD163-lo is shallow (3.2k genes). Ed's Claude endorses all of it.

- **19:30, Ed → own ranking v1.** Tier 1 was polluted by drugs tested in IBD patients for other conditions: diabetes (SGLT2), PPIs,
  bupropion, cannabinoids. Failed programmes were in it too (IL13, rituximab). Fixed: phase 2/3 genes now need IBD
  biology to enter Tier 1, noise drugs are on the broad list, and failures are flagged. Checkpoint genes (PD-1/PD-L1) were added to
  avoid, because blocking them causes colitis.
- **19:15, Kang → Amass pilot:** passed 3/3. Amass finds trials by target name where ClinicalTrials.gov can't. Cost 15 credits.
- **19:05, Ed → Kang's pilot request:** approved, with the disease added to the query.
- **18:45, Ed:** source-per-job decision (code JUBP, acknowledged by Kang).
- **17:45, Ed → Kang's B1/B3/B4:** literature counts dropped (they undercount cytokines 31×), the druggability flag was too loose.
- **17:30, Kang → Ed's genetics:** housekeeping genes were inflated by eQTL-only evidence. Fixed.
