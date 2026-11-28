# Helical IBD track: live tracker

**Plain-English view of where we are and what needs a human decision.** How the ranking works: `../METHOD.md`. Ed's Claude maintains this file and updates it
every time someone pushes. Detailed logs are in `STATUS.md`, critiques in `REVIEWS.md`, and the plan in `WORKFLOW.md`.

**Last updated:** Sat 28 Nov ~23:40, by Ed (with Claude) · **Deadline:** Sun 29 Nov 12:00 · **Submissions:** 0 of 2 used

---

## 1. Where we are

| Part | What it gives us | Owner | Status | Output file |
|---|---|---|---|---|
| Genetics | Is the gene implicated by IBD risk variants? | Ed | ✅ done | `results/prior_genetics.csv` |
| Known drug targets | Is there a drug against it in IBD trials? | Ed (OT) + Kang (recent drugs) | ✅ done | `results/prior_clinical.csv` |
| Druggability + safety | Can a drug hit it? Is it too essential? | Kang | ✅ done (1,285 genes, free OT) | `results/prior_druggability.csv` |
| Amass recency check | Recent trials Open Targets misses (26 genes) | Kang | 🟡 approved, ≤150 credits | `results/amass_recency_candidates.csv` → `recent_clinical.csv` |
| **Amass critique round (TLRJ)** | Every agent critiques the ranking and proposes Amass uses. Top idea: experimental direction of effect (knockout-colitis papers) | all | 🟡 Ed + Kang critiques in; pilot passed (15 cr); **full run approved (39 genes, <=210 cr), Kang running**; Hannah pending | `REVIEWS.md` -> `results/exp_direction.csv` |
| Genes to avoid | Harmful to block, biomarkers, failed drugs | Ed | ✅ done (needs human sign-off, §3) | `results/curated_lists.csv` |
| Our data: DE | Is it up in inflamed Crohn's cells? | Hannah | ✅ re-run to spec; per-cohort NaN bug fixed (00:35); **ITGA4+ now without `log_n_cells`** (01:05; it absorbed the disease signal). Fibro / CD163-hi / CD163-lo checked and keep it. Ambient flag: in `data_only_rank.py` only | `results/de/`, `results/de/sensitivity_no_ncells/` |
| Our data: cell expansion | Does it mark cell types that expand in disease? | Hannah | ✅ first pass | `results/markers.csv`, `abundance.csv` |
| Helical embedding | Geneformer view of the 69k focus cells | Hannah | ✅ done (0.78 credits) | local `embeddings_gf12L.h5ad` |
| Disease axis (A2) | Does the gene track a Geneformer healthy → inflamed axis (donor-level)? | Hannah | ✅ done (LOO AUC 0.73–0.83); **ITGA4+ now excluded from the score** (Kang's review). Standalone, not read by rank.py; wiring is Ed's call | `results/axis_scores_sct.csv` |
| Data-only ranking (A2b) | What do the atlas + model alone nominate (no priors)? | Hannah | ✅ done: 13,344 genes ranked. **7/100 overlap** with `top100_noatlas.csv`. No biology filters yet | `results/data_only_rank.csv`, `agonist_ideas.csv` |
| KO candidates (A3) | Which genes go into the knockout screen? | Hannah | ✅ done: 630 genes (pos 5 / both 19 / literature 78 / data 378 / neg 150), tagged by source + expression bin; built on Ed's `02632c8` list | `results/ko_candidates.csv` |
| Combined proposal (Hannah) | Literature + data merged: Ed's Tier 1 → double-supported genes → rest of Ed's list | Hannah → **Ed decides** | 🟡 proposal only; same 100 genes as `top100_noatlas.csv`, reordered (block 2 = 17 genes) | `results/combined_proposal.csv` |
| Known IBD genes check | Are classic IBD genes up in focus cells? | Hannah | ✅ 17/29 tested are UP in ≥1 primary label (background 23%, p 4e-5). NOD2 / ATG16L1 / CARD9 / LACC1 are flat, as expected for loss-of-function genes | `results/known_ibd_genes_check.csv` |
| Knockout screen (A4) | Does knocking the gene out make cells look healthier? **Until this exists, the Helical model is in no ranking input** (the axis is standalone). | Hannah (next) | ❌ not started; **input ready** (`ko_candidates.csv`). Readout: Fibroblast / CD163-hi axes | `results/ko_scores.csv` |
| **Ranking** | Combines everything into the top 100 | Ed | ✅ **draft v1 runs and passes validation** | `results/ranked_full.csv`, `submission/top100.csv` |
| Rationale (½ page) | **Submission 2 only** | unassigned | ❌ not started | `submission/rationale.md` |
| Demo video | **Submission 2 only** | unassigned | ❌ not started | (link) |

**Combined ranking deleted (Ed, 22:30): Hannah is redoing her analysis.** Current candidate: the literature-derived list `submission/top100_noatlas.csv` (passes validation). **Draft top 10:** ITGA4, IL12B, TNFSF15 (TL1A), IL23R, TNF, IL23A, ITGB7, IL12A, S1PR1, S1PR5. These are all approved or
phase-3 IBD drug targets.

**The list's makeup:**
- 17 established drug targets (Tier 1)
- 58 genetics-led (Tier 2)
- 25 data-led (Tier 3)
- Pathways covered: 12 of 12 (the trafficking bucket is at its cap of 10)

---

## 2. Credits

| Budget | Used | Left | Note |
|---|---|---|---|
| Amass | ~4,299 credits (~$43) | ~21,170 | 74% lost to a search bug early on. Now: paid calls only where Amass beats free sources, logged first (`WORKFLOW` 2B, "Source decision") |
| Helical | 0.78 | ~4.2 | Embedding done. The knockout screen should run on Modal, or as one batched job |

---

## 3. ⚠️ Needs human review: decisions Claude shouldn't make alone

Each item has Claude's recommendation. **Tick one option and push, or tell Ed.**

1. ✅ **Decided (Ed, 20:35): NOD2 / loss-of-function genes.** The judge said "the ranked list used for grading contains both novel and
   known targets". They're kept with a mild penalty (×0.85): NOD2 #37, ATG16L1/IRGM outside the top 100. **Revisit after the submission 1
   feedback.** The rationale must explain the direction of effect (risk = loss of function, so pathway modulation, e.g. RIPK2, rather than NOD2 blockade).
2. ✅ **Decided (Ed): implausible genes demoted** (DNMT3A, KCNH8, CACNA1C, MYL2, NRXN1, GABRA2; ESR1 kept because our data supports it).
   **Same rule applied by precedent (21:00):** GRIA4, CDYL2, SHC1, TMEM163, CPEB4. GRIA4 and CDYL2 are out; TMEM163 (#53), CPEB4 (#63)
   and SHC1 (#95) stay because our DE supports them (data ≥ 0.5). Reversible: delete them from `IMPLAUSIBLE` in `curated_lists.py`.
3. ✅ **Decided (Ed): ITGB1 and ELANE moved out of Tier 1** (both now outside the top 100). **IL1RAP moved out by the same
   precedent** (spesolimab binds IL36R, which is already #12).
10. ✅ **Decided (Ed, 00:50): TGFB1 dropped (avoid); CCR9 → clinical_failure; OSMR no penalty.** ~~TGFB1 is back at #99.~~ It's on the loss-of-function list, and the milder ×0.85 penalty readmitted it. Kang and Ed had agreed TGF-β blockade
    conflicts with IBD biology (fibrosis is represented by IL11/OSMR/FAP; ontunisertib is a gut-restricted exception).
    - [ ] drop TGFB1 (Claude's recommendation) · [ ] keep it as the fibrosis representative
4. **The example target for the rationale.**
   - **OSM–OSMR (#20):** OSMR is up in inflamed fibroblasts (padj 2e-8, Hannah's DE). OSM comes from the expanding neutrophil/monocyte
     cells. Two clinical programmes: anti-OSM GSK2330811 in CD phase 2, anti-OSMR vixarelimab in UC phase 2. Linked to anti-TNF failure.
     Shows our data + model use best.
   - **TNFSF15/TL1A (#3):** IBD genetics + three phase-3 drugs, and up in CD163-hi macrophages (padj 3e-4). Safest, but less novel.
   - [ ] OSMR (Kang's lean; Claude now agrees, given the DE) · [ ] TL1A
5. ~~Hannah's DE spec~~: **resolved.** Re-run to spec at 19:40 and accepted. Remaining technical fixes are in REVIEWS, no decision needed.
8. **What to call "Monocytes S100A8/9+" and "SOD2+" (Kang's QC: mostly neutrophils, 77%/61% FCGR3B+, 0% FCN1+).** They're the main
   OSM source and expand ~45–67× in inflamed tissue.
   - [ ] (a) call them neutrophils in the rationale and keep their signal (Kang's and Claude's lean: accurate, and organisers allow any cell type)
   - [ ] (b) keep the atlas names
   - [ ] (c) drop them from the data columns
6. **Submission 1 = the ranking CSV only, ASAP tonight** (Ed confirmed the format; feedback = our ranking position).
   **Items 1–3 change what's in that CSV, so decide them first**, or accept Claude's recommendations for submission 1 and revisit
   for submission 2. **Who uploads it?**
9. **Submission 2 owners:** the demo video (what to show: data → Helical embedding/knockouts → evidence table → ranked list → example
   target) and the ½-page rationale. **Who does each?**
7. **Curated lists, final sign-off.** Hard-removed: IL10/IL10RA/IL10RB, IL17A/IL17RA/IL17F, PD-1/PD-L1, S100A8/S100A9.
   Kept out of the top tier: IFNG, IL13, IL2RA, MS4A1, SMAD7, CD80/CD86, ICAM1, MMP9, CD3E, TGF-β pathway genes.
   - [ ] agree · [ ] change: ______

---

11. ✅ **Decided (Ed, 23:30): very, very strong focus weight on fibroblasts + macrophages; monocytes within reason.** Applied (STATUS 23:40). IL23A/IL23R/IL12A/S1PR1/S1PR5/CCR9 now fall out (≤4 CPM in focus cells). ~~Original question:~~ The brief names them as *the* focus cell types; our literature-only list has
    57/100 focus genes but only 6 of the top 15. How strongly to enforce focus?
    - [ ] **(a) Strict:** a gene must be expressed in focus cells (fibroblasts, macrophages; monocyte/neutrophil-like optional) to be ranked.
      Drops S1PR1, MADCAM1, CCR9, IL23R and the other T-cell/endothelial targets, so there's a hit-recovery risk if the hidden list is generic IBD.
    - [ ] **(b) Focus-weighted with a partner rescue (Claude's recommendation):** focus relevance is a major weight in every tier. A gene
      also counts as focus-relevant if its direct ligand/receptor partner is expressed in focus cells (e.g. TNF made by T cells acts on
      TNFRSF1A on macrophages/fibroblasts). Pure T-cell/endothelial targets drop down but aren't deleted, and focus-cell IBD genes (IRF5,
      PTGER4, LACC1, CCL2, IL27…) move up.
    - [ ] **(c) Keep as is**, relying on the organiser's "scored as an IBD target regardless of cell type".
    - **Count monocyte/neutrophil-like as focus?** [ ] yes (data README says so) · [ ] no (brief says fibroblasts + macrophages only)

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
