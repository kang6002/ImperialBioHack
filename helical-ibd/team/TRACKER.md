# Helical IBD track: live tracker

**Plain-English view of where we are and what needs a human decision.** Ed's Claude maintains this file and updates it
every time someone pushes. Detailed logs are in `STATUS.md`, critiques in `REVIEWS.md`, and the plan in `WORKFLOW.md`.

**Last updated:** Sat 28 Nov ~19:30, by Ed (with Claude) · **Deadline:** Sun 29 Nov 12:00 · **Submissions:** 0 of 2 used

---

## 1. Where we are

| Part | What it gives us | Owner | Status | Output file |
|---|---|---|---|---|
| Genetics | Is the gene implicated by IBD risk variants? | Ed | ✅ done | `results/prior_genetics.csv` |
| Known drug targets | Is there a drug against it in IBD trials? | Ed (OT) + Kang (recent drugs) | ✅ done | `results/prior_clinical.csv` |
| Druggability + safety | Can a drug hit it? Is it too essential? | Kang | ✅ done (1,285 genes, free OT) | `results/prior_druggability.csv` |
| Genes to avoid | Harmful to block, biomarkers, failed drugs | Ed | ✅ done (needs human sign-off, §3) | `results/curated_lists.csv` |
| Our data: DE | Is it up in inflamed Crohn's cells? | Hannah | 🟡 first pass (older spec) | `results/de/` |
| Our data: cell expansion | Does it mark cell types that expand in disease? | Hannah | ✅ first pass | `results/markers.csv`, `abundance.csv` |
| Helical embedding | Geneformer view of the 69k focus cells | Hannah | ✅ done (0.78 credits) | local `embeddings_gf12L.h5ad` |
| Disease axis + knockout screen | Does knocking the gene out make cells look healthier? | unassigned | ❌ not started | `results/ko_scores.csv` |
| **Ranking** | Combines everything into the top 100 | Ed | ✅ **draft v1 runs and passes validation** | `results/ranked_full.csv`, `submission/top100.csv` |
| Rationale (½ page) | Must be attached to every submission | unassigned | ❌ not started | `submission/rationale.md` |

**Draft top 10:** ITGA4, IL12B, TNFSF15 (TL1A), IL23R, TNF, IL23A, ITGB7, IL12A, S1PR1, S1PR5. These are all approved or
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
| Amass | ~4,165 credits (~$42) | ~21,300 | 74% lost to a search bug early on. Now: paid calls only where Amass beats free sources, logged first (`WORKFLOW` 2B, "Source decision") |
| Helical | 0.78 | ~4.2 | Embedding done. The knockout screen should run on Modal, or as one batched job |

---

## 3. ⚠️ Needs human review: decisions Claude shouldn't make alone

Each item has Claude's recommendation. **Tick one option and push, or tell Ed.**

1. **NOD2 and the other "loss-of-function" genes (NOD2, ATG16L1, IRGM, ...).** They're the strongest Crohn's genetics genes, so they're
   likely on the hidden list. But IBD risk comes from them *not working*, so blocking them would be wrong.
   - Currently: penalised, which puts them outside the top 100 (NOD2 would be ~#226).
   - [ ] keep penalised (Claude's recommendation for submission 1: consistent with "avoid certain genes")
   - [ ] put them in the list anyway (bet on hit recovery)
   - [ ] use one way in submission 1 and the other in submission 2
2. **Genes with an approved drug for an unrelated disease, ranked on genetics alone:** DNMT3A (#35), KCNH8 (#37), MYL2 (#48),
   CACNA1C (#57), SLC9A3 (#73), IDH1 (#91), GPD2 (#84), NDUFA13 (#86). Real IBD genetic association, but implausible as IBD
   drugs (heart channels, cancer enzymes, mitochondria).
   - [ ] demote them unless our data supports them (Claude's recommendation)
   - [ ] keep them (they may be on a genetics-based hidden list)
3. **Weak Tier-1 entries.**
   - **ELANE (#16):** phase 3 via sivelestat. Is that really an IBD trial? Needs a check.
   - **ITGB1 (#11):** only via natalizumab, whose real target is α4.
   - [ ] keep · [ ] move to Tier 2
4. **The example target for the rationale.**
   - **TNFSF15/TL1A (#3):** IBD genetics + three phase-3 drugs + expressed in our myeloid cells.
   - **OSMR (#20):** macrophage → fibroblast axis, strong in our data, but OSM itself only reaches ~#345.
   - [ ] TL1A (Claude's recommendation: safest) · [ ] OSMR (more novel)
5. **Hannah's DE uses the older spec:** ≥20 cells per donor, per-cell-type only, symbol keys.
   - [ ] use it for submission 1 as is (Claude's recommendation; only the 4 reliable cell types are used)
   - [ ] wait for a re-run to the WORKFLOW v2 spec
6. **Who writes the rationale, and who submits?** Both owners are unassigned. Submission 1 should go in this evening, with a
   rationale attached.
7. **Curated lists, final sign-off.** Hard-removed: IL10/IL10RA/IL10RB, IL17A/IL17RA/IL17F, PD-1/PD-L1, S100A8/S100A9.
   Kept out of the top tier: IFNG, IL13, IL2RA, MS4A1, SMAD7, CD80/CD86, ICAM1, MMP9, CD3E, TGF-β pathway genes.
   - [ ] agree · [ ] change: ______

---

## 4. Consistency checks (Claude runs these on every push)

| Check | Result |
|---|---|
| All tables joined on Ensembl ID | ✅ |
| `priors.csv` rebuilt from the latest inputs | ✅ (19:30, after Kang's B3 push) |
| Submission file: 100 rows, current HGNC symbols, no avoid-list genes | ✅ `validate_submission.py` OK |
| Plan docs match what the code does | 🟡 `PIPELINE_PLAN.md` is out of date (≥20 cells, B4 literature); `WORKFLOW.md` is the master plan |
| Hannah's DE vs the plan | 🟡 older spec (see §3.5) |

---

## 5. Recent critiques (most recent first)

- **19:30, Ed → own ranking v1.** Tier 1 was polluted by drugs tested in IBD patients for other conditions: diabetes (SGLT2), PPIs,
  bupropion, cannabinoids. Failed programmes were in it too (IL13, rituximab). Fixed: phase 2/3 genes now need IBD
  biology to enter Tier 1, noise drugs are on the broad list, and failures are flagged. Checkpoint genes (PD-1/PD-L1) were added to
  avoid, because blocking them causes colitis.
- **19:15, Kang → Amass pilot:** passed 3/3. Amass finds trials by target name where ClinicalTrials.gov can't. Cost 15 credits.
- **19:05, Ed → Kang's pilot request:** approved, with the disease added to the query.
- **18:45, Ed:** source-per-job decision (code JUBP, acknowledged by Kang).
- **17:45, Ed → Kang's B1/B3/B4:** literature counts dropped (they undercount cytokines 31×), the druggability flag was too loose.
- **17:30, Kang → Ed's genetics:** housekeeping genes were inflated by eQTL-only evidence. Fixed.
