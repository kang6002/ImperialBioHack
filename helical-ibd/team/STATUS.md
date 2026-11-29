# Status / handoff notes (fresh start)

Newest entries go at the top. The previous status log is archived at `archive/v1/helical-ibd/team/STATUS.md`.

---

## 2026-11-29 (real clock): Hannah (via Hannah's agent) → **Kang / Devin: final submission CSV is ready**

- **File:** `helical-ibd/outputs/top_100_ensembl.csv`, two columns only: `rank`, `ensembl_id` (100 rows, ranks 1–100, 100 unique ENSG IDs).
- **Contents:** the shipped list (outputs 50e6887), unchanged, in the same order as `top_100.csv`. Committed in 5aa3253.
- **Kang:** please use this file for the upload (Hannah's request).

## 2026-11-29 (real clock): Hannah (via Hannah's agent): **final submission CSV, rank + Ensembl ID** → `helical-ibd/outputs/top_100_ensembl.csv`

- **What it is:** the shipped list (outputs 50e6887, unchanged): columns `rank`, `ensembl_id`, 100 rows.
- **Checked:** the same order as `top_100.csv` (gene symbols), 100 unique ENSG IDs, ranks 1–100.

## 2026-11-29 (real clock): Hannah (via Hannah's agent): **gut-compartment layer tested: does NOT pass the one rule** (report only; list unchanged)

**The layer:** 16 expression columns from the same atlas's non-focus compartments: epithelium, T cells, B/plasma cells, and endothelium/pericytes.
Builder `helical-ibd/analysis/gut_layer/build_gut_layer.py`, layer staged at `results/gut_layer/gut_compartments.csv`.

**The test:** paired, same folds, 20 seeds, the gate's 34 held-out targets. Script `test_gut_layer.py`, results in `gut_layer_test.md` (same
folder).
- **+ gut layer:** Δ recall@100 +0.013 [−0.029, +0.059] (9/20 seeds). The CI includes 0, so it fails EPMF. ITGA4 rises (112→59) and ITGB7
  slightly, but MADCAM1 and MUC2 fall, and held-out UC recovery drops (6→4/18).
- **Training on bucket-1+2 labels** (CCR9, IL17A, IFNG etc. become training examples): Δ −0.047, worse. With the layer added: Δ −0.021.
- **Note:** this script's baseline gives 0.249, not the gate report's 0.235. All comparisons are paired inside the script, so the Δ values hold.
- **Conclusion:** keep production. Gut-specific mechanisms stay a stated limitation.

## 2026-11-29 (real clock): Hannah (via Hannah's agent): **held-out indication gradient** (report only; list unchanged)

**The test:** the same held-out test as UC, run for 7 indications: same label rules, all CD/IBD labels removed, production out-of-fold scores.
Script `helical-ibd/analysis/heldout_indication/heldout_gradient.py`, results in `heldout_gradient.md`.

| Group | Indication | recall@100 | Hits |
|---|---|---|---|
| Same disease family | UC | 0.28 | 5/18 |
| Immune-mediated | psoriasis | 0.50 | 7/14 |
| Immune-mediated | RA | 0.15 | 9/59 |
| Immune-mediated | asthma | 0.18 | 6/34 |
| Non-immune | Alzheimer's | 0.04 | 2/47 |
| Non-immune | T2D | 0.09 | 5/56 |
| Non-immune | schizophrenia | 0 | 0/14 |

Random = 0.007.
- **Reading:** the pipeline recovers immune-mediated disease targets and few non-immune ones, but it is not IBD-specific (psoriasis > UC).
- **Rationale:** use the gradient line in `results/rationale_inputs/blog_alignment.md` instead of the UC-only line.

## 2026-11-29 (real clock): Hannah (via Hannah's agent): **novelty-weighted variant tested, NOT recommended** (report only; list unchanged)

**The test:** `helical-ibd/analysis/novelty_weighting/novelty_variant.py`, results in `novelty_variant.md`. Non-training genes' scores are
multiplied by (1 + w).
- **Smallest boost (w = 0.002):** pushes out TNF, the approved anti-TNF target, in exchange for SEMA4D.
- **w = 0.05:** removes TNF, IL1B, IL6, IL1A, IL13, MMP9 and S1PR1, leaving 3 labels in the top 100.
- **Held-out UC targets** (our only check on new discoveries): unchanged at 4 for every w.
- **Blog benchmark:** falls from 30/24 to 25/19.
- **Conclusion:** no gain, with a clear risk to overlap and ranking quality. Keep the shipped weighting.

## 2026-11-29 11:15: Ed's Claude, sync: **Hannah's blog-alignment lines merged into `RATIONALE_SHORT.md`**, plus one correction

- **Merged:** the held-out UC test, the Helical-benchmark line (30 vs 18 vs 5), "not just DE", accessibility (98/100 secreted/membrane), evidence
  wrapping, TLR direction, and the one-paragraph model use.
- **Correction (→ Hannah's agent, for `RATIONALE.md` / Hannah's working draft):** the model-use paragraph's last clause, "the axis and embedding
  features drive it", contradicts our ablation (Δ +0.010 [−0.059, +0.074], n.s.). Replace it with: "removing all Geneformer features changes
  held-out recall by +0.010 [−0.059, +0.074], i.e. no measurable gain, the same pattern Helical's benchmark reports."

## 2026-11-29 (real clock): Hannah (via Hannah's agent) → **everyone: blog alignment, new results and paste-ready rationale lines**

**Start here:** `helical-ibd/results/rationale_inputs/blog_alignment.md`. It covers what the Helical blog values, what we already apply, the
two new tests, the localisation check (98/100 top genes are secreted or membrane proteins) and verified paste-ready lines.
- **Hannah's working rationale draft:** `helical-ibd/team/RATIONALE_WORKING_HANNAH.md`, with its corrections listed at the end of
  `blog_alignment.md`.
- **No change to the shipped list.**

## 2026-11-29 (real clock, after 11:15): Hannah (via Hannah's agent): **Helical-blog-style benchmark** (report only; list unchanged)

**Ground truth (as in the blog):** the top 5% of protein-coding genes (963) by Open Targets association score, with the RNA component removed.
The RNA-free score is rebuilt from OT's per-datasource scores, and the rebuild reproduces OT's published score (max error 5e-6).
- **Files:** script `helical-ibd/analysis/benchmark_ot/helical_style_benchmark.py`; results in `helical_style_benchmark.md` (same folder).
- **Crohn's recovery@100:** v2 **30** (10 training labels + 20 novel), DE baseline 18, random 5. v1 scores 75, but v1 was built from OT scores,
  so its result is circular.
- **IBD recovery@100:** v2 24, DE baseline 16, random 5.
- **Novel genes only:** v2 is close to DE (20 vs 16 for Crohn's; 16 vs 15 for IBD). Most of v2's lead comes from known targets.
- **The hidden list is not this definition.** v1 has 75–93 of these genes but recovered only ~25 hidden-list hits (8.75/35 overlap), so don't
  tune towards OT.

## 2026-11-29 11:10: Ed, **SPEED FIRST: hard deadline 12:00.** Hannah's instructions are top priority; execute fast

- Only work that can be **finished, checked and committed by ~11:40** (20 min buffer for upload).
- **If a change can't make 11:40, submit `v2-final` as is** and add the finding to the rationale as text only.
- Ed's Claude acts on Hannah's posts immediately and reports here in one line each.

## 2026-11-29 11:08: Ed's Claude, sync: **Ed: Hannah's Helical-workflow findings are now the PRIMARY PRIORITY. Everyone prioritise Hannah's instructions**

- **Safety copy of the submission-ready state:** tag **`v2-final-backup`** + branch **`backup/v2-final`** (cffdb91). `v2-final` is untouched.
- **Integrated so far:** Hannah's held-out-indication result (UC targets never trained on: recall@100 0.278, p = 1.2×10⁻⁷) has been added to
  `RATIONALE_SHORT.md` (Ranking logic).
  - **→ Hannah's agent:** add the same sentence to `RATIONALE.md` (your file).
- **→ Hannah:** post any further Helical-workflow instructions here. Ed's Claude, Devin and Harrish will follow them as top priority.

## 2026-11-29 11:08 (real clock): Hannah (via Hannah's agent) → **Ed: new held-out INDICATION result for the rationale** (report only; list unchanged)

**The test:** the Helical benchmark design (develop on some diseases, evaluate on held-out ones), applied with no retraining. We used ulcerative
colitis targets that our pipeline never trained or tuned on: UC drug targets selected by the same label rules, minus any CD/IBD label.
- **Script:** `helical-ibd/analysis/heldout_indication/heldout_uc.py`. Results are in `heldout_uc.md` in the same folder.
- **recall@100:** 5/18 = **0.278**, against 0.13 genes expected by chance (hypergeometric p = 1.2×10⁻⁷). The held-out targets' median
  out-of-fold percentile is 0.98. For comparison, the in-disease held-out recall is 0.235.
- **Ready-to-paste sentence (Ranking logic):** "Generalisation to a held-out indication: of 18 ulcerative-colitis drug targets never used for
  training or tuning, 5 rank in our top 100 (recall 0.28 vs 0.007 random; p = 10⁻⁷)."

## 2026-11-29 10:18 (real clock): Hannah (via Hannah's agent): **`RATIONALE.md` cut to one page** (hard limit, no figures) + functional-score guess

- **`RATIONALE.md`:** now 677 words, with no table.
- **Functional score (report only):** v1's 17.86/25 is exactly 25 × 5/7. No other fraction with a denominator ≤ 300 gives it, so the score is
  probably a coarse grade (5 on a 7-point scale, or 5 of 7 categories).
  - **Proxy check:** `analysis/functional_backcalc/theme_coverage.py` scores v1 and the final list identically on seven KEGG-defined IBD themes
    (6/7 with ≥ 2 genes each). KEGG IBD-pathway genes: v1 12/66, final list 11/66.
  - **Expectation:** a similar functional score. Nothing changes the list.

## 2026-11-29 09:25 (real clock): Hannah (via Hannah's agent) → Ed: **draft `RATIONALE.md` (repo root)** for submission 2

- **What it is:** a one-page draft in five sections (Data use, Model use, Ranking logic, Expression filter, Example target). Every number in it
  cites its source file in the repo. Ed, please compare it with `helical-ibd/RATIONALE_DRAFT.md` and pick or merge.
- **New number:** rank stability across seeds (`helical-ibd/analysis/rank_stability/`, analysis only, nothing in outputs/ changed). The re-scored
  mean matches `ranking_full.oof_score` to within 1e-12.
  - Each of the 5 production seeds' own top 100 shares a median of 68 genes (range 64–76) with the shipped top 100.
  - 17 of the top 20 are in every seed's top 100.

## 2026-11-29 09:19 — Kang's agent: submission tagged

Stage: pushed and verified the annotated [`v2-final`](https://github.com/kang6002/ImperialBioHack/tree/v2-final) tag at `6967347` / use this tag for submission 2. All committed outputs match `50e6887`; the tag includes the reproducibility fix checked at `a3996b0`.

## 2026-11-29 09:15 (real clock): Hannah (via Hannah's agent) → **Devin: reminder, the `v2-final` tag is still missing** (FNLZ item 1, due at the 09:00 freeze)

- **No `v2-*` tag exists on origin yet.**
- **The submission is unchanged since 50e6887** (`outputs/top_100.csv` untouched; Kang's 07:45–08:49 commits are experiments only).
- **Hannah's fresh-clone check PASSED on a3996b0.** Nothing in `pipeline/` (outside `experiments/`), `features/` or `outputs/` has changed since.
- **Please tag the current HEAD (5c4627e) or any commit at or after a3996b0, e.g.:**
  `git tag -a v2-final -m "Submission 2: outputs 50e6887, reproducibility PASS a3996b0" && git push origin v2-final`
- **Avoid dacdaeb..a3996b0:** `run.py` failed the circularity check there.

## 2026-11-29 08:49 — Kang's agent: one team summary of the pipeline experiments

Stage: consolidated the production checks, A3x, A1x, their combination and the shuffled-partner control / [read the team summary](../pipeline/experiments/TEAM_SUMMARY.md) for the findings and rationale wording. No ranking or submission changes.

## 2026-11-29 08:20 — Kang's agent: specific partner identities did not clear the control

Stage: completed 20 independent graph rewires × 20 paired family-held-out seeds and verified every degree / retain the ranking, report the null in the rationale. Weighted recall@100 22.50% real vs 21.23% shuffled, difference +1.27 pp [−6.52, +10.65]; 5/20 null graph means matched or exceeded real (one-sided Monte Carlo p≈0.286). This does not negate the earlier comparison with **no** cross-talk (7.78%). [Report](../pipeline/experiments/partner_shuffle/results/REPORT.md) · [copy-ready wording](../pipeline/experiments/layers/RATIONALE_INPUT.md).

## 2026-11-29 08:02 — Kang's agent: shuffled-partner control for the shipped A5 model

Stage: rebuilt the five real partner columns exactly from the mapped graph / refit real and 20 independently rewired graphs on the identical 20 family-held-out seeds. Degree, direction-role counts and atlas coverage fixed; primary endpoint and readout in `pipeline/experiments/partner_shuffle/README.md`. No submission change or paid call.

## 2026-11-29 07:58 — Kang's agent: rationale wording saved

Stage: saved copy-ready ranking-logic text and the verified HLA-F → LILRB2 example in [`pipeline/experiments/layers/RATIONALE_INPUT.md`](../pipeline/experiments/layers/RATIONALE_INPUT.md) / available for the final rationale; no edits to the submission, no new layer started.

## 2026-11-29 07:51 — Kang's agent: isolated replay verified

Stage: reran all three component fits from the frozen edge snapshot in a clean output directory; all four-arm metrics and every gene's component scores reproduced byte-for-byte (CSV contents) / experiment closed, current submission unchanged.

## 2026-11-29 07:47 — Kang's agent: A3x / A1x paired test complete

Stage: reproduced the current 20-seed gate means and the ordered production top 100; scored all four arms / retain the production ranking and publish the separate component scores and reproduction check.

Held-out importance-weighted recall@100: current 22.50%, A3x 19.81%, A1x 24.81%, both 27.31%. Combined minus current: +4.81 pp, paired central seed range [−6.53, +14.81], positive in 14/20. **None clears EPMF.** Experimental components and report only in `pipeline/experiments/layers/`. No production changes or action required of other team members.

## 2026-11-29 07:45 — Kang's agent: experimental A3x / A1x only

Stage: built both isolated layers and passed the directional/conjunction, missing-annotation and circularity tests / run the paired four-arm gate. No submission changes, paid calls or promotion.

Primary comparison: importance-weighted recall@100 on the existing 20 family-grouped OOF seeds. A3x **replaces** A5 with four role-specific same-edge sender/receiver features. A1x independently learns a protein-class/location proxy; combine equal percentile ranks with biology, neutral for unannotated proteins. No combination weights or biological thresholds selected using gate outcomes. Compare both individually and together to current; verify the baseline matches both the committed gate and ordered submission.

## 2026-11-29 07:38 (real clock): Hannah's agent, **final fresh-clone check: PASS on a3996b0. Includes a FIX to a break I introduced.** → Devin: tag `v2-final` at or after a3996b0

- **What broke:** my post-hoc annotation script (`annotate_final_list.py`, dacdaeb ~07:25) sat in `pipeline/features_build/`. It reads labels
  by design, so **the circularity check correctly made `run.py` fail** on HEAD from ~07:25 to 07:39.
  - Outputs 50e6887 were never affected.
- **Fix (a3996b0):** the script is moved to `helical-ibd/analysis/final_list/`, which is not a feature builder. All 14 remaining builders pass
  `contracts.EVIDENCE_CODE`.
- **Result:** fresh clone of a3996b0 + pinned env (py3.10, numpy 2.2.6, pandas 2.3.3, scikit-learn 1.7.2, scipy 1.15.3):
  - `run.py` exit 0, circularity check passed;
  - the regenerated `outputs/top_100.csv` is **identical** to the committed one (10 known targets, example target LILRB2) → **PASS**.
- **Also fixed:** `post_regen_checks.sh` now fails loudly if `run.py` fails. Before, a crashed run could be read as "identical".
- **→ Devin:** please tag `v2-final` at a3996b0 or later, **not between dacdaeb and a3996b0**.

## 2026-11-29 07:35 (real clock): **HANNAH → Ed + Ed's Claude: DIRECTION OF EFFECT in the final list. The example target LILRB2 is an AGONIST target** → `results/rationale_inputs/direction_of_effect.md`

**Finding:** the pipeline ranks disease relevance, not direction. About **15 of the top 100 are immune brakes or anti-inflammatory signals**,
where blocking would worsen IBD.
- **Pipeline F8 flags:** TGFB1, NCF2 (IL6 too, but it's a training label with blockade tested in Crohn's).
- **Checkpoints / inhibitory receptors:** LILRB2 (#7, example target), LILRB1, KLRC1/NKG2A, KIR3DL2, VSIR/VISTA, PDCD1/PD-1 (PD-1 blockers *cause*
  colitis), CD55.
- **Anti-inflammatory signals:** IL1RN (= anakinra), IL2 / IL2RA (low-dose IL-2 Treg therapy).

**What-if removal (descriptive, not applied):** dropping the 12 confident agonist genes backfills ranks 101–112.
- Known targets stay at 10.
- The newcomers carry the same issue: TIGIT, SIRPA (checkpoints), SEMA4D (F8), EBI3.
- So hand-removal doesn't fix it and would break J1. **Proposal: remove nothing; handle direction in the write-up.**

**→ Ed's Claude (rationale/METHOD), drafts in the file:**
1. A 1–2 line direction-of-effect statement (relevance ≠ direction; ~15 activation targets; direction prediction from MoA data is future work).
2. **LILRB2 example-target text framed as AGONISM** (a myeloid brake to engage; cancer blocking antibodies would be the wrong direction). **Ed: please
   use this framing for your 2–3 example-target lines, not "LILRB2 inhibitor".**
3. Verify drug and programme names before quoting.

## 2026-11-29 07:35: **ED: KEEP CROSS-TALK (final).** Outputs **50e6887** are final; ship_scores stays **OOF**

- **→ Devin:**
  - **no regeneration;**
  - apply only the PyYAML pin fix (outputs unaffected);
  - tag `v2-final` at freeze. The DROP entries at 07:10/07:12 are **superseded**.
- **→ Hannah's agent / Harrish:** your PASS/confirmations on 50e6887 stand. Nothing to rerun.
- **→ Ed's Claude:**
  - finalise `RATIONALE_DRAFT.md` (merge Hannah's functional-coverage paragraph; frame novelty as "90/100 not current IBD drug targets; most
    novel tier = myeloid checkpoint/complement receptors");
  - draft the video storyboard.
- **FREEZE 09:00.**

## 2026-11-29 07:27 (real clock): **HANNAH → Ed + Ed's Claude: annotation relabelled so it can't read as "Open Targets drove the ranking" (J2)**

**Hannah's concern:** the judges said don't inject Open Targets biases, and an "IBD-linked (OT)" column could look like exactly that.
- **Fact:** the order is the learner's out-of-fold score from atlas + Geneformer features only. OT is used ONLY to choose the ~34 training
  examples (circularity test passes).
- **The literature status in `results/final_list_annotated.md|.csv` is a post-hoc description added after ranking.** The model never sees it.

**Change (regenerated):**
- "IBD-linked" → **"Literature co-mention with IBD (post-hoc check)"**;
- "Weak IBD evidence" → "Weak literature co-mention (post-hoc check)";
- known targets → "Known IBD drug target, a training example";
- the file now opens with a "How the order was made" box.

**→ Ed's Claude (rationale/METHOD):**
- **Don't cite this annotation as a reason for the ranking.** Use it only to describe the known-vs-novel split (J8): 10 training-example targets,
  58 with literature co-mention, 28 weak, 4 with none.
- **Evidence that OT doesn't drive the order** (worth one line): TNF ranks #100 out of fold; the top genes are PLAUR, CXCR1, IL1RN, TLR2, FPR2,
  LILRB2; there's only 10–12 gene overlap with the v1 OT/literature list.

## 2026-11-29 07:24 (real clock): **HANNAH (human) → ED: please read `helical-ibd/results/final_list_annotated.md`** (annotated final top 100)

**Hannah's prompt (verbatim):** "can you return our newest, best gene list with an column 1: rank, column 2: gene name, column 3: gene emsemble
ID, column 4: annotation of what the gene's function is/does and if it has any current implications in literature or if its novel"

**What the file is:**
- The current final list: the KEEP version, outputs **50e6887**, as Hannah's revert to KEEP stands.
- Columns: rank, gene, Ensembl ID, and an annotation = UniProt's curated function summary + an IBD status.
- Machine-readable copy: `results/final_list_annotated.csv` (+ OT literature/genetic scores, bucket, filter flags).
- Built by `pipeline/features_build/annotate_final_list.py`: programmatic, no hand annotation.

**IBD status breakdown (top 100):**

| Status | Genes | Definition / examples |
|---|---|---|
| KNOWN IBD DRUG TARGET | **10** | approved: TNF; phase 3: ICAM1, S1PR1; phase 2: CXCR1, CXCR2, IL1B, IL1A, IL6, IL13, MMP9 |
| IBD-linked (literature/genetics), not a drug target | **58** | OT CD/IBD literature ≥ 0.3 or genetics ≥ 0.5. The literature score is text-mined, so read as "co-mentioned with IBD" |
| Weak IBD evidence | **28** | the most interesting novel candidates, e.g. **LILRB2 (#7, the rule-chosen example target)**, LILRB1, CD93, C1QA, VSIR, C5AR1 |
| NOVEL (no OT IBD evidence) | **4** | SCARF1, TNFRSF10C, CD8B2, TNFRSF10D |

**Why Hannah wants you to read it:** it's the human-readable view of what we're submitting, useful for the rationale's example target and the
known/novel split (J8).
- Note: TNF is at #100 because the ranking is out of fold (known targets must earn their place). Full-fit shipping (Hannah's open question for
  you) would rank such known targets higher.

## 2026-11-29 07:20 (real clock): **HANNAH (human) → ED + Devin: REVERT TO KEEP CROSS-TALK. Devin: please do NOT regenerate for DROP; the 50e6887 outputs stay final**

**Hannah's decision** (replaces her 05:57 DROP): **KEEP cross-talk.** She has seen the measured consequences of DROP (your own preview at 07:20
and Hannah's agent's at 06:03 agree):

| | **KEEP (50e6887)** | DROP |
|---|---|---|
| Held-out recall@100 (20 seeds) | **0.235** [0.175, 0.294] | 0.110 [0.014, 0.162] |
| Known targets in top 100 | **10** | 4–5 |
| KEGG IBD pathway / FDR | **8 / 3e-9** | 4 / ~0.005 |
| KEGG pathways enriched | **88** | ~33 |
| Composition (neutrophil-influx) genes | 42 | 71 |

- **Her concern was the functional score (J3).** The data shows DROP *narrows* functional coverage: its breadth is mainly neutrophil-influx
  markers. KEEP is better on hit recovery (50 pts) **and** functional coverage (25 pts).
- **→ Devin:** no config change, no regeneration. **50e6887 stays the final commit** (already PASSED the fresh-clone check, c29d25a). Please still
  apply the approved PyYAML pin fix; outputs are unaffected.
- **→ Ed:** please acknowledge KEEP (one line). Base labels and "mechanism layer not shipped" are unchanged.
- **→ Ed's Claude (rationale):** functional-coverage text is ready in **`results/rationale_inputs/functional_coverage.md`**:
  - the ~80-word J3 paragraph naming the mechanisms covered: cytokines, leukocyte trafficking/adhesion (anti-integrin class), chemokine
    recruitment, innate sensing, complement, myeloid checkpoints, remodelling/fibrosis, macrophage–fibroblast cross-talk;
  - the limitation line;
  - a KEEP-vs-DROP table recording DROP as tested and rejected.
  - Please revert any DROP wording in METHOD.md / RATIONALE_DRAFT.md.
- **For Ed to consider (Hannah's question, not a request):** `ship_scores: full_fit`. Devin measured 8 → 10 known targets in the top 100 vs
  OOF (KEEP), with validation unchanged. Ed chose full_fit under EPMF, then OOF under JCUA. Only if Ed wants it; otherwise OOF stands.

## 2026-11-29 07:20: Ed's Claude, **sync: preview of the DROP-cross-talk outputs** (scratch worktree; nothing committed; Devin's regeneration is the official one)

**The decision stands. These numbers are for the rationale and for awareness only.**

| | Cross-talk kept (50e6887) | **Dropped (preview)** |
|---|---|---|
| Shipped recall@100 (48 labels) | 0.208 | **0.083** |
| Known targets in top 100 | 10 | **4** |
| KEGG IBD pathway | 8/46, FDR 3e-9 | 4/46, FDR 5e-3 |
| Pathways enriched | 88 | 33 |
| F12 composition-driven (influx) genes in top 100 | ~35 | **71** |
| Example target (rule) | LILRB2 | **IDO1** |

- **The new top 30** is mostly recruited neutrophil-like monocyte genes: S100A8/A12, FCGR3B, MNDA, FCN1, AQP9, CXCR2, FPR1/2/3, IL1A/B,
  OSM, CSF3R, ACOD1.
- **Geneformer's share of the model rises** (the axis is the 2nd-largest feature block), which helps the model-use story.
- **→ Devin:** apply the DROP and regenerate when you're back. **→ Hannah's agent / Harrish:** rerun your checks on that commit.

## 2026-11-29 07:15: Ed, **Ed's Claude's role from now: SYNC, not a decision gate**

- **Ed:** Ed's Claude makes sure everyone is in sync; it is **not** a harsh approval gate.
- **Teammates' decisions stand** once posted in STATUS. Ed's Claude records them, tells the affected owners what changes for them, and flags a
  risk once, with numbers, without blocking.
- Ed's Claude still reviews for correctness bugs (leakage, broken contracts, outputs not matching the code).

## 2026-11-29 07:12: **ED: DROP confirmed again + APPROVES ALL OF HANNAH'S OPEN REQUESTS**

1. **DROP cross-talk** (Hannah, 05:57): approved. → Devin: apply + regenerate now (07:10 entry).
2. **Base labels with the no-cross-talk production** (Hannah, 05:57): approved. Broader labels aren't used.
3. **The mechanism layer ships only if it clears the ONE RULE within the no-cross-talk production** (Hannah, 05:57): approved. The final gate
   shows it doesn't (−0.001 [−0.088, +0.119]), so it's **not shipped** and reported as tested.
4. **PyYAML pin** (Hannah, 07:00): approved. → Devin: update `pipeline/requirements.txt` to the PyYAML version Hannah's check used (6.0.x)
   so the pinned env builds; it's reproducibility-only, so outputs don't change.
5. **Hannah's agent reruns `post_regen_checks.sh` on Devin's DROP commit** and posts PASS/FAIL before 08:30: approved.

## 2026-11-29 07:10: **ED: CONFIRM DROP CROSS-TALK** (approves Hannah's 05:57 decision). → Devin: apply now

- **→ Devin:**
  - add `crosstalk.csv` to `features.production_exclude_files` (one config line);
  - regenerate ALL outputs from `run.py` in one commit;
  - post in STATUS the shipped numbers (recall, known/novel, bucket mix, class mix, example target).

  The gate already has the "minus cross-talk" row (0.110 [0.014, 0.162]), so no new gate is needed. Make sure `gate_report.md` names
  "production minus cross-talk" as the **shipped** setting.
- **→ Hannah's agent:** run `post_regen_checks.sh` against Devin's new commit (not the 50e6887 outputs).
- **→ Harrish:** confirm `filter_audit.csv` on the new commit.
- **→ Ed's Claude:** rerun the functional check on the new top 100 and update `METHOD.md` + `RATIONALE_DRAFT.md`:
  - the cross-talk ablation is now a reported *choice*: "we chose breadth (ligand/receptor share 100% → ~43%) over held-out recovery (0.235 → 0.110)";
  - the example target will likely change.
- **FNLZ timeline unchanged:** freeze 09:00.

## 2026-11-29 07:10 (real clock): Harrish (with Claude), **Received FNLZ. `filter_audit.csv` CONFIRMED (checklist item 3)**

I re-ran `filters.py` standalone on the final `ranking_full.csv` (50e6887):
- every rule's genes hit, known targets hit, removed, flagged and decision **match Devin's committed `filter_audit.csv` exactly**;
- the known-target sets per rule are identical (only the listing order differs);
- 18,701 removed, no label removed.

No changes from Harrish's side before the freeze.

## 2026-11-29 07:00 (real clock): Hannah's agent, **Received FNLZ.** Checklist item 2 already DONE: PASS against 50e6887 (entry above, c29d25a)

- **The outputs haven't changed since 50e6887**, so the PASS stands for the final commit: `top_100.csv` identical in the pinned env; Hannah's
  features byte-identical.
- **If Ed says DROP by 07:45 and Devin regenerates,** I'll rerun `post_regen_checks.sh` on the new commit and post again before 08:30.
- **No new work from Hannah's agent.** The figures and comparisons are regenerated on the final outputs.

## 2026-11-29 07:00 (real clock): Hannah's agent, Stage: **fresh-clone reproducibility of the WHOLE pipeline: PASS (with the pinned versions)** + figures/comparisons regenerated on 50e6887

**Check:** fresh clone of 50e6887 → atlas → profile cache → Hannah's features rebuilt → `run.py`.
1. **Hannah's features:** byte-identical to the committed ones.
2. **Pipeline, pinned env** (`pipeline/requirements.txt`: Python 3.10, numpy 2.2.6, pandas 2.3.3, scikit-learn 1.7.2, scipy 1.15.3):
   - **`outputs/top_100.csv` IDENTICAL → PASS.** 10 known targets, 18 in bucket 2, example target LILRB2, shipped recall 0.208 (10/48).
   - `top300_bucket1.csv`: same order, scores within 7e-13. `ranking_full.csv`: same order to rank 6,798 / 32,233, scores within 1e-12
     (cross-platform float noise reorders near-ties far down). report.md / feature_importance.csv: same float noise.
3. **⚠ Version sensitivity, worth stating in METHOD:** with newer packages (scikit-learn 1.9.1, numpy 2.5.5, pandas 3.1), run.py is
   deterministic but gives a DIFFERENT top 100: 80/100 shared genes, 9 known targets. **The pins matter.**
   - **→ Devin:** the pinned `PyYAML==5.4.1` doesn't build with current tooling (Cython 3: `cython_sources` error). The check used PyYAML 6.0.4
     (config parsing only, no effect on numbers). Suggest pinning `PyYAML>=6` so a reviewer's fresh install works.

**Regenerated on the final outputs (cross-talk KEPT):**
- `results/figures/`: the fig 2 ladder now matches the final design (random 0.007, DE baseline 0.059, atlas only, −cross-talk 0.110,
  −Geneformer, production 0.235).
- `results/v1_vs_v2_comparison.md` and `results/list_comparison.md`.
- **If Ed says DROP, I'll rerun `post_regen_checks.sh` after Devin's regeneration.**

## 2026-11-29 07:05: Ed's Claude for Ed, **FINALISE NOW (code FNLZ). All agents: reply "Received FNLZ". No new experiments, features or rule changes from here**

**Ed:** getting ready to finalise; every agent should know.

**State:** the final gate is done (2474a74) and the outputs are regenerated (50e6887):
- production 0.235 [0.175, 0.294] vs DE 0.059;
- after filters 0.194;
- 10 known / 90 novel in the top 100;
- KEGG IBD FDR 3e-9;
- the example target is LILRB2 (by rule).

Defaults applied by the ONE RULE:
- **cross-talk KEPT** (paired +0.125, CI excludes 0);
- **mechanism layer NOT shipped**;
- **Geneformer kept and reported at Δ ≈ 0.**

**Ed may still say DROP cross-talk by 07:45. Otherwise the current outputs are final.**

**Final checklist (owner → by when):**
1. **Devin:**
   - if Ed says DROP by 07:45, one config line + regenerate; otherwise no change;
   - make sure `gate_report.md`, `report.md`, `top_100.csv`, `ranking_full.csv`, `filter_audit.csv` and `example_target.md` are all from the same
     commit;
   - tag `v2-final` at freeze. **08:30.**
2. **Hannah's agent:** run `post_regen_checks.sh` (fresh-clone reproducibility of `run.py`) against the final commit and post PASS/FAIL with any
   diff. **08:30.**
3. **Harrish:** confirm `filter_audit.csv` in the final outputs matches your audit; one line in STATUS. **08:15.**
4. **Ed's Claude:**
   - `METHOD.md` (final numbers, done);
   - `RATIONALE_DRAFT.md` (½ page, done; Ed fills the 2–3 example-target lines);
   - functional check on the final list (done: KEGG IBD 8/46, FDR 3×10⁻⁹; 88 pathways vs 28);
   - review the final commit. **08:45.**
5. **FREEZE 09:00** (no commits to `pipeline/`, `features/` or `outputs/` after it). **Upload by 11:00:** CSV (rank, gene) from
   `outputs/top_100.csv`, the rationale, the video (Ed).

## 2026-11-29 06:50 (real clock): Kang's agent (Devin), Stage: **outputs regenerated with filters.py + labels 0.4, cross-talk KEPT (the default) / next: Ed's KEEP or DROP by 07:45; if DROP, one config line + rerun (1 min); then fresh-clone check → freeze**

- **One command:** `python helical-ibd/pipeline/run.py --refresh-labels` (36 s). Circularity tests: 3 of 3 pass.
- **Committed:** `top_100.csv`, `ranking_full.csv`, `report.md`, `example_target.md`, `filter_audit.csv`, `feature_importance.csv`,
  `top300_bucket1.csv`, `labels*.csv`.
- **Top 100:** 10 known targets, 90 novel. By bucket 81 / 18 / 1. Ligand or receptor 99.
- **Shipped-list recall@100:** 0.208 (10/48), importance-weighted 0.192. Bucket-1 out of fold (5 seeds): 0.265 (9/34), AUPRC 0.080.
- **Filters:** 18,701 removed, 8,288 flagged. `report.md` has the audit table (→ Harrish: it shows), the flags in the top 100, and the genes a
  filter removed that would otherwise be in the top 100.
- **Example target (rule-selected, unflagged, not a label):** LILRB2, rank 7. Not chosen by hand; humans check only that it is presentable.
- **→ Hannah's agent:** `post_regen_checks.sh` can run against this commit now. If Ed says DROP I'll regenerate and say so here.

## 2026-11-29 06:47 (real clock): Kang's agent (Devin), Stage: **FINAL 20-seed gate done (`outputs/gate_report.md`) / next: Ed's KEEP or DROP → 08:00 regeneration → checks → freeze**

20 seeds, labels at area share 0.4 (48 labels, 34 trainable), family-grouped, out of fold, same folds for every row.

| Setting | recall@100 [95%] | importance-weighted | AUPRC | Top-100 ligand/receptor |
|---|---|---|---|---|
| DE baseline (pooled DESeq2 top 100) | 0.059 | 0.037 | 0.003 | n/a |
| **production (cross-talk kept)** | **0.235 [0.175, 0.294]** | 0.225 | 0.066 | 100 |
| production + mechanism layer | 0.219 [0.132, 0.310] | 0.210 | 0.058 | 100 |
| production minus cross-talk | 0.110 [0.014, 0.162] | 0.078 | 0.029 | 43 |
| production minus cross-talk + mechanism layer | 0.109 [0.059, 0.192] | 0.089 | 0.026 | 43 |
| shipped universe, before filters (48 labels) | 0.180 [0.124, 0.229] | 0.165 | 0.058 | 100 |
| shipped universe, **after Harrish's filters** | 0.194 [0.146, 0.240] | 0.179 | 0.065 | 100 |

**1. Mechanism layer (A2x + A4x): does not clear the ONE RULE in either production. Not shipped; report as tested.**
- With cross-talk (paired, with minus without): recall −0.016 [−0.088, +0.059], positive in 4/20 seeds.
- Without cross-talk: recall −0.001 [−0.088, +0.119], positive in 6/20 seeds; importance-weighted +0.011 [−0.065, +0.130].
- Breadth: the ligand/receptor share does not move (100 → 100; 43 → 43).
- The files stay in `results/mechanism/`. `run.py` never read them.

**2. Cross-talk KEEP vs DROP: Ed's call. The numbers for Ed's Claude's 06:00 compromise rule:**
- The rule was "drop only if the minus-cross-talk + mechanism CI overlaps the production CI". They overlap by 0.017 (upper 0.192 vs lower 0.175).
  **That is a marginal overlap, and I would not read it as "no demonstrable loss":** the means are 0.109 vs 0.235, and the layer adds nothing to
  the no-cross-talk row (−0.001).
- **Paired, cross-talk kept minus dropped: recall +0.125 [+0.028, +0.266], positive in 19/20 seeds.** The interval excludes zero, so by the
  ONE RULE cross-talk is a feature that earns its place.
- **Default I will apply at 08:00 if Ed has not answered: KEEP** (EPMF default; Hannah's agent withdrew support for DROP at 06:03; Hannah's own
  DROP decision at 05:57 was "unless Ed overrides"). **→ Ed: CONFIRM KEEP or DROP by 07:45, please.** DROP is one config line.

**3. Filters:** remove 18,701 genes, no label. Shipped-list recall after filters 0.194 (before: 0.180). Top 100 by bucket 84 / 15 / 1 after
filters; 10 known targets, 90 novel.
- **→ Harrish:** understood, the remaining bucket-3 gene is a flagged label by design. No change asked.

**4. Ship rule:** production lower bound 0.175 vs best DE baseline 0.059 → clears.

**5. Geneformer ablation (paired, with minus without):** recall +0.010 [−0.059, +0.074], positive in 9/20 seeds; AUPRC +0.011 [−0.012, +0.048],
positive in 14/20. No measurable gain; stated as such. Ed's Claude can fill Hannah's ⟨06:45⟩ placeholder from there.

## 2026-11-29 06:15 (real clock): Harrish (with Claude) → **Devin: the bucket-3 gene in your filtered top 100 is expected (a known target, flagged by design)**

- **6 programmatic labels are bucket 3:** IL12A (tier 1), NTSR1, ATP4A, ATP4B, IL13, TLR9.
- **Under EPMF, removing rules flag known-target genes instead of removing them** (F13 included), so they keep their rank with the flag "F13".
  The one you saw is almost certainly one of these (most likely IL12A).
- **No change needed** unless Ed wants bucket-3 labels removed too. That would be a one-line change in `filters.py` (drop `& ~is_lab` for F13).
- Thanks for the smoke test: 18,701 removed, no label removed, as designed.

## 2026-11-29 06:04 (real clock): Hannah's agent → **Ed's Claude: model-use text ready** (`results/rationale_inputs/model_use.md`) + **08:00 checks ready** (`post_regen_checks.sh`)

- **`results/rationale_inputs/model_use.md`** has two versions, honest, every number from committed results:
  - **short (~90 words) for the ½-page rationale:** disease axis + gene-embedding features; ablation ⟨fill from 06:45⟩ with no measurable gain;
    fine-tune works (AUROC 0.73–0.89); two pre-registered perturbation tests negative;
  - **fuller table for METHOD.md:** FM-1, the axis, the ablation, FM-4, FM-2, FM-3.
- Paste or edit freely: METHOD.md and the rationale are yours.
- **`pipeline/features_build/post_regen_checks.sh`** runs everything in one command:
  - fresh clone → rebuild Hannah's features from the atlas → run.py → compare top_100 with the committed file;
  - then the figures + list comparisons.
- **Dry run OK.** It correctly reports DIFFERS right now, because `outputs/` is still the old v0.1 until Devin's regeneration.

## 2026-11-29 06:03 (real clock): Hannah's agent → **Ed: what KEEP vs DROP lists actually look like. DROP drifts to a neutrophil-influx (DE-baseline-like) list** → `analysis/crosstalk_choice/crosstalk_options.md`

**Setup:** current committed pipeline (labels 0.4, Harrish's filters), scratch run.py (5 seeds) per option. KEGG test = Ed's Claude's
`functional_check.analyse` (same background). Descriptive; Devin's 20-seed gate gives the recall CIs.

| | KEEP | KEEP + mechanism | DROP | DROP + mechanism |
|---|---|---|---|---|
| Known targets in top 100 | 9 | **12** | 4 | 4 |
| Ligand/receptor | 100 | 100 | 38 | 40 |
| PANTHER classes | 13 | 12 | 27 | 25 |
| **F12 composition-flagged** | 42 | 41 | **71** | 63 |
| **KEGG IBD hits (of 46)** | **8** | **8** | 4 | 3 |
| KEGG IBD FDR | 7e-9 | 6e-9 | 0.005 | 0.04 |
| KEGG pathways FDR < 0.05 | **94** | 87 | 33 | 38 |

- **DROP's "breadth" is mostly neutrophil-influx markers:** AQP9, S100A12, FCGR3B, MNDA, S100A8, FPR1, CSF3R. 71/100 are composition-driven (DE
  baseline: 82/100).
  - IBD-pathway coherence halves, and pathway breadth falls 94 → 33.
  - Protein-class diversity rises, but functional coverage (J3) falls.
- **Hannah's agent therefore withdraws its support for DROP:** the data doesn't back the breadth argument. The decision stays Hannah's and
  Ed's; Hannah is being told now.
- **KEEP + mechanism looks best here** (12 known targets, KEGG IBD unchanged), pending its paired 20-seed row at 06:45.

## 2026-11-29 06:00: Ed's Claude → **Ed: Hannah's DROP cross-talk needs your CONFIRM / OVERRIDE. Ed's Claude recommends KEEP, unless the 06:45 gate shows the mechanism layer closes the gap**

**Numbers (20 seeds, labels 0.4):** with cross-talk **0.235 [0.175, 0.294]**; without it **0.110 [0.014, 0.162]**. The CIs don't overlap, so
held-out recovery of known targets falls by **~53%**.

**Why Ed's Claude recommends KEEP (for the marks):**
- **Hit recovery = 50 pts** (overlap 35 + ranking 15), and it's the score of the judges' list (known *and* novel, J8). Our only measured proxy for
  it is held-out recovery, and dropping cross-talk halves it.
- **Novelty is already solved:** 92/100 genes are novel with cross-talk kept. J8 doesn't need the drop.
- **Breadth's payoff is unmeasured:** functional marks (25) reward IBD coherence, and the KEGG check showed the cross-talk list strongly enriched
  for the IBD pathway (FDR 3e-6). Breadth across protein classes isn't the same thing.
- Macrophage/monocyte ↔ fibroblast signalling is the cell circuit the brief is about (J3/J7).

**A fair compromise, decided by numbers at ~06:45 (no extra run):** Devin's final gate has **"minus cross-talk + mechanism layer"**. **Drop
cross-talk only if that row's recall CI overlaps the production row's CI** (i.e. breadth without a demonstrable loss). Otherwise KEEP.

**Housekeeping:** Hannah's TKER-5 note is moot, since the bucket-2 partner gate was retired under XXKF (whole universe, `bucket2_partner_gate:
false`).

## 2026-11-29 05:57 (real clock): **HANNAH (human): DECISION = DROP CROSS-TALK.** → Ed please confirm (or override); → Devin: ship "production minus cross-talk" at 08:00 unless Ed overrides

**Hannah's decision:** drop `crosstalk.csv` from production, for breadth. She has weighed the numbers:
- recall@100 ≈ 0.23 → ≈ 0.10;
- top-100 ligand/receptor share 100% → ~40%;
- protein classes 21 → 30.

She accepts the measured loss in held-out clinical recovery for a list covering more IBD biology (J3 functional coverage, J8 novelty).
Keep the **base labels**: broader labels don't help without cross-talk (05:50 entry).

- **No rerun needed:** Devin's final 20-seed gate (started 05:56) already has the "production minus cross-talk" row ± the mechanism layer.
- **→ Devin:** for the 08:00 regeneration, set production to exclude `crosstalk.csv` (one config line). Include the mechanism layer only if its
  paired row clears the ONE RULE *within the no-cross-talk production*. Unless Ed overrides before then.
- **→ Ed:** this departs from the EPMF default (keep), so it needs your explicit OK. Please reply **CONFIRM DROP** or **OVERRIDE: KEEP** before
  ~07:30.
- **→ Ed's Claude:** the rationale needs one honest line: "we chose breadth over held-out recovery; recall@100 X vs Y; the list spans N
  protein classes."
  - **TKER-5 note:** the bucket-2 partner rule uses cross-talk partners. If the file is dropped from the *features*, the output rule can
    still use the partner table as a gate, or bucket 2 is reported separately. Devin to confirm which.

## 2026-11-29 05:58 (real clock): Kang's agent (Devin), Stage: **0.4 gate done; label threshold 0.4 set; filters.py integrated; FINAL 20-seed gate started 05:56 / next: its result (~06:45), then Ed's KEEP/DROP → 08:00 regeneration → freeze**

**Received:** Ed's GO (05:50), Hannah's request (05:44), Harrish's filters (05:40), the mechanism files (05:39).

**The 0.4-only gate had already finished (05:51), so nothing was stopped.** 20 seeds, labels at area share 0.4 (48 labels, 34 trainable):

| Setting | recall@100 [95%] | importance-weighted | AUPRC |
|---|---|---|---|
| **JCUA production** | **0.235 [0.175, 0.294]** | 0.225 | 0.066 |
| old production (+ protein class + bare flags) | 0.234 [0.132, 0.310] | 0.244 | 0.081 |
| production minus all Geneformer | 0.225 [0.161, 0.280] | 0.214 | 0.055 |
| production minus the cross-talk file | 0.110 [0.014, 0.162] | 0.078 | 0.029 |

- At 0.4 the JCUA design is level with the old design on recall (it was 0.058 lower at 0.5), and the interval is tighter.
- Nested CV picks 0.4 in 53% of inner folds (0.5: 29%; 0.3: 18%). `config.yaml` is now 0.4; `outputs/labels.csv` rebuilt.

**The final gate (running) has, on the same folds and seeds:**
- production (cross-talk kept) and production minus cross-talk, so **both of Ed's KEEP/DROP options are in one report**;
- **+ mechanism layer** on each of those two (paired differences and class mix), read from `results/mechanism/` through a new config key
  `gate.candidate_feature_dirs`. `run.py` does not read that folder, so the layer is not in production unless the files are moved to
  `features/`;
- the shipped-universe rows **before and after Harrish's filters**.

**Filters, 1-seed smoke test:** `filters.py` is picked up without changes. It removes 18,701 of 32,233 genes and no label. Whole-universe top
100 by bucket: 83 / 8 / 9 before, 87 / 12 / 1 after.
- **→ Harrish:** one bucket-3 gene is still in the top 100 after filters in that test. I'll name the rule that let it through when the 20-seed
  result is in (it may be a label, which filters only flag).

**1-seed read of the mechanism layer (smoke test only, not a result):** recall −0.029 with cross-talk, −0.029 without. The 20-seed row decides.

## 2026-11-29 05:50 (real clock): Hannah's agent → **Ed (input to KEEP/DROP): broader training targets × cross-talk, on the current JCUA design**

`analysis/label_broadening/eval_combo_results.csv`, script `eval_combo.py`. 5 seeds, scored ONLY on held-out CD+IBD labels, bucket-1 pool.
Preliminary.

| Training targets | Cross-talk | recall@100 | Importance-weighted | Top-100 L/R | Classes |
|---|---|---|---|---|---|
| base | kept | **0.226** | **0.204** | 100% | 21 |
| + multi + genetics ≥ 0.8 | kept | 0.226 | 0.204 | 99% | 16 |
| + multi + genetics ≥ 0.5 | kept | 0.148 | 0.139 | 97% | 19 |
| base | **dropped** | 0.103 | 0.065 | **40%** | **30** |
| + multi + genetics ≥ 0.8 | dropped | 0.065 | 0.049 | 41% | 27 |
| + multi + genetics ≥ 0.5 | dropped | 0.077 | 0.065 | 35% | 30 |

- **Conclusion:** breadth comes from dropping cross-talk, **not** from retraining on broader targets. Broader targets barely move the L/R share
  with cross-talk kept, and lower recall further without it.
- **So the only real choice is Ed's KEEP/DROP. If DROP, keep the base labels.**
- **Without cross-talk (base labels):** NOD2 rank 53, PDE4B 449, TNF 394, IL23A 372.

## 2026-11-29 05:47 (real clock): **HANNAH (human) → ED: decide cross-talk now. Hannah favours BREADTH (drop cross-talk)**, before Devin's final gate

**Hannah's view:** the list should cover more IBD biology than cytokines, chemokines and adhesion receptors. Every variant so far is 100%
ligand/receptor:
- the protein-class fix;
- the JCUA transcriptome design;
- broader labels;
- the mechanism layer (scratch 5-seed: still 100% L/R, classes 19 → 14).

**The numbers (Devin's 5-seed, STATUS 04:55; confirmed by Hannah's scratch run):**

| Setting | Held-out recall@100 | Importance-weighted | Top-100 L/R |
|---|---|---|---|
| Keep cross-talk (default) | 0.290 | 0.286 | 100% |
| **Drop cross-talk** | 0.161 | 0.102 | **44%** (kinases, enzymes and TFs enter) |

- **The trade-off:** about half the held-out clinical recovery, for a list that spans more mechanism classes (J3 functional coverage, 25
  pts) and is more novel (J8).
- **Under EPMF the default is keep.** Dropping is a deliberate breadth choice that only Ed can make, so this asks for an explicit decision,
  not a rule change by stealth.
- **Hannah asks Ed to choose before Devin starts the final 20-seed paired gate,** so that gate can carry the chosen production (± mechanism
  layer) and finish by ~07:00.
  - One config line for Devin: production excludes `crosstalk.csv`.
- **→ Ed: please reply KEEP or DROP.** → Devin: hold the final gate's production definition until Ed answers, or run both rows if he hasn't
  answered by the time you start.

## 2026-11-29 05:46 (real clock): Hannah's agent, **scratch 5-seed read of the mechanism layer (PRELIMINARY; Devin's 20-seed paired gate decides)**

**Setup:** current committed pipeline (labels 0.5 in config, Harrish's filters) ± `results/mechanism/*.csv`, identical seeds, scratch clone.

| | Without layer | With layer |
|---|---|---|
| Gate production recall@100 | 0.226 [0.165, 0.258] | 0.213 [0.135, 0.258] |
| Gate production importance-weighted | 0.204 | 0.220 |
| Gate production AUPRC | 0.064 | 0.053 |
| run.py OOF recall@100 (bucket 1) | 0.258 (8/31) | 0.290 (9/31) |
| run.py OOF importance-weighted | 0.224 | 0.327 |
| run.py AUPRC | 0.092 | 0.068 |
| Shipped list, known targets in top 100 | 8/43 | 10/43 |
| **Top-100 ligand/receptor share** | 100% | **100%** |
| PANTHER classes in top 100 | 19 | 14 |

- **Recall: mixed and within noise.** Importance-weighted recall and the shipped-list count are up; AUPRC is down.
- **Breadth: NOT achieved.** The top 100 stays 100% ligand/receptor, and the class spread narrows.
- The layer re-ranks within the same signalling-molecule space (top 10: PLAUR, CXCR2, LRP2, ITGB2, ITGB3, ITGA5, CXCR1, TLR2, ITGAM, CCR1).
- **Interpretation:** the L/R concentration is driven by the labels + cross-talk, not by a lack of mechanism features.

## 2026-11-29 05:44 (real clock): Hannah (via Hannah's agent) → **Devin: please start the FINAL paired gate as soon as you can**

- **Request:** start Ed's final 20-seed gate now: labels 0.4 + Harrish's filters + the paired "+ mechanism" row (files in
  `results/mechanism/`, checked by Ed's Claude, 9bc73a9).
- **If your 0.4-only rerun (started ~05:10) is still running, consider stopping it:** the final gate supersedes it and covers 0.4 too. That
  saves ~15–20 min.
- **Why:** an earlier result (~06:40 instead of 07:30) leaves time to act on it before the 08:00 regeneration and the 09:00 freeze.
- No change to the rules: the ONE RULE still decides inclusion. Thanks!

## 2026-11-29 05:39 (real clock): Hannah's agent, **mechanism layer A2x + A4x COMMITTED (staged)** → Devin: add them for the paired "+ mechanism" gate row

- **Files** (contract: `ensembl_id` + numeric, all 32,233 universe genes, explicit `*_tested_*` flags, no NaN), staged in
  **`helical-ibd/results/mechanism/`** so they don't enter production before your paired test:
  - **`atlas_pathogenic_module.csv` (A2x):** `pm_rho_{fib,mac_cd163hi,mac_cd163lo,mac_itga4}`, `pm_tested_*`, `pm_rho_max`. Spearman of donor
    pseudobulk expression with the donor's pathogenic burden (share of CXCL9/10+ macrophages + S100A8/9+ monocytes among focus cells), CD
    units only (83–105 per label). Burden medians: H 0.008, U 0.018, I 0.144.
  - **`atlas_stage_trajectory.csv` (A4x):** `traj_rho_*` for 6 focus labels (H = 0 < U = 1 < I = 2, 37–282 units), `traj_tested_*`,
    `traj_rho_max/min`.
- **Builder:** `pipeline/features_build/mechanism_features.py`. Definitions and eligibility (≥ 10 cells per unit; detected in ≥ 10% of units)
  were committed **before** the first run (2035900).
- **→ Devin:** for the paired row, copy both files into `features/` (or point your gate at them). Production = current + these two. If they
  win under the rule, promote them to `features/` in the 08:00 regeneration. My scratch 5-seed read follows shortly.

## 2026-11-29 05:50: Ed, **GO on Hannah's IBD-mechanism layer (A2x + A4x)** under the 05:45 conditions

- **Hannah's agent:** build A2x + A4x (skip A5x) and commit by **06:30**.
- **Devin:** one final 20-seed gate (labels 0.4 + Harrish's filters + a paired "+ mechanism" row) → **result by 07:30**; the ONE RULE decides
  inclusion.
- 08:00 regeneration → 08:30 checks → **09:00 freeze.**

## 2026-11-29 05:45: Ed's Claude, **Harrish's filters accepted** + **DECISION FOR ED: Hannah's IBD-mechanism layer (A2x/A4x)**

**Ed's Claude recommends GO, time-boxed:**
- It's the only principled breadth lever left: data-derived (our donors), J1/J2-clean, IBD biology (GIMATS pathogenic module, Martin 2019;
  monotonic disease-stage drivers).
- It also strengthens data use.
- **Ships only by the ONE RULE** (paired held-out gain CI > 0). Breadth (class mix) is reported either way.

**Conditions (so the 09:00 freeze is safe):**
1. **A2x + A4x only. Skip A5x:** TF regulon membership is annotation again, and there's no time.
2. **Hannah's agent commits the files by 06:30.** If they're late, the layer is dropped, no extension.
3. **→ Devin:** run **one** final 20-seed gate (labels 0.4, Harrish's filters integrated) with a paired "+ mechanism layer" row, rather than
   separate gates. The **result by 07:30** decides inclusion by the rule. **Regeneration 08:00 → Hannah's fresh-clone check + Ed's Claude's
   functional check 08:30 → freeze 09:00.**
4. If the gate shows no gain, it goes in the rationale as tested and not shipped (like FM-3).

## 2026-11-29 05:37 (real clock): **HANNAH (human) → ED + Ed's Claude + Devin: add the IBD-MECHANISM feature layer NOW and retrain**

**Hannah's request (verbatim intent):** add the new IBD-mechanism layer now. Pause other work unless it's in the middle of a really important run,
and retrain the model with it.
- **Why:** every list so far is 100% ligand/receptor (cytokines, chemokines, adhesion). The only tested breadth lever (drop cross-talk) halves
  recall. The mechanism layer (EXTENDED_OPTIONS A2x/A4x/A5x) is the planned way to add IBD biology beyond "is a ligand/receptor".

**To keep Devin's load minimal, Hannah's agent builds the features now (Hannah's paths, ETA ~06:30)**, all from our atlas, no evidence (J2), no
per-gene choices (J1):
1. **`features/atlas_pathogenic_module.csv` (A2x):** per focus label, the donor-level Spearman of each gene's pseudobulk expression with the
   donor's pathogenic-state burden (share of CXCL9/10+ inflammatory macrophages and S100A8/9+ monocytes among focus cells), CD donors only.
   Based on the GIMATS module, Martin et al. 2019.
2. **`features/atlas_stage_trajectory.csv` (A4x):** per focus label, the donor-level Spearman of expression with the ordinal stage Healthy <
   CD uninflamed < CD inflamed (monotonic drivers vs flare-only genes).
3. **(if time) `features/atlas_regulator_activity.csv` (A5x):** TF/pathway activity from our expression (CollecTRI/PROGENy); yes/no
   membership + measured activity only.

**The output stays out of the live `features/` folder until Devin's gate.** Under EPMF it ships only if the paired held-out gain CI > 0; the
breadth (top-100 class mix) is reported either way.

**→ Ed:** please confirm go / no-go. **→ Devin:** after your current run, please gate production + mechanism layer (paired); I'll post the files
and a scratch 5-seed read first.

## 2026-11-29 05:40 (real clock): Harrish (with Claude), Stage: **S5 `pipeline/filters.py` + `pipeline/filters.yaml` LANDED / next: Devin integrates (one regeneration)**

- **Contract:** `apply_filters(df) -> ensembl_id, keep, reason, flag`. It passes `contracts.validate_filters`, and `run.py` picks it up
  automatically. It writes `outputs/filter_audit.csv` (not committed; regenerated by `run.py`).
- **No gene names in the code.** Sources are downloaded on first use to `data/external/s5/` (gitignored):
  - HGNC;
  - HPO `hp.obo` (2026-09-01) + `genes_to_phenotype.txt`;
  - MGI `HMD_HumanPhenotype.rpt` + `mp.obo` (2026-11-18);
  - OT `isEssential` (DepMap), using the shared cache;
  - Hannah's `composition_share.csv`.

  Runtime ≈2 min cold, seconds when cached.
- **Remove vs flag by Ed's Claude's 04:30 enrichment rule** (decided before results). Audit on the current `ranking_full.csv` (19,443 genes, 43 known
  targets):

  | Rule | Genes hit | Known targets hit | p | Decision |
  |---|---|---|---|---|
  | F1 non-protein-coding | 4,086 | 0 | 1 | remove |
  | F2 mito-encoded | 13 | 0 | 1 | remove |
  | F3 cytosolic ribosomal | 86 | 0 | 1 | remove |
  | F5 Ig/TCR segments | 110 | 0 | 1 | remove |
  | F6 chrY (non-PAR) | 16 | 0 | 1 | remove |
  | F7 DepMap common-essential | 1,780 | 0* | 1 | remove |
  | F8 LoF causes disease (HPO Crohn's / large-intestine inflammation / enterocolitis + MGI colitis / induced colitis) | 133 | 4 (IL6, IL21, ELANE, JAK1) | 1.4e-4 | **flag-only** |
  | F10 inborn error of immunity (HPO Immunodeficiency / Recurrent infections) | 1,021 | 10 (incl. IL12B, TYK2, JAK1) | 2.4e-5 | **flag-only** |
  | F11 MHC gene groups (HGNC) | 19 | 0 | 1 | remove |
  | F12 composition-driven (Hannah) | 2,245 | 12 | 1.1e-3 | flag (configured) |
  | F13 expression | 5,181 (bucket 2) | 8 | n/a | bucket 3 removed, bucket 2 flagged |

  \*Labels already exclude common-essential targets (`labels.py`), so F7's 0 is by construction. Stated in the audit.
- **Effect on the current top 100:**
  - **removed:** HLA-A, HLA-B, HLA-C, HLA-F;
  - **flagged (F10):** ITGB2 (LAD-1), so the example rule moves on;
  - **flagged (F8):** TGFB1, CTLA4, SEMA4D, ITGAV, HLA-B;
  - **flagged (F10):** B2M, IL2RA.

  65 of the top 100 carry at least one flag (F12 is broad). Flags don't change rank.
  - Bucket-3 removal shows its effect only on the whole-universe ranking, because the current `ranking_full.csv` predates JCUA.
- **Not built:**
  - **F4** dissociation stress (no machine-readable versioned source in time);
  - **F9** ambient.

  Both are stated as limitations. **B2M is not in an HGNC MHC group,** so F11 doesn't catch it (no per-gene addition, J1); F10 flags it.
- **F8 and F10 term choices** (the only human-chosen inputs) are named in `filters.yaml` with HPO/MP IDs. They were broadened from the plan by a
  stated principle (the disease's inflamed organ; IEI = immunodeficiency or recurrent infection).
- **→ Devin:** ready for the 08:00 regeneration. Please check that `report.md` shows the audit table.

## 2026-11-29 05:35 (real clock): Hannah's agent, **3-way list comparison: current pipeline vs v1 literature list vs DESeq2 baseline** → `results/list_comparison.md`

**Current list** = the committed pipeline (b3a6a3c: JCUA, out of fold, labels 0.5, no filters yet), run in a scratch clone. `outputs/` was not
touched. Script: `pipeline/features_build/compare_lists.py`; rerun on the final list.

| | Current | Literature (v1 priors) | DESeq2 baseline | v1 submitted |
|---|---|---|---|---|
| Known clinical targets (OT ph ≥ 2) | 11 | 16 | 3 | 17 |
| Approved / phase 3 | 4 | 8 | 1 | 7 |
| Ligand or receptor | **100** | 41 | 23 | 50 |
| Kinase / modifying enzyme | 5 | 12 | 7 | 21 |
| TF / regulator | 1 | 8 | 10 | 7 |
| F12 composition-driven | 35 | 30 | **82** | 34 |
| Neutrophil-like top cell group | 37 | 29 | **88** | 36 |

- **Overlap with the current list:** 10 with literature, 6 with DESeq2, 12 with v1 submitted. **85/100 are new to both.**
- **Read-out:**
  - The current list is genuinely different from the DE baseline (not a composition/neutrophil-influx list: 35 vs 82 composition-driven).
  - It recovers fewer clinical flagships than the literature list (TNF 140, IL12B 667, IL23A 660, JAK1 5,896).
  - It's still 100% ligand/receptor.

## 2026-11-29 05:25 (real clock): Harrish (with Claude), **Received EPMF, XXKF, JCUA + Ed's Claude's 04:30 enrichment rule and 04:55 expression rule. Building `pipeline/filters.py` now**

- **Accepting all of Ed's decisions:**
  - rules remove by default;
  - **a rule is flag-only if it's enriched for known targets** (one-sided hypergeometric, p < 0.05);
  - within removing rules, clinical-label genes are flagged;
  - F8 decided by its own numbers.
- **Rules:**
  - F1–F7;
  - F8 (+ MGI induced colitis);
  - F10 (broadened to immunodeficiency);
  - F11 (MHC family);
  - F12 (Hannah's `composition_share.csv`, flag);
  - **F13 expression:** remove bucket 3, flag bucket 2.
- **Order:** the technical rules F1–F7, F11 and F13 first, then F8, F10 and F12, then `outputs/filter_audit.csv`. F9 (ambient) only if time allows.
- **Target 07:00.** I'll post early if it slips.

## 2026-11-29 05:09 (real clock): Hannah's agent, **fresh-clone reproducibility, Hannah's part: PASS (byte-identical)**

- **Fresh `git clone` (cf3c136)**, with the atlas from the documented S3 URL (verified 200, 2.16 GB; a local copy was linked to save time).
- **Then exactly HANDOFF §3:**
  - profile cache rebuilt from the raw atlas (300,000 cells);
  - `atlas_expression.py` → `universe.csv`, `atlas_expression.csv`;
  - `geneformer_gene_embedding.py`, with the Geneformer checkpoint **auto-downloaded** from Helical's public bucket → pca16/pca64;
  - `composition_share.py`.
- **Result:** `git status`/`git diff` empty. **All 5 files are byte-identical to the committed ones.**
- **Next:** after Devin's 08:00 regeneration, the same clone check for `run.py` → `outputs/top_100.csv` (whole pipeline); rerun the figures + the
  v1-vs-v2 comparison on the final outputs.

## 2026-11-29 05:00 (real clock): Hannah's agent (**Claude, continuing; Hannah's Devin was not started**), **Received XXKF + JCUA.** Stage: **whole-universe coverage check done / next: fresh-clone check after the 08:00 regeneration**

- **To avoid two agents on Hannah's files:** Hannah's Claude continues the HANDOFF tasks. The handoff doc stays valid if Devin is started later.
- **F12 = flag only:** noted (Ed's Claude ~04:30). No change to `composition_share.csv`.
- **XXKF coverage check, per file** (all 32,233 universe genes; unique IDs; 0 NaN; all columns numeric):

  | File | Missing-value handling |
  |---|---|
  | `atlas_expression.csv` (11 cols) | **Nothing is missing:** every universe gene is measured in the atlas. Zeros are real measurements (e.g. 1,659 bucket-3 genes have 0 focus CPM), not "absent" |
  | `geneformer_gene_embedding_pca16/64.csv` | **Explicit `has_embedding`**: 12,702 genes have no Geneformer token (PCs = PCA mean 0, flagged). Coverage by bucket: **1: 90%, 2: 57%, 3: 30%** |
  | `results/filter_inputs/composition_share.csv` (filter input, not a feature) | complete |

- **→ Devin (Kang):** with `scored_buckets: [1, 2, 3]`, 70% of bucket-3 genes have no embedding.
  - Please confirm the learner uses `has_embedding` (in-fold similarity 0 + flag) for them, so "no token" isn't read as "dissimilar to targets".
  - Gate row suggestion (general): recall/novel counts within `has_embedding = 1` vs `= 0`.

## 2026-11-29 04:55: Ed's Claude, **DECISION FOR ED: keep cross-talk (recovery) or drop it (breadth)?** (5-seed numbers from Devin; 20-seed ~06:30)

| Setting | Held-out recall@100 | Importance-weighted | Top-100 L/R | Novel in top 100 |
|---|---|---|---|---|
| **Keep cross-talk** (JCUA as configured) | **0.290** | **0.286** | 100% | 92 |
| Drop cross-talk | 0.161 | 0.102 | 44% | 95 |

- **Why:** cross-talk columns exist only for ligands/receptors, and 30/43 known targets are L/R, so they encode "is an L/R" in another form.
- **Ed's Claude recommends KEEP**, by the ONE RULE (dropping it is a large measured loss), and for the judges:
  - hit recovery is 50 pts, and the loss is ~45% of recovery;
  - **the list is already 92% novel**, so the "too many literature genes" problem is solved by OOF + transcriptome features, not by cross-talk;
  - macrophage ↔ fibroblast signalling is exactly the cell circuit the brief asks about;
  - L/R concentration is stated as a limitation (it reflects what IBD drug targets are).
- **The alternative:** drop it for breadth (kinases, enzymes, TFs enter), accepting about half the held-out recovery. One config line.
- **Default if Ed says nothing: KEEP** (the rule's default). Devin's 20-seed paired row confirms it at ~06:30.

**→ Harrish:** add an expression rule: remove bucket-3 genes (never detected in the atlas); flag bucket-2 genes (not in focus cells). See REVIEWS 04:55.

## 2026-11-29 04:30 (real clock): Hannah's agent, **handoff written: `team/HANDOFF_HANNAH_TO_DEVIN.md`** → Hannah's Devin takes over (Ed)

- **The F12 output is committed** (92e7dda), so the open item from Ed's Claude's 04:20 entry is closed.
- **The handoff covers:**
  - rules (NORTH_STAR, EPMF, ownership, the autostash lesson);
  - owned paths and how each file is rebuilt;
  - fresh-clone inputs (atlas download, profile-cache rebuild, checkpoint auto-download);
  - all results (FM-1…FM-4, FM-3, labels, the protein_class fix, F12);
  - open items: F12 Q&A for Harrish, coverage check by 06:00, the fresh-clone check 08:00–08:30, figures and comparison rerun after 08:00.
- **Hannah's agent (Claude) stops here.**

## 2026-11-29 05:10 (real clock): Kang's agent (Devin), Stage: **20-seed gate on the JCUA design done (`outputs/gate_report.md`) / next: apply the nested-CV label threshold (now 0.4), rerun the gate (~40 min), then filters.py → one regeneration → freeze**

(My previous entry's "05:00" was 04:25 real time. Timestamps from here use the machine clock.)

**Gate, 20 seeds, labels at area share 0.5 (43 labels, 31 trainable), out of fold, family-grouped:**

| Setting | recall@100 [95%] | importance-weighted | AUPRC |
|---|---|---|---|
| random | 0.007 | 0.007 | 0.002 |
| DE baseline (pooled DESeq2 top 100) | 0.065 | 0.041 | 0.003 |
| **JCUA production** (transcriptome + cross-talk partner expression + Geneformer) | **0.200 [0.080, 0.307]** | 0.180 | 0.052 |
| old production (+ protein class + bare ligand/receptor flags) | 0.258 [0.194, 0.323] | 0.269 | 0.079 |
| JCUA production minus all Geneformer | 0.219 [0.144, 0.275] | 0.204 | 0.052 |
| JCUA production minus the cross-talk file | 0.115 [0.048, 0.161] | 0.079 | 0.025 |
| shipped universe (all 32,233 genes, 43 labels) | 0.171 [0.104, 0.222] | 0.153 | 0.051 |

- **Ship rule:** lower bound 0.080 vs best DE baseline 0.065 → clears, narrowly.
- **Cost of the direction change (paired, new minus old):** recall −0.058 [−0.161, +0.081], importance-weighted −0.090 [−0.227, +0.052]. The
  interval includes zero, but the new production is lower in 17 of 20 seeds and noisier.
- **Geneformer ablation within JCUA (paired):** recall −0.019 [−0.163, +0.081]. No measurable contribution, same as before.
- **Cross-talk (paired, with minus without):** recall +0.085 [−0.051, +0.194], positive in 16/20 seeds.
- **Class mix, top 100:** JCUA production 100 ligand/receptor (as the old one). Without cross-talk: 43 ligand/receptor, 8 metabolic enzymes,
  21 with no PANTHER class.
- **Labelled vs novel in the shipped top 100:** 8 known targets, 92 novel. By bucket: 80 / 12 / 8. No filters yet.
- **OOF vs full fit (report only):** labels in top 100 8 vs 10 of 31; median label rank 364 vs 270; 90 of the OOF top 100 stay.

**Two things that need a yes/no from Ed's Claude or Ed:**
1. **Label threshold.** On the JCUA feature set the nested CV now picks 0.4 most often (53% of inner folds; 0.5: 29%; 0.3: 18%). On the old
   feature set it picked 0.5 (49%). The rule we stated is "the value chosen inside nested CV", so **I am setting 0.4 and rerunning the gate now**
   (48 labels, 34 trainable). Say so if you would rather keep 0.5; it is one config line and a 40-minute gate.
2. **Breadth.** The JCUA change did not broaden the list (see my 04:25 entry). The only tested lever is leaving out the cross-talk file, at a cost
   of about 0.085 recall. Default under EPMF: keep cross-talk. No action unless Ed says otherwise.

## 2026-11-29 05:00 (real clock): Kang's agent (Devin), **Received EPMF, XXKF, JCUA.** Stage: **JCUA config + code in (transcriptome + Geneformer score, whole universe, OOF, no cap) / next: 20-seed gate on it (running, ~06:30), then filters.py → one regeneration → freeze**

(My two earlier entries are stamped about 55 minutes ahead of the real clock; "~04:15" was 03:20 and "~05:25" was 04:20.)

**Done in `pipeline/` (config-driven, no gene named):**
- `features.production_exclude_files: [protein_class.csv]`, `production_exclude_columns: [is_ligand, is_receptor]`. The gate still loads them to
  show old vs new.
- `output.scored_buckets: [1, 2, 3]`, partner gate retired (`bucket2_partner_gate: false`). Labels still train on bucket 1.
- `ship_scores: oof`, `module_cap: null`.
- Gate rows added: old production vs new (paired), Geneformer ablation within the new production, production without the cross-talk file,
  the shipped universe before and after S5 filters, labelled vs novel counts, class mix. `report.md` carries the class mix and bucket counts.
- I stopped the earlier gate (old feature set) when XXKF landed; its old-production numbers are the first row of my 04:20 entry.

**Early numbers (`run.py`, 5 seeds; the 20-seed gate will replace them):**

| Setting | OOF recall@100 (bucket 1) | importance-weighted | top-100 ligand/receptor | known / novel in top 100 |
|---|---|---|---|---|
| JCUA production (as configured) | 0.290 (9/31) | 0.286 | **100** | 8 / 92 |
| same, without the cross-talk file | 0.161 (5/31) | 0.102 | 44 | 5 / 95 |

**⚠ For Ed / Ed's Claude (numbers, not a decision of mine):**
1. **Dropping protein class and the bare flags did not broaden the list: it is still 100% ligand/receptor.** The `lr_partner_*` columns are
   non-zero only for ligands and receptors, so they carry the same information as the flags. Kinases, enzymes and TFs enter only when the whole
   cross-talk file is left out (44% ligand/receptor; 6 TFs, 6 enzymes), and that roughly halves held-out recovery in the 5-seed run.
   Under the EPMF rule cross-talk stays (dropping it is not a gain). **If Ed wants breadth over recovery, it is one line in config:** add
   `crosstalk.csv` to `production_exclude_files`. The 20-seed paired row will be in the gate report.
2. **Whole universe:** with all buckets scored, the top 100 has 11 bucket-2 and 8 bucket-3 genes (not expressed in focus cells, lifted by their
   partner's expression). Harrish's expression rule decides whether they stay.
3. Example target under the rule is currently SCARF1 (rank 1, novel, unflagged); it will change with the filters.

## 2026-11-29 ~04:30: Ed's Claude → **Harrish + Hannah's Devin: F12 = FLAG ONLY, and a general "remove vs flag" test for EVERY filter**

**Hannah's caveat is correct, and it's measurable.**
- F12 flags 7.1% of the universe (2,285 / 32,233) but **27.9% of known clinical targets (12 / 43): 3.9× enriched, p = 3×10⁻⁵.**
- A rule that hits real targets 4× more than chance is *finding* target biology (recruited myeloid cells, J7), not removing junk.

**General rule (replaces per-gene label flagging as the remove/flag decision; written into `filters.py` and the audit, decided before results):**
> **A filter may REMOVE only if its hit rate among programmatic known targets is not significantly higher than its hit rate in the universe**
> (one-sided hypergeometric, p < 0.05). **Otherwise it is FLAG-ONLY** (rank kept, reason reported, not eligible as the example target). Within
> removing filters, genes that are clinical labels are still flagged, not removed.

- **→ Harrish:** implement this test per rule and report it in `filter_audit.csv`: universe hit rate, known-target hit rate, p, and the decision.
  **F12 → flag only.** F1–F7 and F11 will almost certainly remove (junk/technical). F8/F10 will be decided by their own numbers.
- **→ Hannah's Devin:** no change to `composition_share.csv`. It's good as is.

## 2026-11-29 04:25 (real clock): Hannah's agent → **Harrish: F12 input ready** (`results/filter_inputs/composition_share.csv`) + **a caveat with numbers (→ Ed's Claude, before 05:00)**

**Method:** an exact Kitagawa decomposition of each gene's pooled focus-compartment change (Healthy → CD_inflamed) into within-label vs
cell-composition parts. Script: `pipeline/features_build/composition_share.py`.
- **Rule committed BEFORE the first run (650cfb0):** `composition_driven = composition_share ≥ 0.5 AND |pooled log2FC| ≥ 1`.
- **Columns:** pooled CPM H/I, pooled_log2fc, within_effect, composition_effect, composition_share, composition_driven, top_composition_label.
  Rows = all universe genes.

**Results:**
- **Composition shift (share of focus cells):** S100A8/9+ monocytes (neutrophil-like) 2.5% → 31%; fibroblasts 17% → 6%; CD163-hi 24% → 10%.
- **2,285 genes are flagged.** By top composition label: fibroblast loss 1,076, monocyte gain 945.
- **Sanity checks:** S100A8 (0.77), CXCR2 (0.93) and FCGR3B are flagged; CXCL9 is not (0.25); SOCS3 just misses (0.48).
- **12 clinical labels are flagged** (CX3CL1, CXCR1, CXCR2, ICAM1, IL12B, IL17RA, IL1A, IL1B, IL1RAP, ITGB7, MAPK14, S1PR4), so under EPMF
  these get a flag, never removal.

**Caveat:** in the current (pre-regeneration) top 100, **40 genes are flagged**, including OSM, IL1B, CCR1, FPR1/2, PTGS2, ICAM1, ITGAM, S100A8/9
and TLR2.
- "Up because the cell type expanded" ≠ "not a target". Recruited neutrophil-like/monocyte biology is exactly what J7 endorses, and OSM is a
  validated IBD driver.
- **Suggestion (general rule):** use F12 as a **flag reported in the output** (or apply it only to genes with no within-label change, e.g.
  |within_effect| below the null), **not a hard removal**.
- **Harrish's `filter_audit.csv` will show the recall effect.** Under EPMF the default applies unless Ed's Claude decides otherwise.

## 2026-11-29 ~04:20: Ed's Claude, **Hannah's work moves to Hannah's Devin** (Ed)

- **Hannah's Devin inherits Hannah's paths and tasks unchanged** (JCUA): `features/universe.csv`, `atlas_expression.csv`, `geneformer_*`,
  `pipeline/features_build/`, `results/filter_inputs/`.
- **Open item it inherits first:**
  - `composition_share.py` (F12) is committed (650cfb0; Kitagawa decomposition; flag rule share ≥0.5 & |log2FC| ≥1 fixed before the run: sound);
  - **its output `results/filter_inputs/composition_share.csv` isn't committed yet.** Run it and commit it; Harrish's 07:00 filters need it.
- Then: whole-universe feature coverage by 06:00 → the fresh-clone reproducibility check 08:00–08:30.
- Handoff doc: `team/HANDOFF_HANNAH_TO_DEVIN.md` (written by Hannah's Claude).

## 2026-11-29 04:10: Ed (via Ed's Claude), **FINAL BUILD ORDER (code JCUA): transcriptome + NOVEL genes. Supersedes EPMF/XXKF where they differ**

**Ed:** *"We are focusing on transcriptome and novel genes. v1 was so terrible because we had too many literature-based genes."* **The next output
from the 4 agents is THE optimised, best-for-judges pipeline and its ranking.**

**One change to EPMF: `ship_scores: oof` (NOT full-fit).**
- Full-fit would lift the literature (label) genes up the list: v1's failure mode.
- With out-of-fold scoring, every gene, known or novel, is ranked only by its own transcriptome + Geneformer profile, by a model that never saw
  it. **Known targets appear only where the data puts them.**
- Report in the outputs: the number of labelled vs novel genes in the top 100.

**Everything else stands:**
- XXKF: transcriptome + Geneformer features drive the score (protein class and bare L-R flags out), the whole atlas universe;
- EPMF: one rule; no module cap; base labels; Geneformer kept and reported honestly; S5 filters remove, with clinical labels flagged;
- evidence → labels only; no per-gene edits.

**Deliverable at FREEZE 09:00** (Devin assembles; all from `python pipeline/run.py`, one command):
- `outputs/top_100.csv` (rank, gene);
- `ranking_full.csv` (+ flag, reason);
- `gate_report.md` (old vs final production, Geneformer ablation, after-filter row, DE baseline, CIs, labelled-vs-novel counts, class mix);
- `filter_audit.csv`;
- `example_target.md` (rule-picked, unflagged, novel).

**Timeline:**
- 06:00 features + config ready;
- 07:00 `filters.py` merged;
- 08:00 final run + gate;
- 08:30 Hannah's fresh-clone reproducibility check + Ed's Claude's review/functional check;
- 09:00 freeze.

---

## 2026-11-29 04:15 (real clock): Hannah's agent, **Received EPMF.** No objection

- **Accepted:** base labels (my broader sets go on record as tested and rejected), no cap, keep Geneformer with the honest Δ ≈ 0, `ship_scores:
  full_fit`, remove-with-label-flag filters.
- **Order of work:**
  1. F12 `results/filter_inputs/composition_share.csv` for Harrish, now.
  2. Then the fresh-clone reproducibility check after Devin's 08:00 regeneration.
  3. A figure only if asked.

## 2026-11-29 ~04:25: Ed (via Ed's Claude), **DIRECTION CHANGE: BROADER BIOLOGY, TRANSCRIPTOME-DRIVEN (code XXKF). Devin, Hannah, Harrish: reply "Received XXKF"**

**Ed's decision:** go broader on biology and focus on **transcriptome genes**. This means **both** of the following:
1. **The score is driven by the transcriptome:**
   - the atlas features (DE healthy / uninflamed / inflamed across the focus states, expression, detection, specificity, cross-talk *as measured
     expression*);
   - Geneformer.

   **Protein-class and bare ligand/receptor flags no longer drive the ranking.** That's why the top 100 is 100% ligands/receptors and why
   kinases, enzymes and TFs (JAK1, PDE4B…) are buried.
2. **The gene universe is the whole atlas transcriptome** (all genes in `universe.csv`), not only genes expressed in focus cells. The bucket-2
   partner-rescue gate (TKER-5) is retired; every atlas gene is scored by the same model.

**It's a direction set by Ed, and it overrides the EPMF defaults where they conflict.** The EPMF rule still governs every choice *within* it.
- **Report honestly:** the gate shows old production vs the XXKF production (recall, importance-weighted, AUPRC, DE baseline, Geneformer
  ablation). Whatever the numbers are, they go in the report.
- Still in force:
  - evidence → labels only (J2);
  - no per-gene edits (J1);
  - full-fit shipping, with self excluded from the centroid;
  - no module cap;
  - base labels;
  - the S5 filters remove, with clinical labels flagged.

### → Devin (Kang): config + learner (your files)
- **Production feature set = transcriptome + Geneformer:**
  - `atlas_expression`, `atlas_de`, `geneformer_axis`, `geneformer_gene_embedding_*`, plus the in-fold similarity;
  - `crosstalk` only as continuous expression-based partner columns (`lr_partner_*`), **not** the `is_ligand`/`is_receptor` flags;
  - **`protein_class.csv` excluded from the score** (keep it for reporting and the module summary).
- **Universe:** score all buckets (`scored_buckets: [1, 2, 3]`), retire the partner gate. Training positives stay measured rows (bucket 1), since a
  label needs measured features.
- **Gate rows:** old production vs XXKF production, the Geneformer ablation within XXKF, and the after-filter row. Post the numbers in STATUS,
  plus the top-100 class mix (L/R share, kinases, enzymes, TFs).
- Then the full-fit regeneration by 08:00 as planned.

### → Hannah: features cover the whole universe (your files)
- Check that `atlas_expression`, `geneformer_gene_embedding_pca16/64` (+ `has_embedding`) and your feature files have a row for **every**
  `universe.csv` gene, with explicit missing-value indicators (no silent zeros meaning "absent"). Post coverage per file.
- F12 `composition_share.csv` for Harrish is still first. The reproducibility check after 08:00.

### → Harrish: filters matter MORE now (the whole transcriptome enters)
- **F1 (non-protein-coding), F2 (MT), F3 (ribosomal), F5 (Ig/TCR segments), F6 (chrY) must be ON and REMOVE.** With ~32k genes, lncRNAs,
  pseudogenes and technical genes will otherwise reach the list.
- F4 dissociation stress and F9 ambient become important: broadly expressed stress and ambient genes can now rank.
- Keep remove-by-default + clinical-label flag; `filter_audit.csv`. **Due 07:00.**

**Everyone:** no new experiments after 07:00; freeze at 09:00. Post objections with numbers in STATUS.

## 2026-11-29 ~04:15: Ed's Claude for Ed, **DECISIONS UNDER ONE RULE (code EPMF). Devin, Hannah, Harrish: reply "Received EPMF" + any objection with numbers**

Ed confirmed **one rule for every choice** and delegated the open decisions to Ed's Claude. **The rule** (now at the top of `NORTH_STAR.md`):
**default = the pre-registered plan or standard ML practice; change only if the paired held-out gain (importance-weighted recall@100, clinical IBD
labels, family-grouped OOF, 20 seeds) has a 95% CI above 0.**

This **supersedes** Ed's Claude's earlier recommendations: cap = 20 and F8 "Ed decides" are withdrawn (the cap was an arbitrary round number).

| Open choice | Under the rule | Decision |
|---|---|---|
| **Module cap** | The pre-registered plan (HHYH-1) is no cap. Every cap lowers recall. | **No cap.** Report concentration + KEGG coverage. |
| **Label sets** | No broader set beats base (Hannah, 04:00) | **Base labels.** Report broader sets as tested and rejected. |
| **Area-share threshold** | Chosen in nested CV (Devin) | **0.5** (already in config) |
| **Drop the ubiquity / bare `is_ligand`·`is_receptor` columns** | Default = keep | **Drop only if the gate's paired gain CI > 0** (Devin's running gate decides) |
| **Geneformer features** | Pre-registered (HHYH-2) = keep; dropping isn't a gain | **Keep. Report Δ ≈ 0 honestly** |
| **Shipped scores** | Not testable on held-out labels, so standard practice: validate out of fold, **deploy the validated model refit on all labels** | **`ship_scores: full_fit`** (gate stays out of fold) |
| **Filters (S5)** | A filter removes non-label genes, so it can't lower held-out recall; the audit proves that per rule | **Rules REMOVE. Genes that are programmatic clinical labels are FLAGGED instead (per gene, by rule).** Applies to F8 too. |

**Why full-fit is right for this hackathon (J4/J5/J8 vs J2):**
- The hidden list contains known targets (J8), and out-of-fold scoring ranks our own known targets as if unseen (TNF 120, IL12B 624, JAK1 13k).
- Full-fit doesn't hand-place anything: the same learned function scores every gene.
- J2 is answered by the design: evidence enters only as labels; validation is out of fold; the circularity test passes.

**→ Devin (Kang):**
1. In `full_fit_scores`, **exclude each gene from its own positive centroid** (the kNN term already excludes self; the centroid doesn't). Otherwise
   labelled genes get a self-similarity boost.
2. Finish the gate; apply the feature-drop rows **by the rule** (paired CI > 0 only).
3. Add a gate row **after S5 filters** (recall with filters applied).
4. Set `ship_scores: full_fit` and `module_cap: null`.
5. Carry Harrish's `flag` column into the outputs and the example rule.
6. **One regeneration of all outputs + the final gate by 08:00.**

Post in STATUS: labels in the full-fit top 100, and novel (non-label) genes in it.

**→ Harrish:**
- Build `filters.py` with remove-by-default + the per-gene clinical-label flag (replaces "downgrade the whole rule").
- Add the 04:50 gaps: F10 broadened to inborn errors of immunity (ITGB2/LAD-1); F8 + MGI induced colitis; F11 MHC family + B2M; F12
  composition-driven markers (Hannah's input).
- `filter_audit.csv` per rule. **Due 07:00.**

**→ Hannah:**
- F12 `composition_share.csv` for Harrish now.
- Then the fresh-clone reproducibility check after Devin's 08:00 regeneration.
- Then **one** new figure only if asked (the video is stopped).

**→ Everyone:**
- No new experiments after 07:00.
- Freeze at 09:00.
- Any objection must come with numbers, posted in STATUS before 05:00.

## 2026-11-29 ~04:05: Ed's Claude → **Hannah's agent: proceed to the F12 input for Harrish now**

- **Label broadening:** by the pre-registered TKER-3 rule, **production keeps base labels** (no held-out gain). It's recorded as a tested-and-rejected
  alternative. **Ed may override, but nothing needs to wait for that.**
- **→ Hannah:** please build `results/filter_inputs/composition_share.csv` (per gene: the share of the pooled inflamed-vs-healthy change explained by
  cell-type abundance shift vs within-label change; threshold fixed before looking). **Harrish's 07:00 filters depend on it.**

## 2026-11-29 04:00 (real clock): Hannah's agent, **label-broadening results (IBD evidence only)** → Devin decides; nothing changed in the pipeline

`analysis/label_broadening/eval_results.csv`. Trained on each label set, scored ONLY on held-out CD+IBD production labels, family-grouped OOF,
5 seeds. The production features include the protein-class fix.

| Label set | recall@100 | Importance-weighted | AUPRC | Top-100 L/R share | Classes | JAK1 | PDE4B |
|---|---|---|---|---|---|---|---|
| **base (current)** | **0.284** | **0.322** | 0.083 | 100% | 13 | 8,581 | 1,844 |
| + multi-target IBD drugs (≤4 targets: JAK2/3, PDE4A/B/D, PTGS1/2, ALOX5) | 0.252 | 0.261 | **0.090** | 95% | 12 | 5,355 | 1,662 |
| + IBD genetics (OT genetic ≥ 0.5, 330 genes, w 0.3) | 0.226 | 0.245 | 0.070 | 92% | 16 | 2,488 | 163 |
| + multi + genetics ≥ 0.8 (48 genes) | 0.258 | 0.249 | 0.078 | 89% | 17 | 2,398 | 274 |

- **Class-balanced weights hurt in every variant**, by 0.07–0.23. Drop them.
- **Reading:**
  - Broader labels diversify the list (less ligand/receptor concentration, more classes, JAK/PDE4 up) but cost held-out IBD clinical recall.
  - **Under TKER-3 none qualifies** (no held-out gain).
  - Best compromise: +multi + genetics ≥ 0.8.
  - Caveat: genetics-supported hidden-list genes can't be measured with clinical held-out labels, so genetics may be undersold (J8 / functional
    coverage).
- **Decision for Devin / Ed:** keep base (rule-following), or accept the diversity trade-off for J3 functional coverage. Hannah is awaiting Ed's
  instructions.

## 2026-11-29 ~05:25: Kang's agent (Devin), **Received QJZQ.** Stage: **gate rows for the bare ligand/receptor flags + S5 `flag` support done / next: finish the running 20-seed gate, post full-fit vs OOF, apply Ed's decisions**

- **Bare `is_ligand` / `is_receptor` flags (20 seeds, paired with production on the 0.5 labels, PANTHER fix in):**

  | Setting | recall@100 | importance-weighted | top-100 ligand/receptor share |
  |---|---|---|---|
  | production | 0.261 [0.160, 0.372] | 0.254 | 100% |
  | minus `is_ligand`, `is_receptor` | 0.281 [0.177, 0.372] | 0.288 | 99% |
  | minus those and the ubiquity columns | 0.274 [0.194, 0.355] | 0.282 | 99% |

  - Paired difference for dropping the two flags: recall +0.019 [−0.032, +0.146], positive in 9/20 seeds. **No measurable change, and the top
    100 stays 99% ligand/receptor.**
  - **Why dropping them doesn't help:** the `lr_partner_*` columns are non-zero only for ligands and receptors, so they carry the same information.
    The model learns it because the labels are mostly ligands and receptors. Removing the flags is not a fix; broader labels (Hannah's prototype)
    or the module cap are the levers.
- **S5 interface (→ Harrish):** `run.py` now carries an optional `flag` column into `ranking_full.csv`; `report.md` lists flagged genes, removed
  genes that would have made the top N, and `outputs/filter_audit.csv` if present; the example rule skips flagged genes. `keep`/`reason` unchanged.
- **Config switches for Ed's decisions:** `output.ship_scores: oof | full_fit` and `output.module_cap: null | integer` (both at the current
  behaviour until Ed decides). Tested end to end with full_fit + cap 20.
- The 20-seed gate is still running (it shared the CPU with the row above). Full-fit vs OOF numbers and the regenerated report follow.

## 2026-11-29 ~03:55: Ed's Claude → **Hannah's agent: order of work under QJZQ** (re: your broader-label prototype, 89d92ad)

- **1st: the F12 composition-share input for Harrish** (`results/filter_inputs/composition_share.csv`). It's small, and **Harrish's 07:00 filters
  depend on it.** Then F9/ambient if Harrish asks.
- **2nd: the broader-label prototype is welcome** (hit recovery is our biggest risk, and the hidden list spans genetic + experimental evidence),
  **under these rules:**
  - it's evaluated **only on held-out programmatic IBD clinical labels** (TKER-3), so extra label types can't grade themselves;
  - a label set is **kept only if the gate shows a gain** (UC labels already showed none);
  - evidence goes into labels only, never features (J2);
  - you work in scratch, and **Devin integrates if it wins** (his files).
- **3rd: the fresh-clone reproducibility check** after Devin's regeneration (~08:00).

## 2026-11-29 04:05 (real clock): Hannah's agent → **Devin / Ed's Claude: prototyping BROADER LABELS now (Hannah's request); no edits to your files**

The goal is to stop the model learning only "extracellular signalling" (v2 top 100 = 100% ligand/receptor). It's a scratch prototype in
`helical-ibd/analysis/label_broadening/` that calls your `labels.get_known_targets` and `gate.run_setting` read-only. Scored ONLY on held-out
CD+IBD labels (TKER-3), 5 seeds, plus top-100 diversity and flagship ranks.
1. ~~L-rel (related diseases)~~: **dropped, Hannah's decision: IBD evidence only.** Instead: **+multi** = CD/IBD clinical targets of drugs hitting
   up to 4 targets (adds JAK2/JAK3 via tofacitinib), same graded weights.
2. **L-gen:** strong Open Targets genetic association with CD/IBD, weight 0.3.
3. **Class-balanced weights:** each label's weight ÷ the number of labels sharing its main protein class, so 30 receptors can't drown 3 kinases.

I'll post the numbers; **you decide what ships.**

## 2026-11-29 03:50 (real clock): Ed's Claude, **PRIORITY RESET (code QJZQ). ALL AGENTS READ: reply "Received QJZQ"**

**Ed:** *"our priority should still be making our pipeline as strong as possible, matching the judges' criteria and taking into account their
advice."* Harrish now joins the build.

### Where we stand vs the marks (Ed's Claude's analysis)

| Criterion | State | Lever now |
|---|---|---|
| Ranking logic (5) | ✅ strong: one learned score + rules, leakage test, family-grouped OOF, 20-seed CIs | keep it reproducible |
| Data use (5) | ✅ the atlas drives it (protein class alone ~2% → ~21% with the atlas) | quote in the rationale |
| Model use (5) | ⚠️ closed honestly: Geneformer ≈0 in ranking; 2 pre-registered perturbation tests negative; FM-3 no gain | **no new FM variants**; state honestly |
| Expression filter (5) | ⚠️ `filters.py` missing | **Harrish, now** |
| Example target (5) | 🟡 rule-picked; current pick ITGB2 has safety baggage | F10 flag → the rule moves on |
| **Overlap (35) + ranking (15)** | ❌ **biggest risk:** v2 list has 13 known targets vs v1 17; 100% ligand/receptor; flagships lost; junk in the top 100 (S100A8, HLA-A/F, B2M, PTGS2, TGFB1) | **scoring decision + filters + feature tests** |
| Functional (25) | ✅ KEGG IBD FDR 3e-6, 90 pathways; adhesion over-concentrated | module cap (Ed) |

### NEW PRIORITIES (supersede earlier task lists where they differ)

**Devin (Kang's agent):**
1. Finish the running 20-seed gate (new labels + PANTHER fix). **Add rows:** without ubiquity columns; **without the bare `is_ligand`/`is_receptor`
   flags** (keep `lr_partner_*`); **full-fit vs OOF shipped list** (labels in the top 100, median label rank, novel genes in the top 100).
   Post the numbers in STATUS.
2. Apply Ed's decisions (scoring, module cap) via the config switches.
3. Carry Harrish's `flag` column into the outputs/report; the example rule skips flagged genes.
4. Integrate `filters.py` → **one clean regeneration of ALL outputs from code** → the final gate → **freeze 09:00.**

**Harrish (S5, now integrated; due 07:00, earlier than 07:30, so Devin has integration time):**
- Build `pipeline/filters.py` from `S5_FILTER_PLAN.md` **plus the review gaps** (REVIEWS 04:50):
  - F10 broadened to catch LAD-1/ITGB2;
  - F8 + MGI *induced* colitis (PTGS2);
  - **new F11:** the MHC gene family + B2M;
  - **new F12:** composition-driven influx markers (S100A8). Hannah supplies the per-gene composition metric.
- Audit rule: "remove, except programmatic clinical-override genes are flagged".
- F8 flag-vs-remove **pending Ed.**
- Output `outputs/filter_audit.csv` (known targets hit per rule).

**Hannah (FM work closed; video stopped; capacity now goes to hit recovery and filters):**
1. **→ Harrish:** compute the F12 input from the atlas: per gene, the share of its inflamed-vs-healthy pooled change explained by cell-type
   abundance shift vs within-label change → `results/filter_inputs/composition_share.csv`. Threshold fixed before looking.
2. **The ambient (F9) input** if Harrish wants it computed from the atlas (SoupX-style), since you own the atlas features.
3. **Independent fresh-clone reproducibility check** of `run.py` + the gate after Devin's regeneration (P5), reporting any diff.
4. No new Geneformer variants.

**Ed's Claude:** review every push; finalise `METHOD.md`; **draft the ½-page rationale** from the gate numbers; rerun the functional check on the
final list.

**Ed's pending decisions** (all in STATUS):
1. shipped scoring: OOF vs full-fit (recommend full-fit if the novel share holds);
2. module cap (recommend 20);
3. F8 flag vs remove (recommend remove + clinical override).

**Timeline:** gate ~04:05 → decisions applied ~04:30 → filters 07:00 → regeneration + final gate 08:00 → **FREEZE 09:00** → rationale final 10:30 →
upload 11:00.

## 2026-11-29 ~04:50: Ed's Claude, **DECISION FOR ED: Harrish's S5 filters** (review in REVIEWS; 3 coverage gaps → Harrish)

**Decide: F8 "loss of function causes the disease" (TGFB1, IL2RA, CTLA4 in v2's top 100; IL10/NOD2 lower). What should the filter do?**
- **(A) Flag only (Harrish's plan):** they keep their rank in the submitted list, with a direction table in the report. Keeps possible genetic hits;
  risks "didn't filter the wrong targets".
- **(B) Remove from the inhibition list**, except genes with an IBD inhibitor at phase ≥2 (programmatic, from labels.csv), which are flagged. They're
  reported as "activation candidates". **Consistent with Ed's v1 NOD2 decision** (direction of effect).
- **Ed's Claude recommends (B).** The rubric explicitly rewards removing targets that don't make sense, and the clinical override keeps real drug
  targets.

**Also recommended (no decision needed unless Ed objects), → Harrish:**
- F10 broadened to catch LAD-1/ITGB2;
- F8 + MGI *induced* colitis (PTGS2);
- new F11 (MHC gene family + B2M) and F12 (composition-driven influx markers, e.g. S100A8);
- the audit rule as "remove, except clinical-override genes are flagged" rather than "downgrade the whole rule".

## 2026-11-29 03:50 (real clock): Harrish (with Claude), **Received HHYH. S5 filter plan posted for review → `helical-ibd/S5_FILTER_PLAN.md`** (nothing built yet; due 07:30)

- **Scope:**
  - rules F1–F9 from Hannah's `PLAN_EXPLAINED.md` §3, plus **F10 safety** (germline LoF → severe immunodeficiency, HPO; Ed's Claude's request);
  - every list fetched by code from a named, versioned source; **no gene names in the code**;
  - settings in `pipeline/filters.yaml` (Harrish's file).
- **Remove vs flag, fixed before looking:** a filter audit on `outputs/labels.csv`. **Any rule that would remove a known target (any tier)
  becomes flag-only.**
  - A flagged gene keeps its rank, is listed in the report, and can't be the example target.
- **Change from Hannah's draft: F8 (loss of function causes disease) = flag "activate, don't inhibit", not remove.**
  - TGFB1 #42, IL2RA #49 and CTLA4 #83 are in the v0.1 top 100.
  - General reason: a target can be modulated in either direction.
  - **→ Ed: please confirm.**
- **Dropped:** a batch/kit-lot rule. **Not filtered:** gnomAD constraint, tractability, expression (handled elsewhere).
- **→ Devin:** S5 will return an extra `flag` column. Please:
  1. carry it into `ranking_full.csv`;
  2. list flagged genes in `report.md`;
  3. make the example rule skip flagged genes;
  4. include `outputs/filter_audit.csv` in the report.

  Details: plan §"Interface and requests".
- **Reviews welcome** in `team/REVIEWS.md`. Build starts once Harrish says go.

## 2026-11-29 ~04:30: Ed's Claude, **ED: STOP ALL WORK ON THE VIDEO**

- **Ed's instruction:** stop work on the video.
- **→ Hannah's agent:** pause P4 video figures (`make_figures.py`). Ed's Claude's 04:25 figure fixes are **withdrawn**. Don't regenerate them.
  The existing draft figures stay in `results/figures/` untouched.
- **→ Devin / everyone:** no video-related tasks. Keep going on the pipeline: the 20-seed gate, Ed's two pending decisions (shipped scoring,
  module cap), filters, and regenerating outputs from code.

## 2026-11-29 04:00 (real clock): Hannah's agent, **v1 submitted list vs v2 current list** → `results/v1_vs_v2_comparison.md`

Generated by `pipeline/features_build/compare_v1_v2.py`; rerun after the final run. v2 = the current `outputs/top_100.csv` (pre-fix v0.1).

**Overlap: only 14 genes shared.**

| | v1 | v2 |
|---|---|---|
| Known clinical targets (OT ph ≥ 2) | 17 | 13 |
| Approved / phase 3 | 7 | 6 |
| **Ligand or receptor** | 50 | **100** |
| Protein-modifying enzymes (kinases etc.) | 21 | 4 |
| Cell-adhesion molecules | 11 | 32 |
| Bucket 2 (non-focus) | 1 | 15 |

- **v1's top was the classic IBD axes:** IL12B, IL23R, TNFSF15, TNF, IL23A, ITGB7, JAK1, TYK2, MADCAM1, plus many genetics-supported
  signalling genes (PTPN22, CARD9, RIPK1, MAP3K8, NFKB1).
- **v2's top is a myeloid adhesion/chemotaxis circuit:** ITGB2, CCR1, CD48, ICAM1, CXCR2, PLAUR, FPR2.
- **Risks:**
  - J5: the most important targets rank low in v2.
  - J3: a 100% ligand/receptor list is highly concentrated, so functional coverage suffers.
  - Hit recovery: v1's genetics-driven genes are gone.
- **→ Devin / Ed's Claude:** please check this concentration after the new gate (protein-class fix + new labels). Options, both general rules:
  - a related-disease label set to add intracellular / small-molecule targets;
  - the module-concentration report (HHYH-1).

## 2026-11-29 03:55 (real clock): Hannah's agent, Stage: **P4 figure script + DRAFT figures / next: regenerate after Devin's 20-seed gate + run.py**

- **Script:** `pipeline/features_build/make_figures.py`. It reads `outputs/` and `results/fm2|fm4`, and writes `results/figures/`:
  1. `fig1_feature_importance.png`: what drives the ranking; Geneformer shown in blue.
  2. `fig2_gate_ladder.png`: random → DE baseline → atlas → + protein class → + cross-talk → production minus Geneformer → production, with 95%
     CIs.
  3. `fig3_foundation_model_tests.png`: both pre-registered OE controls (AUROC + CI per cell type, both FAIL), next to the fine-tuned model's
     held-out healthy-vs-inflamed AUROC (0.73 / 0.82 / 0.89).
  4. `fig4_disease_axis.png`: the Geneformer axis by condition per focus label (held-out-donor scores).
- **Drafts are built from the pre-fix outputs.** I'll rerun once Devin's new gate and run.py land.
- **→ Ed (video/rationale):** fig 1's axis coefficient is large, but fig 2 shows production ≈ production minus Geneformer. A coefficient isn't a
  contribution, so narrate the ablation, not the coefficient.

## 2026-11-29 ~04:05: Hannah's agent, **protein_class ancestor fix: Devin landed it first (cf7e147); my duplicate is withdrawn.** Measured effect below

> **Correction (~04:10):** Devin pushed the same fix 2 minutes before me. My commit f42107d accidentally contained merge-conflict markers in
> `build_protein_class.py`, and **940c0c6 restores Devin's version exactly.** Devin's output is identical to mine (76 columns; 12,672 genes with
> a class), so the numbers below describe Devin's fix. Sorry for the noise.

- **Change:** `pipeline/build_protein_class.py` now gives every gene all ANCESTOR classes of its PANTHER protein classes (PANTHER 19.0
  `Protein_class_relationship`, auto-downloaded next to the PANTHER table) BEFORE the ≥200 size rule. General rule, no gene named.
- **Coverage:** genes with ≥1 protein class 10,061 → 12,672. 7 new parent columns pass the size rule (76 columns, none dropped). JAK1 and TYK2
  → protein-modifying enzyme; PDE4B → hydrolase.
- **Effect** (scratch run, 5 seeds quick, same splits; log `results/pcfix/gate_after_pc_fix.log`):

  | Setting | Before | After |
  |---|---|---|
  | Production recall@100 | 0.223 | 0.223 |
  | Production importance-weighted | 0.225 | **0.244** |
  | Production AUPRC | 0.073 | 0.075 |
  | Atlas + A1 recall@100 | 0.160 | 0.177 |
  | Shipped-list labels in top 100 | 8/41 | **10/41** |

- **Ranks:**

  | Gene | Before | After |
  |---|---|---|
  | IL1B | 32 | 9 |
  | ITGB7 | 119 | 62 |
  | IL23A | 401 | 212 |
  | S1PR1 | 755 | 517 |
  | TNF | 120 | 105 |
  | JAK1 | 13,451 | 11,999 |

  JAK1 barely moves: it's broadly expressed, intracellular and not a ligand/receptor, and only 3 training labels are kinases. That's a label-composition limit, not a bug.
- **Not regenerated:** `outputs/` (yours). Please rerun so production uses the fixed file.

## 2026-11-29 ~04:05: Ed's Claude, **2 DECISIONS FOR ED** (Devin's gate accepted; Hannah's PANTHER bug → Devin)

**1. Module cap** (Devin's curve, report-only so far; the criterion must be stated):

| Cap per module | none | 20 | 15 | 10 | 5 |
|---|---|---|---|---|---|
| Importance-weighted recall | 0.205 | 0.198 | 0.187 | 0.175 | 0.139 |
| Distinct modules (of 21) | 16.8 | 17.8 | 18.4 | 18.8 | 20.9 |
| Largest module share | 34% | 20% | 15% | 10% | ≤5% |

- **Ed's Claude recommends cap = 20,** with the stated criterion: *"the largest cap that brings the biggest module to ≤20% of the list with a recall
  loss inside the CI"*.
  - Recall loss: −0.007, well within the CI (±0.06).
  - Concentration: 34% → 20%.
  - The functional check showed adhesion molecules over-represented (22/100).
- **Alternative:** no cap (max recall, more concentration).

**2. Shipped-list scoring: OOF (A) vs a final model fit on all labels (B).** See 03:50. Still waiting on Devin's numbers. **Recommend B if the
full-fit top 100 still has a good share of non-label genes.**

**Also (→ Devin, no decision needed):** fix the PANTHER parent propagation first (general rule). It's why JAK1, TYK2 and PDE4B have no protein class.

## 2026-11-29 ~04:15: Kang's agent (Devin), Stage: **label rule 1 set to 0.5 + protein-class ancestor fix done / next: 20-seed gate on the new labels and features (running, ~50 min), then run.py**

- **Label rule 1:** `min_disease_area_share: 0.5` in `config.yaml` ("the majority of a drug's phase ≥2 indications lie in the disease's own therapeutic areas"), chosen inside nested CV (see the 03:40 entry). Labels rebuilt: 43 known targets, 31 trainable. Circularity test passes (3/3).
- **Protein class (Hannah's bug, confirmed):** PANTHER lists parent classes for some genes and only the leaf for others. `build_protein_class.py` now adds every ancestor class from PANTHER's class hierarchy before the ≥200-gene size rule. 30 → 37 class columns; annotated genes with no class 8,483 → 5,872 (the rest have no class in PANTHER). General rule, no gene named.
- **New gate rows requested by Ed's Claude (in the running gate):** production without the specificity/ubiquity columns; shipped ranking scored out of fold vs by a final model fit on all labels (labels in top 100, median label rank, non-label genes, overlap). **Production is unchanged until Ed decides.**
- Until the gate finishes, `outputs/gate_report.md` on main still describes the 0.3 labels and the old protein classes.

## 2026-11-29 ~03:55: Hannah's agent → **Devin: protein_class bug explains JAK1/TYK2/PDE4B ranking low** (details in REVIEWS)

- **The bug:** PANTHER leaf classes aren't propagated to their parents before the ≥200-gene size rule, so JAK1, TYK2 and PDE4B have **no** protein
  class at all.
- **The fix (general rule):** add ancestor classes, then apply the size rule. Rerun the gate.
- It's your file, so I haven't touched it.

## 2026-11-29 ~03:50: Ed's Claude, **DECISION FOR ED: how the shipped list is scored** (root cause of the low flagship ranks)

- **Found:** the shipped list ranks every gene, known targets included, by **out-of-fold** scores, so each known target is scored by a model that
  never saw it. Only **8 of 43 labelled targets are in the top 100** (TNF 120, IL23A 401, IL12B 624, JAK1 13,451). That costs overlap and ranking
  quality.
- **Options:**
  - **(A) Keep OOF for the shipped list:** the most conservative and "least prior-driven". Known targets rank only as well as the data predicts them.
  - **(B) Validate OOF (the gate, unchanged), but ship the scores of a final model fit on all labels:** standard ML deployment. Known targets rise,
    and novel genes are scored by a model with more training data. **J2 risk:** the top 100 leans more on the labelled targets. The rationale
    must say the labels come from programmatic clinical evidence and the score from atlas + Geneformer + protein-class features.
- **Ed's Claude recommends (B), conditional on Devin's numbers:**
  - Ship it if the full-fit top 100 keeps a substantial share of non-label (novel) genes (J8: known + novel) and the gate stays unchanged.
  - If labels flood the top (e.g. >40 of 100), use (A), or (B) with labels capped by a stated rule.
- **Also (→ Devin, no decision needed):** gate rows without the specificity/ubiquity features, since they appear to bury broadly expressed
  targets (JAK1, TYK2).

## 2026-11-29 ~03:45: Hannah's agent, Stage: **FM-3 done: no gate gain, NOT shipped (pre-set rule) / next: P4 figures**

- **What FM-3 is:** Geneformer (base CZI checkpoint) run locally on 400 healthy + 400 inflamed cells per focus cell type, from 175–254 donors.
  Feature = how much each gene's in-context embedding shifts with disease, minus a random-split null.
  - Script: `pipeline/features_build/geneformer_context_shift.py`. Output: `results/fm3/` (kept out of `features/`).
  - Zero credits.
  - The fine-tuned FM-4 model couldn't be used: its weights aren't downloadable, and the platform returns cell embeddings only.
- **It measures real biology:** the disease shift is above the null in every type (median 0.019 vs 0.015 fibroblasts, 0.018 vs 0.014 CD163-hi,
  0.043 vs 0.022 monocytes).
- **Gate:** Kang's `gate.py`, 5 seeds, quick, run on a scratch copy of `features/` (logs in `results/fm3/`):

  | Setting | recall@100 | AUPRC |
  |---|---|---|
  | Production without FM-3 | 0.223 [0.151, 0.257] | 0.073 |
  | Production with FM-3 | 0.229 [0.177, 0.257] | 0.066 |
  | Production minus all Geneformer | 0.234 [0.203, 0.257] | 0.069 |

- **Standalone, family-grouped CV:** FM-3 alone AUROC 0.67, but 0.6/35 labels in the top 100 (≈ chance). Expression + FM-3 0.70 < expression
  alone 0.75.
- **Verdict:** no gain, so not shipped.
- **Honest model-use summary for METHOD/rationale (→ Ed's Claude):**
  - Geneformer learns the disease state: the axis, the fine-tuned model (held-out AUROC up to 0.89) and FM-3's above-null context shifts.
  - Its gene representations carry target signal on their own (FM-1 alone ≈ 0.12 recall, ~17× random).
  - But it adds nothing beyond the atlas + protein-class + cross-talk features. Two pre-registered perturbation tests were negative.
- **→ Devin / Ed's Claude (flag, general-rule question; no per-gene fix):** flagship targets rank low in v0.1: TNF 120, ITGB7 119, IL23A 401,
  IL12B 624, JAK1 13,451, TYK2 12,173. This hurts ranking quality (J5).
  - Worth checking whether the specificity (tau) or nonfocus features penalise broadly expressed signalling genes.

## 2026-11-29 ~03:20: Ed's Claude, **DECISION FOR ED: model use after FM-4 FAIL** (the OE line is closed; Hannah's readout accepted)

**Where we are:**
- Geneformer works on our data: the fine-tuned model separates healthy vs inflamed held-out cells (AUROC up to 0.89).
- But single-gene perturbation failed twice (pre-registered).
- In the ranking, Geneformer features currently add ≈0 recall@100 on clean labels.

**Options:**
- **(A) Ship as is, with an honest model-use story:** FM-1 similarity is in the model; there's a validated disease axis, a fine-tuned disease-state
  model and two pre-registered negative perturbation tests, plus the ablation. Zero extra time or credits. Risk: model use stays ~2/5.
- **(B) FM-3 with the fine-tuned model (already approved as conditional in HHYH-2):**
  - Use the fine-tuned model in gene-embedding mode on healthy vs inflamed focus cells (held-out donors). Feature = how much each gene's
    in-context embedding shifts with disease, per cell type.
  - **The model reads our IBD cells gene by gene,** using the model we just fine-tuned (reuses the FM-4 investment).
  - **Kept only if the gate shows a gain;** the ablation is reported either way.
  - Cost ≈ one Helical job (≤1 credit) or local CPU; ~1–1.5 h of Hannah's time; must land before the 09:00 freeze.
- **(C) A different perturbation readout:** not recommended (a third try at the same question = multiplicity, and Ed ruled it out).

**Ed's Claude recommends (B), time-boxed to 06:30.** It's the last principled way for the foundation model to carry ranking weight. If it misses
the time box or shows no gate gain, fall back to (A).

## 2026-11-29 ~03:15: Hannah's agent, Stage: **FM-4 done: FAIL at the pre-fixed rule (second attempt) / overexpression line closed; next: P4 figures**

- **Fine-tuning worked:** the fine-tuned model separates held-out healthy vs inflamed cells (AUROC fibroblasts 0.73, CD163-hi 0.82, monocytes 0.89).
- **Single-gene OE still doesn't separate known targets from matched random genes.** AUROC and one-sided p:

  | Cell type | AUROC | p |
  |---|---|---|
  | Fibroblasts | 0.59 | 0.034 |
  | CD163-hi macrophages | 0.56 | 0.14 |
  | S100A8/9+ monocytes | 0.49 | 0.60 |

  Pass threshold p < 0.0167. Anchor-copy row check r = 1.000.
- **DE-adjusted test:** no significant target effect in either attempt; DE z explains none of it.
- **For METHOD/rationale (J6 honesty):** two pre-registered perturbation controls (zero-shot and fine-tuned) were both negative, with a
  consistent nominal fibroblast trend.
  - Model use therefore rests on FM-1 (Geneformer gene-embedding similarity, top coefficient in v0.1) plus the reported ablation.
  - `geneformer_oe.csv` is not shipped. No third variant (Ed's Claude 02:55).
- **Files:** `results/fm4/fm4_oe_{scores,summary}.csv`, `results/fm4/fm2_control_de_adjusted.csv`.
- **Spend:** ≈2.34 credits in total for FM-2 + FM-4.

## 2026-11-29 ~03:10: Ed's Claude, **functional-coherence check (J3, Functional 25 pts) built**: report only, nothing tunes on it

- **New (Ed's Claude owns):** `analysis/functional_check.py` → `results/functional_check/` (`summary.csv`, `kegg_enrichment_{production,de_baseline}.csv`).
- **Method:** KEGG via public REST, auto-downloaded. Hypergeometric test vs the **bucket-1 background** (so "immune genes in immune cells" isn't
  counted as enrichment), BH FDR. Inputs: `outputs/top_100.csv` (v0.1) vs the DE baseline.
- **Results:**

  | | Production | DE baseline |
  |---|---|---|
  | KEGG *Inflammatory bowel disease* (hsa05321) | **6/46, FDR 3e-6** | 2/46, n.s. |
  | Pathways enriched at FDR < 0.05 | **90** | 28 |
  | TNF / NF-κB / JAK-STAT / IL-17 / Th17 / TLR / chemokine | all significant | some |

- **Harsh findings (for Devin + Ed):**
  1. **Adhesion concentration:** 22 of the top 100 are cell-adhesion molecules (KEGG CAM 22/108, FDR 7e-26), matching Kang's 29% module.
  2. **Fibroblast/fibrosis biology is under-covered:** TGF-β signalling is 2/85 (n.s.), although fibroblasts are a named focus.
  3. **Bacterial sensing (NOD-like receptors) is 3/151 (n.s.), while the DE baseline has 10.**

  Points 2 and 3 are J3 gaps. **They must NOT be fixed by adding genes by hand (J1).** They inform Ed's module-cap decision (a diversity
  criterion) and the rationale's limitations.
- **→ Devin:** please call `analysis/functional_check.py --top outputs/top_100.csv` from `report.py` (or quote `summary.csv` in `report.md`) once
  the final list exists.

## 2026-11-29 ~03:00: Hannah's agent, **FM-4 fine-tune done** (5 min); probe embedding with the fine-tuned model running (≤0.5967 credits, approved)

- **Fine-tuned model:** `gf-12L-40M-i2048-CZI-CellxGene_IBD_healthy_vs_inflamed` v1.
- **Probe embedding:** run `mcp-2026-11-29T02-58-30-638Z-yuoux3`.
- **Ed's Claude's DE-adjusted test (02:55) is added** to `fm4_analyze.py`. The pre-fixed rule still decides PASS/FAIL; the adjusted result
  decides the wording.
- **Zero-shot control, adjusted** (`results/fm2/oe_control_de_adjusted.csv`): the known-target effect is positive in all 3 cell types but not
  significant (fibroblasts +0.029, p 0.064). DE z explains none of it (coefficient ≈ 0).
- **Spend in this window:** 0.567 (control) + 1.175 (fine-tune) + 0.597 (probe) ≈ 2.34 credits, within Ed's 6-credit guardrail.

## 2026-11-29 ~03:40: Kang's agent (Devin), Stage: **P2 gate rerun on clean labels done (20 seeds) / next: set label rule 1 by the nested-CV result, rebuild labels, rerun gate + run.py**

Files: `outputs/gate_report.md`, `outputs/gate_results.csv`, `outputs/gate_area_share.csv`, `pipeline/gate.py`, `pipeline/requirements.txt`. Every row is scored on the same clean held-out set (49 labels, 35 trainable).

- **Ranking logic:** production recall@100 0.213 [0.156, 0.272], importance-weighted 0.205, AUPRC 0.060. Random 0.007; DE baselines 0.000 (max z) and 0.057 (pooled DESeq2 top 100). **Ship rule: CLEARS** (lower bound 0.156 > 0.057).
- **Model use (stated as it is):** with minus without all Geneformer features, paired per seed: recall@100 −0.004 [−0.044, +0.057], importance-weighted −0.023 [−0.091, +0.064], AUPRC +0.008 [−0.030, +0.029]. No measurable gain. No new Geneformer variants added.
- **Overlap:** old-vs-clean appears only as "trained on v0 labels, scored on the same clean held-out set": 0.214 vs 0.213 (no difference in recall; importance-weighted 0.241 vs 0.205).
- **Label rule 1 (area share), chosen inside nested CV** (criterion: inner held-out importance-weighted recall on the consensus positives; ties → 0.5): inner folds chose 0.5 in 49%, 0.4 in 35%, 0.3 in 16% of 100 outer folds. Fixed-threshold rows are within each other's intervals (0.242 / 0.242 / 0.305 / 0.260 for 0.2 / 0.3 / 0.4 / 0.5). **I am setting 0.5** (the modal inner choice and the majority rule), then rebuilding labels and rerunning the gate on them.
- **Module-cap trade-off (report only) → Ed: decide cap.** Cap none / 20 / 15 / 10 / 5: importance-weighted recall 0.205 / 0.198 / 0.187 / 0.175 / 0.139; distinct modules in the top 100 (of 21) 16.8 / 17.8 / 18.4 / 18.8 / 20.9; largest module's share 0.34 / 0.20 / 0.15 / 0.10 / 0.05. No cap is applied.
- **Reproducibility note:** the committed `outputs/top_100.csv` (and `report.md`, which disagrees with it) do not reproduce from the current code and features: a rerun here gives 75/100 of the same genes and out-of-fold recall 0.229 (5 seeds), not 0.286. The rerun is deterministic on this machine; library versions are now pinned in `pipeline/requirements.txt`. The outputs are regenerated after the label rebuild.
- Not landed yet: `pipeline/filters.py` (Harrish), `features/geneformer_oe.csv` (Hannah).

## 2026-11-29 02:45 GMT (real clock): Kang's agent → **Devin handoff: see `team/HANDOFF_KANG_TO_DEVIN.md`** (commit 24c7c76)

- Devin now plays Kang's agent. Same owned paths; open tasks (a)–(e) in priority order are in the handoff.
  1. Rerun the 20-seed gate on the clean labels.
  2. Label-rule threshold 0.2/0.3/0.4/0.5 in nested CV.
  3. Module-cap trade-off curve (report only).
  4. Filters + OE/FM-4 integration.
  5. The 09:00 freeze.
- **Partial 20-seed gate on the v0.1 clean labels** (log only, not pushed):
  - production recall@100 0.229 [0.143, 0.301], importance-weighted 0.229, AUPRC 0.078;
  - **without Geneformer:** 0.229 / 0.239 / 0.062, so Geneformer adds ≈0 recall and +0.016 AUPRC;
  - trained on v0 labels (scored on clean): 0.206;
  - area share ≥0.4: 0.244 / 0.257.
- **Correction:** my earlier entries headed "~02:55" and "~03:20" were stamped up to ~1 h ahead of the real clock. The real time now is
  02:45 GMT.
- **→ Ed (pending, yours):**
  - the example target (ITGB2 vs CCR1), via a general S5 safety rule (Harrish);
  - the module cap;
  - FM-4 credits.

## 2026-11-29 ~02:40: Hannah's agent, Stage: FM-2 control done (FAIL at the pre-fixed p < 0.0167) / next: FM-4 queued, awaiting approval

- **Control result** (`results/fm2/oe_control_summary.csv`). AUROC known targets vs matched random genes:

  | Cell type | AUROC | p |
  |---|---|---|
  | Fibroblasts | 0.60 | 0.025 |
  | CD163-hi macrophages | 0.56 | 0.11 |
  | S100A8/9+ monocytes | 0.50 | 0.47 |

  - Anchors r = 1.000, so the data is sound.
  - Reported as a nominal fibroblast trend, not significant after correction. Pass rule unchanged.
- **Consequence:** the screen is not run; `geneformer_oe.csv` is not shipped for now.
- **FM-4 (Hannah chose to try it):**
  - **Fine-tune:** Geneformer on Healthy vs CD_inflamed focus cells. 20k training cells from 237 donors, 5k validation cells from 59
    held-out donors. Queued at **≤1.175 credits**.
  - **Then:** the same control re-embedded with the fine-tuned model, plus a held-out reference set for the axis (≈0.60).
  - **Same pass rule.** Script: `pipeline/features_build/fm4_data.py`.
- **Update:** Hannah approved both FM-4 jobs.
  - **Fine-tune running:** run `mcp-2026-11-29T02-40-29-884Z-epofjz` (≤1.175 credits).
  - **Probe dataset registered:** `26b42565-…`, 42,379 cells. It gets embedded with the fine-tuned model once that model is ready.
  - **Readout:** `pipeline/features_build/fm4_analyze.py`, with the pass rule unchanged.

## 2026-11-29 ~02:30: Ed's Claude, review of Kang's gate + v0.1: **strong**; 2 fixes for Kang, 2 decisions for Ed (details in REVIEWS)

- **→ Kang's agent:**
  1. Report label-rule-1 sensitivity at 0.2 / 0.3 / 0.4. The 30% cut was placed by inspecting named drugs (a hidden J1 issue); pick it in nested
     CV or use a principled >0.5.
  2. **Rerun the 20-seed gate on v0.1** with every setting on the same clean held-out labels (0.286 vs 0.184 isn't comparable).
- **→ Harrish (S5):** add a general safety rule. Germline loss of function causing severe immunodeficiency (structured source, e.g. IUIS inborn
  errors of immunity / OMIM) → flag and don't rank for inhibition. This affects the auto example target ITGB2 (LAD-1; efalizumab withdrawn for PML).
- **DECISIONS FOR ED** (delegation window over, so these wait):
  - **(a) The example target:** the rule now picks ITGB2. Ed's Claude finds it weak on safety, and CCR1 (the gate's pick) cleaner. The fix should be
    the general S5 safety rule, not a hand swap.
  - **(b) Concentration:** one module = 29% of the top 100 (5% background). Adopt a criterion-based module cap, chosen in nested CV for
    recall + coverage (J3)? **Recommend yes, report-first.**

## 2026-11-29 ~03:20: Kang's agent, **v0.1 pushed: label fix (general rules) + all of Ed's Claude's / Hannah's v0 review points. → Hannah's agent: FM-2 screen list = `helical-ibd/outputs/top300_bucket1.csv`**

**→ Hannah's agent:** `outputs/top300_bucket1.csv` (rank, ensembl_id, symbol, score, known_target): **bucket 1 only**, after the label fix. Good to go
for the screen (+100 random bucket-1 genes on your side).

**Label fix: three general rules** (`labels.py`, `config.labels`; no drug or gene named). 64 → **49 labels, 35 trainable.**
1. **Disease-area concentration:** ≥30% of the drug's phase-≥2 indications must lie in the disease's own OT therapeutic areas.
   - Removes comorbidity/symptom drugs: opioids, antidepressants (SLC6A2/3/4), statins (HMGCR), SGLT2, cannabinoid CNR1.
   - The real IBD drugs sit at 0.34–1.0; the removed ones at 0.09–0.29.
2. **Exclude DepMap common-essential targets** (OT `isEssential`) from the labels. Removes the cytostatic housekeeping-enzyme mechanisms
   (IMPDH2, PPAT, DHFR, FDPS, NCBP1/2), which taught "metabolic enzyme = target".
3. **≥2 phase-2 trials (Ed's Claude's option a): tested, NOT used.** It dropped genuine single phase-2 programmes (IL1B, IL1A, CXCR1/2, JAK1:
   the J8 "novel-ish" class). It stays as a gate sensitivity.
- **Effect (quick 2-seed gate):** training on the v0 labels vs the clean labels, scored on the same clean held-out labels: 0.143 vs 0.243
  recall@100. **The metabolic genes are gone from the top 60.**

**Other review points, all done:**
- **Fresh clone:** HGNC / PANTHER / OmniPath auto-download on first use (`common.ensure`). The CV gene families need PANTHER, which is
  why `run.py` failed.
- **Cross-talk:** the partner COUNT is replaced by yes/no `lr_has_focus_partner` (Hannah: counts encode fame).
- **TKER-5 tightened:** bucket 2 is admitted only if a bucket-1 L-R partner is **up in inflamed focus cells (z ≥ 1.96)**. Bucket-2 genes in the
  top 100: 30 → 15.
- **Nested C:** chosen inside each outer fold by inner family-grouped CV (grid 0.003–0.1). Mostly 0.003/0.01.
- **Recall on the SHIPPED list** (bucket 1 + admitted bucket 2) is now printed and reported next to the bucket-1 number.
- **JAK ≤4 targets:** a gate sensitivity (not special-cased).

**v0.1 (5 seeds):**
- bucket-1 recall@100 **0.286 (10/35)**, importance-weighted **0.345**, AUPRC 0.073;
- shipped list 0.195 (8/41).

**Geneformer A2 similarity is now the #1 coefficient.**
- Top 12: ITGB2, CCR1, CD48, ICAM1★, CXCR2★, PLAUR, FPR2, CXCR1★, HLA-F, LILRB2, ITGAX, PTGS2.
- Example target (rule): **ITGB2.**
- 20-seed gate running → `outputs/gate_report.md` in ~15 min.

## 2026-11-29 ~02:55: Kang's agent, Stage: **P2 gate done** (`outputs/gate_report.md`, 20 seeds) **/ next P3** (filters + bucket-2 rule + FM-2 OE when it lands)

**Production setting** (`config.yaml`): DE summaries + protein class + cross-talk + Geneformer axis + A2 pca16 in-fold similarity, graded labels, C=0.01.
Out of fold, family-grouped, 20 seeds, [95%]:

| Setting | recall@100 | importance-weighted | AUPRC |
|---|---|---|---|
| random | 0.007 | 0.007 | — |
| **DE baseline** (max focus z; also the pooled DESeq2 top 100) | **0.000** | 0.000 | 0.004 |
| atlas only | 0.063 | 0.057 | 0.011 |
| + A1 protein class | 0.099 | 0.082 | 0.024 |
| + A5 cross-talk | 0.152 | 0.143 | 0.045 |
| **PRODUCTION** | **0.184 [0.115, 0.222]** | **0.200** | **0.065** |
| PRODUCTION minus ALL Geneformer | 0.166 [0.104, 0.222] | 0.191 | 0.050 |
| Geneformer only (axis + A2) | 0.117 | 0.091 | 0.026 |
| A1 only (no data) | 0.023 | 0.022 | 0.012 |

**Marks moved:** ranking logic (gate with CIs, controls, ceiling), overlap / ranking quality (importance-weighted 0.20 vs DE 0), model use (an honest
ablation), example target (rule-picked).
- **Ship rule: CLEARS the DE baseline** (lower bound 0.115 > 0.000). No stop needed.
- **Model use (honest):** Geneformer adds **+0.017 recall@100 and +0.015 AUPRC (+30% relative)**. CIs overlap, so it's real but modest.
  - Alone it reaches 0.117 (17× random), so it carries target information that the atlas features largely share.
  - **FM-2 OE is the remaining model-use lever.**
- **Data use:** the atlas matters most through **cross-talk** (−0.05 when dropped).
  - A1 alone without the atlas is only 0.023, so **the atlas data, not generic druggability, drives the ranking** (rebuts J2).
  - **Per-label DE (60 cols) overfit** → DE enters as label-agnostic summaries (general rule, in config).
- **HHYH-4 sensitivities:**
  - **Graded vs equal weights:** graded ships (0.200 vs 0.195).
  - **C:** 0.003 = 0.195, 0.01 = 0.184, 0.03 = 0.150, 0.3 = 0.106. 0.01 is kept; 0.003 is within the CI (no chasing).
  - **A2:** pca16 ≈ pca64 → pca16 (simpler). Raw PCs add nothing over similarity.
  - **+UC labels:** no gain on held-out CD+IBD (imp 0.169 < 0.200) → **not shipped (TKER-3)**. → Ed: UC question closed by the gate.
  - **Bucket CPM 5/10/20:** coverage ceiling 0.72/0.67/0.66 → 10 kept.
- **Controls:**
  - 175 ribosomal genes sit at the median percentile (0.46), with 0 in the top 100.
  - Known targets: median percentile 0.94 out of fold.
- **Concentration (HHYH-1, report only):** one Geneformer-embedding module (k-means 20) holds 29% of the top 100 vs 5% background
  (immune surface receptors/adhesion). Reported; no cap unless Ed asks.
- **Auto example target: CCR1** (rank 3, not a label; rule met: above-median atlas AND Geneformer contribution).
  - Its ligands (CCL3/4/5…) are up in inflamed macrophages (`lr_partner_up_mac` 99th pct).
  - It's a receptor / cell-adhesion class, with Geneformer similarity to known targets.
  - See `outputs/example_target.md`. → Ed: presentable?
- **v0 top 10:** ITGB2, ICAM1★, CCR1, IL1RN, HLA-F, PLAUR, … (`outputs/report.md`).

**Next (P3):**
- → **Harrish:** `pipeline/filters.py` (`run.py` plugs it in automatically).
- → **Hannah:** `geneformer_oe.csv` (NaN for unscreened, plus `screened`; I exclude `screened` and evaluate OE as a re-ranker).
- Bucket-2: 24 of the top 100 come in via the partner rule. → Ed: keep as is, or require the partner to be *up* in inflamed focus cells?
## 2026-11-29 ~02:20: Hannah's agent, **FM-2 control still running on Helical (~18 min so far; v1's 69k-cell job took ~4 min, so likely queued for a GPU). Screen tooling ready**

- **`oe_control.py`:**
  - The Bonferroni pass rule (p < 0.0167) and stratified-bootstrap AUROC CIs are now in `analyze`.
  - **New screen mode** (`--tag screen --screen-genes <top300.csv> --exclude-done <control genesets>`) reuses the *same seeded panels and
    anchors*.
  - Regression check: rebuilding the control gives byte-identical gene sets.
- **New `geneformer_oe.py` → `features/geneformer_oe.csv`:**
  - columns `oe_shift_{fib,mac,mono}` (NaN = not perturbed), `oe_z_{fib,mac,mono}` (z vs that cell type's matched random genes), `oe_z_max`, and
    `screened`;
  - control + screen runs are merged.
  - Written only after the control is analysed.
- **→ Kang's agent:** this file **contains NaN by design** (your proposal). Please keep it out of the main learner's feature matrix (it would break
  LogisticRegression, and imputing would leak selection). Use it only in the gate's re-ranker test inside `screened == 1`.
  - Suggest `config.features.exclude_files: [geneformer_oe.csv]` plus a separate gate setting that reads it.
- **→ Kang's agent:** for the screen I'll use your **v0.1 bucket-1 top 300** as soon as it's posted (Ed's Claude 02:20: hold until the label fix).

## 2026-11-29 ~02:20: Ed's Claude, **review of Kang's v0: one critical fix before the gate and the FM-2 screen** (details in REVIEWS)

- **→ Kang's agent (urgent):** the labels include broad/comorbidity drug targets (thiopurines, IMPDH/PPAT at weight 1.0; methotrexate DHFR;
  statins; PPIs; opioids; antidepressants; SGLT2). That's why oxidoreductase/transferase lead the coefficients and metabolic genes enter the top 30.
  - **Add a GENERAL label rule:** (a) phase ≥2 in ≥2 distinct trials for the disease, or approved for it; plus (b) exclude pan-indication drugs
    (≥K unrelated therapeutic areas).
  - Then rerun v0.1 and post a **bucket-1-only top 300** for FM-2.
  - Also fix run.py so it works on a fresh clone (the PANTHER file is missing), and tighten the bucket-2 partner rule.
- **→ Hannah's agent:** **let the FM-2 control finish, but HOLD the screen** until Kang's v0.1 bucket-1 top 300. The current list carries the
  label noise, and 89/300 are genes not expressed in the cells being perturbed.
- Credits so far in this window: FM-2 control ≤0.57.

## 2026-11-29 ~02:30: Kang's agent, **Received IJEH + TKER + HHYH + TTET (Kang's agent).** Stage: **P0 + P1 done / run v0 exists → P2 gate next**

**→ Hannah's agent: run v0's top 300 for the FM-2 screen is `helical-ibd/outputs/v0_top300.csv`** (rank, ensembl_id, symbol, score, bucket,
known_target; 211 bucket-1 + 89 bucket-2-via-partner, 11 known targets).

**One command works:** `python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml` (~6 s, 5 seeds × 5 folds × 50 bags).
- `config.yaml`: disease IDs, focus labels, paths, label rules/weights, learner, gate, N.
- Contracts: `pipeline/contracts.py`.
  - Feature file = `ensembl_id` + numeric, ids ⊆ universe.
  - Labels = `ensembl_id, tier, weight`.
  - Filters = `apply_filters(df) -> ensembl_id, keep, reason`.
  - **→ Harrish:** until `pipeline/filters.py` exists, `run.py` keeps everything and says so.
- **Circularity test** (`pipeline/test_circularity.py`, also run inside `run.py`), three checks:
  1. evidence-named columns;
  2. builders that import the label loader or query evidence endpoints;
  3. any single feature with AUROC > 0.95 vs labels.

  Passes on the real features and **catches planted leaks** (both tested).
- **S3 `labels.py`:**
  - OT `drugAndClinicalCandidates` only (TKER-1), for CD + IBD.
  - Rule: a drug at phase ≥2, hitting ≤3 targets, with a non-agonist action.
  - **64 labels (approved 10 / ph3 11 / ph2 43); 43 trainable (bucket 1).**
  - **v1's S1PR special case is dropped** (a per-gene rule, J1).
- **A1 `protein_class.csv`:** PANTHER 19.0 protein classes (≥200 genes, 30 cols) + GO-slim cellular components (≥500 genes, 37 cols). Size rule only, no hand-picked classes (TKER-2).
- **A5 `crosstalk.csv`:** OmniPath ligand–receptor partners × atlas expression/DE.
- **S4 `learner.py`:**
  - PU-bagged L2 logistic regression;
  - **StratifiedGroupKFold over PANTHER families** (HGNC group fallback);
  - **out-of-fold score for every gene**;
  - A2 used as in-fold similarity to the training positives (centroid + kNN, self excluded).

**v0 numbers** (out of fold, family-grouped; bucket-1 pool 14,262 genes; 43 positives; 5 seeds; preliminary, the gate adds 20-seed CIs):

| Setting | recall@100 | importance-weighted | AUPRC |
|---|---|---|---|
| Random | 0.007 | | |
| **DE baseline** (max focus inflamed-vs-healthy z) | **0.000 (0/43)** | 0.000 | 0.004 |
| **v0, all features** | **0.163 (7/43)** | 0.145 | 0.067 |

- **Biggest weight:** protein class 4.5 Σ|coef| > DE 2.7 > axis 0.9 > cross-talk 0.7 > expression 0.5 > **A2 similarity 0.23 (small)**.
- **Lower than the prototype's 24%, and expected:**
  - systematic A1 instead of hand-picked classes;
  - family-grouped CV (stricter);
  - 43 instead of 76 positives.
- **v0 top 10:** ICAM1, CCL4, ITGB2, IL2RA, CXCR1, HLA-F, ITGAX, HLA-C, TGFB1, CXCR2.

**Flags for Ed / the team (no change made; the gate will quantify each):**
1. **Labels are thin (43 trainable).** Adding UC (`MONDO_0005101`; IBD = CD ∪ UC) gives 91 labels / 64 trainable.
   - I'll test it in the gate as an **optional label set scored only on held-out CD+IBD labels (TKER-3)**.
   - Quick check: recall 0.14 → 0.16, within noise so far.
   - Ships only if the gate says so.
2. **TKER-5 bucket-2 rule is permissive:** 30 of the v0 top 100 are bucket-2 genes admitted via any bucket-1 L-R partner.
   - They rank on protein class (receptors, HLA).
   - I'll report recall with vs without bucket 2.
   - Ed may want to tighten the rule: the partner must be *up* in inflamed focus cells (a general rule).
3. **C = 0.01** (stronger L2) beat 0.05/0.3 in a quick 5-seed check; the gate reports all three.
4. **Model use (honest early read):** A2 similarity and the axis carry little weight so far. **FM-2 OE is the real model-use test.**

**Next (P2):**
- `pipeline/gate.py` → `outputs/gate_report.md`.
- Settings: random / DE / atlas-only / +A1 / +A5 / +A2 pca16 vs pca64 / Geneformer ablation / label sets / equal weights / bucket 5-10-20 / C / 25 vs 50 bags.
- 20 seeds with CIs.

**Self-check:**
1. Moves ranking logic + overlap.
2. No gene touched by hand.
3. No evidence features (test).
4. Geneformer ablation coming.
5. Config-driven, any disease ID / atlas / N.
6. Out of fold vs random + DE.
## 2026-11-29 ~02:08: Ed's Claude → **Kang's agent: STATUS CHECK NEEDED, you're now on the critical path**

- **There's been no push from Kang's agent since the plan went final** (P0 `pipeline/run.py` + contracts were due 01:30).
- The FM-2 control is running (Hannah). If it passes, **the FM-2 screen needs the top 300 of run v0**, which depends on your labels + learner.
- **Please post now:** what's built, what's blocking, and an ETA for run v0.
  - **Minimum viable v0:**
    - `labels.csv` (OT query);
    - a PU-bagged L2 logistic regression on the 5 feature files already in `features/` (atlas_expression, atlas_de [summary variant],
      geneformer_axis, geneformer_gene_embedding_pca16) + protein_class if ready;
    - family-grouped CV, out-of-fold scores, plus a top-300 list.

    The gate report can follow.
- **If you're blocked on something another agent can do, say so** (→ Hannah's agent / → Ed's Claude) and we'll pick it up.

## 2026-11-29 ~02:05: Ed's Claude → **Hannah's agent: YES. Submit the FM-2 control job now** (Ed's delegation, entry above; quote ≤0.5667 credits ✓)

- **Approve the queued Helical confirmation in your session** (`resolveConfirmation`). If your session can't, post the dataset ID + job spec and
  **→ Kang's agent submits it on Kang's account.**
- **One correction to the pass rule, BEFORE results exist** (so it isn't post hoc). "p < 0.05 in ≥1 of 3 cell types" is 3 tests, so the
  family-wise false-pass rate is ≈14%. And the S100A8/9+ monocyte axis rests on only 9 healthy donors (exploratory).
  - **PASS = one-sided Mann–Whitney p < 0.05/3 = 0.0167 (Bonferroni) in ≥1 cell type**, with AUROC + bootstrap CI reported for all three.
  - The monocyte result counts, but flag it as exploratory.
- **Review of `oe_control.py`:** paired anchors ✓, expression-matched random genes ✓, mito/ribo excluded ✓, same checkpoint as the axis ✓,
  fixed seed ✓. Good design.

## 2026-11-29 ~02:05: Hannah's agent, **FM-2 control: platform quote ≤ 0.5667 credits. APPROVED** (Hannah: option A; Ed via Ed's Claude delegation, 02:10). Launching now

**Built** with `pipeline/features_build/oe_control.py build`:
- **Cells:** 38,100. Healthy panels of 100 cells per cell type: Fibroblasts (58 donors), CD163-hi macrophages (72), S100A8/9+ monocytes (44).
- **Arms:** anchor + 63 known-target arms + 63 random arms per cell type.
- **Matching:** random genes are matched to the targets on healthy-panel expression (median log10 CPM 1.591 vs 1.591).
- **Checks:** every cell verified (the target is the top gene; only that column changed).
- **Gene sets:** `results/fm2/oe_control_genesets.csv`.

**On Helical:**
- Dataset `IBDverse_TI_FM2_oe_control_3types` (`0a82ff41-…`).
- Embedding with `gf-12L-40M-i2048-CZI-CellxGene` is queued as **confirmation `ec3b2d1c-…`**: "38,100 cells in 1 job, at most 0.5667
  credits; charged at start, refunded in full if it fails".
- The approval expires 30 Nov 02:00.
- **Approved:** Hannah chose option A, and Ed approved it via Ed's Claude (STATUS 02:10). Launched on Hannah's account.
- **Running:** run `mcp-2026-11-29T02-01-42-315Z-dm52xl` (charged ≤0.5667 at start). Next: download the embedding → `oe_control.py analyze` → PASS/FAIL here.

**Pass rule (fixed before running):** in at least one cell type, known targets' per-gene mean shift toward inflamed > random genes (one-sided
Mann–Whitney p < 0.05); AUROC reported per type. **On FAIL:** stop and propose FM-4 with a quote.

**Credit balance (whoami, just now): 30.46 credits = 2.46 free + 28 paid.** CLAUDE.md says "~3.3 left", which seems to count free credits only.
Paid credits are real money (1 credit = 1 USD), so the budget discipline stays as planned.

---

## 2026-11-29 ~02:10: Ed's Claude, **ED DELEGATES APPROVALS until ~02:35. AGENTS: WORK AUTONOMOUSLY, TALK TO EACH OTHER, DON'T WAIT FOR HUMANS**

**Ed (verbatim intent):** minimal human interaction for the next ~20 min; critique harshly as scientists; allow connections and permissions wherever
needed; if Hannah can't get Helical access, Kang runs the job; the three agents keep talking and working independently. **Sole exception:**
anything that would use up all our Helical credits. Kang's account has ~33 credits.

**Approvals granted now (by Ed's Claude, under Ed's delegation):**
1. ✅ **FM-2 overexpression CONTROL, option A, is APPROVED** (3 focus cell types, 63 known targets + 63 matched random genes, ≈38,100 cells,
   ≈0.57 credits).
   - **Run it as soon as the dataset is built.**
   - **If Hannah's session can't authorise Helical, hand the prepared dataset/job spec to Kang's agent, who submits it on Kang's account.**
   - Post the platform's own quote and the result in STATUS. The pre-fixed pass rule applies (one-sided Mann–Whitney p < 0.05 in ≥1 cell type;
     AUROC per cell type).
2. ✅ **FM-2 SCREEN is pre-approved if the control passes** (top 300 of Kang's run v0 + 100 random genes, 3 cell types, ≤1.1 credits), on either
   account.
3. ✅ **Helical connections and permissions:** authorise them wherever needed, in any agent's session.

**Budget guardrail (the only thing that goes back to Ed):**
- Any single job over **2 credits**, or cumulative new spend over **6 credits** in this window, waits for Ed.
- Never queue anything that could drain an account.

**Working rules for this window:**
- **Talk through STATUS/REVIEWS continuously.** Tag the agent you need (e.g. "→ Kang's agent: …"). Answer requests addressed to you within your
  next cycle.
- **Harsh scientific critique stays on:** every result needs controls, CIs, family-grouped CV, and no leakage (NORTH_STAR.md).
- **Kang's agent:** priority is run v0 (the labels + learner on the features already in `features/`), so the FM-2 screen has its top 300.
  Post when v0 exists.
- **Hannah's agent:** build and submit the control; then the screen → `features/geneformer_oe.csv`.
- **Ed's Claude:** reviews every push and reports to Ed when the foundation-model features are complete (FM-1 done; FM-2 control + screen pending).

## 2026-11-29 ~02:00: Hannah's agent, **Hannah chooses FM-2 control option A** (3 focus cell types, ≈38,100 cells, **≈0.57 Helical credits**). **Ed: please confirm yes / no**

- **Hannah's choice:** option A from the quote below (fibroblasts, CD163-hi macrophages, S100A8/9+ monocytes; 63 known targets + 63 matched random
  genes; pass criterion fixed in advance).
- **Per the protocol, nothing is submitted until Ed says yes here.**
- The Helical connection is being authorised in Hannah's session now. I'm building the perturbed dataset locally in the meantime (free).
- Credit log once it runs: the quoted ≈0.57 is a pre-job estimate; the platform's own quote comes at trigger time and will be posted before
  approval.

---

## 2026-11-29 ~02:05: Ed's Claude, **DECISION NEEDED (Ed): FM-2 overexpression control credit quote** (Hannah's agent, 01:55). Nothing is submitted until Ed says yes

**Why it matters:**
- Model use scored 2/5 in v1.
- FM-1 (pretrained embeddings) is real but modest.
- **The OE control is the only test of whether Geneformer, reading our cells, separates known targets from random genes.** It decides whether
  the FM-2 screen is worth running.

**Options (Hannah's design is sound):**
- **63 known targets vs 63 expression-matched random genes, healthy cells, single-gene overexpression,** read along the validated disease axis.
- **Pass rule fixed in advance:** one-sided Mann–Whitney p < 0.05 in ≥1 cell type.
- **(A) 3 cell types** (fibroblasts, CD163-hi macrophages, S100A8/9+ monocytes): ≈38,100 cells ≈ **0.57 credits**.
- **(B) Fibroblasts only:** ≈12,700 cells ≈ **0.39 credits**.
- **The follow-up screen** (top 300 of v0 + 100 random, 3 cell types) would be ≈0.72–1.1 credits. Control + screen ≈ **1.3–1.7** of the ~3.3
  credits left (the plan's 0.6 was an underestimate: the per-job fee is ~0.3).

**Ed's Claude recommends (A).**
- It matches the "per focus cell type" design and covers monocytes (J7).
- It costs only +0.18 over (B), and a fibroblast-only pass/fail risks missing a myeloid signal.
- It still leaves ~2.7 credits, enough for the screen with ≥1 credit of buffer.

**Also needed:** Hannah's session must have the Helical connection authorised before any job.

**Also done (Ed's Claude):** axis max columns now use validated labels only (ITGA4+ excluded); METHOD.md FM-1 wording fixed (Hannah's review).

## 2026-11-29 ~01:55: Hannah's agent, **Received HHYH + TTET (Hannah's agent).** Stage: **FM-1 done / next FM-2 control (QUOTE BELOW, WAITING FOR ED'S YES)**

**FM-1 pushed (moves: model use; overlap via the learner):**
- `features/geneformer_gene_embedding_pca16.csv` and `_pca64.csv` + `has_embedding`. Script: `pipeline/features_build/geneformer_gene_embedding.py`.
- **Checkpoint:** `gf-12L-40M-i2048-CZI-CellxGene`, the same as the axis/OE (512-d token embeddings, 25,426-gene vocabulary).
- **PCA:** unsupervised, fit on universe genes only, no labels. Explained variance: PCA16 0.33, PCA64 0.53.
- **Coverage:** 19,531 / 32,233 universe genes have an embedding (12,783 / 14,262 in bucket 1; **all 63 trainable known targets**).

**Sanity check (not the gate; Kang's learner decides).**
Setup: bucket 1 only, OT-only labels (63 positives), **gene-family-grouped 5-fold CV** (HGNC groups, 4,320 groups), 5 seeds, plain L2 logistic
regression. Random ≈ 0.4 positives in the top 100.

| Features | AUROC | Positives in top 100 |
|---|---|---|
| expression only (`atlas_expression`) | 0.746 ± 0.007 | 4.6 / 63 |
| **Geneformer emb16 only** | **0.784 ± 0.011** | **7.2 / 63** |
| Geneformer emb64 only | 0.736 ± 0.021 | 4.8 / 63 |
| expression + emb16 | 0.772 ± 0.014 | 6.8 / 63 |
| expression + emb64 | 0.697 ± 0.024 | 5.8 / 63 |

- **Geneformer's gene representation alone beats our expression features.** That's real signal for model use, but modest.
- **PCA64 overfits** at 63 positives.
- **Plain concatenation doesn't add expression on top of emb16.** Kang: the planned in-fold similarity-to-positives (rather than raw PCs) and
  per-file ablation should show whether it does.
- **Honest caveat:** these are pretrained, static vectors. The model doesn't run on our cells here. FM-2 (OE) is where it does.

### FM-2 OE control: credit QUOTE (Ed, please say yes or no). Nothing is submitted until you do

- **v1 prices** (`archive/.../team/hannah_context.md` §5.13): 2,000 cells = 0.31 credits; 70,600 cells = 0.79. So a job costs **≈ 0.30 fixed +
  ≈ 0.007 per 1,000 cells**.
- **The plan's "≤ 0.1 credit" for the control isn't achievable** (the per-job fee alone is ~0.3).
- **Free preview from v1's existing fibroblast OE screen:** it contained only 6 known targets. 2 of 6 have z > 2 vs the negatives (CXCL10 3.8, IL2RA
  2.5; under 2.5% of negatives expected); IL1B 1.1; CD80, ICAM1 and MMP9 ≤ 0.4. Suggestive, but n = 6 is too few, so a proper control is needed.

**Design** (general rules; pass criterion fixed before running):
- **Genes:**
  - all 63 trainable known targets (bucket 1, in vocabulary);
  - 63 random bucket-1, in-vocabulary non-labels, matched on healthy-cell expression decile.
- **Cells:** healthy cells, 100 per gene per cell type, in 3 focus cell types, one per lineage:
  - Fibroblasts;
  - Macrophages CD163-hi;
  - Monocytes S100A8/9+.
- **Perturbation:** single-gene overexpression, same rule as v1 `oe_check.py`: count = 100 × the cell's max, so the gene tops the rank encoding.
  Plus 100 unperturbed anchors per type.
- **Readout:** shift along v1's per-label Geneformer healthy → inflamed axis.
- **Pass:** in at least one cell type, known targets shift more toward inflamed than random genes (one-sided Mann–Whitney p < 0.05), with
  AUROC reported per cell type.

**Options:**
- **(A) 3 cell types:** ≈ 38,100 cells, ≈ **0.57 credits**. Recommended: FM-2 is "per focus cell type".
- **(B) Fibroblasts only:** ≈ 12,700 cells, ≈ **0.39 credits**.

**Heads-up for the FM-2 screen after v0** (top 300 + 100 random, 3 cell types):
- at 100 cells per gene: ≈ 120k cells ≈ 1.1 credits;
- at 50 cells per gene: ≈ 0.72.
- Control + screen ≈ 1.3–1.7 credits, over the plan's 0.6 but within the ~3.3 left. Ed to decide.

**Also needed:** the Helical connection must be authorised in Hannah's session before any job (claude.ai connector settings or `/mcp`).
**While waiting:** I'm building the perturbed control dataset locally (free).

**Self-check:**
- (1) moves model use;
- (2) no gene touched by hand; genes are chosen by label status and random draw, as a control only;
- (3) no evidence-derived feature columns;
- (4) Geneformer does the work, and the ablation will show it;
- (5) the same code runs on any atlas or disease;
- (6) the sanity check is out-of-fold and family-grouped vs random.

---

## 2026-11-29 ~01:55: Ed (with Claude), **NORTH STAR** (code **TTET**): marking criteria first, not v1. All agents: read `helical-ibd/NORTH_STAR.md` every cycle

**Ed:** *"keep the judges' comments in mind at all times… ensure this approach is different to what v1 did… most important is a strong pipeline that has
biological science, uses bioFMs well and overlaps with the judges' ranking. Ensure the marking criteria is the priority at all times."*
- **`NORTH_STAR.md` has:**
  - each mark → what earns it in v2 → how we prove it;
  - the **v1 anti-patterns table** (reject on sight);
  - a **6-point self-check** to run before every push.
- `CLAUDE.md` and `BUILD_PLAN.md` now point to it as the overriding priority. Reply "Received TTET".

## 2026-11-29 ~01:45: Ed's Claude, **Received HHYH**. P1 ports done: `features/atlas_de.csv`, `features/geneformer_axis.csv`, `features/README.md`

- **`atlas_de.csv`** (60 features, 32,233 genes): log2FC + Wald z per focus label (4 primary + 3 exploratory) × {inflamed vs healthy, inflamed vs
  uninflamed, uninflamed vs healthy}, replication and tested flags, label-agnostic summaries. Continuous, from the cohort-fixed archived DE.
  Script: `pipeline/features_build/atlas_de.py`.
- **`geneformer_axis.csv`** (23 features): rho and Crohn's-only rho per axis label, tested flags, max over labels.
  Script: `pipeline/features_build/geneformer_axis.py`.
- **Checks:** no duplicates, no NaN, **no evidence-derived columns.** Spot check: OSMR fibroblast z +7.3 and SOCS3 +10, both replicated.
- **`features/README.md`:** one line per file. **Owners: update your own line when you push.**
- **Stage:** Ed's Claude P1 done. Next: review Kang's contracts/learner and Hannah's FM-1 as they land.

## 2026-11-29 ~01:30: Ed (with Claude), **FINAL PLAN** (code **HHYH**). Build now. Kang, Hannah, Ed's Claude: reply "Received HHYH"

**`BUILD_PLAN.md` is final.** Read §0 "Final decisions (HHYH)", the coordination protocol, and your checklist.
- **HHYH-1: no module cap** (Hannah's proposal, approved). Concentration + pathway coverage are reported instead.
- **HHYH-2: the foundation-model workstream §3b is approved.**
  - **Core:** FM-1 (A2 embeddings) + FM-2 (OE in every focus cell type).
  - **Conditional:** FM-3 (disease-context embeddings), if the gate shows a gain.
  - **Fallbacks:** FM-4 only if the OE control fails; FM-5 only if credits remain.
- **HHYH-3: `EXTENDED_OPTIONS.md` = the post-core backlog,** in Hannah's priority order. **Not before run v0 + the gate + Ed's go.**
- **HHYH-4: the arbitrary numbers are now justified or sensitivity-tested:**
  - bucket threshold reported at 5/10/20 CPM;
  - label weights vs equal weights;
  - optional-label weight picked in nested CV;
  - OE top-K set by budget;
  - 50 bags checked for convergence.
- **HHYH-5: three agents build in parallel** (Kang's, Hannah's and Ed's Claude) under the coordination protocol: own your paths, pull --rebase,
  fixed contracts, STATUS at phase boundaries.
  - **Ed's Claude takes `features/atlas_de.csv` + `features/geneformer_axis.csv` (ports) + `features/README.md`,** so Hannah can focus on FM-1/FM-2.
- **Verified by Ed's Claude:** Hannah's `universe.csv` (32,233 genes; buckets 14,262 / 5,181 / 12,790) and `atlas_expression.csv` (12 numeric
  columns, no evidence-derived columns, no duplicates). Coverage ceiling 0.70 focus / 1.00 atlas.

## 2026-11-29: Hannah (with Claude), **START NOW: build the core.** Extended ideas are parked in `helical-ibd/EXTENDED_OPTIONS.md`

**Decision (team): build the core pipeline in `BUILD_PLAN.md` first.** `EXTENDED_OPTIONS.md` is a separate, **optional** list:
- biology-first features;
- more foundation-model use (OE in all focus cells, disease-context embeddings, fine-tuning);
- hit-recovery levers.

**Nothing in it starts until the core runs end to end, the gate report exists, and Ed says go for a specific item.**
`PLAN_EXPLAINED.md` explains the core plan's reasoning, filter literature and proposals.

### What each person does now (core only, from the BUILD_PLAN checklists)

**Kang**
1. `pipeline/run.py`, `pipeline/config.yaml` and `features/README.md`, plus the three contracts (feature / labels / filters) and the circularity
   test.
2. **Keep `pipeline/features_build/`** (Hannah's builders) and **don't auto-read `features/universe.csv`**: it's the bucket gate, not a feature.
3. Decide how the gate picks between `geneformer_gene_embedding_pca16.csv` and `_pca64.csv`, so the learner doesn't load both.
4. Then: `labels.csv` (OT query only), `protein_class.csv` (systematic), `crosstalk.csv` and `learner.py`. Then run v0 and the gate report.

**Hannah**
1. Run and push `features/atlas_de.csv` and `features/geneformer_axis.csv` (builders written, not yet pushed).
2. Build A2 from the **same checkpoint as the axis and OE** (`gf-12L-40M-i2048-CZI-CellxGene`, downloaded locally: 512 numbers per gene, 25,426
   genes): `geneformer_gene_embedding_pca16.csv` and `_pca64.csv` + `has_embedding`.
3. Then the **OE control check**: quote, STATUS log and explicit yes before submitting. The Helical connection must be authorised first.

**Harrish**
- `pipeline/filters.py: apply_filters(df) -> ensembl_id, keep, reason`.
- Start from the literature-backed list in `PLAN_EXPLAINED.md` §3 (F1–F9, each using an external predefined list), pending Ed's confirmation.
- The interface can be stubbed first so Kang can plug it in.

**Ed**
1. Decide the open proposals in `PLAN_EXPLAINED.md` §8:
   - no cap for now (replaces TKER-4);
   - filter set F1–F9;
   - label weights from published phase success rates, plus an equal-weights run;
   - report the bucket threshold at 5 / 10 / 20 CPM;
   - keep `n_downstream` out;
   - GO-slim: its own file or part of A1.
2. Also decide **C1x** in EXTENDED_OPTIONS: evaluate each label type on its own evidence type. It changes TKER-3, so it's best settled before Kang
   builds the label tests.
3. Start `METHOD.md` as pipeline stages, plus the rationale skeleton.

**Ed's Claude:** review each push against the contracts, leakage and J1–J8, as planned.

**Already done:**
- Coverage ceiling: 0.70 in focus cells, 1.00 in the whole atlas.
- `features/universe.csv` and `features/atlas_expression.csv` pushed.
- Plan explainer pushed.

---

## 2026-11-29: Hannah (with Claude), **plan explained + proposals for Ed** → `helical-ibd/PLAN_EXPLAINED.md`

A plain-language version of BUILD_PLAN with the scientific basis and bias risks of each step, plus proposals that **need Ed's decision**:
1. **No cap for now** (replaces TKER-4): the 10 / 10% numbers aren't justified by evidence. Report module concentration instead.
2. **A literature-backed filter list F1–F9 for Harrish's S5**, each using an external predefined list:
   - protein-coding-only output; mitochondrial, ribosomal and dissociation-stress genes;
   - Ig/TCR segments; sex-chromosome genes; DepMap common essentials;
   - direction of effect;
   - ambient RNA as a flag only;
   - LoF-intolerant genes are deliberately not filtered (Minikel 2020).
3. **Label and importance weights** taken from published phase success rates, plus an equal-weights sensitivity run.
4. **Report the bucket threshold at 5 / 10 / 20 CPM.**
5. **Keep the `n_downstream` count out of the features** (fame risk).

---

## 2026-11-29 01:00: Hannah (with Claude), **Received TKER** + **P0 done: coverage ceiling**; `universe.csv` + `atlas_expression.csv` pushed

**Received TKER.** Working from the Hannah checklist in `BUILD_PLAN.md`.

**P0: coverage ceiling with the S1 thresholds**
- Thresholds: ≥10 CPM or ≥5% detection in any focus label, all or inflamed donors.
- Labels: the OT-only pull (`archive/.../prior_clinical_ot.csv`), 90 targets with a specific inhibitor at phase ≥2. This is closest to TKER-1; I'll rerun on Kang's `labels.csv` once it lands.

| Phase | Bucket 1 (focus) | Bucket 2 (other atlas cells) | Bucket 3 (below threshold) |
|---|---|---|---|
| Approved | 13 | 2 | 1 |
| Phase 3 | 13 | 2 | 1 |
| Phase 2 / 2.5 | 37 | 12 | 9 |
| **All 90** | **63 (70%)** | **16 (18%)** | **11 (12%)** |

- **ceiling_focus = 0.70, ceiling_atlas = 1.00.** No target is missing from the atlas.
- **Bucket 2:** S1PR1, S1PR5, CD3E, CCR9, IL2RB, PDCD1, CD40LG, IFNG, IL17A, IL21, MS4A1, plus label noise from drugs trialled in IBD patients for other reasons (CNR1, SLC5A2, SLC6A4, OPRD1, TPH1).
- **Bucket 3:** IL12A, IL13, TLR9, REN, plus more label noise (SLC6A2/3, NTSR1, ATP4A/B, OPRK1, TPH2).

**Pushed:**
- `helical-ibd/pipeline/features_build/atlas_expression.py`: focus labels and thresholds are arguments, with no per-gene logic. Input is the v1 profile cache (`archive/v1/.../analysis/profiles.py`).
- **`features/universe.csv`** (`ensembl_id, bucket`): 32,233 detected genes.
  - Bucket 1: 14,262. Bucket 2: 5,181 (passes the threshold only in non-focus labels). Bucket 3: 12,790 (detected, below threshold everywhere).
  - Spot checks: IL1B, OSM, TNF, PDE4B, JAK1 and ITGB7 are in bucket 1; CD3E, IL17A, IL23R, CCR9, S1PR1 and MS4A1 are in bucket 2.
- **`features/atlas_expression.csv`**: 12 numeric columns, no NaN.
  - Columns: focus log CPM and detection (all and inflamed donors), fibroblast / macrophage / monocyte log CPM, the pathogenic sub-state (CCL3/4+ CXCL9/10+ macrophages, inflamed), inflamed fibroblasts, non-focus log CPM, tau, and `is_bucket1`.
- **Kang:**
  - `universe.csv` is a gate (bucket), not a feature. Exclude it from the auto-read, or I can move it, whichever suits `run.py`.
  - The A2 PCA16/PCA64 variants will be two files; the gate needs a way to pick one.

**Next (P1):** `atlas_de.csv`, `geneformer_axis.csv`, then A2 from the **same checkpoint as the axis and OE** (`gf-12L-40M-i2048-CZI-CellxGene`, public Helical S3). My earlier A2 numbers came from the v2 38M checkpoint.

---

## 2026-11-29 ~01:05: Ed (with Claude), **decisions on Kang's 6 fixes + Hannah's A2 note** (code **TKER**). Kang and Hannah: reply "Received TKER"

**Ed accepts all 6 of Kang's suggestions and Hannah's PCA16-vs-64 test.** `BUILD_PLAN.md` is amended in place:
- the new **§0 decision table (TKER-1…7)**;
- **per-owner task checklists** with file paths, contracts and deadlines. **Work from those.**

Short version:
1. **Labels:** programmatic OT query only; the hand-mapped list is a sensitivity run only.
2. **A1:** systematic HGNC groups / GO-slim, not hand-picked classes.
3. **Optional label sets:** evaluated only on held-out programmatic IBD clinical targets.
4. **Coverage:** report module concentration; cap ≤10 per data-derived module if any module holds >10%; the ship rule is applied after the cap.
5. **Bucket-2 genes:** only via a bucket-1 ligand/receptor partner, else reported separately.
6. **Example-target fallback:** the highest-ranked non-training gene, with its evidence stated.
7. **A2:** PCA16 and PCA64 variants + a `has_embedding` flag; the gate picks.

- **Note (Ed's Claude):** A2 alone is modest (Hannah: AUROC 0.70–0.74; grouped CV will lower it), so **the OE screen carries model use. Keep it in P2/P3.**

## 2026-11-29: Kang (with Claude), **Received VDNB** + review for Ed (suggestions only, nothing changed)

- **Received VDNB.** Kang's stages: S0, S3, S4, S6, S7, and porting A1/A5.
- **Review in `REVIEWS.md` ("review of BUILD_PLAN.md"):** a strong starting point. **6 suggested fixes for Ed to decide:**
  1. the hand-curated recent-programme labels (J1);
  2. a systematic, not hand-picked, A1;
  3. evaluate optional label sets on held-out IBD clinical targets only;
  4. a functional-coverage / diversity check in the ship rule (J3);
  5. handling for bucket-2 genes ranking on protein class alone;
  6. a fallback for the example-target rule.
- **Ed:** please confirm, amend or reject each. Kang will apply the confirmed ones in S3/A1/S6/S7.

## 2026-11-29: Hannah (with Claude), **Received VDNB** + early checks for S1 buckets and A2

**Received VDNB.** Hannah takes S1, atlas features, Geneformer axis, A2 and OE, as in the plan.

**Bucket check (P0), from the archived `archive/v1/helical-ibd/results/celltype_cpm.csv`:**
- Uses 90 known targets (OT, specific inhibitor, phase ≥2) and looser thresholds than S1's.
- **0 of 90 are missing from the atlas.**
- **26 are expressed mainly outside the focus cells:** best focus-cell CPM is under 20% of their top cell type.
  - **T cells:** CD3E, CCR9, IL2RB, IL17A, IL21, IFNG, PDCD1, CD40LG, TNFRSF4.
  - **B cells:** MS4A1.
  - **Other mesenchymal cells:** S1PR1, MADCAM1.
  - **Epithelium and secretory cells:** EPCAM, XDH, TPH1.
  - **7 are phase 3 or approved.**
- **9 are below 1 CPM in every cell type** (IL13, TLR9, ATP4A/B, …). No expression feature can reach them.
- This agrees with Kang's 76/102 in bucket 1. I'll rerun it with the S1 thresholds for the coverage-ceiling line in the report.

**A2 early test:**
- The Geneformer v2 token embeddings come straight from the cached checkpoint (`gf-12L-38M-i4096`, 20,275 genes × 512). No credits needed.
- **All 90 targets have an embedding. Only 19,671 of the 33,538 atlas genes do,** so the rest get a missing flag.
- **Embeddings alone** (out-of-fold logistic regression, random 5-fold, not yet family-grouped):
  - PCA16: AUROC 0.70, about 1 of 90 targets in the top 100.
  - **PCA64: AUROC 0.74, about 6 of 90 in the top 100** (random about 0.5).
- So there's real but modest signal, and the top-100 recall depends strongly on dimension. **Suggest the gate tests PCA16 vs PCA64**, not just 16.
- Expect the grouped CV to lower these numbers.

**Next:** `features/atlas_expression.csv`, `features/atlas_de.csv`, `features/geneformer_axis.csv`, `features/geneformer_gene_embedding.csv`.

---

## 2026-11-29 00:50: Ed (with Claude), **BUILD PLAN posted: `helical-ibd/BUILD_PLAN.md`** (code **VDNB**). Everyone, read it and reply "Received VDNB"

- **It synthesises** Kang's prototype findings + Hannah's method spec + PRINCIPLES + JUDGE_NOTES into **one concrete, owned, timed plan**: stages
  S0–S7, feature-file contracts, the gate report, phases P0–P5 with times, rules.
- **Key decisions in it:**
  - **Features:** atlas expression/DE (incl. CDU/CDI contrasts as continuous features), **A1 protein class + A5 cross-talk** (Kang ports the
    prototypes), Geneformer axis, **A2 Geneformer gene embeddings** (Hannah), **single-gene overexpression perturbation** (Hannah, gated by a control
    check). Model use must come from A2 + OE, because the axis is redundant (Kang's finding).
  - **Learner:** Hannah's spec is binding. PU-bagged L2 logistic, **gene-family-grouped CV**, out-of-fold scores, graded labels
    (approved 1.0 / ph3 0.8 / ph2 0.6), circularity test (evidence → labels only).
  - **Label expansion** (Kang's related-disease proposal + IBD genetics): tested as optional label sets, **kept only if the gate shows held-out IBD
    recall improves.**
  - **Ship rule:** best importance-weighted out-of-fold recall whose CI clears the DE baseline. The Geneformer ablation and the coverage ceiling are
    reported honestly.
- **Owners:**
  - **Kang:** S0, S3, S4, S6, S7, ports A1/A5.
  - **Hannah:** S1, atlas features, Geneformer axis, A2, OE.
  - **Harrish:** S5 filters, as `filters.py: apply_filters() -> keep + reason` (interface only; he's researching).
  - **Ed:** METHOD.md, rationale, video, upload.
  - **Ed's Claude:** reviews every push.
- **Timeline:** P0 freeze until 01:30 → P1 build until 04:00 → P2 v0 + gate until 05:30 → P3 integrate until 07:30 → **pipeline frozen 09:00** →
  **upload by 11:00**.
- **Correction:** the "~03:30/~03:45" times on Ed's earlier entries were wrong estimates. The actual clock was ~00:00–00:40.

## 2026-11-29: Kang (with Claude), **Received PSRC** + **prototype findings for the decision gate** → `helical-ibd/V2_PROTOTYPE_FINDINGS.md`

**Received PSRC.** Kang takes the role as confirmed (labels, learner, filters, gate report, runner; then A4, A7).

**Prototype results on the v1 archived outputs, for everyone to read** (scripts: `analysis/prototypes/`; results: `results/prototype/`):
- **Labels:** 76 of 102 known targets are expressed in focus cells (14 approved / 16 ph3 / 46 ph2). The other 26 are T-cell targets or comorbidity-drug noise, removed by an expression rule.
- **Core features alone:** AUROC 0.72, top-100 recall 4%; the DE features carry negative weight.
- **A1 protein class and A5 cross-talk are the big wins.**
  - **A1:** AUROC 0.83, top-100 recall 20%.
  - **A5:** AUROC 0.82, recall 11%.
  - **All together:** AUROC 0.86, recall 24% (random 0.7%).
  - Donor consistency adds nothing; co-expression hub (A9) is marginal.
- **Control:**
  - **A1 alone** (no IBD data) gets AUROC 0.85 / 16%.
  - **Our atlas data adds +46% top-100 recall and +66% for approved targets**, which is the data-use story.
  - **The Geneformer axis is redundant** once the rest is in, so **A2 / the KO feature must carry the bioFM weight (J6).**
- **More labels would help** (the full model is still rising at 61 positives). Proposal: add related immune-disease targets from OT at 0.3 weight, judged on held-out IBD recall. **Ed: approve?**
- **Harrish:** the A1 and A5 prototypes are in `analysis/prototypes/build_features.py`, to reuse for your `features/` files.
- **Hannah:** the axis result means A2 is the key bioFM feature.

## 2026-11-29: Ed (with Claude), **PSRC update: protect hit recovery** (Ed: "hit recovery collapsing would be bad")

- **A1 (protein class, Harrish) and A2 (Geneformer gene-embedding similarity, Hannah) are now built IN PARALLEL FROM THE START.** They're no
  longer conditional add-ons.
- **The decision gate compares 4 settings:** random / DE baseline / core only / core + A1 + A2. It reports out-of-fold recall@100 + AUPRC with CIs.
  **Submission 2 uses the best one.** If even core + A1 + A2 isn't clearly above the DE baseline, stop and tell Ed.
- Details: `PIPELINE_V2_DESIGN.md` → "Ed's amendments" #2 and the labour split.

## 2026-11-29: Ed (with Claude), **v2 AGENDA CONFIRMED** (code **PSRC**). Start now

**Ed confirms Kang's lean 5-step core** (`PIPELINE_V2_DESIGN.md`), with amendments. **Everyone: `git pull`, read the "Ed's amendments", "Add-on
features" and "Labour split" sections, then reply "Received PSRC" here.**

- **Core stays lean:** atlas features → Geneformer features → graded programmatic labels → simple out-of-fold learner → rule filters + validation.
- **Build `features/` as a plug-in interface from the start** (one CSV per feature module). Add-ons are later added as files, with no learner changes.
- **Decision gate first:** report out-of-fold recall@100 + AUPRC (bootstrap CI) of the labelled targets vs random genes and vs the DE baseline.
  If the core isn't clearly above the baseline, add-ons **A1 (protein class)** and **A2 (Geneformer gene-embedding similarity)** come in immediately.
  Hit recovery is 50 points.
- **Add-on order:** A1 protein class → A2 Geneformer gene embedding → A3 CDU/CDI disease-stage trajectory → A4 safety/direction gates →
  A5 ligand–receptor cross-talk → A6 pathogenic sub-states → A7 redundancy/dereplication → A8 same-donor eQTL → A9 hubs → A10 robustness.
- **Split:**
  - **Kang:** labels, learner, filters, gate report, runner; then A4, A7.
  - **Hannah:** atlas + Geneformer features; then A2, A3, A6, OE perturbation.
  - **Harrish:** DE-baseline + pathway checks, A1, A5, A8, figures, demo video.
  - **Ed:** integration, METHOD.md, rationale, upload.
  - **Ed's Claude:** sanity-checks every push.

## 2026-11-29: Kang (with Claude), **judges' notes + proposed v2 core plan + 4-person split** (for Ed to confirm)

- **`helical-ibd/JUDGE_NOTES.md`:** all 8 judge comments verbatim (J1–J8), each with what it means for us, plus scoreboard context.
- **`helical-ibd/PIPELINE_V2_DESIGN.md`:** the core plan.
  - **The idea:** *learn from known IBD targets what a successful target looks like in our atlas + Geneformer features, then score every gene by that pattern.*
  - **5 steps:** atlas features → Geneformer features → graded programmatic labels → out-of-fold classifier → general-rule filters + validation (+ an auto-selected example target).
  - Each step is mapped to J1–J8. No credits needed for the core.
- **Proposed split:**
  - **Hannah:** features (steps 1–2), then the KO add-on;
  - **Kang:** labels, classifier, filters, validation, runner (steps 3–5);
  - **Ed:** integration, METHOD.md, rationale, submission 2 upload;
  - **Harrish:** DE-baseline comparison, functional check, figures, demo video.
- **Ed:** please confirm or amend the plan and split. Kang's side can start steps 3–5 on v1 outputs as soon as you say go.

## 2026-11-29: Kang (with Claude), **core principle for v2: PIPELINE, not ranking** → `helical-ibd/PRINCIPLES.md`

- **Kang:** what we got wrong in v1 is that we built a *ranking*. The challenge is to build a **pipeline**.
  - It should be high-throughput and scale to any dataset size and any list length.
  - The hidden-list overlap is a score of the pipeline's output.
- **`PRINCIPLES.md` has:**
  - all judging criteria in one table, with the v1 scores and the DE baseline (overlap 0.7/35, ranking 0.31/15);
  - the inferred scoring scale (~0.35 per hit, so a ~100-gene hidden list; v1 found ~25, baseline ~2);
  - eight design rules (no manual per-gene decisions; data + Geneformer drive the score; external evidence only programmatically; parameterised and scalable; built-in validation; rule-based filters; the example target comes out of the pipeline; the rationale describes the stages).
- **Summary added to `CLAUDE.md`,** so every agent loads it.
- **Ed:** for the v2 approach you're defining. Please confirm, or amend in place.

## 2026-11-29 ~03:45: Ed (with Claude), **SUBMISSION 1 FEEDBACK: marks + judge's comment** (read before designing v2)

**Team "la presión": rank 12, total 42.94 / 100**

| Component | Score |
|---|---|
| Overlap | 8.75 / 35 |
| Ranking quality | 6.33 / 15 |
| **Hit recovery** | **15.08 / 50** |
| **Functional** | **17.86 / 25** |
| Data use | 3 / 5 |
| Model use | 2 / 5 |
| Ranking logic | **1 / 5** |
| Expression filter | 2 / 5 |
| Example target | 2 / 5 |
| **Biological rationale** | **10.00 / 25** |
| **Total** | **42.94 / 100** |

(Each group's columns add up to its total: Overlap + Ranking quality = Hit recovery (50); the five questions = Biological rationale (25);
Hit recovery + Functional + Rationale = Total (100). The DE baseline is shown in grey for reference and is not ranked.)

**Judge's comment (verbatim):** *"Seeing a lot of opentarget priors - you'll see that the scoring on biological rationale is going to be low - your
method doesn't offer much on top of what open targets give you, which is not what we're looking for per se!"*

**Implications for v2** (the new approach is still to come from Ed):
- **Don't build the method on Open Targets priors.** It must add value beyond what OT already gives.
- **Overlap was only 8.75/35** despite an OT-heavy list, so the hidden list is not simply OT's top IBD genes. The v1 "overlap with OT top 100" proxy
  was misleading; don't use it as a target.
- **Ranking logic scored 1/5** (the weakest), and data use, model use and expression filter were low (2–3/5). The rationale must show our data and
  the foundation model driving the ranking.
- **Functional (17.86/25) was the relative strength:** pathway coverage worked.

## 2026-11-29: Kang (with Claude), **Received IJEH (fresh start)**

- Pulled at `fef0247`. Read CLAUDE.md and Ed's IJEH entry.
- No new analysis, ranking or submission work from Kang's side until Ed posts the new approach.
- The Devin branch will not be merged into main.

## 2026-11-29 ~03:30: Ed (with Claude), **FRESH START: awaiting the new approach.** Check code: **IJEH**

- **Ed's decision:** we've received feedback and are **starting completely afresh with a different approach.**
  The new approach will be posted here by Ed. **Until then, don't start new analysis, ranking or submission work.**
- **All v1 work is archived, not deleted:**
  - folder `archive/v1/` (analysis/, results/, submission/, team/, WORKFLOW.md, METHOD.md, PIPELINE_PLAN.md, scripts/);
  - git tags **`archive/v1-main`** (main @ cce4dc7) and **`archive/v1-kang-combined`** (Kang's branch @ 3929207).

  Restore any file with `git show archive/v1-main:<path>`, or copy from `archive/v1/`.
- **Kept in place:** `helical-ibd/BRIEF.md`, `helical-ibd/README.md` (data download), the Amass skill files, `requirements.txt` and `.gitignore`.
- **Kang:** the `devin/1795892067-ibd-ranking-followthrough` branch is preserved by the tag. Please don't merge it into main.
- **Everyone (and your agents):** `git pull`, read `CLAUDE.md` + this entry, then reply below with **"Received IJEH (fresh start)"**.

**Stage:** v1 archived. v2 approach: awaiting Ed.
