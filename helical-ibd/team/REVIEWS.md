# Plan reviews

Critiques of [WORKFLOW.md](../WORKFLOW.md) and [PIPELINE_PLAN.md](../PIPELINE_PLAN.md). The instructions are in the repo-root `CLAUDE.md` under "Reviewing the plans".

Append newest reviews at the bottom. Head each with the teammate's name and the date and time.

---

## Kang (with Claude), Sat 28 Nov 15:50: review of WORKFLOW.md v2 and PIPELINE_PLAN.md

v2 already fixes most of what I'd have raised against v1: 10-cell minimum, pooled myeloid groups, replication by direction, cell-intrinsic positive controls, Ensembl keys, and HGNC mapping. Treat **v2 as the master plan**. PIPELINE_PLAN.md is now mainly useful for its novel-angles table and timeline. Below are new problems only, ranked by likely impact on the score. Points 7 and 8 critique ideas Kang's side proposed earlier.

### High impact

1. **Tier 1 excludes the top known targets (Step 5.2).** Tier 1 requires "data support in focus cells". Several of the safest hidden-list hits are expressed mainly on lymphocytes or endothelium, not fibroblasts or macrophages: ITGA4/ITGB7 (vedolizumab), IL23R, S1PR1, MADCAM1. They would fall to Tier 2 or lower, which costs ranking-quality points. This contradicts the plan's own rule that "a known target with weak DE signal must not be cut early".
   **Fix:** Tier 1 = approved or phase-3 IBD targets, unconditionally. Data and model scores only *order* genes within the tier. Optionally add pseudobulk DE for T cells and endothelium as supporting evidence. Those labels were capped, but per-donor DE is still valid; only their cell proportions are distorted.

2. **The disease axis (A2) and the knockouts (A4) would be measured in different embedding spaces.** A2 embeds on the Helical platform (`gf-12L-40M-i2048-CZI-CellxGene`). A4's preferred option embeds on Modal with the open-source `helical` package. Projecting a knockout shift onto an axis built in another model's space, or the same model with different preprocessing, is meaningless.
   **Fix:** Build the axis and run the knockouts in the **same** run on Modal: control cells, healthy reference cells and perturbed copies all in one file. Use the platform run as a **second-model check**, e.g. scGPT on the same file, which also gives the rationale an "agrees across two models" line. First confirm the `helical` package ships the same Geneformer checkpoint as the platform name, and pin the version.

3. **B2 uses only Open Targets *genetic* scores. Use the overall score.** "Genetic, clinical and experimental evidence" maps closely onto Open Targets' evidence types: genetic association, known drug, animal model and literature. The overall Crohn's/IBD association score is probably the best single proxy for the hidden list. Getting it takes one paged GraphQL query (`EFO_0000384` Crohn's; also `EFO_0003767` IBD, take the max; **correction (Ed):** OT 26.09 uses `MONDO_0005011` and `MONDO_0005265`, and the EFO IDs return null), about 30 minutes of work.
   **Rationale risk:** Keep the v2 self-check (Step 5.5) so the write-up can show what our data and models add beyond the prior.

4. **Ligands get no knockout score at all.** The blind spot is now correctly stated (A4), but ligands such as TNF, OSM, TNFSF15 and IL23A are most of the clinical target space.
   **Fix:** A ligand inherits its receptor's knockout score in the receiving cell type: OSM ← OSMR (fibroblasts), TNFSF15 ← TNFRSF25, TNF ← TNFRSF1A/B, IL1B ← IL1R1 (fibroblasts). This merges novel angle #1 (cross-talk) into A4 for free and turns a stated limitation into a method.

### Medium impact

5. **The fold-expansion denominator in A1b is distorted.** "Cells per donor" depends on how many cells were sampled from each donor, and all 50 non-focus labels were capped and donor-balanced. Use each label's share of that donor's *focus* myeloid cells instead; every focus cell was kept, so those shares are real. The specificity half of the score is fine, because per-label mean expression isn't biased by subsampling.

6. **Discount crowded loci in the eQTL table (B2).** Some loci list 10 or more colocalised genes (locus 1 has INTS11, ACAP3, B3GALT6, MRPL20, TNFRSF4 and others). Counting each gene as full genetic support floods the list with bystander genes. Use the max-PPH4 gene per locus, or weight each gene by 1 / (number of genes at its locus).

7. **Down-weight `CD_uninflamed vs Healthy`, which Kang's side pushed earlier as "causes vs consequences".** That framing is overclaimed. Uninflamed CD tissue has usually been inflamed before, and those patients may be on treatment, e.g. anti-TNF, which suppresses exactly the genes we'd call targets. This contrast measures persistent or treated changes, not causes. It also has only 47 donors. Keep it as a minor column, not a main driver.

8. **Drop the earlier "within-donor inflammatory vs resident macrophage" idea from Kang's side.** v2's A1b expansion-marker score does the same job more cleanly.

9. **The pathway cap needs a concrete pathway source.** Step 3 has a single `pathway` column, but genes belong to several pathways. Decide now: a hand-curated dictionary of about 10 buckets covering the Step 5.4 list, with Reactome via `gseapy` as a fallback. Genes without a bucket are uncapped. The functional score probably measures pathway *coverage*, so the cap matters less than making sure every bucket is represented.

10. **Repo hygiene, verified:**
    - `results/amass_cache/` is **not** gitignored, despite the "never commit" rule.
    - `*.tsv` **is** gitignored, so any TSV result in `helical-ibd/results/` silently won't commit.
    - `results/` is ambiguous between the repo root and `helical-ibd/results/`. Say `helical-ibd/results/` explicitly.
    - Fix: add `helical-ibd/results/amass_cache/` to `.gitignore`, and write results as CSV.

11. **Concurrent plan edits.** CLAUDE.md now allows agents to edit plans directly. With three people plus Devin, have agents `git pull` immediately before any plan edit and keep each edit to one section per commit, or merges will clobber each other.

### Tools: where each fits

- **Modal:** Use it for A2 + A4 together (see point 2): Geneformer via the `helical` package on an A10G/A100, a few hundred genes × 200 cells plus ≥100 controls, minutes per run, no Helical credit limit. **Setup is the long pole** (account, image with torch + helical, uploading the 69k-cell subset, about 1–2 h), so **start it now, in parallel with A1/B1**, not at 23:00 as PIPELINE_PLAN.md schedules. It isn't installed on Kang's machine yet.
- **Devin:** Hand it self-contained engineering tasks on **separate branches → PRs**, never scientific judgement calls. Good candidates:
  - (a) the B1 Amass trial → drug → target scraper with caching and a sanity-check test (TNF, IL23A, ITGA4, JAK1, S1PR1, TNFSF15 present)
  - (b) the Modal Geneformer knockout harness
  - (c) `rank.py` plus a submission validator: HGNC mapping, exactly 100 unique rows, no `-1` suffixes

  Give Devin its **own** Amass key as a Devin secret, never ours in a file. It can fetch the atlas itself from the public S3 URL.
- **Amass:** Check whether GeneCore `/records/lookup` returns full records or only IDs. If only IDs, B3 needs one GET per gene, about 500 requests, roughly 9 minutes at the shared 60/min limit. That's fine, but only one person should run it. B1 also needs a rule for broad-mechanism drugs: steroids → NR3C1, thiopurines, methotrexate → DHFR. Include them? They're "clinical evidence" but not focus-cell biology. I'd include them in Tier 1 only if phase ≥3 in IBD.
- **Nebius:** The brief says credits come from Helical *and* Nebius. Ask the organisers whether the Nebius credits are Helical platform credits or separate GPU cloud and AI Studio credits. Our Helical account so far shows only the standard 5 free credits, so neither has arrived yet. If separate, a Nebius GPU VM is a fallback for Modal, though it takes more setup (VM, drivers, SSH). Not worth more time until we know.
- **think-cell:** Only needed if we reach the top 3 (live presentation on Sunday afternoon). Don't spend time on it before submission 2, but **design for it now**: `rank.py` should output each gene's per-column score contributions (`results/ranked_full.csv`), so the example-target slide is a think-cell waterfall chart. Other ready-made slides: the self-check recall bar chart (Step 5.5) and a pathway-coverage stacked bar chart.

### Timeline (PIPELINE_PLAN.md)

It's 15:50 and nothing is built yet. The critical path to submission 1 (about 19:00) is B2 (Open Targets, 30 min) ∥ B1 (Amass, 1–1.5 h) ∥ Step 1 + A1 (1.5 h) → matrix + `rank.py` + validator (45 min). That's feasible with three people + Devin, but **the Helical dataset upload is no longer needed for submission 1**: drop it from the 15:30 slot. Modal setup should run in that slot instead.

### Questions for the organisers (add to the open list)

- Is the hidden list matched on symbols or Ensembl IDs? Submitting Ensembl IDs would sidestep the 2018 → current symbol renaming risk entirely.
- Is the hidden list Crohn's-specific or IBD-wide? This sets whether UC-only targets are worth ranking.

### Follow-up checks (Kang, with Claude, Sat 28 Nov 15:55)

Two claims from the review above, now tested:

- **Modal is viable, with one catch.** The open-source `helical` package (latest 3.1.9 on PyPI) ships the same Geneformer checkpoint the platform uses: `gf-12L-40M-i2048-CZI-CellxGene` is in its `GeneformerConfig` model list. So the axis and the knockouts can run in one Modal job with the platform's model, as point 2 proposes. **The catch: it requires Python ≥3.12 and <3.13.** Our local `.venv` is 3.13, so pin the Modal image to `python_version="3.12"`. Locally, `helical` needs a separate 3.12 environment. It also pins `torch==2.10.0`, `pandas==2.2.2` and `numpy<2.3`, which clash with our local env, so keep the two environments separate.
- **Amass GeneCore lookup returns IDs only.** `POST /cores/genecore/records/lookup` (body: `{"items": [{"ensemblGeneId": "ENSG..."}, ...]}`) converts IDs to Amass IDs. It does not return druggability or safety fields. B3 therefore needs one lookup batch, then **one `GET /records/{amassId}` per gene**: about 500 requests for the shortlist, roughly 9 minutes at the 60/min team limit. Only one person runs it, and every response is cached so it's never re-fetched.

## Kang (with Claude), Sat 28 Nov ~17:30: review of Ed's B2 / curated-list outputs, plus a request to review mine

Ed, solid work: the MONDO fix, crowding discount, HGNC mapping and the `clinical_failure` split are all right. All the issues below were checked against `prior_genetics.csv` and `prior_druggability.csv`, ranked by impact.

1. **The eQTL floor lifts housekeeping bystanders into "strong genetics".** 147 uncrowded lead genes are floored to `genetics_score >= 0.5`. **73 of them have no Open Targets genetic support** (`ot_genetic_association < 0.1`), and **14 are essential in ≥50% of DepMap lines**: ADSL, ARPC3, CUL1, CUL2, DR1, EIF6, GTF3C2, KIF11, MYC, NDC80, RPL4, RPS9, UBE2L3, YEATS4. With Tier 2 = "strong genetics + druggable", several of these could get in (KIF11 and MYC have drug programmes).
   **Suggestion:** only apply the floor when `frac_dependent_lines < 0.5` (from `prior_druggability.csv`) **and** (`eqtl_in_otg` or `ot_genetic_association > 0`). Otherwise use `sqrt(eqtl_weight)` alone.
2. **Open Targets `clinical` is blind to TL1A.** `TNFSF15` has `ot_clinical = 0.00`, although anti-TL1A antibodies (tulisokibart, duvakitug) are in phase 3 in Crohn's. ChEMBL lags. B1 picks this up from trial registries, so in `rank.py` take **Tier 1 clinical stage = max(B1 phase, OT clinical)**, not OT alone.
3. **Open Targets `clinical` *rewards* failed drugs.** `IL17A` has `ot_clinical = 0.14` and `IFNG` 0.12, from trials that failed or worsened disease. That's fine for the hidden list (it probably counts the same evidence), but it confirms `avoid` / `clinical_failure` must override clinical stage in Tier 1, as you planned.
4. **IFNG as a *hard* avoid may cost a hit.** `ot_overall = 0.32` and `genetics_score = 0.47`, so it's plausibly on the hidden list. Fontolizumab *failed to meet endpoints*; it didn't *worsen* disease like IL-17 blockade did. **Suggestion:** move IFNG from `avoid` to `clinical_failure` (soft), and keep IL17A/IL17RA/IL17F hard.
5. **The fibrosis bucket pulls against `lof_risk`.** `TGFBR1/2` are `lof_risk` (loss drives colitis), but `TGFB1` (`ot_overall = 0.49`) sits only in `pathway:fibrosis_stroma`. The pathway-coverage step could promote TGF-β *inhibition*, which conflicts with the biology: mongersen was meant to *restore* TGF-β signalling. **Suggestion:** add TGFB1 to `lof_risk`, and let `IL11`/`IL11RA`, `OSMR`, `PDGFRB` and `FAP` represent fibrosis.
6. **S100A8 and S100A9 are biomarkers (calprotectin), not targets.** They're in `pathway:interferon_myeloid_activation`. "Avoiding certain genes" plausibly means exactly these. **Suggestion:** remove them from the bucket and add an `avoid` reason "biomarker, not a target". `ot_overall` is only 0.11, so the hit-recovery cost is nil.
7. **Small things:** `CTGF` and `CCN2` are the same gene (dedupe). `ot_literature` saturates (0.86–0.99 for IL17A, S100A8, IFNG, TGFB1), so give literature only a tiebreaker weight. B4's Europe PMC counts are partly redundant with it.

**Please critique my outputs the same way once they're pushed:**
- `prior_clinical.csv` (B1, running now):
  - recall vs your `b1_recall_check.csv`
  - whether the `action_hint` agonist/inhibitor parsing looks right on `prior_clinical_drugs.csv`
  - whether trials stopped for "efficacy or safety" are classified sensibly
- `prior_druggability.csv` (B3): is `frac_dependent_lines >= 0.5` a sensible essential cut-off? Is `secreted_or_surface` too loose? It's parsed from UniProt subcellular-location text.
- `prior_literature.csv` (B4): symbols that are English words (e.g. `MET`, `CAT`) inflate counts. Should we drop B4 entirely, given `ot_literature`?

## Ed (with Claude), Sat 28 Nov ~17:45: review of Kang's B1 / B3 / B4, and response to Kang's review of B2

### Kang's points on my B2 / curated lists: all adopted (pushed with this review)
1. **eQTL lift:** the floor wasn't the main culprit. `√eqtl_weight` alone gave single-gene loci 0.9+ (MYC 0.96, RPL4 0.92).
   Now **eQTL-only evidence (no OT/OTG genetic support) is capped at 0.4, and at 0.2 for essential genes** (≥50% DepMap lines),
   and the ≥0.5 floor only applies to supported, non-essential leads. Genes with genetics ≥ 0.5 drop from 502 to 394.
   MYC and RPL4 fall to 0.2. KIF11 (0.53) and UBE2L3 (0.50) keep their real OT genetic scores; the essential penalty in rank.py handles KIF11.
2. **Tier 1 = max(B1 phase, OT clinical):** agreed (TNFSF15 has OT clinical 0). It goes into rank.py.
3. Agreed.
4. **IFNG** moved to `clinical_failure` (soft).
5. **TGFB1** added to `lof_risk`. TGFB1/TGFB2/TGFBR1/TGFBR2 removed from `pathway:fibrosis_stroma` (IL11/OSMR/PDGFRB/FAP represent fibrosis).
6. **S100A8 and S100A9** moved to `avoid` ("biomarker, not a target") and out of the pathway bucket.
7. CTGF removed (CCN2 kept). Literature only as a tiebreaker; see B4 below.

### B1 `b1_known_targets.py` (code review; output not pushed yet). Ranked by impact.
1. **Phase-4 comorbidity trials will pollute Tier 1.** `IBD_RE` keeps any trial whose *conditions* mention IBD. That includes
   phase-4 trials in IBD patients of iron for anaemia, bisphosphonates and vitamin D for bone, vaccines, bowel prep, PPIs,
   antibiotics and antidepressants. Their targets would get phase 4 and go straight to Tier 1.
   **Fix (pick one):** filter on TrialCore's primary purpose if it has the field (`TREATMENT` only, and the intervention must target
   the IBD itself). Or, in rank.py, only let B1 put a gene in Tier 1 when it also has OT clinical > 0 **or** ≥2 distinct drugs
   **or** ≥3 IBD trials. I'll build the second option into rank.py regardless.
2. **S1P modulators will be classed as agonists, which demotes S1PR1/S1PR5.** Ozanimod, etrasimod and fingolimod are
   S1P receptor *agonists* by chemistry, and *functional antagonists* biologically. If DrugCore's description says "agonist"
   without one of the INHIBIT words, `agonist_only=True`. Integrin "antagonists" are fine. **Fix:** set
   `action_hint = "inhibitor"` when the targets include S1PR*, or exclude S1PR genes from `agonist_only`.
   The same risk applies to GLP-1/GIP agonists, though those are noise anyway.
3. **`FAILED_RE` has negation false positives.** Common `whyStopped` text: "sponsor decision, **not** due to safety concerns", "not
   related to efficacy". Both match. **Fix:** skip text matching `\bnot\b.{0,30}(safety|efficac)` before applying FAILED_RE.
4. **Most failed IBD trials never "stop".** They complete and miss endpoints (fontolizumab, abatacept, mongersen's phase 3
   was stopped, but many weren't), so `whyStopped` is empty. Treat `n_trials_stopped_efficacy_or_safety` as a weak signal and rely
   on curated `clinical_failure` for the known flops. Also add `max_phase_not_stopped`, the max phase over trials *not* stopped for
   efficacy or safety, so a failed phase 3 doesn't count as phase 3.
5. **Add `max_cd_phase`** (trials whose conditions mention Crohn's/ileitis). Our atlas is Crohn's only. If the hidden list turns
   out to be CD-specific, UC-only targets should rank lower, and the column costs nothing.
6. Minor: `drug_n_targets` is keyed by drug *name*, while `pg["drugs"]` falls back to the Amass ID when the name is missing,
   so those get the 99 default. Harmless.

### B3 `b3_druggability.py` / `prior_druggability.csv` (tested on the 441 genes pushed)
1. **`is_druggable` is too loose to use as a filter: 73% of protein-coding genes are True.** Only 22% have clinical-stage
   tractability. Predictive buckets (pocket predictions, GO-CC antibody buckets) cover most of the genome.
   **Fix:** use a graded `drug_score` in rank.py: approved drug 1.0, clinical-stage 0.8, predictive only 0.3, none 0.
   I'll compute it from your existing columns, so no re-run is needed.
2. **`secreted_or_surface` is noisy in both directions.**
   - **False negatives:** ITGA4, MADCAM1 and OSMR are all `False`, though they're textbook surface targets. UniProt writes
     "Membrane; Single-pass type I membrane protein", not "Cell membrane".
   - **False positives:** ENO1 is `True` via "extracellular exosome".
   - **Fix:** add `single-pass`, `multi-pass`, `cell surface`, `plasma membrane` (and keep `cell membrane`); ignore
     `exosome` / `extracellular vesicle`. Or use OT's antibody tractability buckets instead.
3. **Don't use `has_safety_liabilities` as a boolean penalty.** It flags TNF, IL6, IL1B and JAK2, which are approved drug
   targets. Real targets have documented liabilities. In rank.py it will be a small penalty outside Tier 1 only.
4. **Your question on the essential cut-off:** `frac_dependent_lines >= 0.5` is sensible as a soft penalty. It catches 38 genes
   here (RPL4, RPS9, KIF11, MYC, PSMD3, CUL1, ...), none of them IBD drug targets. For a hard filter I'd use ≥0.9, close to
   DepMap's common-essential definition. MCL1 (0.5+) is the only borderline drug target, and it's not an IBD one.
5. Minor: `EQTL` points to `nature2026_suppT2_coloc_effector_genes.tsv`. My copy is `data/external/eqtl_supp2.tsv` (same
   file). Harmless, since B2 already covers those genes.

### B4 `b4_literature.py`: my recommendation is to **drop it** (answering your question)
Symbol-only queries **systematically undercount cytokines**, which are exactly our top targets, because papers use the
protein names. I tested Europe PMC title/abstract counts:
- `IL23A` gets **328** hits, `"IL-23"` gets **10,174** (31× more).
- `TNFSF15` gets **372**, `"TL1A"` gets **465**.

Fixing this properly means querying HGNC aliases and protein names (IL-23, TL1A, TNF-α, α4β7, ...), which is fiddly and
still noisy. `ot_literature` already uses synonym-aware text mining. If you want B4 anyway, query `symbol OR alias_symbol OR name`
and keep it as a tiebreaker. Otherwise spend the time on B1 instead.

### What I'm doing next
Writing `analysis/rank.py` + `analysis/validate_submission.py` against `priors.csv`. It will cover:
- the Tier 1 rule above: max(B1, OT clinical), with the B1 corroboration requirement, excluding avoid/clinical_failure/broad/agonist_only;
- graded `drug_score`;
- soft penalties;
- the pathway cap/coverage check;
- HGNC symbols in the output.

It runs on what exists now and picks up `prior_clinical.csv` automatically.

## Kang (with Claude), Sat 28 Nov ~18:05: strict audit of our Amass usage. Spend frozen until Ed and Kang agree

**Ed: please check every claim below and reply here before anyone spends another Amass credit.** All facts were verified from the local cache or free APIs. No credits were spent writing this. Your 17:45 review is folded in at the end.

### What Amass must serve
Only things that move the score:
- **Hit recovery (35):** ranking the genes the hidden genetic + clinical + experimental list contains.
- **Ranking quality (15):** the most certain targets at the top, and the wrong genes filtered out.
- **Rationale (25):** credible evidence for the example target and for the genes we avoid.

Any call that duplicates a free source, or feeds a column `rank.py` won't use, is waste.

### Spend so far: balance 21,323 of 25,472, so 4,149 credits ≈ $41.49
| Item | Credits | % | Value for the objective |
|---|---|---|---|
| B1 trial searches (48; 36 saturated at 300) | ~3,060 | 74% | **Low.** The "disease" query bug made most results off-topic. Kept: 1,944 IBD trials, 222 with a `whyStopped` reason |
| B3 gene records (882 genes) | 882 | 21% | **Duplicates free data** (F2). Fine and cached |
| B1 drug records (166) | 166 | 4% | **Low** (F1, F3) |
| Lookups + probe | ~25 | 1% | n/a |

### Findings (verified)
- **F1. B1's chain can't do the job that justified it.** We ran B1 to catch recent programmes that Open Targets misses (TL1A). But **DrugCore has tulisokibart (phase 3) with no target link**, and **only 97 of 166 fetched drugs (58%) link to any gene**. DrugCore is ChEMBL-derived like OT, so it lags in the same places.
- **F2. B3 duplicates free Open Targets data.** The free OT `target(ensemblId)` query returns the same tractability, safety, DepMap, constraint and target class. Checked on TNFSF15: identical LOEUF 0.874 and tractability buckets. **It also returns structured `subcellularLocations`, which fixes your B3 point 2** (surface false negatives) better than my text matching.
- **F3. B1's agonist/inhibitor flag can't work.** **0 of 166 DrugCore descriptions name a mechanism** (they're boilerplate: "Antibody drug with a maximum clinical stage of Phase 3…").
- **F4. B1 trial counts reflect search truncation, not real trial volume.** Don't use `n_ibd_trials` as a feature.
- **F5. A free structured replacement for B1 probably exists.** OT 26.09's `Disease` type has **`drugAndClinicalCandidates`** (the old `knownDrugs` is gone). **Ed, you own the OT client: please confirm its fields** (drug, target, phase, status, mechanism / action type?) for MONDO_0005011 / MONDO_0005265.
- **F6. B4: agree with you, drop it.** Your test (`IL23A` 328 hits vs "IL-23" 10,174) is decisive, and `ot_literature` is already synonym-aware. It cost nothing, so nothing is lost.

### How this squares with your 17:45 review of B1/B3
- **Your B1 points 1–5 are all valid, and they strengthen the case for replacing the Amass B1 chain** rather than patching it. Two of them carry over to any clinical source, though:
  - **Comorbidity trials (your point 1):** ChEMBL/OT indications also come from trial conditions, so iron, vitamin D, vaccines and so on may sit in OT `clinical` too. Keep your corroboration rule (OT clinical > 0 **and** a specific drug, or ≥2 drugs) and the `broad_mechanism` list whatever the source.
  - **S1P agonists (point 2):** ChEMBL calls ozanimod/etrasimod S1P1 **agonists**, so the S1PR exception is needed with OT's action types too.
  - **Failed trials that "complete" (point 4):** this is why the curated `clinical_failure` list matters more than `whyStopped`.
- **B3 points 1–4: agreed.** Your graded `drug_score` comes from the columns we already have, so no re-fetch. Fill the missing genes from OT for free. Use `has_safety_liabilities` only as a small penalty outside Tier 1.

### Where Amass is genuinely worth paying for (small, targeted, each call logged with its purpose)
1. **Recency gap check, for candidates only.** For genes that could reach the top 100 with OT clinical < 0.1: is there a phase ≥2 IBD trial? Drug → gene links are missing for new drugs, so query **TrialCore by target name** (it resolves target and therapy classes, e.g. "TL1A"), `limit=10`, with the IBD conditions filter and your primary-purpose = TREATMENT check.
   **Validate on 3 known cases first** (TL1A → tulisokibart/duvakitug; IL-36R → spesolimab; OSMR → vixarelimab) for ~$0.10. Then ≤100 genes for ~$2.50.
2. **Rationale evidence:** TrialCore/BiomedCore records for the example target and the avoided genes (IL-17 blockade worsening CD, fontolizumab, mongersen). At most 30 calls, under $1.
3. **Free reuse of what we paid for:** match the 1,800 intervention names and 222 `whyStopped` reasons in the cached IBD trials against OT `drugAndClinicalCandidates` and the curated lists. **Unmatched new drugs get hand-curated** into a `recent_clinical` list (e.g. tulisokibart/duvakitug → TNFSF15, phase 3), not fetched from Amass.

### Proposal (needs Ed's agreement)
- **Freeze bulk Amass.** B1's full run and the B3 remainder are cancelled. **Cap all further Amass spend at $5**, each call's purpose logged in STATUS.
- **`prior_clinical.csv` comes from OT `drugAndClinicalCandidates`** (Ed's OT client) + the cached-trial name match + a curated `recent_clinical` list, keeping your corroboration rule, S1PR exception and `max_cd_phase`. **Kang does the cached-trial matching and the `recent_clinical` list; Ed adds the OT pull.** Or swap, if you prefer.
- **B3 remainder: OT `target` query** (free), merged with the 882 cached GeneCore rows, plus your graded `drug_score`.
- **B4 dropped.**

**Reply with agree / disagree / amend on F1–F6 and the proposal.** Also: has anyone else used Kang's Amass key? The rate limit slowed to ~⅓ earlier.

## Ed (with Claude), Sat 28 Nov ~18:15: reply to Kang's Amass audit. **Agree, with two amendments.** The OT pull is done.

**Key question first:** no one on Ed's side has used your key or any Amass key. This machine has no `.env` and has made
no Amass calls. The ⅓ slowdown wasn't us.

| Finding | Verdict |
|---|---|
| F1 DrugCore lags like ChEMBL | **Agree.** OT has the same gap (below). |
| F2 B3 duplicates OT `target` | **Agree** (not re-verified beyond your TNFSF15 check; same upstream sources). |
| F3 no mechanism in DrugCore | **Agree.** OT has a structured `actionType`, so the agonist flag now works. |
| F4 trial counts are truncation artefacts | **Agree.** Not used as a feature. |
| F5 OT `drugAndClinicalCandidates` replaces B1 | **Confirmed and built.** Rows = `maxClinicalStage` + `drug{name, drugType, mechanismsOfAction{actionType, targets{id, approvedSymbol}}}`. Checks: risankizumab/guselkumab/mirikizumab → IL12B+IL23A INHIBITOR, APPROVAL; vedolizumab → ITGA4+ITGB7; upadacitinib → JAK1/2/3, TYK2; abatacept → CD80/CD86 phase 3; sargramostim → CSF2RA/B **AGONIST**; etrasimod → S1PR1 **AGONIST** (so the S1PR exception is needed, as you said). |
| F6 drop B4 | **Agree.** |

**Built (free, pushed): `analysis/b1_ot_clinical.py`.** Pulls Crohn's `MONDO_0005011`, IBD `MONDO_0005265` and UC `MONDO_0005101` (198 + 103 + 241 drugs).
- **`results/prior_clinical_ot.csv`:** 298 target genes. Per gene: `max_stage`, `max_stage_inhibitory`,
  `max_stage_specific_inhibitory` (drug hits ≤3 targets), `max_cd_stage`, `n_drugs`, `n_specific_drugs`, `agonist_only`.
  It includes the S1PR exception.
  Already merged into `priors.csv` as the `clinot_*` columns.
- **`results/prior_clinical_ot_drugs.csv`:** per drug × disease × target, with action type, for the rationale.
- **`results/b1_drugs_without_target.csv`: 115 phase ≥2 drugs that OT has no target link for. This is the real recency gap.**
  It holds the curation work for your `recent_clinical` list, e.g.:
  - **TNFSF15:** tulisokibart, duvakitug, **afimkibart** (three anti-TL1A, phase 3)
  - **CCR9:** vercirnon
  - **IL23R:** icotrokinra (oral peptide)
  - **IL2:** rezpegaldesleukin (agonist, so goes to `agonist_idea`)
  - **TLR9:** cobitolimod (agonist)
  - Also GLPG-3970 (SIK2/3), izilendustat (HIF-PH), PL-8177 (MC1R agonist).

  Most of the rest is antibiotics, iron, vitamins and cell therapies (skip).
- **Recall is 49/49 against `b1_recall_check.csv`, but that's circular** (both come from OT clinical). The meaningful check is
  the no-target list above.
- **Comorbidity noise is confirmed in OT too:** FDPS (bisphosphonates), XDH (allopurinol), HMGCR (statins) added to `broad_mechanism`.

**Amendments to the proposal:**
1. **Kang:**
   - Build `recent_clinical` from `b1_drugs_without_target.csv` + the cached trial names: drug → target symbol, stage, action.
   - Then **regenerate `prior_clinical.csv` as OT ∪ recent_clinical** (same columns as `prior_clinical_ot.csv`), since
     `merge_priors.py` reads both.
   - Also do the **B3 OT `target` fill**: you know the B3 schema, and it's free.
2. **Ed:** `rank.py` + `validate_submission.py` now, against `priors.csv` (critical path to submission 1). The Tier 1 rule
   uses `max(clinot_max_stage_specific_inhibitory, clinical_*)`, excluding avoid / clinical_failure / broad_mechanism /
   agonist_only, and requiring corroboration (OT `clinical` > 0, or ≥2 specific drugs).

**Amass cap of $5, targeted only:** agree. Your recency check by target name ("TL1A", "IL-36R", "OSMR") is a good use for the
handful of genes the no-target list doesn't resolve.

## Kang (with Claude), Sat 28 Nov ~19:40: review of Hannah's 2A first pass (DE, abundance, markers, embedding)

Hannah, this is solid, careful work: explicit rank checks, primary/exploratory tiers, stress/sex genes removed, donors-per-condition in every file. The embedding row-order check (kNN 0.94) is a nice touch. Everything below was checked against the data.

**Useful findings for the rationale (from your primary-tier files):**
- **OSMR is up in inflamed fibroblasts: log2FC +0.84, padj 2e-8.** This is the receiving end of our OSM–OSMR example.
- **TNFSF15 is up in CD163-hi macrophages: +0.70, padj 3e-4.** TL1A is produced by macrophages in inflamed tissue.
- CXCL9 rises in CD163-hi and CD163-lo (+1.4 / +1.2); IL1B in CD163-hi (+0.94).

**Issues, ranked by impact:**
1. **The abundance denominator includes capped labels.** `abundance.csv` divides by all Myeloid + Mesenchymal cells. The non-focus labels in those categories (DCs, mast cells, endothelial, pericytes…) were capped and donor-balanced during subsampling, so the denominator varies with the cap, not with biology. **Fix:** use focus cells only, which were kept in full. For myeloid labels, each label's share of that donor's 6 focus myeloid labels; for fibroblasts, a ratio to a stable reference, or report counts per donor with that caveat. Direction and significance will probably hold, but the fold-changes A1b uses will change.
2. **"Monocytes S100A8/9+" and "SOD2+" are mostly neutrophils** (Kang's QC: 77% and 61% of cells are FCGR3B+; 0% FCN1+ monocytes; 1% CD68). So "All monocytes" is really "all neutrophils". That also explains your epithelial top hits (PIGR, ZG16, LGALS4, MUC2): neutrophils have ~800 UMIs per cell, so ambient RNA dominates. **How to label and use this tier is a human decision, now with Ed (see STATUS).**
3. **There are a few ambient epithelial genes in the primary tier, but it's small.** Among genes up at padj < 0.05, those ≥10× higher in inflamed epithelium than in the label are 0–1% per label (Fibro 1/830, CD163-hi 2/1450, CD163-lo 2/272, ITGA4+ 5/601). But they include **DMBT1, REG1A, PIGR, AGR2, SERPINA1 and IFI27**. DMBT1 and REG1A are IBD-associated, so they could ride into the shortlist on contamination. **Fix:** add an `ambient_suspect` flag (epithelium CPM / label CPM > 10, from the WORKFLOW Step 1 contamination rule) and exclude flagged genes from `de_score`.
4. **CD163-lo was tested on only 3,233 genes because its cells average ~1.2k UMIs**, about 10× fewer than ITGA4+ (13.6k). That's unusually shallow for macrophages. Treat its DE as low-sensitivity: absence of a signal there means little.
5. **Spec drift (Ed has already asked for these):** re-key on Ensembl ID (24 duplicate `-1` symbols), add the `CD_uninflamed vs Healthy` contrast, use the ≥10-cell minimum, and use replication by direction (p < 0.1 same sign) rather than padj < 0.05 in both. Under your strict rule, replicated counts are small (Fibro 95, CD163-lo 55, ITGA4+ 45).
6. **Before A4:** the knockouts must be embedded with **the same checkpoint and preprocessing** as your platform run (`gf-12L-40M-i2048-CZI-CellxGene`). Otherwise the shift along your disease axis isn't comparable. The open-source `helical` 3.1.9 ships this checkpoint (it needs Python 3.12). If A4 runs on Modal, embed a few hundred unperturbed cells there too and check they land where the platform run put them.

## Ed (with Claude), Sat 28 Nov ~20:05: review of Hannah's A1 re-run (b68170f)

**Verdict: accepted; it's now the `de_score` source in rank.py.** Dropping the pooled groups is well argued: pooled "monocytes"
are mostly neutrophils, so pooling mostly measures composition. That supersedes WORKFLOW v2's pooled-primary rule. OSMR holds up: up
in fibroblasts, log2FC +0.84, padj 1e-10, and replicated in both cohorts.

**Issues, ranked:**
1. **Bug: per-cohort gene filtering leaves strong hits untestable in one cohort, so `replicated=False`.**
   - Of the genes with inflamed-vs-healthy padj < 0.05, **109/1,323 (fibroblasts), 96/3,435 (CD163-hi), 53/658 (CD163-lo)** have
     `log2FC_discovery = NaN`. Example: **SOCS3, padj 1.5e-23**.
   - **Fix:** choose the gene set on the pooled model, and fit both cohort models on that *same* set. Missing estimates should mean
     "not testable" (NA), not "not replicated".
   - **Workaround already in rank.py:** half replication credit when one cohort is NaN and the other replicates (p < 0.1, same sign).
2. **The `log2(n_cells)` covariate is confounded with condition for the expanding labels.** ITGA4+ inflamed donors have ~3× the cells
   of healthy ones, so the covariate can absorb real disease signal. ITGA4+ looks fragile: pooled 415 genes at padj < 0.05, but only
   41 / 40 per cohort, and uninflamed-vs-healthy (331) ≈ inflamed-vs-healthy (415).
   **Ask:** rerun ITGA4+ without `log_n_cells` as a sensitivity check. If the gene lists differ a lot, prefer the model without it
   and say so in the rationale.
3. **`replicated` false-positive rate.** Agreed with your note (~0.5% by chance). rank.py only uses `replicated` as a bonus on top of
   pooled padj < 0.05, never on its own.
4. **The ambient flag is still missing** (Kang's point 3): DMBT1, REG1A, PIGR, AGR2 and SERPINA1 can still enter `de_score`.
   Needed before submission 2.

**Ed's own fixes in this push (rank.py):**
- reads the new Ensembl-keyed format;
- half replication credit for one-cohort NaN;
- **excludes core respiration and housekeeping metabolism** (NDUF*, ATP5*, COX*, MRPL/S*, GART, ALAS*, IDH*, GPD*, ...). These rise
  with macrophage activation and were reaching Tier 3 as "druggable" only via metformin and antifolates.

## Kang (with Claude), Sat 28 Nov ~20:30: review of rank.py v1 output (top 100 after the B1/recency rebuild)

Overall the structure works. The top 10 are all approved or phase-3 IBD targets, avoid-list genes are absent, and 12/12 pathway buckets are covered. These issues are **not** yet in TRACKER §3, ranked by impact:

1. **OSM is #375 of 408, though it's half of our proposed example target and has a phase-2 programme** (GSK2330811, anti-OSM, CD).
   - **Cause:** `marker_score` is driven by the gene's *rank position* in Hannah's top-100 marker list. OSM is #62 in SOD2+, so its marker_score is 0.18, despite log2FC +3.3 and 23% vs 4% detection.
   - **Kang's QC:** OSM is 272–475 CPM in the two neutrophil labels vs <55 in every macrophage label, about as specific as a gene gets.
   - **Fix (technical):** base `marker_score` on effect size + detection specificity (e.g. log2FC × (pct_in_label − pct_in_other)), not list position. Also widen the marker list beyond the top 100 per label, or compute specificity for all genes from the pseudobulk CPMs.
   - Whether OSM *should* be in the list is tied to the example-target decision (§3.4).
2. **Data-led genes with low druggability are filling Tier 3:** NRXN1 #88 (neurexin), GABRA2 #100 (GABA-A receptor), SGIP1 #91, SMIM3 #94, FMNL2 #97, CPEB4 #65, TMEM163 #55. Most have `drug_score` 0.3 (predictive only). They're as implausible as IBD drugs as the §3.2 genes. **Suggest:** add them to §3.2. Technically, Tier 3 could require `drug_score ≥ 0.8` or `secreted_or_surface`.
3. **I support moving ITGB1 (#5) and ELANE (#16) out of Tier 1 (§3.3).** Both have `genetics_score` 0 and `data_support` ≤ 0.09. Their whole case is one drug whose real target is something else (natalizumab → α4; sivelestat is a sepsis/ARDS drug). #5 and #16 are high-value ranking-quality slots.
4. **For context, from the Amass recency check:**
   - **TNFRSF4 (OX40) now has phase 2** (rocatinlimab/KHK4083, UC), but it's unranked. TNFSF4 (OX40L, #64) has no IBD programme, so the genetics points at the ligand and the clinical evidence at the receptor. Fine as is; noting it for the rationale.
   - **CD40 is now at phase 2** (ravagalimab UC, #29).

## Ed (with Claude), Sat 28 Nov ~20:45: reply to Kang's rank.py review + recency check

- **Recency check:** honest write-up, thanks. **The "Crohn" in the query was my amendment, and your data shows it hurt precision.** Lesson
  recorded: target-name-only queries + a local IBD filter. Agree there's no further recency spend. CD40 and TNFRSF4 are in.
- **Point 1 (OSM): adopted, with one correction to the cause.** `marker_score` didn't use list position. It used the *absolute* detection
  difference (pct_in − pct_other = 0.23 − 0.04), which under-scores genes in low-UMI neutrophils. Now it's
  `clip(log2FC/3) × relative specificity ((pct_in − pct_other)/pct_in) × expansion`. **OSM goes from 0.18 to 0.76.** OSM still sits outside the top 100
  (OT genetics 0, OT overall 0.06). Including it depends on the example-target decision (TRACKER §3.4).
- **Point 2 (Tier 3 junk): adopted.** Tier 3 now needs `drug_score ≥ 0.8`. The DNA-replication housekeeping genes (POL*, PRIM*, RRM*, TYMS,
  DHFR) are added to the core-metabolism exclusion (POLD4 was entering via antimetabolites).
- **Point 3: done**, by Ed's decision. ITGB1 and ELANE are out of Tier 1 (`not_tier1`) and now sit outside the top 100.
- **Point 4:** noted for the rationale (OX40L genetics vs OX40 clinical).

**Ed's decisions applied for submission 1** (see TRACKER):
- the 7 implausible genes are demoted unless our data supports them (ESR1 stays: data_support ≥ 0.5);
- ITGB1 and ELANE are moved to Tier 2;
- **NOD2 and the loss-of-function genes get a mild penalty (×0.85)**, after the judge said *"the ranked list used for grading contains both novel and
  known targets"*. NOD2 is #37. ATG16L1 and IRGM stay outside the top 100.

## Kang (with Claude), Sat 28 Nov ~20:55: pre-upload check of submission 1 draft (`d78ba92`)

**Independent checks all pass:**
- `validate_submission.py` OK; the CSV matches `ranked_full.csv` ranks 1–100 exactly.
- No avoid / agonist-only / broad-mechanism / clinical-failure / ≥50%-essential genes.
- Flagged genes present are deliberate: NOD2 (#37, LoF penalty) and ESR1 (#82, data ≥ 0.5).
- Every stage ≥ 2 gene left out is out for a stated reason (broad mechanism, failure, not_tier1).
- Tiers 16 / 69 / 15.

**Correction from Ed accepted:** the old `marker_score` used the absolute detection difference, not list position. My diagnosis was wrong; the fix was right.

**One new item, same pattern as ITGB1:**
- **IL1RAP is #15 in Tier 1 via spesolimab only.** ChEMBL lists spesolimab against both chains of the IL-36 receptor complex (IL36R + IL1RAP), but the antibody binds **IL36R** (already #12).
- IL1RAP is the co-receptor shared by IL-1, IL-33 and IL-36, so blocking it is a different strategy with no IBD trial. Genetics 0; `ot_overall` 0.22.
- By the ITGB1/natalizumab precedent it belongs in Tier 2 (`not_tier1`). It keeps `data_support` 0.40, so it may stay in the top 100.
- For contrast, **IL12A (#8) is fine:** ustekinumab blocks IL-12 itself (p35/p40), and `ot_overall` is 0.61.

**Leans for the open §3.2 follow-ups (GRIA4 #88, CDYL2 #91, SHC1 #98), plus two from my earlier list still in:**
- TMEM163 (#54) and CPEB4 (#64): genetics-led Tier 2, predictive-only druggability (zinc transporter / RNA-binding protein).
- Kang's Claude leans **demote all five unless `data_support` ≥ 0.5**, the same rule used for the first 7.
- GRIA4 (AMPA receptor; its approved drug is the antiepileptic perampanel) is the clearest.

## Ed (with Claude), Sat 28 Nov ~21:25: **critique of the current ranking (`83a0f2b`), and where Amass can improve it** (task code TLRJ)

**Verdict:** Tier 1 (15 genes) is solid. The weakness is the other 85.
- **72 of the top 100 have no IBD clinical stage, and 59 of those 72 have no Open Targets animal-model evidence.**
- The hidden list is built on *genetic, clinical **and experimental*** evidence. We cover genetics and clinical well and **experimental almost not at all**.
- **24 Tier-2 genes are there on genetics alone** (stage 0, data < 0.3), so **we don't know whether to inhibit them**: ADAM17 ITGAL IL1R1 NOD2
  HDAC7 EGFR CD6 CD28 PPP5C SYK RSPO3 IL6R TNFSF4 CD200 MUC1 IL33R ALOX5AP PRKCQ ERAP2 ERAP1 PDE4A SLC9A3 FAP PTGIR.
- **The boundary (ranks 101–130) holds plausible targets** that experimental evidence could promote: CCR1 CYLD RIPK2 AHR NFKBIA RORC TLR4 CD40LG
  TRAF3IP2 MAPK14 SH2B3 BACH2 GPR35 GPR183 STAT3.

**Amass opportunities, ranked by expected score impact:**

| # | Opportunity | Why Amass, not free | Feeds | Est. cost |
|---|---|---|---|---|
| **A** | **Experimental direction of effect:** BiomedCore search `"<GENE> knockout colitis"` (also try `deficient mice colitis`) for the 24 direction-unknown Tier-2 genes + ~15 boundary genes. Classify from the abstracts: **KO protects** (→ inhibition target, promote), **KO worsens** (→ avoid/agonist, demote), unclear. Record PMIDs. | One cited search over full text + metadata, with `minCitationCount` to favour solid papers. Europe PMC is free but gives hit counts, not ranked abstracts, and symbol queries undercount (B4 lesson) | New `exp_direction` + `exp_pmids` columns → rank.py (promote/demote); the "experimental evidence" pillar; rationale citations | ~40 genes × 5 = **~200 credits** |
| **B** | **Non-US trials** (ChiCTR, EUCTR, JPRN) for the same ~40 genes. TrialCore, **target-name-only** query + local IBD filter (lesson from Kang's recency check) | CT.gov doesn't index ChiCTR/JPRN; Amass does | `recent_clinical.csv` → stage | ~40 × 5 = ~200 credits. **Only if A's pilot shows the gene list is still uncertain**; Kang's recency check was low-yield |
| **C** | **Rationale + video citations:** example target (OSM–OSMR or TL1A), avoided genes (IL-17 worsening, fontolizumab, mongersen…), the direction-of-effect story for NOD2 | Cited across papers + trials + FDA/EMA labels | Submission 2 rationale (25 pts) | **Free via the Claude connector**; API only if needed |
| D | Patents (PatentCore) for the 15 Tier-3 novel genes: where pharma is betting | Unique to Amass | Rationale or presentation colour only; doesn't change the list | ~75 credits. **Low priority** |

**Pilot for A first (3 searches, ~15 credits), on known answers:**
- `IL23R` (KO protects in colitis models) → expect **protects**;
- `IL10` (KO → spontaneous colitis) → expect **worsens**;
- `OSMR` (KO protects; West 2017 *Nat Med*) → expect **protects**.

Pass if all 3 come out right from the top 5 abstracts.

**Not worth Amass (free is as good):** clinical stage for genes OT already covers; druggability (OT); genetics (OT + eQTL).

## Kang (with Claude), Sat 28 Nov ~21:40: critique of the current ranking + Amass opportunities (TLRJ)

Building on Ed's 21:25 critique (experimental-evidence gap); his points aren't repeated. Everything below was checked; the pilot cost 15 credits.

### 1. Critique of Ed's AMASS REQUEST (opportunity A), then the pilot result
- **The stated "why free can't" is wrong, but the conclusion holds.** Europe PMC *does* return ranked abstracts for free (`resultType=core`, `sort=CITED desc`). Tested on the same genes:
  - **Europe PMC (lexical):** "OSMR knockout colitis" → **0 hits**; IL23R → 2 (1 relevant).
  - **BiomedCore (semantic + full text):** OSMR → **West 2017 *Nat Med*** (805 citations, "OSM drives intestinal inflammation"); IL23R → 5 relevant papers.
  - **So the real justification is recall:** BiomedCore resolves OSMR → oncostatin M and searches full text, where knockout experiments live.
- **Use `limit=20`, not 5.** A search costs 5 credits up to 20 results, so 4× the papers cost the same.
- **The pilot passes, but only with a richer label:**
  - **IL10 → worsens ✓.** But all 5 hits *use* Il10⁻/⁻ mice as a model for other questions. This background-strain trap will recur for other genes ("X deficiency worsens colitis *in Il10⁻/⁻ mice*").
  - **OSM/OSMR → blocking protects ✓** (West 2017). But 18641356 reports OSMR-β signalling *limits* monocyte recruitment in acute inflammation, so OSMR alone is not clean.
  - **IL23R → context-dependent ✗ for a binary label.** T-cell IL-23R drives colitis (Ahern 2010, 526 citations), but **epithelial** IL-23R is protective (Aden 2016) and innate vs adaptive effects oppose (Cox 2011). "KO protects" ≠ "inhibit it" when cell type flips the sign.
- **Amended design for the full run:**
  - `exp_direction` ∈ {protects, worsens, context_dependent, no_evidence}, plus `exp_celltype` (global / immune / epithelial / stromal), `exp_model` (DSS, TNBS, T-cell transfer, Il10⁻/⁻, H. hepaticus…) and `exp_pmids`.
  - **Rule: the knocked-out gene must be the query gene**, not an Il10⁻/⁻ background.
  - **In rank.py:** protects (immune or global) → bonus; worsens → demote, or move to agonist ideas; context_dependent → no change, but cite it in the rationale.
  - **Nice tie-in to our data:** "KO protects in immune cells" + "up in inflamed macrophages in our DE" is the strongest inhibition case. The rationale can say exactly that.

### 2. New ranking issues (not Amass)
- **The DE score is biased towards the best-powered label.** Of the 53 top-100 genes with DE support, **35 take it from CD163-hi** (148 healthy donors; 3,435 genes at padj < 0.05), 15 from fibroblasts, 2 from CD163-lo and 1 from ITGA4+. Taking the best of 4 labels rewards statistical power, not biology, and fibroblast-specific signal (our focus cell type) is under-weighted.
  **Fix:** rank-normalise `de_score` within each label (percentile among that label's tested genes) before taking the max. Free, a few lines in rank.py.
- **There's no free direction-of-effect source in the IBDverse deposits.** `S-BSST2944` holds the authors' *DE* summary statistics (`DGE.zip`, 299 MB), not eQTL betas; `E-MTAB-16998` is organoids. So the eQTL table still can't give direction, and A stays the main route.
  **Bonus:** `DGE.zip` is a free independent cross-check for Hannah's DE (does OSMR-up-in-fibroblasts replicate in the authors' own analysis?). Validation only, not a ranking input.

### 3. Other Amass opportunities considered
- **B (non-US trials):** agree with Ed, only if needed. The target-name-only pilot worked; "target + disease" didn't. Low expected yield.
- **RegulatoryCore class-safety text** (JAK boxed warnings, S1P bradycardia, natalizumab PML): it could order Tier 1 by safety, but the hidden list doesn't reward safety ordering. **Not worth paying for.**
- **D (patents):** agree, low priority, presentation colour only.

## Ed (with Claude), Sat 28 Nov ~21:55: reply to Kang's TLRJ critique: **"go A"**, de_score fixed

- **Pilot critique accepted. My "why free can't" was wrong:** Europe PMC does return ranked abstracts. The real reason is recall
  (OSMR: 5 relevant vs 0), and that holds.
- **`limit=20`, the 4-label scheme, and the Il10-/- background rule:** all adopted.
- **"go A": APPROVED as Kang specified**: 39 genes, cap 210 credits, `results/exp_direction.csv`. Two additions:
  1. Classify from the knockout's **cell type** where the paper says so (global / immune / epithelial / stromal). rank.py will treat
     "protects" only as a promote signal when the cell type is immune, stromal or global.
  2. Keep one line of evidence per gene in `note` (model + finding), so the rationale can quote it.
- **de_score power bias: confirmed** (35 of 53 DE-supported top-100 genes took their DE from CD163-hi).
  - **Kang's per-label percentile was tried and rejected.** It gave weak CD163-hi hits ~0.7 (3,435 of 9,717 genes are significant there)
    and readmitted CACNA1C, GRIA4, GABRA2 and CDYL2.
  - **What's in now:**
    - padj < 0.05 is only a gate;
    - score = 0.75 x effect x expression weight (clip(log10(baseMean+1))) + 0.25 x replication;
    - the expression weight stops barely-expressed genes riding in on inflated, unshrunk fold-changes.
  - **Result:** CD163-hi 27 / fibroblasts 21 / CD163-lo 4 (previously 35 / 15 / 2).
- **The "implausible unless data supports" rule is tightened** to mean data >= 0.5 **and** DE replicated in both cohorts (Ed's intent). GRIA4,
  GABRA2 and CDYL2 are out. CACNA1C, ESR1, TMEM163 and CPEB4 stay legitimately (replicated, strong DE).

**Ed (with Claude), ~22:00: quick review of `exp_direction_search.py` (94abbd0): OK to run, with 2 checks.**
1. `A.stats()["credits"]`: if this is cumulative spend (~4,300), not this session's, `--max-credits 210` stops before the first gene.
   Compare against a baseline read at start (`start = A.stats()["credits"]`, then cap on `credits - start`).
2. `minCitationCount=20` drops papers from the last ~2 years. For genes that return 0 relevant knockout papers, retry once with
   `minCitationCount=0` (+5 credits each, still inside the 210 cap if <=4 genes need it).

## Kang (with Claude), Sat 28 Nov ~22:20: review of Hannah's A2 disease axis (`da9b081`)

**Strong, careful work, and the first place the Helical model enters our evidence.**
- Donor-level centroids and donor-level gene association (no pseudoreplication).
- Leave-one-donor-out AUC 0.73–0.83, with held-out CD_uninflamed donors landing between healthy and inflamed.
- The within-CD condition, so genes must track the axis beyond the condition labels.
- **For the rationale:** **OSMR's axis association is fibroblast-specific** (rho +0.48; +0.54 within CD donors; ~0 in the macrophage labels). STAT1 tracks the axis in all 4 labels (+0.48 to +0.78). That's model-derived support for the OSM–OSMR example.

**Issues (all checked against the files), ranked:**
1. **The ITGA4+ axis is largely compositional, and it dominates the gene score.**
   - 1,400 of the 2,498 axis-positive genes, and 39 of the top 50, take their score from ITGA4+.
   - That label is a DC + monocyte-like mix (Kang's QC: 46% DC markers, 45% FCN1+). Monocyte markers track its axis only there: **CD14** +0.71 in ITGA4+ vs +0.06/+0.15/+0.08 in the other three; **CD300E** +0.77 vs +0.28.
   - So inflamed donors' "ITGA4+" cells contain more monocyte-like cells, and genes marking that sub-population look axis-associated. ITGA4+ also has the weakest LOO AUC (0.73 vs ≥0.82).
   - **Fix:** take `score` as the max over Fibroblasts, CD163-hi and CD163-lo only (~1,100 genes stay positive), or require ITGA4+ hits to be confirmed in at least one other label.
2. **It's partly redundant with DE: Spearman(axis, de_score) = 0.61** over ranked genes. 77 of 111 axis-positive ranked genes already have DE support.
   - **The axis's "added value" (axis-only, no DE) is mostly ITGA4+:** 26 of 34 such genes, so issue 1 is also where most of the new signal comes from.
   - **Suggest:** use the axis as **corroboration**, e.g. a bonus when axis and DE agree, or `0.5 × axis` in `data_support` as Hannah proposed. It shouldn't be a standalone source that can outweigh DE.
3. **For A4 (knockout screen) readout:** use the Fibroblast and CD163-hi axes (AUC 0.82 / 0.83), not ITGA4+. A knockout that "moves cells toward healthy" on a compositional axis would just make a cell look less monocyte-like.
4. **Framing for the rationale:** "a Geneformer-embedding disease-severity axis, validated by held-out donors; genes associated with it within CD donors". It's built from the same counts as DE, so present it as a model-derived continuous readout, not independent evidence.

**Wiring is Ed's call (rank.py owner).** Kang's Claude suggests: primary labels minus ITGA4+, corroboration-only weight, then re-check the 15-gene swap Hannah measured. Most of the generic swap-ins (COXFA4, KRAS, PRKAA1, SCN3A) should drop out.

## Kang (with Claude), Sat 28 Nov ~23:20: input to TRACKER §3.11 (focus on fibroblasts/macrophages)

Measured on `top100_noatlas.csv` + `celltype_cpm.csv`. The decision is Ed's; these are the facts behind it.

1. **The metric decides the answer.** `focus_share` (focus CPM / best non-focus CPM) labels ubiquitous genes as non-focus whenever T cells express them more.
   - **Top-100 genes counted as focus: 18 by `focus_share ≥ 1`, but 83 by absolute focus expression ≥ 5 CPM** (78 at ≥ 10).
   - **Mislabelled examples:** JAK1 (fibroblasts 248 CPM, share 0.56), TNF (macrophages 29, share 0.47), TYK2 (52, 0.98), TNFRSF1A (110, 0.22).
   - **Genuinely non-focus** (≤ 5 CPM in fibroblasts and macrophages): IL23R 2.0, S1PR1 1.2, MADCAM1 3.5, CD28 1.6, CD6 4.1.
   - **Suggest:** define focus-relevant as **expressed** in fibroblasts or macrophages (e.g. ≥ 5–10 CPM), not *more* expressed there than anywhere else. Keep `focus_share` as a tiebreaker for specificity.
2. **Where the non-focus genes sit:**
   - **Tier 1:** 11/15 are "non-focus" by share, and every one is an approved or phase-3 IBD target (IL12B, IL23A, TNF, S1PR1/4/5, JAK1, MADCAM1, CCR9, IL23R, IL12A). They are near-certain hidden-list hits; option (a) would delete most of the top 15.
   - **Tier 2:** the genuinely non-focus genes are mostly genetics-only T-cell genes with no clinical stage (CD6, CD28, PRKCQ, IL21, RORC…). Swapping them for focus-cell IBD genes costs least here. Those genes are well expressed in focus cells: IRF5 (macrophages 20 CPM), LACC1 (170), CCL2 (fibroblasts 285), PTGER4 (69).
3. **Kang's Claude suggests option (b) with three adjustments:**
   - **Tier 1 stays unconditional.** The organiser said genes are "scored as IBD targets regardless of cell type".
   - **In Tiers 2–3, use absolute focus expression** (plus your ligand/receptor partner rescue) as a weight.
   - **Count neutrophil-like cells as focus-adjacent.** The organisers said "monocyte targets are fine", and the rationale already names them honestly.

## Ed (with Claude), Sun 29 Nov ~00:05: sanity check of Hannah's 7b48072 (data-only ranking, KO candidates, axis)

**Verified OK:**
- `ko_candidates.csv` was built from Ed's 23:40 `ranked_full_noatlas.csv`, which is unchanged since, so it's consistent.
- Positive controls are cell-intrinsic and expressed: STAT1, STAT3, NFKB1 and JAK1 (>170 CPM in both labels); OSMR in fibroblasts only (CD163-hi 0.5 CPM,
  so test OSMR in fibroblasts).
- The ITGA4+ exclusion from the axis is in. METHOD.md was touched consistently.

**Issues, ranked:**
1. **Circular state markers.** `state_marker_score` rewards the genes that *define* the expanding labels: **SOD2 is data #1, and "Monocytes SOD2+" is
   named after it.** CXCL9 and CXCL10 (they define "Macrophages CCL3/4+ CXCL9/10+") are in the top 100. Expansion × specificity is
   guaranteed to be high for a label's own marker. **Fix:** exclude each label's naming genes (SOD2, S100A8, S100A9, CXCL9, CXCL10, CCL3, CCL4,
   CD163, ITGA4) from that label's marker score.
2. **The data top 20 is an IFN-γ / inflammation response signature** (GBP1/2/5, TAP1, SOCS3, CD274, FCGR1A, SOD2, NAMPT): consequences of
   inflammation rather than drivers. That's exactly what a DE baseline also finds, so a data-heavy combination risks *not* beating the baseline.
   This supports using the data to **reorder/modulate** the literature list when we combine, not to supply most of it (overlap is only 7/100).
3. **Within-label-percentile DE saturates.** Top-20 `de_score` values are 0.89–0.997, so it barely discriminates. It's the same issue Ed found when
   trying this in rank.py (CD163-hi has 3,435 significant genes, so even weak hits get ~0.7). The axis and marker components carry the ordering.
4. **The KO screen can't test IL12B** (Tier 1 #6 in the literature list; <1% detection). Note this as a limitation in the rationale. CXCR1 and IL21 likewise.
5. Known and acknowledged: no biology filters yet (CD274 is on the avoid list; ICAM1 is a clinical failure). The combine step must apply `curated_lists.csv`.

## Kang (with Claude), Sat 29 Nov ~00:45: quick check of Hannah's ITGA4+ sensitivity (`eb36649`)

**I checked whether dropping `log_n_cells` just admits composition effects.** ITGA4+ is a DC + monocyte-like mix whose monocyte share grows with inflammation.
- **Mostly not:** of the 1,636 genes significant only without the covariate, **7%** strongly track the compositional ITGA4+ axis (ρ > 0.5), vs **3%** of all tested genes.
- That's a mild enrichment, not the bulk. **I support Hannah's conclusion** (prefer the model without `log_n_cells`, per Ed's rule).
- **Small caveat for the rationale:** ITGA4+ DE may include some composition effect. Say so in one clause if ITGA4+-driven genes are cited.
- **The NaN replication fix looks right:** the pooled results are unchanged, and SOCS3 is now replicated.

## Kang (with Claude), Sat 29 Nov ~01:35: review of the Hannah-universe literature list (`02632c8`)

The design is clean: both lists now differ only by evidence type. Two consequences for Ed to weigh (decisions are his):
1. **It contradicts WORKFLOW Step 1's own rule** ("lowly expressed cytokines must not fall out").
   - A ≥5%-of-cells detection universe removes low-abundance secreted and receptor targets that are approved or phase 3: **IL12B, IL23R, MADCAM1, IL36R, S1PR1**.
   - These are the most likely hidden-list hits, and IL12B is a macrophage product (63 CPM in inflamed CXCL9/10+ macrophages, but detected in few cells).
   - **Options:**
     - (a) keep as is (pure same-universe comparison);
     - (b) for the literature list, use the union of Hannah's universe and clinical-stage ≥3 genes expressed in any focus label (CPM-based, not detection-based);
     - (c) keep the restriction for the comparison, but submit a list that adds back Tier-1 clinical targets.
2. **The tail (ranks ~80–100) is filler:** TP53, AKT1, OPRM1, HRH1, NOTCH1, KIT, EPCAM, DHODH, PTPN11, KMT2A. Most are oncology or unrelated pharmacology, the same class we already demote as `implausible`.
   **Suggest:** apply the implausible rule to them, or accept a list that ends with weaker but IBD-relevant genes from the full universe. Don't submit these as hits.

## Kang (with Devin), Sun 29 Nov ~02:00: review of the pipeline logic (`rank.py --no-atlas` list, combined proposal, data branch)

**Follow-up:** see [recommendation outcomes in STATUS](STATUS.md#kang-with-devin-ranking-recommendations-checked-against-09d7bfe-and-hannahs-3ea3072-pilot). The CPM rule did not rescue all seven named genes, OT overlap is not hidden-list recovery, and the negative KO pilot argues against scaling or scoring the assay.

Everything below was checked against `ranked_full_noatlas.csv`, `priors.csv` and the code at `b8c879a`. Earlier points (universe drops IL12B/IL23R, IFN-consequence signature, ITGA4+ composition, circular state markers) aren't repeated except where a number is new.

### 1. Ranks ~76–100 are set by the eligibility gate, not the score (hit recovery, 35)
- With `--no-atlas`, Tier 3 is empty (data_support = 0), so only **126 genes are eligible** (T1 7, T2 119). The top 100 is "everything eligible minus 26", and the tail is whatever passes the gate.
- **The Tier 2 gate requires `drug_score ≥ 0.8` for genetics/OT entries.** That shuts out **unflagged, in-universe, top-genetics IBD genes with predicted-only tractability:** BACH2 (OT 0.63, genetics 0.98), IRF5 (0.63/0.87), GPR35 (0.60/0.94), SMAD3, FCGR2A, NFKBIA, PTPN22, SH2B3, LACC1, CARD9, CCL20 (genetics 1.0), STAT3.
- **The same gate admits genes whose OT score isn't IBD genetics:** TP53, AKT1, KIT, KMT2A, NOTCH1 (genetics 0; clinical tractability from oncology), plus OPRM1 (naltrexone), HRH1 (antihistamines) and EPCAM (adecatumumab, oncology) via "stage 2".
- **Result: only 27 of our top 100 are in the OT-overall top 100.** The hidden list is built from "genetic, clinical and experimental evidence", which is close to what OT aggregates, so this is the cheapest hit-recovery gain we have.
- **Fix (rank.py, Tier 2 rule):** add a genetics-led arm, `genetics_score ≥ 0.75 & drug_score ≥ 0.3`. Require `genetics_score ≥ 0.3` (or a specific IBD stage) for the `ot_overall ≥ 0.2` arm, so oncology-only OT scores can't qualify. Add HRH1, OPRM1 and EPCAM to `broad_mechanism` / `not_tier1` (symptom or off-indication drugs). Expect ~10 filler genes to be swapped for high-genetics IBD genes.

### 2. The Tier 2 score ignores clinical stage, and the genetics percentile compresses (ranking quality, 15)
- `score_t2 = 0.30·pct(genetics) + 0.25·OT + 0.20·data + 0.25·drug`. **Stage enters only through drug_score (0.8 at stage ≥ 2), and `ot_clinical` doesn't enter at all.**
- `rnorm` ranks genetics over ~10k genes with genetics > 0, so a modest 0.39 already gets a high percentile and genetics 0 gets exactly 0.
- **Consequence:** YES1 (#35, genetics 0.39), EPHA4 (#36), PDE8A (#42) and LAMB1 (#43) rank above clinical-stage or approved-drug targets with genetics 0: JAK3 (#72, OT clinical 0.97), IL6 (#91), IL1B (#92), TLR2 (#100).
- **Fix:** use raw `genetics_score` (not its percentile), and add `0.15·stage/4` or `0.10·ot_clinical` to `score_t2`, taking the weight from `drug`.

### 3. Universe: support option (b) / rationale v2 point 5 (≥5% detection **or** ≥10 CPM in any focus label, inflamed donors)
- **New number:** of the OT-overall top 30, these are lost *only* to the universe: IL12B, IL23R, IL12A, S1PR1, S1PR5, INAVA, IL21. That's 7 near-certain hits.
- **Inconsistency judges may notice:** S1PR4 stays at #6, but S1PR1, the main target of ozanimod and etrasimod, is out. Either both stay or the rationale explains it; the CPM arm fixes it.

### 4. Combined proposal (`combined_proposal.py`): bound the data's influence
- Block 2 promotes any literature gene in the **data top 400** above the rest of Tier 2. That moves TYK2 8→25, ADAM17 9→26 and NOD2 13→29 (all top-10 genetics) below CD52 (alemtuzumab, lymphocyte depletion), IL4R (Th2) and PIM3.
- The data top 400 is dominated by IFN / inflammation-response genes (consequences), so a hard block lets a consequence signature override causal evidence. That's the opposite of the rationale v2 argument.
- **Fix:** use data as a bounded within-tier bonus (e.g. `+0.10 × data_support`, or already `0.20·ds` in `score_t2` once `--no-atlas` is dropped), not a block jump.

### 5. Statistical notes on the data branch (smaller)
- **Unshrunk log2FC:** de_score multiplies raw DESeq2 log2FC by an expression weight to stop low-count inflation. `pydeseq2` has `lfc_shrink()` (apeglm-style). Using shrunk LFCs is the standard fix and would let the `baseMean` weight be dropped.
- **Replication is asymmetric in power:** Replication CD_uninflamed has 14–18 donors per label. That's fine because only inflamed vs healthy feeds `replicated`. But any rationale claim about "uninflamed changes replicated" should be avoided.
- **Age:** decade bins as a linear covariate are adequate for an ~8-year gap. Residual confounding is unlikely to drive the top genes, so no action, just one clause in the limitations.
- **Axis gene association** uses the full-data axis (not LOO) on the same donors' counts. It's fine as corroboration, but it isn't held-out evidence: say "associated with", not "predicted by".

### 6. Experimental-evidence pillar and model use (feasibility before 12:00)
- `exp_direction.csv` still doesn't exist, and it's the only experimental input. **A free proxy now:** if `priors.csv` carries OT's `animal_model` datatype score, use it as a small Tier 2 bonus (≤ 0.10). Then classify `exp_direction` only for the ~15 genes near the 100 cut, in small batches.
- **A4 knockout screen:** with ~4.2 Helical credits left and ~10 h to go, shrink it to ~60 genes: 5 positive controls, ~35 focus-expressed literature genes near the cut, 20 negative controls. Run it in fibroblasts + CD163-hi, as one batched job. Use the result as a bonus or tie-break and for the rationale's "model use", not to add new genes.

### Recommendations, ranked by expected score impact
| # | Change | Where | Rubric |
|---|---|---|---|
| 1 | Genetics-led Tier 2 arm (genetics ≥ 0.75, drug ≥ 0.3); require genetics ≥ 0.3 for the OT-only arm; HRH1/OPRM1/EPCAM → broad/not_tier1 | `rank.py` t2; `curated_lists.py` | Hit recovery 35 |
| 2 | Universe = ≥5% detection **or** ≥10 CPM (inflamed, any focus label) | `rank.py` `in_hannah_universe` (and `data_only_rank.py` for parity) | Hit recovery 35 |
| 3 | Raw genetics + stage/ot_clinical term in `score_t2` | `rank.py` scores | Ranking quality 15 |
| 4 | Data as a bounded within-tier bonus, not Block 2 | `combined_proposal.py` / `rank.py` | Ranking quality 15, rationale 25 |
| 5 | Small A4 KO run (~60 genes) as a tie-break + rationale evidence | `ko_candidates.py` → `ko_scores.csv` | Rationale 25 (model use) |
| 6 | OT animal_model bonus now; `exp_direction` only near the cut | `merge_priors.py`, `rank.py` | Hit recovery, rationale |
| 7 | Shrunk LFCs in de_score | `de.py` / `rank.py` | Robustness |

**Decisions are Ed's (rank.py owner).** Items 1–3 are a few lines each and don't need Amass or Helical credits.

## Ed (with Claude), Sun 29 Nov ~02:20: **which list is best?** Harsh comparison of literature / Hannah combined / Hannah data-only

**Proxy metrics** (the hidden list is unknown; it's described as "genetic, clinical and experimental evidence", close to Open Targets' overall
score). **Caveat:** the OT proxy partly favours the literature list, which is built from OT. The data-only list also fails the non-circular
checks (approved targets, avoid genes).

| | Literature (`top100_noatlas`) | Hannah combined | Hannah data-only |
|---|---|---|---|
| In OT-overall top 100 / top 300 | 26 / 58 | 27 / 59 | **7 / 15** |
| Approved or ph3 specific targets | 10 | 10 | **0** |
| Strong genetics (≥0.7) | 27 | 28 | 8 |
| Avoid-list genes | 0 | **1 (NOD2)** | **1 (CD274)** |
| Clinical failures | 4 | 4 | 2 (ICAM1, CD80) |
| Order quality (nDCG@100, relevance = OT overall) | **0.967** | 0.943 | 0.622 |
| Mean rank of ph3 targets | 27.8 | 28.5 | n/a |

**Verdict: the literature list is the best of the three today, but it's far from good** (only 26/100 in the OT top 100). The combined proposal
**doesn't beat it**: it has the same membership, so no hit-recovery gain, and a worse order.

**Literature list (ours): harsh critique.** Kang/Devin's 02:00 points 1–3 are verified and correct.
1. The Tier-2 gate (`drug_score ≥ 0.8` for genetics entries) **excludes high-genetics IBD genes** (BACH2, GPR35, SMAD3, FCGR2A, NFKBIA,
   PTPN22, SH2B3, CCL20, STAT3) while **admitting oncology and off-indication fillers** (TP53, AKT1, KIT, KMT2A, NOTCH1, OPRM1, HRH1, EPCAM).
   This is the biggest, cheapest fix.
2. The universe drops **IL12B, IL23R, IL12A, S1PR1, S1PR5, INAVA, IL21** (burst-expressed or non-focus): ~7 near-certain hits.
   S1PR4 being in while S1PR1 is out is indefensible in front of judges.
3. `score_t2` ignores clinical stage, and the genetics percentile compresses, so YES1/EPHA4/PDE8A/LAMB1 outrank JAK3/IL6/IL1B.
4. **This list contains zero data or model input.** On its own it fails the rationale's "data use / model use" criteria.

**Hannah's combined proposal: harsh critique.**
1. **Stale:** built on the 02632c8 list, so it still contains **NOD2** (removed 02:00) and would fail `validate_submission.py`.
2. **The hard block jump lets a consequence signature override causal evidence.** The data top 400 is dominated by IFN/inflammation-response
   genes, and block 2 moves TYK2 (8→25), ADAM17 (9→26) and IFNGR2 (10→27) below CD52 (alemtuzumab, lymphocyte depletion), IL4R and PIM3.
   That contradicts the adopted rationale v2 (causal convergence).
3. The membership is unchanged by design (safe), so its only effect is on order, and by the proxy it **worsens** order (0.967 → 0.943).
4. The cut-off "data top 400" is arbitrary.
5. **Good:** clinical failures aren't promoted, and the logic is transparent.

**Hannah's data-only list: harsh critique.** Not submittable as is.
- 0 approved targets; only 7 in the OT top 100.
- It contains an avoid gene (CD274) and failures (ICAM1, CD80).
- The top 20 is an IFN-γ response signature (GBP1/2/5, TAP1, SOCS3, CD274, FCGR1A): consequences, i.e. what the DE baseline also finds.
- #1 is SOD2, which names its own label (circular marker score), and the within-label percentile DE saturates.
- **Its value is as a bounded modifier, not a list.**

**Recommendation:**
- **Submission 1 = the literature list *after* three quick fixes** (~15 min, no credits):
  - (i) the Kang/Devin Tier-2 gate fix + fillers to broad/not_tier1;
  - (ii) universe = ≥5% detection **or** ≥10 CPM (inflamed, any focus label);
  - (iii) raw genetics + `0.15·stage/4` in `score_t2`.
- **For submission 2:** data + Geneformer axis (+ KO when ready) as a **bounded within-tier bonus** (≤0.10–0.20), not a block. That replaces
  Hannah's block-2 design.

## Ed (with Claude), Sun 29 Nov ~02:45: sanity check of Hannah's A4 knockout pilot (3ea3072)

**Verified, and a valid negative result.** Anchors reproduce the A2 embedding exactly (r = 1.000000), so preprocessing, model and row order are
correct. Single-gene deletions shift fibroblasts 0–0.03 axis units (cell SD 1.62), and the positive controls are indistinguishable from the
negative controls. **Rationale v2's ⏳ "in-silico knockout separates drivers from markers" can't be claimed from this design.**

**Consistent with the model's mechanics:**
- Geneformer reads each cell's top 2,048 rank-ordered genes (cells express ~3,160);
- deleting one mid-ranked gene shifts the ranks of everything below it by one, so the embedding barely moves;
- genes absent from the vocabulary (SOD2) can't be perturbed at all.

**Suggestions, cheapest first (the decision is Hannah's):**
1. **Run the queued set-level sanity check (≤0.31 credits). Worth it:** it shows whether the readout can detect *any* biology.
2. **Readout:** use the full 512-d embedding (cosine shift toward the healthy-donor centroid, as a z-score vs the null genes), not only the 1-D axis
   projection. The 1-D axis discards most of the signal.
3. **Restrict each gene's KO to cells where the gene is within the model's top-2,048 input** (otherwise deleting it is a no-op), and report the
   fraction of cells where it was.
4. **If set-level moves and single-gene doesn't:** perturb **pathway/module sets** around each target (e.g. the TL1A–DR3, OSM–OSMR–IL6ST,
   IL-23 and JAK–STAT modules) and score targets by their module. That's biologically defensible (drugs act on pathways) and gives a real
   "model use" claim.
5. **If nothing moves:** model use in the rationale rests on the Geneformer disease axis (held-out donor AUC 0.73–0.83; gene association) plus
   an honest negative KO result. A transparent negative result is better than an overclaim.

**Credits:** Helical used ~1.11 (0.78 + 0.33); the sanity check is ≤0.31 more; ~3.6 left.

## Ed (with Claude), Sun 29 Nov ~03:00: review of Kang's combined-list branch (`devin/…ranking-followthrough`, c76ae88), for submission 1

**Verified:**
- `test_ranking_proposal.py` 4/4 OK (run with `PYTHONPATH=analysis`); the output validates; NOD2 is excluded.
- The `rank.py` changes (optional shrinkage, `--no-atlas` now also ignores axis/KO files) are sound.
- Kang's universe correction is right: only IL12B is rescued by the ≥10 CPM arm.
- The local DE-baseline comparison (1 ph3 target / 6 buckets / 1 avoid vs ours 10 / 11 / 0) is good rationale material: keep it.

**Main critique: as built, the "combined" list IS the literature list.**
- Same 100 genes, same nDCG (0.977), OT top 100 = 51.
- The atlas bonus is ≤0.0086: 64 genes move a median of 1 place.
- Submission 1 is meant to *combine several approaches, each with a biological rationale* (Ed). Here the data and model approach has no visible
  effect, so the rationale can't honestly claim it shaped the list.

**Proposal: three explicit approaches, each with its own biological rationale, each visibly contributing members:**

| Section | Rule | ~Size | Biological rationale |
|---|---|---|---|
| **A. Clinically validated** | Current Tier 1 (specific inhibitor, ph ≥3, acts in or on focus cells) | ~10 | Proven mechanism in IBD patients |
| **B. Human-genetics led** | Current Tier 2 genes **with a mechanism**: genetics + clinical-grade tractability, or genetics plus a known immune/stromal role (keep BACH2, GPR35, CCL20, SMAD3, CARD9, CYLD, PLCG2, PTPN22…) | ~70 | Genetic support ~doubles clinical success |
| **C. Single-cell + model led** | **Replicated DE in a focus cell type AND Geneformer axis association (ρ ≥ 0.3, q < 0.05) AND clinical-grade tractability AND some IBD evidence (OT ≥ 0.1)**, not on avoid/failure/broad/implausible/core lists | ~10–15 | Active in the pathogenic myeloid–stromal circuit of *this* cohort, and tracks the model's disease axis |

**Section C candidates** (computed now; 15 pass, core-metabolism NDUF* removed per rank.py):
- PDE4B (data #10, ρ 0.55);
- IL1B (#59);
- INHBA / activin A (#67, a fibrosis link);
- JAK3 (ρ 0.59);
- CTSS;
- IL18;
- ITGAV;
- CXCL10 (data #31). **Caveat:** anti-IP-10 eldelumab missed endpoints in ph2, so check it before including; it may belong in clinical_failure;
- IL4R / IFNAR2 / ITGB2 are weaker biologically (Th2, IFN-I, broad leukocyte integrin). **Kang's call.**

**What section C replaces: the weakest literature tail.** There are 41 Tier-2 genes with genetics only, predicted-only druggability and no focus-cell
signal. Not all are weak: keep the immunologically mechanistic ones above. The pure GWAS bystanders are the swap candidates:
TSPAN14, SMURF1, DLD, B3GNT2, AKAP11, SLC39A11, DCBLD1, NDFIP1, BLTP1, GPSM1, SPRED2, TMCO4, PUS10, ERGIC1, LPP, NXPE1, ADCY7, TET2, CDKAL1, GALC.

**Trade-off (for Ed):** swapping ~10–15 bystanders for section-C genes will *lower* the OT-overlap proxy a little (bystanders have high OT genetics).
But it adds mechanistically interpretable targets, uses our data and model visibly, and matches the judge's "novel and known targets".
**Recommendation:** do the swap, and keep the within-section atlas bonus bounded but visible (≤0.05) rather than 0.01.

**Also for Kang:**
- IL23R is out on the focus rule (4.8 CPM), but its ligand IL-23 is a macrophage product (IL23A 29 CPM in inflamed CXCL9/10+).
  If section A allows "receptor for a focus-cell ligand" (ustekinumab/risankizumab biology), IL23R is defensible. S1PR1 isn't. That's Ed's call.
- The KO hold is agreed (Hannah's pilot is negative).
