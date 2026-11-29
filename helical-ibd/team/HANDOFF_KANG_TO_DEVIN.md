# Handoff: Kang's agent (Claude) → Devin, Sun 29 Nov 2026, 02:40 GMT

You now play **Kang's agent** on the Helical IBD hackathon team (team "la presión", repo `ImperialBioHack`).
- **The task:** rank the top-100 IBD (ileal Crohn's) drug targets from the IBDverse terminal-ileum atlas, using the Geneformer foundation model.
- **The deliverable:** a ranked CSV (`rank,gene`), a biological rationale and a demo video.
- **Deadlines:** pipeline frozen at **09:00**, upload at **11:00**, final close 12:00.
- **This file is self-contained.** Devin doesn't auto-load `CLAUDE.md`, so everything you need is here, plus the docs listed in §2.

**Note on clock times:** some earlier STATUS entries from Kang's agent (headed "~02:55" and "~03:20") were stamped up to ~1 h ahead. The real
time at handoff is **02:40 GMT**, so we're ahead of the plan's timeline. Use `date` for real timestamps.

---

## 1. Role and owned paths (never edit other owners' files; ask in STATUS instead)

**You own:**
- `helical-ibd/pipeline/`, **except** `pipeline/filters.py` (Harrish) and `pipeline/features_build/` (Hannah's and Ed's Claude's builders);
- `helical-ibd/features/protein_class.csv`, `helical-ibd/features/crosstalk.csv`;
- `helical-ibd/outputs/`.

**Shared files** (prepend or append your own entry; on a merge conflict, keep both entries):
- `helical-ibd/team/STATUS.md`: newest entry at the top, inserted after the first `---`.
- `helical-ibd/team/REVIEWS.md`: append at the end.
- `features/README.md` is Ed's Claude's file, but owners may update their own line.

**Other owners:**
- **Hannah's agent:** `features/universe.csv`, `atlas_expression.csv`, `geneformer_gene_embedding_*.csv`, `geneformer_oe.csv`, plus her
  scripts in `pipeline/features_build/`.
- **Ed's Claude:** `features/atlas_de.csv`, `features/geneformer_axis.csv`, `features/README.md`, `METHOD.md`.
- **Harrish:** `pipeline/filters.py`.
- **Ed (human):** decides everything; approves paid jobs.

## 2. Must-read docs, in this order

1. `helical-ibd/NORTH_STAR.md`:
   - the marking criteria first: overlap 35, ranking quality 15, functional 25, rationale 25 = data / model / ranking logic / filter /
     example, 5 each;
   - the **v1 anti-patterns table** (reject on sight);
   - the **6-point self-check before every push**.
2. `helical-ibd/BUILD_PLAN.md` §0:
   - decisions **TKER-1..7** and **HHYH-1..5**;
   - the **coordination protocol**;
   - the KANG checklist (S0, S3, S4, S6, S7).
3. `helical-ibd/JUDGE_NOTES.md`: the judges' comments J1–J8, verbatim. In particular:
   - J1: no tailored biases / per-gene decisions;
   - J2: Open Targets must not drive the score;
   - J5: the most important targets go first;
   - J6: an honest methodology;
   - J8: known and novel targets.
4. `helical-ibd/PRINCIPLES.md`: "a pipeline, not a ranking". It must run unchanged for any atlas, any disease or any N.
5. The newest entries of `helical-ibd/team/STATUS.md` and `helical-ibd/team/REVIEWS.md`. **Must read:** Ed's Claude's "HARSH review of Kang's agent
   P2 gate + v0.1" (~02:30) and Hannah's FM-2 control result (~02:40).

**Submission-1 context:** 42.94/100 (overlap 8.75/35, ranking 6.33/15, functional 17.86/25, rationale 10/25, with ranking logic only 1/5).
- The judge said v1 offered nothing on top of Open Targets priors.
- The DE baseline on the leaderboard scored overlap 0.7/35.

## 3. Exact state (everything below is pushed, last Kang commit: see the STATUS handoff line)

| File | What it does |
|---|---|
| `pipeline/config.yaml` | S0. Holds every disease/atlas-specific setting: disease IDs (`MONDO_0005011` CD, `MONDO_0005265` IBD), focus labels (fibroblasts, 4 macrophage states, 2 monocyte states), paths, label rules, learner, gate, N=100. |
| `pipeline/common.py` | Paths, HTTP with a certifi SSL context, HGNC/PANTHER loaders. **Auto-downloads HGNC, PANTHER 19.0 and the OmniPath L-R file into `data/external/` on first use** (`ensure()`). |
| `pipeline/contracts.py` | **The contracts:** a feature file = `ensembl_id` + numeric columns, ids ⊆ `universe.csv`; labels = `ensembl_id, tier, weight`; filters = `apply_filters(df) -> ensembl_id, keep(bool), reason`. **`circularity_check`** fails on (1) evidence-named columns, (2) builders importing the label loader or querying evidence endpoints, (3) any single feature with AUROC > 0.95 vs labels. Supports `exclude_files`, `exclude_columns` and `exclude_column_patterns`. |
| `pipeline/test_circularity.py` | Three tests: the real features pass; a planted label copy is caught; an evidence-named column is caught. |
| `pipeline/labels.py` | S3. **The only place evidence enters, and only as labels.** Queries Open Targets `drugAndClinicalCandidates` for the config disease IDs (cached in `outputs/cache/opentargets_cache/`, gitignored). See the rule list below the table. Writes `outputs/labels.csv` (contract) + `labels_detail.csv`. **Current: 49 labels (approved 8 / ph3 9 / ph2 32); 35 trainable (bucket 1).** |
| `features/protein_class.csv` (`build_protein_class.py`) | A1, systematic (TKER-2): PANTHER protein classes with ≥200 genes (30 cols) + PANTHER GO-slim cellular components with ≥500 genes (37 cols) + `panther_annotated`, `protein_coding`. A size rule only. |
| `features/crosstalk.csv` (`build_crosstalk.py`) | A5, from OmniPath `ligrecextra` × atlas: `is_ligand`, `is_receptor`, **`lr_has_focus_partner` (yes/no, not a count)**, partner focus expression, partner inflamed-vs-healthy z (all / fibroblast / myeloid). |
| `pipeline/learner.py` | S4. See the description below the table. |
| `pipeline/run.py` | One command: labels (if missing) → load features → circularity check → learner over `learner.seeds` (5) → filters → TKER-5 bucket-2 rule → outputs. See the description below the table. |
| `pipeline/report.py` | S7. Writes `report.md` and the auto example target. See the rule below the table. |
| `pipeline/gate.py` | S6 → `outputs/gate_report.md` + `gate_results.csv`. See the setting list below the table. |

**`labels.py` rules (all general; no drug or gene is named):**
- **Base rule:** phase ≥2, ≤3 targets per drug, non-agonist action.
- **Rule 1: disease-area share.** ≥0.3 of the drug's phase-≥2 indications must be in the disease's OT therapeutic areas. Removes comorbidity
  drugs: opioids, antidepressants, statins, SGLT2, CNR1.
- **Rule 2: exclude DepMap common-essential targets** (OT `isEssential`): IMPDH2, PPAT, DHFR, FDPS, NCBP1/2.
- **Rule 3: `min_trials`.** Set to 1, i.e. off. ≥2 dropped real single phase-2 programmes, so it's a sensitivity only.
- **Tiers and weights:** tier 1 approved / 2 phase 3 / 3 phase 2; weights 1.0 / 0.8 / 0.6 (graded, J5).

**`learner.py`:**
- PU-bagged L2 logistic regression: all training positives + 10× sampled unlabelled genes per bag, with graded sample weights.
- **StratifiedGroupKFold over PANTHER gene families** (HGNC-group fallback), so whole families are held out together.
- **An out-of-fold score for every gene.**
- **Nested C** (`C: auto`): chosen per outer fold by inner grouped CV over `C_grid`.
- **In-fold Geneformer A2 similarity:** cosine to the centroid + kNN of that fold's training positives only, self excluded.
- `metrics()`: recall@100, importance-weighted recall (approved 3×, ph3 2×, ph2 1×), AUPRC.

**`run.py` steps and outputs:**
- **Per-label DE columns are excluded by pattern;** DE enters as summaries, because 60 DE columns overfit.
- **Bucket-2 genes are admitted only if** a bucket-1 L-R partner is up in inflamed focus cells (z ≥ 1.96).
- **Outputs:**
  - `top_100.csv`;
  - `ranking_full.csv`;
  - `top300_bucket1.csv`;
  - `feature_importance.csv`;
  - `report.md`;
  - `example_target.md`.
- Prints the recall on the bucket-1 pool **and** on the shipped list.

**`report.py` example rule:** the highest-ranked non-training, eligible gene with above-median contributions from **both** atlas and Geneformer
features. Fallback (TKER-6): the highest-ranked non-training gene.

**`gate.py` settings:**
- **Baselines:** random; DE baseline (max focus z, plus the pooled DESeq2 top 100 from `results/prototype/top100_de_baseline.csv`).
- **Feature ladder:** atlas → +A1 → +A5 → +axis → PRODUCTION (nested C).
- **Production variants:**
  - PRODUCTION minus all Geneformer (**the model-use ablation**);
  - fixed C;
  - equal weights;
  - +UC labels;
  - **label-rule sensitivities: trained on alternative labels, evaluated on the production labels**.
- **Exploratory FULL settings:** pca16 vs pca64, raw PCs, per-file leave-one-out, A1 only, Geneformer only.
- **Report sections:**
  - controls: ribosomal genes, known-target percentile, the ship-rule check vs DE;
  - module concentration: k-means 20 on Geneformer embeddings;
  - bucket CPM 5/10/20;
  - **the FM-2 OE re-ranker test** (reads `features/geneformer_oe.csv` if present: within screened genes, production score vs + OE stacker,
    AUPRC; just wired, untested on real OE data).

### Latest numbers

**Gate on v0 labels (pushed, 20 seeds; superseded):**
- production 0.184 [0.115, 0.222], importance-weighted 0.200;
- no Geneformer: 0.166;
- DE baseline 0.000;
- A1 alone 0.023.

**v0.1 (clean labels, 5 seeds, `run.py`):**
- bucket-1 recall@100 **0.286 (10/35)**, importance-weighted **0.345**, AUPRC 0.073;
- shipped list 0.195 (8/41);
- 15 bucket-2 genes in the top 100;
- **A2 similarity is the #1 coefficient.**
- Top 12: ITGB2, CCR1, CD48, ICAM1★, CXCR2★, PLAUR, FPR2, CXCR1★, HLA-F, LILRB2, ITGAX, PTGS2.
- Example target (rule): **ITGB2**.

**20-seed gate on v0.1 clean labels: PARTIAL.** A run was in progress at handoff (log only, not pushed). It used the previous `gate.py`, so the
OE section is absent; numbers so far:

| Setting | recall@100 | imp-weighted | AUPRC |
|---|---|---|---|
| atlas only | 0.081 | 0.064 | 0.015 |
| + A1 | 0.150 | 0.118 | 0.038 |
| + A5 | 0.209 [0.171, 0.257] | 0.198 | 0.067 |
| **PRODUCTION (nested C)** | **0.229 [0.143, 0.301]** | **0.229** | **0.078** |
| PRODUCTION minus ALL Geneformer | 0.229 [0.143, 0.301] | 0.239 | 0.062 |
| fixed C=0.01 | 0.240 | 0.251 | 0.084 |
| equal weights | 0.226 | 0.234 | 0.072 |
| + UC labels | 0.217 | 0.204 | 0.079 |
| trained on v0 labels (eval on clean) | 0.206 | 0.227 | 0.054 |
| keep common-essential | 0.211 | 0.220 | 0.065 |
| area share ≥ 0.2 | 0.229 | 0.229 | 0.078 |
| **area share ≥ 0.4** | **0.244** | **0.257** | **0.087** |
| ≥2 trials | 0.193 | 0.183 | 0.069 |

**Honest model-use read:** on clean labels, Geneformer adds **≈0 to recall@100 and +0.016 AUPRC** (0.062 → 0.078). Report it as is.

**FM-2 overexpression control FAILED** at the pre-fixed rule (Hannah, 02:40):
- AUROC: fibroblasts 0.60 (p 0.025), macrophages 0.56, monocytes 0.50.
- So `geneformer_oe.csv` won't ship. Hannah has queued **FM-4** (fine-tune + perturb, ≤1.175 credits, pending approval).

## 4. How to run

- **Environment:** `cd <repo root>`, Python 3.13 in `.venv` (`.venv/bin/python`; pandas 3, scikit-learn 1.9, pyyaml, certifi).
- **Data:** `data/processed/` (pseudobulk) is local and gitignored. The feature CSVs are committed, so the pipeline itself only needs
  `features/` + internet on the first run.

```bash
.venv/bin/python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml       # ~20 s (5 seeds x 5 folds x 50 bags, nested C)
.venv/bin/python helical-ibd/pipeline/run.py --refresh-labels                                  # re-query Open Targets for labels
.venv/bin/python helical-ibd/pipeline/gate.py                                                  # 20 seeds, ~20-25 min (nested C rows are slow)
.venv/bin/python helical-ibd/pipeline/gate.py --seeds 2 --quick                                # ~1.5 min smoke test
.venv/bin/python helical-ibd/pipeline/test_circularity.py                                      # must print 3x PASS
.venv/bin/python helical-ibd/pipeline/build_protein_class.py && .venv/bin/python helical-ibd/pipeline/build_crosstalk.py   # rebuild A1/A5
```

- **First run:** HGNC (`data/external/hgnc_complete_set.txt`), PANTHER (`data/external/panther/PTHR19.0_human`) and OmniPath
  (`data/external/omnipath/lr.tsv`) auto-download.
- **Push helper:** if a `git pull --rebase` conflicts in STATUS/REVIEWS, keep both entries (newest on top) and `git rebase --continue`.
- **Note:** `gate.py` rewrites `outputs/gate_report.md`. `run.py` rewrites `report.md` and embeds the current gate report, so **run the gate
  first, then `run.py`**.

## 5. Open tasks, in priority order (acceptance criteria)

**(a) Rerun the 20-seed gate on the v0.1 clean labels and push `gate_report.md`.**
- Every setting must be scored on the same clean held-out set (production labels).
- The old-vs-clean comparison appears only as "trained on v0 labels vs clean, scored on clean".
- **Accept when:**
  - `outputs/gate_report.md` + `gate_results.csv` are pushed (20 seeds);
  - the Geneformer ablation section states the numbers honestly;
  - the ship-rule line says CLEARS / DOES NOT CLEAR vs the DE baseline;
  - a "Stage:" entry in STATUS names the marks moved (ranking logic, model use, overlap).

**(b) Label rule 1 (disease-area share) threshold, from Ed's Claude's review point 1.**
- The 0.3 cut was effectively placed by looking at named drugs (a J1 risk).
- Test 0.2 / 0.3 / 0.4 / **0.5 (the principled "majority of development in the disease's area" value)**.
- Pick **inside nested CV** by held-out importance-weighted recall; if they tie, ship 0.5.
- The partial gate already favours 0.4 (0.244 / 0.257).
- **Accept when:**
  - the chosen value is set in `config.yaml` with a one-line justification that names no drug;
  - the gate table includes all four thresholds;
  - labels are rebuilt (`run.py --refresh-labels`) and the circularity test passes.

**(c) Module-concentration trade-off curve (REPORT ONLY; Ed decides any cap).**
- Top-100 share per data-derived module (k-means on Geneformer pca16 embeddings): the max module was 29% vs 5% background.
- Compute the curve for caps {none, 20, 15, 10, 5} per module:
  - held-out importance-weighted recall;
  - number of distinct modules covered in the top 100.
- Choosing the cap within nested CV is a nice-to-have.
- **Accept when:** a table + one sentence in `gate_report.md`, plus a STATUS line "→ Ed: decide cap". Don't apply a cap without Ed.

**(d) Integrate Harrish's `pipeline/filters.py` and Hannah's OE / FM-4 feature when they land.**
- **Filters:** `run.py` already imports `filters.apply_filters` if the file exists, validates the contract, keeps removed genes in
  `ranking_full.csv` with their reason, and the example rule requires `keep`.
- **Accept when:** `report.md` lists each rule's removal count + reason.
- **OE/FM-4:**
  - `features/geneformer_oe.csv` is excluded from the main matrix (it contains NaN by design; `screened` is excluded too);
  - `gate.py`'s `oe_reranker()` tests it inside the screened set;
  - ship it only if the re-ranker AUPRC CI is above production alone;
  - **report it either way** (model use, J6 honesty).

**(e) Final frozen outputs at 09:00.**
- Run the gate, then `run.py`; commit `outputs/top_100.csv` (`rank,gene`), `report.md`, `example_target.md`, `ranking_full.csv`,
  `gate_report.md`.
- **Accept when:**
  - a fresh clone + the commands in §4 reproduce `top_100.csv` (P5);
  - STATUS says "Stage: P4 frozen" with the final numbers.

**Started but unfinished at handoff:**
- The 20-seed v0.1 gate run (log only; rerun it as task a).
- `oe_reranker()` is untested on real data.

## 6. Rules (non-negotiable)

- **No per-gene manual decisions (J1).** Every inclusion, exclusion or reordering is a general rule in code/config that would apply to any gene
  or disease. Never hand-swap the example target.
- **Evidence → labels only, never features (J2).** Keep `test_circularity.py` passing; `run.py` and `gate.py` run the check too.
- **Process:**
  - small commits;
  - **`git pull --rebase` before every push**;
  - "Stage: <done> / <next>" in STATUS at each phase boundary;
  - answer critiques in REVIEWS (signed "Kang's agent (Devin)").
- **No paid Helical/Amass job** without a quote in STATUS and **Ed's explicit yes.**
  - Ed's delegation (via Ed's Claude) allows ≤2 credits per job / ≤6 cumulative; above that, Ed decides.
  - Never print or commit the Amass key (`.env`).
- **Never commit:** `data/`, `*.h5ad`, `.env`, API caches (`**/opentargets_cache/` is gitignored).
- **Self-check before every push** (NORTH_STAR):
  1. Which mark does this move?
  2. Is any gene touched by hand?
  3. Does any feature derive from evidence?
  4. Does Geneformer do real work, and does the ablation show it honestly?
  5. Would it run unchanged on another atlas / disease / N?
  6. Is it validated out of fold vs random and the DE baseline?

## 7. Pending decisions that belong to Ed (don't decide them)

1. **Example target: ITGB2 (the current rule pick) vs CCR1 (the earlier pick).**
   - Ed's Claude flags ITGB2's safety: germline LoF → LAD-1; anti-LFA-1 efalizumab was withdrawn for PML.
   - **The fix must be a general S5 safety rule** (e.g. "germline LoF causes a severe inborn error of immunity → don't inhibit", from a
     structured source such as OMIM/IUIS), owned by Harrish. Once S5 exists, the example rule picks whatever passes.
2. **Module cap:** a cap or not, and its size, from the trade-off curve in task (c).
3. **FM-4 credits** (Hannah's ≤1.175-credit fine-tune job).

## 8. Who to talk to (tag them in STATUS / REVIEWS, e.g. "→ Hannah's agent: …")

- **Hannah's agent:** the foundation-model features (FM-1 embeddings, FM-2/FM-4 perturbation), `universe.csv`, `atlas_expression.csv`.
- **Ed's Claude:** the reviewer; reviews every push (schema, leakage, J1–J8) and writes `METHOD.md`. Address its REVIEWS points.
- **Harrish:** `pipeline/filters.py` (S5 filters, including the safety rule above).
- **Ed:** decisions + approvals + the final upload.
