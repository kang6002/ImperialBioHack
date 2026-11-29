# v2 BUILD PLAN: **FINAL** (code **HHYH**; supersedes VDNB/TKER where they differ). Build to this

> **Priority rule (Ed, code TTET):** `NORTH_STAR.md` overrides convenience. The marking criteria come first; nothing may reintroduce v1's anti-patterns.

*Ed + Claude, Sun 29 Nov 00:50. Synthesises `PRINCIPLES.md`, `JUDGE_NOTES.md` (J1–J8), `PIPELINE_V2_DESIGN.md`, Kang's
`V2_PROTOTYPE_FINDINGS.md` and Hannah's `METHOD_SPEC_SUPERVISED.md`. **This is the plan we build to.** Harrish owns the filtering module
(stage S5) and is researching it now, so it's only specified here as an interface. Deadline: **12:00** (≈11 h).*

---

## 0. Ed's decisions on Kang's review (code **TKER**, Sun 29 Nov ~01:05). Binding; the sections below are already amended

| ID | Decision | Where it applies |
|---|---|---|
| TKER-1 | **Labels come only from the programmatic OT `drugAndClinicalCandidates` query.** The hand-mapped recent-programme list = a sensitivity run only, never shipped | S3, §4 |
| TKER-2 | **A1 is systematic:** all major HGNC gene groups (size rule, ~30–50 columns) or a fixed GO-slim set, plus location and tau. No hand-picked classes | `protein_class.csv` |
| TKER-3 | **Optional label sets are evaluated only on held-out programmatic IBD clinical targets** | §4 |
| ~~TKER-4~~ → **HHYH-1** | **No cap (Hannah's proposal, approved).** Report the top-100 concentration per data-derived module against the atlas background, plus pathway coverage (J3). A cap is introduced only if concentration is a real problem, sized by a criterion stated in the report (recall vs coverage trade-off), never a round number | §4 |
| TKER-5 | **Bucket-2 genes enter the output only via a bucket-1 ligand/receptor partner;** otherwise they're reported separately | S1, S7 |
| TKER-6 | **Example-target fallback:** the highest-ranked non-training gene, with its evidence stated | S7 |
| TKER-7 | **A2 in two variants, PCA16 and PCA64 (+ `has_embedding` flag);** the gate picks | `geneformer_gene_embedding.csv`, §4 |


### Final decisions (code **HHYH**, Ed, Sun 29 Nov ~01:30)

| ID | Decision |
|---|---|
| HHYH-1 | **No module cap** (replaces TKER-4); report concentration + pathway coverage instead (Hannah, `PLAN_EXPLAINED.md` §5). |
| HHYH-2 | **The foundation-model workstream §3b is APPROVED:**<br>- FM-1 (A2 static embeddings) and FM-2 (OE in every focus cell type) are **core**;<br>- FM-3 (disease-context embeddings) is conditional, kept if the gate shows a gain;<br>- FM-4 (fine-tune + perturb) runs only if the OE control fails;<br>- FM-5 (second model) runs only if credits remain.<br>Every paid job needs a quote + a STATUS entry + Ed's yes. |
| HHYH-3 | **`EXTENDED_OPTIONS.md` is approved as the post-core backlog,** in Hannah's priority order (Must: B1x→now FM-2, A1x, C1x, A6x, A3x). **Nothing starts before run v0 + the gate report exist and Ed says go.** |
| HHYH-4 | **Ed's Claude's arbitrary numbers, now justified or sensitivity-tested (none is tuned on the leaderboard):**<br>- **Bucket-1 threshold (≥10 CPM or ≥5% detection):** the 5% matches Hannah's universe rule. The gate also reports the coverage ceiling and recall at **5 / 10 / 20 CPM**, with the choice and reason stated.<br>- **Label weights (1.0 / 0.8 / 0.6):** an ordinal evidence-strength encoding (approved > ph3 > ph2). The gate also reports **equal weights**, and the better held-out importance-weighted recall ships.<br>- **Optional label-set weight (0.3):** chosen **inside nested CV** from {0.1, 0.3, 0.5}, not fixed.<br>- **OE top-K = 300 (+100 random):** set by the credit budget (≤0.6 Helical) and stated as such.<br>- **50 PU bags:** justified by a convergence check (top-20 rank stability vs 25 bags) in the report.<br>- **Example-target median rule:** a neutral reference (Hannah, `PLAN_EXPLAINED.md` §6). Kept.<br>- **Ship rule (CI clears the DE baseline):** a statistical criterion. Kept. |
| HHYH-5 | **Three agents build in parallel** (Kang's, Hannah's and Ed's Claude, each in its own shell). Follow the coordination protocol below. |

### Coordination protocol (3 agents in one repo)
1. **Own your paths:**
   - **Kang:** `pipeline/` (except `filters.py`), `features/protein_class.csv`, `features/crosstalk.csv`, `outputs/`.
   - **Hannah:** `pipeline/features_build/` (her scripts), `features/universe.csv`, `features/atlas_expression.csv`, `features/geneformer_*`.
   - **Ed's Claude:** `features/atlas_de.csv`, `features/geneformer_axis.csv` (with their build scripts in `pipeline/features_build/`),
     `features/README.md`, `METHOD.md`.
   - **Harrish:** `pipeline/filters.py`.

   **Never edit another owner's files.** Ask in STATUS instead.
2. **Small commits, `git pull --rebase` before every push.** Only `team/STATUS.md` and `team/REVIEWS.md` are shared. Prepend your entry there; on a
   conflict, keep both entries.
3. **Contracts are fixed** (§0 + §3). Changing one needs a STATUS note and an ack from the affected owner.
4. **At each phase boundary,** post `Stage: <phase> done / <next>` in STATUS. **Ed's Claude reviews every push** (schema, leakage, J1–J8) and reports
   problems in REVIEWS.
5. **No paid Helical/Amass job without a quote, a STATUS entry and Ed's explicit yes.**

## Task checklists (agents: work from these; tick by committing, and post at each phase boundary in `team/STATUS.md`)

### KANG: S0, S3, S4, S6, S7, A1, A5. Repo paths: `helical-ibd/pipeline/`, `helical-ibd/features/`, `helical-ibd/outputs/`
- [ ] **P0 (by 01:30):**
  - `pipeline/run.py` + `pipeline/config.yaml` (disease IDs, atlas path, focus labels, N, seeds);
  - `features/README.md` (one line per file);
  - the contracts: feature file = `ensembl_id` + numeric columns; labels file = `ensembl_id, tier, weight`; filters = `apply_filters(df) -> ensembl_id, keep, reason`.
- [ ] **P0:** a circularity test that fails the run if any feature column comes from the evidence loader.
- [ ] **P1:** `pipeline/labels.py` → `outputs/labels.csv` (OT query only; graded 1.0 / 0.8 / 0.6; trainable = bucket 1). Plus optional `labels_gen.csv` and `labels_rel.csv` (weight 0.3), and `labels_handmapped.csv` (sensitivity only).
- [ ] **P1:** `features/protein_class.csv` (systematic, TKER-2) and `features/crosstalk.csv` (port from `analysis/prototypes/build_features.py`).
- [ ] **P1:** `pipeline/learner.py` (PU-bagged L2 logistic regression; 50 bags; graded weights; **gene-family-grouped 5-fold CV**; in-fold A2 similarity; out-of-fold scores for all genes).
- [ ] **P2 (by 05:30):** `outputs/gate_report.md`. Settings: random / DE baseline / atlas-only / +A1 / +A5 / +A2 (PCA16 vs 64) / +OE / label sets. Includes recall@100, importance-weighted recall, AUPRC (95% CI, 20 seeds), the Geneformer ablation, controls, coverage ceiling and module concentration.
- [ ] **P3 (by 07:30):** plug in Harrish's `filters.py`; apply the bucket-2 partner rule (TKER-5) and the module cap (TKER-4); choose the shipping setting by the ship rule and post it for Ed.
- [ ] **P4 (by 09:00, FREEZE):** final `outputs/top_N.csv`, `outputs/report.md`, `outputs/example_target.md` (with the TKER-6 fallback).
- [ ] **P5:** fresh-clone reproducibility check (one command).

### HANNAH: S1, atlas features, Geneformer axis, A2, OE. Write to `helical-ibd/features/` (one CSV each, `ensembl_id` + numeric columns)
- [ ] **P0 (by 01:30):** rerun the bucket check with the S1 thresholds and post the **coverage ceiling** (share of programmatic labels in bucket 1).
- [ ] **P1 (by 04:00):** `features/atlas_expression.csv` (log CPM max over focus labels, all and inflamed; detection; tau; max over pathogenic sub-states) and `features/universe.csv` (`ensembl_id, bucket`).
- [ ] ~~`features/atlas_de.csv`~~ → **moved to Ed's Claude (HHYH-5)** so Hannah can focus on the foundation-model workstream.
- [ ] **P1:** `features/geneformer_gene_embedding_pca16.csv` and `_pca64.csv` + `has_embedding` (FM-1). (`geneformer_axis.csv` → **moved to Ed's Claude**.)
- [ ] **P2 (by 05:30):** **OE control check:** single-gene overexpression in healthy focus cells, known positives vs random genes (≤0.1 Helical credit). Post pass/fail.
- [ ] **P3 (by 07:30, if pass):** OE on the top 300 of run v0 + 100 random (≈0.5 credit), **scored per focus cell type (§3b FM-2)** → `features/geneformer_oe.csv` (missing for unscreened genes, plus a `screened` flag).
- [ ] **Conditional (§3b FM-3):** once A2 is pushed, start the disease-context gene embeddings locally → `features/geneformer_context_shift.csv`.
- [ ] **Only if the OE control fails (§3b FM-4):** propose fine-tune + perturb to Ed, with a credit quote.
- [ ] **P4:** figures for the video (feature importances, Geneformer ablation, axis/UMAP).

### HARRISH: S5 filters (researching now)
- [ ] `pipeline/filters.py: apply_filters(df) -> DataFrame[ensembl_id, keep, reason]`, general rules only, **by 07:30** for Kang to plug in.

### ED'S CLAUDE (builder + reviewer)
- [ ] **P1 (by 03:00):** `features/atlas_de.csv`, ported from `archive/v1/.../results/de/` (latest, cohort-fixed DE). Signed log2FC × −log10 p (continuous),
  per primary focus label × {inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy} + soft replication; exploratory labels as separate
  columns. **No thresholding.** Build script: `pipeline/features_build/atlas_de.py`.
- [ ] **P1:** `features/geneformer_axis.csv`, ported from `archive/v1/.../results/axis_gene_assoc.csv` (rho, rho_cd per label). Script: `pipeline/features_build/geneformer_axis.py`.
- [ ] **P1:** `features/README.md` (one line per file, kept current); review Kang's and Hannah's contracts; circularity check on every feature file.
- [ ] **P2–P4:** review the gate report (leakage, grouped CV, CIs, J1–J8); draft `METHOD.md` from the pipeline stages.

### ED
- [ ] Decisions when asked in STATUS; the rationale (≤½ page, only from `outputs/report.md`); the demo video; **upload by 11:00.**

---

## 1. What the evidence says (so we build the right thing)

**From Kang's prototype** (v1 outputs, 61–76 positives):
- DE features alone fail: AUROC 0.57, ≈ the leaderboard DE baseline. Known targets are well-expressed, not the most up-regulated.
- **Protein class (A1) and macrophage/monocyte↔fibroblast cross-talk (A5) drive the gain.** All features: AUROC 0.86, **24% of held-out targets in the
  top 100** (random 0.7%).
- **Our atlas adds +46% top-100 recall (+66% for approved targets)** on top of protein class alone. That's the data-use story.
- **The Geneformer disease axis adds ~nothing once the rest is in.** Model use (J6, v1 2/5) must come from **A2 (Geneformer gene embeddings)** and the
  **overexpression (OE) perturbation**. The deletion readout failed; set-level OE passed (Hannah).
- The full model is still improving with more positives, so labels are a limit.

**From Hannah's spec**, adopted as binding:
- **The circularity rule:** evidence may define *labels*, never *features*. Enforced by a test.
- **Positive-unlabelled learning** with bagging; a small model.
- **Gene-family-grouped CV:** random splits leak IL12B↔IL23A and inflate recall.
- **Report a coverage ceiling.**
- **Use OE (activation)**, since deletion doesn't work for many genes.

**Checked by Ed's Claude:** A1 uses HGNC gene families, subcellular location and expression ubiquity, with **no drug-history or tractability-evidence
columns**, so it's circularity-safe. (Keep it that way: no OT "approved drug" tractability buckets as features.)

## 2. The pipeline we're building (one command, config-driven; J1)

`python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml` → `outputs/top_N.csv`, `outputs/report.md`, `outputs/example_target.md`

| Stage | What it does (all genes, general rules) | Judge points | Owner |
|---|---|---|---|
| **S0 config** | Disease IDs (CD `MONDO_0005011`, IBD `MONDO_0005265`), atlas path, focus labels (Fibroblasts; 4 macrophage states; 2 monocyte/neutrophil-like states, justified as recruitment/turnover per J7), N, seeds | J1 | Kang |
| **S1 universe** | Genes detected in the atlas. Bucket 1 = ≥10 CPM or ≥5% detection in any focus label (all or inflamed donors); bucket 2 = elsewhere in the atlas. **Bucket-2 genes are eligible for the output only via a ligand/receptor partner in bucket 1 that is expressed or changed in focus cells (Ed TKER-5, the general form of the IL23R decision); otherwise they're listed separately in the report** | J6 data, J2 | Hannah (bucket) + Kang (rule in S7) |
| **S2 features** (`features/<name>.csv`; data/model only) | see §3 | J2, J6 | Hannah + Kang |
| **S3 labels** | `get_known_targets(disease_ids)` via OT GraphQL `drugAndClinicalCandidates` **only (programmatic; Ed TKER-1)**, specific inhibitor, not agonist-only. The archived hand-mapped recent-programme list is a **sensitivity run only, never shipped**. **Graded weights: approved 1.0 / ph3 0.8 / ph2 0.6** (J5). Trainable = labels ∩ bucket 1. Optional label sets, **kept only if the gate shows held-out IBD recall improves:** L-gen (IBD fine-mapped genetics, w 0.3) and L-rel (related immune-disease clinical targets, w 0.3) | J2 (labels only), J5, J8 | Kang |
| **S4 learner** | PU-bagged L2 logistic regression (50 bags; all positives + sampled unlabelled), graded sample weights, **gene-family-grouped 5-fold CV**, **out-of-fold score for every gene**. A2 "similarity to training positives" is computed **inside each fold** (no leakage) | J1, J2, J4/J5 | Kang |
| **S5 filters** | **Harrish's module** (interface below): technical (mito/ribo/stress/sex/ambient), essentiality, direction of effect, … Each removal has a stated reason in the report | J6 filtering | **Harrish** |
| **S6 validation** | Gate report (§4) | J6 ranking logic | Kang (+ Ed's Claude review) |
| **S7 outputs** | `top_N.csv` (rank,gene); report; **auto example target** = highest-ranked gene that is *not* a training positive, passes all filters, and has above-median contributions from **both** atlas and Geneformer features. **Fallback (Ed TKER-6):** if none qualifies, the highest-ranked non-training gene, with the report stating which evidence it rests on. A human checks it's presentable, but doesn't choose it | J6 example, J8 | Kang → Ed |

**S5 interface for Harrish:** `filters.py: apply_filters(genes: DataFrame) -> DataFrame[ensembl_id, keep: bool, reason: str]`. It runs after S4 scoring.
Genes that are removed stay in the report with their reason.

## 3. Feature files (contract: `features/<name>.csv` = ensembl_id + numeric columns; first line of `features/README.md` = one-sentence description each)

| File | Columns (examples) | Source | Owner | When |
|---|---|---|---|---|
| `atlas_expression.csv` | log CPM in focus labels (max over labels, all and inflamed), detection fraction, specificity tau, **max over pathogenic sub-states** (CXCL9/10+ macrophages, inflamed fibroblasts) | atlas | Hannah | P1 |
| `atlas_de.csv` | signed DE per focus label: inflamed vs healthy, **inflamed vs uninflamed, uninflamed vs healthy** (A3, continuous, never thresholded), replication (soft) | v1 DE (archive) | Hannah | P1 |
| `protein_class.csv` (A1) | **Systematic (Ed TKER-2):** one binary column per major HGNC gene group (or a fixed GO-slim set), ~30–50 columns chosen by a size rule (e.g. groups with ≥20 genes), **not** hand-picked classes; plus secreted/surface location and ubiquity (tau) | HGNC + location | **Kang** (port + systematise) | P1 |
| `crosstalk.csv` (A5) | is_ligand / is_receptor, partner expression and DE in focus cells | OmniPath | **Kang** (port prototype) | P1 |
| `geneformer_axis.csv` | donor-level axis association per label | v1 A2 | Hannah | P1 |
| `geneformer_gene_embedding.csv` (A2) | Geneformer **token (input) embeddings** for each gene; **two variants, PCA16 and PCA64 (the gate picks; Ed TKER-7)**, plus `has_embedding` flag. The learner computes in-fold similarity to positives. **Checkpoint: `gf-12L-40M-i2048-CZI-CellxGene`**, the same as the axis and OE: 512 numbers per gene, 25,426-gene vocabulary. The earlier "19,671 of 33,538" coverage came from a different checkpoint and will be recounted | Geneformer checkpoint (same model as the axis) | Hannah | P1 |
| `geneformer_oe.csv` | single-gene **overexpression** shift toward the inflamed state, **one column per focus cell type** (fibroblasts, macrophages, monocytes; see §3b, FM-2), for the top-K genes from run v0, plus a `screened` flag | Helical, one batched job | Hannah | P2 (gated) |
| `geneformer_context_shift.csv` (§3b, FM-3) | per gene and focus cell type: how much the gene's **in-context** Geneformer embedding moves between healthy and inflamed cells | Geneformer run on our cells (local CPU or one Helical job) | Hannah | P2–P3 (conditional) |

**Circularity test (Kang, S4):** fail the run if any feature column comes from the evidence loader (OT scores, phases, literature counts, drug flags).

## 3b. Foundation-model workstream (added by Hannah from the team discussion; **✅ APPROVED by Ed, HHYH-2**)

**Why:**
- Model use scored 2/5 in v1.
- In Kang's prototype, the Geneformer disease axis adds about 0, and the static embeddings (A2) are modest (AUROC 0.70–0.74 alone).
- For A2 the model never runs on our cells.
- If nothing more is done, the model-use ablation (§4) may show almost no contribution.

So Geneformer is treated as a **pillar of the pipeline with its own staged plan**, not a side feature. All of it uses one model,
`gf-12L-40M-i2048-CZI-CellxGene`, the same as the disease axis, so the rationale can say "one foundation model throughout".

| Step | What it does | Why it's model use | When it runs | Cost |
|---|---|---|---|---|
| **FM-1** A2 static embeddings | Pretrained gene vectors → PCA16 / PCA64 → in-fold similarity to known targets | What Geneformer learned about genes across ~30M cells | **Core, P1** | Free (local) |
| **FM-2** OE in every focus cell type | The OE control, then single-gene overexpression in healthy fibroblasts, macrophages and monocytes **separately**. Score = shift toward the inflamed state per cell type | The only causal-style test: does switching the gene on push healthy cells toward disease? | **Core, P2–P3**, if the OE control passes | ≤0.6 credit (control ≤0.1 + screen) |
| **FM-3** Disease-context gene embeddings | Run Geneformer in gene-embedding mode on a few thousand healthy and inflamed cells per focus cell type. Feature = how far each gene's context embedding moves with disease | The model **reads our IBD cells**, gene by gene | **Conditional:** start locally (torch + `helical`) as soon as FM-1 is pushed, or as one Helical job if there are credits | Free locally (~1 h CPU) or ~1 credit |
| **FM-4** Fine-tune, then perturb | Fine-tune on healthy vs inflamed (Stage A of `METHOD_SPEC_SUPERVISED.md`), then rerun the perturbation. The likely fix for v1's failed zero-shot deletion (Theodoris et al. 2023) | A disease-aware model makes the perturbation readout sensitive | **Only if the OE control fails** | Most credits and time |
| **FM-5** Second foundation model | Check that the disease axis and perturbation hits agree with another single-cell model on the Helical platform | Robustness across models | **Only if credits remain** after FM-2/3 | Credits |

**Rules:**
- Each step writes one `features/` file and is **kept only if the gate shows a gain** (§4).
- The model-use ablation covers **all** Geneformer files together and **is reported whatever it shows**.
- Every paid job needs a quote, a STATUS log entry and an explicit yes, and the Helical connection must be authorised in the session that submits it.
- Caveat for the rationale: single-cell foundation models often don't beat simple baselines zero-shot (Kedzierska et al. 2025, *Genome Biol*; Ahlmann-Eltze et al. 2025, *Nat Methods*). That's why the ablation decides, not assumption.

## 4. Gate report: decides what ships (the "ranking logic" evidence)

All out-of-fold, gene-family-grouped CV, mean ± 95% CI over 20 seeds:
- **Metrics:** recall@100 of held-out positives; **importance-weighted recall** (approved 3×, ph3 2×, ph2 1×; J5); AUPRC.
- **Settings:** random · DE baseline (reproduced) · atlas-only · +A1 · +A5 · +A2 (PCA16 vs 64) · +OE (per cell type) · +context shift (FM-3, if built) · (+L-gen / +L-rel label sets).
- **Model-use ablation:** with vs without all Geneformer features (A2, OE, axis, context shift). **Report it honestly whatever it shows.**
- **Controls:** negative controls (housekeeping/ribosomal ≈ 0); rank stability of the top 20 (bootstrap); **coverage ceiling** (share of labels in bucket 1).
- **Functional coherence (J3):** pathway enrichment of the top 100 (reported, not tuned).
- **Optional label sets (Ed TKER-3):** L-gen / L-rel / the hand-mapped sensitivity set are scored **only on held-out IBD clinical targets from the
  programmatic OT query**, never on their own labels.
- **Functional coverage (Ed TKER-4):** report top-100 concentration per data-derived module (k-means clusters of Geneformer gene embeddings, or
  co-expression modules; never hand-picked pathways). If any module holds >10% of the top 100, apply a general cap (≤10 per module) and report the
  recall cost.
- **Ship rule:** the setting with the best importance-weighted recall whose CI doesn't overlap the DE baseline, **after the module cap.** Ties go to
  the simpler model.

## 5. Timeline (Sun 29 Nov)

| Phase | When | Kang | Hannah | Ed (+ Claude) |
|---|---|---|---|---|
| **P0 freeze** | 00:50–01:30 | `pipeline/` skeleton, `config.yaml`, feature/label/filter contracts, circularity test | Confirm the atlas buckets (do non-focus types exist? yes: 50 other labels) | Review contracts against J1–J8 |
| **P1 build** | 01:30–04:00 | S3 labels (+L-gen, L-rel), S4 PU-bagged learner + grouped CV, port A1 + A5 | `atlas_expression`, `atlas_de` (incl. A3 contrasts), `geneformer_axis`, **A2 embeddings** | Draft `METHOD.md` as pipeline stages; rationale skeleton |
| **P2 v0 + gate** | 04:00–05:30 | End-to-end run v0 + gate report | **OE control check** (single genes: known positives vs random; ≤0.1 credit). If it passes, OE on top-300 of v0 + 100 random (≈0.5 credit) | Ed's Claude reviews the gate numbers, leakage, J-compliance |
| **P3 integrate** | 05:30–07:30 | Plug in Harrish's `filters.py`; label-set tests; choose the shipping setting by the gate rule | `geneformer_oe.csv` into features; rerun | Ed approves the shipping setting |
| **P4 freeze + outputs** | 07:30–09:00 | **Pipeline frozen at 09:00.** Final run, report, auto example target | Figures for the video (feature importances, ablation, UMAP/axis) | Rationale from the report (≤½ page: data, bioFM, filters, ranking logic with numbers, example target) |
| **P5 deliver** | 09:00–11:00 | Reproducibility check (fresh clone, one command) | Demo-video assets | Demo video; final review; **upload by 11:00** (1 h buffer) |

**Credits:**
- Helical: ≤0.6 for OE (FM-2). If there's budget left (≈3.3 total), FM-3 as a platform job (~1), then FM-4 or FM-5 only by Ed's decision.
- Amass: 0 (rationale citations via the free connector only).

## 6. Rules (non-negotiable)

1. No per-gene manual edits. A decision about one gene must be a general rule (J1).
2. Evidence → labels only; features are atlas/model-derived (J2; enforced by the test).
3. Everything is reported, including negative results (the Geneformer ablation, the coverage ceiling) (J6 honesty).
4. The rationale only describes what the code did.
5. Post progress in `team/STATUS.md` at each phase boundary; Ed's Claude reviews every push and reports to Ed.

## 7. Parked (not before 09:00, and only if the gate says so)

A6 sub-state features beyond `atlas_expression` · A7 redundancy/dereplication (paralog penalty, mechanism diversity) · A8 same-donor eQTL · A9 hubs ·
A10 robustness · Amass label mining (rejected for now: low yield, fragile, safety-filter blocks).
