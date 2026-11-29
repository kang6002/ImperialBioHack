# v2 BUILD PLAN: concrete, owned, timed (check code **VDNB**)

*Ed + Claude, Sun 29 Nov 00:50. Synthesises `PRINCIPLES.md`, `JUDGE_NOTES.md` (J1–J8), `PIPELINE_V2_DESIGN.md`, Kang's
`V2_PROTOTYPE_FINDINGS.md` and Hannah's `METHOD_SPEC_SUPERVISED.md`. **This is the plan we build to.** Harrish owns the filtering module
(stage S5) and is researching it now, so it's only specified here as an interface. Deadline: **12:00** (≈11 h).*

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
| **S1 universe** | Genes detected in the atlas. Bucket 1 = ≥10 CPM or ≥5% detection in any focus label (all or inflamed donors); bucket 2 = elsewhere in the atlas. Bucket is a feature + a report column, not a hand list | J6 data | Hannah |
| **S2 features** (`features/<name>.csv`; data/model only) | see §3 | J2, J6 | Hannah + Kang |
| **S3 labels** | `get_known_targets(disease_ids)` via OT GraphQL `drugAndClinicalCandidates` (+ the CT.gov-verified recent programmes, archived), specific inhibitor, not agonist-only. **Graded weights: approved 1.0 / ph3 0.8 / ph2 0.6** (J5). Trainable = labels ∩ bucket 1. Optional label sets, **kept only if the gate shows held-out IBD recall improves:** L-gen (IBD fine-mapped genetics, w 0.3) and L-rel (related immune-disease clinical targets, w 0.3) | J2 (labels only), J5, J8 | Kang |
| **S4 learner** | PU-bagged L2 logistic regression (50 bags; all positives + sampled unlabelled), graded sample weights, **gene-family-grouped 5-fold CV**, **out-of-fold score for every gene**. A2 "similarity to training positives" is computed **inside each fold** (no leakage) | J1, J2, J4/J5 | Kang |
| **S5 filters** | **Harrish's module** (interface below): technical (mito/ribo/stress/sex/ambient), essentiality, direction of effect, … Each removal has a stated reason in the report | J6 filtering | **Harrish** |
| **S6 validation** | Gate report (§4) | J6 ranking logic | Kang (+ Ed's Claude review) |
| **S7 outputs** | `top_N.csv` (rank,gene); report; **auto example target** = highest-ranked gene that is *not* a training positive, passes all filters, and has above-median contributions from **both** atlas and Geneformer features. A human checks it's presentable, but doesn't choose it | J6 example, J8 | Kang → Ed |

**S5 interface for Harrish:** `filters.py: apply_filters(genes: DataFrame) -> DataFrame[ensembl_id, keep: bool, reason: str]`. It runs after S4 scoring.
Genes that are removed stay in the report with their reason.

## 3. Feature files (contract: `features/<name>.csv` = ensembl_id + numeric columns; first line of `features/README.md` = one-sentence description each)

| File | Columns (examples) | Source | Owner | When |
|---|---|---|---|---|
| `atlas_expression.csv` | log CPM in focus labels (max over labels, all and inflamed), detection fraction, specificity tau, **max over pathogenic sub-states** (CXCL9/10+ macrophages, inflamed fibroblasts) | atlas | Hannah | P1 |
| `atlas_de.csv` | signed DE per focus label: inflamed vs healthy, **inflamed vs uninflamed, uninflamed vs healthy** (A3, continuous, never thresholded), replication (soft) | v1 DE (archive) | Hannah | P1 |
| `protein_class.csv` (A1) | HGNC family classes, secreted/surface location, ubiquity | HGNC + location | **Kang** (port prototype) | P1 |
| `crosstalk.csv` (A5) | is_ligand / is_receptor, partner expression and DE in focus cells | OmniPath | **Kang** (port prototype) | P1 |
| `geneformer_axis.csv` | donor-level axis association per label | v1 A2 | Hannah | P1 |
| `geneformer_gene_embedding.csv` (A2) | Geneformer **token (input) embeddings** for each gene, PCA → 16 dims. The learner computes in-fold similarity to positives | Geneformer checkpoint (same model as the axis) | Hannah | P1 |
| `geneformer_oe.csv` | single-gene **overexpression** shift toward the inflamed state (healthy focus cells), for the top-K genes from run v0 | Helical, one batched job | Hannah | P2 (gated) |

**Circularity test (Kang, S4):** fail the run if any feature column comes from the evidence loader (OT scores, phases, literature counts, drug flags).

## 4. Gate report: decides what ships (the "ranking logic" evidence)

All out-of-fold, gene-family-grouped CV, mean ± 95% CI over 20 seeds:
- **Metrics:** recall@100 of held-out positives; **importance-weighted recall** (approved 3×, ph3 2×, ph2 1×; J5); AUPRC.
- **Settings:** random · DE baseline (reproduced) · atlas-only · +A1 · +A5 · +A2 · +OE · (+L-gen / +L-rel label sets).
- **Model-use ablation:** with vs without all Geneformer features (A2, OE, axis). **Report it honestly whatever it shows.**
- **Controls:** negative controls (housekeeping/ribosomal ≈ 0); rank stability of the top 20 (bootstrap); **coverage ceiling** (share of labels in bucket 1).
- **Functional coherence (J3):** pathway enrichment of the top 100 (reported, not tuned).
- **Ship rule:** the setting with the best importance-weighted recall whose CI doesn't overlap the DE baseline. Ties go to the simpler model.

## 5. Timeline (Sun 29 Nov)

| Phase | When | Kang | Hannah | Ed (+ Claude) |
|---|---|---|---|---|
| **P0 freeze** | 00:50–01:30 | `pipeline/` skeleton, `config.yaml`, feature/label/filter contracts, circularity test | Confirm the atlas buckets (do non-focus types exist? yes: 50 other labels) | Review contracts against J1–J8 |
| **P1 build** | 01:30–04:00 | S3 labels (+L-gen, L-rel), S4 PU-bagged learner + grouped CV, port A1 + A5 | `atlas_expression`, `atlas_de` (incl. A3 contrasts), `geneformer_axis`, **A2 embeddings** | Draft `METHOD.md` as pipeline stages; rationale skeleton |
| **P2 v0 + gate** | 04:00–05:30 | End-to-end run v0 + gate report | **OE control check** (single genes: known positives vs random; ≤0.1 credit). If it passes, OE on top-300 of v0 + 100 random (≈0.5 credit) | Ed's Claude reviews the gate numbers, leakage, J-compliance |
| **P3 integrate** | 05:30–07:30 | Plug in Harrish's `filters.py`; label-set tests; choose the shipping setting by the gate rule | `geneformer_oe.csv` into features; rerun | Ed approves the shipping setting |
| **P4 freeze + outputs** | 07:30–09:00 | **Pipeline frozen at 09:00.** Final run, report, auto example target | Figures for the video (feature importances, ablation, UMAP/axis) | Rationale from the report (≤½ page: data, bioFM, filters, ranking logic with numbers, example target) |
| **P5 deliver** | 09:00–11:00 | Reproducibility check (fresh clone, one command) | Demo-video assets | Demo video; final review; **upload by 11:00** (1 h buffer) |

**Credits:** Helical ≤0.6 (OE only); Amass 0 (rationale citations via the free connector only).

## 6. Rules (non-negotiable)

1. No per-gene manual edits. A decision about one gene must be a general rule (J1).
2. Evidence → labels only; features are atlas/model-derived (J2; enforced by the test).
3. Everything is reported, including negative results (the Geneformer ablation, the coverage ceiling) (J6 honesty).
4. The rationale only describes what the code did.
5. Post progress in `team/STATUS.md` at each phase boundary; Ed's Claude reviews every push and reports to Ed.

## 7. Parked (not before 09:00, and only if the gate says so)

A6 sub-state features beyond `atlas_expression` · A7 redundancy/dereplication (paralog penalty, mechanism diversity) · A8 same-donor eQTL · A9 hubs ·
A10 robustness · Amass label mining (rejected for now: low yield, fragile, safety-filter blocks).
