# METHOD (v2): how the pipeline works. **FINAL NUMBERS** (Ed's Claude, 07:05; from the final 20-seed gate 2474a74 and outputs 50e6887)

*The source for the submission-2 rationale. It describes the pipeline **as built**. Every number is filled from `outputs/gate_report.md` /
`outputs/report.md` / `outputs/filter_audit.csv` / `results/functional_check/`. Placeholders are `⟨…⟩` and are never filled by hand.
Governing docs: `NORTH_STAR.md` (THE ONE RULE), `JUDGE_NOTES.md`, STATUS codes JCUA / XXKF / EPMF.*

---

## One-sentence method
From the IBDverse ileal atlas we describe **every gene in the transcriptome** by how it behaves in fibroblasts, macrophages and monocytes across
healthy, uninflamed and inflamed Crohn's tissue, plus Geneformer's representation of it. We learn, from known IBD drug targets, what a real target
looks like **in that transcriptomic space**, and score every gene **out of fold**. Then we apply general, data-tested filters. Prior evidence is
used only as training labels, never as a scoring feature.

## Design principles (what changed from v1)
- **The transcriptome drives the score.** v1 was dominated by literature and Open Targets priors (judge: *"doesn't offer much on top of what open
  targets give you"*). v2 has no evidence features, no protein-class features and no hand tiers. The score is atlas + Geneformer only.
- **Novel genes compete on equal terms.** Every gene, known target or not, is scored by a model that never saw its label (out of fold, gene-family
  grouped), so known targets get no head start.
- **One rule for every choice (EPMF).** Default = the pre-registered plan or standard practice; change only if held-out importance-weighted
  recall@100 improves (paired 95% CI > 0). No thresholds tuned on results, no per-gene decisions.

## Stages (one command: `python pipeline/run.py`, config-driven, any atlas/disease)

| Stage | What it computes | Rubric |
|---|---|---|
| **S0 config** | Disease IDs (Crohn's MONDO_0005011, IBD MONDO_0005265), atlas, focus cell types, N, seeds | Ranking logic (J1) |
| **S1 universe** | **All atlas genes** (32,233), scored by one model. Training positives must be measured in the focus cells | Data use |
| **S2 features: transcriptome** | Donor-level pseudobulk DE for 7 focus states × {inflamed vs healthy, inflamed vs uninflamed, uninflamed vs healthy} (log2FC, z, replication); expression, detection and specificity; macrophage/monocyte ↔ fibroblast partner expression (continuous) | Data use |
| **S2 features: Geneformer** | (FM-1) pretrained gene embeddings (CZI 12L), PCA16/64 + in-fold similarity to training positives (self excluded); disease-axis association (Geneformer embedding of our cells, validated labels only) | Model use |
| **S3 labels** | Known IBD targets queried programmatically (Open Targets drug candidates: specific, non-agonist inhibitor, phase ≥2; majority of indications in the disease area; DepMap common-essentials excluded), graded approved 1.0 / ph3 0.8 / ph2 0.6: 48 known, 34 trainable (area share 0.4, chosen in nested CV). **Labels only, enforced by a circularity test** | Overlap, ranking quality |
| **S4 learner** | Positive-unlabelled bagged L2 logistic regression, sample weight = label grade, gene-family-grouped CV (PANTHER/HGNC), nested C; the **shipped score is out of fold** | Ranking logic |
| **S5 filters** | General rules from versioned public sources (Harrish): non-coding, MT, ribosomal, dissociation stress, Ig/TCR, chrY, common-essential, wrong direction (LoF → colitis), ambient RNA, inborn errors of immunity, MHC family, composition-driven change. **Remove-vs-flag decided by data:** a rule removes only if it doesn't hit known targets more often than chance (hypergeometric); otherwise it flags (rank kept, reason shown). Example: composition-driven change hits 28% of known targets vs 7% of genes (3.9×, p = 3×10⁻⁵), so it **flags** | Expression filter |
| **S6 validation** | Out-of-fold recall@100, importance-weighted recall (approved 3×, ph3 2×, ph2 1×) and AUPRC with 95% CIs over 20 seeds vs **random** and **two DE baselines**; with-vs-without-Geneformer ablation; old-vs-final production; after-filter recall; labelled-vs-novel counts; class mix | Ranking logic, model use |
| **S7 outputs** | `top_100.csv`; `ranking_full.csv` (+ flag/reason); `filter_audit.csv`; the **example target chosen by rule** (top-ranked unflagged non-label gene) | Example target |

## Results (filled from the outputs)
Final gate: 20 seeds, family-grouped out of fold, 48 known targets (34 trainable).

| Measure | Value |
|---|---|
| Held-out recall@100, production | **0.235 [0.175, 0.294]** |
| Importance-weighted recall@100 | 0.225 |
| DE baseline (pooled DESeq2 top 100) | 0.059 |
| Random | 0.007 |
| Shipped whole-transcriptome list, before → after S5 filters | 0.180 → **0.194** |
| Old design (annotation features) vs transcriptome design | 0.234 vs 0.235 (no cost) |
| Ship rule (production lower bound 0.175 > DE 0.059) | passes |

- **Ablations (paired, 20 seeds):**
  - Geneformer: Δ +0.010 [−0.059, +0.074]. No measurable gain.
  - Cross-talk: +0.125 [+0.028, +0.266] (19/20 seeds), so it's kept by the rule.
  - The IBD-mechanism layer (pathogenic-module association, disease-stage trajectory): −0.016 [−0.088, +0.059], so it's tested and not shipped.
- **Top 100:**
  - 10 known targets, 90 novel;
  - focus-cell expressed 81, elsewhere in the atlas 18 (flagged), not detected 1 (a flagged known target);
  - 99 ligands/receptors.
- **Filters:** 18,701 genes removed (none a known target); 8,288 flagged.
- **Functional coherence** (KEGG, hypergeometric vs focus-cell background, BH FDR):
  - KEGG IBD pathway (hsa05321): 8/46 members, **FDR 3×10⁻⁹**;
  - **88 pathways** enriched vs 28 for the DE baseline (whose KEGG IBD hit is 2/46, n.s.).

## How we used the foundation model (honest account; model use)
1. **Static gene embeddings (FM-1)** enter the learner, plus in-fold similarity to known targets.
2. **We tested whether Geneformer reads IBD in our cells:**
   - fine-tuned on our atlas to classify healthy vs inflamed cells, held-out AUROC 0.73 / 0.82 / 0.89 (fibroblasts / macrophages / monocytes);
   - the disease axis is validated by leave-one-donor-out.
3. **Pre-registered perturbation tests:** single-gene overexpression, zero-shot (FM-2) and fine-tuned (FM-4), asking whether known targets shift
   healthy cells toward inflamed more than random genes. **Both failed the pre-set rule** (best AUROC 0.60, p = 0.025 vs Bonferroni 0.0167), so
   perturbation scores were **not** used. Disease-context embeddings (FM-3) gave no gate gain and weren't shipped.
4. **The ablation:** removing all Geneformer features changes held-out recall by +0.010 [−0.059, +0.074]. We report it as measured, consistent with benchmarks showing
   that single-cell foundation models often don't beat simple baselines zero-shot (Kedzierska 2025; Ahlmann-Eltze 2025).

## Example target LILRB2 (selected by rule; rank 7; see `outputs/example_target.md`)
⟨Cell type(s) and expression; inflamed vs uninflamed vs healthy; partner cell; Geneformer evidence; out-of-fold rank and top feature
contributions; known biology and tractability, cited.⟩

## Honest limitations
- Known targets are mostly ligands/receptors, so the label set itself biases toward extracellular signalling. Broader IBD label sets (genetics,
  multi-target drugs) were tested and lowered held-out recall, so they weren't used.
- Targets acting mainly on T cells or epithelium are scored only from what focus cells show.
- Composition-driven genes (e.g. those rising because neutrophil-like monocytes expand, 2.5% → 31% of focus cells) are flagged, not removed, since
  recruitment is itself IBD biology.
- Transcript ≠ protein; ileal Crohn's only; uninflamed patients may be treated.
