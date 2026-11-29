# METHOD (v2): how the pipeline works. **DRAFT** (Ed's Claude, 01:50)

*Source for the submission-2 rationale and video. It describes the pipeline **as built**. Every number comes from `outputs/report.md` /
`outputs/gate_report.md`; placeholders are `⟨…⟩` and get filled from those files, never by hand. Sections marked ⏳ describe stages not yet built
and are removed if the stage doesn't ship. Governing docs: `NORTH_STAR.md` (marking-criteria priority), `BUILD_PLAN.md` (stages S0–S7),
`PRINCIPLES.md`, `JUDGE_NOTES.md`.*

---

## One-sentence method
We learn, from known IBD drug targets, what a successful target looks like **in this atlas's fibroblasts, macrophages and monocytes and in
Geneformer's representation of genes**, then score every gene by that pattern, out of fold, with general rules for filtering. Prior evidence is
used only as training labels, never as a scoring feature.

## Stages (all genes, one command, config-driven)

| Stage | What it computes | Rubric |
|---|---|---|
| **S0 config** | Disease IDs (Crohn's MONDO_0005011, IBD MONDO_0005265), atlas, focus cell types, N, seeds. The same code runs for any disease or atlas. | Ranking logic (J1) |
| **S1 universe** | Every atlas gene. Bucket 1 = expressed in a focus cell type (≥10 CPM or ≥5% detection, all or inflamed donors): ⟨n⟩ genes. Bucket-2 genes reach the output only through a ligand/receptor partner in bucket 1. | Data use, expression filter |
| **S2 features** | **Atlas:** donor-level pseudobulk DE (healthy / uninflamed / inflamed; 7 focus states), expression, detection, specificity, macrophage/monocyte↔fibroblast ligand–receptor cross-talk. **Geneformer:** (FM-1) Geneformer's *pretrained* gene representations, learned from ~30M cells without disease labels (the model isn't run on our cells here); (FM-2) ⏳ single-gene overexpression in our healthy focus cells, read out as the shift toward the inflamed state per cell type (**where the model reads our IBD cells**); the disease-axis association (Geneformer embedding of our cells, validated labels only). **Protein class:** systematic HGNC gene groups / GO-slim, location, ubiquity. **No disease-evidence features** (enforced by a test). | Data use, model use |
| **S3 labels** | Known IBD targets queried programmatically (Open Targets drug candidates: specific inhibitor, phase ≥2), graded approved 1.0 / phase 3 0.8 / phase 2 0.6: ⟨n⟩ trainable in bucket 1. Everything else is unlabelled. | Overlap, ranking quality |
| **S4 learner** | Positive-unlabelled bagged L2 logistic regression (⟨50⟩ bags), sample weights = label grades, **gene-family-grouped 5-fold CV**; every gene receives an **out-of-fold** score from a model that never saw its label. | Ranking logic |
| **S5 filters** | General rules with stated reasons (Harrish): ⟨technical genes, essentiality, direction of effect, …⟩. Removed genes are listed with their reason. | Expression filter |
| **S6 validation** | Out-of-fold recall@100, importance-weighted recall (approved 3×, ph3 2×, ph2 1×) and AUPRC with 95% CIs over 20 seeds vs **random** and the **DE baseline**; with-vs-without-Geneformer ablation; coverage ceiling; controls; rank stability; pathway coverage. | Ranking logic, model use, functional |
| **S7 outputs** | `top_N.csv`; report; the **example target chosen by rule** (top-ranked non-training gene passing all filters, with above-median atlas *and* Geneformer contributions). | Example target |

## Results (filled from the gate report)
- **Held-out recall@100:** ⟨x⟩% [CI] vs DE baseline ⟨y⟩% and random ⟨0.7⟩%. Importance-weighted ⟨…⟩.
- **Geneformer ablation:** without Geneformer features, recall@100 ⟨…⟩, i.e. Geneformer contributes ⟨Δ⟩. *Reported whatever it shows.*
- **Atlas ablation:** protein class alone ⟨…⟩ vs + atlas ⟨…⟩, i.e. our data decides *which* druggable genes matter in IBD.
- **Coverage ceiling:** 0.70 of known targets are expressed in focus cells (the rest act on T cells or epithelium and can't be scored from these
  cells).
- **Functional coherence:** top-100 pathway coverage ⟨…⟩; module concentration ⟨…⟩.

## Example target ⟨gene⟩ (selected by rule)
⟨Cell type(s) and expression; disease stage (inflamed vs uninflamed vs healthy); partner cell / ligand–receptor; Geneformer evidence (embedding
neighbourhood, overexpression shift); out-of-fold rank and feature contributions; known biology and tractability, cited.⟩

## Honest limitations (keep in the rationale)
- Targets acting mainly on T cells or epithelium (e.g. IL23R, S1PR1, CCR9) aren't expressed in the focus cells, so they're scored only via
  partners or not at all.
- Known targets are mostly cytokines, receptors and kinases, so "novel" hits are mostly new genes in familiar classes.
- Single-cell foundation models often don't beat simple baselines zero-shot (Kedzierska 2025; Ahlmann-Eltze 2025). Hence the ablation decides
  their weight.
- Transcript ≠ protein; in-silico perturbation is a hypothesis; ileal Crohn's only; uninflamed patients may be treated.

## How this differs from v1 (for the rationale's ranking-logic paragraph)
v1 ranked genes by hand-built tiers over Open Targets evidence. v2 learns one scoring function from our atlas and Geneformer features, uses
evidence only as labels, validates out of fold against the DE baseline, and applies only general rules. No gene is placed by hand.
