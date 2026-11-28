# Why these 100 IBD targets? Working notes

For the [combined list](top100_combined.csv), not the literature-only list. These are team notes, not the half-page submission text.

## The biological idea

A gene that rises in an inflamed biopsy might **cause damage, protect against it, or simply mark the cells that have arrived**. Differential expression (DE) alone cannot tell those apart. We ask two different questions: *What human evidence suggests that changing this target could help?* And *where in the inflamed gut might it act?*

Hannah’s terminal-ileum atlas gives us that second piece. In inflamed Crohn’s, CXCL9/10-positive inflammatory macrophages averaged **2.40%** of each donor’s sampled myeloid and stromal cells, versus **0.54%** in healthy donors. These are atlas proportions, not a fourfold increase in absolute tissue cell counts. The macrophages express both parts of IL-23: IL23A at 29 and IL12B at 63 counts per million. That explains why **IL23R is #3** despite low receptor expression in the focus cells: the macrophage makes the signal; the drug can act on the cell receiving it. Icotrokinra directly targets that receptor.

## How the evidence earns a place

| Places | What earns them | Why |
|---|---|---|
| 1–10: clinical | A specific inhibitory IBD programme at phase 3 or beyond, with a link to focus cells or their signal. | Patient evidence takes precedence over how much the transcript changes. Phase 3 means tested, not proven effective. |
| 11–90: genetics | Human IBD genetic evidence plus either clinical-grade druggability or a known immune/stromal role and at least predicted druggability. | A risk locus can point to a disease mechanism, but it need not identify the causal gene or tell us to inhibit it. We removed 20 nominated genes without convincing supporting biology rather than keep them on genetics alone. |
| 91–100: atlas and model | Replicated upregulation **and** association with Geneformer’s disease axis in the **same** fibroblast or macrophage state, plus druggability and prior IBD evidence. | A strong signal in one cell type cannot rescue a weak result in another. Seven of these ten were absent from the literature top 100. |

The clinical/genetic evidence comes chiefly from Open Targets, IBDverse eQTLs and ClinicalTrials.gov. The Amass review corroborated selected trial mappings, including three anti-TL1A programmes; it was **not** a separate score. Hannah’s data determine membership in the last section and can add at most 0.05 to a gene’s score *within* its section.

## Two genes that show why we need both approaches

**TL1A (TNFSF15), #4 — why not just rank by DE?** TL1A is a cytokine that signals through DR3. It has strong human IBD genetics (0.994 on our 0–1 evidence scale). In our atlas it is expressed in inflamed fibroblasts, but its modest rise in CD163-high macrophages (log₂ fold change +0.48) did **not** replicate. The strongest argument for blockade comes instead from people: in the [randomised phase 2 tulisokibart trial](https://pubmed.ncbi.nlm.nih.gov/39321363/), week-12 remission was 26% versus 1% with placebo in the primary cohort of 135 patients with ulcerative colitis. That supports the direction of intervention in UC; it is not proof of benefit in ileal Crohn’s or fibrosis.

**INHBA, #96 — what did Hannah’s analysis actually add?** INHBA encodes a subunit of activin A, a signal relevant to tissue repair and remodelling. It missed the literature top 100. In fibroblasts its expression was about **4.5-fold higher** in inflamed Crohn’s than in healthy tissue (log₂ fold change +2.16; adjusted p = 2.1 × 10⁻⁹). The increase appeared in both cohorts. Expression also tracked the fibroblast disease axis, including among Crohn’s donors alone (partial Spearman ρ = 0.51). That makes it worth investigating in diseased stroma; it does **not** tell us whether blockade would limit scarring or impair repair.

## What we checked — and what we cannot claim

- **Donors, not cells, are the replicates.** The atlas contains 343 donors. DESeq2 compares counts pooled by donor and cell type, adjusting for cohort, sex, age in decades and usually cell count. For the model-led places we require pooled adjusted p < 0.05 and a positive effect with nominal p < 0.1 in each cohort.
- **Geneformer measures disease state, not drug response.** Embeddings of 69,005 focus cells separate held-out healthy from inflamed donors (AUC 0.82–0.83 across the three scored cell types). To nominate genes we require partial ρ ≥ 0.30 and q < 0.05, with a positive association at q < 0.05 within Crohn’s too. Those gene associations use the full-data axis, not an independent validation cohort. The deletion pilot failed to separate controls; the later set-level overexpression check was not a per-gene result. Neither earned ranking points.
- **Direction can veto a compelling signal.** NOD2 is a Crohn’s risk gene, but major risk variants impair its function; that is not a reason to block it. S100A8/9 mark inflammation but are not selected simply for being abundant. CXCL10 was excluded because its antibody [missed the primary endpoint in phase 2b UC](https://pubmed.ncbi.nlm.nih.gov/26721935/), not because blockade was shown to be harmful.
- **The trade-off is measurable.** Compared with our local simple DE top 100, we cover 12 vs 6 curated pathway groups, recover 10 vs 1 targets annotated with a specific phase ≥3 IBD programme, and include 0 vs 1 avoid-list genes. Compared with the literature list, Open Targets top-100 overlap falls from 51 to 40. That is the price of giving cell-state evidence a vote; neither comparison predicts the hidden leaderboard score.

**Where to check the numbers:** [per-target ranking evidence](../results/combined_submission_evidence.csv) · [donor proportions](../results/abundance.csv) · [cell-type expression](../results/celltype_cpm.csv) · [disease-axis validation](../results/axis_validation.csv) · [clinical programmes](../results/recent_clinical.csv) · [baseline audit](../analysis/audit_combined.py) · [exact ranking rules](../METHOD.md).
