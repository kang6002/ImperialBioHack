# Why these 100 IBD targets? Working notes

For the [combined list](top100_combined.csv), not the literature-only list. These are team notes, not the half-page submission text.

## For whoever writes the half-page rationale

- **The brief asks for** about half a page, judged on data use, model use, ranking logic, genes avoided and one example target (`../BRIEF.md`).
- **Where each part is in these notes:** data use and model use → "What we checked"; ranking logic → "How the evidence earns a place" and "The atlas-led entry rule"; genes avoided → "Direction can veto"; example target → TL1A (with INHBA as the atlas-led contrast).
- **Every number here was checked against** `../results/combined_submission_evidence.csv` and the files linked at the bottom. If the list is rebuilt, re-check ranks there before quoting them.
- **Do not claim:** that the knockout or overexpression runs support any single gene; that Geneformer predicts drug response; that our Open Targets comparisons predict the hidden score.
- **Existing half-page draft:** `rationale_draft.md` (has the pipeline flowchart). `rationale_v2_proposal.md` is older planning.

## Is the list ready?

**Yes for submission 1, once Ed has done his sanity check.** What has been checked on the exact upload file:

- **Format:** 100 rows, ranks 1–100, unique current protein-coding gene symbols.
- **Reproducible:** rebuilding from the committed inputs gives the same file; 5 of 5 regression tests pass.
- **Composition (updated Sat ~19:55):** 10 clinical, 74 genetics-led, 10 atlas-and-model-led (now #85–94), 6 knock-in hits (#95–100: ETV7, FTH1, CSF2RB, SRGN, CXCL10, SLAMF7, replacing FAP, NOTCH2, INPP5D, IL6ST, PTGIR, YES1). Ranks and counts quoted further down predate this change; the half-page text in `rationale_example.md` / `biological_rationale.pdf` is current. Knock-in rule: METHOD.md section D. Previously: 10 clinical, 80 genetics-led, 10 atlas-and-model-led; at most 10 genes per pathway group.
- **Exclusions:** no avoid-list, failed-trial, wrong-direction or broad-mechanism genes (NOD2, S1PR1, CXCL10 and CD52 are out).

**What is not established:** the hidden score. Our comparisons use Open Targets, which is also an input. The atlas-led genes are hypotheses about where a target is active, not evidence that blocking it helps. The list has not been uploaded.

## The biological idea

A gene that rises in an inflamed biopsy might **cause damage, protect against it, or simply mark the cells that have arrived**. Differential expression (DE) alone cannot tell those apart. We ask two different questions: *What human evidence suggests that changing this target could help?* And *where in the inflamed gut might it act?*

Hannah’s terminal-ileum atlas gives us that second piece. In inflamed Crohn’s, CXCL9/10-positive inflammatory macrophages averaged **2.40%** of each donor’s sampled myeloid and stromal cells, versus **0.54%** in healthy donors. These are atlas proportions, not a fourfold increase in absolute tissue cell counts. The macrophages express both parts of IL-23: IL23A at 29 and IL12B at 63 counts per million. That explains why **IL23R is #3** despite low receptor expression in the focus cells: the macrophage makes the signal; the drug can act on the cell receiving it. Icotrokinra directly targets that receptor.

## How the evidence earns a place

| Places | What earns them | Why |
|---|---|---|
| 1–10: clinical | A specific inhibitory IBD programme at phase 3 or beyond, with a link to focus cells or their signal. | Patient evidence takes precedence over how much the transcript changes. Phase 3 means tested, not proven effective. |
| 11–90: genetics | Human IBD genetic evidence plus either clinical-grade druggability or a known immune/stromal role and at least predicted druggability. | A risk locus can point to a disease mechanism, but it need not identify the causal gene or tell us to inhibit it. We removed 20 nominated genes without convincing supporting biology rather than keep them on genetics alone. |
| 91–100: atlas and model | Replicated upregulation **and** association with Geneformer’s disease axis in the **same** fibroblast or macrophage state, plus clinical-grade druggability. **No prior IBD evidence is required.** | A strong signal in one cell type cannot rescue a weak result in another. All ten were absent from the literature top 100; two (FCGR3A, CASP1) have no IBD genetics and almost no prior IBD association. |

The clinical/genetic evidence comes chiefly from Open Targets, IBDverse eQTLs and ClinicalTrials.gov. The Amass review corroborated selected trial mappings, including three anti-TL1A programmes; it was **not** a separate score. Hannah’s data determine membership in the last section and can add at most 0.05 to a gene’s score *within* its section.

## Two genes that show why we need both approaches

**TL1A (TNFSF15), #4 — why not just rank by DE?** TL1A is a cytokine that signals through DR3. It has strong human IBD genetics (0.994 on our 0–1 evidence scale). In our atlas it is expressed in inflamed fibroblasts, but its modest rise in CD163-high macrophages (log₂ fold change +0.48) did **not** replicate. The strongest argument for blockade comes instead from people: in the [randomised phase 2 tulisokibart trial](https://pubmed.ncbi.nlm.nih.gov/39321363/), week-12 remission was 26% versus 1% with placebo in the primary cohort of 135 patients with ulcerative colitis. That supports the direction of intervention in UC; it is not proof of benefit in ileal Crohn’s or fibrosis.

**INHBA, #94 — what did Hannah’s analysis actually add?** INHBA encodes a subunit of activin A, a signal relevant to tissue repair and remodelling. It missed the literature top 100. In fibroblasts its expression was about **4.5-fold higher** in inflamed Crohn’s than in healthy tissue (log₂ fold change +2.16; adjusted p = 2.1 × 10⁻⁹). The increase appeared in both cohorts. Expression also tracked the fibroblast disease axis, including among Crohn’s donors alone (partial Spearman ρ = 0.51). That makes it worth investigating in diseased stroma; it does **not** tell us whether blockade would limit scarring or impair repair.

## What we checked — and what we cannot claim

- **Donors, not cells, are the replicates.** The atlas contains 343 donors. DESeq2 compares counts pooled by donor and cell type, adjusting for cohort, sex, age in decades and usually cell count. For the model-led places we require pooled adjusted p < 0.05 and a positive effect with nominal p < 0.1 in each cohort.
- **Geneformer measures disease state, not drug response.** Embeddings of 69,005 focus cells separate held-out healthy from inflamed donors (AUC 0.82–0.83 across the three scored cell types). To nominate genes we require partial ρ ≥ 0.30 and q < 0.05, with a positive association at q < 0.05 within Crohn’s too. Those gene associations use the full-data axis, not an independent validation cohort. The deletion pilot failed to separate controls; the later set-level overexpression check was not a per-gene result. Neither earned ranking points.
- **Direction can veto a compelling signal.** NOD2 is a Crohn’s risk gene, but major risk variants impair its function; that is not a reason to block it. S100A8/9 mark inflammation but are not selected simply for being abundant. CXCL10 was excluded because its antibody [missed the primary endpoint in phase 2b UC](https://pubmed.ncbi.nlm.nih.gov/26721935/), not because blockade was shown to be harmful.
- **The trade-off is measurable.** Compared with our local simple DE top 100, we cover 12 vs 6 curated pathway groups, recover 10 vs 1 targets annotated with a specific phase ≥3 IBD programme, and include 0 vs 1 avoid-list genes. Compared with the literature list, Open Targets top-100 overlap falls from 51 to 40. That is the price of giving cell-state evidence a vote; neither comparison predicts the hidden leaderboard score.

## The atlas-led entry rule

**A gene needs no prior IBD evidence if the atlas and the model agree on it in the same cell type.** Every gene in places 91–100 passes all four tests:

1. **Reproducible:** higher in inflamed than healthy tissue in both cohorts (pooled adjusted p < 0.05).
2. **Model-supported:** tracks Geneformer’s disease axis in that same cell type (ρ ≥ 0.30, q < 0.05), and still does within Crohn’s donors alone.
3. **Actionable:** clinical-grade druggability.
4. **Not vetoed:** none of the safety, failed-trial, wrong-direction or broad-immunosuppression exclusions applied to the rest of the list.

**Why this is enough:** tests 1 and 2 are different kinds of evidence (expression in one gene versus the whole-cell state learned by the model), and requiring both in one cell type removes genes that are merely abundant or inflamed-by-association. **Why it is not more:** both use the same donors, so the rule shows where a gene is active, not that blocking it helps. That is why these genes rank after the clinical and genetic sections.

Applied without a prior-evidence floor, the rule returns two genes with no IBD genetics and an Open Targets score of 0.10 or below: FCGR3A and CASP1 (#99, #100). They displace the two lowest-scoring genetics-led entries. Their numbers are in the [evidence table](../results/combined_submission_evidence.csv).

## Are we giving Hannah’s results enough weight?

**For first-submission membership: yes. For ordering: we are conservative.** Of the 25 genes absent from our literature top 100, ten entered through Hannah’s section. For eight that means *new to this list*, not newly discovered IBD biology: IL1B and JAK3, for example, are familiar immune targets. The rule above also admits two genes with almost no prior IBD association. The more distinctive result is the biology we can localise to a particular cell state, such as INHBA in inflamed fibroblasts. Five genetics-led targets already pass the same cell-state tests in our top 25: CD40, OSMR, PRKCB, CCR1 and IL7R.

| Sensitivity check (same inputs and exclusions) | Effect on the 100 genes | Effect on their order |
|---|---|---|
| Reserve 15 rather than 10 model-led places; change nothing else | No change | Two of the five above (CCR1, IL7R) move **down** from the top 25 into the final section. |
| Set the within-section atlas bonus to zero; retain the model-led entry rule | One swap (TNFRSF4 in, YES1 out) | 68 genes change rank; median absolute change is 2 places, maximum 16. |

**Recommendation:** for submission 2, test letting the best-supported model-led targets compete with lower-ranked genetics-led genes, rather than expanding a quota or raising the bonus for every expression signal. Two candidates to review are PDE4B in CD163-high macrophages and INHBA in fibroblasts (within-Crohn’s ρ = 0.60 and 0.51). They sit at #95 and #94 because of section order, not because their cell-state evidence is weak. Before promoting either, look for evidence independent of this atlas that changing the target in the proposed direction helps; DE and Geneformer use the same donors.

**Where to check the numbers:** [per-target ranking evidence](../results/combined_submission_evidence.csv) · [donor proportions](../results/abundance.csv) · [cell-type expression](../results/celltype_cpm.csv) · [disease-axis validation](../results/axis_validation.csv) · [clinical programmes](../results/recent_clinical.csv) · [baseline audit](../analysis/audit_combined.py) · [exact ranking rules](../METHOD.md).
