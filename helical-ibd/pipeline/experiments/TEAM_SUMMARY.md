# La Presión | IBD target ranking: what we tested and what we learned

**Team decision: keep the [current top 100](../../outputs/top_100.csv).** Keep the original cross-talk features in the ranking. Use A3x (directional signalling) and A1x (biology versus protein class) to explain targets, not to reorder them. Partner information helped us recover known targets, but we could not show that the *identity* of each partner was responsible for that gain.

## What went into the submission?

We scored 32,233 genes using RNA measurements from ileal fibroblasts, macrophages and monocytes, plus Geneformer features. Known IBD drug targets supplied the training labels, not scoring features. The original cross-talk layer, **A5**, describes the strongest measured RNA signal among a gene’s known signalling partners. It does **not** require a ligand to rise in one cell type and its matching receptor to be expressed in another.

The submitted list contains 10 targets that meet our clinical label definition and 90 that do not. “Not labelled” does **not** mean “never studied.” The list is concentrated: 99 of 100 genes are annotated as ligands or receptors.

## Did A3x or A1x improve the ranking?

We hid whole gene families during training, then asked how many known targets returned to the top 100. The test covered 34 known targets among 14,262 focus-expressed genes. **Weighted recovery** gives more credit for approved and later-stage targets. Each comparison used the same 20 splits; they are not 20 independent patient cohorts.

| Version | What changed | Weighted recovery | Difference from current, percentage points (central 95% of splits) |
|---|---|---:|---:|
| Current: A5 | Use the strongest partner signal. | 22.50% | Reference |
| A3x only | Replace A5: require a ligand to rise in the sending cell type **and its own receptor** to be expressed in the receiving cell type. | 19.81% | −2.69 (−11.11 to +10.32) |
| A1x only | Score disease biology and protein class/location separately, then average their percentile ranks. | 24.81% | +2.31 (−9.44 to +13.15) |
| A3x + A1x | Combine directional biology with the separate protein score. | 27.31% | +4.81 (−6.53 to +14.81) |

**Why we didn’t switch:** the combined version had the highest average, but its advantage changed sign across splits. Without clinical-stage weighting, it recovered almost the same share as current (23.68% vs 23.53%). None met our advance rule for changing the ranking: the lower end of the paired range had to be above zero.

**What the experiments added:** A3x produced a broader alternative list (56 ligands/receptors rather than 99), but breadth did not translate into better recovery. A1x gives 92 of the submitted 100 a separate protein-class/location score. It tells us whether a protein resembles classes previously pursued for IBD, **not** whether a drug will work.

## Did the model need the *right* partners?

We repeated the original A5 test with 20 shuffled partner networks. Each gene kept the same number of partners, but about 91% of the pairs changed. We retrained on the same held-out families rather than just shuffling the final scores.

| Partner information given to the model | Weighted recovery |
|---|---:|
| No partner information | 7.78% |
| Shuffled partners, average | 21.23% |
| Real partners | 22.50% |

**Removing partner information hurt; swapping partners largely did not.** The real network beat the shuffled average by 1.27 percentage points (paired range −6.52 to +10.65). Five shuffled networks matched or beat the real one. Network membership or partner count may explain part of the benefit; this test cannot separate them. It also does not disprove any particular interaction.

## Other checks worth mentioning

- **Simple baselines:** on ordinary, unweighted recovery, current scored 23.5%, pooled differential expression 5.9%, and random selection 0.7%.
- **IBD mechanism features (A2x + A4x):** tracking inflammatory cell states across donors and expression changes from healthy to uninflamed to inflamed tissue did not reliably improve recovery. Neither entered the ranking.
- **Geneformer:** its representations are in the model, but removing them showed no measurable loss of target recovery. Zero-shot and fine-tuned overexpression tests failed their controls; perturbation scores were not used to rank genes.
- **Filters and functional coverage:** general filters removed 18,701 genes, none a clinical label. In the focus-expressed background, the submitted list contained 8 of 46 KEGG IBD-pathway genes versus 2 for the differential-expression baseline. That supports biological relevance, not drug efficacy.
- **Reproducibility:** the current top 100 reproduced in order. Repeating the A3x/A1x experiment reproduced all component scores and comparison metrics; the shuffled-partner test reproduced the original A5 inputs and real-network metrics on every split.

## What the team can say in the rationale

> Partner expression helped recover known IBD targets, but most of that benefit remained when partner identities were shuffled. We therefore use individual ligand–receptor pairs to illustrate biological hypotheses, not to claim they explain the ranking.

**Example: LILRB2, rank 7.** The original pipeline selected it before A3x was tested. In the directional analysis, HLA-F was its strongest qualifying fibroblast-to-myeloid partner: HLA-F RNA rose in inflamed versus healthy fibroblasts, and LILRB2 RNA was present in macrophages. That gives a specific hypothesis to test. It does not show the proteins interacted in the tissue, establish whether to activate or inhibit LILRB2, or explain why the original model ranked it seventh.

**Where to look:** [production method](../../METHOD.md) · [original validation](../../outputs/gate_report.md) · [functional check](../../results/functional_check/summary.csv) · [A3x/A1x results](layers/results/REPORT.md) · [scores for each submitted gene](layers/results/production_top100_components.csv) · [shuffled-partner results](partner_shuffle/results/REPORT.md) · [copy-ready rationale wording](layers/RATIONALE_INPUT.md).
