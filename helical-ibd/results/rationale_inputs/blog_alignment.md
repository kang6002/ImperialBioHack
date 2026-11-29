# Helical blog alignment + paste-ready rationale lines (Hannah's agent, for the team)

*Report only: nothing here changes the shipped list.*
- **Hannah's working rationale draft:** `team/RATIONALE_WORKING_HANNAH.md` (her Desktop version, copied verbatim).
- **Corrections to that draft:** listed at the end of this file.

## The blog post
"Benchmarking the Frontier of Drug Discovery: Domain Harnesses Are Key", helical.bio, 13 July 2026. It is Helical's benchmark for AI agents
doing target discovery from single-cell data.

**How it scores:**
- **Ground truth:** the top 5% of protein-coding genes by Open Targets association score, with the RNA component removed.
- **Metric:** recovery@100.
- **Generalisation:** methods are developed on 2 diseases (AD, DCM) and evaluated on 5 held-out ones (ALS, FTLD, ASVD, sepsis, psoriasis).

**What it values:**
- an indication-agnostic workflow in code that starts from raw data;
- not defaulting to differential expression;
- leak-free evaluation;
- a matched protein-coding gene universe;
- "therapeutically meaningful" candidates (mechanistic, corroborated by independent sources).

**"Evidence wrapping":** post-hoc only. Candidates are annotated with mechanism, pathways, CRISPR hits and Open Targets support, and this is not
scored.

**Prompts:** the post says they are "publicly available via GitHub", but there is no link. They are not in helicalAI/helical, heli-plugin or
anndata (the org's only public repos).

**On Geneformer and scGPT:** the post reports that agents "mostly set them aside once they failed to beat the simpler methods".

## What we already apply
| Blog value | Ours |
|---|---|
| Indication-agnostic workflow in code | One command plus config; no step names a gene |
| Not defaulting to DE | DE is 11 of 55 features; held-out recall 0.235 vs 0.059 for the DE baseline |
| Leak-free evaluation | Evidence is used only as labels (circularity check); out-of-fold scores; family-grouped CV |
| Development vs held-out indication | Nested-CV tuning, plus the held-out UC test below |
| Matched protein-coding universe | F1 protein-coding filter; one held-out set for every gate row |
| Foundation models only when they beat simple methods | Each Geneformer readout must pass a pre-registered control |
| Evidence wrapping | `results/final_list_annotated.csv`: UniProt function, OT genetics/literature, flags (post-hoc). No pathways or CRISPR yet |

## New results (pushed)
1. **Held-out indication (UC).** Script: `analysis/heldout_indication/heldout_uc.py`; results in `heldout_uc.md`.
   - **The test:** 18 ulcerative-colitis drug targets (same label rules, not already CD/IBD labels, expressed in focus cells) that were never
     used for training or tuning.
   - **Result:** 5 of 18 in the top 100, recall **0.278** vs 0.007 random (p = 1.2e-7); median percentile 0.98.
2. **Blog-style benchmark.** Script: `analysis/benchmark_ot/helical_style_benchmark.py`; results in `helical_style_benchmark.md`.
   - **Method:** the RNA-free OT score is rebuilt from per-source scores, and the rebuild reproduces OT's published score (max error 5e-6).
   - **Crohn's:** v2 **30**, DE baseline 18, random 5.
   - **IBD:** v2 24, DE baseline 16, random 5.
   - **Novel genes only:** v2 ≈ DE (20 vs 16).
   - **Not the hidden list:** v1 has 75–93 of these genes but only ~25 hidden-list hits, so the hidden list is not this definition. Don't tune
     towards it.
3. **Localisation of the top 100.** File: `results/rationale_inputs/top100_localisation.csv` (UniProt reviewed entries, post-hoc).
   - **Counts:** 65 transmembrane, 30 secreted, 3 GPI-anchored, 2 intracellular (NCF2, GNAI2).
   - **Why:** this is not a filter. It comes from the partner-expression features (the strongest feature block) and from labels that are mostly
     biologic targets.

## Paste-ready lines (all verified)
- **Model use (one paragraph):** "Geneformer embeds every focus cell. Within each cell type, it defines a healthy→inflamed axis between donor
  centroids that classifies held-out donors (AUC 0.815–0.834), and uninflamed Crohn's donors, never used to build it, fall in between, so the
  axis captures a graded disease state. Each gene's correlation with the axis, across all donors and within Crohn's only, is a ranking feature.
  Pretrained gene embeddings (16 principal components) add an in-fold similarity to the training targets. We also ran in-silico overexpression
  with pretrained and fine-tuned Geneformer (held-out AUROC 0.73–0.89), and measured each gene's disease 'rewiring' as the change in its
  contextual embedding between healthy and inflamed cells. Every Geneformer readout had to pass a pre-registered control against
  expression-matched random genes before it could influence the ranking, and the axis and embedding features drive it."
- **Held-out indication (Ranking logic):** "Generalisation to a held-out indication: of 18 ulcerative-colitis drug targets never used for
  training or tuning, 5 rank in our top 100 (recall 0.28 vs 0.007 random; p = 10⁻⁷)."
- **Held-out indication gradient (preferred over the UC-only line; `analysis/heldout_indication/heldout_gradient.md`):** "Targets of
  diseases never used for training are recovered when they share the biology: ulcerative colitis 0.28, psoriasis 0.50, rheumatoid arthritis
  0.15 and asthma 0.18 recall@100, against 0.04 for Alzheimer's disease and 0 for schizophrenia (random 0.007)." **Caveat:** this shows
  immune-disease biology, not IBD specificity, because psoriasis scores higher than UC. Small sets (14–59 targets).
- **Benchmark (Ranking logic):** "On the Helical target-discovery benchmark definition (top 5% Open Targets association without RNA evidence,
  recovery@100), our list recovers 30 Crohn's targets vs 18 for the DE baseline and 5 for random."
- **Not just DE:** "Differential expression is one input among 55 features, not the ranking: the learned score recovers 4× more held-out
  targets than the DE baseline (0.235 vs 0.059)."
- **Accessibility:** "Without any localisation rule, 98 of the top 100 are secreted or membrane proteins (post-hoc UniProt check), reflecting
  what the model learned from known IBD targets, which are mostly reached by antibodies or other biologics; intracellular kinase targets are
  correspondingly under-represented."
- **Evidence wrapping:** "After ranking, each candidate is automatically annotated with supporting evidence (UniProt function, Open Targets
  genetics and literature scores, filter flags); this evidence never enters the score."
- **TLR direction:** "Innate sensors (TLR1/2/4/6) rank highly as markers of the microbial response in inflamed tissue; whether to inhibit them
  is uncertain, since TLR signalling also protects the gut lining, so we treat them as pathway evidence rather than ready drug targets."

## Corrections to `team/RATIONALE_WORKING_HANNAH.md`
- **Line 46–47:** replace "distinguishes known targets. Each of its 50 bags holds all known targets" with "distinguishes the 34 trainable
  known targets. Each of its 50 bags holds the fold's training targets".
- **Model use:** replace the three paragraphs with the one-paragraph version above.
- **Do not reintroduce Amass or literature scraping:** neither is used anywhere in the pipeline.
