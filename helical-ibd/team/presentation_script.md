# Presentation script (5 slides, about 5 minutes): follows the biological rationale

**Deck:** https://claude.ai/artifact/WxT5J2GixL9syAAQbuHLVA. It is private until Hannah shares it from the page's Share menu.

## 1. Pipeline overview (~45 s)
- We're team la presión on the Helical IBD track. The task is to rank the top 100 drug targets for ileal Crohn's from the IBDverse atlas, using
  Geneformer.
- We built a pipeline, not a hand-made ranking. It has six steps:
  1. build a gene universe;
  2. pseudobulk counts per donor;
  3. compute atlas and Geneformer features;
  4. take known-target labels from an Open Targets query;
  5. score every gene out of fold;
  6. apply general filters and validate on held-out known targets.
- No step names an individual gene, so the pipeline is replicable and scales to any high-throughput single-cell atlas.

## 2. Data use and model use (~1 min)
- **Partner expression:** every gene gets the focus-cell expression of its OmniPath ligand–receptor partners, because a target often acts on a
  neighbouring cell.
- **Labels:** one Open Targets query (Crohn's + IBD). A gene counts as a known target if a drug acting on it:
  - reached phase ≥ 2;
  - hits ≤ 3 targets;
  - is not an agonist;
  - was developed mainly for this disease area.

  That gives 48 known targets, weighted 1.0 / 0.8 / 0.6 for approved, phase 3 and phase 2.
- **Disease axis:** Geneformer embeds every focus cell. A healthy→inflamed axis between donor centroids in each cell type classifies held-out
  donors (AUC 0.815–0.834).
- **Gene embeddings:** pretrained gene embeddings (16 PCs) add an in-fold similarity to the training targets, so a gene's own label never helps
  it.
- **Also run:** in-silico overexpression with fine-tuned Geneformer (held-out AUROC 0.73–0.89), and each gene's disease "rewiring" (the change
  in its contextual embedding between healthy and inflamed cells).

## 3. Ranking logic (~1 min 15 s)
- **The 55 features per gene:**
  - expression and specificity (11);
  - differential expression and its replication across cohorts (11);
  - ligand–receptor partner expression (5);
  - Geneformer (28).
- **Circularity check:** evidence is used only as labels. The check stops the run if evidence ever becomes a feature.
- **Learner:** a positive-unlabelled bagged logistic regression learns which combination of the 55 features distinguishes the 34 trainable known
  targets. Each of its 50 bags holds the fold's training targets plus 10× as many unlabelled genes, since unlabelled genes include
  undiscovered targets.
- **Scoring:** every gene is scored by how closely its profile resembles the known targets'. Novel genes rank highly when they look like known
  targets in our data but are not yet labelled.
- **Cross-validation** is grouped by PANTHER gene family, so recall measures discovery of new families, not recognition of paralogues.
- **Validation** (34 held-out targets, 14,262 genes, 20 seeds), recall@100:
  - this pipeline: 0.235;
  - DE baseline: 0.059;
  - random: 0.007.

  That's about 4× the DE baseline.

## 4. Expression filtering (~45 s)
- **Self-calibrating rules:** the filters are general rules that calibrate themselves on each disease's known targets. If a rule's hits are
  enriched for known targets, it only flags those genes instead of removing them.
- **Expression threshold:** genes below 10 CPM and 5% detection in every focus cell type are removed. A target we can't see in
  disease-relevant cells has no evidence behind it.
- **Removed by class:** non-coding, mitochondrial, ribosomal, Ig/TCR, Y-chromosome, MHC and common-essential genes (artefacts, or unsafe to
  target).
- **What the model learned:** most known IBD drug targets are extracellular signalling proteins (cytokines, receptors, integrins). The model
  learned to favour this class, so our top 100 is dominated by ligands and receptors.

## 5. Example target: LILRB2 (~1 min)
- **How it was chosen:** it is the highest-ranked gene that is not a known IBD drug target, passes every filter check, and has above-median
  support from both our atlas data and Geneformer. That is rank 7, picked by a rule in code, not by hand.
- **Atlas and biology:** its ligand HLA-F rises in inflamed fibroblasts, while LILRB2 is expressed in macrophages. This suggests a
  fibroblast-to-macrophage inhibitory signal, a hypothesis to test.
- **Geneformer:** its embedding is similar to those of known IBD drug targets.
- **Direction:** it is an inhibitory receptor, so the therapeutic direction is agonism, not blockade.
- **Close:** a general pipeline that learns from the disease's own cells, validated on held-out targets. Thank you.

## Q&A prep (honest answers)
- **"Does Geneformer actually help?"** The disease axis and gene embeddings are in the ranking. Removing them changes held-out recall by +0.01,
  which is not significant, and we report that. The overexpression and rewiring analyses were run but did not pass our pre-registered
  controls, so they are not in the ranking.
- **"Where did the labels come from?"** Only the Open Targets query. Scores are out of fold, and a circularity check stops the run if evidence
  becomes a feature.
- **"What are the limitations?"** Features are measured in myeloid and stromal cells. So gut-specific mechanisms (epithelial barrier,
  gut-homing integrins) and intracellular kinases are under-represented.

## Sources
- **Validation:** `outputs/gate_report.md`
- **Example target:** `outputs/example_target.md`
- **Filters:** `outputs/filter_audit.csv`
- **Geneformer axis:** `archive/v1/helical-ibd/results/axis_validation.csv`
- **Fine-tuned Geneformer:** `results/fm4/fm4_oe_summary.csv`
