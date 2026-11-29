# Presentation script (5 slides, about 5 minutes)

**Deck:** https://claude.ai/artifact/WxT5J2GixL9syAAQbuHLVA. It is private until Hannah shares it from the page's Share menu.
Every number below is in the repo; the sources are listed at the end.

## 1. Cover: Learning what an IBD drug target looks like (~40 s)
- We're team la presión, on the Helical IBD track. The task is to rank the top 100 drug targets for ileal Crohn's from the IBDverse atlas with
  Geneformer.
- Our first submission leaned on Open Targets priors, and the judges said it added little beyond Open Targets. So we rebuilt from scratch.
- **Our answer:** don't hand-rank genes. Learn what a successful IBD target looks like in patients' own cells, then score every gene by that
  pattern.
- One command and one config file, with no gene named in the code. It runs unchanged on another atlas or disease.

## 2. Data and model use: every gene becomes 55 measured features (~1 min)
- **The atlas:** IBDverse terminal ileum, 300,000 cells from 343 donors (healthy, Crohn's uninflamed, Crohn's inflamed).
- **Focus cells:** fibroblasts, four macrophage states and two monocyte states. Monocytes replace macrophages in inflamed gut.
- **Pseudobulk per donor:** the donor is the replicate, so one patient's thousands of cells are never counted as independent evidence.
- **The 55 features:**
  - expression and specificity (11);
  - donor-level differential expression with replication (11);
  - ligand–receptor partner expression (5);
  - Geneformer (28).
- **Geneformer disease axis:** we embedded every focus cell and drew a healthy→inflamed axis per cell type. It classifies held-out donors (AUC
  0.82–0.83). Uninflamed donors, never used to build it, land in between, so it captures a graded disease state.
- **Gene embeddings:** Geneformer's pretrained gene embeddings give each gene a similarity to known targets.

## 3. Ranking logic and filters: learn the pattern, then score every gene (~1 min)
- **Labels:** one Open Targets query gives 48 known IBD drug targets (phase ≥ 2, specific, non-agonist, weighted by stage). Evidence is used
  only as labels; a circularity check stops the run if it leaks into the features.
- **Learner:** a positive-unlabelled bagged logistic regression learns which feature combination marks a known target. Unlabelled genes may be
  undiscovered targets, so none is treated as a true negative.
- **Out of fold:** cross-validation is grouped by gene family, so no gene is scored by a model that saw it or its paralogues.
- **Filters:** an expression threshold plus general public rules. A rule that hits known targets flags instead of removing. 18,701 genes
  removed, none a known target.

## 4. Validation: it finds targets it was never shown (~1 min 15 s)
- **Held-out recall@100:** 0.235 (8 of 34 hidden known targets), against 0.059 for the DE baseline and 0.007 for random. That's about 4× DE.
- **Helical's own benchmark** (top 5% of Open Targets associations without RNA evidence): 30 in our top 100, against 18 for DE and 5 for
  random.
- **Held-out diseases**, never used for training: UC 0.28, psoriasis 0.50, RA 0.15, asthma 0.18, against 0.04 for Alzheimer's and 0 for
  schizophrenia.
- **What it means:** the pipeline learned immune-disease target biology, not "highly expressed" or "druggable". Caveat: it is not
  IBD-specific, but these diseases share drugs (anti-TNF, anti-IL-23).
- **If asked about controls:** ribosomal genes sit far below known targets (percentile 0.77 vs 0.97), and 17 of the top 20 genes appear in
  every seed's top 100.

## 5. Example target: LILRB2, a myeloid brake our rule found (~1 min)
- **How it was chosen:** a rule in the code takes the top-ranked gene that is not a training label, has no filter flag, and has above-median
  atlas and Geneformer support. Ranks 1–6 were excluded (2 training targets; all 6 rise mainly from immune-cell influx), so the rule picked
  LILRB2 at rank 7.
- **Atlas evidence:** its ligand partners are among the most highly expressed in focus cells, and they rise in inflamed macrophages and
  fibroblasts.
- **Geneformer evidence:** its embedding sits close to known IBD drug targets.
- **Biology:** its ligand HLA-F rises in inflamed fibroblasts (z = 6.33), which suggests a fibroblast-to-macrophage brake.
- **Direction:** LILRB2 is an inhibitory receptor, so the therapy would activate it, not block it.
- **The list overall:** 90 of the top 100 are not training targets, and 98 of 100 are secreted or membrane proteins, reachable by biologics.
- **Close:** a general, validated pipeline that learns from the disease's own cells. Thank you.

## Q&A prep (honest answers)
- **"Does Geneformer actually help?"** Every Geneformer readout had to pass a pre-registered control or a held-out gain. The axis and
  embeddings drive the ranking. Removing them changes held-out recall by +0.01, which is not significant, and we report that. The
  overexpression and context-shift tests did not pass, so they were left out.
- **"Why so few JAK/IL-23 genes?"** They are intracellular or T-cell genes whose evidence is genetic, not myeloid expression. A gut-compartment
  layer and T-cell labels were tested; neither passed the held-out test.
- **"Is it IBD-specific?"** It learns immune-disease target biology; psoriasis and RA targets are recovered too. Gut-specific mechanisms
  (epithelial barrier, gut-homing integrins) are our main limitation.
- **"Why not just use Open Targets?"** Open Targets only supplies labels, scores are out of fold, and the circularity check enforces it.

## Sources
- **Held-out recall, DE baseline and controls:** `outputs/gate_report.md`
- **Held-out diseases:** `analysis/heldout_indication/heldout_gradient.md`
- **Helical benchmark:** `analysis/benchmark_ot/helical_style_benchmark.md`
- **Example target:** `outputs/example_target.md`
- **Filters:** `outputs/filter_audit.csv`
- **Seed stability:** `analysis/rank_stability/rank_stability.md`
- **Protein localisation:** `results/rationale_inputs/top100_localisation.csv`
- **Gut layer:** `analysis/gut_layer/gut_layer_test.md`
