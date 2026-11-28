# Helical Track Pipeline Plan

Nov 28, 2026 · Kang

Goal: a ranked top-100 list of IBD (ileal Crohn's) drug targets in fibroblasts and macrophages, with the final submission due Sunday 12:00.

> Companion to [WORKFLOW.md](WORKFLOW.md), which a teammate wrote for the same pipeline. Agents: see "Reviewing the plans" in the repo-root [CLAUDE.md](../CLAUDE.md).

## At a glance

Two input streams, one shortlist, two scoring layers (filters, then weighted score).

```mermaid
flowchart LR
  subgraph A["Lane A: our data"]
    A1["A1 Pseudobulk DE"] --> A2["A2 Disease-axis score<br/>(Helical embeddings)"]
  end
  subgraph B["Lane B: prior knowledge"]
    B1["B1 Known IBD targets<br/>(Amass)"]
    B2["B2 Genetics<br/>(Open Targets + GWAS)"]
  end
  A2 --> S["A3 Shortlist ~300 genes"]
  B1 --> S
  B2 --> S
  S --> KO["A4 Knockout screen<br/>(Helical)"]
  S --> B34["B3 Druggability + safety<br/>B4 Literature"]
  KO --> M["Gene × evidence matrix"]
  B34 --> M
  B1 --> M
  B2 --> M
  N["Novel angles"] -.-> M
  M --> F["Filters"] --> R["Weighted score + rank"] --> T["Top 100 + rationale"]
  style N stroke-dasharray: 5 5
```

Lane B's known targets enter the matrix even when they aren't differentially expressed in our cells. Novel angles (dashed) join once the core pipeline works.

## What we're optimising for

Half the score is matching a hidden list of targets that already have evidence behind them, so well-supported targets go at the top and novel picks go lower.

| Score component | Points | What it means for us |
| --- | --- | --- |
| Hit recovery | 35 | Overlap with known IBD targets (genetic, clinical, experimental evidence). Known targets not DE in our cells must still get in. |
| Ranking quality | 15 | Most confident targets at ranks 1–30; filter out genes that don't belong. |
| Functional score | 25 | Cover the breadth of IBD biology, not 40 interferon genes. Cap each pathway. |
| Biological rationale | 25 | Half a page: data use, model use, ranking logic, genes we avoided, one example target. |

**Placement rule:** ranks 1–~70 are targets with existing evidence that our data also backs. Ranks ~70–100 are novel, data-driven picks. The example target in the rationale is where novelty earns credit.

We get two submissions and the better score counts. Our method must beat the DE baseline already on the leaderboard.

## The pipeline, step by step

Two lanes run in parallel and fill one gene × evidence matrix. Nothing is cut early by a funnel: filters and weights decide the order, so a known target with no DE signal still makes it in.

### Step 1 — Gene universe and cleaning

- **Universe (~10k genes):** genes detected in ≥5% of cells in any fibroblast, macrophage or monocyte label, plus every known target and GWAS gene from Lane B.
- Remove mitochondrial, ribosomal, immunoglobulin, HLA, lncRNA and dissociation-stress genes, plus sex-chromosome genes (XIST, RPS4Y1).
- Remove contamination: any gene more than 10× higher in another lineage than in the focus cells (e.g. IGHG1 in macrophages).
- **Flag, don't remove,** housekeeping genes: those expressed evenly across all 8 lineages get a small penalty in Step 4, so broadly expressed targets like JAK1 survive.

### Lane A — Our data: what changes, and what blocking does

**A1. Pseudobulk DE** (done; upgrades to add)

- Sum raw counts per donor × cell group. Minimum 10 cells per donor for fibroblasts (median is only 12) and 20 for myeloid cells.
- DESeq2 with covariates sex + age bin (CD patients are younger than controls).
- Contrasts: inflamed vs healthy, **uninflamed vs healthy** (early drivers) and inflamed vs uninflamed.
- Replication: keep a gene's DE signal only if significant in both the Discovery and Replication cohorts.

**A2. Disease-axis score** (Helical, ~0.8 credits)

- Embed all 69k focus cells with gf-12L-40M-i2048-CZI-CellxGene.
- Axis = line from the healthy average to the inflamed average; each cell scores 0 (healthy-like) to 1 (inflamed-like).
- Associate genes with the axis **per donor** (donor-mean axis score vs pseudobulk expression), not per cell, to avoid pseudoreplication. This shares one column with DE because the two overlap.

**A3. Shortlist (~300 genes)**

- Top genes by DE + axis, plus every Lane B known target and GWAS gene expressed in the focus cells.
- Plus ~50 random expression-matched genes as controls.
- The shortlist is passed to Lane B for the slow lookups (B3, B4).

**A4. In silico knockout screen** (Helical; get a cost quote first)

- Knock out each shortlisted gene in ~200 inflamed cells **that express it**, and re-embed.
- Score = shift back along the axis toward healthy, relative to the random-gene controls. Count it as a hit only if it beats them.
- Positive controls TNF, OSMR and IL1B should score well; if they don't, the screen isn't working.
- All perturbed cells in **one dataset, one job** (~60k cells, ~1 credit).

### Lane B — Prior knowledge, run in parallel from the start

**B1. Known IBD drug targets** (Amass)

- TrialCore: Crohn's/IBD interventional trials, phase 2–4 → linked drugs in DrugCore → target genes.
- Record the highest clinical stage and the number of trials per gene.
- Sanity check: TNF, IL23A, ITGA4, JAK1 and S1PR1 must appear.

**B2. Human genetics** (Open Targets, free)

- Open Targets Crohn's genetic association score, plus genes at IBD GWAS loci.
- Note the direction: does the risk allele raise or lower the gene's function? Risk from loss of function means an agonist, not a blocker.

**B3. Safety and druggability** (Amass GeneCore)

- Look up the ~500 genes that could reach the top 100 (shortlist + known targets), not the whole universe: at 60 requests/min, 10k genes would take about 3 hours.
- Fields: isDruggable, targetClass, tractability (surface? secreted?), isEssential, hasSafetyLiabilities, LOEUF constraint. This replaces a separate structural database search.

**B4. Literature support** (Amass BiomedCore)

- Hit counts for "GENE + Crohn's" on the shortlist only, log-transformed (raw counts reward famous genes).
- Mainly used to find each candidate's function and to write up the example target (e.g. OSMR).

### Step 2 — Gene × evidence matrix

One row per gene. Columns: DE + axis, knockout score, genetics, clinical stage, literature, druggability, safety, novel angles (added later). Blank cells are fine.

### Step 3 — Filters

| Type | Rule |
| --- | --- |
| Remove | Essential genes (toxic to hit) |
| Remove | Protective genes whose loss causes IBD (IL10, IL10RA/B) |
| Set aside | Down in inflamed + protective genetics: listed as agonist ideas, not ranked |
| Penalise ×0.7 | Not druggable |
| Penalise ×0.8 | Safety liability or very low LOEUF |
| Small penalty | Housekeeping flag (expressed everywhere, not disease-specific) |

### Step 4 — Score and rank

Rank-normalise each column to 0–1, take the weighted sum, apply the penalties, then sort.

| Input | Weight | Note |
| --- | --- | --- |
| DE (replicated) + axis score | 0.25 | One combined column; they overlap |
| Knockout score | 0.20 | 0 until A4 runs; its weight goes to DE for submission 1 |
| Genetics | 0.25 | Open Targets + GWAS |
| Clinical stage | 0.15 | Capped so trial counts don't set the order at the top; check it's allowed |
| Novel angles | 0.10 | 0 until built (see Novel angles); weight goes to DE meanwhile |
| Literature | 0.05 | Log hit counts, tiebreaker only |

- **Pathway cap:** at most ~10 genes per pathway, so the list covers TNF, IL-23, JAK–STAT, IL-1, OSM, trafficking and fibrosis.
- **Self-check:** with clinical and literature weights set to 0, count how many approved IBD drug targets the ranking still recovers. Report that number in the rationale.

### Step 5 — Deliver

- Top-100 CSV (rank, gene) plus a half-page rationale with one worked example target (e.g. OSMR).
- **Submission 1 (Sat evening):** Lane B + DE, no knockouts or novel angles. Use its score to retune the weights.
- **Submission 2 (Sun ~11:00):** everything, with tuned weights.

## Novel angles (later, once the core works)

These come after submission 1, once Lanes A and B work. We build the angles that use our own data and models and drop the ones we have no data for. Each fills the novel-angles column (weight 0.10) and supplies candidates for ranks ~70–100 and the example target.

| # | Angle | What we compute | Why it's useful | Cost | Priority |
| --- | --- | --- | --- | --- | --- |
| 1 | **Macrophage–fibroblast cross-talk** | Ligand–receptor pairs where the ligand is up in inflamed myeloid cells and its receptor is up in inflamed fibroblasts (or the reverse), using a curated ligand–receptor list (e.g. CellPhoneDB/OmniPath via the `liana` package) | Directly about our two focus cell types; ligands and receptors are the most druggable proteins; OSM–OSMR is the flagship example | Low: uses existing DE tables | Build first |
| 2 | **Network weighting** | One round of network propagation: seed with genetic-risk genes plus replicated DE hits, spread scores to neighbours in a protein-interaction network | Rescues targets next to strong signals (e.g. JAK1 beside STAT1/3); improves biological coverage | Medium: needs a network file | Build second |
| 3 | **Model-based gene similarity** | Same idea as #2, but neighbours come from Geneformer gene embeddings instead of a protein network | Shows model use beyond knockouts; fallback if no network file is reachable | Medium: depends on platform outputs | If time |
| 4 | **Early-disease priming** | Genes shifted in uninflamed CD and whose knockout also lowers uninflamed cells' disease-axis score | Targets that could prevent flares, not just treat them; a good story for the rationale | Low: reuses Step 3 runs | Build with Step 3 |
| 5 | **Unmet-need modules** | Up-weight genes in the anti-TNF-failure module (inflammatory macrophages and activated stroma) and the fibrosis module (collagen-producing fibroblasts) | Ties ranking to where pharma most needs new drugs | Low: gene sets from literature | Light weight only |

**Light nod to the microbiome:** among candidates, give a small boost to host genes that sense bacteria (NOD2, TLRs, autophagy genes such as ATG16L1). That's the closest we can get without microbiome data.

**Dropped, with reasons**

- **Diet and microbial–human protein interactions:** no diet or microbiome data in the dataset, so it would be speculation, and it would eat the night.
- **Iterative network weighting:** one round captures most of the gain; multiple rounds blur the signal and are hard to justify.
- **Sex and age as ranking axes:** used as covariates and a robustness check (does a hit hold in both sexes?) instead. Targets need to work across all patients.
- **Novel targets at the top:** they can't be on a hidden list of known targets, so they go at ranks ~70–100.

## Timeline and owners

The first submission goes in Saturday evening without perturbation, so its leaderboard score tells us how much genetics is worth before we commit the night to Step 3.

| By | Task | Owner | Status |
| --- | --- | --- | --- |
| Sat 13:00 | Step 1 + A1: cleaning, DE, v1 ranking | Kang + Claude | Done |
| Sat 15:30 | Upload and register the dataset on Helical | Kang + Claude | Blocked |
| Sat 16:30 | A1 upgrades: cohort replication, age covariate, uninflamed contrast, housekeeping flag | Kang + Claude | Not started |
| Sat 17:00 | Known-target list from Amass TrialCore and DrugCore (B1) | Teammate 1 | Not started |
| Sat 17:00 | Genetics: Open Targets Crohn's scores + GWAS genes (B2) | Teammate 2 | Not started |
| Sat 17:30 | Gene × evidence matrix, filters and scoring (Steps 2–4) | Kang + Claude | Not started |
| Sat 18:30 | Druggability and safety for ~500 genes from Amass GeneCore (B3) | Teammate 1 | Not started |
| Sat 19:00 | **Submission 1:** DE + genetics + clinical + druggability | Everyone | Not started |
| Sat 23:00 | Embeddings, disease axis, batched knockouts with controls (A2–A4) | Kang + Claude | Not started |
| Sun 02:00 | Novel angles if the core is solid: cross-talk, network, priming | Kang + Claude | Not started |
| Sun 09:00 | Final integration, re-weighting from submission 1, pathway cap | Everyone | Not started |
| Sun 10:30 | Half-page rationale with example target | Teammate 2 | Not started |
| Sun 11:00 | **Submission 2** (one hour of buffer before the 12:00 deadline) | Everyone | Not started |

## Open questions for the Helical team

- [ ] Are external evidence sources (Open Targets, clinical-trial and drug databases) allowed for ranking, or should the ranking be data- and model-driven?
- [ ] What does "avoiding certain genes" refer to: housekeeping/essential genes, biomarkers like S100A8/9, or something else?
- [ ] Is there a pre-registered copy of the atlas on the platform for hackathon accounts?
- [ ] Does the hidden list include targets expressed mainly outside fibroblasts and macrophages (e.g. ITGB7, S1PR1)?
- [ ] Which model do they recommend for knockouts, and can the platform return gene embeddings (for novel #3)?
