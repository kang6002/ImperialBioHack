# Helical track: participant brief (transcribed from "Helical Participant Brief.pdf", Ed's Downloads)

**This is the source of truth for what the judges asked for.** Read it before changing the ranking method. Organiser clarifications
received later are listed at the end. Where they seem to conflict with the brief, both are quoted so humans can decide.

## Title
**Shape a billion dollar IBD pipeline in 24 hours.** Find the drug targets pharma would bet on next, using biological foundation models.
Imperial BioHack x Anthropic, 28 to 29 November, Imperial College London.

## The task (verbatim)
> A pharma company wants to find new drug targets in inflammatory bowel disease (IBD), fully in silico. They have an IBD atlas of
> single-cell RNA-seq data, and they want to know which targets give them the highest likelihood of a successful intervention.
>
> Your job is to combine biological foundation models with single-cell data to produce a ranked list of the targets most likely to
> succeed as interventions. How you get there is up to you.

| DISEASE | DATA | **FOCUS CELL TYPES** | DELIVERABLE |
|---|---|---|---|
| Inflammatory bowel disease (IBD) | single-cell RNA-seq | **Fibroblasts and macrophages** | Your top 100 targets, ranked |

## What you get
- A curated IBD atlas of single-cell RNA-seq, pre-loaded and quality controlled, **with fibroblasts and macrophages as the focus cell types.**
- Access to Helical's platform via MCP on Claude, including biological foundation models.
- The foundation models available via the MCP are single-cell transcriptomics models.
- Credits provided by Helical and Nebius.
- Helical scientists on site both days to help.

(The data-pack README adds: the atlas was subsampled "keeping every fibroblast, macrophage and monocyte (the hackathon focus cell types)".)

## What to submit
- A ranked list of your top 100 targets, as a CSV with a rank and a gene (symbol or Ensembl ID) per row.
- A short biological rationale for your approach (about half a page).
- You get two chances to submit. The Helical team scores each submission and updates the leaderboard; your best score counts.

## How you'll be scored (100 points), verbatim
- **Hit recovery (50):** overlap between your top 100 and our hidden list of IBD targets, drawing on genetic, clinical and experimental
  evidence (35), plus ranking quality (15): top targets placed high score best, and do you filter for the right targets?
- **Functional score (25):** how well does your list cover the biology behind IBD?
- **Biological rationale (25):** does your reasoning make sense for your approach? Judged on data use, model use, ranking logic,
  avoiding certain genes, and one example target.
- **Baseline:** your method should beat a simple differential expression baseline. It is on the leaderboard from the start.
- Winners: the top three teams on the leaderboard win and present live on Sunday afternoon.

## Timeline
Saturday 12:00 hacking starts · **Sunday 12:00 hacking ends and final submissions close** · Sunday afternoon judging, top 3 present.

## Organiser clarifications received since (via Ed)
1. External databases are allowed.
2. *"Yes, you can include monocyte targets. **Fibroblasts and macrophages are where we suggest you focus**, but your ranked list is
   scored on how good each gene is as an IBD target, not on which cell type it comes from. If monocytes add something, for example
   through their recruitment and turnover in the gut, go for it. Just explain that reasoning in your biological rationale."*
3. The leaderboard can only show 1–5; real scores may be sent privately. A live spreadsheet will follow.
4. *"The ranked list that will be used for grading submissions contains both novel and known targets."* (judge)
5. Submission 1 = ranking CSV only, and the feedback is a ranking. Submission 2 = CSV + demo video + biological rationale + everything else.

## Tension to keep in view (Ed, Sat ~22:45)
The brief makes fibroblasts and macrophages **the** focus and asks us to "combine foundation models with single-cell data". Clarification 2
says scoring is per gene as an IBD target. As of 22:45 the literature-only ranking has **57/100 genes mainly expressed in focus cells
(fibroblasts, macrophages, monocyte/neutrophil-like) but only 6 of the top 15** (`results/celltype_cpm.csv`). See STATUS 22:45 and TRACKER §3.
