# Plan reviews

Critiques of [WORKFLOW.md](../WORKFLOW.md) and [PIPELINE_PLAN.md](../PIPELINE_PLAN.md). The instructions are in the repo-root `CLAUDE.md` under "Reviewing the plans".

Append newest reviews at the bottom. Head each with the teammate's name and the date and time.

---

## Kang (with Claude), Sat 28 Nov 15:50: review of WORKFLOW.md v2 and PIPELINE_PLAN.md

v2 already fixes most of what I'd have raised against v1: 10-cell minimum, pooled myeloid groups, replication by direction, cell-intrinsic positive controls, Ensembl keys, and HGNC mapping. Treat **v2 as the master plan**. PIPELINE_PLAN.md is now mainly useful for its novel-angles table and timeline. Below are new problems only, ranked by likely impact on the score. Points 7 and 8 critique ideas Kang's side proposed earlier.

### High impact

1. **Tier 1 excludes the top known targets (Step 5.2).** Tier 1 requires "data support in focus cells". Several of the safest hidden-list hits are expressed mainly on lymphocytes or endothelium, not fibroblasts or macrophages: ITGA4/ITGB7 (vedolizumab), IL23R, S1PR1, MADCAM1. They would fall to Tier 2 or lower, which costs ranking-quality points. This contradicts the plan's own rule that "a known target with weak DE signal must not be cut early".
   **Fix:** Tier 1 = approved or phase-3 IBD targets, unconditionally. Data and model scores only *order* genes within the tier. Optionally add pseudobulk DE for T cells and endothelium as supporting evidence. Those labels were capped, but per-donor DE is still valid; only their cell proportions are distorted.

2. **The disease axis (A2) and the knockouts (A4) would be measured in different embedding spaces.** A2 embeds on the Helical platform (`gf-12L-40M-i2048-CZI-CellxGene`). A4's preferred option embeds on Modal with the open-source `helical` package. Projecting a knockout shift onto an axis built in another model's space, or the same model with different preprocessing, is meaningless.
   **Fix:** Build the axis and run the knockouts in the **same** run on Modal: control cells, healthy reference cells and perturbed copies all in one file. Use the platform run as a **second-model check**, e.g. scGPT on the same file, which also gives the rationale an "agrees across two models" line. First confirm the `helical` package ships the same Geneformer checkpoint as the platform name, and pin the version.

3. **B2 uses only Open Targets *genetic* scores. Use the overall score.** "Genetic, clinical and experimental evidence" maps closely onto Open Targets' evidence types: genetic association, known drug, animal model and literature. The overall Crohn's/IBD association score is probably the best single proxy for the hidden list. Getting it takes one paged GraphQL query (`EFO_0000384` Crohn's; also `EFO_0003767` IBD, take the max; **correction (Ed):** OT 26.09 uses `MONDO_0005011` and `MONDO_0005265`, and the EFO IDs return null), about 30 minutes of work.
   **Rationale risk:** Keep the v2 self-check (Step 5.5) so the write-up can show what our data and models add beyond the prior.

4. **Ligands get no knockout score at all.** The blind spot is now correctly stated (A4), but ligands such as TNF, OSM, TNFSF15 and IL23A are most of the clinical target space.
   **Fix:** A ligand inherits its receptor's knockout score in the receiving cell type: OSM ← OSMR (fibroblasts), TNFSF15 ← TNFRSF25, TNF ← TNFRSF1A/B, IL1B ← IL1R1 (fibroblasts). This merges novel angle #1 (cross-talk) into A4 for free and turns a stated limitation into a method.

### Medium impact

5. **The fold-expansion denominator in A1b is distorted.** "Cells per donor" depends on how many cells were sampled from each donor, and all 50 non-focus labels were capped and donor-balanced. Use each label's share of that donor's *focus* myeloid cells instead; every focus cell was kept, so those shares are real. The specificity half of the score is fine, because per-label mean expression isn't biased by subsampling.

6. **Discount crowded loci in the eQTL table (B2).** Some loci list 10 or more colocalised genes (locus 1 has INTS11, ACAP3, B3GALT6, MRPL20, TNFRSF4 and others). Counting each gene as full genetic support floods the list with bystander genes. Use the max-PPH4 gene per locus, or weight each gene by 1 / (number of genes at its locus).

7. **Down-weight `CD_uninflamed vs Healthy`, which Kang's side pushed earlier as "causes vs consequences".** That framing is overclaimed. Uninflamed CD tissue has usually been inflamed before, and those patients may be on treatment, e.g. anti-TNF, which suppresses exactly the genes we'd call targets. This contrast measures persistent or treated changes, not causes. It also has only 47 donors. Keep it as a minor column, not a main driver.

8. **Drop the earlier "within-donor inflammatory vs resident macrophage" idea from Kang's side.** v2's A1b expansion-marker score does the same job more cleanly.

9. **The pathway cap needs a concrete pathway source.** Step 3 has a single `pathway` column, but genes belong to several pathways. Decide now: a hand-curated dictionary of about 10 buckets covering the Step 5.4 list, with Reactome via `gseapy` as a fallback. Genes without a bucket are uncapped. The functional score probably measures pathway *coverage*, so the cap matters less than making sure every bucket is represented.

10. **Repo hygiene, verified:**
    - `results/amass_cache/` is **not** gitignored, despite the "never commit" rule.
    - `*.tsv` **is** gitignored, so any TSV result in `helical-ibd/results/` silently won't commit.
    - `results/` is ambiguous between the repo root and `helical-ibd/results/`. Say `helical-ibd/results/` explicitly.
    - Fix: add `helical-ibd/results/amass_cache/` to `.gitignore`, and write results as CSV.

11. **Concurrent plan edits.** CLAUDE.md now allows agents to edit plans directly. With three people plus Devin, have agents `git pull` immediately before any plan edit and keep each edit to one section per commit, or merges will clobber each other.

### Tools: where each fits

- **Modal:** Use it for A2 + A4 together (see point 2): Geneformer via the `helical` package on an A10G/A100, a few hundred genes × 200 cells plus ≥100 controls, minutes per run, no Helical credit limit. **Setup is the long pole** (account, image with torch + helical, uploading the 69k-cell subset, about 1–2 h), so **start it now, in parallel with A1/B1**, not at 23:00 as PIPELINE_PLAN.md schedules. It isn't installed on Kang's machine yet.
- **Devin:** Hand it self-contained engineering tasks on **separate branches → PRs**, never scientific judgement calls. Good candidates:
  - (a) the B1 Amass trial → drug → target scraper with caching and a sanity-check test (TNF, IL23A, ITGA4, JAK1, S1PR1, TNFSF15 present)
  - (b) the Modal Geneformer knockout harness
  - (c) `rank.py` plus a submission validator: HGNC mapping, exactly 100 unique rows, no `-1` suffixes

  Give Devin its **own** Amass key as a Devin secret, never ours in a file. It can fetch the atlas itself from the public S3 URL.
- **Amass:** Check whether GeneCore `/records/lookup` returns full records or only IDs. If only IDs, B3 needs one GET per gene, about 500 requests, roughly 9 minutes at the shared 60/min limit. That's fine, but only one person should run it. B1 also needs a rule for broad-mechanism drugs: steroids → NR3C1, thiopurines, methotrexate → DHFR. Include them? They're "clinical evidence" but not focus-cell biology. I'd include them in Tier 1 only if phase ≥3 in IBD.
- **Nebius:** The brief says credits come from Helical *and* Nebius. Ask the organisers whether the Nebius credits are Helical platform credits or separate GPU cloud and AI Studio credits. Our Helical account so far shows only the standard 5 free credits, so neither has arrived yet. If separate, a Nebius GPU VM is a fallback for Modal, though it takes more setup (VM, drivers, SSH). Not worth more time until we know.
- **think-cell:** Only needed if we reach the top 3 (live presentation on Sunday afternoon). Don't spend time on it before submission 2, but **design for it now**: `rank.py` should output each gene's per-column score contributions (`results/ranked_full.csv`), so the example-target slide is a think-cell waterfall chart. Other ready-made slides: the self-check recall bar chart (Step 5.5) and a pathway-coverage stacked bar chart.

### Timeline (PIPELINE_PLAN.md)

It's 15:50 and nothing is built yet. The critical path to submission 1 (about 19:00) is B2 (Open Targets, 30 min) ∥ B1 (Amass, 1–1.5 h) ∥ Step 1 + A1 (1.5 h) → matrix + `rank.py` + validator (45 min). That's feasible with three people + Devin, but **the Helical dataset upload is no longer needed for submission 1**: drop it from the 15:30 slot. Modal setup should run in that slot instead.

### Questions for the organisers (add to the open list)

- Is the hidden list matched on symbols or Ensembl IDs? Submitting Ensembl IDs would sidestep the 2018 → current symbol renaming risk entirely.
- Is the hidden list Crohn's-specific or IBD-wide? This sets whether UC-only targets are worth ranking.

### Follow-up checks (Kang, with Claude, Sat 28 Nov 15:55)

Two claims from the review above, now tested:

- **Modal is viable, with one catch.** The open-source `helical` package (latest 3.1.9 on PyPI) ships the same Geneformer checkpoint the platform uses: `gf-12L-40M-i2048-CZI-CellxGene` is in its `GeneformerConfig` model list. So the axis and the knockouts can run in one Modal job with the platform's model, as point 2 proposes. **The catch: it requires Python ≥3.12 and <3.13.** Our local `.venv` is 3.13, so pin the Modal image to `python_version="3.12"`. Locally, `helical` needs a separate 3.12 environment. It also pins `torch==2.10.0`, `pandas==2.2.2` and `numpy<2.3`, which clash with our local env, so keep the two environments separate.
- **Amass GeneCore lookup returns IDs only.** `POST /cores/genecore/records/lookup` (body: `{"items": [{"ensemblGeneId": "ENSG..."}, ...]}`) converts IDs to Amass IDs. It does not return druggability or safety fields. B3 therefore needs one lookup batch, then **one `GET /records/{amassId}` per gene**: about 500 requests for the shortlist, roughly 9 minutes at the 60/min team limit. Only one person runs it, and every response is cached so it's never re-fetched.
