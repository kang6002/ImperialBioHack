# The v2 plan, explained: what each part does, why it is scientifically justified, and where it could be biased

*Hannah (with Claude). A plain-language companion to `BUILD_PLAN.md`, Ed's binding plan. It answers the team's questions about whether each step is
scientifically backed, and it **proposes changes for Ed to confirm** (marked **PROPOSAL**). Where a choice is a judgement call rather than an
empirical result, it says so.*

> **References:** citations are given as author, year and journal so they can be checked. **Verify each one before quoting it in the rationale.**

---

## 1. The pipeline in five steps

1. **Gene list.** Every gene detected in the atlas, labelled by where it's expressed: bucket 1 = focus cells (fibroblasts, macrophages,
   monocyte/neutrophil-like cells); bucket 2 = only other atlas cells; bucket 3 = detected but low everywhere.
2. **Gene descriptions (features).** Numbers for each gene, from our atlas and from Geneformer only (§2). Literature and drug evidence are never
   features.
3. **Examples (labels).** Known IBD drug targets from an automatic Open Targets query (specific inhibitor, phase ≥2). These are only used to *teach*
   the model.
4. **Learning.** A small model learns which feature patterns the known targets share. Every gene is scored by a model that never saw that gene's
   label (out-of-fold).
5. **Filters and checks.** General, literature-backed rules remove genes that can't sensibly be targets (§3). Validation tests show the method
   works (§4).

The pipeline is **modular**: each feature is one file in `features/`, and the model reads them all automatically. New biology, for example a GO-slim
file, is one more file, and the validation report shows whether it helps.

---

## 2. Q1: what the features measure, the science behind them, and how bias is kept out

**Rule that applies to all features (circularity rule, `METHOD_SPEC_SUPERVISED.md` §2):** evidence about which genes are drug targets may define
the *labels*, never the *features*. Otherwise the model learns "this gene is famous", which is the Open Targets criticism of submission 1.

### 2a. Cell-to-cell signalling between macrophages/monocytes and fibroblasts (feature A5, "cross-talk")

**What it measures:**
- whether a gene encodes a **ligand** (a secreted signal) or a **receptor**, according to a curated ligand–receptor database (OmniPath);
- whether its **partner** is expressed in our focus cells, or changes there with inflammation, **measured in our atlas**.

**Scientific basis:**
- **Macrophage–fibroblast signalling drives IBD inflammation and treatment failure.**
  - Oncostatin M (OSM, from inflammatory myeloid cells) signals through OSMR on intestinal stromal cells, drives inflammation, and predicts anti-TNF
    non-response: West et al. 2017, *Nat Med*.
  - In ileal Crohn's disease, a module of inflammatory macrophages and activated fibroblasts (GIMATS) is linked to anti-TNF failure: Martin et al.
    2019, *Cell*. This is the same tissue as our atlas.
  - IL-1-driven stromal–neutrophil interactions define a treatment-refractory subset of IBD: Friedrich et al. 2021, *Nat Med*.
  - Inflammatory fibroblast states in IBD: Kinchen et al. 2018, *Cell*; Smillie et al. 2019, *Cell*.
- **Ligands and receptors are accessible drug targets.** They sit outside the cell or on its surface, where antibodies reach them. Most approved IBD
  biologics hit such genes: TNF, IL-12/IL-23, integrin α4β7.
  - Druggable-genome background: Hopkins & Groom 2002, *Nat Rev Drug Discov*; Finan et al. 2017, *Sci Transl Med*.
- **Ligand–receptor inference from single-cell data is an established method:** CellPhoneDB (Efremova et al. 2020, *Nat Protoc*), CellChat (Jin et
  al. 2021, *Nat Commun*). LIANA (Dimitrov et al. 2022, *Nat Commun*) benchmarks them and shows that the choice of database matters.
  - OmniPath, which integrates many resources: Türei et al. 2021, *Mol Syst Biol*.

**Bias risk:** the database is curated from literature, so well-studied genes have more known partners.

**Mitigation:**
- Use **yes/no** ligand or receptor status plus the partner's **expression and change measured in our data**.
- **Never** use the number of partners or network degree.
- Kang's prototype also had an "upstream driver" feature that counts downstream targets (`n_downstream`). That count carries the same fame risk, and
  it isn't in the build plan. **PROPOSAL:** keep it out.

### 2b. What Geneformer "thinks" of a gene

Geneformer is a transformer model pretrained, without any disease or drug labels, on tens of millions of single-cell transcriptomes. Each cell is
represented as its genes ranked by expression. It learns how genes behave together across cell types: Theodoris et al. 2023, *Nature*.

We use it in three ways, all computed **without** drug-target information:

| Feature | What it is | Basis | Bias and limits |
|---|---|---|---|
| **Disease axis** | In our atlas, Geneformer's cell embeddings separate healthy from inflamed cells. Each gene's donor-level expression is correlated with each donor's position on that axis | Embedding-based cell-state analysis, as in Theodoris et al. 2023 | Built only from our cells. Kang found it adds nothing once the other features are in; we report that |
| **Gene embedding (A2)** | The 512-number vector Geneformer learned for each gene during pretraining (25,426 genes in its vocabulary). Genes that behave alike across cells get similar vectors. The model compares each gene with the known targets **inside each training fold only**, so the held-out genes stay hidden | Context learning as in Theodoris et al. 2023 | No drug labels were used to train Geneformer, so there's no fame leakage from targets. Limit: genes outside the vocabulary get a "no embedding" flag |
| **In-silico overexpression (OE)** | Raise a gene's rank in healthy cells' encoding and measure whether the cells move toward the inflamed state | In-silico perturbation (Theodoris et al. 2023). In v1, the deletion readout failed its control and the set-level OE control passed | **Gated by a control check:** known targets must separate from random genes first, or the feature isn't used |

**Honest caveat:** independent benchmarks find that single-cell foundation models often don't beat simple baselines when used without fine-tuning.
See Kedzierska et al. 2025, *Genome Biol*, and Ahlmann-Eltze et al. 2025, *Nat Methods* (perturbation prediction). That's why the plan reports a
**with vs without Geneformer** comparison whatever it shows, instead of assuming Geneformer helps.

### 2c. The other features (for completeness)

- **Expression in focus cells; inflamed vs healthy and other disease-stage contrasts.** Measured in our atlas with donor-level pseudobulk DESeq2,
  per donor not per cell, to avoid pseudoreplication.
- **Protein type and location (A1).** Systematic HGNC gene-group membership (Seal et al. 2023, *Nucleic Acids Res*) and subcellular location (Thul
  et al. 2017, *Science*).
  - Bias risk: annotations are more complete for well-studied genes. Mitigation: yes/no membership only, never annotation counts; the tissue
    specificity (tau) comes from our atlas.

---

## 3. Q2: filters. Which gene types are removed, and the literature behind each rule

**Principle:** a gene is removed only if there's a **published, general reason** it can't be a sensible target, or would show up for technical
reasons. Each rule uses an **external, predefined list or definition**, not a cut-off we tuned. Where the evidence is weaker, the gene is **flagged**,
not removed. Every removed gene stays in the report with its reason.

S5 filters are Harrish's module; this section is the proposed rule set for Harrish and Ed to confirm.

| # | Gene type | How it's identified (programmatic) | Why (literature) | Action |
|---|---|---|---|---|
| F1 | **Non-protein-coding genes** (lncRNAs, pseudogenes, miRNA host genes, etc.) | HGNC `locus_group` ≠ "protein-coding gene" | Drug targets are proteins; the druggable genome is defined over protein-coding genes (Hopkins & Groom 2002; Finan et al. 2017) | **Remove from the ranked output** (still scored and reported). **PROPOSAL**, as the plan doesn't say this yet |
| F2 | **Mitochondrially encoded genes** (MT-…) | Chromosome MT (HGNC/Ensembl) | Their single-cell levels reflect cell stress and damage, and are used as QC measures, not biology (Luecken & Theis 2019, *Mol Syst Biol*; Osorio & Cai 2021, *Bioinformatics*) | Remove |
| F3 | **Ribosomal protein genes** (RPL…/RPS…) | HGNC gene groups for ribosomal proteins | Housekeeping genes, a major source of technical variation in single-cell data (Luecken & Theis 2019). Housekeeping genes: Eisenberg & Levanon 2013, *Trends Genet* | Remove |
| F4 | **Dissociation-induced stress genes** (immediate-early and heat-shock genes, e.g. FOS, JUN, HSPA1A) | The published dissociation gene set from van den Brink et al. 2017, *Nat Methods* (also Denisenko et al. 2020, *Genome Biol*) | Switched on by tissue processing, not by disease | Remove |
| F5 | **Immunoglobulin and T-cell receptor gene segments** (IGH/IGK/IGL/TR V-D-J-C segments) | HGNC locus type "immunoglobulin gene" / "T cell receptor gene" | Gene segments rearranged per cell clone, not standalone druggable genes | Remove |
| F6 | **Sex-chromosome dosage genes** (XIST, chrY genes) | Chromosome Y; XIST by HGNC symbol rule (X-inactivation) | Their differences reflect donor sex balance, not disease; sex is already a DE covariate | Remove |
| F7 | **Common essential genes** | DepMap's own "Common Essential" list (Tsherniak et al. 2017, *Cell*; Dempster et al. 2019, *bioRxiv*; core fitness genes, Hart et al. 2015, *Cell*) | Inhibiting genes that nearly every cell needs to survive implies toxicity. The definition and threshold are DepMap's, not ours | Remove. Caveat: based on cancer cell lines, stated in the report |
| F8 | **Wrong direction of effect** | Structured genetics: loss of function *causes* IBD (monogenic IBD genes, e.g. IL10/IL10RA/IL10RB; Uhlig et al. 2014, *Gastroenterology*; Bolton et al. 2022, *Gastroenterology*), or mouse knockouts with spontaneous colitis (MGI phenotype ontology), queried programmatically | Inhibiting a protective gene would worsen disease. Genetic support with the right direction raises drug success (Nelson et al. 2015, *Nat Genet*; Minikel et al. 2024, *Nature*) | Remove from the inhibitor list (could be reported as "activate" candidates) |
| F9 | **Ambient RNA contamination** | A focus-cell signal that is explained by a gene highly expressed in another cell type. Contamination is estimated with the SoupX logic, using genes that cannot be expressed in that cell type (Young & Behjati 2020, *GigaScience*; CellBender, Fleming et al. 2023, *Nat Methods*) | Free-floating RNA from other cells can make a gene look expressed in fibroblasts or macrophages | **Flag, not remove.** The estimate is approximate on a processed atlas |

**Deliberately NOT filtered:**
- **Genes intolerant to loss-of-function mutations** (gnomAD constraint). LoF-intolerant genes are not depleted among successful drug targets
  (Minikel et al. 2020, *Nature*), so filtering them has no evidence behind it.
- **Low tractability.** An intractable gene can still be a correct biological answer (`METHOD_SPEC_SUPERVISED.md` §7). It stays a feature, not a
  filter.
- **Genes expressed outside the focus cells.** They're handled by Ed's partner rule (TKER-5), not removed silently.

---

## 4. The checks: how we show the method works, and why each check is standard

| Check | What it shows | Basis |
|---|---|---|
| **Held-out known targets come back near the top** | Out-of-fold recall@100: known targets the model never trained on rank highly | Standard cross-validation for gene prioritisation from positive and unlabelled data. ProDiGe (Mordelet & Vert 2011, *BMC Bioinformatics*); bagging for positive-unlabelled data (Mordelet & Vert 2014, *Pattern Recognit Lett*); survey: Bekker & Davis 2020, *Mach Learn* |
| **Gene-family-grouped folds** | Prevents inflated scores from near-duplicates (e.g. IL12B and IL23A share the same drugs) landing in train and test together | Folds defined by HGNC gene groups, an external grouping |
| **Beats the DE baseline** | Our method adds more than differential expression alone | The organisers' own leaderboard baseline |
| **Random genes and housekeeping genes score low** | The model isn't just ranking highly expressed genes | Null controls; housekeeping set from Eisenberg & Levanon 2013 |
| **With vs without Geneformer** | Whether the foundation model adds anything | Ablation, reported whatever it shows (§2b caveat) |
| **Coverage ceiling** | The share of known targets the atlas can see at all (70% in focus cells, 100% somewhere in the atlas) | Measured, not assumed |

**Choices in the plan that are judgement calls, not empirical results.** We state them openly and test how much they matter:
- **Label weights** (approved 1.0 / phase 3 0.8 / phase 2 0.6) and the **importance weights** in the ship metric (3 / 2 / 1).
  - **PROPOSAL:** derive them from published probabilities of approval by phase (Wong, Siah & Lo 2019, *Biostatistics*).
  - Report a sensitivity run with equal weights.
- **The "expressed in focus cells" threshold** (≥10 CPM or ≥5% of cells). It assigns a bucket and doesn't delete genes.
  - **PROPOSAL:** report the coverage ceiling and the results at 5, 10 and 20 CPM.
- **Number of repeats** (20 seeds) and **bags** (50). These are compute budgets, not tuned values; the confidence intervals show their stability.

---

## 5. Q3: the "no piling up" cap. PROPOSAL: no cap for now

- Ed's TKER-4 caps any data-derived gene module at 10 of the top 100 if it holds more than 10%. **The 10 and the 10% aren't justified by evidence,**
  so we propose to **not apply a cap for now**.
- **Instead:** report how concentrated the top 100 is in each data-derived module (clusters of Geneformer gene embeddings or co-expression modules)
  against the atlas-wide background. Show the pathway coverage of the top 100 as the "makes sense for IBD" check (J3).
- A cap is introduced only if concentration turns out to be a real problem. Its size would be chosen by a stated criterion evaluated in the
  validation report (the trade-off between recall and functional coverage), not by a round number.
- **Needs Ed's confirmation,** because TKER-4 was Ed's decision.

---

## 6. Q4: how the example target is chosen ("rule" and "main rule")

The rubric asks for one example target, explained. To avoid hand-picking, the pipeline chooses it with a written rule. "Main rule" means the
first-choice rule; the fallback applies only if no gene meets it.

**Main rule:** the **highest-ranked gene in the final list** that meets all three conditions:
1. **It's not a training example.** It's a genuine prediction, not a known target the model was shown.
2. **It passes every filter** in §3.
3. **Both kinds of evidence support it:**
   - Its contribution from **atlas features** and its contribution from **Geneformer features** are each above the median among the top-100 genes.
   - A contribution is the model's weight × that gene's standardised feature value, summed over the feature group.
   - The median is used as a neutral, non-tuned reference point.

**Fallback (TKER-6):** if no gene meets condition 3, take the highest-ranked gene meeting conditions 1 and 2. The report states which kinds of
evidence it rests on.

**Human role:** someone checks that the chosen gene is presentable, for example that it isn't a data error. **Nobody swaps it for a preferred gene.**

---

## 7. Q5: what the two "sizes" of the Geneformer gene embedding mean

- Geneformer represents each gene as a list of **512 numbers**, its embedding.
- With only ~63 training targets, 512 numbers per gene would let the model memorise noise. So we compress them with **principal component analysis
  (PCA)**, keeping only the main directions of variation across all genes. This step uses no target labels, so there's no leakage.
- **"Size 16"** keeps the top 16 directions: coarse but robust. **"Size 64"** keeps 64: more detail, more risk of overfitting.
- **Which one ships is decided by the held-out validation,** not by preference. In an early test on a different Geneformer checkpoint, 16 gave
  AUROC 0.70 and 64 gave 0.74. Both are rerun on the checkpoint the pipeline actually uses (the same one as the disease axis).
- Picking the better of two options on the same validation slightly flatters its score, so the report says that two sizes were compared.

---

## 8. Decisions needed

| Item | Who decides |
|---|---|
| No cap for now; report concentration only (§5) | Ed (changes TKER-4) |
| Filter set F1–F9, especially the protein-coding-only output (F1) and ambient as a flag (F9) | Harrish + Ed |
| Label and importance weights from published phase success rates, plus an equal-weights sensitivity run | Kang + Ed |
| Report the bucket threshold at 5 / 10 / 20 CPM | Kang (gate) |
| Keep the `n_downstream` network count out of the features | Kang |
| Whether GO-slim membership is its own feature file or part of A1 (yes/no membership only, never annotation counts) | Kang |
