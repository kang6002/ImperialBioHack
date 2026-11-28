# Rationale v2: critique of the current draft + proposed rationale (Ed + Claude, Sun 29 Nov ~01:45)

**Historical planning document.** The implemented submission-1 sections, the negative deletion result and the updated TL1A example are in `rationale_draft.md`. The prospective experiments below are not results.

**Status: framing ADOPTED by Ed (01:55). Example target: TL1A (lead, on existing evidence); CD40 stays a credible backup,
especially if the analysis finds a strong signal in inflammatory macrophages and fibroblasts** (evidence check below). Part A critiques `rationale_draft.md`. Part B is the proposed half-page; it includes analyses that
are planned but not yet run, each marked ⏳. **Every ⏳ claim must be run (or removed) before submission 2.** Part C lists the
project-direction consequences.

---

## Part A. Critique of the current draft (most serious first)

1. **No causal logic: it describes *what* we did, not *why these genes would succeed as drugs*.**
   - DE and marker genes in inflamed tissue are mostly *consequences* of inflammation. Hannah's data top 20 is an IFN-γ response
     signature: GBP1/2/5, TAP1, SOCS3, CD274.
   - A DE baseline finds exactly these, so a rationale built on DE can't explain why we beat it.
   - **Fix:** frame the method as *convergence of independent causal evidence* (human genetics → cell-type mechanism → perturbation →
     tractability/safety). Genetic support roughly doubles a target's probability of clinical success (King *et al.* 2019 *PLoS Genet*;
     Minikel *et al.* 2024 *Nature*). That's the pharma logic the brief asks for ("highest likelihood of a successful intervention").
2. **Model use is admitted to be absent from the ranking.** Biological rationale is 25 points, scored partly on model use, so this is
   the single biggest gap. Fix: the Geneformer disease axis and in-silico knockout must *score* genes (⏳), not decorate them.
3. **There's no organising biology for the focus cell types.** The brief names fibroblasts and macrophages. Our own data shows a coherent
   circuit we never state:
   - **monocyte influx** (S100A8/9+ ~67×, SOD2+ ~45× per donor);
   - → **inflammatory CXCL9/10+ macrophages** (~20×), which concentrate the drivers. In inflamed donors: IL1B 3,376 CPM, TNF 173,
     **IL12B 63, IL23A 29** (vs <1 in CD163-hi/lo);
   - → **activated fibroblasts** that receive these signals (OSMR up, padj 1e-10, replicated; TNFSF15 expressed in 16% of inflamed
     fibroblasts);
   - → tissue damage and **fibrostenosis**, the biggest unmet need in Crohn's. Close to the GIMATS module linked to anti-TNF failure
     (Martin *et al.* 2019 *Cell*).

   Targets then fall into four mechanistic classes: **recruitment, macrophage effectors, fibroblast responders, cross-talk.** This also
   answers the functional-coverage criterion (25 points).
4. **Inconsistent with our own filters.** The draft says we remove wrong-direction genes, but **NOD2 is #13** in the literature list.
   NOD2 risk alleles are *loss of function*. Either remove it, or state the defensible version: "NOD2 pathway; modulate downstream
   (RIPK2), never inhibit NOD2." Judges check "avoiding certain genes" for consistency.
5. **The gene universe excludes cytokine targets for a technical reason (verified).**
   - Cytokines are burst-expressed. **IL12B is 63 CPM but detected in 1% of inflamed CXCL9/10+ macrophages**, and TNFSF15 in 3%.
   - The ≥5%-detection universe therefore drops IL12B (ustekinumab, risankizumab), IL23R and MADCAM1. These are approved-drug targets,
     probably on the hidden list.
   - **Fix:** universe = detected ≥5% **or** ≥10 CPM in any focus label (inflamed donors). This is biologically justified: the
     *amount* made by the pathogenic subset matters, not how many cells make it.
6. **The example target is weak on the axis judges care about.**
   - CD40's clinical evidence is a single-arm phase 2a in UC. Its numbers in the draft (#30, "31 genes change") refer to a deleted list.
   - **Recommend TL1A (TNFSF15)** as the example (see Part B), because every evidence line converges:
     - **genetics:** a top Crohn's GWAS locus (OT genetics 0.93);
     - **cell type:** made by inflammatory macrophages *and* fibroblasts; it drives both inflammation and fibrosis;
     - **clinical:** three anti-TL1A antibodies in phase 3;
     - **commercial:** pharma has bet on it, with multi-billion-dollar acquisitions in 2023–24 of the programmes behind tulisokibart
       and afimkibart. *Verify the deal figures before quoting them.*

     CD40 is a reasonable backup.
7. **Overclaims to remove:**
   - "monocytes are mostly neutrophils" → "the S100A8/9+ and SOD2+ labels have a neutrophil-like profile (FCGR3B+)";
   - an axis AUC from a classifier on the same donors → state held-out donors explicitly (it does: 0.82–0.83, keep that);
   - "Danese 2007, found via Amass" → cite the paper; the tool is irrelevant.
8. **Missing:** an explicit statement of why we beat a DE baseline, and one honest limitation (scRNA transcript ≠ protein; Geneformer
   knockouts are hypotheses, not experiments).

---

## Part B. Proposed rationale (~420 words; trim to half a page at the end)

**Question.** Which targets in fibroblasts and macrophages give the highest probability of a successful intervention in Crohn's disease?
Successful targets combine **causal human evidence**, **activity in the pathogenic cell state**, a **perturbation that reverses disease
state**, and **tractability with acceptable safety**. We ranked genes by how many of these converge.

**Biology.** In the IBDverse terminal ileum (343 donors), active Crohn's is dominated by a myeloid–stromal circuit:
- **recruitment:** monocyte / neutrophil-like cells expand up to ~67× per donor;
- **inflammatory CXCL9/10+ macrophages** (~20×) concentrate TNF, IL-1β, IL-12/23 (IL12B 63, IL23A 29 CPM; <1 in resident macrophages);
- **activated fibroblasts** respond (OSMR up, replicated in both cohorts) and drive damage and fibrostenosis.

We prioritised genes acting in this circuit:
- recruitment (CCR1, CXCR1/2, ITGA4/β7–MADCAM1);
- macrophage effectors (TNF, IL-12/23, TL1A, IL-1);
- fibroblast responders (OSMR, IL6ST, PLAU, IL-11 axis);
- intracellular hubs (JAK1/2, TYK2, MAP3K8, RIPK1).

**Data use.** Donor-level pseudobulk DESeq2 in fibroblasts and three primary macrophage states (inflamed vs healthy; adjusted for cohort, sex, age in decades and, except for ITGA4+, cell count). Replication is checked per gene across cohorts. The literature candidate admits genes in the data-only universe or at ≥10 CPM in a focus label; this rescues IL12B, not IL23R.

**Model use (Geneformer via Helical).**
1. We embedded 69,005 focus cells and built a healthy → inflamed axis per cell type (held-out donor AUC 0.82–0.83). Each gene was scored by
   donor-level association on the full-data axis, not by predicting a held-out gene or clinical outcome.
2. **In-silico knockout:** in a 20-gene fibroblast pilot, positive controls did not separate from matched negatives. We do not score this assay. A 60-gene follow-up panel is available, on hold pending a sensitive readout.
3. The bounded-order proposal uses the atlas (including the axis) within Tier 2. Disease-state association corroborates cell context; it does not distinguish a driver from an inflammatory consequence.

**Ranking.**
1. Approved or phase-3 specific inhibitors acting in the circuit;
2. human genetics (Open Targets, plus eQTL colocalisation in the same donors) with druggability;
3. data- and model-led novel targets.

Genetic support roughly doubles clinical success rates, so it weighs heavily.

**Avoided:**
- **direction-of-effect failures:** loss-of-function risk genes, where strong genetic association does *not* support inhibition: IL10/IL10R, and **NOD2** (major Crohn's variants are loss of function, and NOD2 deficiency is linked to abnormal macrophage and fibroblast activation);
- targets whose blockade worsened Crohn's (IL-17A/RA) or causes colitis (PD-1/PD-L1);
- biomarkers (calprotectin S100A8/9);
- failed programmes (SMAD7, IFNG, vercirnon/CCR9), non-specific drugs, and essential or housekeeping genes.

**Example: TL1A (TNFSF15).**
- Top Crohn's GWAS locus.
- Produced by inflammatory macrophages and fibroblasts, and modestly up in inflamed CD163-hi macrophages (log2FC +0.48, padj 0.012; not replicated in both cohorts, so state it as modest).
- Its receptor DR3 drives Th1/Th17 responses and fibroblast activation.
- No validated knockout effect; the example does not depend on one.
- Three anti-TL1A antibodies are in phase 3.

TL1A shows the convergence we rank on, and it's a target pharma has already bet on.

**Limitations.** Transcripts do not measure protein activity. The atlas covers ileal Crohn's only; affected donors are younger, and adjusting for age in decades can leave residual confounding. A simulated perturbation would be a hypothesis, not evidence of clinical benefit.

---

## Part C. What this commits the project to (before submission 2)

| # | Work | Why | Owner | Effort |
|---|---|---|---|---|
| 1 | Literature eligibility widened to data-only universe OR ≥10 CPM in a focus label (all or inflamed); data-only universe unchanged | Restores IL12B and MADCAM1, but not IL23R | Hannah (data) + Ed (literature) | done for literature |
| 2 | **Axis score as a ranking input** (already computed) | Makes "model use" true now | Ed | 15 min |
| 3 | Hold the 60-gene follow-up; first validate a readout on controls, then get a batch quote | Negative fibroblast pilot; no defensible KO tie-break yet | Hannah | on hold |
| 4 | ✅ **NOD2 removed (Ed, 02:00)**, on direction of effect. Open: TGFBR1 (#70), the only remaining LoF-risk gene | Consistency with "avoided genes" | Ed | done / 1 min |
| 5 | Review the bounded Tier-2 proposal; same membership as literature, no block promotion | Compare order without obscuring hit recovery or pathway coverage | Ed | decision pending |
| 6 | Circuit-class labels per gene (recruitment / effector / responder / hub / cross-talk) | Functional coverage + rationale | Ed | 15 min |
| 7 | Verify TL1A facts: the deal values. **DE checked 01:50: +0.48, padj 0.012, NOT replicated** (the older +0.70/3e-4 is superseded). The weaker DE argues for TL1A on genetics + clinical + cell type, not DE | No wrong numbers in front of judges | Kang (Amass connector) | 10 min |

---

## Part D. Example-target evidence check (Ed + Claude, 01:55; current DE files, `celltype_cpm.csv`, `axis_scores_sct.csv`)

| | TL1A (TNFSF15) | CD40 |
|---|---|---|
| Inflamed CXCL9/10+ macrophages | 8 CPM | **248 CPM** (highest focus label) |
| Inflamed fibroblasts | **30 CPM** | 24 CPM |
| DE inflamed vs healthy | CD163-hi +0.48 (padj 0.012), fibroblasts n.s.; not replicated | **CD163-hi +1.04 (4.5e-8), CD163-lo +0.68; replicated**; no fibroblast DE |
| Geneformer axis | none | **rho 0.53, q 1.5e-16 (CD163-hi)** |
| Partner | DR3 (T / innate lymphoid cells) | CD40LG on T cells (75 CPM): T cell → macrophage |
| Clinical | 3 anti-TL1A mAbs in phase 3 | single-arm phase 2a (UC) |

**Reading:**
- CD40 meets the *inflammatory macrophage* half of Ed's condition strongly, including model corroboration from the same atlas.
- It doesn't meet the *fibroblast* half (expressed there, but not inflammation-responsive).
- **Suggested wording:** TL1A as the example target, plus one sentence naming CD40 as the strongest data- and model-led candidate (a target the
  clinical record hasn't caught up with). Revisit after the KO screen.
