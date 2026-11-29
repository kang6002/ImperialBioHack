# EXTENDED OPTIONS: only if time allows, after the core works

> **⚠️ This is NOT the plan we are building now.** The binding plan is `BUILD_PLAN.md` (with `PLAN_EXPLAINED.md` for the reasoning).
> **Build the core first.** Nothing here starts until all three hold:
> 1. the core pipeline runs end to end (v0);
> 2. the gate report exists;
> 3. **Ed says go** for a specific item.
>
> Every item is **one feature file or one gate setting**. It's **kept only if the gate shows it improves held-out recall** (or, for the
> write-up items, makes the rationale more honest). Each still follows `PRINCIPLES.md`: no per-gene decisions, and evidence enters as labels only.

*Hannah (with Claude). Collected from the team discussion on (1) how biological the ranking really is, (2) whether we use foundation models
enough, and (3) how to raise hit recovery.*

---

## Why these options exist (the honest gaps in the core)

- **The ranking is mostly generic druggability.** In Kang's prototype, protein type alone (no IBD data) recovers 16.4% of held-out targets in the
  top 100, and all features recover 24.0%. So about **two-thirds of the recall comes from "looks like a druggable protein"**, not from IBD biology.
  The DE features get negative weight.
- **The foundation model barely contributes.** The Geneformer disease axis adds about 0. The static gene embeddings are modest (AUROC 0.70–0.74
  alone), and the model never runs on our cells for them. Model use scored 2/5 in v1.
- **Hit recovery may drop.** v1's submitted list held only 17 of the 90 known clinical targets but got about 25 hits, so **at least 8 hits weren't
  clinical targets** (genetic or experimental evidence). The core trains on clinical targets only.

---

## A. Make the ranking target IBD biology

| # | Option | What it does | Basis | Suggested owner |
|---|---|---|---|---|
| A1x | **Split biology from druggability** | Two transparent score parts: an **IBD biology score** (atlas, Geneformer and mechanism features) and a **druggability score** (protein type). Report both per gene; the gate compares the combined ranking with a biology-led one | Lets the rationale say "biology decides *which*, druggability decides *whether*", with numbers | Kang (learner) |
| A2x | **Pathogenic-module association** | Per donor, the share of CXCL9/10+ inflammatory macrophages and inflamed fibroblasts (from our own cell labels). Each gene's focus-cell expression is correlated with it | GIMATS module in ileal CD, linked to anti-TNF failure (Martin et al. 2019, *Cell*) | Hannah |
| A3x | **Directional cross-talk** | Ligand up in macrophages or monocytes in inflamed tissue **and** its receptor expressed in fibroblasts, or the reverse, both measured. Replaces the generic "partner max" | OSM–OSMR (West et al. 2017, *Nat Med*); IL-1 stromal signalling (Friedrich et al. 2021, *Nat Med*) | Kang (upgrade of A5) |
| A4x | **Disease-stage trajectory** | "Trait" genes already changed in uninflamed CD vs "flare-only" genes; monotonic healthy → uninflamed → inflamed trend | Separates likely drivers from downstream effects | Hannah (extends `atlas_de`) |
| A5x | **Regulator activity** | TF and pathway activity per donor, inferred from our expression (CollecTRI and PROGENy via decoupler). Flags TFs whose activity rises and members of pathways that are up. Yes/no membership and measured activity only, never interaction counts | Upstream regulators make better targets than effectors, matching the negative DE weights | Hannah or Harrish |
| A6x | **Direction of effect mandatory** | Don't rank for inhibition genes whose loss causes IBD (monogenic IBD, protective knockouts); report them as "activate" candidates | Uhlig et al. 2014; Bolton et al. 2022 (both *Gastroenterology*) | Harrish (S5) |
| A7x | **External pathway check** | Top-100 coverage of the predefined KEGG "Inflammatory bowel disease" pathway (hsa05321), plus unbiased Reactome/GO enrichment. Reported, not tuned | J3 "makes sense for IBD", shown rather than assumed | Harrish |
| A8x | **Mechanistic example target** | Explain the rule-chosen example through its cell, partner cell, disease stage and perturbation effect | J6 example target | Ed (rationale) |

## B. Use the foundation model more

> **Moved into the main plan:** these options are now `BUILD_PLAN.md` §3b, steps FM-2 to FM-5, with FM-2 as part of the core OE work (pending Ed's
> confirmation). The table below is kept for reference.

**Credits:** about 3.3 Helical left. The core OE budget is ≤0.6. Every paid job still needs a quote, a STATUS log entry and an explicit yes. The
Helical connection must be authorised in the session that submits jobs.

| # | Option | What it does | Cost | When |
|---|---|---|---|---|
| B1x | **OE in every focus cell type** | The core plans single-gene OE. This extends it to fibroblasts, macrophages and monocytes separately, scoring each gene's shift toward the inflamed state per cell type | Within or near the OE budget | First extension, if the OE control passes |
| B2x | **Disease-context gene embeddings** | Run Geneformer on our own healthy vs inflamed focus cells in gene-embedding mode. New feature: how much each gene's context changes with disease, per cell type. The model reads our IBD data, unlike static vectors | Local CPU (needs torch + `helical`, ~1 h on a few thousand cells per group), or one Helical job | Can start locally while the core is built, if someone is free |
| B3x | **Fine-tune, then perturb** | Fine-tune Geneformer on healthy vs inflamed (Stage A of `METHOD_SPEC_SUPERVISED.md`), then rerun the perturbation. The likely fix for v1's failed zero-shot deletion (Theodoris et al. 2023, *Nature*) | Most credits and time | Only if the OE control fails |
| B4x | **Second foundation model** | Check that the disease axis or perturbation hits agree with another single-cell model on the Helical platform | Credits | Only if credits remain |

Caveat for the rationale: single-cell foundation models often don't beat simple baselines zero-shot (Kedzierska et al. 2025, *Genome Biol*;
Ahlmann-Eltze et al. 2025, *Nat Methods*). Report the with-vs-without-Geneformer ablation whatever it shows.

## C. Raise hit recovery

| # | Option | What it does |
|---|---|---|
| C1x | **Evaluate each label type on its own kind of evidence** (change to TKER-3) | Genetic labels (L-gen: fine-mapped or coding IBD GWAS genes) on held-out genetic genes; experimental labels (mouse knockouts that change colitis, from MGI) on held-out experimental genes; clinical on clinical. Keep a set if it doesn't hurt clinical recall. Matches the brief: the hidden list uses genetic, clinical and experimental evidence |
| C2x | **Bucket-2 recovery check** | Measure how many of the 16 bucket-2 known targets (IL23R, CCR9, S1PR1, IL17A, …) Ed's partner rule (TKER-5) brings back |
| C3x | **Filter audit** | The gate reports how many known targets each S5 filter removes. A filter that removes real targets is re-examined on its literature basis, never on its score effect |
| C4x | **Untouched final test set** | Experimental-evidence genes (spec §8.6) are never used for choosing options, and are scored once at the end. This guards against overfitting the gate as options are tried |

---

## Priority order (if there's time after the core)

1. **Must:** B1x (OE in all focus cells), A1x (biology vs druggability split), C1x (per-type label evaluation), A6x (direction of effect), A3x
   (directional cross-talk).
2. **Should:** B2x (disease-context embeddings), A2x (pathogenic module), A4x (trajectory), A7x (external pathway check).
3. **Nice:** A5x (regulator activity), B3x (fine-tune, only if OE fails), B4x (second model).

**Off limits throughout:** adding genes by hand, using Open Targets scores as features, tuning to the leaderboard.
