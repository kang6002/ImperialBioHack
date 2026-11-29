# NORTH STAR: re-read every cycle (Ed's priority order, code **TTET**)

**The marking criteria are the priority at all times.** Every task, feature and decision must say which mark it moves. If it moves none, don't do it.

## THE ONE RULE for every open choice (code **EPMF**, confirmed by Ed, Sun 29 Nov ~04:15)

> **Default = the pre-registered plan (BUILD_PLAN/HHYH) or standard ML practice. Change it only if the alternative beats it on held-out
> importance-weighted recall@100 of the programmatic IBD clinical labels (family-grouped out-of-fold, 20 seeds), with the paired per-seed
> difference's 95% CI above 0.** No round numbers chosen after seeing results; no per-gene decisions; the choice and its numbers go in the report.

## What we're building
**A strong target-discovery PIPELINE** that is:
1. **biologically sound:** IBD biology in fibroblasts, macrophages and monocytes;
2. **a genuine user of bioFMs:** Geneformer does real work in the ranking, shown by ablation;
3. **high-overlap with the judges' ranked list:** known *and* novel targets, the most important ones near the top.

The ranked CSV is one output of it.

## The marks → what earns them in our pipeline

| Criterion (points) | v1 score | What earns it in v2 | How we prove it |
|---|---|---|---|
| **Overlap (35)** | 8.75 | A learner trained on graded known targets surfaces genes that *look like* real IBD targets in our data + Geneformer features; known **and** novel (J8) | Out-of-fold held-out recall@100 vs random and vs the DE baseline (gate report) |
| **Ranking quality (15)** | 6.33 | Graded labels (approved > ph3 > ph2) so the most important targets rise to the top (J5) | Importance-weighted held-out recall |
| **Functional (25)** | 17.86 | Output coherent with IBD biology (J3): the myeloid–stromal circuit, cytokine/receptor signalling, fibrosis | Pathway coverage + module concentration in the report |
| **Data use (5)** | 3 | Donor-level DE (healthy / uninflamed / inflamed), expression, specificity, cross-talk drive the score | Feature importances; atlas-vs-no-atlas ablation |
| **Model use (5)** | 2 | Geneformer gene embeddings (FM-1) and **overexpression perturbation** (FM-2) are ranking inputs | **With vs without Geneformer ablation**, reported honestly |
| **Ranking logic (5)** | **1** | One learned function + general rules, validated out of fold. No hand ordering | Gate report: CV design, CIs, controls, coverage ceiling |
| **Expression filter (5)** | 2 | Rule-based filters with stated reasons (Harrish's S5) + the expression/bucket rule | Report table: what each rule removed and why |
| **Example target (5)** | 2 | Chosen by the pipeline's rule; explained by its cell type, partner cell, disease stage, model evidence | Auto-generated evidence table |

## NOT v1: anti-patterns that cost us marks (reject on sight)

| v1 did | Judge reaction | v2 rule |
|---|---|---|
| Open Targets scores / genetics / clinical phase **drove the ranking** | *"doesn't offer much on top of what open targets give you"* (J2) | Evidence is used **only as training labels**. The circularity test fails the run if an evidence column becomes a feature |
| Hand-tuned tiers and weights, per-gene decisions (TGFB1, NOD2, IL1RAP…) | *"pharma wants a system that isn't heavily injected with tailored biases"* (J1); ranking logic 1/5 | One learned score + general rules. **No gene is touched by hand**, and every decision is a rule that would apply to any gene or disease |
| Hand-picked curated lists (avoid / implausible / broad) | J1 | Filters are general rules with a stated biological reason (S5) |
| Foundation model as decoration (axis computed, never used) | Model use 2/5 | Geneformer features are ranking inputs, with an ablation in the report |
| Proxy-optimising against OT overlap | Overlap still only 8.75 | Optimise **held-out recall of programmatic labels** (out of fold, family-grouped). Never tune to the leaderboard |
| Example target picked by humans | Example target 2/5 | Chosen by a written rule; humans only check it's presentable |

## Every-cycle self-check (each agent, before pushing)
1. Which mark does this change move? (Name it.)
2. Is any human choosing, adding, removing or reordering a specific gene? → **Not allowed** (J1).
3. Does any feature column derive from disease evidence? → **Not allowed** (J2).
4. Does Geneformer do real work here, and will the ablation show it honestly? (Model use.)
5. Would this run unchanged on another atlas, another disease, or N = 500? (Pipeline, not ranking.)
6. Is it validated out of fold against random and the DE baseline? (Ranking logic.)
