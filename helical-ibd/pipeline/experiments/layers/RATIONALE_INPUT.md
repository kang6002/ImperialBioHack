# Copy-ready rationale: what the A3x and A1x tests support

These are optional inserts for the biological rationale, not changes to the submission. If space is tight, use the example sentence for biology and the short decision sentence for ranking logic.

**Example target — strongest biological detail.**

> For LILRB2, ranked seventh by the original pipeline, HLA-F was the strongest qualifying fibroblast-to-myeloid partner: HLA-F RNA rose in inflamed versus healthy fibroblasts (Wald z = 6.33), and LILRB2 RNA was expressed in macrophages. This supports a signalling hypothesis, not proof that the proteins interact in diseased tissue.

**Ranking logic — short version.**

> We kept the original ranking because neither stricter ligand–receptor pairing nor a separate protein-class score consistently improved recovery of held-out IBD targets.

**Ranking logic — with numbers.**

> We tested a stricter rule for each ligand–receptor pair: the ligand had to rise in the sending cell type and the receptor had to be expressed in the receiving cell type. Combining this rule with a separate protein-class and location score raised mean importance-weighted recall@100 from 22.5% to 27.3%, but the paired difference ranged from −6.5 to +14.8 percentage points across the central 95% of 20 seeds. We therefore retained the original ranking and used the separate measurements for interpretation only.

**Optional druggability sentence.**

> LILRB2 was at the 96th percentile among annotated genes on the class/location score: its protein type resembles those of previously pursued IBD targets. This does not establish druggability, benefit, or whether to activate or inhibit it.

**Shuffled-partner control — copy alongside any interpretation of cross-talk.**

> Cross-talk features improved recovery compared with omitting them, but shuffling partner identities while preserving each gene’s partner count retained most of the gain (importance-weighted recall@100: 22.5% real, 21.2% shuffled, 7.8% without cross-talk). Individual pairs illustrate biological hypotheses; this test does not establish that the specific pairs drove target recovery.

This control tested the **shipped A5 partner features**, not signalling by LILRB2 or the experimental A3x rule. [Paired results and limitations](../partner_shuffle/results/REPORT.md).

**What was measured.** Production uses generic ligand–receptor partner expression; the directional rule did **not** put LILRB2 at rank 7. The example was already rule-selected. For that receptor, the experimental rule takes the strongest qualifying edge, not a hand-picked ligand. HLA-F is the maximum: a fibroblast z of 6.3265 × myeloid receiver log10(1+CPM) of 2.3489 = 14.8603. Receiver expression is pooled across conditions, not a disease-induced change. The interval above describes repeated family-grouped splits of the same atlas and clinical labels, not new cohorts or a probability of clinical success.

**Sources:** [four-way comparison](results/REPORT.md), [top-100 component scores](results/production_top100_components.csv), [directed edge snapshot](reference/mapped_edges.csv.gz), [atlas DE](../../../features/atlas_de.csv), [atlas expression](../../../features/atlas_expression.csv). This is post-ranking interpretation; no target was added, removed or moved.
