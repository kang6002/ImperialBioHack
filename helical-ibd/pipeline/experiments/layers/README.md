# Paired A3x / A1x experiment (not submission inputs)

**Question.** Does replacing generic cross-talk with directed same-edge support (A3x), or combining separate biology and protein scores (A1x), improve recovery on the same families? Nothing here is read by the production command. The rejected A2x/A4x mechanism features were not reintroduced.

| Arm | Biological model | Protein contribution |
|---|---|---|
| Current | Production atlas + A5 partner expression + Geneformer | None |
| A3x | Replace the entire A5 file with four directed features | None |
| A1x | Unchanged production biology | Equal-rank combination |
| A3x+A1x | A3x biology | Same equal-rank combination |

**A3x rule.** Intersect the existing OmniPath `ligrecextra` graph with its composite ligand/receptor role annotations. Require a directed ligand→receptor edge, both endpoints mapped to distinct atlas genes. For each fibroblast→myeloid and myeloid→fibroblast edge, require both (a) a tested inflamed-vs-healthy ligand Wald z ≥1.96 in a sender state and (b) receptor expression ≥10 pooled CPM in a receiver state. These cutoffs reuse the pipeline partner-induction and atlas-expression cutoffs. Multiply sender z by receiver log10(1+CPM) **on that edge**; take the maximum incident edge separately for each transport direction and endpoint role. Zero means no qualifying edge observed, not no signalling. Conditions are measured at the cell-group level: not evidence of cell contact, activation versus inhibition, protein binding in tissue, or within-donor covariation.

**A1x rule.** The biology model excludes the explicit protein-class file. Biology can still correlate with accessibility, especially through A5. A separate classifier learns from PANTHER `pc_*` class and `cc_*` location only, with no atlas/Geneformer inputs. Both classifiers use clinical evidence as training labels only, with the production bagging and family-held-out design. The second output describes resemblance to known IBD targets **in class/location space**; it is not independent evidence of druggability or a probability of successful intervention. Per seed, average the biology percentile and the protein percentile with equal weight (not tuned). Protein percentiles use annotated genes; for unannotated genes report missing and combine with neutral 0.5. The current and A3x-only arms retain their original OOF score scale.

**Validation.** Use the production labels, family folds and ordered seeds from the pipeline config. The primary gate uses 20 seeds and 20 bags on bucket 1. Report mean importance-weighted recall@100, ordinary recall and average precision, and differences *within seed*. The 2.5th and 97.5th percentiles of those differences measure variation over seeds, not an independent-population confidence interval. The existing decision rule requires the primary difference's lower endpoint to be positive. Separately, score all atlas buckets using the five production seeds and 50 bags, average per-seed scores, and show top-list composition under the committed score-independent eligibility mask. Refuse to report success unless current gate means and the ordered current top 100 reproduce. The seed interval is not external validation; clinical labels skew toward previously pursued target classes.

**Reproduce** from repo root with the pipeline's pinned Python dependencies. The experiment uses the submission's committed atlas, protein, eligibility and label files. The existing family-group helpers also require HGNC and PANTHER 19 (cached or downloaded by the pipeline).

```sh
L=helical-ibd/pipeline/experiments/layers
python "$L/test_layers.py"
python helical-ibd/pipeline/test_circularity.py
bash "$L/run_layers.sh" "$HOME/ibd-experiment-rebuild"
```

The runner uses the frozen mapped OmniPath edge snapshot in `reference/`. To refresh it intentionally, run `directional.py --out <new-directory>` without `--mapped-edges`; the provenance JSON records URLs, SHA-256 and coverage. The report and component tables in `results/` are experimental; gene IDs are Ensembl, symbols are for display. The ranked score is never used to infer whether to activate or inhibit a target.
