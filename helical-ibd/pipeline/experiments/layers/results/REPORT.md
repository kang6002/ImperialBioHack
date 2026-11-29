# Keep the current ranking; retain the split scores for interpretation

The combined model had the highest mean importance-weighted recall, but none of the three alternatives beat production under the team's pre-specified decision rule. No submission files, production features, or production settings changed.

| Configuration | Weighted recall@100 | Paired difference vs current (central 95% seed range, pp) | Seeds better / 20 | Ordinary recall@100 | AUPRC |
|---|---:|---:|---:|---:|---:|
| Current | 22.50% | — | — | 23.53% | 0.0656 |
| A3x: directional pairs replace generic partners | 19.81% | −2.69 [−11.11, +10.32] | 4 | 18.97% | 0.0626 |
| A1x: separate protein score combined with biology | 24.81% | +2.31 [−9.44, +13.15] | 11 | 21.32% | 0.0543 |
| A3x+A1x | 27.31% | +4.81 [−6.53, +14.81] | 14 | 23.68% | 0.0636 |

**Interpretation.** Both layers together improved the *weight* of recovered targets on average, not the total number recovered: ordinary recall was nearly identical to current. Each paired range includes zero, and no candidate improved mean AUPRC. This is a comparison on 34 programmatic positives among 14,262 focus-expressed genes, not an estimate of recovery on the judges' hidden list. The same pool's random expected weighted recall is 0.70%; the pooled DE baseline is 3.70%.

**Effect on the whole-atlas list.** These are lists from five-seed averaged OOF scores, after the existing eligibility mask. The 20-seed gate above evaluates bucket 1 only, so its mean label recoveries do not equal the counts below.

| Configuration | Current top 100 retained | Known targets in top 100 | Ligands or receptors in top 100 |
|---|---:|---:|---:|
| Current | 100 | 10 | 99 |
| A3x | 38 | 7 | 56 |
| A1x | 21 | 5 | 99 |
| A3x+A1x | 28 | 7 | 71 |

**Where the new measurements help.** A3x gives 199 genes nonzero same-edge support from a graph of 2,587 mapped directed interactions. It broadens the list, but a zero conflates absent annotation with an unobserved expression pattern. A1x gives 15,876 of 32,233 genes a class/location percentile, including 92 of the shipped top 100. It identifies which targets resemble historically pursued classes; it does not measure biochemical tractability, direction of treatment, or safety.

**Audit files.** `production_top100_components.csv` annotates the unchanged list. `component_scores.csv.gz` covers all scored Ensembl IDs; unavailable protein percentiles and ineligible ranks are blank. `current_score` and `A3x_score` are the alternative biology components. The corresponding `biology_percentile` and `directional_biology_percentile` are comparable to `protein_proxy_percentile` on the 0–1 scale. Average either biology percentile with the protein percentile (0.5 if missing) to reconstruct `A1x_score` or `A3x+A1x_score`. Neither is a treatment probability. `per_seed_metrics.csv` and `paired_deltas.csv` expose the underlying measurements; `mean_metrics.csv` and `top_comparison.csv` contain the summary tables. See `../README.md` for the exact score definitions and reproduction command.
