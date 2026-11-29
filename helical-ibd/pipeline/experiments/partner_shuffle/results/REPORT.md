# The ranking benefits from cross-talk features, but not demonstrably from the exact partner pairs

**Decision: keep the production ranking; narrow the biological claim.** The model with curated partners scored slightly above the mean of the degree-preserving rewires. Five of the 20 shuffled graphs nevertheless matched or exceeded it on the primary endpoint. Neither pre-specified criterion for attributing the gain to partner identity was met.

| Metric | Real partners | Shuffled partners, mean | Real − shuffled (central 95% seed range) | Model seeds favouring real |
|---|---:|---:|---:|---:|
| Importance-weighted recall@100 (primary) | 22.50% | 21.23% | +1.27 pp [−6.52, +10.65] | 11/20 |
| Ordinary recall@100 | 23.53% | 22.21% | +1.32 pp [−5.06, +9.06] | 9/20 |
| Average precision (AUPRC) | 0.0656 | 0.0561 | +0.0095 [−0.0179, +0.0511] | 12/20 |

**Why this differs from removing cross-talk.** With the partner features removed, the [existing gate](../../../../outputs/gate_results.csv) reported 7.78% importance-weighted recall. Removing them erases information about which genes have measured partners; shuffling retains that information, as well as each gene's number of opportunities to have a highly expressed partner. Most of the improvement over removal persisted after shuffling. This is consistent with network membership, degree or other retained structure contributing predictive information. The control does not isolate their individual contributions or rule out a smaller identity-specific effect.

**What was actually scrambled.** The production graph has 4,584 directed edges (4,459 distinct undirected pairs). Swaps applied to 4,222 directed edges; reciprocal and off-atlas links stayed fixed. Each of the 20 null graphs retained only 8.59–9.15% of the original undirected pairs. Every gene retained its incoming, outgoing, distinct-partner and atlas-observed-partner counts. All five real partner columns reproduced exactly, as did the three real-graph evaluation metrics on every model seed.

**What the uncertainty means.** Each graph was refit on the same 20 family-held-out seeds and the same 34 clinical positives in 14,262 focus-expressed genes. The paired range describes variation across those splits, not independent patients or datasets. The graph-level one-sided Monte Carlo tail fraction for the primary metric was (1+5)/(1+20) = 0.286. These are two views of one control, not 400 independent replications.

**For the rationale:** “Cross-talk features improved recovery compared with omitting them, but shuffling partner identities while preserving each gene’s partner count retained most of the gain. We therefore use individual ligand–receptor pairs to illustrate hypotheses, not as validated explanations of the model’s performance.”

[Protocol and rerun command](../README.md) · [All graph/seed results](per_seed.csv) · [Graph checks](graph_audit.csv) · [Summary](summary.csv)
