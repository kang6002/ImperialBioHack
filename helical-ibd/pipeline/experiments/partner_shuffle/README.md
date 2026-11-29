# Do the specific A5 partner identities matter?

**Protocol fixed before inspecting the null results.** The control is for the shipped A5 features, not the later A3x directed graph. Compare one real graph with 20 independent rewires (graph seeds 1–20). Refit each arm on model seeds 0–19, with identical bucket-1 genes, clinical labels, family folds, feature order, Geneformer embeddings, PU bags, and nested regularisation protocol. The only changed inputs are the five A5 partner-summary columns. Real and shuffled graphs both use the original four-significant-digit feature precision.

**Null design.** Freeze the entire OmniPath `ligrecextra` graph after HGNC mapping, self-loop exclusion and directed-pair deduplication. Each null starts from those real edges. Make ten destination-swap proposals per movable edge; reject shared endpoints, self-loops, duplicate edges and newly reciprocal pairs. Leave pre-existing reciprocal pairs and edges touching off-atlas genes in place. This keeps every gene's incoming/outgoing degrees, distinct partner count, atlas-measured partner count and node membership exactly fixed, including zeros. The original model uses maxima over the union of incoming and outgoing partners. Recompute them *after* rewiring. Do not shuffle labels, expression values, folds, or the graph used for any other analysis.

**Checks.** Reconstructed real values must equal all five input columns for every gene, and all three real-graph metrics must match the reference gate seed by seed. All arms run the repository's circularity check. Assert graph invariants and reject a null retaining ≥50% of undirected edges rather than interpreting it. Record edge retention and accepted swaps for every graph.

**Primary outcome:** held-out importance-weighted recall@100. For each model seed, subtract the mean over null graphs from the real graph; report the mean and central 95% seed range of those 20 paired differences. Separately compare the real mean across seeds against the 20 graph means; report the approximate one-sided Monte Carlo tail fraction `(1 + null means ≥ real) / 21`. Do not treat 400 correlated null fits as independent observations. Report ordinary recall and average precision as supporting metrics, not alternative decision criteria. Claim evidence for specific partner identities only if the primary paired lower endpoint is positive **and** the graph-level tail fraction is ≤0.05. This is a model control, not evidence of an interaction occurring in tissue. No ranking change is under test.

**Reproduce** from the repo root using the pipeline's pinned environment:

```sh
D=helical-ibd/pipeline/experiments/partner_shuffle
python "$D/test_graph.py"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python "$D/run_control.py" --workers 2 --out "$HOME/ibd-partner-control"
```

`mapped_graph.csv.gz` is the full mapped graph used by the production A5 builder (including off-atlas endpoints), not the role-filtered A3x graph. It comes from mapping both `*_genesymbol` columns of the [OmniPath interactions file](https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=yes&format=tsv) using `common.symbol_to_ensembl`, then dropping unmapped endpoints, duplicates and self-loops and sorting by source and target. The raw `lr.tsv` SHA-256 was `2cb27253570178f7d90e61dd5eb424cf755d21f93e61f1f0513cc98307732eaa`, and the HGNC mapping input SHA-256 was `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651`.
