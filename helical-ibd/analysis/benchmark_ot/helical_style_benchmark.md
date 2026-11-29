# Helical-benchmark-style evaluation (report only)

Ground truth = top 5% of 19,256 HGNC protein-coding genes (k = 963) by OT association score without the RNA component. Random expectation for 100 protein-coding genes = 5.0.

## Crohn's disease (MONDO_0005011), no RNA (blog definition): 963 ground-truth genes (score cut-off 0.0289; published-score check max error 4.7e-06)
| list | recovery@100 | of which training labels | novel (non-label) hits |
|---|---|---|---|
| v2 shipped top 100 | 30 | 10 | 20 |
| v1 submission (OT-informed) | 75 | 13 | 62 |
| DE baseline (pooled DESeq2) | 18 | 2 | 16 |

## Crohn's disease (MONDO_0005011), no RNA, no literature: 963 ground-truth genes (score cut-off 0.0221; published-score check max error 4.7e-06)
| list | recovery@100 | of which training labels | novel (non-label) hits |
|---|---|---|---|
| v2 shipped top 100 | 23 | 10 | 13 |
| v1 submission (OT-informed) | 75 | 13 | 62 |
| DE baseline (pooled DESeq2) | 15 | 2 | 13 |

## IBD (MONDO_0005265), no RNA (blog definition): 963 ground-truth genes (score cut-off 0.1425; published-score check max error 5.3e-06)
| list | recovery@100 | of which training labels | novel (non-label) hits |
|---|---|---|---|
| v2 shipped top 100 | 24 | 8 | 16 |
| v1 submission (OT-informed) | 93 | 12 | 81 |
| DE baseline (pooled DESeq2) | 16 | 1 | 15 |

## IBD (MONDO_0005265), no RNA, no literature: 963 ground-truth genes (score cut-off 0.1385; published-score check max error 5.3e-06)
| list | recovery@100 | of which training labels | novel (non-label) hits |
|---|---|---|---|
| v2 shipped top 100 | 23 | 7 | 16 |
| v1 submission (OT-informed) | 92 | 12 | 80 |
| DE baseline (pooled DESeq2) | 16 | 1 | 15 |

