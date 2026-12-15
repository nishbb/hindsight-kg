# Case study: hereditary breast ovarian cancer syndrome (MONDO:0003582)

4,299 time-T ClinVar edges in the MONDO 2019 subtree: 24 downgraded, 43 upgraded, 3,436 stable pathogenic, 796 stable vus.

## Downgrades: 24 of 3,460

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.868 (0.839 to 0.896) |
| R-GCN score | 0.674 (0.543 to 0.807) |
| GBM tabular | 0.905 (0.863 to 0.939) |
| GBM tabular + R-GCN | 0.909 (0.872 to 0.943) |
| GBM tabular + neighbour counts | 0.886 (0.841 to 0.929) |
| GBM tabular + neighbour counts + R-GCN | 0.887 (0.837 to 0.931) |

GBM tabular, adding the R-GCN: +0.004 (-0.006 to +0.016).

GBM tabular + neighbour counts, adding the R-GCN: +0.001 (-0.010 to +0.013).

GNN-only rule: caught 5 of 24, with 42 false alarms among 3,436 stable edges; 35 sent to review.

Genes with most: BRCA1 (16), BRCA2 (6), XRCC2 (1), RAD51D (1).
2026 class of downgraded edges: 8 conflicting, 16 VUS, 0 benign.

## Upgrades: 43 of 839

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.486 (0.407 to 0.565) |
| R-GCN score | 0.551 (0.470 to 0.642) |
| GBM tabular | 0.593 (0.503 to 0.686) |
| GBM tabular + R-GCN | 0.684 (0.604 to 0.756) |
| GBM tabular + neighbour counts | 0.591 (0.507 to 0.669) |
| GBM tabular + neighbour counts + R-GCN | 0.628 (0.546 to 0.715) |

GBM tabular, adding the R-GCN: +0.091 (+0.024 to +0.168).

GBM tabular + neighbour counts, adding the R-GCN: +0.037 (-0.018 to +0.084).

GNN-only rule: caught 16 of 43, with 241 false alarms among 796 stable edges; 312 sent to review.

Genes with most: BRCA1 (32), BRCA2 (11).
