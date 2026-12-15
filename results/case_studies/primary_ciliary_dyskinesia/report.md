# Case study: primary ciliary dyskinesia (MONDO:0016575)

1,930 time-T ClinVar edges in the MONDO 2019 subtree: 23 downgraded, 22 upgraded, 499 stable pathogenic, 1,386 stable vus.

## Downgrades: 23 of 522

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.530 (0.421 to 0.655) |
| R-GCN score | 0.684 (0.576 to 0.798) |
| GBM tabular | 0.703 (0.584 to 0.810) |
| GBM tabular + R-GCN | 0.723 (0.614 to 0.822) |
| GBM tabular + neighbour counts | 0.755 (0.643 to 0.863) |
| GBM tabular + neighbour counts + R-GCN | 0.751 (0.641 to 0.859) |

GBM tabular, adding the R-GCN: +0.020 (-0.024 to +0.070).

GBM tabular + neighbour counts, adding the R-GCN: -0.004 (-0.025 to +0.020).

GNN-only rule: caught 2 of 23, with 13 false alarms among 499 stable edges; 21 sent to review.

Genes with most: DNAH5 (5), CCDC40 (3), DNAH11 (2), RSPH1 (2), NME8 (1).
2026 class of downgraded edges: 18 conflicting, 5 VUS, 0 benign.

## Upgrades: 22 of 1,408

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.486 (0.481 to 0.490) |
| R-GCN score | 0.744 (0.604 to 0.861) |
| GBM tabular | 0.759 (0.635 to 0.864) |
| GBM tabular + R-GCN | 0.789 (0.667 to 0.887) |
| GBM tabular + neighbour counts | 0.814 (0.694 to 0.904) |
| GBM tabular + neighbour counts + R-GCN | 0.811 (0.696 to 0.899) |

GBM tabular, adding the R-GCN: +0.029 (-0.033 to +0.083).

GBM tabular + neighbour counts, adding the R-GCN: -0.003 (-0.032 to +0.033).

GNN-only rule: caught 14 of 22, with 336 false alarms among 1,386 stable edges; 768 sent to review.

Genes with most: DNAH5 (7), DNAH11 (4), DNAL1 (2), DNAAF3 (2), DNAI2 (2).
