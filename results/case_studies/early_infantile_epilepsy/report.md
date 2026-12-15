# Case study: early infantile epileptic encephalopathy (MONDO:0016021)

2,352 time-T ClinVar edges in the MONDO 2019 subtree: 48 downgraded, 92 upgraded, 906 stable pathogenic, 1,306 stable vus.

## Downgrades: 48 of 954

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.591 (0.527 to 0.658) |
| R-GCN score | 0.713 (0.660 to 0.766) |
| GBM tabular | 0.811 (0.764 to 0.855) |
| GBM tabular + R-GCN | 0.800 (0.748 to 0.846) |
| GBM tabular + neighbour counts | 0.814 (0.756 to 0.863) |
| GBM tabular + neighbour counts + R-GCN | 0.788 (0.731 to 0.836) |

GBM tabular, adding the R-GCN: -0.011 (-0.033 to +0.008).

GBM tabular + neighbour counts, adding the R-GCN: -0.025 (-0.044 to -0.005).

GNN-only rule: caught 2 of 48, with 20 false alarms among 906 stable edges; 34 sent to review.

Genes with most: SCN1A (7), CDKL5 (6), SCN8A (4), KCNQ2 (4), PCDH19 (4).
2026 class of downgraded edges: 33 conflicting, 14 VUS, 1 benign.

## Upgrades: 92 of 1,398

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.476 (0.459 to 0.497) |
| R-GCN score | 0.758 (0.708 to 0.803) |
| GBM tabular | 0.758 (0.723 to 0.792) |
| GBM tabular + R-GCN | 0.819 (0.781 to 0.856) |
| GBM tabular + neighbour counts | 0.873 (0.849 to 0.895) |
| GBM tabular + neighbour counts + R-GCN | 0.860 (0.837 to 0.883) |

GBM tabular, adding the R-GCN: +0.061 (+0.008 to +0.114).

GBM tabular + neighbour counts, adding the R-GCN: -0.013 (-0.025 to -0.001).

GNN-only rule: caught 70 of 92, with 660 false alarms among 1,306 stable edges; 375 sent to review.

Genes with most: SCN1A (38), SCN8A (18), KCNQ2 (10), PCDH19 (8), SCN2A (6).
