# Case study: long QT syndrome (MONDO:0002442)

999 time-T ClinVar edges in the MONDO 2019 subtree: 42 downgraded, 18 upgraded, 230 stable pathogenic, 709 stable vus.

## Downgrades: 42 of 272

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.517 (0.449 to 0.594) |
| R-GCN score | 0.681 (0.599 to 0.758) |
| GBM tabular | 0.809 (0.750 to 0.868) |
| GBM tabular + R-GCN | 0.812 (0.752 to 0.869) |
| GBM tabular + neighbour counts | 0.814 (0.748 to 0.870) |
| GBM tabular + neighbour counts + R-GCN | 0.813 (0.747 to 0.866) |

GBM tabular, adding the R-GCN: +0.003 (-0.016 to +0.024).

GBM tabular + neighbour counts, adding the R-GCN: -0.000 (-0.028 to +0.025).

GNN-only rule: caught 1 of 42, with 10 false alarms among 230 stable edges; 5 sent to review.

Genes with most: KCNQ1 (16), KCNH2 (15), SCN5A (4), CAV3 (3), KCNJ2 (2).
2026 class of downgraded edges: 32 conflicting, 10 VUS, 0 benign.

## Upgrades: 18 of 727

Not evaluated: fewer than 20 edges in one class. Descriptive only.

GNN-only rule: caught 15 of 18, with 240 false alarms among 709 stable edges; 109 sent to review.

Genes with most: KCNQ1 (9), KCNH2 (4), RYR2 (1), KCNE1 (1), CAV3 (1).
