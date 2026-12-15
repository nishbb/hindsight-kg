# Case study: familial hypercholesterolemia (MONDO:0005439)

1,856 time-T ClinVar edges in the MONDO 2019 subtree: 194 downgraded, 10 upgraded, 1,375 stable pathogenic, 277 stable vus.

## Downgrades: 194 of 1,569

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.637 (0.594 to 0.672) |
| R-GCN score | 0.769 (0.742 to 0.800) |
| GBM tabular | 0.856 (0.833 to 0.878) |
| GBM tabular + R-GCN | 0.868 (0.847 to 0.887) |
| GBM tabular + neighbour counts | 0.866 (0.846 to 0.885) |
| GBM tabular + neighbour counts + R-GCN | 0.845 (0.820 to 0.866) |

GBM tabular, adding the R-GCN: +0.012 (-0.002 to +0.025).

GBM tabular + neighbour counts, adding the R-GCN: -0.022 (-0.033 to -0.010).

GNN-only rule: caught 8 of 194, with 8 false alarms among 1,375 stable edges; 53 sent to review.

Genes with most: LDLR (176), PCSK9 (8), APOB (8), APOA2 (1), LDLRAP1 (1).
2026 class of downgraded edges: 93 conflicting, 100 VUS, 1 benign.

## Upgrades: 10 of 287

Not evaluated: fewer than 20 edges in one class. Descriptive only.

GNN-only rule: caught 10 of 10, with 135 false alarms among 277 stable edges; 45 sent to review.

Genes with most: LDLR (9), LDLRAP1 (1).
