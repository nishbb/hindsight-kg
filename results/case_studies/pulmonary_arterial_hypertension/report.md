# Case study: pulmonary arterial hypertension (MONDO:0015924)

469 time-T ClinVar edges in the MONDO 2019 subtree: 22 downgraded, 3 upgraded, 374 stable pathogenic, 70 stable vus.

## Downgrades: 22 of 396

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.535 (0.474 to 0.570) |
| R-GCN score | 0.773 (0.688 to 0.849) |
| GBM tabular | 0.867 (0.821 to 0.911) |
| GBM tabular + R-GCN | 0.845 (0.788 to 0.897) |
| GBM tabular + neighbour counts | 0.841 (0.794 to 0.890) |
| GBM tabular + neighbour counts + R-GCN | 0.835 (0.783 to 0.887) |

GBM tabular, adding the R-GCN: -0.022 (-0.057 to +0.014).

GBM tabular + neighbour counts, adding the R-GCN: -0.006 (-0.026 to +0.014).

GNN-only rule: caught 0 of 22, with 3 false alarms among 374 stable edges; 12 sent to review.

Genes with most: BMPR2 (19), SMAD9 (1), KCNK3 (1), ACVRL1 (1).
2026 class of downgraded edges: 4 conflicting, 16 VUS, 2 benign.

## Upgrades: 3 of 73

Not evaluated: fewer than 20 edges in one class. Descriptive only.

GNN-only rule: caught 2 of 3, with 26 false alarms among 70 stable edges; 8 sent to review.

Genes with most: BMPR2 (2), TBX4 (1).
