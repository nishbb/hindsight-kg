# Case study: cardiomyopathy (MONDO:0004994)

8,591 time-T ClinVar edges in the MONDO 2019 subtree: 453 downgraded, 120 upgraded, 2,973 stable pathogenic, 5,045 stable vus.

## Downgrades: 453 of 3,426

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.619 (0.593 to 0.646) |
| R-GCN score | 0.751 (0.728 to 0.772) |
| GBM tabular | 0.809 (0.789 to 0.829) |
| GBM tabular + R-GCN | 0.836 (0.817 to 0.855) |
| GBM tabular + neighbour counts | 0.846 (0.830 to 0.865) |
| GBM tabular + neighbour counts + R-GCN | 0.847 (0.831 to 0.865) |

GBM tabular, adding the R-GCN: +0.027 (+0.018 to +0.035).

GBM tabular + neighbour counts, adding the R-GCN: +0.001 (-0.004 to +0.006).

GNN-only rule: caught 49 of 453, with 72 false alarms among 2,973 stable edges; 150 sent to review.

Genes with most: ABCC6 (153), MYH7 (33), DSG2 (19), TTN (16), MYBPC3 (15).
2026 class of downgraded edges: 215 conflicting, 227 VUS, 11 benign.

## Upgrades: 120 of 5,165

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.506 (0.473 to 0.541) |
| R-GCN score | 0.809 (0.776 to 0.842) |
| GBM tabular | 0.729 (0.686 to 0.771) |
| GBM tabular + R-GCN | 0.829 (0.799 to 0.861) |
| GBM tabular + neighbour counts | 0.871 (0.845 to 0.898) |
| GBM tabular + neighbour counts + R-GCN | 0.875 (0.848 to 0.899) |

GBM tabular, adding the R-GCN: +0.100 (+0.069 to +0.129).

GBM tabular + neighbour counts, adding the R-GCN: +0.003 (-0.006 to +0.014).

GNN-only rule: caught 105 of 120, with 1882 false alarms among 5,045 stable edges; 1,095 sent to review.

Genes with most: MYH7 (18), DMD (10), GAA (9), ACADVL (8), SLC22A5 (7).
