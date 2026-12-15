# Case study: Charcot-Marie-Tooth disease (MONDO:0015626)

3,298 time-T ClinVar edges in the MONDO 2019 subtree: 54 downgraded, 229 upgraded, 434 stable pathogenic, 2,581 stable vus.

## Downgrades: 54 of 488

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.657 (0.590 to 0.717) |
| R-GCN score | 0.655 (0.576 to 0.727) |
| GBM tabular | 0.741 (0.672 to 0.801) |
| GBM tabular + R-GCN | 0.712 (0.639 to 0.776) |
| GBM tabular + neighbour counts | 0.737 (0.666 to 0.798) |
| GBM tabular + neighbour counts + R-GCN | 0.738 (0.668 to 0.801) |

GBM tabular, adding the R-GCN: -0.030 (-0.057 to -0.003).

GBM tabular + neighbour counts, adding the R-GCN: +0.001 (-0.013 to +0.016).

GNN-only rule: caught 4 of 54, with 11 false alarms among 434 stable edges; 30 sent to review.

Genes with most: GDAP1 (7), GJB1 (7), MPZ (5), MFN2 (4), GARS1 (3).
2026 class of downgraded edges: 41 conflicting, 12 VUS, 1 benign.

## Upgrades: 229 of 2,810

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.263 (0.233 to 0.294) |
| R-GCN score | 0.795 (0.768 to 0.818) |
| GBM tabular | 0.826 (0.803 to 0.850) |
| GBM tabular + R-GCN | 0.853 (0.836 to 0.873) |
| GBM tabular + neighbour counts | 0.855 (0.837 to 0.874) |
| GBM tabular + neighbour counts + R-GCN | 0.861 (0.843 to 0.880) |

GBM tabular, adding the R-GCN: +0.027 (+0.011 to +0.043).

GBM tabular + neighbour counts, adding the R-GCN: +0.006 (-0.003 to +0.014).

GNN-only rule: caught 216 of 229, with 1471 false alarms among 2,581 stable edges; 473 sent to review.

Genes with most: GJB1 (49), MFN2 (34), MPZ (34), GDAP1 (13), PMP22 (13).
