# Case study: Marfan and Marfan-related disorder (MONDO:0017310)

1,253 time-T ClinVar edges in the MONDO 2019 subtree: 43 downgraded, 23 upgraded, 767 stable pathogenic, 420 stable vus.

## Downgrades: 43 of 810

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.432 (0.359 to 0.505) |
| R-GCN score | 0.773 (0.704 to 0.836) |
| GBM tabular | 0.837 (0.780 to 0.885) |
| GBM tabular + R-GCN | 0.842 (0.788 to 0.892) |
| GBM tabular + neighbour counts | 0.843 (0.788 to 0.895) |
| GBM tabular + neighbour counts + R-GCN | 0.853 (0.798 to 0.901) |

GBM tabular, adding the R-GCN: +0.005 (-0.016 to +0.029).

GBM tabular + neighbour counts, adding the R-GCN: +0.010 (-0.011 to +0.032).

GNN-only rule: caught 1 of 43, with 10 false alarms among 767 stable edges; 25 sent to review.

Genes with most: FBN1 (28), TGFBR2 (5), TGFBR1 (2), SKI (2), TGFB2 (2).
2026 class of downgraded edges: 26 conflicting, 17 VUS, 0 benign.

## Upgrades: 23 of 443

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.302 (0.203 to 0.403) |
| R-GCN score | 0.829 (0.753 to 0.894) |
| GBM tabular | 0.880 (0.822 to 0.925) |
| GBM tabular + R-GCN | 0.871 (0.815 to 0.918) |
| GBM tabular + neighbour counts | 0.868 (0.810 to 0.919) |
| GBM tabular + neighbour counts + R-GCN | 0.863 (0.817 to 0.907) |

GBM tabular, adding the R-GCN: -0.009 (-0.052 to +0.042).

GBM tabular + neighbour counts, adding the R-GCN: -0.005 (-0.028 to +0.022).

GNN-only rule: caught 21 of 23, with 167 false alarms among 420 stable edges; 109 sent to review.

Genes with most: FBN1 (20), FBN2 (2), SKI (1).
