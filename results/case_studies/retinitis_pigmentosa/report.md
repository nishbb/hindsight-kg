# Case study: retinitis pigmentosa (MONDO:0019200)

1,733 time-T ClinVar edges in the MONDO 2019 subtree: 86 downgraded, 35 upgraded, 889 stable pathogenic, 723 stable vus.

## Downgrades: 86 of 975

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.557 (0.505 to 0.611) |
| R-GCN score | 0.767 (0.709 to 0.820) |
| GBM tabular | 0.844 (0.794 to 0.889) |
| GBM tabular + R-GCN | 0.863 (0.817 to 0.906) |
| GBM tabular + neighbour counts | 0.853 (0.807 to 0.901) |
| GBM tabular + neighbour counts + R-GCN | 0.860 (0.814 to 0.905) |

GBM tabular, adding the R-GCN: +0.019 (-0.001 to +0.038).

GBM tabular + neighbour counts, adding the R-GCN: +0.007 (-0.005 to +0.019).

GNN-only rule: caught 12 of 86, with 27 false alarms among 889 stable edges; 63 sent to review.

Genes with most: CDH23 (4), VPS13B (3), MKKS (3), RHO (3), MYO7A (3).
2026 class of downgraded edges: 55 conflicting, 31 VUS, 0 benign.

## Upgrades: 35 of 758

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.458 (0.421 to 0.496) |
| R-GCN score | 0.878 (0.804 to 0.935) |
| GBM tabular | 0.934 (0.879 to 0.976) |
| GBM tabular + R-GCN | 0.949 (0.902 to 0.983) |
| GBM tabular + neighbour counts | 0.948 (0.915 to 0.976) |
| GBM tabular + neighbour counts + R-GCN | 0.958 (0.928 to 0.982) |

GBM tabular, adding the R-GCN: +0.015 (-0.013 to +0.047).

GBM tabular + neighbour counts, adding the R-GCN: +0.010 (-0.001 to +0.027).

GNN-only rule: caught 28 of 35, with 165 false alarms among 723 stable edges; 199 sent to review.

Genes with most: VPS13B (3), USH2A (2), BBS12 (2), CNGB1 (2), BBS7 (2).
