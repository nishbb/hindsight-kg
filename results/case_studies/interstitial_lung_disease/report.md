# Case study: interstitial lung disease (MONDO:0015925)

516 time-T ClinVar edges in the MONDO 2019 subtree: 40 downgraded, 6 upgraded, 291 stable pathogenic, 179 stable vus.

## Downgrades: 40 of 331

| method | AUROC (95% CI) |
|---|---|
| review stars | 0.559 (0.492 to 0.628) |
| R-GCN score | 0.735 (0.668 to 0.797) |
| GBM tabular | 0.826 (0.757 to 0.885) |
| GBM tabular + R-GCN | 0.833 (0.766 to 0.889) |
| GBM tabular + neighbour counts | 0.819 (0.752 to 0.874) |
| GBM tabular + neighbour counts + R-GCN | 0.819 (0.749 to 0.873) |

GBM tabular, adding the R-GCN: +0.008 (-0.010 to +0.025).

GBM tabular + neighbour counts, adding the R-GCN: -0.000 (-0.016 to +0.016).

GNN-only rule: caught 4 of 40, with 7 false alarms among 291 stable edges; 43 sent to review.

Genes with most: CASR (10), GBA (4), TERT (3), NPC1 (3), HPS4 (2).
2026 class of downgraded edges: 22 conflicting, 18 VUS, 0 benign.

## Upgrades: 6 of 185

Not evaluated: fewer than 20 edges in one class. Descriptive only.

GNN-only rule: caught 4 of 6, with 99 false alarms among 179 stable edges; 52 sent to review.

Genes with most: NPC1 (3), NPC2 (1), CYBA (1), CYBB (1).
