# E0: out-of-fold scores on 117 proteins (2026-11-24, one seed, 5 folds by cluster)

Produced on the server by `tools/report_metrics.py` from the prediction files of the three E0 arms (provenance in `E0_provenance.txt`).
NOTE: the arm Main-noSGQ-LabelPerm was removed from the plan on 2026-11-24 by the user; its row is kept here only as a record of what was measured.
These are measurements of one run each; no difference, no threshold, no claim about which arm is better.

117 proteins in 81 clusters, 90570 residues, 2597 positives, positive rate 0.0287

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| BL-AA | 0.048 | 0.066 | 0.030 | 0.517 | 0.207 | 0.029 | 0.029 | 0.031 | 0.023 | 0.027 |
| Main-noSGQ | 0.154 | 0.166 | 0.096 | 0.795 | 0.253 | 0.086 | 0.104 | 0.082 | 0.083 | 0.078 |
| Main-noSGQ-LabelPerm | 0.061 | 0.075 | 0.044 | 0.668 | 0.232 | 0.031 | 0.038 | 0.037 | 0.031 | 0.033 |

Reference (random scores, seed 2026, one draw): macro AUPR by cluster 0.043, by protein 0.057, micro 0.029, AUROC 0.505; micro AUPR per fold 0.172, 0.024, 0.026, 0.025, 0.020; without fold 0 0.023.
Positive rate per outer fold: fold 0 0.167; folds 1 to 4 between 0.018 and 0.025.

Validation AUPR of the best epoch per fold (validation proteins of that fold; the label-permuted arm has permuted validation labels):
- Main-noSGQ: 0.104, 0.093, 0.136, 0.103, 0.148 (best epochs 3, 5, 1, 9, 15; epochs run 13, 15, 11, 19, 25)
- Main-noSGQ-LabelPerm: 0.043, 0.053, 0.025, 0.033, 0.034 (best epochs 1, 4, 3, 3, 9)
