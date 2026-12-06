LBS-pLM and the other models on the proteins of the 58 that are in none of the lists of the LBS-pLM repository (2026-11-29, tools/ext_lbsplm_clean_subset.py)

Overlap by UniProt accession (first field of a line) with the lists: filtered train: 14; filtered validation: 8; unfiltered train: 39; union 39 of 58; subset 19 proteins.
A relative of a listed protein (a paralog, another kinase of the same family) is not removed, so the subset is a lower bound of the overlap.
Subset: 19 proteins in 16 clusters, 10841 residues, 516 positives (rate 0.0476); folds ['0', '1', '2', '3', '4'].
Proteins: O14733 (fold 4, 419 residues, 13 positives), O14965 (fold 2, 403 residues, 61 positives), O75385 (fold 2, 1050 residues, 10 positives), O75716 (fold 3, 305 residues, 6 positives), P04629 (fold 3, 796 residues, 5 positives), P10721 (fold 4, 976 residues, 11 positives), P28482 (fold 0, 360 residues, 106 positives), P45983 (fold 0, 427 residues, 29 positives), P49137 (fold 2, 400 residues, 15 positives), P49336 (fold 4, 464 residues, 8 positives), P50613 (fold 0, 346 residues, 8 positives), P53779 (fold 0, 464 residues, 29 positives), Q04771 (fold 1, 509 residues, 166 positives), Q13043 (fold 3, 487 residues, 4 positives), Q13177 (fold 4, 524 residues, 1 positives), Q13546 (fold 1, 671 residues, 4 positives), Q92918 (fold 2, 833 residues, 18 positives), Q99558 (fold 4, 947 residues, 5 positives), Q9NWZ3 (fold 2, 460 residues, 17 positives)

| model | runs | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC |
|---|---|---|---|---|---|
| ESM2+MLP | 3 seeds | 0.1322 ± 0.0117 | 0.1437 ± 0.0159 | 0.0989 ± 0.0136 | 0.7442 ± 0.0378 |
| ESM2+MCNN | 3 seeds | 0.1302 ± 0.0027 | 0.1406 ± 0.0020 | 0.1038 ± 0.0036 | 0.7684 ± 0.0052 |
| ESM2+Pairformer+MCNN | 3 seeds | 0.1486 ± 0.0059 | 0.1572 ± 0.0060 | 0.1480 ± 0.0186 | 0.8164 ± 0.0170 |
| ESM2+Geometry+MCNN | 3 seeds | 0.1344 ± 0.0060 | 0.1423 ± 0.0054 | 0.1145 ± 0.0143 | 0.7942 ± 0.0172 |
| ESM2+Probe+MCNN | 3 seeds | 0.1561 ± 0.0047 | 0.1653 ± 0.0033 | 0.1270 ± 0.0065 | 0.7972 ± 0.0145 |
| DeepCoF-MCNN | 3 seeds | 0.1431 ± 0.0078 | 0.1513 ± 0.0069 | 0.1201 ± 0.0087 | 0.7646 ± 0.0161 |
| LBS-pLM (published) | 1 | 0.0871 | 0.1024 | 0.0922 | 0.7325 |
| P2Rank (published, probability) | 1 | 0.0879 | 0.1127 | 0.0706 | 0.6223 |
| random scores | 200 draws | 0.0603 | 0.0703 | 0.0482 | 0.4991 |

Own models are out of fold. The subset is small, so the scores move with a few proteins; no interval and no test.
