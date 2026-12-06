Single-label test scores: 44 proteins, 18683 scored residues, 984 positives (5.27%); unknown residues left out

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | micro AUPR without fold 0 | AUROC |
|---|---|---|---|---|---|
| ESM2+MLP (3 seeds) | 0.0869 ± 0.0045 | 0.1104 ± 0.0043 | 0.0874 ± 0.0049 | 0.0517 ± 0.0007 | 0.6627 ± 0.0124 |
| ESM2+MCNN (3 seeds) | 0.0874 ± 0.0043 | 0.1105 ± 0.0060 | 0.0790 ± 0.0113 | 0.0503 ± 0.0023 | 0.6215 ± 0.0425 |
| ESM2+Pairformer+MCNN (3 seeds) | 0.1266 ± 0.0100 | 0.1458 ± 0.0087 | 0.1157 ± 0.0180 | 0.0768 ± 0.0090 | 0.7151 ± 0.0431 |
| ESM2+Geometry+MCNN (3 seeds) | 0.0932 ± 0.0024 | 0.1140 ± 0.0027 | 0.0819 ± 0.0059 | 0.0532 ± 0.0028 | 0.6542 ± 0.0180 |
| ESM2+Probe+MCNN (3 seeds) | 0.1239 ± 0.0082 | 0.1488 ± 0.0102 | 0.0853 ± 0.0150 | 0.0664 ± 0.0128 | 0.5663 ± 0.0565 |
| DeepCoF-MCNN (3 seeds) | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |
| DeepCoF-MCNN, labels permuted (seed 2026) | 0.0599 | 0.0805 | 0.0523 | 0.0325 | 0.5294 |
| random scores (mean of 200 draws) | 0.0559 | 0.0766 | 0.0532 | 0.0339 | 0.4998 |
