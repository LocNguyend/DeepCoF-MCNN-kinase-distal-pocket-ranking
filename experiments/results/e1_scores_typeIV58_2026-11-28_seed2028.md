Test scores, 2026-11-28, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| ESM2+MLP | 0.0823 | 0.0997 | 0.0694 | 0.6431 | 0.2105 | 0.0742 | 0.0543 | 0.0518 | 0.0344 | 0.0455 |
| ESM2+MCNN | 0.0862 | 0.1035 | 0.0699 | 0.7106 | 0.2315 | 0.0601 | 0.0583 | 0.0553 | 0.0329 | 0.0496 |
| ESM2+Probe+MCNN | 0.1251 | 0.1400 | 0.1078 | 0.7707 | 0.2585 | 0.0636 | 0.0970 | 0.0914 | 0.0413 | 0.0692 |
| ESM2+Pairformer+MCNN | 0.0964 | 0.1125 | 0.0992 | 0.7721 | 0.2315 | 0.0757 | 0.0702 | 0.0639 | 0.0356 | 0.0583 |
| ESM2+Geometry+MCNN | 0.0959 | 0.1105 | 0.0941 | 0.7835 | 0.2395 | 0.0679 | 0.0603 | 0.0544 | 0.0393 | 0.0544 |
| DeepCoF-MCNN | 0.1134 | 0.1323 | 0.0897 | 0.7507 | 0.2542 | 0.1252 | 0.0746 | 0.1066 | 0.0400 | 0.0627 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- ESM2+MLP: ESM2-MLP-p0.3-s2028.tsv, sha256 3b8d90a98f9ed27a; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+MCNN: ESM2-MCNN-p0.3-s2028.tsv, sha256 0a5e8a60c4f8ebb3; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Probe+MCNN: ESM2-MCNN+Q-p0.3-s2028.tsv, sha256 d357d7df0e3071bf; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Pairformer+MCNN: ESM2-MCNN+S-p0.3-s2028.tsv, sha256 7011ca1ce95d648d; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Geometry+MCNN: ESM2-MCNN+G-p0.3-s2028.tsv, sha256 6effdbfdbc59afd8; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN: ESM2-MCNN+SGQ-p0.3-s2028.tsv, sha256 103ab4a2fa4b75be; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
