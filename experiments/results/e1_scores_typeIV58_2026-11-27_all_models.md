Test scores, 2026-11-27, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| ESM2+MLP | 0.0879 | 0.1075 | 0.0725 | 0.7390 | 0.2355 | 0.0739 | 0.0568 | 0.0582 | 0.0337 | 0.0529 |
| ESM2+MCNN | 0.0846 | 0.1026 | 0.0715 | 0.7217 | 0.2234 | 0.0642 | 0.0600 | 0.0555 | 0.0341 | 0.0482 |
| ESM2+Probe+MCNN | 0.1317 | 0.1443 | 0.1007 | 0.7902 | 0.2511 | 0.0787 | 0.1145 | 0.0723 | 0.0522 | 0.0686 |
| ESM2+Pairformer+MCNN | 0.1056 | 0.1205 | 0.1013 | 0.7820 | 0.2330 | 0.1291 | 0.0671 | 0.0708 | 0.0358 | 0.0612 |
| ESM2+Geometry+MCNN | 0.0895 | 0.1070 | 0.0796 | 0.7564 | 0.2341 | 0.0669 | 0.0561 | 0.0594 | 0.0364 | 0.0527 |
| DeepCoF-MCNN | 0.1158 | 0.1298 | 0.0900 | 0.7650 | 0.2371 | 0.1246 | 0.1033 | 0.0894 | 0.0345 | 0.0648 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- ESM2+MLP: ESM2-MLP-p0.3.tsv, sha256 1a6784d0fef3f85c; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+MCNN: ESM2-MCNN-p0.3.tsv, sha256 17dca3dd83bf6aeb; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Probe+MCNN: ESM2-MCNN+Q-p0.3.tsv, sha256 2683417f37da940f; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Pairformer+MCNN: ESM2-MCNN+S-p0.3.tsv, sha256 2a7b602cc045bf04; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Geometry+MCNN: ESM2-MCNN+G-p0.3.tsv, sha256 6957fa5ce92f7dc7; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN: ESM2-MCNN+SGQ-p0.3.tsv, sha256 9c9211f923343ecc; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
