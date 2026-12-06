Test scores, 2026-11-27, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| ESM2+MLP | 0.0879 | 0.1075 | 0.0725 | 0.7390 | 0.2355 | 0.0739 | 0.0568 | 0.0582 | 0.0337 | 0.0529 |
| ESM2+MCNN | 0.0846 | 0.1026 | 0.0715 | 0.7217 | 0.2234 | 0.0642 | 0.0600 | 0.0555 | 0.0341 | 0.0482 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- ESM2+MLP: ESM2-MLP-p0.3.tsv, sha256 1a6784d0fef3f85c; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+MCNN: ESM2-MCNN-p0.3.tsv, sha256 17dca3dd83bf6aeb; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
