Test scores, 2026-11-28, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| ESM2+MLP | 0.0880 | 0.1037 | 0.0673 | 0.7221 | 0.2133 | 0.0713 | 0.0578 | 0.0554 | 0.0336 | 0.0469 |
| ESM2+MCNN | 0.0911 | 0.1087 | 0.0680 | 0.7163 | 0.2314 | 0.0760 | 0.0558 | 0.0604 | 0.0328 | 0.0483 |
| ESM2+Probe+MCNN | 0.1400 | 0.1490 | 0.0889 | 0.7764 | 0.2469 | 0.0832 | 0.1085 | 0.0965 | 0.0461 | 0.0733 |
| ESM2+Pairformer+MCNN | 0.1026 | 0.1195 | 0.1058 | 0.7854 | 0.2369 | 0.1668 | 0.0654 | 0.0661 | 0.0363 | 0.0685 |
| ESM2+Geometry+MCNN | 0.0919 | 0.1059 | 0.0675 | 0.7398 | 0.2120 | 0.0902 | 0.0622 | 0.0510 | 0.0358 | 0.0527 |
| DeepCoF-MCNN | 0.1236 | 0.1380 | 0.1025 | 0.7736 | 0.2587 | 0.1020 | 0.0895 | 0.0824 | 0.0394 | 0.0642 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- ESM2+MLP: ESM2-MLP-p0.3-s2027.tsv, sha256 13a79136b55c1163; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+MCNN: ESM2-MCNN-p0.3-s2027.tsv, sha256 da76f8802e75e83c; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Probe+MCNN: ESM2-MCNN+Q-p0.3-s2027.tsv, sha256 9d6e15144c05ab51; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Pairformer+MCNN: ESM2-MCNN+S-p0.3-s2027.tsv, sha256 ff33a224908476d0; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+Geometry+MCNN: ESM2-MCNN+G-p0.3-s2027.tsv, sha256 4adaf030fde68d0a; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN: ESM2-MCNN+SGQ-p0.3-s2027.tsv, sha256 ecadc65ae4a59efd; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
