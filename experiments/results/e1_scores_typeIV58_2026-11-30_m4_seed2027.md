Test scores, 2026-11-30, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | 0.1236 | 0.1380 | 0.1025 | 0.7736 | 0.2587 | 0.1020 | 0.0895 | 0.0824 | 0.0394 | 0.0642 |
| DeepCoF-MCNN-shufS | 0.1195 | 0.1336 | 0.1104 | 0.7777 | 0.2618 | 0.0883 | 0.0902 | 0.0813 | 0.0333 | 0.0615 |
| DeepCoF-MCNN-shufG | 0.1263 | 0.1478 | 0.1135 | 0.7624 | 0.2467 | 0.0989 | 0.1012 | 0.0832 | 0.0395 | 0.0708 |
| DeepCoF-MCNN-shufQ | 0.0977 | 0.1120 | 0.0742 | 0.7485 | 0.2164 | 0.1007 | 0.0678 | 0.0590 | 0.0360 | 0.0555 |
| DeepCoF-MCNN-shufSGQ | 0.0866 | 0.1062 | 0.0636 | 0.6978 | 0.2344 | 0.0770 | 0.0594 | 0.0632 | 0.0337 | 0.0458 |
| ESM2+MCNN | 0.0911 | 0.1087 | 0.0680 | 0.7163 | 0.2314 | 0.0760 | 0.0558 | 0.0604 | 0.0328 | 0.0483 |
| ESM2+MCNN-w4_8_16_32_64 | 0.1025 | 0.1166 | 0.0928 | 0.7815 | 0.2344 | 0.0718 | 0.0518 | 0.0602 | 0.0398 | 0.0525 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

Every average precision and AUROC of every protein and of the pool equals scikit-learn (58 + 1 groups).

- DeepCoF-MCNN: ESM2-MCNN+SGQ-p0.3-s2027.tsv, sha256 ecadc65ae4a59efd
- DeepCoF-MCNN-shufS: ESM2-MCNN+SGQ-p0.3-shufS-s2027.tsv, sha256 00d8c7c9239cc2b6
- DeepCoF-MCNN-shufG: ESM2-MCNN+SGQ-p0.3-shufG-s2027.tsv, sha256 03fb845b48ff65c7
- DeepCoF-MCNN-shufQ: ESM2-MCNN+SGQ-p0.3-shufQ-s2027.tsv, sha256 75d79da031546bd3
- DeepCoF-MCNN-shufSGQ: ESM2-MCNN+SGQ-p0.3-shufSGQ-s2027.tsv, sha256 4317f47f0d84d776
- ESM2+MCNN: ESM2-MCNN-p0.3-s2027.tsv, sha256 da76f8802e75e83c
- ESM2+MCNN-w4_8_16_32_64: ESM2-MCNN-p0.3-w4_8_16_32_64-s2027.tsv, sha256 f2b4a4bfc908c1e7
