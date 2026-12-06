Test scores, 2026-11-30, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | 0.1134 | 0.1323 | 0.0897 | 0.7507 | 0.2542 | 0.1252 | 0.0746 | 0.1066 | 0.0400 | 0.0627 |
| DeepCoF-MCNN-shufS | 0.1121 | 0.1274 | 0.1076 | 0.7927 | 0.2534 | 0.1032 | 0.0964 | 0.0666 | 0.0401 | 0.0586 |
| DeepCoF-MCNN-shufG | 0.1159 | 0.1432 | 0.1235 | 0.7757 | 0.2663 | 0.1428 | 0.0832 | 0.1044 | 0.0401 | 0.0731 |
| DeepCoF-MCNN-shufQ | 0.0939 | 0.1183 | 0.0909 | 0.7378 | 0.2464 | 0.1285 | 0.0639 | 0.0706 | 0.0383 | 0.0568 |
| DeepCoF-MCNN-shufSGQ | 0.0997 | 0.1153 | 0.0875 | 0.7765 | 0.2209 | 0.0981 | 0.0590 | 0.0529 | 0.0368 | 0.0553 |
| ESM2+MCNN | 0.0862 | 0.1035 | 0.0699 | 0.7106 | 0.2315 | 0.0601 | 0.0583 | 0.0553 | 0.0329 | 0.0496 |
| ESM2+MCNN-w4_8_16_32_64 | 0.1032 | 0.1193 | 0.0866 | 0.7717 | 0.2429 | 0.0647 | 0.0575 | 0.0540 | 0.0406 | 0.0518 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

Every average precision and AUROC of every protein and of the pool equals scikit-learn (58 + 1 groups).

- DeepCoF-MCNN: ESM2-MCNN+SGQ-p0.3-s2028.tsv, sha256 103ab4a2fa4b75be
- DeepCoF-MCNN-shufS: ESM2-MCNN+SGQ-p0.3-shufS-s2028.tsv, sha256 584bf276f5feda2e
- DeepCoF-MCNN-shufG: ESM2-MCNN+SGQ-p0.3-shufG-s2028.tsv, sha256 210c83486118d985
- DeepCoF-MCNN-shufQ: ESM2-MCNN+SGQ-p0.3-shufQ-s2028.tsv, sha256 3000cd7954d19aa2
- DeepCoF-MCNN-shufSGQ: ESM2-MCNN+SGQ-p0.3-shufSGQ-s2028.tsv, sha256 3aba81a856c02e05
- ESM2+MCNN: ESM2-MCNN-p0.3-s2028.tsv, sha256 0a5e8a60c4f8ebb3
- ESM2+MCNN-w4_8_16_32_64: ESM2-MCNN-p0.3-w4_8_16_32_64-s2028.tsv, sha256 e643a3cb85ae6255
