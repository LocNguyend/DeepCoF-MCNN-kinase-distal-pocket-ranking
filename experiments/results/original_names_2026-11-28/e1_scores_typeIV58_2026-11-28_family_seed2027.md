Test scores, 2026-11-28, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| w2_4_8-f1280 | 0.1297 | 0.1477 | 0.1411 | 0.7863 | 0.2492 | 0.1137 | 0.0936 | 0.0902 | 0.0458 | 0.0722 |
| w4_8_16-f1280 | 0.1236 | 0.1380 | 0.1025 | 0.7736 | 0.2587 | 0.1020 | 0.0895 | 0.0824 | 0.0394 | 0.0642 |
| w8_16_32-f1280 | 0.1181 | 0.1369 | 0.1314 | 0.7755 | 0.2310 | 0.1080 | 0.0819 | 0.0914 | 0.0404 | 0.0688 |
| w16_32_64-f1280 | 0.1213 | 0.1339 | 0.0915 | 0.7588 | 0.2408 | 0.1098 | 0.0898 | 0.0790 | 0.0404 | 0.0648 |
| w4_8-f64 | 0.1073 | 0.1236 | 0.1130 | 0.7643 | 0.2168 | 0.1194 | 0.0688 | 0.0622 | 0.0400 | 0.0649 |
| w4_8-f128 | 0.0979 | 0.1163 | 0.1070 | 0.7586 | 0.2179 | 0.0936 | 0.0727 | 0.0612 | 0.0395 | 0.0612 |
| w4_8-f256 | 0.1102 | 0.1232 | 0.0937 | 0.7794 | 0.2322 | 0.0764 | 0.0716 | 0.0756 | 0.0371 | 0.0579 |
| w4_8-f1280 | 0.1195 | 0.1324 | 0.0990 | 0.7756 | 0.2321 | 0.1130 | 0.0800 | 0.0881 | 0.0336 | 0.0684 |
| w4_8_16-f64 | 0.1047 | 0.1216 | 0.1189 | 0.7799 | 0.2188 | 0.1084 | 0.0686 | 0.0635 | 0.0386 | 0.0632 |
| w4_8_16-f128 | 0.1000 | 0.1163 | 0.0752 | 0.6823 | 0.2072 | 0.0688 | 0.0680 | 0.0678 | 0.0425 | 0.0579 |
| w4_8_16-f256 | 0.1024 | 0.1180 | 0.0905 | 0.7757 | 0.2301 | 0.0738 | 0.0662 | 0.0655 | 0.0411 | 0.0572 |
| w4_8_16_32-f64 | 0.1011 | 0.1195 | 0.1075 | 0.7628 | 0.2136 | 0.0858 | 0.0726 | 0.0635 | 0.0400 | 0.0598 |
| w4_8_16_32-f128 | 0.1003 | 0.1170 | 0.1148 | 0.8007 | 0.2344 | 0.1274 | 0.0683 | 0.0606 | 0.0394 | 0.0629 |
| w4_8_16_32-f256 | 0.1010 | 0.1169 | 0.0870 | 0.7686 | 0.2306 | 0.0797 | 0.0667 | 0.0592 | 0.0403 | 0.0586 |
| w4_8_16_32-f1280 | 0.1211 | 0.1417 | 0.1412 | 0.7731 | 0.2553 | 0.1125 | 0.0871 | 0.0853 | 0.0317 | 0.0669 |
| w4_8_16_32_64-f64 | 0.0998 | 0.1174 | 0.1117 | 0.7589 | 0.2114 | 0.0835 | 0.0679 | 0.0608 | 0.0439 | 0.0576 |
| w4_8_16_32_64-f128 | 0.0989 | 0.1152 | 0.1164 | 0.7895 | 0.2381 | 0.1056 | 0.0702 | 0.0599 | 0.0388 | 0.0604 |
| w4_8_16_32_64-f256 | 0.1023 | 0.1189 | 0.0874 | 0.7779 | 0.2336 | 0.0817 | 0.0650 | 0.0650 | 0.0413 | 0.0605 |
| w4_8_16_32_64-f1280 | 0.1223 | 0.1332 | 0.1095 | 0.7825 | 0.2349 | 0.1163 | 0.0829 | 0.0798 | 0.0473 | 0.0678 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- w2_4_8-f1280: ESM2-MCNN+SGQ-p0.3-w2_4_8-s2027.tsv, sha256 ae119477abca9857; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f1280: ESM2-MCNN+SGQ-p0.3-s2027.tsv, sha256 ecadc65ae4a59efd; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w8_16_32-f1280: ESM2-MCNN+SGQ-p0.3-w8_16_32-s2027.tsv, sha256 f979611d90a751ff; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w16_32_64-f1280: ESM2-MCNN+SGQ-p0.3-w16_32_64-s2027.tsv, sha256 d98a1321dbdb368f; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f64: ESM2-MCNN+SGQ-p0.3-w4_8-f64-s2027.tsv, sha256 aa50625415bc60d5; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f128: ESM2-MCNN+SGQ-p0.3-w4_8-f128-s2027.tsv, sha256 eac2245e56a7bad4; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f256: ESM2-MCNN+SGQ-p0.3-w4_8-f256-s2027.tsv, sha256 008dc8ede3fc5aa2; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f1280: ESM2-MCNN+SGQ-p0.3-w4_8-s2027.tsv, sha256 12868b308aa043d3; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f64: ESM2-MCNN+SGQ-p0.3-f64-s2027.tsv, sha256 5b89d8fbb8847780; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f128: ESM2-MCNN+SGQ-p0.3-f128-s2027.tsv, sha256 01f7ced300a1a61f; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f256: ESM2-MCNN+SGQ-p0.3-f256-s2027.tsv, sha256 991b14807c7eaed3; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f64: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f64-s2027.tsv, sha256 5b2f4684b6e9a378; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f128: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f128-s2027.tsv, sha256 876ad4074c1e7c13; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f256: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f256-s2027.tsv, sha256 79624a436911a524; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f1280: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-s2027.tsv, sha256 9ba27f1684e77181; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f64: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f64-s2027.tsv, sha256 50d7c3601fcb484e; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f128: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f128-s2027.tsv, sha256 c7b2b4b9ef7e9001; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f256: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f256-s2027.tsv, sha256 3d4ced793bbff73d; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f1280: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-s2027.tsv, sha256 e75b8296f4ace3b6; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
