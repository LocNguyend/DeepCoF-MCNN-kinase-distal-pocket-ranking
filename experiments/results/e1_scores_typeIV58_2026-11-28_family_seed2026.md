Test scores, 2026-11-28, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| w2_4_8-f1280 | 0.1189 | 0.1339 | 0.1137 | 0.7919 | 0.2435 | 0.1551 | 0.0745 | 0.1145 | 0.0386 | 0.0718 |
| w4_8_16-f1280 | 0.1158 | 0.1298 | 0.0900 | 0.7650 | 0.2371 | 0.1246 | 0.1033 | 0.0894 | 0.0345 | 0.0648 |
| w8_16_32-f1280 | 0.1099 | 0.1280 | 0.1172 | 0.7835 | 0.2519 | 0.1826 | 0.0669 | 0.0862 | 0.0342 | 0.0713 |
| w16_32_64-f1280 | 0.1198 | 0.1404 | 0.1405 | 0.8011 | 0.2544 | 0.1655 | 0.0831 | 0.1030 | 0.0445 | 0.0794 |
| w4_8-f64 | 0.1110 | 0.1269 | 0.0851 | 0.7766 | 0.2602 | 0.0868 | 0.0749 | 0.0821 | 0.0415 | 0.0655 |
| w4_8-f128 | 0.1008 | 0.1183 | 0.0911 | 0.7728 | 0.2446 | 0.0666 | 0.0738 | 0.0857 | 0.0415 | 0.0594 |
| w4_8-f256 | 0.1088 | 0.1269 | 0.1292 | 0.7921 | 0.2405 | 0.1445 | 0.0728 | 0.0783 | 0.0416 | 0.0659 |
| w4_8-f1280 | 0.1153 | 0.1291 | 0.1030 | 0.7829 | 0.2418 | 0.1579 | 0.0850 | 0.0947 | 0.0347 | 0.0738 |
| w4_8_16-f64 | 0.1044 | 0.1196 | 0.0845 | 0.7682 | 0.2455 | 0.0931 | 0.0713 | 0.0809 | 0.0405 | 0.0642 |
| w4_8_16-f128 | 0.1065 | 0.1215 | 0.0955 | 0.7972 | 0.2490 | 0.1076 | 0.0780 | 0.0846 | 0.0415 | 0.0730 |
| w4_8_16-f256 | 0.1087 | 0.1242 | 0.0942 | 0.7937 | 0.2313 | 0.1341 | 0.0763 | 0.0719 | 0.0420 | 0.0647 |
| w4_8_16_32-f64 | 0.1069 | 0.1217 | 0.0968 | 0.7769 | 0.2405 | 0.0699 | 0.0770 | 0.0741 | 0.0459 | 0.0613 |
| w4_8_16_32-f128 | 0.1045 | 0.1190 | 0.0895 | 0.7775 | 0.2362 | 0.0887 | 0.0678 | 0.0763 | 0.0403 | 0.0626 |
| w4_8_16_32-f256 | 0.1080 | 0.1215 | 0.0895 | 0.7796 | 0.2401 | 0.0923 | 0.0719 | 0.0767 | 0.0430 | 0.0622 |
| w4_8_16_32-f1280 | 0.1290 | 0.1479 | 0.1385 | 0.7790 | 0.2541 | 0.1356 | 0.0919 | 0.1121 | 0.0362 | 0.0737 |
| w4_8_16_32_64-f64 | 0.1096 | 0.1243 | 0.0973 | 0.7864 | 0.2484 | 0.1012 | 0.0852 | 0.0790 | 0.0385 | 0.0671 |
| w4_8_16_32_64-f128 | 0.1025 | 0.1183 | 0.0949 | 0.7780 | 0.2396 | 0.0650 | 0.0707 | 0.0749 | 0.0444 | 0.0596 |
| w4_8_16_32_64-f256 | 0.1075 | 0.1263 | 0.1329 | 0.7814 | 0.2310 | 0.0900 | 0.0792 | 0.0770 | 0.0446 | 0.0682 |
| w4_8_16_32_64-f1280 | 0.1152 | 0.1314 | 0.1100 | 0.7909 | 0.2469 | 0.1404 | 0.0776 | 0.1071 | 0.0369 | 0.0703 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- w2_4_8-f1280: ESM2-MCNN+SGQ-p0.3-w2_4_8.tsv, sha256 44578a703507d4fd; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f1280: ESM2-MCNN+SGQ-p0.3.tsv, sha256 9c9211f923343ecc; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w8_16_32-f1280: ESM2-MCNN+SGQ-p0.3-w8_16_32.tsv, sha256 9b7367f78081d332; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w16_32_64-f1280: ESM2-MCNN+SGQ-p0.3-w16_32_64.tsv, sha256 c944b55c8ffda967; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f64: ESM2-MCNN+SGQ-p0.3-w4_8-f64.tsv, sha256 888dc9f3b51cc475; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f128: ESM2-MCNN+SGQ-p0.3-w4_8-f128.tsv, sha256 07ce64ce68494e19; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f256: ESM2-MCNN+SGQ-p0.3-w4_8-f256.tsv, sha256 60af05a549d1ac02; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f1280: ESM2-MCNN+SGQ-p0.3-w4_8.tsv, sha256 f4223ae6da382a77; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f64: ESM2-MCNN+SGQ-p0.3-f64.tsv, sha256 ac36b96e8b461def; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f128: ESM2-MCNN+SGQ-p0.3-f128.tsv, sha256 cf765bd31084692b; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f256: ESM2-MCNN+SGQ-p0.3-f256.tsv, sha256 0c7a429e643a9d20; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f64: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f64.tsv, sha256 a8eb5862059413c5; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f128: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f128.tsv, sha256 18165b4348b97cf9; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f256: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f256.tsv, sha256 2825f7f0c6258fe0; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f1280: ESM2-MCNN+SGQ-p0.3-w4_8_16_32.tsv, sha256 6aa7e46555b15994; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f64: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f64.tsv, sha256 1b38f293a23d5428; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f128: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f128.tsv, sha256 25df84952dfb8eb8; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f256: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f256.tsv, sha256 0888efe093d52a97; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f1280: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64.tsv, sha256 8f030078a9635a16; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
