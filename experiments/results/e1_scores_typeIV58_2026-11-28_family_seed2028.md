Test scores, 2026-11-28, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| w2_4_8-f1280 | 0.1168 | 0.1366 | 0.1259 | 0.7805 | 0.2603 | 0.1214 | 0.0788 | 0.1010 | 0.0396 | 0.0663 |
| w4_8_16-f1280 | 0.1134 | 0.1323 | 0.0897 | 0.7507 | 0.2542 | 0.1252 | 0.0746 | 0.1066 | 0.0400 | 0.0627 |
| w8_16_32-f1280 | 0.1164 | 0.1374 | 0.1270 | 0.7875 | 0.2688 | 0.1268 | 0.0743 | 0.0982 | 0.0381 | 0.0719 |
| w16_32_64-f1280 | 0.1147 | 0.1329 | 0.1111 | 0.7740 | 0.2594 | 0.1086 | 0.0728 | 0.0992 | 0.0415 | 0.0598 |
| w4_8-f64 | 0.1017 | 0.1198 | 0.0979 | 0.7437 | 0.2203 | 0.0815 | 0.0636 | 0.0611 | 0.0389 | 0.0567 |
| w4_8-f128 | 0.0990 | 0.1170 | 0.0881 | 0.7375 | 0.2143 | 0.0761 | 0.0602 | 0.0659 | 0.0424 | 0.0584 |
| w4_8-f256 | 0.1048 | 0.1215 | 0.0951 | 0.7254 | 0.2191 | 0.0706 | 0.0681 | 0.0692 | 0.0429 | 0.0586 |
| w4_8-f1280 | 0.1123 | 0.1371 | 0.1463 | 0.7758 | 0.2594 | 0.1089 | 0.0735 | 0.0919 | 0.0421 | 0.0664 |
| w4_8_16-f64 | 0.0960 | 0.1163 | 0.1032 | 0.7387 | 0.2234 | 0.0666 | 0.0682 | 0.0642 | 0.0393 | 0.0585 |
| w4_8_16-f128 | 0.0973 | 0.1140 | 0.0855 | 0.7718 | 0.2257 | 0.0704 | 0.0608 | 0.0727 | 0.0427 | 0.0587 |
| w4_8_16-f256 | 0.1036 | 0.1199 | 0.1009 | 0.7522 | 0.2203 | 0.0672 | 0.0639 | 0.0649 | 0.0443 | 0.0572 |
| w4_8_16_32-f64 | 0.0983 | 0.1182 | 0.1013 | 0.7529 | 0.2224 | 0.0807 | 0.0685 | 0.0611 | 0.0416 | 0.0581 |
| w4_8_16_32-f128 | 0.1004 | 0.1183 | 0.0902 | 0.7768 | 0.2518 | 0.0748 | 0.0664 | 0.0639 | 0.0437 | 0.0591 |
| w4_8_16_32-f256 | 0.1032 | 0.1211 | 0.1011 | 0.7426 | 0.2201 | 0.0726 | 0.0696 | 0.0721 | 0.0439 | 0.0617 |
| w4_8_16_32-f1280 | 0.1184 | 0.1396 | 0.1286 | 0.7931 | 0.2700 | 0.1170 | 0.0691 | 0.1087 | 0.0399 | 0.0621 |
| w4_8_16_32_64-f64 | 0.0999 | 0.1183 | 0.0937 | 0.7418 | 0.2180 | 0.0738 | 0.0645 | 0.0618 | 0.0475 | 0.0576 |
| w4_8_16_32_64-f128 | 0.0951 | 0.1151 | 0.0880 | 0.7409 | 0.2134 | 0.0714 | 0.0605 | 0.0593 | 0.0461 | 0.0571 |
| w4_8_16_32_64-f256 | 0.1061 | 0.1257 | 0.0930 | 0.7458 | 0.2462 | 0.0691 | 0.0693 | 0.0681 | 0.0464 | 0.0610 |
| w4_8_16_32_64-f1280 | 0.1141 | 0.1315 | 0.0873 | 0.7514 | 0.2526 | 0.1146 | 0.0778 | 0.1088 | 0.0415 | 0.0620 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- w2_4_8-f1280: ESM2-MCNN+SGQ-p0.3-w2_4_8-s2028.tsv, sha256 da01fb7f854722a1; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f1280: ESM2-MCNN+SGQ-p0.3-s2028.tsv, sha256 103ab4a2fa4b75be; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w8_16_32-f1280: ESM2-MCNN+SGQ-p0.3-w8_16_32-s2028.tsv, sha256 678808a53581d7aa; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w16_32_64-f1280: ESM2-MCNN+SGQ-p0.3-w16_32_64-s2028.tsv, sha256 579bd74efc415efd; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f64: ESM2-MCNN+SGQ-p0.3-w4_8-f64-s2028.tsv, sha256 cc72e8020b877e0b; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f128: ESM2-MCNN+SGQ-p0.3-w4_8-f128-s2028.tsv, sha256 8df8cd1b26756537; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f256: ESM2-MCNN+SGQ-p0.3-w4_8-f256-s2028.tsv, sha256 ab600c2707d3d46a; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8-f1280: ESM2-MCNN+SGQ-p0.3-w4_8-s2028.tsv, sha256 ccdcbffe838bae2d; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f64: ESM2-MCNN+SGQ-p0.3-f64-s2028.tsv, sha256 e95e504f83f0e523; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f128: ESM2-MCNN+SGQ-p0.3-f128-s2028.tsv, sha256 2710f02b09214681; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16-f256: ESM2-MCNN+SGQ-p0.3-f256-s2028.tsv, sha256 3fe2292a85c65c2e; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f64: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f64-s2028.tsv, sha256 9e97695c0af7a0ce; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f128: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f128-s2028.tsv, sha256 7f4073a520a5c2dc; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f256: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-f256-s2028.tsv, sha256 5abac079b9107c56; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32-f1280: ESM2-MCNN+SGQ-p0.3-w4_8_16_32-s2028.tsv, sha256 0acd3a47e6dac34c; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f64: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f64-s2028.tsv, sha256 f702c3ceab9ca162; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f128: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f128-s2028.tsv, sha256 6fb4b0c009f3ae5a; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f256: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-f256-s2028.tsv, sha256 975f81e0adfdb25a; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- w4_8_16_32_64-f1280: ESM2-MCNN+SGQ-p0.3-w4_8_16_32_64-s2028.tsv, sha256 b3d55c4878d04de1; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
