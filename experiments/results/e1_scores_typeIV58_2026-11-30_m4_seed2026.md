Test scores, 2026-11-30, tools/e1_score_typeIV58.py
58 proteins in 45 clusters, 35188 residues, 1295 positives, positive rate 0.0368

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | 0.1158 | 0.1298 | 0.0900 | 0.7650 | 0.2371 | 0.1246 | 0.1033 | 0.0894 | 0.0345 | 0.0648 |
| DeepCoF-MCNN-shufS | 0.1210 | 0.1343 | 0.1099 | 0.7937 | 0.2482 | 0.0940 | 0.0972 | 0.0865 | 0.0368 | 0.0613 |
| DeepCoF-MCNN-shufG | 0.1155 | 0.1333 | 0.1084 | 0.7785 | 0.2532 | 0.1283 | 0.0832 | 0.0886 | 0.0374 | 0.0723 |
| DeepCoF-MCNN-shufQ | 0.0905 | 0.1091 | 0.0873 | 0.7576 | 0.2284 | 0.1344 | 0.0612 | 0.0643 | 0.0324 | 0.0588 |
| DeepCoF-MCNN-shufSGQ | 0.0900 | 0.1097 | 0.0974 | 0.7199 | 0.2366 | 0.0661 | 0.0531 | 0.0583 | 0.0357 | 0.0492 |
| ESM2+MCNN | 0.0846 | 0.1026 | 0.0715 | 0.7217 | 0.2234 | 0.0642 | 0.0600 | 0.0555 | 0.0341 | 0.0482 |
| ESM2+MCNN-w4_8_16_32_64 | 0.0855 | 0.1030 | 0.0742 | 0.7334 | 0.2213 | 0.0685 | 0.0562 | 0.0618 | 0.0337 | 0.0491 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

- DeepCoF-MCNN: ESM2-MCNN+SGQ-p0.3.tsv, sha256 9c9211f923343ecc; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN-shufS: ESM2-MCNN+SGQ-p0.3-shufS.tsv, sha256 6196a7ae6e078ed6; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN-shufG: ESM2-MCNN+SGQ-p0.3-shufG.tsv, sha256 c64992aeacaa4e2f; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN-shufQ: ESM2-MCNN+SGQ-p0.3-shufQ.tsv, sha256 f7e58446e0fb1a34; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- DeepCoF-MCNN-shufSGQ: ESM2-MCNN+SGQ-p0.3-shufSGQ.tsv, sha256 0ed468ebbc850e36; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+MCNN: ESM2-MCNN-p0.3.tsv, sha256 17dca3dd83bf6aeb; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
- ESM2+MCNN-w4_8_16_32_64: ESM2-MCNN-p0.3-w4_8_16_32_64.tsv, sha256 7e895f87e2ccb816; average precision and AUROC of every protein and of the pool equal scikit-learn (58 + 1 groups)
