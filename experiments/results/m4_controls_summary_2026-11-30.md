Mean and standard deviation (n - 1) over 3 seeds, tools/e2_summary.py, 2026-11-30

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.7631 ± 0.0116 | 0.2500 ± 0.0114 | 0.1173 ± 0.0132 | 0.0891 ± 0.0144 | 0.0928 ± 0.0125 | 0.0380 ± 0.0030 | 0.0639 ± 0.0011 |
| DeepCoF-MCNN-shufS | 0.1175 ± 0.0048 | 0.1318 ± 0.0038 | 0.1093 ± 0.0015 | 0.7880 ± 0.0090 | 0.2545 ± 0.0069 | 0.0952 ± 0.0075 | 0.0946 ± 0.0038 | 0.0781 ± 0.0103 | 0.0367 ± 0.0034 | 0.0605 ± 0.0016 |
| DeepCoF-MCNN-shufG | 0.1192 ± 0.0061 | 0.1414 ± 0.0074 | 0.1151 ± 0.0077 | 0.7722 ± 0.0086 | 0.2554 ± 0.0100 | 0.1233 ± 0.0224 | 0.0892 ± 0.0104 | 0.0921 ± 0.0110 | 0.0390 ± 0.0014 | 0.0721 ± 0.0012 |
| DeepCoF-MCNN-shufQ | 0.0940 ± 0.0036 | 0.1131 ± 0.0047 | 0.0841 ± 0.0088 | 0.7480 ± 0.0099 | 0.2304 ± 0.0151 | 0.1212 ± 0.0180 | 0.0643 ± 0.0033 | 0.0646 ± 0.0058 | 0.0356 ± 0.0030 | 0.0570 ± 0.0017 |
| DeepCoF-MCNN-shufSGQ | 0.0921 ± 0.0068 | 0.1104 ± 0.0046 | 0.0828 ± 0.0174 | 0.7314 ± 0.0406 | 0.2306 ± 0.0085 | 0.0804 ± 0.0163 | 0.0572 ± 0.0035 | 0.0581 ± 0.0052 | 0.0354 ± 0.0016 | 0.0501 ± 0.0048 |
| ESM2+MCNN | 0.0873 ± 0.0034 | 0.1049 ± 0.0033 | 0.0698 ± 0.0018 | 0.7162 ± 0.0056 | 0.2288 ± 0.0046 | 0.0668 ± 0.0083 | 0.0580 ± 0.0021 | 0.0571 ± 0.0029 | 0.0333 ± 0.0007 | 0.0487 ± 0.0008 |
| ESM2+MCNN-w4_8_16_32_64 | 0.0971 ± 0.0100 | 0.1130 ± 0.0087 | 0.0845 ± 0.0095 | 0.7622 ± 0.0254 | 0.2329 ± 0.0109 | 0.0683 ± 0.0036 | 0.0552 ± 0.0030 | 0.0587 ± 0.0041 | 0.0380 ± 0.0038 | 0.0511 ± 0.0018 |
| random scores (mean of 200 draws) | 0.0434 ± 0.0000 | 0.0604 ± 0.0000 | 0.0372 ± 0.0000 | 0.5006 ± 0.0000 | 0.1575 ± 0.0000 | 0.0410 ± 0.0000 | 0.0269 ± 0.0000 | 0.0251 ± 0.0000 | 0.0177 ± 0.0000 | 0.0246 ± 0.0000 |

micro AUPR of every seed (files in the order given: 2026, 2027, 2028)

| model | file 1 | file 2 | file 3 |
|---|---|---|---|
| DeepCoF-MCNN | 0.0900 | 0.1025 | 0.0897 |
| DeepCoF-MCNN-shufS | 0.1099 | 0.1104 | 0.1076 |
| DeepCoF-MCNN-shufG | 0.1084 | 0.1135 | 0.1235 |
| DeepCoF-MCNN-shufQ | 0.0873 | 0.0742 | 0.0909 |
| DeepCoF-MCNN-shufSGQ | 0.0974 | 0.0636 | 0.0875 |
| ESM2+MCNN | 0.0715 | 0.0680 | 0.0699 |
| ESM2+MCNN-w4_8_16_32_64 | 0.0742 | 0.0928 | 0.0866 |
| random scores (mean of 200 draws) | 0.0372 | 0.0372 | 0.0372 |

Source: tools/m4_run.py on the server (C:/jupyter/Luck/ATPbinding-botlz/boltz_e0) on 2026-11-30, from the three files
experiments/results/e1_scores_typeIV58_2026-11-30_m4_seed{2026,2027,2028}.md, which carry the sha256 of every prediction file.
The shuffled feature folders were written by tools/m4_shuffle_features.py (derangement, seed 2026; q 58 proteins, g 55, s 58).
Parameters asserted by m4_run.py: every shuffle arm 250,307 (DeepCoF-MCNN, d_G = 5); ESM2+MCNN-w4_8_16_32_64 249,729, with no Boltz-2 input.
