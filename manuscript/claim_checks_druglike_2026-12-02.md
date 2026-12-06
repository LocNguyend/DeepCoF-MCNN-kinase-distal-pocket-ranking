# Kiem lai §3.4 (Table 12) – 2026-12-02

Doi chieu Table 12 voi `experiments/results/m7_druglike_2026-11-30.md` (sha256 doi voi manifest); nhan tinh lai tu `c1_protein_labels_typeIV58.tsv`; khang dinh C447 duoc thu lai tren moi cap model va moi do; muc ngau nhien dung numpy rieng (100 lan, khong co scikit-learn). Khong tinh lai diem tu file du doan tho (khong co o may nay).

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| sha256 m7_druglike_2026-11-30.md | True | True | ok |
| Table 12 ESM2+MLP full = file m7 | [(0.1003, 0.0033), (0.1235, 0.0035), (0.089, 0.0041), (0.0613, 0.0046), (0.7114, 0.0455)] | [(0.1003, 0.0033), (0.1235, 0.0035), (0.089, 0.0041), (0.0613, 0.0046), (0.7114, 0.0455)] | ok |
| Table 12 ESM2+MLP drug-like = file m7 | [(0.0849, 0.0031), (0.1066, 0.0028), (0.0735, 0.0022), (0.0484, 0.0043), (0.7013, 0.05)] | [(0.0849, 0.0031), (0.1066, 0.0028), (0.0735, 0.0022), (0.0484, 0.0043), (0.7013, 0.05)] | ok |
| Table 12 ESM2+MCNN full = file m7 | [(0.0997, 0.0017), (0.1249, 0.0021), (0.0925, 0.0025), (0.0645, 0.0008), (0.7297, 0.0051)] | [(0.0997, 0.0017), (0.1249, 0.0021), (0.0925, 0.0025), (0.0645, 0.0008), (0.7297, 0.0051)] | ok |
| Table 12 ESM2+MCNN drug-like = file m7 | [(0.0855, 0.0017), (0.1083, 0.0018), (0.0729, 0.0027), (0.0476, 0.0007), (0.7132, 0.0067)] | [(0.0855, 0.0017), (0.1083, 0.0018), (0.0729, 0.0027), (0.0476, 0.0007), (0.7132, 0.0067)] | ok |
| Table 12 ESM2+Pairformer+MCNN full = file m7 | [(0.1151, 0.0048), (0.1373, 0.0037), (0.1281, 0.0008), (0.0818, 0.0037), (0.776, 0.0008)] | [(0.1151, 0.0048), (0.1373, 0.0037), (0.1281, 0.0008), (0.0818, 0.0037), (0.776, 0.0008)] | ok |
| Table 12 ESM2+Pairformer+MCNN drug-like = file m7 | [(0.0982, 0.0045), (0.1186, 0.0037), (0.1031, 0.0074), (0.0591, 0.0064), (0.7595, 0.0104)] | [(0.0982, 0.0045), (0.1186, 0.0037), (0.1031, 0.0074), (0.0591, 0.0064), (0.7595, 0.0104)] | ok |
| Table 12 ESM2+Geometry+MCNN full = file m7 | [(0.1091, 0.0035), (0.1315, 0.0037), (0.1003, 0.0165), (0.0672, 0.0026), (0.7608, 0.0254)] | [(0.1091, 0.0035), (0.1315, 0.0037), (0.1003, 0.0165), (0.0672, 0.0026), (0.7608, 0.0254)] | ok |
| Table 12 ESM2+Geometry+MCNN drug-like = file m7 | [(0.0937, 0.0037), (0.1137, 0.0039), (0.0808, 0.0134), (0.0501, 0.0007), (0.7478, 0.0243)] | [(0.0937, 0.0037), (0.1137, 0.0039), (0.0808, 0.0134), (0.0501, 0.0007), (0.7478, 0.0243)] | ok |
| Table 12 ESM2+Probe+MCNN full = file m7 | [(0.1546, 0.0102), (0.1746, 0.0067), (0.1275, 0.0089), (0.0938, 0.008), (0.7804, 0.007)] | [(0.1546, 0.0102), (0.1746, 0.0067), (0.1275, 0.0089), (0.0938, 0.008), (0.7804, 0.007)] | ok |
| Table 12 ESM2+Probe+MCNN drug-like = file m7 | [(0.1408, 0.0097), (0.1587, 0.0065), (0.1119, 0.0118), (0.0839, 0.0045), (0.7755, 0.0167)] | [(0.1408, 0.0097), (0.1587, 0.0065), (0.1119, 0.0118), (0.0839, 0.0045), (0.7755, 0.0167)] | ok |
| Table 12 DeepCoF-MCNN full = file m7 | [(0.1304, 0.0071), (0.1538, 0.0063), (0.1145, 0.0071), (0.0802, 0.0034), (0.746, 0.0138)] | [(0.1304, 0.0071), (0.1538, 0.0063), (0.1145, 0.0071), (0.0802, 0.0034), (0.746, 0.0138)] | ok |
| Table 12 DeepCoF-MCNN drug-like = file m7 | [(0.1161, 0.0068), (0.1378, 0.0067), (0.1028, 0.0038), (0.0742, 0.0055), (0.7585, 0.0123)] | [(0.1161, 0.0068), (0.1378, 0.0067), (0.1028, 0.0038), (0.0742, 0.0055), (0.7585, 0.0123)] | ok |
| Table 12 random scores (mean of 200 draws) full = file m7 | [(0.0504, 0.0), (0.073, 0.0), (0.0473, 0.0), (0.0309, 0.0), (0.4995, 0.0)] | [(0.0504, 0.0), (0.073, 0.0), (0.0473, 0.0), (0.0309, 0.0), (0.4995, 0.0)] | ok |
| Table 12 random scores (mean of 200 draws) drug-like = file m7 | [(0.041, 0.0), (0.0618, 0.0), (0.0387, 0.0), (0.024, 0.0), (0.4998, 0.0)] | [(0.041, 0.0), (0.0618, 0.0), (0.0387, 0.0), (0.024, 0.0), (0.4998, 0.0)] | ok |
| C442 44 protein; 25,673 residue; positive day du 1,207; drug-like 985 | (44, 25673, 1207, 985) | (44, 25673, 1207, 985) | ok |
| C444 ty le positive: 0.0470 va 0.0384 | ('0.0470', '0.0384') | ('0.0470', '0.0384') | ok |
| C442 44 protein nam trong 35 cum | 35 | 35 | ok |
| C445 moi model thap hon o ca 4 do AUPR duoi nhan drug-like | True | True | ok |
| C445 muc ngau nhien thap hon o 4 AUPR duoi nhan drug-like | True | True | ok |
| C445 DeepCoF-MCNN macro cum / ngau nhien: 0.1304/0.0504 = 2.6; 0.1161/0.0410 = 2.8 | (2.6, 2.8) | (2.6, 2.8) | ok |
| C446 thu tu macro AUPR cum duoi hai nhan | {'full': ['ESM2+Probe+MCNN', 'DeepCoF-MCNN', 'ESM2+Pairformer+MCNN', 'ESM2+Geometry+MCNN', 'ESM2+MLP', 'ESM2+MCNN'], 'drug-like': ['ESM2+Probe+MCNN', 'DeepCoF-MCNN', 'ESM2+Pairformer+MCNN', 'ESM2+Geometry+MCNN', 'ESM2+MCNN', 'ESM2+MLP']} | | thong tin |
| C446 hai thu tu chi khac nhau o ESM2+MLP va ESM2+MCNN | ['ESM2+MCNN', 'ESM2+MLP'] | ['ESM2+MCNN', 'ESM2+MLP'] | ok |
| C446 MLP va MCNN cach nhau 0.0006 duoi moi nhan | (0.0006, 0.0006) | (0.0006, 0.0006) | ok |
| C446 DeepCoF-MCNN tren ESM2+MCNN: 0.0307 va 0.0306 | (0.0307, 0.0306) | (0.0307, 0.0306) | ok |
| C447 so cap (model, do) co chenh lech > SD lon hon cua hai model duoi nhan day du | 60 | | thong tin |
| C447 so cap doi chieu khi chuyen sang nhan drug-like | 0 | 0 | ok |
| C447 cap con chenh lech nhung khong con lon hon SD duoi nhan drug-like (cung chieu) | 6: [('ESM2+MLP', 'ESM2+Geometry+MCNN', 'micro khong fold 0', -0.0059, -0.0017), ('ESM2+MLP', 'ESM2+Geometry+MCNN', 'AUROC', -0.0494, -0.0465), ('ESM2+Pairformer+MCNN', 'ESM2+Geometry+MCNN', 'macro cum', 0.006, 0.0045), ('ESM2+Pairformer+MCNN', 'DeepCoF-MCNN', 'micro', 0.0136, 0.0003), ('ESM2+Pairformer+MCNN', 'DeepCoF-MCNN', 'AUROC', 0.03, 0.001), ('ESM2+Probe+MCNN', 'DeepCoF-MCNN', 'micro', 0.013, 0.0091)] | | thong tin |
| C447 cap con lon hon SD nhung kich thuoc doi ngoai khoang 0.5-2 lan | 3: [('ESM2+MCNN', 'DeepCoF-MCNN', 'AUROC', -0.0163, -0.0453), ('ESM2+Pairformer+MCNN', 'ESM2+Probe+MCNN', 'micro khong fold 0', -0.012, -0.0248), ('ESM2+Probe+MCNN', 'DeepCoF-MCNN', 'AUROC', 0.0344, 0.017)] | | thong tin |
| C447 'moi chenh lech lon hon SD giu chieu va kich thuoc' dung cho moi cap (khong mat va khong doi qua 2 lan) | 9 | 0 | KHAC |
| positive tinh lai tu cot pos / pos_drug | (1207, 985) | (1207, 985) | ok |
| muc ngau nhien tinh lai, nhan full (numpy, 100 lan) | [0.0497, 0.0725, 0.0475, 0.031, 0.5009] | | thong tin |
| muc ngau nhien nhan full nam trong 0.003 so voi Table 12 | True | True | ok |
| muc ngau nhien tinh lai, nhan drug-like (numpy, 100 lan) | [0.0402, 0.0613, 0.0388, 0.024, 0.5012] | | thong tin |
| muc ngau nhien nhan drug-like nam trong 0.003 so voi Table 12 | True | True | ok |

Tong: 35 dong, 1 khac.
