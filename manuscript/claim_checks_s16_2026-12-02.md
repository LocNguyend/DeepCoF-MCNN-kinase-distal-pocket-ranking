# Kiem lai muc 3.3, Table 10-11, Table S16-S17, Hinh 1-2 va S1 – 2026-12-02

Tinh lai tu cac file diem theo seed trong `experiments/results` (sha256 doi chieu voi `source_manifest.json`), `ext_lbsplm_*.md` va `curves_typeIV58_2026-11-29.json`. Phep tinh: mean ± SD (n-1) tren ba seed 2026, 2027, 2028. Cac so cua 19 protein va cua hai model da cong bo chi duoc doi chieu voi file nguon vi khong con du doan tho tai may nay.

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| sha256 e1_scores_typeIV58_2026-11-27_all_models.md | True | True | ok |
| sha256 e1_scores_typeIV58_2026-11-28_seed2027.md | True | True | ok |
| sha256 e1_scores_typeIV58_2026-11-28_seed2028.md | True | True | ok |
| sha256 e1_scores_typeIV58_2026-11-30_m4_seed2026.md | True | True | ok |
| sha256 e1_scores_typeIV58_2026-11-30_m4_seed2027.md | True | True | ok |
| sha256 e1_scores_typeIV58_2026-11-30_m4_seed2028.md | True | True | ok |
| sha256 ext_lbsplm_scores_2026-11-28.md | True | True | ok |
| sha256 ext_lbsplm_clean_subset_2026-11-29.md | True | True | ok |
| sha256 curves_typeIV58_2026-11-29.json | True | True | ok |
| S16 ESM2+MLP Macro AUPR over clusters | 0.0861 ± 0.0033 | 0.0861 ± 0.0033 | ok |
| S16 ESM2+MLP Macro AUPR over proteins | 0.1036 ± 0.0039 | 0.1036 ± 0.0039 | ok |
| S16 ESM2+MLP Micro AUPR | 0.0697 ± 0.0026 | 0.0697 ± 0.0026 | ok |
| S16 ESM2+MLP Micro AUPR without fold 0 | 0.0484 ± 0.0039 | 0.0484 ± 0.0039 | ok |
| S16 ESM2+MLP AUROC | 0.7014 ± 0.0512 | 0.7014 ± 0.0512 | ok |
| S16 ESM2+MCNN Macro AUPR over clusters | 0.0873 ± 0.0034 | 0.0873 ± 0.0034 | ok |
| S16 ESM2+MCNN Macro AUPR over proteins | 0.1049 ± 0.0033 | 0.1049 ± 0.0033 | ok |
| S16 ESM2+MCNN Micro AUPR | 0.0698 ± 0.0018 | 0.0698 ± 0.0018 | ok |
| S16 ESM2+MCNN Micro AUPR without fold 0 | 0.0487 ± 0.0008 | 0.0487 ± 0.0008 | ok |
| S16 ESM2+MCNN AUROC | 0.7162 ± 0.0056 | 0.7162 ± 0.0056 | ok |
| S16 ESM2+Pairformer+MCNN Macro AUPR over clusters | 0.1015 ± 0.0047 | 0.1015 ± 0.0047 | ok |
| S16 ESM2+Pairformer+MCNN Macro AUPR over proteins | 0.1175 ± 0.0044 | 0.1175 ± 0.0044 | ok |
| S16 ESM2+Pairformer+MCNN Micro AUPR | 0.1021 ± 0.0034 | 0.1021 ± 0.0034 | ok |
| S16 ESM2+Pairformer+MCNN Micro AUPR without fold 0 | 0.0627 ± 0.0053 | 0.0627 ± 0.0053 | ok |
| S16 ESM2+Pairformer+MCNN AUROC | 0.7798 ± 0.0069 | 0.7798 ± 0.0069 | ok |
| S16 ESM2+Geometry+MCNN Macro AUPR over clusters | 0.0924 ± 0.0032 | 0.0924 ± 0.0032 | ok |
| S16 ESM2+Geometry+MCNN Macro AUPR over proteins | 0.1078 ± 0.0024 | 0.1078 ± 0.0024 | ok |
| S16 ESM2+Geometry+MCNN Micro AUPR | 0.0804 ± 0.0133 | 0.0804 ± 0.0133 | ok |
| S16 ESM2+Geometry+MCNN Micro AUPR without fold 0 | 0.0533 ± 0.0010 | 0.0533 ± 0.0010 | ok |
| S16 ESM2+Geometry+MCNN AUROC | 0.7599 ± 0.0221 | 0.7599 ± 0.0221 | ok |
| S16 ESM2+Probe+MCNN Macro AUPR over clusters | 0.1323 ± 0.0075 | 0.1323 ± 0.0075 | ok |
| S16 ESM2+Probe+MCNN Macro AUPR over proteins | 0.1444 ± 0.0045 | 0.1444 ± 0.0045 | ok |
| S16 ESM2+Probe+MCNN Micro AUPR | 0.0991 ± 0.0095 | 0.0991 ± 0.0095 | ok |
| S16 ESM2+Probe+MCNN Micro AUPR without fold 0 | 0.0704 ± 0.0026 | 0.0704 ± 0.0026 | ok |
| S16 ESM2+Probe+MCNN AUROC | 0.7791 ± 0.0100 | 0.7791 ± 0.0100 | ok |
| S16 DeepCoF-MCNN Macro AUPR over clusters | 0.1176 ± 0.0053 | 0.1176 ± 0.0053 | ok |
| S16 DeepCoF-MCNN Macro AUPR over proteins | 0.1334 ± 0.0042 | 0.1334 ± 0.0042 | ok |
| S16 DeepCoF-MCNN Micro AUPR | 0.0941 ± 0.0073 | 0.0941 ± 0.0073 | ok |
| S16 DeepCoF-MCNN Micro AUPR without fold 0 | 0.0639 ± 0.0011 | 0.0639 ± 0.0011 | ok |
| S16 DeepCoF-MCNN AUROC | 0.7631 ± 0.0116 | 0.7631 ± 0.0116 | ok |
| C273 muc ngau nhien 5 do | ['0.0434', '0.0604', '0.0372', '0.0246', '0.5006'] | ['0.0434', '0.0604', '0.0372', '0.0246', '0.5006'] | ok |
| C317 ESM2+MLP tren muc ngau nhien o ca 5 do | True | True | ok |
| Table 10 DeepCoF-MCNN = dong S16 | ['0.1176 ± 0.0053', '0.1334 ± 0.0042', '0.0941 ± 0.0073', '0.0639 ± 0.0011', '0.7631 ± 0.0116'] | ['0.1176 ± 0.0053', '0.1334 ± 0.0042', '0.0941 ± 0.0073', '0.0639 ± 0.0011', '0.7631 ± 0.0116'] | ok |
| Table 10 ESM2+Probe+MCNN = dong S16 | ['0.1323 ± 0.0075', '0.1444 ± 0.0045', '0.0991 ± 0.0095', '0.0704 ± 0.0026', '0.7791 ± 0.0100'] | ['0.1323 ± 0.0075', '0.1444 ± 0.0045', '0.0991 ± 0.0095', '0.0704 ± 0.0026', '0.7791 ± 0.0100'] | ok |
| Table 10 LBS-pLM (published) | ['0.0785', '0.0979', '0.0728', '0.0488', '0.7270'] | ['0.0785', '0.0979', '0.0728', '0.0488', '0.7270'] | ok |
| Table 10 P2Rank (published) | ['0.0759', '0.1007', '0.0506', '0.0360', '0.5920'] | ['0.0759', '0.1007', '0.0506', '0.0360', '0.5920'] | ok |
| C262 DeepCoF-MCNN tren LBS-pLM va P2Rank o ca 5 do | True | True | ok |
| C262 ESM2+Probe+MCNN tren LBS-pLM va P2Rank o ca 5 do | True | True | ok |
| C262 hai model da cong bo tren muc ngau nhien o ca 5 do | True | True | ok |
| C259-C261 so trong bai | ['0.0785', '0.0759', '0.0728', '0.0506', '0.7270', '0.5920'] | ['0.0785', '0.0759', '0.0728', '0.0506', '0.7270', '0.5920'] | ok |
| Table 11 DeepCoF-MCNN | ['0.1431 ± 0.0078', '0.1513 ± 0.0069', '0.1201 ± 0.0087', '0.7646 ± 0.0161'] | ['0.1431 ± 0.0078', '0.1513 ± 0.0069', '0.1201 ± 0.0087', '0.7646 ± 0.0161'] | ok |
| Table 11 ESM2+Probe+MCNN | ['0.1561 ± 0.0047', '0.1653 ± 0.0033', '0.1270 ± 0.0065', '0.7972 ± 0.0145'] | ['0.1561 ± 0.0047', '0.1653 ± 0.0033', '0.1270 ± 0.0065', '0.7972 ± 0.0145'] | ok |
| Table 11 LBS-pLM, P2Rank | [['0.0871', '0.1024', '0.0922', '0.7325'], ['0.0879', '0.1127', '0.0706', '0.6223']] | [['0.0871', '0.1024', '0.0922', '0.7325'], ['0.0879', '0.1127', '0.0706', '0.6223']] | ok |
| C277 muc ngau nhien 19 protein | ['0.0603', '0.0703', '0.0482', '0.4991'] | ['0.0603', '0.0703', '0.0482', '0.4991'] | ok |
| C428 ESM2+Probe+MCNN tren DeepCoF-MCNN o 19 protein | [0.013, 0.014, 0.0069, 0.0326] | [0.013, 0.014, 0.0069, 0.0326] | ok |
| C280 hai model tren hai model da cong bo o ca 4 do (19 protein) | True | True | ok |
| C280 hai model da cong bo tren muc ngau nhien o 4 do | True | True | ok |
| C338/C410 19 protein, 16 cum, residue, positive | (19, 10841, 516) | (19, 10841, 516) | ok |
| C410 protein o fold 0, positive o fold 0 | (4, 172) | (4, 172) | ok |
| Subset: 16 cum (dong tieu de trong file) | True | True | ok |
| S17 DeepCoF-MCNN Macro AUPR over clusters | 0.1176 ± 0.0053 | 0.1176 ± 0.0053 | ok |
| S17 DeepCoF-MCNN Macro AUPR over proteins | 0.1334 ± 0.0042 | 0.1334 ± 0.0042 | ok |
| S17 DeepCoF-MCNN Micro AUPR | 0.0941 ± 0.0073 | 0.0941 ± 0.0073 | ok |
| S17 DeepCoF-MCNN Micro AUPR without fold 0 | 0.0639 ± 0.0011 | 0.0639 ± 0.0011 | ok |
| S17 DeepCoF-MCNN AUROC | 0.7631 ± 0.0116 | 0.7631 ± 0.0116 | ok |
| S17 DeepCoF-MCNN, group S shuffled Macro AUPR over clusters | 0.1175 ± 0.0048 | 0.1175 ± 0.0048 | ok |
| S17 DeepCoF-MCNN, group S shuffled Macro AUPR over proteins | 0.1318 ± 0.0038 | 0.1318 ± 0.0038 | ok |
| S17 DeepCoF-MCNN, group S shuffled Micro AUPR | 0.1093 ± 0.0015 | 0.1093 ± 0.0015 | ok |
| S17 DeepCoF-MCNN, group S shuffled Micro AUPR without fold 0 | 0.0605 ± 0.0016 | 0.0605 ± 0.0016 | ok |
| S17 DeepCoF-MCNN, group S shuffled AUROC | 0.7880 ± 0.0090 | 0.7880 ± 0.0090 | ok |
| S17 DeepCoF-MCNN, group G shuffled Macro AUPR over clusters | 0.1192 ± 0.0061 | 0.1192 ± 0.0061 | ok |
| S17 DeepCoF-MCNN, group G shuffled Macro AUPR over proteins | 0.1414 ± 0.0074 | 0.1414 ± 0.0074 | ok |
| S17 DeepCoF-MCNN, group G shuffled Micro AUPR | 0.1151 ± 0.0077 | 0.1151 ± 0.0077 | ok |
| S17 DeepCoF-MCNN, group G shuffled Micro AUPR without fold 0 | 0.0721 ± 0.0012 | 0.0721 ± 0.0012 | ok |
| S17 DeepCoF-MCNN, group G shuffled AUROC | 0.7722 ± 0.0086 | 0.7722 ± 0.0086 | ok |
| S17 DeepCoF-MCNN, group Q shuffled Macro AUPR over clusters | 0.0940 ± 0.0036 | 0.0940 ± 0.0036 | ok |
| S17 DeepCoF-MCNN, group Q shuffled Macro AUPR over proteins | 0.1131 ± 0.0047 | 0.1131 ± 0.0047 | ok |
| S17 DeepCoF-MCNN, group Q shuffled Micro AUPR | 0.0841 ± 0.0088 | 0.0841 ± 0.0088 | ok |
| S17 DeepCoF-MCNN, group Q shuffled Micro AUPR without fold 0 | 0.0570 ± 0.0017 | 0.0570 ± 0.0017 | ok |
| S17 DeepCoF-MCNN, group Q shuffled AUROC | 0.7480 ± 0.0099 | 0.7480 ± 0.0099 | ok |
| S17 DeepCoF-MCNN, three groups shuffled Macro AUPR over clusters | 0.0921 ± 0.0068 | 0.0921 ± 0.0068 | ok |
| S17 DeepCoF-MCNN, three groups shuffled Macro AUPR over proteins | 0.1104 ± 0.0046 | 0.1104 ± 0.0046 | ok |
| S17 DeepCoF-MCNN, three groups shuffled Micro AUPR | 0.0828 ± 0.0174 | 0.0828 ± 0.0174 | ok |
| S17 DeepCoF-MCNN, three groups shuffled Micro AUPR without fold 0 | 0.0501 ± 0.0048 | 0.0501 ± 0.0048 | ok |
| S17 DeepCoF-MCNN, three groups shuffled AUROC | 0.7314 ± 0.0406 | 0.7314 ± 0.0406 | ok |
| S17 ESM2+MCNN Macro AUPR over clusters | 0.0873 ± 0.0034 | 0.0873 ± 0.0034 | ok |
| S17 ESM2+MCNN Macro AUPR over proteins | 0.1049 ± 0.0033 | 0.1049 ± 0.0033 | ok |
| S17 ESM2+MCNN Micro AUPR | 0.0698 ± 0.0018 | 0.0698 ± 0.0018 | ok |
| S17 ESM2+MCNN Micro AUPR without fold 0 | 0.0487 ± 0.0008 | 0.0487 ± 0.0008 | ok |
| S17 ESM2+MCNN AUROC | 0.7162 ± 0.0056 | 0.7162 ± 0.0056 | ok |
| S17 ESM2+MCNN, windows 4, 8, 16, 32 and 64 Macro AUPR over clusters | 0.0971 ± 0.0100 | 0.0971 ± 0.0100 | ok |
| S17 ESM2+MCNN, windows 4, 8, 16, 32 and 64 Macro AUPR over proteins | 0.1130 ± 0.0087 | 0.1130 ± 0.0087 | ok |
| S17 ESM2+MCNN, windows 4, 8, 16, 32 and 64 Micro AUPR | 0.0845 ± 0.0095 | 0.0845 ± 0.0095 | ok |
| S17 ESM2+MCNN, windows 4, 8, 16, 32 and 64 Micro AUPR without fold 0 | 0.0511 ± 0.0018 | 0.0511 ± 0.0018 | ok |
| S17 ESM2+MCNN, windows 4, 8, 16, 32 and 64 AUROC | 0.7622 ± 0.0254 | 0.7622 ± 0.0254 | ok |
| S17: DeepCoF-MCNN va ESM2+MCNN cung gia tri voi S16 (cung file du doan) | ['0.1176 ± 0.0053', '0.1334 ± 0.0042', '0.0941 ± 0.0073', '0.0639 ± 0.0011', '0.7631 ± 0.0116', '0.0873 ± 0.0034', '0.1049 ± 0.0033', '0.0698 ± 0.0018', '0.0487 ± 0.0008', '0.7162 ± 0.0056'] | ['0.1176 ± 0.0053', '0.1334 ± 0.0042', '0.0941 ± 0.0073', '0.0639 ± 0.0011', '0.7631 ± 0.0116', '0.0873 ± 0.0034', '0.1049 ± 0.0033', '0.0698 ± 0.0018', '0.0487 ± 0.0008', '0.7162 ± 0.0056'] | ok |
| C325 chenh lech so voi ESM2+MCNN (tu so da lam tron 4 chu so) | [0.0303, 0.0285, 0.0243, 0.0152, 0.0469] | [0.0303, 0.0285, 0.0243, 0.0152, 0.0469] | ok |
| C325 chenh lech tu trung binh chua lam tron | [0.0303, 0.0284, 0.0243, 0.0152, 0.0469] | | thong tin |
| C325 so do ma chenh lech lon hon SD lon hon cua hai model | 5 | 5 | ok |
| C326 chenh lech so voi ESM2+MCNN (tu so da lam tron 4 chu so) | [0.0142, 0.0126, 0.0323, 0.014, 0.0636] | [0.0142, 0.0126, 0.0323, 0.014, 0.0636] | ok |
| C326 so do ma chenh lech lon hon SD lon hon cua hai model | 5 | 5 | ok |
| C327 chenh lech so voi ESM2+MCNN (tu so da lam tron 4 chu so) | [0.0051, 0.0029, 0.0106, 0.0046, 0.0437] | [0.0051, 0.0029, 0.0106, 0.0046, 0.0437] | ok |
| C327 so do ma chenh lech lon hon SD lon hon cua hai model | 3 | 3 | ok |
| C328 chenh lech so voi ESM2+MCNN (tu so da lam tron 4 chu so) | [0.045, 0.0395, 0.0293, 0.0217, 0.0629] | [0.045, 0.0395, 0.0293, 0.0217, 0.0629] | ok |
| C328 so do ma chenh lech lon hon SD lon hon cua hai model | 5 | 5 | ok |
| C427 ESM2+Probe+MCNN tren DeepCoF-MCNN o ca 5 do | [0.0147, 0.011, 0.005, 0.0065, 0.016] | [0.0147, 0.011, 0.005, 0.0065, 0.016] | ok |
| C426 DeepCoF-MCNN tren ESM2+MCNN o macro cum: 0.0303; model khong Boltz-2 dat 0.0098 | (0.0303, 0.0098) | (0.0303, 0.0098) | ok |
| C426 chenh lech micro AUPR (tu bang S16-S17 da lam tron: 0.0941 - 0.0845) va AUROC | (0.0096, '0.0009') | (0.0096, '0.0009') | ok |
| C426 chenh lech micro AUPR tu trung binh chua lam tron, SD cua model khong Boltz-2 | 0.00953 va 0.00947 | | thong tin |
| C426 'nho hon SD cua chinh model khong Boltz-2' dung cho micro AUPR (bang da lam tron: 0.0096 < 0.0095) | False | True | KHAC |
| C426 chenh lech nho hon SD cua model khong Boltz-2: AUROC | 0.00090 < 0.02542 -> True | 0.00090 < 0.02542 -> True | ok |
| C425 model 249,729 tham so tren model 124,289 o ca 5 do | True | True | ok |
| C423 lam xao tron Q va ba nhom ha macro cum; S va G khong | (True, True, -0.0001, 0.0016) | (True, True, -0.0001, 0.0016) | ok |
| C424 shuffle S va G tang micro AUPR; S tang AUROC | (True, True, True) | (True, True, True) | ok |
| C324 precision tai recall 0.005: Probe, DeepCoF, MLP | [0.276, 0.0937, 0.0674] | [0.276, 0.0937, 0.0674] | ok |
| C324 TPR tai FPR 0.2: Pairformer, DeepCoF, MLP | [0.6533, 0.5704, 0.4293] | [0.6533, 0.5704, 0.4293] | ok |
| C409 precision tai recall 0.10: Probe, DeepCoF, MLP | [0.1237, 0.1098, 0.0804] | [0.1237, 0.1098, 0.0804] | ok |
| C409 0.005 va 0.10 cua 1295 positive | (6.5, 129.5) | (6.5, 129.5) | ok |
| C337 ROC DeepCoF-MCNN tren hai model o 12/18 diem FPR trong (58 protein) | 12 | 12 | ok |
| C337 PR tren o 15/18 muc recall (58 protein) | 15 | 15 | ok |
| C339 ROC tren o 12/18 (19 protein) | 12 | 12 | ok |
| C339 PR tren o 16/18 (19 protein) | 16 | 16 | ok |
| luoi duong cong: FPR 20 diem (18 diem trong), recall 18 diem | (20, 18, 18) | (20, 18, 18) | ok |
| C323 duong cong cua cac model: AUROC trung binh cua 3 seed = S16 | ['0.7014', '0.7162', '0.7798', '0.7599', '0.7791', '0.7631'] | ['0.7014', '0.7162', '0.7798', '0.7599', '0.7791', '0.7631'] | ok |

Tong: 123 dong, 1 khac.
