# Kiem lai §3.5-3.7 (AURKA) – 2026-12-02

Doc lai tu `experiments/results/aurka_case_report_2026-11-28.txt`, `aurka_case_features_check_...`, `aurka_m5_null_2026-11-30.txt`, `aurka_model_compare_2026-11-29.txt` (sha256 doi voi manifest) va tu `pocket_ranking/results/aurka_pockets_2026-12-01.tsv`, `c0_inputs_2026-12-01_res3.tsv` (Jaccard tinh lai tu danh sach residue, bo unknown). Day la kiem chep so va phep tinh tu cac file ket qua; diem thu tu cac file du doan thô khong duoc tinh lai.

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| sha256 aurka_case_report_2026-11-28.txt | True | True | ok |
| sha256 aurka_case_features_check_2026-11-28.txt | True | True | ok |
| sha256 aurka_m5_null_2026-11-30.txt | True | True | ok |
| sha256 aurka_model_compare_2026-11-29.txt | True | True | ok |
| sha256 aurka_pockets_2026-12-01.tsv | True | True | ok |
| sha256 c0_inputs_2026-12-01_res3.tsv | True | True | ok |
| C233 ba seed: file diem giong het file cu | True | True | ok |
| C235 3 seed: sai khac 0 va Jaccard 1.000 o 5 k | True | True | ok |
| C234 chenh lech lon nhat bang 0 o 5 mang (ESM-2, G, Q, hai mang S) | [('esm2', '0'), ('g', '0'), ('q', '0'), ('s', '0'), ('zeta', '0')] | [('esm2', '0'), ('g', '0'), ('q', '0'), ('s', '0'), ('zeta', '0')] | ok |
| Table 13 DeepCoF-MCNN 2026 | ['5', '6', '6', '7', '7', '0.346'] | ['5', '6', '6', '7', '7', '0.346'] | ok |
| Table 13 DeepCoF-MCNN 2027 | ['4', '4', '5', '8', '9', '0.255'] | ['4', '4', '5', '8', '9', '0.255'] | ok |
| Table 13 DeepCoF-MCNN 2028 | ['2', '5', '5', '7', '8', '0.214'] | ['2', '5', '5', '7', '8', '0.214'] | ok |
| Table 13 ESM2+Probe+MCNN 2026 | ['6', '7', '8', '8', '8', '0.367'] | ['6', '7', '8', '8', '8', '0.367'] | ok |
| Table 13 ESM2+Probe+MCNN 2027 | ['7', '7', '8', '8', '9', '0.439'] | ['7', '7', '8', '8', '9', '0.439'] | ok |
| Table 13 ESM2+Probe+MCNN 2028 | ['5', '6', '6', '9', '9', '0.322'] | ['5', '6', '6', '9', '9', '0.322'] | ok |
| C340 hai nguon (report va model_compare) cung cho DeepCoF-MCNN | {'2026': ['5', '6', '6', '7', '7', '0.346'], '2027': ['4', '4', '5', '8', '9', '0.255'], '2028': ['2', '5', '5', '7', '8', '0.214']} | {'2026': ['5', '6', '6', '7', '7', '0.346'], '2027': ['4', '4', '5', '8', '9', '0.255'], '2028': ['2', '5', '5', '7', '8', '0.214']} | ok |
| C283 ky vong ngau nhien 14k/403 va AP ngau nhien | ([0.35, 0.52, 0.69, 1.04, 1.74], 0.035, '0.035') | ([0.35, 0.52, 0.69, 1.04, 1.74], 0.035, '0.035') | ok |
| C239 AP 0.214-0.346; gap 6-10 lan muc ngau nhien 0.035 | (0.214, 0.346, 6.1, 9.9) | (0.214, 0.346, 6.1, 9.9) | ok |
| C238 k=10: 5,4,2; k=50: 7,9,8 | ([5, 4, 2], [7, 9, 8]) | ([5, 4, 2], [7, 9, 8]) | ok |
| C429 Probe: k=10 la 6,7,5; AP trong 0.322-0.439 | ([6, 7, 5], 0.322, 0.439) | ([6, 7, 5], 0.322, 0.439) | ok |
| C429 Probe tren DeepCoF-MCNN o k=10 va AP, ca 3 seed | True | True | ok |
| Table 14 seed 2026 k=10 | ['5', '10', '0.35', '2.30'] | ['5', '10', '0.35', '2.30'] | ok |
| Table 14 seed 2026 k=20 | ['6', '14', '0.69', '3.21'] | ['6', '14', '0.69', '3.21'] | ok |
| Table 14 seed 2026 k=50 | ['7', '25', '1.74', '5.74'] | ['7', '25', '1.74', '5.74'] | ok |
| Table 14 seed 2027 k=10 | ['4', '9', '0.35', '2.07'] | ['4', '9', '0.35', '2.07'] | ok |
| Table 14 seed 2027 k=20 | ['5', '13', '0.69', '2.98'] | ['5', '13', '0.69', '2.98'] | ok |
| Table 14 seed 2027 k=50 | ['9', '26', '1.74', '5.97'] | ['9', '26', '1.74', '5.97'] | ok |
| Table 14 seed 2028 k=10 | ['2', '7', '0.35', '1.61'] | ['2', '7', '0.35', '1.61'] | ok |
| Table 14 seed 2028 k=20 | ['5', '14', '0.69', '3.21'] | ['5', '14', '0.69', '3.21'] | ok |
| Table 14 seed 2028 k=50 | ['8', '26', '1.74', '5.97'] | ['8', '26', '1.74', '5.97'] | ok |
| C431 cot cuoi = (so cua cot 4) x 14/61 | True | True | ok |
| C432 dem o k=10, 20, 50 tren ca hai gia thuyet, ca 3 seed | True | True | ok |
| C432 k=50: dem 7, 9, 8 va gia thuyet thu hai 5.74, 5.97, 5.97 | (['7', '9', '8'], ['5.74', '5.97', '5.97']) | (['7', '9', '8'], ['5.74', '5.97', '5.97']) | ok |
| C433 14k/61 tai k=10 va 50; 25-26 positive trong top 50 | ([2.3, 11.48], ['25', '26']) | ([2.3, 11.48], ['25', '26']) | ok |
| C430 nhan: 61 positive trong 403 residue; pocket 2 co 14 residue (toan positive) | True | True | ok |
| C242 seed 2026 trung vi mutant: 0.667, 0.765, 0.861, 0.818, 0.852 | ['0.667', '0.765', '0.861', '0.818', '0.852'] | ['0.667', '0.765', '0.861', '0.818', '0.852'] | ok |
| C242 seed 2026 trung vi giua cac seed: 0.429, 0.623, 0.603, 0.538, 0.494 | ['0.429', '0.623', '0.603', '0.538', '0.494'] | ['0.429', '0.623', '0.603', '0.538', '0.494'] | ok |
| C243 15/15 PASS (3 seed x 5 k) | 15 | 15 | ok |
| C243 dung 'median(M) >= median(S)' trong tung o | True | True | ok |
| so dang dot bien | 16 | 16 | ok |
| C244 Jaccard voi WT: k=10, 20, 50 (16 dang dot bien) | ((0.54, 1.0), (0.74, 0.9), (0.69, 0.92)) | ((0.54, 1.0), (0.74, 0.9), (0.69, 0.92)) | ok |
| C244 so residue pocket 2 trong top 20: 6 den 8; WT: 6 | (6, 8, '6') | (6, 8, '6') | ok |
| C244 'single forms' | bang tren co ca dang nhieu thay the (vd. C290A+C393A); ket qua tren la cho ca 16 dang, 'single forms' o bai de gay hieu nham | | thong tin |
| C245 chi dang bay thay the co residue thay the nam trong pocket 2 (vi tri 203) | [('K124A+Q154N+A203S+R251K+T287A+T288A+E336D', [203])] | [('K124A+Q154N+A203S+R251K+T287A+T288A+E336D', [203])] | ok |
| C245 cot T chi o dang bay thay the | ['K124A+Q154N+A203S+R251K+T287A+T288A+E336D'] | ['K124A+Q154N+A203S+R251K+T287A+T288A+E336D'] | ok |
| pocket 2: 14 residue; pocket 3: 11 residue | (14, 11) | (14, 11) | ok |
| cac pocket tham chieu cua AURKA o tang T1 (p2 p3) va khong co residue chung giua p2 va loi ATP | True | True | ok |
| moi ung vien: dong khop (ref, Jaccard) tinh lai tu residue (da bo unknown, nguong 0.25) | True | True | ok |
| C546 khong ung vien nao co Jaccard >= 0.25 voi loi ATP | True | True | ok |
| C547 P2Rank: 9 ung vien; khong ung vien nao chung residue voi pocket 2 | (9, False) | (9, False) | ok |
| C548 ESM2+Probe+MCNN stored: s2026, s2027 khop p2 o rank 1 | [('O14965_p2', '0.333'), ('O14965_p2', '0.412')] | [('O14965_p2', '0.333'), ('O14965_p2', '0.412')] | ok |
| C548 s2028: ung vien 1 voi p2 = 0.26, khop p3 0.40; ung vien 2 khong cham p2 | ('0.26', '0.40', 0.0) | ('0.26', '0.40', 0.0) | ok |
| C549 DeepCoF-MCNN stored: p3 0.40 ba seed; Jaccard voi p2 0.26, 0.20, 0.09 | ([('O14965_p3', '0.400'), ('O14965_p3', '0.400'), ('O14965_p3', '0.400')], ['0.26', '0.20', '0.09']) | ([('O14965_p3', '0.400'), ('O14965_p3', '0.400'), ('O14965_p3', '0.400')], ['0.26', '0.20', '0.09']) | ok |
| C550 probe-only: c1 (voi ADP) cham p2 0.26 va khop p3; c0 khong khop | ('0.26', ['O14965_p3'], [''], 2) | ('0.26', ['O14965_p3'], [''], 2) | ok |
| C551 domain: ESM2+Probe+MCNN khop p2 o 1 seed (0.26); DeepCoF-MCNN khong khop p2 o seed nao | [('s2027', '0.263')] | [('s2027', '0.263')] | ok |
| C551 domain DeepCoF-MCNN: khop p3 chi o s2028 | ['s2028'] | ['s2028'] | ok |
| C552 'trong 3.6 A voi loi ATP' (tieu chi T1) | chua kiem; can cau truc 3D va khoang cach nguyen tu | | thong tin |

Tong: 57 dong, 0 khac.
