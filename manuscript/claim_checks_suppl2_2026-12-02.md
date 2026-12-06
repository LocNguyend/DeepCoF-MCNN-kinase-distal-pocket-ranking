# Kiem lai Supplementary Tables S18-S25 – 2026-12-02

S18-S20 doi chieu `experiments/results/e3_valid_and_test_2026-11-28.md` va `curves_typeIV58_2026-11-29.json`; S21 tinh lai Jaccard giua tung ung vien cua AURKA va pocket thu hai (sau khi bo residue unknown) tu `aurka_pockets_2026-12-01.tsv` va `c0_inputs`; S22 tu `d8_q_runs` va `d8_aurka_samples`; S23 tu `d10_counts_link6`; S24 tu d7 va `e2_density_peaks`; S25 tu d7 va `d9_main_tables`. Khong tinh lai tung ung vien (khong co cau truc apo) va khong tinh lai bootstrap.

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| Table S18: 7 dong = e3_valid_and_test (cua so, rong 1,280) | (7, []) | (7, []) | ok |
| Table S19: 4 dong = e3_valid_and_test (cua so 4,8,16, bon do rong) | (4, []) | (4, []) | ok |
| Table S20: 4 dong x 4 cot = validation AUPR cua e3_valid_and_test | (4, []) | (4, []) | ok |
| C350 so tham so tang tu 228,547 den 375,747 (S18) | (228547, 375747) | (228547, 375747) | ok |
| C351 validation AUPR cua 7 bo: nho nhat 0.1407, lon nhat 0.1477 o cua so 4,8; mac dinh 0.1466 ± 0.0153; khoang cach nho hon SD cua mac dinh (0.0153) | (0.1407, 0.1477, '4, 8', True) | (0.1407, 0.1477, '4, 8', True) | ok |
| C352 cot 'Test micro AUPR': 7 gia tri trai tu 0.0941 den 0.1361, bo mac dinh thap nhat | (0.0941, 0.1361, '4, 8, 16 (default)') | (0.0941, 0.1361, '4, 8, 16 (default)') | ok |
| C366 rong 1,280 co validation AUPR cao nhat (0.1466 ± 0.0153), ba rong con lai 0.1095 den 0.1168; micro AUPR test cua bon rong 0.0854 den 0.1022; rong 1,280 0.0941 ± 0.0073 | (0.1466, '1,280 (default)', 0.1095, 0.1168, 0.0854, 0.1022, '0.0941 ± 0.0073') | (0.1466, '1,280 (default)', 0.1095, 0.1168, 0.0854, 0.1022, '0.0941 ± 0.0073') | ok |
| C365 so tham so khong theo thu tu rong: 120,707; 213,827; 400,067; 250,307 | ['120,707', '213,827', '400,067', '250,307'] | ['120,707', '213,827', '400,067', '250,307'] | ok |
| C370 o moi bo cua so, rong 1,280 co validation AUPR cao nhat; bon gia tri (0.1407 den 0.1477) cao hon muoi hai gia tri con lai (0.1095 den 0.1202) | (True, 0.1407, 0.1477, 0.1095, 0.1202, 12) | (True, 0.1407, 0.1477, 0.1095, 0.1202, 12) | ok |
| C369 bon gia tri cua cot 1,280 trong S20 = bon dong tuong ung cua S18 | ['0.1477 ± 0.0072', '0.1466 ± 0.0153', '0.1407 ± 0.0085', '0.1450 ± 0.0097'] | ['0.1477 ± 0.0072', '0.1466 ± 0.0153', '0.1407 ± 0.0085', '0.1450 ± 0.0097'] | ok |
| C353 7 bo cua so: precision tai recall 0.005 tu 0.0867 den 0.3352; tai recall 0.10 tu 0.1098 den 0.2287, nho nhat o bo mac dinh; TPR tai FPR 0.2 tu 0.5704 den 0.6402 | (0.0867, 0.3352, 0.1098, 0.2287, '4,8,16 · 1280', 0.5704, 0.6402) | (0.0867, 0.3352, 0.1098, 0.2287, '4,8,16 · 1280', 0.5704, 0.6402) | ok |
| C367 4 rong: precision tai recall 0.005 tu 0.0937 den 0.1947; tai 0.10 tu 0.0925 den 0.1476; TPR tai FPR 0.2 tu 0.5362 den 0.5704 | (0.0937, 0.1947, 0.0925, 0.1476, 0.5362, 0.5704) | (0.0937, 0.1947, 0.0925, 0.1476, 0.5362, 0.5704) | ok |
| Table S21: 15 dong; so ung vien, hang cua ung vien dem cho pocket thu hai, Jaccard cao nhat voi pocket thu hai (sau khi bo unknown), hang va pocket tham chieu - tinh lai tu aurka_pockets va c0_inputs | (15, 15, []) | (15, 15, []) | ok |
| Table S22 'Probe runs, 44 proteins': 8 o dau va trung vi chenh tinh lai tu d8_q_runs; 'cap thap hon' 89 nam trong 88..100 (bang chay chi co 3 chu so thap phan) | True | True | ok |
| Table S22 'Probe runs, 43 kinases of the pocket analysis': 8 o dau va trung vi chenh tinh lai tu d8_q_runs; 'cap thap hon' 89 nam trong 88..98 (bang chay chi co 3 chu so thap phan) | True | True | ok |
| Table S22 AURKA: 21 mau; share >= 0.5, 0.3, 0.7 = 19, 19, 18; trung vi share 0.93; trung vi do phu 0.79; ligand trong 4 A cua ADP 1/21 | (21, 19, 19, 18, '0.93', '0.79', 1) | (21, 19, 19, 18, '0.93', '0.79', 1) | ok |
| Table S22 dong AURKA dung nhu trong bai | ['21', '19', '19', '18', '0.93', '0.79', 'ligand within 4 Å of ADP: 1 of 21'] | ['21', '19', '19', '18', '0.93', '0.79', 'ligand within 4 Å of ADP: 1 of 21'] | ok |
| Table S23: 9 dong x 12 cot = d10 (lien ket 6 A) | (9, []) | (9, []) | ok |
| Table S24: 13 dong x 9 cot = d7 (V0), e2 (density peaks, split seq; Top-k lam tron ve so dem) va d11 (density peaks, split dom) | (13, []) | (13, []) | ok |
| C577 domain, density peaks: candidatos/kinase y Top-3 de Q y DC | ('4.8', '4.8', '0.217 ± 0.027', '0.163 ± 0.047') | ('4.8', '4.8', '0.217 ± 0.027', '0.163 ± 0.047') | ok |
| C577 domain, single linkage (d7 V0): Top-3 de Q y DC | ('0.062 ± 0.036', '0.039 ± 0.013') | ('0.062 ± 0.036', '0.039 ± 0.013') | ok |
| C577 seq, density peaks: Top-3 de Q y DC | ('0.248 ± 0.071', '0.233 ± 0.040') | ('0.248 ± 0.071', '0.233 ± 0.040') | ok |
| C578 T3 Top-3 domain (Q, DC) y seq (Q, DC) con density peaks | ('0.071 ± 0.000', '0.119 ± 0.041', '0.071 ± 0.071', '0.000 ± 0.000') | ('0.071 ± 0.000', '0.119 ± 0.041', '0.071 ± 0.071', '0.000 ± 0.000') | ok |
| C579 domain dp < seq dp en Top-3 (Q, DC) y subida desde single linkage | (True, True) | (True, True) | ok |
| Table S25: 7 dong x 9 cot = d7 (V0, 'positive only') va d9 (U2 = 'positive and unknown', U1 = 'reference verified only') | (7, []) | (7, []) | ok |

Tong: 25 dong, 0 khac.
