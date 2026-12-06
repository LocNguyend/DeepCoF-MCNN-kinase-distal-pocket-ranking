# Kiem lai §3.8 (co-folding bay ligand voi AURKA) – 2026-12-02

Doc lai `experiments/results/aurka_cofold_report_2026-11-28.txt`, `dataset_v2/c8_aurka_ligands_2026-11-28.tsv`, `pocket_ranking/results/d8_aurka_samples_2026-12-01.tsv` (sha256 doi voi manifest); quy tac 'placed' ap dung lai tu cac so tung mau. Khong chay lai Boltz-2.

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| sha256 aurka_cofold_report_2026-11-28.txt | True | True | ok |
| sha256 c8_aurka_ligands_2026-11-28.tsv | True | True | ok |
| sha256 d8_aurka_samples_2026-12-01.tsv | True | True | ok |
| sha256 d8_summary_2026-12-01.txt | True | True | ok |
| 14 dong (7 ligand x 2 dieu kien) trong bao cao | 14 | 14 | ok |
| Table 15 5DN c0 | ('1.00, 0.83, 0.83', '0.973, 0.968, 0.970', 'yes', 'positive') | ('1.00, 0.83, 0.83', '0.973, 0.968, 0.970', 'yes', 'positive') | ok |
| Table 15 5DN c1 | ('0.82, 0.91, 1.00', '0.971, 0.968, 0.972', 'yes', 'positive') | ('0.82, 0.91, 1.00', '0.971, 0.968, 0.972', 'yes', 'positive') | ok |
| Table 15 T4O c0 | ('0.00, 0.00, 0.00', '0.771, 0.791, 0.654', 'no', 'positive') | ('0.00, 0.00, 0.00', '0.771, 0.791, 0.654', 'no', 'positive') | ok |
| Table 15 T4O c1 | ('0.83, 0.83, 0.83', '0.951, 0.947, 0.953', 'yes', 'positive') | ('0.83, 0.83, 0.83', '0.951, 0.947, 0.953', 'yes', 'positive') | ok |
| Table 15 JRW c0 | ('0.00, 1.00, 0.57', '0.779, 0.704, 0.735', 'yes', 'positive') | ('0.00, 1.00, 0.57', '0.779, 0.704, 0.735', 'yes', 'positive') | ok |
| Table 15 JRW c1 | ('0.83, 1.00, 0.90', '0.945, 0.952, 0.946', 'yes', 'positive') | ('0.83, 1.00, 0.90', '0.945, 0.952, 0.946', 'yes', 'positive') | ok |
| Table 15 A6H c0 | ('0.00, 0.00, 0.00', '0.881, 0.877, 0.850', 'no', 'positive') | ('0.00, 0.00, 0.00', '0.881, 0.877, 0.850', 'no', 'positive') | ok |
| Table 15 A6H c1 | ('1.00, 0.80, 0.91', '0.935, 0.934, 0.931', 'yes', 'positive') | ('1.00, 0.80, 0.91', '0.935, 0.934, 0.931', 'yes', 'positive') | ok |
| Table 15 A5W c0 | ('1.00, 1.00, 0.91', '0.908, 0.909, 0.878', 'yes', 'positive') | ('1.00, 1.00, 0.91', '0.908, 0.909, 0.878', 'yes', 'positive') | ok |
| Table 15 A5W c1 | ('0.77, 1.00, 1.00', '0.950, 0.926, 0.954', 'yes', 'positive') | ('0.77, 1.00, 1.00', '0.950, 0.926, 0.954', 'yes', 'positive') | ok |
| Table 15 VX6 c0 | ('0.00, 0.00, 0.00', '0.973, 0.975, 0.974', 'no', 'negative (ATP cleft)') | ('0.00, 0.00, 0.00', '0.973, 0.975, 0.974', 'no', 'negative (ATP cleft)') | ok |
| Table 15 VX6 c1 | ('0.00, 0.00, 0.00', '0.888, 0.749, 0.795', 'no', 'negative (ATP cleft)') | ('0.00, 0.00, 0.00', '0.888, 0.749, 0.795', 'no', 'negative (ATP cleft)') | ok |
| Table 15 IBP c0 | ('0.88, 0.88, 0.67', '0.885, 0.876, 0.851', 'yes', 'negative (decoy)') | ('0.88, 0.88, 0.67', '0.885, 0.876, 0.851', 'yes', 'negative (decoy)') | ok |
| Table 15 IBP c1 | ('0.89, 0.82, 0.89', '0.955, 0.941, 0.926', 'yes', 'negative (decoy)') | ('0.89, 0.82, 0.89', '0.955, 0.941, 0.926', 'yes', 'negative (decoy)') | ok |
| C345 quy tac tinh lai: share >= 0.5 o it nhat 2 trong 3 mau -> cot Placed (ca c0 va c1) | True | True | ok |
| C248 c0: 5DN, JRW, A5W dat; T4O, A6H khong | [('5DN', True), ('T4O', False), ('JRW', True), ('A6H', False), ('A5W', True)] | [('5DN', True), ('T4O', False), ('JRW', True), ('A6H', False), ('A5W', True)] | ok |
| C248 T4O va A6H khong co residue tiep xuc nao trong pocket 2 o ca 3 mau (c0) | [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]] | [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]] | ok |
| C249 JRW c0: hai mau >= 0.5, mau con lai 0 | [0.0, 0.57, 1.0] | [0.0, 0.57, 1.0] | ok |
| C250 c1: ca 5 ligand dat; share trong 0.77-1.00 | ([True, True, True, True, True], 0.77, 1.0) | ([True, True, True, True, True], 0.77, 1.0) | ok |
| C251 VX6: khong dat o c0 va c1; khong co residue tiep xuc trong pocket 2 | ([False, False], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]) | ([False, False], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]) | ok |
| C252 IBP: dat o c0 va c1; share 0.67-0.89; ipTM 0.851-0.955 | ([True, True], 0.67, 0.89, 0.851, 0.955) | ([True, True], 0.67, 0.89, 0.851, 0.955) | ok |
| C252 khoang ipTM cua 5 ligand pocket 2: 0.654-0.973 | (0.654, 0.973) | (0.654, 0.973) | ok |
| C253 ligand am (IBP) vao pocket 2 theo quy tac | True | True | ok |
| C346 5DN, T4O, JRW, A6H, A5W o pocket 2 trong tinh the; VX6 o khe ATP (pocket 1) (file c8) | (['2', '2', '2', '2', '2'], '1') | (['2', '2', '2', '2', '2'], '1') | ok |
| C346 VX6 = tozasertib: ten hoa hoc trong file c8 la chat ho pyrimidine (khong doi chieu ten thuong mai) | True | True | ok |
| C560 21 mau c1 | 21 | 21 | ok |
| C560 ADP chiem loi ATP o 19 mau; 2 mau con lai deu la VX6 (tozasertib) voi khoang cach 18.8, 21.1 A | (19, [('VX6', '18.8'), ('VX6', '21.1')]) | (19, [('VX6', '18.8'), ('VX6', '21.1')]) | ok |
| C560 ligand trong 4.0 A cua ADP chi o 1 mau (VX6, 3.2 A) | [('VX6', '3.2')] | [('VX6', '3.2')] | ok |
| C560 ADP o khe ATP trong moi mau cua 5 ligand pocket 2 va ibuprofen | True | True | ok |
| C560 so mau: ligand co 3 mau moi ligand | [('5DN', 3), ('A5W', 3), ('A6H', 3), ('IBP', 3), ('JRW', 3), ('T4O', 3), ('VX6', 3)] | [('5DN', 3), ('A5W', 3), ('A6H', 3), ('IBP', 3), ('JRW', 3), ('T4O', 3), ('VX6', 3)] | ok |
| C344 dinh nghia: tiep xuc = nguyen tu nang trong 4.0 A; pocket 2 = 14 residue (dau bao cao) | True | True | ok |
| C345 quy tac khai bao truoc cho c0 (dau bao cao) | True | True | ok |

Tong: 37 dong, 0 khac.
