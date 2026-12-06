# Kiem lai nhan (muc 2.1-2.2, Table 1-2) – 2026-12-02

Dem lai tu `dataset_v2/c1_ligand_positions_typeIV58.tsv`, `c1_protein_labels_typeIV58.tsv`, `mmseqs_hits_fullrule_117.tsv` (cum bang single linkage, fold bang gom tham lam theo mo ta trong bai, viet lai khong chep tools/c4_split_human58.py) va `pocket_ranking/results/a1_label_states_2026-12-01_pdbfull_res3.tsv` (nhan 5 trang thai).

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| 1A todos: entries, rows, proteins, positives | (445, 862, 58, 1295) | (445, 862, 58, 1295) | ok |
| 1A drug-like | (403, 659, 44, 985) | (403, 659, 44, 985) | ok |
| 1A other: entries, rows, proteins | (81, 203, 21) | (81, 203, 21) | ok |
| 1A positive chi qua ligand khac | 310 | 310 | ok |
| so ma ligand khac nhau, tat ca ligand (363 trong file dem, khong co trong bai) | 363 | 363 | ok |
| tong entries hai loai (> 445) | 484 | 484 | ok |
| protein khong co ligand drug-like | 14 | 14 | ok |
| 1B tong residue 58 protein | 35188 | 35188 | ok |
| 1B negative = 35188 - 1295 | 33893 | 33893 | ok |
| 1B ty le duong | 3.68% | 3.68% | ok |
| so protein > 1022 | 4 | 4 | ok |
| protein dai nhat, ngan nhat | (1132, 298) | (1132, 298) | ok |
| 1B 5 trang thai: protein, cum | (44, 35) | (44, 35) | ok |
| 1B 5 trang thai: residue | 25673 | 25673 | ok |
| 1B pos, neg, A, B, C | (984, 17699, 221, 6555, 214) | (984, 17699, 221, 6555, 214) | ok |
| 5 trang thai cong lai = residue | 25673 | 25673 | ok |
| unknown tong (C456) | 6990 | 6990 | ok |
| residue duoc cham, ty le duong | (18683, '5.27%') | (18683, '5.27%') | ok |
| 44 protein = protein co positive drug-like | {'P28482', 'O15530', 'P04629', 'O75385', 'O14965', 'P00519', 'P15056', 'P53779', 'Q04771', 'P49759', 'Q08345', 'O60674', 'Q13131', 'Q9NWZ3', 'P19784', 'P31749', 'P24941', 'Q13627', 'O75716', 'P12931', 'Q92918', 'P45983', 'Q02750', 'Q06187', 'P27361', 'Q13873', 'P11309', 'P31751', 'Q13043', 'Q8NB16', 'Q9UK32', 'P21802', 'P68400', 'O14733', 'Q6PHR2', 'O14757', 'P07332', 'P49137', 'P54646', 'Q13976', 'Q16539', 'P17612', 'Q9HCP0', 'P10721'} | {'P28482', 'O15530', 'P04629', 'O75385', 'O14965', 'P00519', 'P15056', 'P53779', 'Q04771', 'P49759', 'Q08345', 'O60674', 'Q13131', 'Q9NWZ3', 'P19784', 'P31749', 'P24941', 'Q13627', 'O75716', 'P12931', 'Q92918', 'P45983', 'Q02750', 'Q06187', 'P27361', 'Q13873', 'P11309', 'P31751', 'Q13043', 'Q8NB16', 'Q9UK32', 'P21802', 'P68400', 'O14733', 'Q6PHR2', 'O14757', 'P07332', 'P49137', 'P54646', 'Q13976', 'Q16539', 'P17612', 'Q9HCP0', 'P10721'} | ok |
| thong tin: positive drug-like (985) khac positive 5 trang thai (984) | chi o drug-like [('P54646', 24)]; chi o 5 trang thai [] | | thong tin |
| cum: so cum, don le, lon nhat | (45, 39, 9) | (45, 39, 9) | ok |
| cum lon nhat: positives, ty le | (524, '40.5%') | (524, '40.5%') | ok |
| Table 2 fold 0: cum, protein, residue, positive | (1, 9, 3375, 524) | (1, 9, 3375, 524) | ok |
| Table 2 fold 1: cum, protein, residue, positive | (6, 7, 4946, 193) | (6, 7, 4946, 193) | ok |
| Table 2 fold 2: cum, protein, residue, positive | (12, 13, 7517, 193) | (12, 13, 7517, 193) | ok |
| Table 2 fold 3: cum, protein, residue, positive | (13, 14, 7967, 193) | (13, 14, 7967, 193) | ok |
| Table 2 fold 4: cum, protein, residue, positive | (13, 15, 11383, 192) | (13, 15, 11383, 192) | ok |
| Table 2 tong ty le duong | 0.037 | 0.037 | ok |
| Table 2 fold 0: validation (protein, positive) | (10, 140) | (10, 140) | ok |
| Table 2 fold 1: validation (protein, positive) | (10, 149) | (10, 149) | ok |
| Table 2 fold 2: validation (protein, positive) | (9, 220) | (9, 220) | ok |
| Table 2 fold 3: validation (protein, positive) | (8, 217) | (8, 217) | ok |
| Table 2 fold 4: validation (protein, positive) | (8, 284) | (8, 284) | ok |
| C121 validation: protein 8-10, positive 140-284 | (8, 10, 140, 284) | (8, 10, 140, 284) | ok |
| fold tinh lai = file c4_split_k5_human58 | True | True | ok |
| C122 68 protein; 10 protein dai: so, ngan nhat, dai nhat, residue, positive | (68, 10, 1161, 1711, 13569, 178) | (68, 10, 1161, 1711, 13569, 178) | ok |
| C039, C455 entry: 835 + 3609 = 4444 | (835, 3609, 4444) | (835, 3609, 4444) | ok |
| C455 entry dat do phan giai <= 3.0 A (X-ray, cryo-EM) | 4077 | 4077 | ok |
| thong tin: 985 (Table 1A, drug-like) tru 984 (Table 1B) | residue P54646 24 chi tiep xuc ligand trong 4CFE; 4CFE co do phan giai 3.023 A, qua nguong 3.0 A cua R10 | | thong tin |
| c1_validation co '6502' | True | True | ok |
| c1_validation co '6494' | True | True | ok |
| c1_validation co '0.12%' | True | True | ok |
| c1_validation co 'chains 583' | True | True | ok |
| c1_validation co ''alignment': 20' | True | True | ok |
| c1_validation co ''deposited': 563' | True | True | ok |

Tong: 45 dong, 0 khac.
