# x2: các dạng đột biến AURKA với nhóm G từ 4J8N (2026-12-06)

Quy tắc ghi trước: `18_rules_aurka_mutants_experimental_structure_2026-12-06.md`. Script: `tools/x2_aurka_mutants_experimental.py` (sha256 `8922b9c3b6d7e472013a26e674b0304d4080fa21793d4b141d90164e4cb6be5c`, bản trên server trùng). Báo cáo đầy đủ nằm trên server tại `case_x2/x2_report.txt` (16,8 KB); bản này chép các phần chính nguyên văn từ file đó.

## Kiểm trước khi tin
- Phép kiểm Y4.1 (`--selftest --check-boltz` trên server): G của wild type dựng lại từ cif Boltz-2 bằng `g_features.features` và bằng `crystal_g` trùng file đã lưu (1e-5).
- Ghi chú dựng (`case_x2/x2_build.txt`): 266 residue có toạ độ (125–390), 137 không có; neo `{asp 274, lys 162, gly1 140, gly2 142, gly3 145}` giống wild type ở cả 16 dạng; hằng của điều kiện B = 0,642411 (trung bình cột 1 của G Boltz-2 wild type); 51 id (17 dạng × 3 điều kiện). Trung bình G của wild type: Boltz-2 [0,642, 0,446, 0,243, 0,457, 0,501] → điều kiện A [0,642, 0,407, 0,284, 0,465, 0,501]; 266 hàng đổi.
- Phép kiểm Y4.2 (nguyên văn): "OOF file of the new run identical to the main run: 2026: True, 2027: True, 2028: True; max |score difference| of C0 against the published extra scores, 17 forms x 3 seeds: 0.00e+00 -> REPRODUCED".
- Số residue được giữ nhãn không có toạ độ trong 4J8N: 10 trong 258.

## Phát hiện phụ (ảnh hưởng cả bậc A)
Lần dựng đầu tiên dừng ở phép kiểm tên residue: chain A của 4J8N mang Asp ở vị trí 287 (dạng T287D); đó là chỗ duy nhất khác chuỗi wild type trong 125–390. Cấu trúc 4J8N vì vậy không phải wild type như file 16, 17 và hand-over đã ngầm coi. Xử lý và giới hạn nằm ở Y3.5 của file 18.

## Tóm tắt (nguyên văn)
```
===== summary (rules Y5): median J(mut, WT) = M against median J(seed, WT) = S; pass when M >= S =====
 seed   k     C0 M     C0 S            A M      A S            B M      B S
 2026  10    0.818    0.500  PASS    0.818    0.500  PASS    0.818    0.500  PASS
 2026  15    0.765    0.539  PASS    0.875    0.539  PASS    0.820    0.539  PASS
 2026  20    0.905    0.379  PASS    0.905    0.379  PASS    0.905    0.404  PASS
 2026  30    0.818    0.446  PASS    0.875    0.396  PASS    0.765    0.521  PASS
 2026  50    0.869    0.482  PASS    0.852    0.461  PASS    0.887    0.515  PASS
 2027  10    0.603    0.381  PASS    0.538    0.381  PASS    0.603    0.381  PASS
 2027  15    0.765    0.500  PASS    0.765    0.500  PASS    0.765    0.500  PASS
 2027  20    0.818    0.430  PASS    0.818    0.430  PASS    0.818    0.523  PASS
 2027  30    0.818    0.571  PASS    0.875    0.564  PASS    0.818    0.589  PASS
 2027  50    0.852    0.529  PASS    0.887    0.521  PASS    0.869    0.566  PASS
 2028  10    0.818    0.548  PASS    0.818    0.548  PASS    0.818    0.548  PASS
 2028  15    0.765    0.539  PASS    0.765    0.539  PASS    0.765    0.539  PASS
 2028  20    0.818    0.430  PASS    0.818    0.430  PASS    0.739    0.548  PASS
 2028  30    0.875    0.589  PASS    0.847    0.597  PASS    0.875    0.647  PASS
 2028  50    0.887    0.540  PASS    0.887    0.553  PASS    0.852    0.589  PASS
cells passed: C0: 15/15, A: 15/15, B: 15/15

Shift of the wild type when G changes: Jaccard of the top-k of WT under the condition against WT under C0, same seed
  A seed 2026: k=10: 1.000, k=15: 0.875, k=20: 1.000, k=30: 0.935, k=50: 0.961
  A seed 2027: k=10: 1.000, k=15: 1.000, k=20: 1.000, k=30: 0.935, k=50: 0.923
  A seed 2028: k=10: 1.000, k=15: 1.000, k=20: 1.000, k=30: 1.000, k=50: 1.000
  B seed 2026: k=10: 1.000, k=15: 0.875, k=20: 0.905, k=30: 0.875, k=50: 0.961
  B seed 2027: k=10: 1.000, k=15: 1.000, k=20: 0.905, k=30: 0.935, k=50: 0.923
  B seed 2028: k=10: 1.000, k=15: 1.000, k=20: 0.818, k=30: 0.935, k=50: 0.961
```
C0 là phép chấm của §3.7 (đúng các số của `case_aurka/s1_case_report.txt`).

## Wild type: pocket 2 (A: top-k trúng/14; B: AUROC pocket 2 so với khe ATP)
| điều kiện | seed | hit k=10 / 15 / 20 / 30 / 50 | AP | AUROC |
|---|---|---|---|---|
| C0 | 2026 | 4 / 6 / 7 / 7 / 7 | 0,341 | 0,539 |
| C0 | 2027 | 4 / 5 / 6 / 6 / 7 | 0,358 | 0,624 |
| C0 | 2028 | 6 / 6 / 6 / 6 / 8 | 0,355 | 0,557 |
| A | 2026 | 4 / 6 / 7 / 7 / 7 | 0,364 | 0,549 |
| A | 2027 | 4 / 5 / 6 / 6 / 8 | 0,371 | 0,659 |
| A | 2028 | 6 / 6 / 6 / 6 / 8 | 0,355 | 0,559 |
| B | 2026 | 4 / 6 / 7 / 7 / 7 | 0,332 | 0,545 |
| B | 2027 | 4 / 5 / 6 / 6 / 8 | 0,338 | 0,642 |
| B | 2028 | 6 / 6 / 6 / 7 / 8 | 0,356 | 0,551 |
Mức ngẫu nhiên của AP: 0,054.

## Từng dạng, seed 2026 (nguyên văn; C0 xem `case_aurka/s1_case_report.txt`)
Điều kiện A:
```
  mutant                                           J10   J20   J50 hits20      B  marks
  C290A                                           1.00  0.90  0.85      7  0.551  A
  C290A+C393A                                     0.82  0.90  0.79      7  0.573  A
  C290A+C393S                                     0.82  0.90  0.89      7  0.585  A
  C290A+K339C+C393A                               0.82  0.90  0.79      8  0.551  A
  C290A+N332A+Q335A+C393A                         0.82  0.90  0.85      7  0.573  A
  H254R                                           0.82  0.90  0.75      7  0.533  -
  H254Y                                           0.67  0.90  0.72      7  0.530  -
  K124A+Q154N+A203S+R251K+T287A+T288A+E336D       0.82  1.00  0.75      7  0.612  T
  K124A+T287A+T288A                               0.54  0.90  0.89      6  0.539  -
  L210C+C290A+C393A                               0.82  0.90  0.89      8  0.549  A
  T287A                                           0.67  0.82  0.92      7  0.552  -
  T287A+T288A                                     0.82  0.90  0.89      8  0.561  -
  T287D                                           0.82  0.90  0.96      7  0.556  -
  T287D+T288D                                     0.82  0.90  0.85      7  0.552  -
  T288D                                           1.00  0.82  0.92      7  0.545  -
  V279C+C290S+C393S                               0.67  0.90  0.85      7  0.595  A
  WT                                              1.00  1.00  1.00      7  0.549  -
```
Điều kiện B:
```
  C290A                                           1.00  0.90  0.92      7  0.544  A
  C290A+C393A                                     0.82  0.90  0.82      7  0.566  A
  C290A+C393S                                     0.82  0.82  0.92      7  0.576  A
  C290A+K339C+C393A                               0.82  0.90  0.89      8  0.549  A
  C290A+N332A+Q335A+C393A                         0.82  0.90  0.89      7  0.564  A
  H254R                                           0.67  0.82  0.79      7  0.528  -
  H254Y                                           0.54  0.82  0.75      7  0.525  -
  K124A+Q154N+A203S+R251K+T287A+T288A+E336D       0.82  0.90  0.75      7  0.607  T
  K124A+T287A+T288A                               0.54  0.82  0.85      6  0.535  -
  L210C+C290A+C393A                               0.82  0.90  0.89      8  0.549  A
  T287A                                           0.67  0.82  0.92      7  0.554  -
  T287A+T288A                                     0.82  0.90  0.89      8  0.563  -
  T287D                                           0.82  0.90  0.92      7  0.547  -
  T287D+T288D                                     0.82  0.90  0.89      7  0.545  -
  T288D                                           1.00  0.90  0.92      7  0.545  -
  V279C+C290S+C393S                               0.67  0.90  0.82      7  0.581  A
  WT                                              1.00  1.00  1.00      7  0.545  -
```
