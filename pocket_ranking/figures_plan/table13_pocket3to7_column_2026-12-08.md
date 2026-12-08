# Cột mới cho Table 13: share trong pocket 3 đến 7 (2026-12-08)

Thay cột "Share in any reference pocket outside the ATP pocket" (hợp pocket 2 đến 7) bằng cột dưới đây; tiêu đề đề xuất: **Share in the reference pockets 3 to 7 (without the residues shared with pocket 2)**. Đại lượng: số residue của AURKA chạm ligand (nguyên tử nặng trong 4,0 Å) nằm trong pocket 3, 4, 5, 6 hoặc 7 mà không nằm trong pocket 2, chia cho số residue chạm ligand của mẫu. Tính từ `results_s1/x10_cofold_contacts_2026-12-08.tsv` và residue pocket của `tools/x10_cofold_any_pocket.py` bằng `figures_code/f05_s4_cofold_v4.py` (hàm `load`, khoá `f37`); hợp pocket 2 đến 7 tính lại từ cùng dữ liệu khớp cột `fracU` của `x10_cofold_shares_2026-12-08.tsv` ở cả 42 mẫu. Ba số mỗi ô là ba mẫu Boltz-2 seed 2026, làm tròn 2 chữ số.

| Ligand | Condition | Share in the reference pockets 3 to 7 |
|---|---|---|
| 5DN | c0 | 0.00, 0.00, 0.00 |
| 5DN | c1 | 0.00, 0.00, 0.00 |
| T4O | c0 | 0.12, 0.00, 0.00 |
| T4O | c1 | 0.00, 0.08, 0.00 |
| JRW | c0 | 0.17, 0.00, 0.00 |
| JRW | c1 | 0.00, 0.00, 0.00 |
| A6H | c0 | 0.17, 0.00, 0.00 |
| A6H | c1 | 0.00, 0.00, 0.00 |
| A5W | c0 | 0.00, 0.00, 0.00 |
| A5W | c1 | 0.00, 0.00, 0.00 |
| VX6 | c0 | 0.09, 0.05, 0.06 |
| VX6 | c1 | 0.06, 0.06, 0.11 |
| IBP | c0 | 0.00, 0.00, 0.00 |
| IBP | c1 | 0.00, 0.00, 0.00 |

Lớn nhất 0.17 (JRW và A6H, mẫu đầu của c0). Không mẫu nào có share trong pocket 3 đến 7 vượt 0.17.
Mọi cột khác của Table 13 (share pocket 2, share khe ATP riêng, ipTM, Placed) giữ nguyên.
