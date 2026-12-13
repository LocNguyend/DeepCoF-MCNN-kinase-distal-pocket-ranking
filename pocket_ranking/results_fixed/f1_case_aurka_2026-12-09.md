# F1: AURKA và 16 dạng đột biến, model đơn DeepCoF-MCNN (2026-12-09)

Tiêu chí: Phụ lục J của `28_rules_fixed_split_70_15_15_2026-12-09.md`, viết trước khi chạy. Báo cáo gốc trên server: `case_aurka/f1_case_report.txt` (cùng nội dung ở `f1_case_report.txt` trong `boltz_e0/`). Chuỗi xếp hạng gồm 258 residue được giữ của AURKA; pocket 2 = 14 residue (mức ngẫu nhiên k × 14/258); khe ATP 56 residue (3 residue chung với pocket 2: 169, 178, 182). Năm seed 2026–2030, mỗi seed một model; 16 dạng đột biến và wild type chạy lại qua cả chuỗi. Hai dạng D274N và D274N+C290A+C393A bỏ vì thiếu đặc trưng G (như lần chạy 2026-11-28).

**Kiểm 1 đạt:** điểm AURKA của lượt `-case` trùng từng byte với lượt chính cùng seed ở cả 5 seed (lệch 0). **Kiểm 2:** wild type chạy lại cho Jaccard 1,000 ở mọi k và mọi seed (lệch điểm 0), tức là nhiễu của chuỗi bằng 0.

## A và B trên wild type

| seed | pocket 2 trong top-10 / 15 / 20 / 30 / 50 (trên 14) | AP (ngẫu nhiên 0,054) | B: AUROC pocket 2 so với khe ATP |
|---|---|---|---|
| 2026 | 4 / 6 / 6 / 6 / 7 | 0,345 | 0,504 |
| 2027 | 4 / 5 / 5 / 7 / 8 | 0,254 | 0,573 |
| 2028 | 3 / 4 / 6 / 6 / 6 | 0,234 | 0,451 |
| 2029 | 3 / 4 / 5 / 6 / 8 | 0,235 | 0,528 |
| 2030 | 3 / 4 / 5 / 6 / 6 | 0,301 | 0,492 |

Mức ngẫu nhiên không điều kiện (k × 14/258) là 0,54 residue ở top-10 và 1,09 ở top-20, nhưng mức này quá thấp để làm chuẩn: gần như toàn bộ top-k của model là residue dương (trung bình 9,4/10 ở top-10 và 17,2/20 ở top-20, so với 2,09 và 4,19 nếu chọn ngẫu nhiên), và cả 54 residue dương của AURKA đều nằm trong một trong sáu pocket tham chiếu. Chuẩn đúng hơn là mức ngẫu nhiên có điều kiện trên tập dương (m × 14/54 với m là số dương quan sát trong top-k): 2,44 ở top-10, 4,46 ở top-20 và 7,67 ở top-50. So với mức đó pocket 2 cao hơn không nhiều ở top-10 và top-20 (3,4 và 5,4 residue) và thấp hơn ở top-50 (7,0). Cũng theo cách phân nhóm này, model dồn điểm vào pocket 3 (10 residue, tham chiếu `Hr2`) hơn là pocket 2: 5,0 residue pocket 3 ở top-10 so với mức có điều kiện 1,74, và ứng viên hạng 1 khớp `Hr2` ở cả 5 seed. Pocket 4 (`Hr1`) gần như không vào top-20 (0–1 residue). Toàn bộ số theo từng nhóm, từng k và ba mức ngẫu nhiên nằm trong một bảng ở supplementary (`f1_m5_aurka_2026-12-13.md`, theo từng seed ở `f1_m5_aurka_perseed_2026-12-13.tsv`; tiêu chí ở Phụ lục L, L2' của file 28). Về tham chiếu: script ca AURKA (`f1_case_aurka.py`) chỉ chấm hai vùng, khe ATP và pocket 2; sáu pocket tham chiếu H được thêm ở phần M5 này, theo số hiệu của bản thảo (pocket 2 = `Hr3`, 3 = `Hr2`, 4 = `Hr1`, 5 = `Hr6`, 6 = `Hr4`, 7 = `Hr5`). Trong mỗi k, mỗi residue chỉ thuộc một nhóm; residue của pocket thấp số hiệu được tính trước.

## C: dạng đột biến so với wild type cùng seed (M), wild type các seed khác (S)

Median của Jaccard top-k, seed tham chiếu khai báo 2026: M = 0,667 / 0,820 / 0,818 / 0,818 / 0,852 ở k = 10 / 15 / 20 / 30 / 50; S = 0,538 / 0,579 / 0,569 / 0,538 / 0,575. Đạt (median(M) ≥ median(S)) ở cả 5 k, và cũng đạt ở cả 4 seed tham chiếu còn lại (M 0,667–0,887, S 0,484–0,667).

Theo từng dạng (seed 2026): Jaccard với wild type 0,54–0,82 ở k = 10, 0,67–0,90 ở k = 20, 0,75–0,92 ở k = 50; số residue pocket 2 trong top-20 là 6–7 (wild type 6). Chỉ một dạng (K124A+Q154N+A203S+R251K+T287A+T288A+E336D, có A203S) có đột biến nằm trong pocket 2; bảy dạng có đột biến thuộc khe ATP (đánh dấu A).

## Đọc

C đạt không có nghĩa model hiểu tác dụng của đột biến: các dạng đột biến chỉ đổi một vài vị trí trên chuỗi 403 residue, nên top-k đổi ít hơn khi đổi seed (đã nói trước ở J3b). Với 16 dạng và chỉ một dạng chạm pocket 2, phép C không phân biệt được dạng đột biến ở pocket 2 với dạng ở nơi khác. Pocket 2 không được khôi phục ở Top-3 pocket (0/5 seed, Phụ lục H); ở mức residue nó nằm trong top-20 với 5–6/14 residue, nhưng đó chỉ hơn mức có điều kiện (4,46) khoảng một residue, nên không đủ để nói model nhận ra pocket 2 riêng. Điều model làm rõ rệt là xếp residue dương lên đầu (9,4/10 ở top-10) và xếp pocket 3 trước pocket 2. Theo G3 không đạt thì số residue chỉ để mô tả. Mẫu là một kinase (AURKA), 5 seed, nên không có khoảng tin cậy giữa các kinase.
