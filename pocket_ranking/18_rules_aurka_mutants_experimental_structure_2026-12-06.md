# Quy tắc 18 (2026-12-06): các dạng đột biến AURKA với nhóm G tính từ cấu trúc thực nghiệm 4J8N

Viết trước khi tạo thư mục đầu vào mới và trước khi chạy model. Lộc đồng ý hướng này 2026-12-06 ("Làm theo hướng đó"), sau khi cách làm được giải thích: không cần model mới, chỉ chạy lại cùng huấn luyện cùng seed ở chế độ `case` vì project chỉ lưu điểm, không lưu trọng số. Tiếp nối `16_rules_experimental_structure_2026-12-06.md` (4J8N, chain A). Không sửa bài.

## Y1. Câu hỏi
Phép so top-k điểm residue của mỗi dạng đột biến với wild type (§2.8, §3.7) có còn đứng khi nhóm G của model lấy từ cấu trúc tinh thể chưa có ligand thay cho apo do Boltz-2 dự đoán không. Chỉ nhóm G đổi; nhóm ESM-2, S và Q vẫn từ Boltz-2.

## Y2. Phần giữ nguyên
- Model: DeepCoF-MCNN, nhãn duy nhất (S1), `s1_train_single_label.py case`, cùng 5 fold, cùng seed 2026, 2027, 2028, `--groups SGQ`, AURKA ở phần test của fold 2, chuỗi extra không được huấn luyện.
- Mười sáu dạng đột biến đã chấm và wild type chạy lại như §3.7; hai dạng D274N (`O14965_D274N`, `O14965_D274N_C290A_C393A`) vẫn bị bỏ (`--skip`), vì không tìm được neo Asp của DFG từ chuỗi.
- Phép chấm: `s1_case_single_label.report` (c6, case_score, 258 residue được giữ nhãn, tập pocket 2 = 14 residue, khe ATP cắt còn 56). Không đổi ngưỡng, không đổi tập residue.

## Y3. Dựng nhóm G mới
Nguồn toạ độ: `x1_coords_aurka_2026-12-06.tsv` (sha256 `b2776dea6120c6b61bdfaefcd0db31177b143d7a4cdba7ec30b8a20addfd7a9e`), 4J8N chain A, 266 vị trí UniProt liên tục 125–390, toạ độ của wild type dùng cho mọi dạng (không có cấu trúc riêng của từng dạng). Công thức đúng như `tools/g_features.py`: cột 2 = số residue có CB (CA với Gly) trong 10 Å, trừ chính nó, chia 40; cột 3 = RSA Shrake–Rupley (cùng bán kính, cùng bảng diện tích tối đa, theo amino acid của wild type); cột 4 = khoảng cách CB tới tâm các neo (neo tìm từ chuỗi bằng `find_anchors`, phải trùng với neo đã lưu), chia 50. Cột 5 (vị trí i/N) không đổi.
- Y3.1. Residue không có toạ độ (1–124 và 391–403, 137 residue) giữ nguyên giá trị cột 2–4 của wild type từ Boltz-2; residue có toạ độ nhận giá trị mới. Nhóm G vì vậy là bản lai; số residue được giữ nhãn thuộc phần không có toạ độ phải được báo cáo. Nbr và RSA của residue có toạ độ chỉ tính trên 266 residue có toạ độ (không có đuôi N/C), nên đuôi sát domain lộ hơn so với Boltz-2.
- Y3.2. Cột 2–4 giống hệt nhau ở mọi dạng (cùng toạ độ wild type, cùng amino acid wild type). Chỉ cột 1 (độ tin cậy) khác nhau:
  - Điều kiện A: cột 1 giữ pLDDT Boltz-2 của chính dạng đó (giữ nguyên file cũ).
  - Điều kiện B: cột 1 là một hằng, bằng trung bình cột 1 của G wild type từ Boltz-2 trên 403 residue (giá trị ghi lúc chạy). Mọi dạng khi đó có G giống hệt nhau, nên khác biệt giữa các dạng chỉ đến từ ESM-2, S và Q.
- Y3.3. Điều kiện C0 (đối chứng): G cũ không đổi.
- Y3.5. **Bổ sung 2026-12-06, sau khi lần dựng đầu tiên dừng ở phép kiểm tên residue và trước mọi điểm model:** chain A của 4J8N mang Asp ở vị trí 287 (dạng T287D); đó là chỗ duy nhất khác chuỗi wild type của `dataset_v2` trong 125–390 (so sánh toàn bộ 266 vị trí). Vậy 4J8N không phải cấu trúc wild type như các file 16, 17 và hand-over đã ngầm coi. Xử lý: vị trí 287 dùng amino acid của cấu trúc (Asp) cho mẫu số RSA (`SUBST = {287: "D"}`, mọi chỗ khác lệch thì dừng); cột 2–4 vẫn giống nhau ở mọi dạng. Hai dạng mang Asp287 (T287D và T287D+T288D) khớp với cấu trúc ở vị trí này, 14 dạng còn lại thì không; bảng từng dạng của báo cáo vẫn nêu từng dạng, và giới hạn này đi cùng kết quả. Phát hiện này cũng áp cho bậc A (file 16, AURKA, ô P2Rank và gom pocket trên 4J8N): thay một residue ở 287 không đổi tập residue có toạ độ nhưng đổi chuỗi bên của residue đó, nên phải ghi ở chỗ nói về 4J8N.
- Y3.4. Ba điều kiện cùng nằm trong một thư mục extra mới `case_x2/` (id gốc = C0, hậu tố `__A`, `__B`), nên mỗi seed chỉ cần một lần huấn luyện; không ghi đè `case_aurka/` hay các file `pred_single` đang có (arm tag `-x2`).

## Y4. Kiểm trước khi tin
- Y4.1. Dựng lại G wild type từ chính cif Boltz-2 bằng hàm của `g_features.py` và bằng hàm mới (coi mọi residue là có toạ độ) phải ra đúng file đã lưu (`allclose` 1e-5). Nếu không, dừng.
- Y4.2. C0 phải trùng điểm đã công bố (`...-case_extra.tsv`) ở cả 17 id × 3 seed (chênh lệch lớn nhất ≤ 1e-6) và file OOF của lần chạy mới trùng file OOF chính cùng seed. Nếu không, mọi kết quả A và B bị bỏ, không đưa vào bài.
- Y4.3. Neo của 16 dạng phải bằng neo của wild type.

## Y5. Phép đo (không chọn gì)
Mỗi điều kiện (C0, A, B) cho báo cáo y hệt §3.7: A, B trên wild type của điều kiện đó, C (median J(mut, WT) so với median J(seed, WT), k = 10, 15, 20, 30, 50, ba seed), bảng từng dạng của seed 2026. Wild type của điều kiện đó làm tham chiếu (đột biến và wild type cùng một kiểu G). Thêm: độ lệch của wild type khi đổi G, Jaccard top-k giữa WT của A (hoặc B) và WT của C0 cùng seed.
Tiêu chí duy nhất: "giữ được" = C đạt (median M ≥ median S) ở cả 15 ô (3 seed × 5 k) của điều kiện đó. Ô nào không đạt thì liệt kê nguyên văn. Không so A với B để chọn bản đẹp hơn; hai điều kiện đều được báo cáo.

## Y6. Dự đoán ghi trước
- P1: C0 trùng điểm đã công bố (đây là đối chứng, không phải kết quả).
- P2: A và B đều đạt cả 15 ô, vì tiêu chí C lỏng (đã công bố median M 0,60–0,91 so với median S 0,38–0,59) và nhóm G chỉ đóng góp 0,006 AUPR vĩ mô (§3.3). Nếu sai, báo.
- Không dự đoán con số cho độ lệch của wild type và cho hit của pocket 2.

## Y7. Giới hạn ghi cùng kết quả
- Một kinase, một cấu trúc (4J8N, 3,135 Å, ngoại lệ đã ghi ở X11.2).
- Model đã huấn luyện trên G từ Boltz-2; đưa G tinh thể vào là đổi phân phối (RSA, số láng giềng, khoảng cách tính trên cấu trúc khác; điều kiện B bỏ thông tin độ tin cậy).
- Toạ độ wild type cho mọi dạng: hậu quả cấu trúc của đột biến không được mô hình hoá ở cột 2–4 (chỉ cột 1 của điều kiện A còn mang khác biệt theo dạng). Đây vẫn chưa là "bậc B đầy đủ" (cấu trúc riêng của từng entry mang đột biến).
- Nhóm S và Q vẫn từ Boltz-2.
- Phần không có toạ độ (Y3.1) làm G là bản lai.

## Y8. Ghi chép
Script: `tools/x2_aurka_mutants_experimental.py` (`--selftest`, `build`, `report`). Kết quả đặt trong `results_experimental_structure/` với tên có ngày; phần "Kết quả và đối chiếu nguyên văn" thêm vào cuối file này sau khi chạy.

## Kết quả và đối chiếu nguyên văn (thêm 2026-12-06 sau khi chạy)
Số liệu: `results_experimental_structure/x2_aurka_mutants_report_2026-12-06.md` (bản đầy đủ trên server `case_x2/x2_report.txt`). Ba lần huấn luyện (seed 2026–2028, arm `...-x2`) chạy sau khi dựng `case_x2/` (lần dựng đầu dừng vì Y3.5, không có điểm nào được tạo trước đó).
- Y4.1: đạt (G wild type dựng lại từ cif Boltz-2 bằng cả hai hàm, trùng file đã lưu ở 1e-5).
- Y4.2: đạt, chênh lệch lớn nhất của C0 so với điểm đã công bố = 0,00e+00 ở 17 dạng × 3 seed; file OOF của lần chạy mới trùng file chính cả ba seed.
- Y4.3: đạt (neo của 16 dạng bằng neo wild type).
- P1: đúng. P2: đúng, C0 15/15, A 15/15, B 15/15 ô đạt (median M ≥ median S); không có ô FAIL để liệt kê.
- Đo thêm (Y5): độ lệch top-k của wild type khi đổi G, Jaccard so với C0 cùng seed: điều kiện A 0,875–1,000 (k = 10, 15, 20, 30, 50), điều kiện B 0,818–1,000. Hit pocket 2 ở k = 10 của wild type không đổi ở cả ba điều kiện và ba seed; ở các k khác chênh tối đa 1 residue (A: 8 thay 7 ở k = 50 seed 2027; B: 8 thay 7 ở k = 50 seed 2027 và 7 thay 6 ở k = 30 seed 2028). AUROC pocket 2 so với khe ATP của wild type từ 0,539–0,624 (C0) sang 0,549–0,659 (A) và 0,545–0,642 (B).
- 10 trong 258 residue được giữ nhãn không có toạ độ trong 4J8N.
Điều rút ra, đúng phạm vi: với G tính từ 4J8N (chuỗi T287D), cách §3.7 so top-k của dạng đột biến với wild type cho cùng kết luận; điều kiện B (G giống hệt nhau ở mọi dạng) cũng đạt, nên kết quả này không dựa vào việc G khác nhau giữa các dạng. Không rút ra rằng model "hiểu" cấu trúc thực nghiệm hơn: G vốn chỉ đóng góp 0,006 AUPR vĩ mô, và wild type gần như không đổi. Giới hạn ở Y7 và Y3.5 vẫn áp dụng; không sửa bài.
