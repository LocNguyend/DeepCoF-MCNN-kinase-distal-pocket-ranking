# Quyết định 17 (2026-12-06): nâng density peaks 8 Å thành cách gom chính

**Đây là quyết định sau khi đã thấy kết quả, không phải quy tắc ghi trước.** Quy tắc ban đầu (05, Q2) đặt single linkage 8 Å làm cách chính và density peaks (10, D3; `tools/e2_density_peaks.py`) làm kiểm tra thăm dò; cả hai bảng đã có số trước khi Lộc quyết định. Bất kỳ nơi nào của bài nói "quy tắc ghi trước" về cách gom chính phải sửa theo mục 3.

## 1. Quyết định
Lộc, 2026-12-06: chỉ nâng density peaks lên làm cách gom chính, không thêm cách phân cụm khác. Tham số giữ nguyên như density peaks đã chạy: 60 residue xuất phát, liên kết 8 Å (nguyên tử nặng, apo Boltz-2), mức tối thiểu 4 residue, trần 10 residue, điểm pocket là trung bình 5 điểm cao nhất, Jaccard ≥ 0,25, bỏ pocket khớp lõi ATP, cluster bootstrap 1.000 lần seed 2026.

## 2. Lý do
Single linkage nối mọi cặp residue gần nhau nên các vùng sát nhau bị gộp: 0,9 đến 1,3 ứng viên mỗi kinase, nên Top-1, Top-3, Top-5 và Top-10 gần như là một số. Density peaks cho khoảng 3,8 đến 4,7 ứng viên mỗi kinase nên Top-3 có nghĩa. Đây là lý do thiết kế (số ứng viên), nhưng số ứng viên của hai cách đã được thấy cùng lúc với hit rate (`05_rules_predicted_pocket_2026-12-01.md`, dòng 231, là phần viết sau khi density peaks đã chạy), nên **không** khẳng định đây là lý do độc lập với kết quả; bài phải nói đúng như vậy.
Mức tối thiểu 4 residue là lựa chọn tay (không có lý do viết ra ở 05, Q2.3) và chưa có phép kiểm 1, 2, 3, 5, 6; không đổi ở đây, ghi là giới hạn.

## 3. Việc phải đổi trong bài (do session giữ bài làm; tôi không sửa các file bài)
- §2.9: nêu density peaks là cách chính, single linkage thành kiểm tra thăm dò cùng các cách khác; sửa câu "the rules ... were run unchanged on the scores of the models trained on the single label" và câu "the rules of Table 4 stay the main rules"; nói thẳng rằng việc đổi cách chính được quyết định sau khi đã thấy bảng của cả hai cách.
- Bảng 4 và 5 (Top-k và theo tầng), các câu tóm tắt trong abstract, §3 (kết quả pocket), thảo luận và phần giới hạn, phụ lục S1–S9 (nhãn "main" của single linkage).
- Số liệu density peaks cho bảng chính đã có sẵn, đừng chạy lại: `results/e2_density_peaks_2026-12-01.md` (nhãn cũ, pub), `results_s1/d11_counts.tsv` (nhãn duy nhất), và các dòng density peaks của `results_label_scenarios/k12_report_2026-12-05.md` (kịch bản H, pub và S1, Top-1/3/5/10, tầng T1–T3, độ phủ). Mỗi con số đưa vào bài nên lấy lại từ file gốc và đối chiếu, vì bảng hiện hành có nhiều cột khác (chia theo cụm miền, 6 kinase dài, P2Rank).
- Phép đối chiếu đã có ở 2026-12-05 và 2026-12-06 (K1/K2; cấu trúc thực nghiệm của AURKA) đều đã chạy cả hai cách gom, nên không cần chạy lại khi đổi cách chính.

## 4. Chưa làm
Không chạy gì mới; không đổi `tools/` cũ; không sửa bài. Nếu sau này muốn thử cách gom khác (ví dụ DBSCAN hoặc phân cụm trên đồ thị tiếp xúc) thì cần file quy tắc ghi trước mới.
