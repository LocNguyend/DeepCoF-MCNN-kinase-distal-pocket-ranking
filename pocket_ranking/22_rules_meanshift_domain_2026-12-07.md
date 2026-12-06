# Quy tắc 22 (2026-12-07): chạy thêm mean-shift trên split domain, để hai thang gom được báo cáo ở cả hai cách chia

Viết trước khi chạy. Lộc, 2026-12-07: "chạy thêm đi, vì đây là 2 thang điểm khác nhau". Gỡ W1 của file 21 (không chạy split domain; ban đầu Lộc 2026-12-06 giới hạn hai thang ở split seq). Không sửa `tools/` cũ; thêm `tools/x4_meanshift_domain.py` dùng lại hàm của `x3_meanshift_pockets.py`.

## V1. Phạm vi
- Nhãn duy nhất S1, bộ điểm `experiments/pred_single`, split theo cụm domain (prefix `S1D-`), hai model (DeepCoF-MCNN, ESM2+Probe+MCNN), ba seed 2026–2028. 43 kinase, reference H (114 reference pocket), apo Boltz-2.
- Hai cách gom: density peaks 8 Å (dựng lại để kiểm) và mean-shift ô chính σ = 4 Å, τ = 0,3 (file 19, Z3; file 21, W2). Mọi thứ khác giữ nguyên (60 residue, MINPOCK 4, trần 10, trung bình 5 điểm cao nhất, Jaccard ≥ 0,25, bỏ ứng viên ATP, khớp một-một).
- Không chạy lưới σ × τ ở split domain; không đổi ô chính sau khi thấy kết quả. Baseline (P2Rank, c0, c1) không phụ thuộc split huấn luyện nên không chạy lại.

## V2. Kiểm trước khi tin
Selftest của `x3_meanshift_pockets.py`; trên server density peaks ở split domain phải dựng lại đúng 6 dòng `H0 dom` của `results_s1/d11_counts.tsv` (cand, Top-1/3/5/10, tầng, độ phủ). Không đạt thì dừng và không ghi kết quả.

## V3. Giới hạn ghi cùng kết quả
Như W4 của file 21 (43 kinase và 114 reference pocket đã thấy; mean-shift có nhiều ứng viên/kinase hơn nên Top-10 cao hơn chưa tách khỏi "nhiều ứng viên"; MINPOCK 4 chưa kiểm độ nhạy). Hai thang vẫn báo cáo cạnh nhau, không chọn thang "thắng" sau khi thấy kết quả; không sửa lại kết luận đã công bố trong bản thảo ngoài việc thêm cột.

## V4. Ghi chép
Script: `tools/x4_meanshift_domain.py` (`--selftest`, `run`). Kết quả: `results_meanshift/x4_dom_*`; đầy đủ trên server `pocket_ranking_out/x4_dom/`. Kết quả nối vào cuối file này.

## Kết quả và đối chiếu nguyên văn (thêm 2026-12-07 sau khi chạy)
Số liệu: `results_meanshift/x4_dom_counts_2026-12-07.tsv` (12 dòng: 2 cách × 2 model × 3 seed; đầy đủ trên server `pocket_ranking_out/x4_dom/`); các ô chính ở split seq lấy từ `x3_counts.tsv` và lưu ở `results_meanshift/x3_s1_main_cells_counts_2026-12-06.tsv`. Kiểm V2 đạt: selftest của x3 và density peaks split domain dựng lại đúng 6 dòng `H0 dom` của `d11_counts.tsv`. Script bản chạy: sha256 `d0d0c47131f35af230bb7079aa4d78ed47fd4e86ef3f1c360b62065dd674487c`. Máy chạy: CPU, vài phút.
- Top-3 split domain (DP / MS): DeepCoF-MCNN 0,264 / 0,264; ESM2+Probe+MCNN 0,256 / 0,240. Top-10: 0,310 / 0,333 và 0,287 / 0,372. Ứng viên/kinase: 4,02 / 5,50 và 4,33 / 5,70.
- Đọc đúng phạm vi: ở split domain cũng như ở split seq, hai thang bằng nhau ở Top-1/3 và mean-shift cao hơn ở Top-10 cùng với nhiều ứng viên hơn; chuyển split không làm hai model đổi cùng một hướng ở cả hai thang. V3 vẫn áp dụng; không thang nào được chọn là "thắng".
- Bài: Bảng 13 thêm dòng mean-shift ở hai split; Bảng 14 có DP, MS và peeling cạnh nhau cho mọi phương pháp (DP/MS từ các file trên, peeling từ d6).
