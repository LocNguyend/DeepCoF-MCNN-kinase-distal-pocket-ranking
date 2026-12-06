# Quy tắc 21 (2026-12-06): density peaks và mean-shift là hai thang đo gom pocket, báo cáo song song

Viết trước khi chạy. Lộc, 2026-12-06: "chọn 2 cách density peaks và mean-shift làm 2 thang điểm để đo luôn"; "chỉ chạy seq thôi -> làm cách chia chính". Thay thế vai trò quyết định của Z6 (file 19): không còn chọn một cách, cả hai cùng được báo cáo. Không sửa bài; không đổi `tools/` cũ.

## W1. Phạm vi
- Chỉ nhãn duy nhất (S1, 44 protein, unknown che), bộ điểm `experiments/pred_single`, split huấn luyện theo cụm chuỗi (prefix `S1-`, cách chia chính). Không chạy split domain (`S1D-`): Lộc, 2026-12-06, "chỉ có 1 phần 3.1 để test 2 cách chia thôi" — hai cách chia chỉ được so ở §3.1, mọi phần khác (kể cả hai thang gom) dùng một cách chia (seq). Không dùng bộ điểm pub (đã xoá, file 20).
- 43 kinase, reference H (114 reference pocket), apo Boltz-2, hai model (ESM2+Probe+MCNN, DeepCoF-MCNN) ba seed 2026–2028, baseline c0 và c1. P2Rank không đi qua bước gom, không chạy lại.
- Phép đo: Top-1/3/5/10 theo kinase, tầng T1–T3 ở Top-3 và Top-10, độ phủ, ứng viên/kinase, như `k12_counts.tsv`; baseline có khoảng cluster bootstrap 1.000 lần seed 2026.

## W2. Hai thang
- Thang 1 = density peaks 8 Å (file 17), thang 2 = mean-shift 3D ô chính σ = 4 Å, τ = 0,3 (file 19, Z3). Mọi thứ khác giữ nguyên Z2 (60 residue, MINPOCK 4, trần 10, trung bình 5 điểm cao nhất, Jaccard ≥ 0,25, bỏ ứng viên ATP, khớp một-một).
- Lưới σ ∈ {3,4,5,6} Å × τ ∈ {cứng, 0,3} giữ làm độ nhạy cho thang 2; không đổi ô chính sau khi thấy kết quả.
- Không có thang nào "thắng": mỗi bảng ghi cả hai cột cạnh nhau.

## W3. Kiểm trước khi tin
Selftest tổng hợp của `x3_meanshift_pockets.py`; trên server density peaks (apo, 43 kinase, split seq) phải dựng lại từng dòng DP của predset S1 trong `k12_counts.tsv`. Không đạt thì dừng.

## W4. Giới hạn ghi cùng kết quả
Hai thang cùng dùng 43 kinase và 114 reference pocket đã thấy (hậu nghiệm); cách chọn ô chính của mean-shift đặt trước nhưng ô này đã được xem ở lần chạy trước (file 19); mean-shift có nhiều ứng viên/kinase hơn (5,4 so với 4,5) nên Top-10 cao hơn chưa tách khỏi "nhiều ứng viên"; MINPOCK 4 chưa kiểm độ nhạy; một split (seq) nên không nói gì về split domain.

## W5. Ghi chép
Script: `tools/x3_meanshift_pockets.py` (`--selftest`, `run`; bản sửa bỏ pub, chỉ S1 seq). Kết quả: `results_meanshift/x3_s1_report_2026-12-06.md`; đầy đủ trên server `pocket_ranking_out/x3_s1/`. Kết quả nối vào cuối file này.

## Kết quả và đối chiếu nguyên văn (thêm 2026-12-06 sau khi chạy)
Số liệu: `results_meanshift/x3_s1_report_2026-12-06.md` (đầy đủ trên server `pocket_ranking_out/x3_s1/`). Kiểm W3 đạt: selftest, và density peaks dựng lại đúng 9 dòng DP của `k12_counts.tsv` (6 model ở predset S1, 3 baseline so với dòng predset pub vì baseline không phụ thuộc bộ điểm; lần chạy đầu dừng vì phép kiểm này đòi dòng baseline ở predset S1 không tồn tại, đã sửa phép kiểm trước khi ghi kết quả). Script bản chạy: sha256 `96ac3261e3e66dea4013e10fbc976c3e887637d83e491f7a27ed3a0c90f85e8c`.
- Top-3 (DP / MS σ4 τ0,3): DeepCoF-MCNN 0,302 / 0,326; ESM2+Probe+MCNN 0,225 / 0,202. Top-10: 0,380 / 0,403 và 0,287 / 0,326. P2Rank 0,209 và 0,372 ở cả hai.
- Ứng viên/kinase: DP 4,30, MS ô chính 5,02 (σ3 6,26; σ5 3,81; σ6 3,10 với τ0,3). Residue ở ≥ 2 ứng viên ở ô chính 5,7% (reference 9,2%).
- Đọc đúng phạm vi: hai thang gần nhau ở Top-1/3, mean-shift cao hơn ở Top-10 cùng với nhiều ứng viên hơn; σ ≥ 5 Å kém hơn density peaks. Không thang nào được chọn làm "thắng"; W4 vẫn áp dụng. Không sửa bài.
