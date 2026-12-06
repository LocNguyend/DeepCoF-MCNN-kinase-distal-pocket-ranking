# Quy tắc 24 (2026-12-07): chạy lại sáu kinase dài và AURKA bằng mean-shift

Viết trước khi chạy. Lộc, 2026-12-07: "chạy lại sáu kinase dài và AURKA bằng mean-shift", sau quyết định 23 (mean-shift là cách gom chính của kết quả xếp hạng pocket). Không sửa `tools/` cũ; thêm `tools/x5_meanshift_long6_aurka.py` dùng lại hàm của `x3_meanshift_pockets.py`, `s1_long6_eval.py`, `x1_experimental_structure.py`.

## Y1. Sáu kinase dài (file 11, 13)
- Điểm, cửa sổ 560, 6 kinase, 9 reference pocket (T1 4, T2 2, T3 3), P2Rank trên cấu trúc của ROOT6 và hai model ba seed, baseline c0 và c1: giữ nguyên như lần chạy cũ; chỉ thay bước gom bằng mean-shift σ = 4 Å, τ = 0,3 (ô chính của file 21, không đổi ô).
- Kiểm: density peaks và single linkage chạy lại phải dựng đúng từng dòng của `long6_eval_s1/out/long6_counts.tsv`; mẫu số đúng 6/9/{4,2,3}. Không đạt thì dừng.
- Khoảng ứng viên khai báo ở file 13 (khoảng 1 ứng viên/kinase với single linkage, 3–6 với density peaks) không có tương đương cho mean-shift; báo số ứng viên/kinase như đã đo, không đặt ngưỡng sau.
- Không kiểm định, không khoảng bootstrap (E3); sáu kinase và chín reference pocket không xếp hạng được phương pháp.

## Y2. AURKA (file 16, X11)
- Một kinase (O14965), 6 reference pocket (5 ở T1, 1 ở T2); cấu trúc Boltz-2 apo và cấu trúc thực nghiệm 4J8N (chain A); hai predset (pub cho baseline, S1 cho hai model) như `x1_experimental_structure.py eval --aurka`; thêm mean-shift cạnh density peaks và single linkage.
- Kiểm: density peaks và single linkage trên AURKA phải dựng đúng từng dòng của `pocket_ranking_out/x1_aurka/x1_counts.tsv`; chế độ apo đủ 43 kinase phải dựng đúng các dòng H của `k12_counts.tsv` (X9). Không đạt thì dừng.
- Ứng viên của AURKA bản hoang dại (seed 2026–2028, baseline) được ghi cùng residue, reference pocket khớp, chỉ số Jaccard, để dựng lại Supplementary Table S16 (hạng và Jaccard so với pocket thứ hai).
- Không chạy lại 16 dạng đột biến (không có bước gom) và các phép đo mức residue.

## Y3. Giới hạn ghi cùng kết quả
Cả hai là một và sáu kinase, không phải mẫu để xếp hạng phương pháp; mean-shift đã được chọn trước ở file 23 nên đây không phải lần chọn lại; các kết luận đã công bố cho hai bộ này chỉ đổi khi số mới đổi chúng, và đổi thì ghi.

## Y4. Ghi chép
Script: `tools/x5_meanshift_long6_aurka.py` (`--selftest`, `run --long6`, `run --aurka`). Kết quả: `results_meanshift/x5_*`; đầy đủ trên server `pocket_ranking_out/x5_aurka/` và `long6_eval_s1/out/x5_*`. Kết quả nối vào cuối file này.

## Kết quả và đối chiếu nguyên văn (thêm 2026-12-07 sau khi chạy)
Số liệu: `results_meanshift/x5_long6_counts_2026-12-07.tsv` (27 dòng: 3 cách gom × 9 run), `x5_aurka_ms_counts_2026-12-07.tsv`, `x5_aurka_ms_candidates_apo_2026-12-07.tsv` (ứng viên apo_E của mean-shift: residue, reference pocket khớp, Jaccard; Hr1→pocket 4, Hr2→3, Hr3→2 "pocket thứ hai", Hr4→6, Hr5→7, Hr6→5); đầy đủ trên server `long6_eval_s1/out/x5_*` và `pocket_ranking_out/x5_aurka/`. Script bản chạy: `tools/x5_meanshift_long6_aurka.py`, sha256 `7e1f926e2ceda3f519a5fda357a5e4a133752de682d40e3e5074709bc65f838f`. Kiểm Y1 và Y2 đạt: density peaks và single linkage dựng lại đúng `long6_counts.tsv` và các dòng của x1/k12 (một sửa nhỏ ở phép đếm kỳ vọng của bộ pub, ghi trong review_notes). CPU, vài phút.
- Sáu kinase dài (mean-shift): ứng viên/kinase 5,67 ± 0,33 (ESM2+Probe+MCNN), 5,11 ± 0,82 (DeepCoF-MCNN); Top-1 0,167 cho cả hai model ở mọi seed; Top-3 = Top-10 là 0,222 ± 0,096 (ESM2+Probe+MCNN: 1, 1, 2 kinase) và 0,167 ± 0,000 (DeepCoF-MCNN: 1, 1, 1); c0 0,167 ở Top-1/3/10; c1 0,000/0,167/0,167; P2Rank 0,000/0,000/0,167 (IGF1R hạng 5). T1 Top-3: 0,250 ± 0,000 (DeepCoF-MCNN), 0,333 ± 0,144 (ESM2+Probe+MCNN); T2 và T3 đều 0.
- Khớp theo kinase (mean-shift): pocket thứ hai của GAK (O14976_p2, T1) hạng 1 ở cả sáu run của hai model, hạng 1 ở c0, hạng 2 ở c1; ALK (Q9UM73_p5, T1) hạng 3 ở ESM2+Probe+MCNN seed 2028; P2Rank IGF1R hạng 5. Mean-shift đổi một kinase ở ba trong sáu run so với density peaks (DeepCoF-MCNN 2026: 2→1, 2027: 0→1; ESM2+Probe+MCNN 2028: 1→2); CDC42BPB (T2) không còn khớp ở DeepCoF-MCNN 2026.
- AURKA, cấu trúc Boltz-2 → 4J8N, bốn chữ số Top-1/3/5/10: P2Rank 0001 → 0111 ở cả ba cách gom; c0 1111 → 1111; c1 1111 → 1111; ESM2+Probe+MCNN 2333 → 3333 (density peaks 1222 → 3333, single linkage 2222 → 2222); DeepCoF-MCNN 3333 → 3333 (single linkage 2222 → 2222). Không phương pháp nào mất hit ở 4J8N.
- Ứng viên AURKA bản hoang dại (mean-shift, Boltz-2): ESM2+Probe+MCNN 3, 4, 3 ứng viên, không ứng viên nào khớp pocket thứ hai (Jaccard cao nhất 0,20, 0,20, 0,14); DeepCoF-MCNN 4, 5, 4 ứng viên, ứng viên hạng 1 khớp pocket 3 (0,40 và 0,50) ở seed 2026, 2027 và khớp pocket thứ hai (0,33) ở seed 2028; c0 ứng viên hạng 1 khớp pocket thứ hai (0,33); c1 khớp pocket 3 (0,40), chạm pocket thứ hai ở 0,26 nhưng chỉ được tính cho pocket 3; P2Rank 9 ứng viên, không khớp pocket thứ hai.
- Đổi so với bản trước: câu "không ứng viên nào của phương pháp nào khớp pocket thứ hai" chỉ còn đúng với single linkage; với mean-shift DeepCoF-MCNN seed 2028 và c0 khớp. Một seed và một baseline không cho thấy model ưu tiên pocket thứ hai. Y3 vẫn áp dụng: một kinase và sáu kinase không xếp hạng được phương pháp.
