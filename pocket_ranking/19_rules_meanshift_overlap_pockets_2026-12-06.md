# Quy tắc 19 (2026-12-06): gom pocket bằng mean-shift 3D, cho phép một residue thuộc hai pocket

Viết trước khi viết script và trước khi chạy. Lộc, 2026-12-06: density peaks vẫn là kết quả chính (file 17); thử mean-shift 3D có chồng lấn như mở rộng, "kiểm tra kết quả tốt hơn thì lấy". Vì "tốt hơn" được xét trên đúng 43 kinase và 114 reference pocket đã thấy, tiêu chí lấy được viết ở Z6 trước khi chạy. Không sửa bài; không đổi `tools/` cũ.

## Z1. Phạm vi
43 kinase của bảng chính, reference H (`results/c0_inputs_2026-12-01_res3.tsv`, dòng H của `k12`), cấu trúc apo Boltz-2, hai bộ điểm (pub = `experiments/pred`, S1 = `experiments/pred_single`), baseline c0 và c1, hai model (ESM2+Probe+MCNN, DeepCoF-MCNN) ba seed 2026–2028. P2Rank không đi qua bước gom nên không chạy lại. Cách so: đúng cột và đúng phép tính của `k12_counts.tsv` (Top-1/3/5/10 theo kinase, tầng T1–T3, độ phủ, số ứng viên/kinase).

## Z2. Phần giữ nguyên
60 residue xuất phát (điểm cao nhất, có toạ độ), mức tối thiểu 4 residue, trần 10 residue theo điểm, điểm pocket = trung bình 5 điểm cao nhất, Jaccard ≥ 0,25 sau khi bỏ residue unknown, bỏ ứng viên khớp lõi ATP, mỗi ứng viên và mỗi reference khớp một lần, cluster bootstrap 1.000 lần seed 2026. Chỉ thay bước gom.

## Z3. Gom bằng mean-shift
- Vị trí residue: trung bình toạ độ mọi nguyên tử nặng của residue (khác với density peaks, vốn dùng khoảng cách nhỏ nhất giữa nguyên tử nặng).
- Hàm điểm mượt: f(x) = Σ_i s_i · exp(−|x − c_i|² / 2σ²), s_i = điểm của model, i chạy trên 60 residue xuất phát.
- Mỗi residue xuất phát đi theo mean-shift từ c_i: x ← Σ s_j K c_j / Σ s_j K, dừng khi bước dịch < 0,01 Å hoặc sau 500 vòng. Các điểm hội tụ được xếp theo f giảm dần (hoà thì theo vị trí residue nhỏ nhất đi về đó); giữ điểm nếu chưa có điểm đã giữ nào trong vòng σ (cách của sklearn). Các điểm giữ là đỉnh m_k.
- Gán mềm: r_ik = softmax_k(−|c_i − m_k|² / 2σ²) (không có tiên nghiệm theo đỉnh). Residue i thuộc đỉnh argmax_k r_ik, và thuộc thêm mọi đỉnh k có r_ik ≥ τ. "Gán cứng" = chỉ argmax (không thêm), khi đó các nhóm rời nhau như density peaks. Một residue có thể thuộc nhiều hơn hai pocket nếu ba trọng số đều ≥ τ.
- Mỗi đỉnh cho một ứng viên theo Z2 (số thành viên < 4 thì bỏ, giữ 10 điểm cao nhất, điểm = trung bình 5 điểm cao nhất). Ứng viên có thể chung residue với nhau.
- Lưới: σ ∈ {3, 4, 5, 6} Å; τ ∈ {cứng, 0,3}. Cả 8 ô được báo cáo. Ô chính ghi trước: σ = 4 Å, τ = 0,3. Không chọn lại ô chính sau khi thấy kết quả.

## Z4. Kiểm trước khi tin
- Self-test trên dữ liệu tổng hợp: hai chùm điểm tách xa cho hai đỉnh; một residue nằm giữa hai chùm có hai thành viên khi τ = 0,3 và một khi gán cứng; gán cứng cho các nhóm rời nhau; mức tối thiểu 4, trần 10 và trung bình 5 điểm cao nhất đúng như `make_pockets_dp`; kết quả không đổi khi đổi thứ tự residue đầu vào.
- Trên server, bằng đúng đường chạy này, density peaks (apo, 43 kinase) phải dựng lại từng dòng DP của `k12_counts.tsv` (Top-k và số ứng viên). Không đạt thì dừng.

## Z5. Phép đo báo cáo
Cho mỗi ô lưới và cho density peaks: Top-1/3/5/10 (trung bình ± độ lệch chuẩn mẫu qua ba seed cho model; một lần chạy và khoảng bootstrap cho baseline), tầng T1–T3 ở Top-3 và Top-10, độ phủ, số ứng viên/kinase, số đỉnh/kinase, và với τ = 0,3: tỉ lệ residue thuộc từ hai ứng viên trở lên trong số residue được dùng, so với 9,2% (88/955) ở phía reference.

## Z6. Tiêu chí "tốt hơn thì lấy" (viết trước khi chạy; Lộc chỉnh được trước khi chạy)
Mean-shift ô chính (σ = 4 Å, τ = 0,3) thay density peaks làm cách gom chính chỉ khi cả bốn ô (ESM2+Probe+MCNN và DeepCoF-MCNN, mỗi model ở pub và S1) cùng thoả:
1. Top-3 trung bình ba seed ≥ Top-3 của density peaks cộng 2/43 (0,047, hai kinase);
2. Top-10 trung bình ba seed không thấp hơn density peaks quá 1/43 (0,023).
Không thoả thì density peaks giữ vai trò chính, mean-shift vào phụ lục. Nếu thoả, đây là lần đổi cách chính thứ hai và cũng là sau khi đã thấy kết quả; bài phải nói đúng như vậy, và cột τ = cứng cho biết phần cải thiện đến từ mean-shift hay từ chồng lấn. Các ô khác của lưới chỉ để xem độ nhạy, không dùng để thay ô chính.

## Z7. Dự đoán ghi trước
- Số ứng viên/kinase của mean-shift gần density peaks (3,8–4,7), thay đổi theo σ (σ nhỏ thì nhiều đỉnh hơn).
- Chồng lấn có thể làm các ứng viên gần giống nhau chiếm nhiều hạng, mà mỗi reference chỉ khớp một lần, nên Top-3 có thể không tốt hơn; không dự đoán hướng của chênh lệch.

## Z8. Giới hạn ghi cùng kết quả
Cách gom thứ ba được thử trên dữ liệu đã dùng cho hai cách đầu; một mức tối thiểu 4 residue chưa kiểm; vị trí residue là trung bình nguyên tử, không phải bề mặt; điểm của model giữ nguyên; chồng lấn của reference (9,2%) là một chiều so sánh, không phải bằng chứng trực tiếp cho cách gán.

## Z9. Ghi chép
Script: `tools/x3_meanshift_pockets.py` (`--selftest`, `run`). Kết quả: `results_meanshift/` với tên có ngày. Phần "Kết quả và đối chiếu nguyên văn" thêm vào cuối file này sau khi chạy.

## Kết quả và đối chiếu nguyên văn (thêm 2026-12-06 sau khi chạy)
Số liệu: `results_meanshift/x3_report_2026-12-06.md` (đầy đủ trên server `pocket_ranking_out/x3/`). Tự kiểm Z4 đạt: selftest tổng hợp, và density peaks dựng lại đúng 15 dòng DP của `k12_counts.tsv`.
- Z6: **không thoả** (kết luận do chính script in ra). Top-3 của ô chính thấp hơn density peaks ở ba trong bốn ô (−0,016; −0,008; −0,023) và cao hơn 0,023 ở ô còn lại (DeepCoF-MCNN, S1), không ô nào đạt +0,047; Top-10 đạt ở cả bốn ô (+0,023 đến +0,054). Density peaks giữ vai trò chính, mean-shift vào phụ lục.
- Z7: số ứng viên/kinase của ô chính (5,4) cao hơn density peaks (4,5), thay đổi theo σ (6,5 ở σ = 3 Å đến 3,0 ở σ = 6 Å), nên dự đoán "gần density peaks" chỉ đúng ở σ = 5 Å (3,9). Dự đoán chồng lấn không giúp Top-3: đúng ở ô chính (τ = 0,3 và gán cứng cho Top-3 ở mức gần nhau).
- Đọc đúng phạm vi: lợi ích ở Top-10 của σ = 4 Å đi cùng việc có thêm ứng viên (5,2–5,4 so với 4,5), nên chưa tách được "gom tốt hơn" khỏi "nhiều ứng viên hơn". Ở σ = 6 Å (ít ứng viên hơn) kết quả xấu hơn rõ ở cả hai model. Chồng lấn (τ = 0,3 so với gán cứng) thay đổi Top-3 theo cả hai hướng và không vượt độ lệch giữa seed; tỉ lệ residue ở ≥ 2 ứng viên là 0,059 ở ô chính (reference: 0,092).
- P2Rank, c0, c1 xem bảng trong báo cáo; hai baseline c0 và c1 nhạy với σ (Top-3 của c0 từ 0,233 xuống 0,163 khi σ lên 6 Å).
Không sửa bài; không đổi cách chính (file 17).
