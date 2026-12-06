# Quy tắc: density peaks trên split theo domain (viết 2026-12-02, TRƯỚC khi chạy)

Chưa có con số nào của phép chạy này khi viết file. Các số dưới đây chỉ là số đã có từ trước (bảng chính theo domain sau P6 và phụ lục H trên split theo trình tự).

## 1. Việc làm và lý do

Phụ lục H (`05_rules_predicted_pocket_2026-12-01.md`) chạy density peaks chỉ trên split theo trình tự. Bài hiện nói rằng split theo domain cho Top-k thấp hơn (Top-3 0,062 với ESM2+Probe+MCNN và 0,039 với DeepCoF-MCNN ở 8 Å), nhưng chưa nói density peaks có đổi điều đó hay không. Phép chạy này trả lời đúng câu đó.

## 2. Quy tắc (không đổi so với phụ lục H)

- D1. Dữ liệu: 43 kinase, 114 reference pocket, tầng T0–T3, apo do Boltz-2 dự đoán, như bảng chính.
- D2. Điểm: các file điểm của split theo domain (`clean-ESM2-MCNN+Q-p0.3`, `clean-ESM2-MCNN+SGQ-p0.3` và hai seed 2027, 2028 của mỗi model). Hai model, ba seed.
- D3. Cách gom: đúng `make_pockets_dp` của `tools/e2_density_peaks.py` (hạt giống 60, ngưỡng 8 Å, MINPOCK 4, trần 10, trung bình 5 điểm cao nhất, Jaccard 0,25, bootstrap 1000 seed 2026). Không đổi tham số nào.
- D4. Chỉ đổi một thứ so với bảng chính theo domain: cách gom pocket (single linkage 8 Å → density peaks 8 Å). Probe-only và P2Rank không đọc điểm của split nên không chạy lại.
- D5. Không kiểm định thống kê, không tuyên bố thắng thua giữa hai model (Q5 giữ nguyên). Báo mean ± SD trên ba seed, cạnh số của single linkage cùng split.
- D6. Bài ghi rõ đây là phép kiểm chạy sau khi đã thấy kết quả của bảng chính, như density peaks trên split theo trình tự.

## 3. Dự đoán ghi trước

- P-a. Số ứng viên mỗi kinase của cả hai model tăng so với single linkage trên cùng split và đạt ít nhất 3,0 (trên split theo trình tự density peaks cho 4,6–4,9).
- P-b. Top-3 theo domain với density peaks không thấp hơn Top-3 của single linkage cùng split, ở cả hai model.
- P-c. Top-3 theo domain với density peaks không vượt Top-3 theo trình tự với density peaks (0,248 và 0,233).
- P-d. Hai model không đổi thứ tự một cách có ý nghĩa: không kết luận thứ tự (D5).

Nếu một dự đoán sai, ghi nguyên văn vào mục 5 và báo cả trong bài; không sửa quy tắc.

## 4. Tự kiểm viết trước

`tools/d11_density_domain.py --selftest` phải dựng lại **từng dòng** density peaks của split theo trình tự (Top-1/3/5/10 và số ứng viên của từng model và seed) trong `e2_density_peaks_<date>.md`, và dựng lại từng dòng single linkage của split theo domain trong `c1_main_table_<date>_res3_clean_p6.md` hoặc `d7_counts.tsv` (V0, split `dom`). Nếu không dựng lại được thì không dùng số.

## 5. Kết quả (điền sau khi chạy)

Chạy 2026-12-02 trên server bằng CPU, `tools/d11_density_domain.py` (3.768 byte, hash32 `9e673261`). Self-test qua: dựng lại 6 dòng density peaks của split theo trình tự trong `e2_density_peaks_2026-12-01_res3.md` và 6 dòng single linkage của split theo domain (V0) trong `d7_counts.tsv`. Đếm theo từng lần chạy ở `results/d11_counts_density_domain_2026-12-02.tsv` (hash32 `588e89e7`, trùng bản trên server).

Top-k trung bình ba seed trên 43 kinase, split theo domain, density peaks 8 Å (trong ngoặc: single linkage 8 Å của bảng chính cùng split):

| Model | Ứng viên/kinase | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---:|---|---|---|---|
| ESM2+Probe+MCNN | 4,8 (1,1) | 0,101 ± 0,013 (0,039) | 0,217 ± 0,027 (0,062) | 0,240 ± 0,027 (0,062) | 0,248 ± 0,036 (0,062) |
| DeepCoF-MCNN | 4,8 (1,2) | 0,031 ± 0,013 (0,023) | 0,163 ± 0,047 (0,039) | 0,194 ± 0,048 (0,039) | 0,217 ± 0,036 (0,039) |

Tầng T3 (14 kinase): Top-3 0,071 ± 0,000 (ESM2+Probe+MCNN) và 0,119 ± 0,041 (DeepCoF-MCNN); Top-10 0,119 ± 0,041 và 0,167 ± 0,041.

Đối chiếu dự đoán ghi trước:
- P-a đúng: 4,8 ứng viên/kinase ở cả hai model, tăng từ 1,1 và 1,2, và trên 3,0.
- P-b đúng: Top-3 tăng từ 0,062 lên 0,217 và từ 0,039 lên 0,163.
- P-c đúng: 0,217 < 0,248 và 0,163 < 0,233.
- P-d: không kết luận thứ tự. Ghi nhận không kết luận: ở split theo domain ESM2+Probe+MCNN có Top-3 cao hơn DeepCoF-MCNN (0,217 và 0,163, khoảng một độ lệch chuẩn của mỗi bên chồng nhau), còn ở tầng T3 thứ tự đảo lại so với split theo trình tự (0,071 và 0,000 ở split theo trình tự; 0,071 và 0,119 ở split theo domain).

Một điều dự đoán không nói trước: mức giảm từ split theo trình tự sang split theo domain không nhỏ đi khi dùng density peaks (ESM2+Probe+MCNN 0,248 → 0,217; DeepCoF-MCNN 0,233 → 0,163, so với 0,101 → 0,062 và 0,085 → 0,039 với single linkage). Vì vậy bài chỉ nói hit rate ở split theo domain thấp hơn với cả hai cách gom, không nói cách gom làm mất khác biệt giữa hai split.
