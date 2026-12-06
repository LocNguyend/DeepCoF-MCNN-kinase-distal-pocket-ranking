# Quy tắc thử các cách đo khác cho bảng pocket - viết trước khi chạy, 2026-12-01

## Tình trạng của phép này

**Đây là phép thăm dò SAU KHI đã thấy kết quả.** Bảng giai đoạn C (split công bố, `gpuref-`, split sạch) đã được xem, và đã biết hai model MCNN chỉ sinh khoảng 1,1–1,3 ứng viên mỗi kinase. Vì vậy:

- Bảng chính vẫn là quy tắc đã khai báo ở `05_rules_predicted_pocket` và P4 của `04_rules_pocket`. Không con số nào ở đây thay thế nó.
- **Báo tất cả 9 bảng** dưới đây (3 cách gom × 3 cách chấm), cho mọi phương pháp. Không bỏ ô nào, không thêm ô sau khi thấy số. Muốn thêm thì ghi phụ lục có ngày và nói rõ lý do.
- Nếu vào bài thì chỉ vào với tư cách phép kiểm độ bền thêm sau, nói đúng như vậy.

Lúc viết file này chưa chạy bất cứ biến thể nào trong K2, K3, M2.

## Hai trục, mỗi lần đổi đúng một thứ

### Trục K - cách gom pocket từ điểm residue (P2Rank giữ pocket gốc ở mọi K)

Chung cho cả ba: hạt giống là 60 residue điểm cao nhất; pocket có từ 4 residue, giữ tối đa 10 residue điểm cao nhất; điểm pocket là trung bình 5 điểm cao nhất; xếp hạng như Q3.

- **K1** (đã khai báo, làm mốc): liên kết đơn, ngưỡng 8 Å, thành phần liên thông.
- **K2**: như K1 nhưng ngưỡng **5 Å** (đề xuất trong file bàn giao). Nghi ngờ nêu trước: residue liền nhau trên chuỗi có liên kết peptide nên ngưỡng nào cũng nối, K2 có thể không tách được khối.
- **K3**, bóc dần quanh đỉnh: lấy hạt giống điểm cao nhất chưa dùng làm tâm; nhóm gồm các hạt giống chưa dùng cách **tâm** không quá 8 Å (khoảng cách nguyên tử nặng nhỏ nhất, tính cả tâm). Nhóm từ 4 residue thì thành một pocket gồm 10 residue điểm cao nhất của nhóm, và chỉ 10 residue đó bị đánh dấu đã dùng; phần dư còn dùng được cho pocket sau. Nhóm dưới 4 residue thì tâm không được làm tâm nữa nhưng vẫn làm thành viên được. Lặp tới khi hết tâm. Không bắt buộc đủ số ứng viên nào.

### Trục M - cách coi một ứng viên là trúng reference pocket

- **M1** (đã khai báo, làm mốc): Jaccard ≥ 0,25 sau khi bỏ residue unknown.
- **M2**: khoảng cách giữa **tâm** ứng viên và **tâm** reference pocket ≤ **8 Å** và báo kèm **4 Å**. Tâm là trung bình tọa độ nguyên tử nặng của các residue, trên cùng cấu trúc apo Boltz-2. Ghép một-một, cặp gần nhất gán trước. Lưu ý nêu trước: đây là tâm residue, không phải tâm ligand, nên **không so được** với DCC trong y văn; ngưỡng 4 Å lấy theo thói quen của DCC, ngưỡng 8 Å bằng ngưỡng liên kết Q2. Cả hai là chọn tay, nên báo cả hai.

Tức 9 bảng: K1, K2, K3 × M1, M2 tại 8 Å, M2 tại 4 Å.

Việc **bỏ ATP pocket** giữ nguyên Q4 (Jaccard ≥ 0,25) ở mọi ô, để trục M chỉ đổi việc chấm trúng. Mẫu số 43 kinase, 114 reference pocket.

## Mốc ngẫu nhiên - bắt buộc

Nhiều ứng viên hơn thì Top-5, Top-10 tăng kể cả khi đoán bừa. Vì vậy mỗi ô có một dòng **điểm ngẫu nhiên**: mỗi residue nhận một điểm đều trên [0,1), đi qua đúng K và M của ô đó; trung bình **20 lần bốc**, seed 2026. Một phương pháp chỉ được đọc là có tín hiệu ở một ô khi đặt cạnh dòng này. Không khai báo phép kiểm ý nghĩa thống kê nào, nên **không tuyên bố thắng thua**.

## File điểm

Ba bộ cho hai model MCNN: đã công bố, `gpuref-`, `clean-` (theo H1 của `07_rules_split_clean`). Báo trung bình 3 seed; từng seed ghi ra TSV. P2Rank và probe-only c0, c1 không phụ thuộc split.

## Điều kiện nghiệm thu

`d6_measure_sensitivity.py --selftest`: ô K1 × M1 trên file đã công bố phải dựng lại **từng ô Top-k kèm khoảng bootstrap** của cả 9 dòng trong `c1_main_table_2026-12-01_res3.md`. Không qua thì không đọc ô nào khác.

## Không làm

Không huấn luyện lại, không chạy Boltz-2, không dùng GPU, không sửa `c1_pocket_ranking.py`, không đè file kết quả nào (ghi vào `pocket_ranking_out/d6/`).

---

# Phụ lục K (2026-12-01): kết quả

`tools/d6_measure_sensitivity.py`, chạy trên server bằng CPU. Self-test qua: K1 × M1 dựng lại đủ 9 dòng × 4 cutoff (kèm khoảng bootstrap) của bảng `_res3`. Đủ 9 bảng: `results/d6_tables_2026-12-01.md` (khớp bản server từng byte, 10.009 byte, hash32 `ca3c45cc`); từng lần chạy: `pocket_ranking_out/d6/d6_per_run.tsv` trên server.

1. **K2 không đạt mục đích**, đúng nghi ngờ nêu trước: 5 Å chỉ nâng số ứng viên của hai model từ 1,1–1,3 lên 2,0–2,2.
2. **K3 tạo được danh sách**: 7,0–7,9 ứng viên mỗi kinase, Top-3/5/10 tách nhau. Ở K3 × M1, Top-3 / Top-10: P2Rank 0,209 / 0,372; probe-only c0 0,233 / 0,279; c1 0,326 / 0,395; ESM2+Probe+MCNN công bố 0,240 / 0,349, gpuref 0,256 / 0,326, sạch 0,271 / 0,349; DeepCoF-MCNN công bố 0,209 / 0,326, sạch 0,202 / 0,333; ngẫu nhiên 0,040 / 0,090.
3. **Probe-only c1 (không có mạng neural) có Top-3 cao hơn DeepCoF-MCNN ở 9/9 bảng** trên split công bố (8/9 trên split sạch), và cao hơn ESM2+Probe+MCNN ở 8/9 trên cả hai split. Top-10: 7/9 và 8/9.
4. **Mức tụt trên split sạch không nhất quán giữa các cách đo** (so `gpuref-` → sạch, 9 bảng). Top-3: DeepCoF-MCNN giảm 5, tăng 3, bằng 1; ESM2+Probe+MCNN giảm 4, tăng 3, bằng 2. Top-10: giảm 4 / tăng 4 / bằng 1 và giảm 6 / tăng 2 / bằng 1. Ở K3 × M1, DeepCoF-MCNN gần như không đổi (Top-3 0,209 → 0,202). Vì vậy câu "điểm pocket thấp hơn trên split sạch" ở phụ lục H của `07_rules_split_clean` **chỉ đúng cho quy tắc đã khai báo (K1 × M1)**, không đúng cho mọi cách đo.
5. **T3, split công bố**: hai model gần như không bao giờ cao hơn điểm ngẫu nhiên (Top-3: DeepCoF-MCNN 1/9 bảng, ESM2+Probe+MCNN 0/9; Top-10 cũng vậy). Trên split sạch DeepCoF-MCNN cao hơn ngẫu nhiên ở 8/9 (Top-3) và 7/9 (Top-10), nhưng T3 chỉ có 14 kinase và chênh lệch cỡ một đến vài kinase; không đọc thành tín hiệu.
6. **M2 ở 8 Å quá dễ**: ở K3, điểm ngẫu nhiên đã đạt Top-10 0,390.
7. **Giới hạn khi đọc**: chọn sau khi thấy kết quả; không có phép kiểm thống kê; các bảng không độc lập với nhau nên đếm "mấy trên 9" chỉ là mô tả. Dòng ngẫu nhiên đi qua K của ô nên là mốc cho các phương pháp có điểm theo residue, **không** phải mốc khớp cho P2Rank (11 ứng viên gốc). K3 × M1 cho hai model Top-3 ngang hoặc cao hơn P2Rank, nhưng **không được chọn riêng ô đó** để nói vậy.

## Quyết định của tác giả (2026-12-01): đưa vào bài

Bảng chính giữ quy tắc đã khai báo; K3 × M1 vào bài làm phép kiểm độ bền thêm sau (Table 17), kèm probe-only và điểm ngẫu nhiên; đủ 9 bảng ở `manuscript/supplementary.md`. Chèn bằng `manuscript/checks/add_pocket_2026-12-01.py`.
