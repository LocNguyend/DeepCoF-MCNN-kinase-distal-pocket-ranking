# Quy tắc kiểm ADP có chiếm khe ATP trong các lần co-fold - viết trước khi chạy, 2026-12-01

Mục (b) của giai đoạn E trong `01_revision_plan.md`. Lý do: điều kiện c1 của nhóm Q (và baseline probe-only c1, và phép co-fold ligand của AURKA) giả định rằng ADP thêm vào **nằm trong khe ATP** nên chặn khe đó. Giả định này chưa từng được kiểm. Các cột `f_adp` của `experiments/q/contacts/*_c1.tsv` được giữ lại từ đầu đúng cho việc này (`tools/frag_contacts.py`: "f_adp ... để kiểm"). Lúc viết file này **chưa tính một số liệu ADP nào** (chưa mở cột `f_adp`, chưa đọc cấu trúc co-fold của AURKA để lấy tiếp xúc của ADP).

Không chạy lại Boltz-2, không dùng GPU. Chỉ đọc bảng và cấu trúc đã có, chạy CPU trên server.

## K1. Khe ATP dùng để so

`atp_core` của từng protein trong `c0_inputs_2026-12-01_res3.tsv` (residue được ≥25% bản sao nucleotide trong pocket ATP chạm; A2 của `04_rules_pocket`). Với AURKA là 19 residue. Phạm vi: 44 protein của tập curate; báo thêm riêng 43 kinase của mẫu số endpoint.

## K2. Lần chạy probe (đơn vị = một protein × một fragment, điều kiện c1; 3 mẫu)

- **Dấu chân ADP** F = các residue có `f_adp` ≥ 2/3 (chạm ADP trong ít nhất 2 trong 3 mẫu).
- `share` = |F ∩ atp_core| / |F|. Lần chạy **không có dấu chân** nếu F rỗng.
- **ADP chiếm khe ATP** khi `share` ≥ **0,5**. Báo thêm ngưỡng 0,3 và 0,7 làm phép kiểm độ bền, cùng lúc; không chọn theo kết quả.
- `phủ` = |F ∩ atp_core| / |atp_core|.
- Báo: số lần chạy chiếm khe / tổng số lần chạy có bảng; số protein có chiếm khe ở ít nhất 2 trong 3 fragment; trung vị `share` và `phủ`; số lần chạy không có dấu chân.
- Fragment chạm ADP: từ `q_qc.tsv` (dòng MỚI NHẤT của mỗi khoá), số mẫu có khoảng cách nhỏ nhất fragment-ADP ≤ 4,0 Å trên tổng số mẫu của điều kiện c1.
- Tác dụng chặn: với mỗi cặp (protein, fragment), trung bình `f_fragment` trên các residue của `atp_core` ở c0 và ở c1; báo trung vị chênh (c1 trừ c0) và số cặp c1 thấp hơn c0.

## K3. Co-fold ligand của AURKA (7 ligand, điều kiện c1, 3 mẫu mỗi ligand)

Từ các file `*_c1_model_N.cif` còn trên server: dấu chân ADP của từng mẫu = residue protein có nguyên tử nặng trong 4,0 Å của ADP; `share` như K2 (không áp ngưỡng 2/3, vì một mẫu là một cấu trúc); chiếm khe khi `share` ≥ 0,5. Báo thêm khoảng cách nhỏ nhất ligand-ADP và số mẫu có ligand chạm ADP trong 4,0 Å.

## K4. Cách đọc, chốt trước

- Bài báo **ghi con số thật**, dù là bao nhiêu. Nếu ADP chiếm khe ATP ở dưới một nửa số lần chạy probe thì chữ "với ADP" trong bài phải được mô tả lại thành "ADP được thêm vào, nằm trong khe ATP ở X trên Y lần chạy", và kết quả probe-only c1 không được diễn giải như một phép chặn khe.
- Phép này không đổi bất kỳ kết quả nào đã có; nó chỉ nói điều kiện c1 có làm đúng việc đã định hay không.

## Việc KHÔNG làm

Không chạy lại Boltz-2; không sửa file trong `experiments/` hay `dataset_v2/`; không đổi ngưỡng sau khi thấy số; không dùng kết quả này để chọn lại model hay cách chấm.

## Tự kiểm của `d8_adp_check.py --selftest`

(1) Với mọi khoá trong `q_qc.tsv`, số residue có `f_fragment` > 0 và ≥ 0,5 tính từ bảng phải bằng `residues_touched_any` và `residues_touched_half`. (2) Với cả 42 mẫu co-fold của AURKA, số residue chạm ligand tính từ cấu trúc phải bằng cột `residues` và `in_pocket2` của `case_aurka/cofold/summary.tsv`.

# Kết quả (2026-12-01, sau khi chạy `d8_adp_check.py`; self-test qua: 563 khoá q_qc và 42 mẫu co-fold AURKA)

Số liệu: `results/d8_q_runs_2026-12-01.tsv`, `d8_aurka_samples_2026-12-01.tsv`, `d8_summary_2026-12-01.txt` (khớp server từng byte).

- **Lần chạy probe, 44 protein, 132 lần:** ADP chiếm khe ATP (share >= 0,5) ở **124/132** lần (123/129 ở 43 kinase của endpoint); 126 ở ngưỡng 0,3 và 108 ở ngưỡng 0,7; trung vị share 0,93, trung vị độ phủ khe ATP 0,74; 41/44 protein chiếm khe ở ít nhất 2 trong 3 fragment. Tám lần dưới 0,5 tập trung ở JAK2 (O60674), Q8NB16, Q9UK32, Q9HCP0.
- **Chặn không sạch:** fragment nằm trong 4 A của ADP ở **150/396** mẫu (74/132 lần chạy có ít nhất một mẫu như vậy); tiếp xúc của fragment với khe ATP thấp hơn khi có ADP ở 89/132 cặp, trung vị chênh -0,11.
- **AURKA co-fold, 21 mẫu c1:** ADP chiếm lõi khe ATP ở **19/21**; hai mẫu còn lại đều là tozasertib (ligand của khe ATP), ADP bị đẩy xa (18,8 và 21,1 A). Ligand chạm ADP trong 4 A ở 1/21 mẫu (tozasertib, 3,2 A). Mọi mẫu của năm ligand pocket 2 và của ibuprofen đều có ADP trong khe ATP.
- Theo K4: giả định của điều kiện c1 phần lớn đứng vững, nhưng là chiếm khe một phần chứ không phải chặn hoàn toàn.

**Sửa một lỗi của manuscript:** câu "một lần chạy với ADP thất bại ở JAK2 nên JAK2 chỉ có hai fragment" (lấy từ phụ lục cũ của `05_rules_predicted_pocket`) là sai; bảng giai đoạn C ghi c1 3/3 cho mọi protein và `d8` có đủ 132 lần chạy. Đã sửa trong `manuscript_tagged.md`.
