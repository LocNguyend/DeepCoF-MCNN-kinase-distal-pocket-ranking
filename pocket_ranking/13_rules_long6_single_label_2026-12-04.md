# Quy tắc: tập test độc lập sáu protein dài, chấm bằng model nhãn đơn (viết 2026-12-04, TRƯỚC khi chạy bất kỳ model nào trên sáu protein này bằng nhãn đơn)

File này là file mới. Không sửa `11_rules_independent_test_long_2026-12-02.md`, `results_long6/` và `12_rules_single_label_2026-12-04.md`.

## 1. Vì sao viết lại

Điểm trong `results_long6/long6_eval/` do trainer `e0_train_typeIV_h6.py` tạo ra (nhãn cũ, 58 protein, đọc `experiments/pred/`), nên không phải điểm của hai model của bài hiện tại (nhãn đơn, 44 protein, mặt nạ unknown). Bài hiện tại chỉ dùng model nhãn đơn, nên tập này phải chấm lại bằng chính các model đó. Kết quả cũ không đưa vào bài.

## 2. Giữ nguyên từ 11_rules

- T1–T3: sáu protein EGFR (P00533), ALK (Q9UM73), IGF1R (P08069), GAK (O14976), BMP2K (Q9NSY1), CDC42BPB (Q9Y5S2); bốn protein còn lại không dùng, kèm lý do.
- C1–C5: cửa sổ 560 residue như bảng ở 11_rules mục 3, đặc trưng ESM-2, Boltz-2 apo, G, Q đã dựng (không phụ thuộc nhãn).
- L1–L3, A4: pocket tham chiếu dựng từ bản sao ligand, mẫu số 9 pocket trên 6 kinase (T1 4, T2 2, T3 3); `long6_eval.py` kiểm bằng assert. Pocket tham chiếu, P2Rank và probe-only không phụ thuộc huấn luyện nên dùng lại nguyên từ `long6_eval/` (sao sang `long6_eval_s1/`).
- E1–E4: Top-1, 3, 5, 10 theo pocket, Jaccard ≥ 0,25; density peaks 8 Å là cách gom chính của tập này, single linkage 8 Å báo cạnh đó; từng kinase và từng seed; mean ± SD qua ba seed; không kiểm định, không khoảng bootstrap, không tuyên bố thắng thua giữa hai model.

## 3. Thay đổi

- M1′. Hai model: DeepCoF-MCNN (SGQ) và ESM2+Probe+MCNN (Q), huấn luyện bằng `s1_train_single_label.py` (nhãn đơn, 44 protein, unknown bị che), cấu hình và ba seed 2026, 2027, 2028 như bài. Không có checkpoint nên huấn luyện chạy lại từ đầu bằng `s1_train_single_label_h6.py` (sinh từ file trên bởi `s1_long6_make_trainer.py`, chỉ thêm `--extra-all-folds`), ghi arm có hậu tố `-long6` để không ghi đè file điểm của bài.
- M2′. Điểm của mỗi chuỗi cắt là trung bình sigmoid của năm model fold (như 11_rules M2); không so thẳng số với bảng chính vì bảng chính là điểm out-of-fold.
- M4′. Hai control: (a) file out-of-fold của arm chạy lại `-long6` phải trùng file đã lưu của cùng seed (sai lệch lớn nhất ghi vào file kết quả); (b) `O14965_WT` chạy lại qua toàn chuỗi ở fold 2 so với điểm out-of-fold đã lưu của AURKA. Lệch quá 1e-4 thì báo ngay, không giấu.
- Mức độc lập (viết trước khi chạy, đã kiểm 2026-12-04 trên `dataset_v2/mmseqs_hits_fullrule_117.tsv`): sáu accession không có trong 44 protein huấn luyện và không có liên kết nào (identity ≥ 0,30, coverage ≥ 0,8 trên cả hai chuỗi) với protein nào trong 44; Q9Y5S2 chỉ liên kết với O54874 của chuột, không thuộc tập. Với mọi model fold, sáu protein không có mặt trong train, validation hay test của fold nào.

## 4. Dự đoán ghi trước

Giữ P-a, P-b, P-c của 11_rules mục 7. Thêm: kết quả của model nhãn đơn sẽ khác kết quả cũ ở số pocket khớp mỗi lượt (vài pocket); không dự đoán hướng. Nếu dự đoán sai, ghi nguyên văn trong bài.

## 5. Tiêu chí chấp nhận

- 6 kinase, 9 pocket (T1 4, T2 2, T3 3), nếu không thì dừng.
- Hai control M4′ như mục 3.
- Mỗi chuỗi cắt có đủ 560 điểm cho mỗi arm.
- Không đọc kết quả pocket trước khi file này đã ghi ngày.
