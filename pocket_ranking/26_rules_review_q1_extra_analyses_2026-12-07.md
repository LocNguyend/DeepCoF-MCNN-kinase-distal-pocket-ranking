# Quy tắc 26 (2026-12-07): các phép tính thêm theo review Q1 bằng Opus (M3, M5, M7, M9), viết trước khi chạy

Lộc, 2026-12-07: "sửa lại toàn bộ theo comment review", chọn chạy M5, M3, M7, M9/M10 trong hộp hỏi. Báo cáo review: `manuscript/review_q1/review_report.md`. Không sửa `tools/` cũ; thêm `tools/x6_pocket_per_kinase.py`, `tools/x7_residue_boot_domain.py` dùng lại hàm của x3, x4, s1_score_single_label.py, s1_external_single_label.py. Không đổi ô chính (mean-shift σ = 4 Å, τ = 0,3) và không chọn gì mới sau khi thấy kết quả. M10 (seed Boltz-2 thứ hai cho nhóm Q) tách ra ở file 27 vì cần GPU nặng.

## A. M5 — bốn thang residue ở split domain
- Huấn luyện thêm S1D-ESM2-MCNN-p0.3 (không nhóm Boltz-2, `s1_train_single_label.py one --net mcnn --groups "" --domain --seed S`), ba seed 2026–2028; công thức, siêu tham số, fold của S1D như `domain` mode đã dùng cho DeepCoF-MCNN và ESM2+Probe+MCNN. Kiểm: số dòng và protein như S1D-ESM2-MCNN+SGQ-p0.3.tsv.
- Chấm bằng đúng hàm của `s1_score_single_label.py` (macro AUPR theo cụm, theo protein, micro AUPR, AUROC; residue unknown bị loại) với cụm và fold của `s1_split_domain_2026-12-04.tsv`. Ba model: ESM2+MCNN, ESM2+Probe+MCNN, DeepCoF-MCNN. Mức ngẫu nhiên: trung bình 200 lần, seed 2026, trên cụm của split domain.
- Không dùng kết quả để đổi model chính; báo cáo cạnh split chuỗi.

## B. M3 — khoảng tin cậy một cách làm cho mọi phương pháp
- Bootstrap theo cụm (resample cụm có hoàn lại), 1000 lần, seed 2026; mỗi lần resample dùng cho mọi seed của một model, tính thang cho từng seed rồi lấy trung bình ba seed; khoảng là phân vị 2,5 và 97,5 của trung bình đó (seed lồng trong resample). Phương pháp một lần chạy (LBS-pLM, P2Rank, baseline thăm dò) dùng cùng resample. Khoảng của chênh lệch với ESM2+MCNN (residue) hoặc với DeepCoF-MCNN (pocket) tính trên cùng resample.
- Mức residue: bốn thang, split chuỗi (44 protein, 35 cụm) và 14 protein ngoài danh sách LBS-pLM; split domain theo A; các cung xáo trộn của Bảng 9. Mức pocket: Top-k (k = 1..10) và theo tầng T1–T3 trên 43 kinase, đơn vị resample là cụm của kinase, split chuỗi và split domain. Sáu kinase dài (6 kinase) không có khoảng: chỉ ghi một kinase là 0,167.
- Kiểm: bản numpy của AP và AUROC phải khớp `report_metrics.avg_precision/auroc` đến 1e-9 trên điểm gốc; bản dựng lại các giá trị trung bình ± SD đã công bố phải đúng đến 4 chữ số; tổng hit theo kinase phải dựng lại đúng dòng `MS s4 t0.3` của `x3_s1_main_cells_counts_2026-12-06.tsv` và `x4_dom_counts_2026-12-07.tsv`. Không đạt thì dừng và không ghi kết quả.

## C. M7 — số ứng viên
- Chạy lại mean-shift ô chính với KS = 1..10 để có hit theo kinase cho mọi k và số ứng viên theo kinase, mọi phương pháp (P2Rank, c0, c1, ESM2+Probe+MCNN, DeepCoF-MCNN), split chuỗi và split domain; ghi `x6_per_kinase_*.tsv`. Báo cáo: số ứng viên trung bình trong từng bảng Top-k, đường cong hit rate theo số ứng viên được đưa ra (k = 1..10, mỗi kinase tối đa k ứng viên) và hit rate của P2Rank khi chỉ giữ số ứng viên bằng số ứng viên trung bình của phương pháp so sánh. Không đặt tiêu chí chọn trước phương pháp "thắng".

## D. M9 — biến thể S+Q không G
- Huấn luyện ESM2+MCNN với nhóm S và Q (`--groups SQ`), năm fold, ba seed, cùng công thức; chấm bốn thang ở split chuỗi, so với DeepCoF-MCNN và ESM2+MCNN trên cùng resample. Không thay model chính: mô tả như biến thể thêm của bước tháo nhóm G, báo cáo khoảng và chênh lệch.

## E. Giới hạn ghi cùng kết quả
Các khoảng chỉ nói về lấy mẫu cụm/kinase của 44 protein và 43 kinase đã thấy, không sửa việc σ và τ đặt trên chính các kinase này; ba seed không đủ lập khoảng riêng nên seed được lồng trong resample. Các kết luận đã công bố chỉ đổi khi số mới đổi chúng, và đổi thì ghi.

## F. Ghi chép
Script: `tools/x6_pocket_per_kinase.py` (`--selftest`, `run`), `tools/x7_residue_boot_domain.py` (`--selftest`, `train-dom`, `train-sq`, `run`). Kết quả: `results_meanshift/x6_*`, `results_s1/x7_*`; đầy đủ trên server `pocket_ranking_out/x6/`, `pocket_ranking_out/x7/`. Kết quả nối vào cuối file này.

## G. Kết quả (2026-12-07, sau khi chạy; không đổi gì so với quy tắc ở trên)
- Kiểm đạt: x6 dựng lại đủ 15 dòng EXPECT; x7 khớp report_metrics; x8 selftest đạt. Kết quả chọn lọc: `results_s1/x7_residue_selected_2026-12-07.tsv`, `results_meanshift/x8_pocket_selected_2026-12-07.tsv`; bảng đầy đủ trên server `pocket_ranking_out/x6/`, `x7/`.
- M3: mọi phương pháp dùng một bootstrap theo cụm (1000 lần, seed 2026). Khoảng Top-3 P2Rank 0,081–0,313, c0 0,086–0,357, c1 0,135–0,400, DeepCoF-MCNN 0,198–0,429; DeepCoF − P2Rank 0,116 (−0,027 đến 0,250). Residue: DeepCoF − ESM2+MCNN 0,058 (0,036–0,083); DeepCoF − ESM2+Probe+MCNN −0,022 → khoảng chứa 0.
- M5: split domain, macro AUPR theo cụm: ESM2+MCNN 0,1092, ESM2+Probe+MCNN 0,1481, DeepCoF-MCNN 0,1426; DeepCoF − ESM2+MCNN 0,033 (0,014–0,058); DeepCoF − Probe −0,006 (−0,025 đến 0,010). Ngẫu nhiên 0,0692.
- M9: ESM2+S+Q+MCNN 0,1520 ± 0,0093; hơn DeepCoF 0,0065 (−0,0009 đến 0,0144), hơn ESM2+MCNN 0,0646 (0,041–0,089). Xáo S: −0,0173 (−0,036 đến 0,002, chứa 0); xáo Q −0,0273 (−0,049 đến −0,010).
- M7: ứng viên trung bình P2Rank 9,98, DeepCoF 5,36, Q 5,02, c0 1,67, c1 2,42; P2Rank ở Top-5 đưa ra 4,86 ứng viên (0,256) so với DeepCoF 4,64 (0,395); Top-10 P2Rank 8,09 (0,372) so với 5,36 (0,403).
- M10 (seed Boltz-2 thứ hai cho nhóm Q) không chạy: bản thảo ghi giới hạn ở mục 2.4 và 4.7.
- Lưu ý: AUROC trung bình ESM2+MCNN ở split chuỗi và split domain đều 0,6215 (SD khác nhau 0,0425 và 0,0220); trùng 4 chữ số, chưa kiểm từng seed.
- Kiểm AUROC ESM2+MCNN theo seed (tools/x9_auroc_check.py): split chuỗi 0,6462, 0,6458, 0,5725 (trung bình 0,62151); split domain 0,6462, 0,6042, 0,6141 (trung bình 0,62151). Hai file điểm khác nhau từng seed; hai trung bình trùng 4 chữ số là ngẫu nhiên, không phải lỗi dùng nhầm file.
- Kiểm tài liệu tham khảo (Crossref, OpenAlex, arXiv): 34 trong 35 mục của danh sách (DOI hoặc arXiv; trừ [30] scikit-learn không có DOI) đều trả về đúng tên bài, tác giả đầu và năm, kể cả [9] (Nature Struct. Mol. Biol. 2026, tên bài đúng như trong danh sách); [4,5,7,8,9,10,13] đối chiếu với abstract, các câu mô tả ở 1.1–1.2 khớp.
