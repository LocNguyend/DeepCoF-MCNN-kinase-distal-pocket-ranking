# Quy tắc nhãn duy nhất (dương/âm) — bản nháp để duyệt, 2026-12-04, trước khi chạy

Trạng thái: **NHÁP, chưa duyệt, chưa chạy gì.** File này viết trước khi huấn luyện lại và trước khi xem bất kỳ con số nào của nhãn mới. Quyết định của Lộc (2026-12-04): bài chỉ còn **một** cách dựng nhãn, nhãn nhị phân cũ (58 protein, mọi phối tử Allosteric kể cả ion và chất phụ gia) bỏ hẳn, nhãn mới chỉ có dương hoặc âm, và ba loại unknown (A, B, C) bỏ khỏi dữ liệu. Đường dẫn tính từ gốc `boltz_direction/`.

Không sửa `02_rules_label_2026-12-01.md`, `results/`, `results_long6/`, `11_rules_independent_test_long_2026-12-02.md`, `README.md`. File này là file mới.

## L1. Nhãn

Dùng lại **nguyên văn** R1, R2, R3, R4, R5 và R9 của `02_rules_label_2026-12-01.md` (ligand drug-like 10–50 nguyên tử nặng, 4,0 Å, độ phân giải 3,0 Å, đọc độ phủ từ toàn bộ entry PDB của 44 accession, Type 3 và ligand trong khe ATP vẫn là âm). Không định nghĩa lại gì, để số của nhãn mới tái dựng được từ `results/a1_label_states_2026-12-01_pdbfull_res3.tsv` và `results/a5_label_compact_2026-12-01.tsv`.

- **dương (1)**: residue chạm ligand Allosteric giống thuốc (R2).
- **âm (0)**: residue có tọa độ trong ít nhất một cấu trúc dùng được và chưa bao giờ chạm ligand Allosteric nào (R5).
- **không thuộc dữ liệu**: unknown-A (chỉ chạm ligand không giống thuốc), unknown-B (không có tọa độ trong cấu trúc dùng được), unknown-C (chạm phân tử giống thuốc không có nhãn Kincore, ngoài khe ATP). Ba loại này không là dương, không là âm.

Tập protein: 44 protein có ít nhất một residue dương (R7). 14 protein còn lại của 58 rời khỏi bài.

Con số kỳ vọng, chỉ để assert, không để viết vào bài trước khi chạy: 984 dương, 17.699 âm, 18.683 residue, 44 protein, 35 cụm (Table 1B hiện tại). Script phải báo con số thật và dừng nếu lệch.

## L2. Cách bỏ residue unknown

Residue unknown **vẫn nằm trong chuỗi đầu vào**: embedding ESM-2, đặc trưng Boltz-2 và cửa sổ tích chập đọc cả chuỗi như cũ, nên không đổi đặc trưng và không phải chạy lại Boltz-2 hay ESM-2. Chúng chỉ bị **che khỏi**:

1. hàm mất mát khi huấn luyện (mask nhân vào BCE, mẫu số là số residue được giữ);
2. `pos_weight` (đếm âm và dương trên residue được giữ của phần train);
3. AUPR của validation dùng cho early stopping;
4. mọi thước đo của test, gồm AUPR/AUROC mức residue, mức pocket (đã bỏ unknown khỏi chồng lấp) và các đường cong.

Mặt nạ lấy từ cột `keep` của `results/a5_label_compact_2026-12-01.tsv` (khoảng residue được giữ theo số UniProt, đánh số từ 1).

## L3. Chia fold

Giữ **cụm và gán fold của `dataset_v2/c4_split_k5_human58.tsv`**, chỉ bỏ 14 protein không có dương. Không dựng lại cụm, không đổi ngưỡng MMseqs2. Lý do: bài đã công bố cách đóng gói này, và đổi cụm cùng lúc đổi nhãn thì không tách được hai tác động. Hệ quả cần ghi trước: sau khi bỏ 14 protein, các fold lệch đi (fold 0 từng gồm cụm 9 protein, nay còn bao nhiêu thì script báo), và phần validation chọn lại theo quy tắc cũ của Table 2 trên 44 protein. **Lộc chốt 2026-12-04: giữ quy tắc chọn validation cũ** (bin có số protein và số dương lệch ít nhất khỏi 20% của bốn fold còn lại, tổng hai độ lệch tương đối), áp lên 44 protein.

## L4. Huấn luyện lại

Mô hình, siêu tham số và seed giữ nguyên công thức đã công bố (AdamW, lr 1e-3, weight decay 1e-2, batch 8 protein, tối đa 100 epoch, patience 10, dropout 0,3, cửa sổ 4/8/16, ba seed 2026–2028). Chỉ thay: danh sách protein (44), nhãn (L1), mặt nạ (L2). Các mô hình phải chạy lại gồm sáu mô hình của Table 8 (ESM2+MLP, ESM2+MCNN, ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN, ESM2+Probe+MCNN, DeepCoF-MCNN), mỗi mô hình ba seed. Các baseline chỉ dùng probe của Table 7 và các bản chạy trên cụm domain cũng phải chạy lại nếu bài còn giữ chúng. LBS-pLM và P2Rank là mô hình công bố, không huấn luyện lại, chỉ chấm lại trên cùng residue.

Việc huấn luyện chỉ động đến đầu (head) trên đặc trưng đã lưu, không chạy Boltz-2, nhưng vẫn cần GPU hoặc đủ thời gian CPU. **Không chạy trên server GPU khi phiên kia còn chạy Boltz-2.** Trainer hiện tại (`tools/e0_train_typeIV_h6.py`, sinh từ `long6_make_trainer.py`, đừng sửa tay) cần thêm tham số mặt nạ và đọc nhãn từ file mới; việc đó làm trong script mới có `--selftest`, không sửa file sinh.

Self-test bắt buộc trước khi chạy thật: (i) residue unknown đổi nhãn bất kỳ thì loss, `pos_weight` và AUPR validation không đổi; (ii) tái dựng được 984/17.699/18.683 từ file nhãn; (iii) hoán vị nhãn trong residue được giữ thì AUPR về mức ngẫu nhiên (đối chứng `--label-perm` như cũ).

## L5. Tiêu chí chấp nhận, ghi trước

- Số residue dương, âm, protein, cụm đúng L1, nếu không thì dừng và báo.
- Đối chứng label-permuted về mức ngẫu nhiên (AUPR gần tỉ lệ dương 5,27%).
- Mức ngẫu nhiên của mọi thước đo tính lại từ nhãn mới, không dùng lại số của nhãn nhị phân.
- Không đọc kết quả test trước khi quy tắc này được duyệt và đóng dấu ngày.

## L6. Phần bài sẽ đổi khi có kết quả

Tất cả số liệu hiện có của mô hình được huấn luyện bằng nhãn nhị phân trở nên không còn đúng: Table 1 (bỏ phần nhị phân, giữ một nhãn), Table 2 (fold trên 44 protein), Table 3 đến 9, Table 10 đến 15, các Table S16 đến S20, Hình 1, bảng pocket (điểm số của mô hình đổi), phần AURKA (điểm số của AURKA đổi, danh sách mutant giữ nguyên), Abstract, Discussion 4.2 đến 4.7, Conclusion và các claim kèm. §2.1–2.2 viết lại thành **một** nhãn: không còn câu "two labels", không còn "binary label", không còn đoạn 14 protein và 58 protein.

Chưa sửa bài. Bài giữ nguyên số cũ cho đến khi có kết quả mới, để tránh một bài vừa nói nhãn mới vừa mang số của nhãn cũ.

## Đã chốt thêm

Lộc chốt 2026-12-04: bỏ hẳn mọi bảng và số của nhãn nhị phân cũ, kể cả trong phần bổ sung, không giữ làm kiểm tra độ nhạy.

## Việc chờ Lộc quyết

1. Khi nào chạy huấn luyện (chờ phiên Boltz-2 xong), và ai chạy.

## Đã chạy, 2026-12-04

Lộc yêu cầu viết code và chạy trên server (GPU không có tiến trình nào khác lúc chạy: 201 MiB trên 16 GiB, 0%). Script: `tools/s1_train_single_label.py` (có `--selftest`, qua cả ở máy local và trên server; nạp Head và MCNN từ `e0_train_typeIV_h.py` đặt cạnh). Dữ liệu: `s1_data/s1_labels_single_2026-12-04.tsv`, `s1_split_single_2026-12-04.tsv` và bản tóm tắt fold, dựng bằng `build` từ `results/a5_label_compact_2026-12-01.tsv` (assert 44 protein, 984 dương, 17.699 âm, 18.683 residue, cụm và fold ngoài trùng file split 58 protein). Trên server: `C:/jupyter/Luck/ATPbinding-botlz/boltz_e0/`, dự đoán ở `experiments/pred_single/`, log ở `experiments/logs_single/` và `tools/s1_all.log`. 19 lượt: sáu mô hình × seed 2026–2028 và một đối chứng hoán vị nhãn (DeepCoF-MCNN, seed 2026). Chưa chấm điểm test, chưa viết vào bài.

Một fold test rất nhỏ: fold 1 chỉ có 4 protein và 31 dương (Table 2 cũ: 7 protein và 193 dương), nên số đo trên fold này sẽ rất nhiễu.

## Điểm test của 19 lượt, 2026-12-04

Script `tools/s1_score_single_label.py` (có `--selftest`, qua local và server), dùng lại `avg_precision`, `auroc`, `load_pred` của `tools/report_metrics.py`, chỉ chấm residue được giữ. Kết quả ghi ở server `experiments/s1_test_scores_2026-12-04.md`. 44 protein, 18.683 residue, 984 dương (5,27%); trung bình ± độ lệch chuẩn mẫu qua ba seed.

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | micro AUPR without fold 0 | AUROC |
|---|---|---|---|---|---|
| ESM2+MLP | 0.0869 ± 0.0045 | 0.1104 ± 0.0043 | 0.0874 ± 0.0049 | 0.0517 ± 0.0007 | 0.6627 ± 0.0124 |
| ESM2+MCNN | 0.0874 ± 0.0043 | 0.1105 ± 0.0060 | 0.0790 ± 0.0113 | 0.0503 ± 0.0023 | 0.6215 ± 0.0425 |
| ESM2+Pairformer+MCNN | 0.1266 ± 0.0100 | 0.1458 ± 0.0087 | 0.1157 ± 0.0180 | 0.0768 ± 0.0090 | 0.7151 ± 0.0431 |
| ESM2+Geometry+MCNN | 0.0932 ± 0.0024 | 0.1140 ± 0.0027 | 0.0819 ± 0.0059 | 0.0532 ± 0.0028 | 0.6542 ± 0.0180 |
| ESM2+Probe+MCNN | 0.1239 ± 0.0082 | 0.1488 ± 0.0102 | 0.0853 ± 0.0150 | 0.0664 ± 0.0128 | 0.5663 ± 0.0565 |
| DeepCoF-MCNN | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |
| DeepCoF-MCNN, nhãn hoán vị (seed 2026) | 0.0599 | 0.0805 | 0.0523 | 0.0325 | 0.5294 |
| ngẫu nhiên (trung bình 200 lần) | 0.0559 | 0.0766 | 0.0532 | 0.0339 | 0.4998 |

Mức ngẫu nhiên trùng đến chữ số cuối với Table 8 hiện tại (0.0559, 0.0766, 0.0532, 0.0339, 0.4998), vì cùng nhãn và cùng residue được giữ. Đối chứng hoán vị nhãn ở mức ngẫu nhiên (L5 đạt).

## Bảng pocket trên các dự đoán mới, 2026-12-04

Script `tools/s1_pocket_single_label.py` (có `--selftest`, chạy trên server cạnh `c1_pocket_ranking.py`, mẫu của `d5_pocket_on_split.py`): import c1, chỉ đổi tên arm (tiền tố `S1-`), thư mục điểm (`experiments/pred_single`) và thư mục ra (`pocket_ranking_out/s1_single/`). Self-test dựng lại **giống từng byte** `c1_main_table_2026-12-01_res3.md` từ các file điểm đã công bố, nên đường chạy không đổi. Quy tắc pocket không đổi, mẫu số 43 kinase và 114 reference pocket (T1 58, T2 23, T3 33). Kết quả: `pocket_ranking_out/s1_single/c1_main_table_2026-12-01_res3.md` trên server.

Top-3 hit rate theo từng seed (2026, 2027, 2028), cũ là điểm của mô hình train bằng nhãn nhị phân:

| | cũ (nhãn nhị phân) | mới (nhãn duy nhất) |
|---|---|---|
| ESM2+Probe+MCNN | 0.093, 0.140, 0.070 (trung bình 0.101) | 0.070, 0.116, 0.023 (trung bình 0.070) |
| DeepCoF-MCNN | 0.093, 0.093, 0.070 (trung bình 0.085) | 0.070, 0.093, 0.070 (trung bình 0.078) |
| P2Rank, probe-only c1 (không train) | 0.209, 0.163 | 0.209, 0.163 (không đổi) |

Top-3 giống Top-10 ở cả hai mô hình (mỗi kinase chỉ có khoảng 1,1–1,3 ứng viên). Độ phủ Top-3: ESM2+Probe+MCNN 3, 5, 1 trên 114 reference pocket, DeepCoF-MCNN 3, 4, 3. T3 (xa khe ATP, 14 kinase): cả hai mô hình 0 ở mọi seed. ATP pocket chỉ được tìm lại ở 5, 4, 3 kinase (Probe) và 2, 0, 0 kinase (DeepCoF) trong 43. Bảng đầy đủ (phân tầng, độ phủ, độ bền với hạt giống và ngưỡng Jaccard) ở file trên.

## Density peaks trên các dự đoán mới, 2026-12-04

Script `tools/s1_density_single_label.py` (có `--selftest`, chạy trên server, nạp c1 rồi gọi `e2_density_peaks.main()`; chỉ đổi tên arm `S1-`, thư mục điểm và thư mục ra). Self-test dựng lại **giống từng byte** `e2_density_peaks_2026-12-01_res3.md` từ các file điểm đã công bố. Kết quả: `pocket_ranking_out/s1_single/e2_density_peaks_2026-12-01_res3.md` trên server. Quy tắc không đổi (hạt giống 60, ngưỡng 8 Å, Jaccard 0,25, 43 kinase, 114 reference pocket).

Top-3 hit rate với density peaks theo từng seed (2026, 2027, 2028), mới so với cũ (điểm của mô hình train bằng nhãn nhị phân):

| | cũ | mới |
|---|---|---|
| ESM2+Probe+MCNN | 0.186, 0.233, 0.326 (TB 0.248) | 0.256, 0.256, 0.163 (TB 0.225 ± 0.054) |
| DeepCoF-MCNN | 0.186, 0.256, 0.256 (TB 0.233) | 0.302, 0.302, 0.302 (TB 0.302 ± 0.000) |
| Probe-only c1 (không train) | 0.256 | 0.256 (không đổi) |

Mới, trung bình ba seed: Top-1 0.109 (Probe) và 0.178 (DeepCoF); Top-5 0.271 và 0.380. Độ phủ Top-3: Probe 13, 11, 7 và DeepCoF 13, 16, 14 trên 114 reference pocket; số ứng viên mỗi kinase khoảng 3,6–4,5. Tầng T3: DeepCoF 0,214 ở seed 2026 và 0 ở hai seed còn lại, Probe 0,143, 0, 0 (Top-3). Tầng T1 Top-3: DeepCoF 0,258, 0,355, 0,355; Probe 0,226, 0,258, 0,194.

## Chạy lại toàn bộ trên nhãn mới, 2026-12-04 (theo lời Lộc: "chạy lại toàn bộ trên nhãn mới đi đã")

Các script mới, đều có `--selftest` đã chạy qua trên server: `tools/s1_train_single_label.py` mở rộng (cửa sổ, độ rộng, xáo trộn nhóm Boltz-2, split theo domain, chuỗi extra; selftest thêm kiểm tên 94 arm khác nhau, tham số khác khi đổi cửa sổ/độ rộng, chuỗi extra là bản sao thì có điểm bằng protein đó ở phần test, `build-domain` với cụm của split chuỗi dựng lại đúng file split chuỗi), `tools/s1_sets_single_label.py` (bảng chọn cửa sổ/độ rộng theo validation và bảng xáo trộn), `tools/s1_external_single_label.py` (P2Rank, LBS-pLM, tập con ngoài danh sách LBS-pLM), `tools/s1_case_single_label.py` (AURKA), `pocket_ranking/tools/s1_curves_single_label.py` (đường ROC/PR), `pocket_ranking/tools/s1_checks_single_label.py` (d6, d7, d9, d10, d11). Mỗi script gốc của pocket được nạp nguyên, chỉ đổi thư mục điểm (`experiments/pred_single`), tên arm (`S1-` split theo chuỗi, `S1D-` split theo domain thay cho `""`, `gpuref-`, `clean-`) và thư mục ra (`pocket_ranking_out/s1_single/`); selftest của wrapper chạy lại d6, d7, d9, d10, d11 gốc ở cấu hình cũ và phải dựng lại đúng file đã công bố (đạt), và `s1_curves` dựng lại giống từng byte JSON đã công bố (đạt).

Không chạy lại `e1_link6_unknown.py`: bản công bố của nó là bản chạy trước khi c1 thi hành P6 (d10 thay phần 6 Å), selftest ở cấu hình cũ không dựng lại được file đó, và bài không dùng nó. Không chạy lại `d8_adp_check.py`: nó đọc tiếp xúc ADP trong các lần co-fold và cấu trúc AURKA, không dùng nhãn hay điểm của mô hình train. Không chạy lại `d2_leak_sensitivity` và các bước dựng tham chiếu: không dùng điểm của mô hình train.

Split theo domain trên 44 protein: cụm domain và fold ngoài lấy từ `d3_split_k5_clean_2026-12-01.tsv` (35 cụm trên 44 protein, 30 trong 44 protein đổi fold ngoài so với split chuỗi), validation chọn lại bằng quy tắc pack trên 44 protein và nhãn mới. File `s1_data/s1_split_domain_2026-12-04.tsv` (2137 B, FNV d64a1306, giống nhau local và server). Test mỗi fold: 5/8/10/9/12 protein, 180/232/99/227/246 dương. Mô hình huấn luyện lại giống `d4_retrain_clean.ARMS`: DeepCoF-MCNN và ESM2+Probe+MCNN, ba seed.

### Kết quả đã có

AURKA (O14965), nhãn mới: 403 residue, 54 dương, 204 âm, 145 unknown; cả 14 residue của túi 2 là dương; fold 2 là fold test; khe ATP 56 residue đều được giữ. Chuỗi xếp hạng chỉ gồm 258 residue được giữ; mức ngẫu nhiên k × 14 / 258. Ba lượt chạy case (DeepCoF-MCNN, `--extra-dir case_aurka`, bỏ hai dạng thiếu đặc trưng G) cho điểm out-of-fold giống từng byte với lượt chính cùng seed (kiểm 1), và lần chạy lại wild type qua cả chuỗi cho chênh lệch 0 (kiểm 2). Số residue túi 2 trong top-k (k = 10, 15, 20, 30, 50, trên 14): seed 2026: 4, 6, 7, 7, 7; seed 2027: 4, 5, 6, 6, 7; seed 2028: 6, 6, 6, 6, 8; AP 0,341 / 0,358 / 0,355 (ngẫu nhiên 0,054); AUROC túi 2 so với khe ATP 0,539 / 0,624 / 0,557 (11 so với 53). Phần C (Jaccard của dạng đột biến với wild type so với giữa các seed): đạt ở cả 5 giá trị k ở cả ba seed tham chiếu, trung vị đột biến 0,60–0,91 so với 0,38–0,59 giữa seed. Số dương nằm trong top-k: 10, 13–15, 15–18, 19–24, 27–29 ở k = 10, 15, 20, 30, 50, nên mức điều kiện (k × 14 / 54) 2,59 / 3,89 / 5,19 / 7,78 / 12,96 và mức quan sát có điều kiện 2,59–7,52. So sánh sáu mô hình (số trúng túi 2 ở k = 10, 20, ba seed): ESM2+MLP 1/0/0, 1/0/1; ESM2+MCNN 0/1/0, 0/1/0; +Pairformer 2/0/1, 4/1/3; +Geometry 0/1/0, 0/1/0; +Probe 4/4/2, 4/8/3; DeepCoF-MCNN 4/4/6, 7/6/6; LBS-pLM và P2Rank 0 ở mọi k. File: `case_aurka/s1_case_report.txt`, `s1_m5_null_report.txt`, `s1_model_compare.txt` trên server.

Mô hình công bố trên 44 protein (`experiments/results/s1_external_2026-12-04.md`, macro cụm / macro protein / micro AUPR / AUROC): LBS-pLM 0,0708 / 0,1002 / 0,0782 / 0,6403; P2Rank 0,0781 / 0,1144 / 0,0691 / 0,5867; DeepCoF-MCNN 0,1455 / 0,1717 / 0,1310 / 0,6776; ngẫu nhiên 0,0559 / 0,0766 / 0,0532 / 0,4998. Tập con không có mã UniProt trong ba danh sách của LBS-pLM: 14 protein (30 trong 44 có trong danh sách: filtered train 10, filtered validation 5, unfiltered train 30), 12 cụm, 5521 residue, 292 dương; DeepCoF-MCNN 0,2051 / 0,2116 / 0,1767 / 0,7505; ESM2+Pairformer+MCNN 0,1923 / 0,1970 / 0,1540 / 0,7475; LBS-pLM 0,0833 / 0,1027 / 0,0836 / 0,6564; P2Rank 0,0917 / 0,1239 / 0,0780 / 0,6229; ngẫu nhiên 0,0686 / 0,0779 / 0,0542 / 0,4999.

Đường ROC/PR: `pocket_ranking_out/s1_single/s1_curves_single_label.json` (1628 B): AUROC trung bình DeepCoF-MCNN 0,6776, ESM2+Probe+MCNN 0,5663, LBS-pLM 0,6403, P2Rank 0,5867; AP micro 0,1310 / 0,0853 / 0,0782 / 0,0691.

Xáo trộn nhóm Boltz-2 và đối chứng kích thước (`experiments/results/s1_shuf_2026-12-04.md`, trung bình ± độ lệch chuẩn mẫu, ba seed; macro cụm / micro AUPR / AUROC): DeepCoF-MCNN 0,1455 ± 0,0083 / 0,1310 ± 0,0199 / 0,6776 ± 0,0415; xáo S 0,1282 / 0,1015 / 0,6015; xáo G 0,1451 / 0,1148 / 0,6111; xáo Q 0,1182 / 0,1072 / 0,6826; xáo cả ba 0,0866 / 0,0692 / 0,5711; ESM2+MCNN 0,0874 / 0,0790 / 0,6215; ESM2+MCNN năm cửa sổ (đối chứng kích thước, 249.729 tham số) 0,0879 / 0,0837 / 0,6573. Tham số: 250.307 (DeepCoF-MCNN và các lượt xáo), 124.289 (ESM2+MCNN).

Các phép kiểm pocket đã khai báo, chạy lại trên điểm nhãn mới (`pocket_ranking_out/s1_single/{d6,d7,d9_*,d10,d11}`, log `tools/s1_checks_run.log`; 43 kinase, 114 reference pocket; trung bình ba seed; ba cột cuối là split theo chuỗi `seq` và theo domain `dom`). Top-3 hit rate (trung bình ba seed) của ESM2+Probe+MCNN / DeepCoF-MCNN, theo từng biến thể của d7 (P2Rank, probe-only c0 và c1 không đổi theo split):
- V0 (hạt giống 60, Jaccard 0,25, max; chính): seq 0,070 / 0,078; dom 0,155 / 0,093. P2Rank 0,209; c0 0,116; c1 0,163.
- V1 (hạt giống 40): seq 0,093 / 0,147; dom 0,186 / 0,101. V2 (hạt giống 100): seq 0,062 / 0,054; dom 0,140 / 0,085.
- V3 (Jaccard 0,1): seq 0,194 / 0,256; dom 0,248 / 0,194; P2Rank 0,326; c1 0,233. V4 (Jaccard 0,5): hầu như 0 ở mọi hàng (P2Rank 0,070, c1 0,093, DeepCoF seq 0,023, dom 0,008).
- V5 (trung bình tần suất tiếp xúc thay vì max, chỉ probe-only): c0 0,116, c1 0,209.
- V6 (d10, liên kết 6 Å thay 8 Å): seq 0,116 / 0,116; dom 0,217 / 0,124; P2Rank 0,209; c0 0,163; c1 0,186.
- H0 (d11, density peaks, split theo chuỗi và theo domain): seq 0,225 ± 0,054 / 0,302 ± 0,000; dom 0,256 ± 0,023 / 0,264 ± 0,036; T3 Top-3 DeepCoF-MCNN 0,095 (seq) và 0,119 (dom), Probe 0,048 và 0,071.
Trên bảng chính (peeling, Top-3) split theo domain cho 0,155 / 0,093 và split theo chuỗi 0,070 / 0,078, nghĩa là split theo domain không làm hai mô hình tệ hơn (khác hướng với chỗ đã viết trong bài); T3 Top-3 ở split chuỗi là 0 cho cả hai mô hình, ở domain 0,048 / 0,024. d6 (cách đo khác, sau khi thấy kết quả): với K3 (bóc dần 8 Å) và M2 (tâm–tâm ≤ 8 Å) Top-3 của DeepCoF-MCNN đạt 0,465 (seq) và 0,395 (dom), mức ngẫu nhiên 0,198, P2Rank 0,326, c1 0,442; với tâm–tâm ≤ 4 Å là 0,140 / 0,155 so với ngẫu nhiên 0,030 và P2Rank 0,116. d9 (giữ residue unknown A hoặc C trong ứng viên và khớp): số pocket ứng viên chứa residue A hoặc C: P2Rank 32 trong 431, probe-only c0 4 trong 31, c1 8 trong 64, ESM2+Probe+MCNN seed 2026 6 trong 56, DeepCoF-MCNN 4 trong 50.

Lưới cửa sổ và độ rộng MCNN (`experiments/results/s1_family_2026-12-04.md`, 19 cấu hình × 3 seed, DeepCoF-MCNN, nhãn mới). Quy tắc chọn cũ (chỉ validation; chọn cấu hình cao nhất nếu hơn mặc định quá độ lệch chuẩn của mặc định qua ba seed): mặc định (4,8,16; 1280) validation 0,1161, độ lệch chuẩn 0,0043; cao nhất (4,8; 1280) 0,1224, hơn 0,0062; 1 trong 19 cấu hình vượt. Độ rộng 1280 (0,1153–0,1224) cao hơn rõ độ rộng 64, 128, 256 (0,0812–0,0976) ở mọi bộ cửa sổ. Test của (4,8; 1280): macro cụm 0,1355 ± 0,0017, micro 0,1289, AUROC 0,6546, thấp hơn mặc định 0,1455 / 0,1310 / 0,6776. **Lộc chốt 2026-12-04: giữ 4,8,16 làm mô hình chính** (L4 đã chốt cửa sổ này trước khi chạy), bài báo nguyên văn kết quả quy tắc và nói rõ mô hình chính không đổi. Sáu mô hình ở mặc định: validation 0,0658 / 0,0643 / 0,0949 / 0,0918 / 0,0670 / 0,1161 cho MLP, MCNN, Probe, Pairformer, Geometry, DeepCoF-MCNN.
