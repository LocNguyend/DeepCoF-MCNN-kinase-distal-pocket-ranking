# Quy tắc ghi trước: hai cách đọc nhãn unknown (K1, K2) cho phần xếp hạng pocket, 2026-12-05

Viết trước khi chạy và trước khi xem bất kỳ con số hit rate nào của K1/K2. Đây là phân tích độ nhạy, không đổi bài: không sửa `manuscript/`, `results/`, `dataset_v2/`, file `pred` hay file quy tắc cũ. Đầu ra ở `pocket_ranking/results_label_scenarios/`, script mới `pocket_ranking/tools/k12_label_scenarios.py` (có `--selftest`). Chỉ làm bước 1 (đánh giá lại bằng điểm đã có); bước 2 (huấn luyện lại) chưa chạy, chờ Lộc.

## S1. Định nghĩa

Nhãn năm trạng thái giữ nguyên (`results/a1_label_states_2026-12-01_pdbfull_res3.tsv`, 44 protein: A 221, B 6.555, C 214 residue). Chỉ đổi cách đọc:

| | unknown-A | unknown-B | unknown-C |
|---|---|---|---|
| Hiện hành (H) | bỏ khỏi mọi phép tính (P6) | bỏ (P6) | bỏ (P6) |
| K1 | dương | âm | dương |
| K2 | dương | dương | dương |

Số residue dương dự kiến trên 44 protein (chỉ cộng, không phải kết quả): H 984 dương / 17.699 âm; K1 984 + 221 + 214 = 1.419 dương, 17.699 + 6.555 = 24.254 âm; K2 984 + 221 + 6.555 + 214 = 7.974 dương, 17.699 âm. Script báo số thật và dừng nếu lệch.

## S2. Reference pocket theo từng cách đọc

Reference pocket của bài không gom từ residue dương mà từ **bản sao ligand** (P1: single linkage trên Jaccard tập residue, ngưỡng 0,5), loại của túi lấy từ lớp ligand. Vì vậy "coi unknown là dương" được thi hành ở mức bản sao ligand đã sinh ra trạng thái đó:

- **A** sinh ra từ bản sao lớp `Allosteric` của Kincore **không** drug-like (R3). Ở K1/K2 các bản sao này được tính như bản sao dương: túi có ≥1 bản sao `Allosteric` (drug-like hay không) là `ref_distal`. Túi `unknown_pocket` cũ trở thành reference.
- **C** sinh ra từ bản sao ligand drug-like không có nhãn Kincore, tầng khác T0 (R9, `results/a3_newlig_site_2026-12-01.tsv`). Ở K1/K2 các bản sao này được thêm vào tập bản sao của protein và **gom chung** với bản sao Kincore theo đúng P1 (single linkage, 0,5); túi có ≥1 bản sao C cũng là `ref_distal`. Bản sao C tầng T0 không thêm (chúng không sinh ra unknown-C).
- **B** là residue không có tọa độ trong cấu trúc dùng được, nên theo định nghĩa không có tiếp xúc ligand nào: không sinh và không thêm residue vào reference pocket nào, ở cả K1 (âm) lẫn K2 (dương). Tác động duy nhất của B lên phần pocket là qua S3.
- ATP pocket và `atp_core` (A2) **giữ nguyên** như hiện hành: chúng dựng từ nucleotide và ligand lớp ATP, không từ trạng thái nhãn. Túi chứa bản sao của ATP pocket hiện hành là ATP pocket; nếu bản sao A/C gộp vào túi đó thì túi vẫn là ATP pocket, không phải reference.
- Tầng T0–T3 (A3) tính lại cho mọi túi bằng đúng hàm `stratum` và `dmin_of` của `b1_reference_pockets.py`, trên cùng cấu trúc đại diện của protein (cột `rep_entry` của `b1_pockets_2026-12-01_res3.tsv`). Tập residue của bản sao Kincore lấy từ `b1_copies_2026-12-01_res3.tsv` (không đọc lại cấu trúc).
- Tập protein giữ 44 protein của bài (R7). Protein nằm ngoài 44 mà K1/K2 sẽ có dương chỉ được đếm và báo, không thêm vào bảng (không có reference pocket dựng sẵn cho chúng và không có điểm của mô hình nhãn duy nhất).

Kiểm bắt buộc: chạy đường dựng này ở chế độ H phải dựng lại đúng 119 reference pocket (tập residue và tầng) của `c0_inputs_2026-12-01_res3.tsv`.

## S3. Residue loại khỏi Jaccard (P6)

H: loại A ∪ B ∪ C khỏi cả hai tập (như c1). K1: không loại gì (A, C dương; B âm, âm vẫn nằm trong tập). K2: không loại gì. Hệ quả: pocket dự đoán chỉ gồm residue unknown không còn bị bỏ khỏi danh sách ứng viên ở K1/K2.

## S4. Cái gì chạy, mẫu số

Dùng nguyên `c1_pocket_ranking.py` (make_pockets, drop_atp, assign, run_method, boot_ci), `d7_declared_checks.run_all` biến thể V0 (60 hạt giống, Jaccard 0,25, max), và `e2_density_peaks.make_pockets_dp` như `d11` (thay `make_pockets`). Chỉ thay `read_reference()` bằng dữ liệu của kịch bản (mẫu của `d9_unknown_ac.py`). Hai cách gom: single linkage 8 Å (chính), density peaks 8 Å (phụ lục). Phương pháp: P2Rank (hạng gốc), probe-only c0 và c1 (max), ESM2+Probe+MCNN và DeepCoF-MCNN ba seed 2026/2027/2028.

Hai bộ điểm, cùng quy tắc: (i) `experiments/pred/` (điểm đã công bố, mô hình huấn luyện trên nhãn năm trạng thái cũ, split theo chuỗi), theo đúng đề bài; (ii) `experiments/pred_single/` tiền tố `S1-` (mô hình nhãn duy nhất mà bài hiện đang dùng). Không thêm split domain.

Mẫu số mỗi kịch bản (A4): kinase có ≥1 `ref_distal` không thuộc T0 và có ATP pocket xác định; báo số kinase, số reference pocket theo tầng T1/T2/T3 (và số T0 bị loại), và số reference pocket mới so với H. Báo: Top-1/3/5/10 gộp (khoảng bootstrap cụm 1.000 lần, seed 2026 cho baseline; trung bình ± độ lệch chuẩn qua ba seed cho mô hình), theo tầng T1/T2/T3, độ phủ, và bảng từng kinase (hit ở Top-1/3/5/10 cho từng phương pháp).

## S5. Dự đoán ghi trước

1. K1 và K2 cho **kết quả pocket giống hệt nhau** (cùng reference, cùng tập loại khỏi Jaccard là rỗng). Khác nhau chỉ xuất hiện ở nhãn huấn luyện (bước 2) và ở thước đo mức residue.
2. Số reference pocket không T0 tăng từ 114 lên khoảng 140–175; số kinase của mẫu số tăng từ 43 lên 43–44. Túi mới phần lớn từ bản sao C (19 protein có unknown-C) và nằm ở T2/T3 nhiều hơn T1.
3. Hit rate gộp Top-3 tăng ở mọi phương pháp vì mỗi kinase có thêm reference để trúng; P2Rank tăng nhiều nhất (nhiều ứng viên nhất). Tầng thay đổi nhiều nhất là T3.
4. Thứ tự các phương pháp ở Top-3 single linkage không đổi (P2Rank ≥ probe-only c1 > hai mô hình); với density peaks DeepCoF-MCNN vẫn ngang hoặc hơn probe-only c1. Kết luận về mô hình của bài không đổi.
5. Chỉ riêng việc bỏ P6 (không loại unknown khỏi Jaccard) làm hit rate trên 114 reference pocket cũ giảm nhẹ hoặc giữ nguyên (residue B của vùng mất trật tự làm loãng Jaccard của pocket dự đoán).

## S6. Sau khi chạy

Đối chiếu nguyên văn từng dự đoán ở cuối file này, kể cả khi sai. Không đổi quy tắc theo kết quả.

## S7. Đã chạy, 2026-12-05 (chỉ bước 1, chỉ CPU)

Dựng reference ở máy local: `tools/k12_label_scenarios.py build` → `results_label_scenarios/k12_c0_inputs_{H,H0,K1,K2}_2026-12-05.tsv`, `k12_refs_2026-12-05.md`; self-test local: chế độ H dựng lại đúng 119 reference pocket (tập residue và tầng) của `c0_inputs_2026-12-01_res3.tsv`. Chấm trên server (`pocket_ranking_in/k12_label_scenarios.py eval`, chỉ CPU, 16 lượt = 4 kịch bản × 2 bộ điểm × 2 cách gom); self-test server: file H dựng lại từng dòng bảng chính `c1_main_table_2026-12-01_res3.md` (cả `pred` và `pred_single`) và tám dòng density peaks của `e2_density_peaks_2026-12-01_res3.md`. Kết quả: `results_label_scenarios/k12_report_2026-12-05.md` (gộp, theo tầng, độ phủ) và `k12_per_kinase_2026-12-05.md` (từng kinase, sinh bởi `tools/k12_per_kinase.py`), cả hai khớp sha256 với bản trên server (`pocket_ranking_out/k12/`, nơi còn `k12_counts.tsv` và `k12_per_kinase.tsv` thô).

Mẫu số: 43 kinase ở cả bốn kịch bản (cùng 43 kinase), reference T1/T2/T3 = 58/23/33 (H) và 78/42/77 (K1, K2), tức 114 → 197. 110 reference của K1 giống hệt H, 4 reference của H gộp với bản sao mới, 87 reference mới; 49 trong số đó thuộc riêng ACVR1 (4 → 53 reference), do 51 túi `unknown_pocket` của ACVR1 (bản sao Allosteric không drug-like, mã HV2, XGS, XK4, XGJ…) thành reference. 14 protein ngoài 44 sẽ có dương dưới K1/K2, không đưa vào bảng (S2).

Top-3 single linkage, H → K1 (mô hình trung bình ba seed): P2Rank 0,209 → 0,209; c0 0,116 → 0,140; c1 0,163 → 0,186; ESM2+Probe+MCNN (pub) 0,101 → 0,101; DeepCoF-MCNN (pub) 0,085 → 0,085; ESM2+Probe+MCNN (S1) 0,070 → 0,078; DeepCoF-MCNN (S1) 0,078 → 0,078. Density peaks: P2Rank 0,209 → 0,209; c0 0,233 → 0,279; c1 0,256 → 0,256; Probe (pub) 0,248 → 0,271; DeepCoF (pub) 0,233 → 0,233; Probe (S1) 0,225 → 0,217; DeepCoF (S1) 0,302 → 0,302.

## S8. Đối chiếu dự đoán S5, nguyên văn

1. "K1 và K2 cho kết quả pocket giống hệt nhau" — **đúng**. Mọi dòng của bảng gộp, bảng tầng và độ phủ giống nhau; `k12_per_kinase.py` assert K2 = K1 ở từng kinase, từng phương pháp, từng seed.
2. "Số reference pocket không T0 tăng từ 114 lên khoảng 140–175; số kinase của mẫu số tăng từ 43 lên 43–44. Túi mới phần lớn từ bản sao C … và nằm ở T2/T3 nhiều hơn T1." — **sai một phần**. Số reference 197, vượt khoảng dự đoán; số kinase 43 (đúng). Nguồn chính là bản sao A (76 reference có bản sao Allosteric không drug-like, 26 có bản sao C), không phải C, và một kinase (ACVR1) chiếm 49 reference mới. Phần tăng nằm ở T2/T3 (+19, +44) nhiều hơn T1 (+20): đúng.
3. "Hit rate gộp Top-3 tăng ở mọi phương pháp …; P2Rank tăng nhiều nhất. Tầng thay đổi nhiều nhất là T3." — **sai phần lớn**. Top-3 single linkage của P2Rank và của cả hai mô hình (pub, S1 DeepCoF) không đổi; chỉ probe-only c0/c1 (+0,023) và Probe S1 (+0,008) tăng; với density peaks, c0 tăng nhiều nhất (+0,046), Probe S1 giảm 0,008. Về tầng: T3 đổi nhiều nhất về mẫu số (33 → 77 reference, 14 → 18 kinase) và P2Rank Top-10 ở T3 tăng 0,286 → 0,389; nhưng thay đổi lớn nhất về hit rate là ở T2, P2Rank Top-10 giảm 0,235 → 0,100, chủ yếu do bỏ P6 (H0 đã là 0,059).
4. "Thứ tự các phương pháp ở Top-3 single linkage không đổi …; với density peaks DeepCoF-MCNN vẫn ngang hoặc hơn probe-only c1. Kết luận về mô hình của bài không đổi." — **đúng về thứ tự và kết luận, sai một vế**. Single linkage K1: P2Rank 0,209 ≥ c1 0,186 > mô hình ≤ 0,101, như H. Density peaks: DeepCoF S1 0,302 > c1 0,256 (đúng), nhưng DeepCoF pub 0,233 < c1 0,256 ở cả H lẫn K1 (vế "ngang hoặc hơn" sai với bộ điểm pub; khoảng cách không đổi).
5. "Chỉ riêng việc bỏ P6 làm hit rate trên 114 reference pocket cũ giảm nhẹ hoặc giữ nguyên" — **đúng**. H0 so với H, Top-3 single linkage: P2Rank 0,209 → 0,186, DeepCoF pub 0,085 → 0,078, DeepCoF S1 0,078 → 0,070, các dòng khác giữ nguyên; density peaks giảm 0–0,023 ở mọi dòng.

## S9. Nhận xét

Đổi cách đọc unknown (K1 hay K2) gần như không đổi bảng pocket: mẫu số kinase giữ 43, mọi thay đổi Top-3 nằm trong ±0,05 và nằm trong khoảng bootstrap của H; thứ tự phương pháp và kết luận về mô hình (P2Rank và probe-only c1 trên hai mô hình với single linkage; DeepCoF-MCNN S1 cao nhất với density peaks) không đổi. Hai tác động ngược chiều gần như triệt tiêu nhau: bỏ P6 (giữ residue unknown trong Jaccard) làm hit rate giảm nhẹ, còn thêm reference làm tăng nhẹ. Hai mô hình gần như không thu hồi reference mới nào (độ phủ Top-3 single linkage 4,3/114 → 4,3/197 và 3,7/114 → 3,7/197 với điểm pub), nên tỉ lệ độ phủ giảm gần một nửa. K1 và K2 chỉ khác nhau ở nhãn huấn luyện (bước 2), vì unknown-B không có tiếp xúc ligand nào. Lưu ý: dưới K1 phần lớn reference mới là các túi chỉ chạm phân tử không drug-like (chất phụ gia, fragment nhỏ), tập trung ở ACVR1, nên K1 đọc như "mọi khoang có phân tử ngồi" chứ không còn là "khoang của phối tử giống thuốc".

## S10. Bước 2 — huấn luyện lại hai mô hình chính trên nhãn K1/K2, ghi trước khi chạy (2026-12-05)

Lộc chốt 2026-12-05: "Chạy hai mô hình chính". Viết mục này trước khi huấn luyện và trước khi xem điểm nào của mô hình mới.

- **Nhãn huấn luyện.** K1: dương = dương ∪ A ∪ C, âm = âm ∪ B; K2: dương = dương ∪ A ∪ B ∪ C, âm = âm. Ở cả hai, không residue nào bị che khỏi loss (`keep` = cả chuỗi), 44 protein, 25.673 residue; dương 1.419 (K1, 5,5%) và 7.974 (K2, 31,1%). File: `s1_data/k12_labels_{K1,K2}_2026-12-05.tsv` (cùng định dạng `uniprot length pos keep` với `s1_labels_single_2026-12-04.tsv`), dựng bởi `tools/k12_train.py build` từ file nhãn duy nhất và `a1_label_states_2026-12-01_pdbfull_res3.tsv`; assert dương của file nhãn duy nhất trùng dương của a1 và năm trạng thái phủ kín từng chuỗi.
- **Không đổi gì khác.** Split, fold và validation giữ nguyên `s1_split_single_2026-12-04.tsv` (để chỉ nhãn đổi; quy tắc chọn validation đếm số dương nên nếu chọn lại thì split cũng đổi theo). Trainer `tools/s1_train_single_label.py` nạp nguyên, chỉ thay tên file nhãn và nơi ghi điểm (`experiments/pred_k12/<K>-<arm>.tsv`, log ở `experiments/logs_k12/`). Công thức, `pos_weight` (tính trên residue train như cũ), early stopping theo AUPR validation (trên nhãn của kịch bản), ba seed 2026–2028. Hai mô hình: ESM2+Probe+MCNN (`+Q`) và DeepCoF-MCNN (`+SGQ`). 12 lượt trên RTX 4060 Ti của server.
- **Chấm.** Cùng `k12_label_scenarios.py eval` của bước 1, thêm hai bộ điểm `K1` và `K2`, chấm dưới cả bốn bộ reference (H, H0, K1, K2), cả hai cách gom; so sánh chính: mô hình huấn luyện trên K đánh giá bằng reference K, cạnh mô hình nhãn duy nhất (S1) đánh giá bằng cùng reference K (tách riêng tác động của nhãn huấn luyện). Đầu ra `pocket_ranking_out/k12_trained/`, không ghi đè `k12/`.

Dự đoán ghi trước:
- T1. Mô hình huấn luyện trên K1, chấm bằng reference K1: Top-3 (single linkage và density peaks) trong ±0,05 của mô hình S1 chấm bằng cùng reference, ở cả hai mô hình (K1 chỉ thêm 435 dương, 2,3 điểm phần trăm).
- T2. Mô hình huấn luyện trên K2 tệ hơn rõ: Top-3 density peaks của DeepCoF-MCNN thấp hơn mô hình S1 ít nhất 0,05 dưới reference K2, vì 6.555 residue B (vùng không resolve, phần lớn đầu chuỗi và vòng mềm) thành dương và mô hình học "vùng mất trật tự" thay vì khoang gắn.
- T3. Khác bước 1, K1 và K2 cho bảng khác nhau.
- T4. Dưới K1, kết luận về mô hình của bài không đổi (single linkage: P2Rank và probe-only c1 không thua hai mô hình; density peaks: DeepCoF-MCNN cao nhất hoặc ngang probe-only c1). Dưới K2, DeepCoF-MCNN mất vị trí cao nhất ở density peaks.

## S11. Bước 2 — đã chạy gì (2026-12-05)

`tools/k12_train.py` (selftest cục bộ và trên server đều đạt; sha256 trên server khớp bản cục bộ) nạp nguyên `s1_train_single_label.py`, chỉ đổi tên file nhãn và hàm ghi. Nhãn K1/K2 dựng bởi `k12_train.py build` vào `s1_data/k12_labels_{K1,K2}_2026-12-05.tsv` (K1 1.419 dương, K2 7.974 dương, 25.673 residue, 44 protein: khớp S10). Huấn luyện 12 lượt (+Q và +SGQ, seed 2026/2027/2028, mỗi nhãn 6 lượt) trên GPU RTX 4060 Ti, mỗi lượt khoảng 10 giây, không lỗi; điểm ở `experiments/pred_k12/` trên server, log ở `experiments/logs_k12/`. Chấm bằng `k12_label_scenarios.py eval trained` (tái lập đúng 121/121 dòng đếm thô và 5.161/5.161 dòng từng kinase của bước 1 cho `pub` và `S1`, nên phần cũ không đổi). Kết quả: `results_label_scenarios/k12_trained_report_2026-12-05.md` và `k12_trained_per_kinase_2026-12-05.md` (sha256 khớp server).

## S12. Bước 2 — đối chiếu nguyên văn với S10 (2026-12-05)

Số lấy từ `k12_trained_report_2026-12-05.md`, Top-3 gộp trên 43 kinase, trung bình ± độ lệch chuẩn mẫu qua ba seed.

- **T1 — đúng.** Dưới reference K1, single linkage: probe 0,062 so với S1 0,078 (−0,016), DeepCoF-MCNN 0,062 so với 0,078 (−0,016). Density peaks: probe 0,225 so với 0,217 (+0,008), DeepCoF-MCNN 0,256 so với 0,302 (−0,046, sát biên 0,05). Cả bốn ô trong ±0,05. Độ lệch chuẩn qua seed 0,02–0,09, nên các chênh 0,016 nằm trong nhiễu.
- **T2 — đúng, mạnh hơn dự đoán.** Dưới reference K2, density peaks Top-3 của DeepCoF-MCNN huấn luyện trên K2 là 0,039 so với S1 0,302 (thấp hơn 0,263; ngưỡng dự đoán là 0,05). Probe K2: 0,031 so với 0,217. Single linkage Top-3 cũng sập (DeepCoF 0,031, probe 0,000). Phần giải thích cơ chế ("mô hình học vùng mất trật tự") chưa kiểm trực tiếp; chỉ có một dấu hiệu phù hợp: dưới reference H, nơi các residue unknown bị loại khỏi Jaccard, số ứng viên mỗi kinase của mô hình K2 chỉ 0,7 (single linkage) và 1,6 (density peaks), so với 1,9 và 4,8 khi không loại.
- **T3 — đúng.** K1 và K2 cho bảng khác hẳn (DeepCoF-MCNN density peaks Top-3 dưới reference K2: 0,256 so với 0,039). Phía reference vẫn K1 = K2 như bước 1, nên toàn bộ khác biệt đến từ mô hình.
- **T4 — đúng theo chữ, có một lưu ý.** Dưới K1, single linkage: P2Rank 0,209 và probe-only c1 0,186 vẫn không thua hai mô hình (0,062 và 0,062). Density peaks: DeepCoF-MCNN 0,256 bằng đúng probe-only c1 0,256, nên vế "ngang probe-only c1" đúng; nhưng không phải cao nhất, vì probe-only c0 đạt 0,279 (ở S1, DeepCoF-MCNN 0,302 là cao nhất). Chênh 0,023 nhỏ hơn độ lệch chuẩn seed (0,047). Dưới K2, DeepCoF-MCNN (0,039) mất vị trí dẫn đầu: đúng.

## S13. Nhận xét thêm (2026-12-05)

1. Huấn luyện trên K1 không cải thiện xếp hạng pocket kể cả khi chấm bằng reference K1: ba trong bốn ô thấp hơn S1 và một ô cao hơn 0,008, và dưới reference H cả hai mô hình K1 thấp hơn S1 ở density peaks (probe 0,171 so với 0,225; DeepCoF-MCNN 0,264 so với 0,302). Lợi thế của DeepCoF-MCNN so với probe ở density peaks (S1: 0,302 so với 0,217) thu hẹp còn 0,256 so với 0,225 dưới K1.
2. Số ô và số kinase nhỏ: 43 kinase, chênh dưới 0,05 không tách được khỏi nhiễu seed. Kết luận chắc chỉ là: K1 gần như trung tính, K2 phá mô hình.
3. Điểm huấn luyện K1/K2 chỉ cục bộ trên server (`experiments/pred_k12/`), chưa chép về máy; chưa thêm vào bất kỳ bảng nào của bài.
