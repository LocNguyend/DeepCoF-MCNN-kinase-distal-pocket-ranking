# Quy tắc 16 (2026-12-06): bậc A — gom pocket và P2Rank trên cấu trúc thực nghiệm

Viết trước khi chọn chain và trước khi đọc bất kỳ điểm nào trên cấu trúc thực nghiệm. Kế hoạch gốc: `15_plan_experimental_structure_2026-12-06.md`. Lộc chốt chỉ chạy bậc A (2026-12-06): điểm của model giữ nguyên, không huấn luyện lại, không chạy lại Boltz-2. Các điểm mục 7 của file 15 mà Lộc chưa trả lời dùng mặc định ghi dưới đây. Các quy tắc khác của bảng chính không đổi.

## X1. Phạm vi và đầu vào
- X1.1. 43 kinase của bảng chính (reference H, `results/c0_inputs_2026-12-01_res3.tsv`, tầng T1–T3, 114 reference pocket). K1, K2, H0 không chạy.
- X1.2. Điểm giữ nguyên: `experiments/pred` (pub) và `experiments/pred_single` (S1) của ESM2+Probe+MCNN và DeepCoF-MCNN (3 seed 2026–2028), và các file contact của probe-only c0/c1. Chỉ **cấu trúc dùng để gom pocket** và **cấu trúc đưa vào P2Rank** đổi từ apo Boltz-2 sang cấu trúc thực nghiệm.
- X1.3. Hai cách gom: single linkage 8 Å (chính), density peaks 8 Å (phụ lục), đúng quy tắc Q2, e2 và d11 hiện có.

## X2. Entry và chain ứng viên
- X2.1. Entry: `dataset_v2/structures` và `dataset_v2/structures_mut` (như a1_curate_label), độ phân giải ≤ 3,0 Å (R10, `a4_quality`).
- X2.2. Chain ứng viên của kinase u: chain có ánh xạ sang UniProt của u với identity ≥ 0,9, ánh xạ làm đúng như `a1_curate_label.coverage` (alignment của người gửi; Smith–Waterman dự phòng chỉ cho chain có dòng ligand; chain khác thì bỏ).
- X2.3. Mô hình đầu tiên của entry; nguyên tử H bỏ; vị trí thay thế (alt loc) theo luật `occ` của b3_labels.

## X3. Điều kiện hợp lệ (chống rò rỉ nhãn)
- X3.1. Tập residue canh giữ R(u) = hợp các residue của reference pocket T1–T3 của u (reference H).
- X3.2. Chain bị loại nếu có bất kỳ nguyên tử nặng nào thuộc (a) một nhóm HET (không phải nước, không nằm trong chuỗi polymer, từ 6 nguyên tử nặng trở lên, mã không thuộc `JUNK` của c1_merge_typeIV58), hoặc (b) một chain polymer khác **entity** (không đạt ≥ 0,95 trùng thành phần ở ≥ 20 vị trí chung với chain đang xét), nằm trong 4,0 Å của một nguyên tử nặng của residue thuộc R(u) trên chain đó. Với nhóm HET và chain đối tác, mọi alt loc đều được tính.
- X3.3. Ligand ở khe ATP được phép khi không chạm vào R(u) (mặc định cho điểm 2 của file 15).
- X3.4. Không kiểm tiếp xúc tinh thể (symmetry mate), vì file chỉ có đơn vị bất đối xứng.
- X3.5. **Bổ sung 2026-12-06, sau khi đọc audit chain đầu tiên và trước mọi điểm model:** chain phải có toạ độ cho ít nhất 50% số residue của R(u). Lý do: lần chọn đầu cho 6 kinase (NTRK1, FES, KIT, SRC, DDR1, MAP4K1) một chain không có toạ độ cho residue nào của R(u); điều kiện "không ligand chạm R(u)" khi đó đúng một cách rỗng vì pocket không có trong cấu trúc. Ngưỡng 50% là chọn tay, ghi rõ ở báo cáo.

## X4. Chọn chain
Trong các chain hợp lệ của u, xếp theo thứ tự: (1) nhiều vị trí UniProt có toạ độ hơn, (2) ít dòng `_struct_ref_seq_dif` hơn, (3) độ phân giải tốt hơn, (4) mã PDB nhỏ hơn. Quy tắc này không dùng điểm model và không dùng reference pocket.
- X4.1. Kinase không có chain hợp lệ bị loại khỏi bảng so sánh bậc A; số lượng và danh sách được báo cáo. Không thay bằng cấu trúc Boltz-2.
- X4.2. Quy tắc dừng: nếu dưới 20 trong 43 kinase có chain hợp lệ thì vẫn chạy bậc A trên tập con nhưng không viết kết luận về model, chỉ báo số liệu.

## X5. Toạ độ và residue thiếu
- X5.1. Mọi nguyên tử nặng của chain được chọn, đánh số theo UniProt.
- X5.2. Residue không có toạ độ không là nút của đồ thị. Trước khi lấy 60 residue xuất phát, các residue không có toạ độ bị loại khỏi bảng xếp hạng điểm, nên 60 hạt giống là 60 residue điểm cao nhất **có toạ độ**. Trên apo Boltz-2 (đủ toạ độ) quy tắc này không đổi kết quả cũ (kiểm bằng selftest, X9).
- X5.3. Phần còn lại (liên kết 8 Å, pocket ≥ 4 residue, trần 10, điểm pocket = trung bình 5 điểm cao nhất, trần của P2Rank 10 residue) giữ nguyên.

## X6. P2Rank
P2Rank 2.5.1, profile `default` (cấu trúc thực nghiệm, không dùng profile alphafold), chạy trên file PDB chỉ có ATOM của chain được chọn, chain `A`, số residue = vị trí UniProt, không HETATM và nước. Hạng gốc của P2Rank giữ nguyên, mỗi pocket cắt còn 10 residue điểm cao nhất, như bảng chính.

## X7. So sánh
- X7.1. So cặp trên đúng cùng tập kinase hợp lệ E: Boltz-2 apo (đã có điểm và cấu trúc) và cấu trúc thực nghiệm, cùng quy tắc, cùng reference. Bảng thêm Boltz-2 apo trên đủ 43 kinase để so với bảng đã công bố.
- X7.2. Top-1/3/5/10 gộp, từng tầng T1–T3, độ phủ, và bảng từng kinase (số lần trúng ở Top-1/3/5/10, 0–3 với model, 0/1 với baseline).
- X7.3. Model: trung bình ± độ lệch chuẩn qua 3 seed; baseline: một lần chạy, khoảng cluster bootstrap 1.000 lần seed 2026 ở Top-3. Không kiểm định.

## X8. Dự đoán ghi trước (của người viết quy tắc; Lộc chỉnh được trước khi chạy)
- D1. Top-3 gộp của DeepCoF-MCNN (S1, single linkage) trên cấu trúc thực nghiệm nằm trong ±0,10 giá trị của chính nó trên apo Boltz-2 ở cùng tập kinase. Lý do: điểm không đổi, cấu trúc chỉ quyết định các residue điểm cao được nối thành pocket nào.
- D2. Top-3 của P2Rank trên cấu trúc thực nghiệm không thấp hơn trên apo Boltz-2 (P2Rank được huấn luyện trên cấu trúc thực nghiệm).
- D3. Số kinase có hit khác nhau giữa hai cấu trúc là khác 0 theo cả hai chiều (có kinase thêm và có kinase mất hit), nên chênh lệch gộp nhỏ không có nghĩa là hai bản giống nhau từng kinase.
Kết quả được đối chiếu nguyên văn với D1–D3, kể cả khi sai.

## X9. Kiểm tự động
Mỗi script mới có `--selftest` kiểu assert. Trên server, selftest chạy toàn bộ đường mới với **apo Boltz-2 trên đủ 43 kinase** và phải trả lại đúng các dòng H single linkage, S1 và pub, của `pocket_ranking_out/k12/k12_counts.tsv`. Số thứ tự và ánh xạ UniProt kiểm bằng chain tổng hợp.

## X10. Tệp và ranh giới
Tệp mới có tiền tố `x1_` và ngày; kết quả vào `pocket_ranking/results_experimental_structure/`; không ghi đè `results/`, `dataset_v2/`, `experiments/` hiện có; không sửa `manuscript/manuscript.md`, `manuscript_tagged.md`, `supplementary.md`. Không dùng mốc huấn luyện của Boltz để lập luận.

## X11. Thu hẹp phạm vi: chỉ AURKA, apo lấy từ PDB (Lộc yêu cầu, 2026-12-06, trước mọi điểm)
- X11.1. Chỉ AURKA (O14965). Các mục X1–X10 giữ nguyên, trừ các điểm dưới đây. Lần chọn chain cho 43 kinase (`select`) đã chạy xong ở phía audit nhưng **không** dùng để chấm điểm; các file `x1_audit_*`, `x1_selected_<ngày>.tsv`, `x1_coords_<ngày>.tsv` và `x1_p2rank_in/` chỉ là audit.
- X11.2. Cấu trúc: tìm trên RCSB ngày 2026-12-06 các entry có UniProt O14965 và số thực thể non-polymer bằng 0 (nước không tính): 4J8N (tiêu đề "Aurora A Kinase Apo", 3,135 Å, 4 chain), 9KDS và 9KS6 (tiêu đề "in complex with" một hợp chất, nên không dùng; chưa kiểm vì sao RCSB không đếm ligand của chúng). Dùng **4J8N**, tải từ `files.rcsb.org` vào `results_experimental_structure/x1_aurka_4J8N.cif.gz`. Ngoại lệ so với X2.1: 4J8N không nằm trong `dataset_v2` và có độ phân giải 3,135 Å, lớn hơn ngưỡng 3,0 Å của R10; ngoại lệ này chấp nhận vì đây là entry không ligand duy nhất của AURKA.
- X11.3. Chain: X3 và X4 áp dụng cho bốn chain A–D của 4J8N, kể cả X3.5. Kết quả audit (đã chạy, chưa có điểm): cả bốn chain hợp lệ, đủ 54/54 residue của R(u), có 266, 266, 266, 265 vị trí UniProt; chọn chain A theo X4.
- X11.4. Báo cáo: các bảng của X7 với một kinase (số trúng 0/1 với baseline, 0–3 với model), cộng danh sách pocket ứng viên (10 đầu và pocket ATP) của AURKA trên cả hai cấu trúc, ở một seed (2026), bên cạnh reference pocket. Không tính khoảng tin cậy có nghĩa trên một kinase. Hệ quả cho D1–D3: chỉ D2 (P2Rank) và một dạng của D3 còn kiểm được; D1 (±0,10 trên Top-3 gộp) không áp dụng trên một kinase và sẽ ghi là không áp dụng.
- X11.5. Selftest X9 (apo, đủ 43 kinase, dựng lại dòng H của `k12_counts`) vẫn chạy trên server trước khi tính phần AURKA.

## X12. Đối chiếu nguyên văn với dự đoán (2026-12-06, sau khi chạy)
Chạy xong ngày 2026-12-06; kết quả ở `results_experimental_structure/x1_aurka_report_2026-12-06.md`. Tự kiểm X9 đạt (30 dòng H của `k12_counts` dựng lại đúng); toạ độ và đầu vào P2Rank trên server khớp từng byte với file local.
- D1 (Top-3 gộp của DeepCoF-MCNN trong ±0,10): **không áp dụng**, vì chỉ có một kinase (X11.4). Số trúng của DeepCoF-MCNN (S1) giống hệt trên hai cấu trúc ở single linkage (2222 → 2222) và ở density peaks (3333 → 3333); pocket ứng viên hạng 1 ở single linkage giống hệt trên hai cấu trúc; ở density peaks, Jaccard của pocket hạng 1 với Hr2 tăng từ 0,500 lên 0,615 và pocket hạng 3 khớp thêm Hr5 (0,286).
- D2 (Top-3 của P2Rank không thấp hơn trên cấu trúc thực nghiệm): **đúng**. P2Rank trên apo Boltz-2 chỉ trúng ở Top-10 (0001), trên 4J8N trúng từ Top-3 (0111): pocket hạng 2 khớp Hr3 với Jaccard 0,600. P2Rank trên 4J8N còn lại 5 pocket thay vì 9.
- D3 (có kinase mất hit lẫn thêm hit): **không kiểm được trên một kinase**; trong 14 ô của bảng từng kinase không ô nào mất hit khi chuyển sang 4J8N, 4 ô thêm hit (P2Rank ở hai cách gom; Probe (pub) và Probe (S1) ở density peaks), 10 ô giữ nguyên.
Điểm chưa nói được: một kinase chỉ cho 0/1 mỗi ô, nên việc không có khác biệt ở các model không chứng minh hai cấu trúc tương đương trên 43 kinase. AURKA đã được trúng ở Top-1 bởi cả hai model chính trên apo Boltz-2 (model S1 hai trong ba seed), nên phép thử không còn chỗ để cấu trúc thực nghiệm cải thiện thêm ở model. Các file `select`/audit cho 43 kinase (`x1_audit_*`, `x1_selected_<ngày>.tsv`, `x1_coords_<ngày>.tsv`) không dùng.


## Cải chính (2026-12-06, tìm thấy khi làm file 18)
Chain A của 4J8N mang Asp ở vị trí 287 (dạng T287D), khác chuỗi wild type của `dataset_v2` đúng một residue trong 125–390 (so sánh cả 266 vị trí). Mục X11 và báo cáo bậc A không ghi điều này; mọi chỗ nói về "cấu trúc thực nghiệm của AURKA" ở bậc A là cấu trúc của dạng T287D. Tập residue có toạ độ và đồ thị 8 Å dùng toạ độ nguyên tử nặng của chuỗi bên, nên residue 287 có thể khác ở vài cạnh; chưa đo mức ảnh hưởng đến pocket và P2Rank. Chi tiết xử lý ở file 18, Y3.5.
