# 3. Đề tài mới: thông tin gắn kết có cấu trúc (Boltz-2) trong dự đoán residue chạm ligand ngoài khe ATP của kinase (bản nháp 3, 2026-11-24)

Trạng thái: **nháp cho người chịu trách nhiệm xem**. Giả thuyết mang nhãn `candidate`; mọi phép đo của mô hình là **chưa đo**. Cột "H nói" là hệ quả logic của giả thuyết, **không** phải dự báo của mình. Soạn bằng `my-hypothesis-generation`, `my-experimental-design` và `my-scientific-brainstorming` (Kassis, Agarwal, He, Patel, Brueckner 2026, arXiv:2609.00065). Tóm tắt file giáo sư: `01_advisor_file_summary.md`; tài liệu và rủi ro: `02_literature_review.md`; dữ liệu: `05_dataset_v2_and_folding.md`, `06_cach_lam_dataset.md`, **quyết định dataset và cách chia mới: `09_dataset_decision.md` (mục 13)**; ma trận dự đoán: `hypothesis_matrix.csv`.

**Bản 3 khác bản 2 ở đâu.** Ngày 2026-11-24 bạn **bỏ mốc thời gian và bỏ hẳn lát cắt theo thời gian**: chia **toàn bộ 117 protein, nhãn gộp mọi ngày, chỉ theo cụm độ giống chuỗi**. Hệ quả cho cả tài liệu này: (1) không còn "test = cấu trúc sau 2023-06-01"; điểm là điểm **out-of-fold** gộp qua các fold; (2) không còn cách tách ghi nhớ khỏi thông tin thật của Boltz-2, nên H1 và H2 chỉ còn là **câu hỏi mô tả**; (3) cách chia mới là **thay đổi post hoc thứ tư** (sau nhãn V0, cách đánh giá theo thời gian, luật full); (4) cách chia mới **chưa chạy**: chưa gom cụm, chưa chọn số fold.

**Quan hệ với đề tài cũ.** Đây là **triển khai mới từ đề bài cũ**, đặt trong folder riêng. Đề bài cũ (`docs/problem_statement.md`) giữ nguyên; không sửa file nào ngoài folder này. Dữ liệu, nhãn, cách chia và mô hình nền đều làm lại.

## 0. Cổng phạm vi và an toàn

| Hạng mục | Trạng thái |
|---|---|
| Người chịu trách nhiệm | Nguyễn Đức Lộc. Người soạn: Claude (AI); ý tưởng, nguồn, số phải được bạn kiểm |
| Mục đích | Đồ án tính toán; không bệnh nhân, không can thiệp, không lời khuyên lâm sàng |
| Dữ liệu | Công khai: PDB, bảng Kincore, UniProt, RCSB. MMseqs2 all-vs-all trên 117 chuỗi đã chạy trên server (2026-11-24, mục 20 của `05_`; `hits.tsv` đầy đủ 11.182 dòng nằm ở server, bản cục bộ chỉ giữ cặp có protein test); cách chia mới chỉ cần chép `hits.tsv` đầy đủ về, không cần chạy lại |
| Người, động vật, dual-use | Không → không cần IRB, IACUC, IBC |
| Giấy phép | Boltz-2: mã và trọng số MIT (README repo, đã đọc). Protenix-v2: giấy phép sở hữu theo zPocket: **không dùng**. ESMFold2, bảng Kincore, chương trình Kincore-standalone: chưa kiểm |
| MSA | Boltz-2 thường lấy MSA từ máy chủ ngoài; chuỗi kinase là công khai nhưng **chưa quyết** dùng máy chủ ngoài hay tính cục bộ |
| Cổng chưa qua | Giáo sư chưa xác nhận cách đọc câu "structured binding information" (mục 5); thầy Ou chưa xem hướng này |

## 1. Đề bài, một câu

**EN (cho slide):** *Can a model that reads a kinase sequence, and optionally features from a co-folding model (Boltz-2), predict which residues contact a ligand outside the ATP pocket on kinases from sequence clusters it was not trained on? Does adding the co-folding features change the score?*

**VI:** Một mô hình đọc chuỗi kinase (và, nếu thêm, đặc trưng từ mô hình co-folding Boltz-2) có dự đoán được residue nào chạm một ligand ngoài khe ATP, trên kinase thuộc cụm chuỗi mô hình chưa học không? Thêm đặc trưng Boltz-2 có đổi điểm không?

Loại tuyên bố: **dự đoán và liên hệ** (điểm đổi bao nhiêu, trên dữ liệu nào). **Không** nhân quả sinh học; không nói residue được dự đoán là "chỗ thuốc gắn được".

**Nhãn.** Residue = 1 nếu trong 4 Å của bất kỳ ligand nào Kincore xếp Type III hoặc IV, mọi loại hóa học, hai lớp gộp một nhãn, **gộp mọi cấu trúc mọi ngày** (`pos_pre` hợp `pos_post` của `c1_protein_labels.tsv`). Nhãn dương nghĩa là "một phân tử đã nằm ở đó trong tinh thể", gồm cả phụ gia kết tinh; nhãn 0 là "chưa ai thấy".

## 2. Quan sát đã đóng băng

| # | Quan sát | Loại | Nguồn |
|---|---|---|---|
| D1 | 117 protein có nhãn; nhãn gộp mọi ngày: 90.570 residue, **2.597 dương (2,9%)**; số dương mỗi protein trung vị 13, từ 1 đến 176. Chỉ có nhãn trước 2023-06-01: 78 protein; chỉ sau: 21; cả hai: 18 (thông tin mô tả, không dùng chia) | **đo, dự án** (2026-11-24) | `dataset_v2/c1_protein_labels.tsv` |
| D2 | **Cụm theo luật full (2026-11-24):** 117 protein thành 81 cụm (63 cụm một protein, lớn nhất 11 protein chứa 690 trong 2.597 dương, 26,6%). **Họ hàng vùng kinase còn lại:** 109/117 protein có họ hàng (giống ≥ 0,30, căn ≥ 150 vị trí) ở cụm khác (trung vị 15 cụm); theo luật domain 109/117 protein nối thành một thành phần. Nghĩa là bất kỳ split theo cụm full nào vẫn để khoảng 93% protein có họ hàng vùng kinase ở fold khác. (Cách chia cũ: 34 trong 39 protein test.) Giữa fold của một split chốt: chưa đo | **đo** | `dataset_v2/c4_summary_2026-11-24.txt` |
| D3 | Ở nhãn sau 2023-06-01 (cách cũ): 699/840 residue dương có ligand giống thuốc chạm, 141 chỉ do phụ gia hoặc mảnh nhỏ; 11/39 protein chỉ có phụ gia. **Trên nhãn gộp mọi ngày: chưa đo** | **đo (cách cũ)**; mới chưa đo | `05_` mục 17, 18 |
| D4 | Chuỗi UniProt của cả 117 protein: trung vị 561 residue, ngắn nhất 298, dài nhất 7.158 (TWITCHIN); 23 protein dài hơn 1.022 (giới hạn mỗi lượt ESM-2) và 7 protein dài hơn 1.500; 128 trong 2.597 residue dương nằm ở vị trí trên 1.022. Tổng bình phương độ dài 128,9 triệu (z đầy đủ ở fp16, 128 kênh ≈ 33 GB; riêng TWITCHIN ≈ 13 GB; phép tính) | **đo, dự án** (độ dài); phép tính | `c1_protein_labels.tsv` |
| D5 | Cutoff của Boltz-2: PDB phát hành trước 2023-06-01 (toàn văn). **Không còn dùng để chia.** Phơi nhiễm đo ở cách chia cũ: ít nhất một cấu trúc kinase có thành phần không-polymer phát hành trước mốc: 96 trong 103 protein đã đo (train 50/51, validation 13/13, test 33/39); 14 protein còn lại chưa đo. Nghĩa là Boltz-2 gần như chắc đã thấy phần lớn protein; nhãn của ta lấy từ chính loại phức Boltz-2 đã thấy | **đo (một phần)**; tài liệu | `09_` mục 8; `05_` mục 10, 12 |
| O1 | Đề bài cũ (năm lớp ligand), Type IV: AUPR trên tập test cũ từ 0,0251 đến 0,0403 ở cả 14 run, tỉ lệ dương 0,0292 | **đo, dự án cũ**, chỉ là động cơ | Q&A Q28 |
| O3 | Co-folding có điểm mù allosteric chung ở nhiều mô hình; PLM cũng yếu ở Type IV | tài liệu, abstract | `02` nhóm C |
| O4 | Co-folding đoán đúng state kinase khoảng 60 đến 80%, có "apo-drift" và "mode collapse"; và ghi nhớ pose từ dữ liệu huấn luyện | tài liệu, abstract | `02` nhóm B, D |
| O5 | Có tiền lệ đặc trưng đóng băng của co-folding → head theo residue, không riêng kinase | tài liệu, abstract và một phần toàn văn | `02` nhóm A |

Hệ quả của D1: điểm báo phải ghi tỉ lệ dương (2,9%) vì AUPR phụ thuộc vào đó; vài protein có nhiều dương (đến 176) có thể chi phối điểm gộp micro, nên báo cả điểm theo protein (macro).

## 3. Điều file giáo sư và tài liệu cho phép gắn (và không cho phép)

Phần của file giáo sư gắn được: nhóm đặc trưng **không cần ligand** (F02, F04, F11, F12, F13, F14) và phần **contact head** (xem `01`, mục 2). Phần ái lực, pose, nước, strain (F07 đến F10) nằm ngoài đề bài. Hai điều kiện từ tài liệu:
- Đề tài **không dùng state** (bạn bỏ ngày 2026-11-24). State do Boltz-2 tự dựng có thể sai (O4), nên `s`, `z` và contact không đại diện state nào cụ thể.
- Ligand tinh thể của protein đang được chấm **không được** vào đặc trưng; chỉ dùng ligand mẫu cố định.

## 4. Cách gắn hai nửa: hai "cửa" và các nhánh thí nghiệm

Câu trả lời cho "có cách nào gắn hai thứ này không": **có hai cách, mỗi cách một câu hỏi riêng, thử theo thứ tự phụ thuộc**.

| Cửa | Thông tin vào mô hình | Nguồn khi huấn luyện | Nguồn khi dùng | Cần Boltz-2? | Rủi ro chính |
|---|---|---|---|---|---|
| **A. Biểu diễn apo** | Với mỗi residue: `s_i` (đơn), và trung bình hàng, trung bình cột, đường chéo của `z_ij` (cặp) của thân Pairformer, chạy **không ligand**; cách "trộn cặp" như zPocket | Boltz-2 trên chuỗi (một lần mỗi chuỗi, lưu đệm) | như vậy | có | **ghi nhớ, không còn kiểm được:** Boltz-2 đã thấy phức tạo ra nhãn của ta; hiệu số điểm có thể gồm ghi nhớ |
| **B. Contact của ligand mẫu** | Với mỗi residue: tần suất chạm (≤ 4 Å) trong các mẫu co-fold kinase với **một ligand mẫu ngoài khe ATP** (kiểu CAFE: ADP chặn khe ATP + mảnh ligand); đối chứng: ligand mẫu **ở khe ATP** | Boltz-2 co-fold | như vậy | có | điểm mù orthosteric (mọi ligand rơi vào khe ATP); ghi nhớ; **mảnh ligand cụ thể chưa chọn** |

**Các nhánh** (cùng encoder ESM-2 650M đóng băng, cùng head, **cùng cách chia theo cụm**, cùng cài đặt; số seed ở mục 9). Mỗi nhánh nằm trong một thí nghiệm có bảng riêng (mục 6):

| Nhánh | Đầu vào | Thí nghiệm | Dùng để trả lời |
|---|---|---|---|
| BL-AA | one-hot loại amino acid + vị trí tương đối trong chuỗi, **không** mô hình ngôn ngữ | E0 | mức sàn "chỉ thành phần và vị trí" |
| A0 | ESM-2 đóng băng | E0, E1 | H0; nền cho H1 |
| A1 | A0 + cửa A | E1 | H1 (mô tả) |
| NC-RANDOM | A1 nhưng vector Boltz thay bằng nhiễu cùng số chiều, cùng trung bình và phương sai từng chiều | E1 | điều khiển dung lượng |
| NC-SHUFFLE | A1 nhưng vector Boltz của mỗi protein bị xáo trộn giữa các residue trong cùng protein | E1 | điều khiển "đặc trưng có theo vị trí residue không" |
| A2 | A1 + cửa B | E2 | H2 (mô tả) |

> Tên nhánh trong `11_experimental_design.md`: A0 = `Main-noSGQ`; A1 = `Main-noGQ`; A2 cũ = `Main-noG`; điều khiển đặt trên `Main`. Nhánh hình học (G) là mới; graph attention đã bỏ (2026-11-24). `hypothesis_matrix.csv` giữ làm lịch sử: nó còn dùng tiêu chí hiệu số mà bản thiết kế hiện tại không dùng.

**Head và cách huấn luyện:** `07_model_design.md` (ứng viên C0 đến C3, số tham số, sơ đồ khối, công thức, giao diện Boltz-2 và ESM-2). Tóm lại: ESM-2 → Linear 1280→64 → MLP 64→64→1 cho A0; nhánh Boltz-2 trộn có cổng cho A1; contact ligand mẫu cho A2. **Cách chia mới:** gom cụm toàn tập; mỗi fold ngoài là phần được chấm, phần còn lại tách train và validation theo cụm (`09_` mục 13 và mục 6 của file này). Mô hình đồ thị chú ý của đề tài cũ chưa dùng.

## 5. Giả thuyết ứng viên (`candidate`) và đối thủ

Ba cách đọc câu của giáo sư (cần xác nhận; thiết kế đọc theo (a), thêm (b) ở cửa B): (a) đặc trưng biểu diễn của Boltz (`s`, `z`, distogram); (b) contact của phức do Boltz dựng; (c) đầu ra ái lực hoặc xác suất gắn của Boltz-2 (thuộc bài toán ái lực, ngoài đề bài này).

| Mã | Nội dung | Đối thủ | Loại |
|---|---|---|---|
| **H0** | A0 (ESM-2 đóng băng + head nhỏ) xếp residue dương out-of-fold cao hơn tỉ lệ dương (0,029) và cao hơn BL-AA | **H0R-prior:** A0 không hơn BL-AA, hoặc cả hai ở mức tỉ lệ dương: thành phần amino acid và vị trí đủ để giải thích thứ hạng | dự đoán, liên hệ |
| **H1** *(mô tả)* | Thêm biểu diễn apo của Boltz-2 (cửa A) làm điểm out-of-fold thay đổi so với A0, và thay đổi đó không có ở NC-RANDOM, NC-SHUFFLE. **Không còn nói được thay đổi đó là "thông tin thật"** | **H1R-null:** không khác quá độ lệch giữa seed (ESM-2 đã mang thứ thân Pairformer thêm; "điểm mù 4" của file). **H1R-nhớ:** thay đổi là do Boltz-2 đã thấy phức tạo nhãn; **không bác được bằng dữ liệu này** vì không còn lát cắt "Boltz-2 chưa thấy" | dự đoán, liên hệ (mô tả) |
| **H2** *(mô tả)* | Contact của ligand mẫu ngoài khe ATP (cửa B) mang thông tin riêng: map của nó xếp residue dương tốt hơn map của ligand mẫu ở khe ATP và hơn tỉ lệ dương; thêm vào head thì điểm đổi | **H2R-lệch:** mọi ligand mẫu rơi vào khe ATP (điểm mù orthosteric), nên hai map không khác nhau. **H2R-nhớ:** Boltz-2 đặt ligand mẫu gần nơi nó đã thấy ligand thật; không bác được | dự đoán, liên hệ (mô tả) |
| **H3** *(thăm dò)* | Thêm đặc trưng vật lý không cần co-folding của file giáo sư (frustration F12, PocketMiner F11, residual họ con F13) làm đổi điểm | **H3R:** frustration trung tính cho dự đoán lan toả, không định vị được (Riedlová 2026, Gatlin 2026) | thăm dò |

Rival của bạn: *(để trống; skill yêu cầu bạn nêu rival của riêng mình trước khi đọc kỹ danh sách của AI.)*

**"H nói" (hệ quả logic, không phải dự báo).** H0 nói: A0 trên BL-AA và trên tỉ lệ dương. H1 nói: nếu cửa A đổi điểm, thay đổi không biến mất khi thay bằng NC-RANDOM hay NC-SHUFFLE; nó **không** phân biệt được thông tin thật với ghi nhớ. H2 nói: map ligand mẫu ngoài khe ATP và map ở khe ATP xếp hạng khác nhau.

**Điều kiện chống lại (chốt trước mọi lần chạy).** H0 bị chống lại nếu A0 không cao hơn tỉ lệ dương hoặc không cao hơn BL-AA quá độ lệch giữa seed (và giữa fold). H1 bị chống lại nếu hiệu số A1 trừ A0 không quá độ lệch giữa seed, hoặc nếu NC-RANDOM hay NC-SHUFFLE tái tạo được hiệu số. H2 bị chống lại nếu map ligand mẫu ngoài khe ATP không xếp tốt hơn map ở khe ATP quá độ lệch giữa các lần chạy lặp cùng một ligand mẫu. **Không đặt ngưỡng số trong tài liệu này**; ngưỡng phải chốt trước khi chạy, và bạn là người chốt. **Với 1 seed**, "độ lệch giữa seed" trong các điều kiện trên chưa đo được: kết luận "khác" khi đó chỉ là gợi ý (kết quả "chưa quyết được" trong ma trận), có thể dùng độ lệch giữa fold làm thước tạm nhưng nó lẫn khác biệt giữa các nhóm protein.

## 6. Đo cái gì và so sánh thế nào

**Cách chia (mới, đề xuất mặc định, chưa chạy; bạn chốt).**
- Đơn vị: protein (117), nhãn gộp mọi ngày. Không còn mốc thời gian, không còn lát cắt, không báo theo thời gian.
- Gom cụm toàn tập từ kết quả MMseqs2 all-vs-all đã có trên server (FASTA gồm đủ 117 chuỗi; cần chép `hits.tsv` đầy đủ về), luật full (giống ≥ 0,30, phủ ≥ 0,8 cả hai chuỗi; mặc định cũ). Luật domain gộp gần cả kinome vào 1 đến 3 cụm nên không dùng để chia fold (`05_` mục 16). **Đo 2026-11-24 (MMseqs2, từ `hits.tsv` trên server): 81 cụm, 63 cụm một protein, cụm lớn nhất 11 protein (chứa 690 trong 2.597 dương, 26,6%)** (`dataset_v2/c4_summary_2026-11-24.txt`). **Split chốt K = 5 (2026-11-24; `dataset_v2/c4_split_k5.tsv`, `tools/c4_split_k5.py`):** fold 0 là cụm lớn nhất một mình (11 protein, 690 dương, tỉ lệ dương 0,167); fold 1 đến 4 có 23, 26, 26, 31 protein và 478, 477, 476, 476 dương (tỉ lệ 0,018 đến 0,025).
- **K = 5 fold theo cụm (bạn chốt 2026-11-24; không cụm nào nằm ở hai fold).** Với mỗi fold ngoài: fold đó được chấm; trong phần còn lại, một phần có số dương gần 20% phần còn lại (16 đến 20 protein, khoảng 358 đến 381 dương) làm validation (chọn ngưỡng và dừng sớm), phần còn lại train (70 đến 86 protein, 1.526 đến 1.763 dương). Quy tắc xếp ở `tools/c4_split_k5.py` (tất định, không số ngẫu nhiên).
- **Điểm = dự đoán out-of-fold gộp qua cả 5 fold** (mỗi protein được chấm đúng một lần bởi mô hình chưa thấy cụm của nó), **chạy 1 seed trước** (bạn chốt 2026-11-24; 5 lần huấn luyện mỗi nhánh); ngưỡng chọn trên validation của từng fold. Hệ quả: độ lệch giữa seed **chưa đo**, chỉ đo được độ lệch giữa fold; fold 0 (cụm lớn nhất một mình) có tỉ lệ dương 0,167 so với 0,018 đến 0,025 ở các fold khác, nên điểm riêng của fold 0 không so trực tiếp với fold khác.

**Các điểm:** AUPR và AUROC; AUPR gộp tất cả residue (micro) và AUPR trung bình theo protein (macro); precision, sensitivity, specificity, F1, MCC ở ngưỡng chọn trên validation của chính fold (quy ước từ 2026-11-16: không lift, không bootstrap). Luôn ghi tỉ lệ dương (toàn tập 0,029). Báo thêm độ lệch giữa fold (độ lệch giữa seed chưa đo vì chạy 1 seed trước).

**So sánh:** hiệu số hai nhánh trên cùng các fold (A1 trừ A0, A2 trừ A1...). Đọc như mô tả.

**Không còn dùng:** kiểm ghi nhớ "validation so với test"; báo theo nhóm thời gian hoặc theo "pocket mới/đã có/kinase mới". Bảng `c1_protein_labels.tsv` vẫn giữ các cột đó, nhưng chúng không vào bảng kết quả.

**Giới hạn đọc điểm:** protein khác fold vẫn có họ hàng vùng kinase (D2, chưa đo trên cách chia mới), nên điểm không chỉ ra khả năng trên kinase hoàn toàn khác họ; Boltz-2 đã thấy phần lớn protein và loại phức tạo nhãn (D5), nên mọi hiệu số của nhánh Boltz-2 **có thể gồm ghi nhớ**.

**Bảng kết quả (rỗng).** Các bảng kết quả rỗng của từng thí nghiệm nằm ở `11_experimental_design.md` mục 3 (tên nhánh theo quy ước `Main-...`; mọi ô của mô hình **chưa đo**; không tính hiệu số). Đối chiếu tên cũ: A0 = `Main-noSGQ`; A1 = `Main-noGQ`; A2 cũ (A1 + cửa B) = `Main-noG`; NC-RANDOM, NC-SHUFFLE của cửa A = `Main-randS`, `Main-shufS`. Thước đo: macro AUPR theo cụm và theo protein, micro AUPR, AUROC; mức ngẫu nhiên đo bằng điểm ngẫu nhiên: macro theo cụm 0,043, macro theo protein 0,057, micro 0,029, AUROC 0,5 (`tools/report_metrics.py`).

## 7. Ba phép kiểm tra **không cần huấn luyện** (làm trước; mỗi cái có thể bác một cửa)

| Mã | Phép đo | Bác cửa nào nếu thất bại |
|---|---|---|
| **M0** | Kiểm ngày phát hành và rò rỉ thời gian: **đã làm cho cách chia cũ, không còn dùng cho cách chia mới** (không còn mốc). Thay bằng: **M0′** gom cụm toàn tập (từ `hits.tsv` đầy đủ đã có ở server), đo họ hàng còn lại giữa các fold, kích thước cụm, số protein mỗi fold và số dương mỗi fold; chưa làm | cả A, B, C |
| **M2** | Phân tách ligand mẫu: AUPR theo residue của contact map thô (ligand mẫu ngoài khe ATP và ở khe ATP) trên 117 protein, không huấn luyện; lặp cùng ligand mẫu để có độ lệch giữa các lần chạy | cửa B |
| **M3** | Chi phí: thời gian và bộ nhớ GPU của một lượt Boltz-2 (apo, có ligand mẫu) trên vài protein có độ dài khác nhau (gợi ý: 298, trung vị 561, khoảng 1.000, RTKC8 dài 1.911), và nguồn MSA; tìm độ dài lớn nhất Boltz-2 chạy được trên 16 GB với chuỗi đầy đủ (dài nhất 7.158) và đếm protein vượt giới hạn đó | tất cả (khả thi) |

Đã chạy: M0 (cách chia cũ). Chưa chạy: M0′, M2, M3. Chi phí GPU, thời gian, độ dài tối đa vừa 16 GB đều **chưa đo**.

## 8. Điều đề tài này **không** hứa

- Không dự đoán ái lực, pose, ức chế; không dự đoán ảnh hưởng đột biến.
- Không nói một residue được dự đoán là "chỗ gắn được thuốc": nhãn dương gồm cả phụ gia kết tinh, và nhãn 0 gồm cả "chưa ai thấy".
- Không nói mô hình tìm được chỗ **mới**: điểm đo trên dữ liệu cũ chỉ cho biết tìm lại được các chỗ đã biết trên cụm protein mô hình chưa học.
- Không nói Boltz-2 dựng đúng state của kinase (O4 nói ngược lại ở nhiều trường hợp).
- **Không nói thêm Boltz-2 cho thông tin thật hay làm điểm tốt hơn một cách tổng quát:** Boltz-2 đã thấy loại phức tạo nhãn và không còn lát cắt "chưa thấy"; hiệu số chỉ là mô tả và có thể gồm ghi nhớ.
- Không nói bất kỳ cải thiện nào đến từ vật lý gắn kết thay vì thông tin chuỗi, ghi nhớ hay dung lượng.
- Không nói khái quát cho kinase khác họ (D2).

## 9. Quyết định để trống (của bạn, không phải của mình)

1. Giáo sư muốn đọc theo (a), (b) hay (c)? (nên hỏi giáo sư một câu.)
2. **Cách chia mới (mục 6): đã chốt 2026-11-24** luật cụm full 0,30, K = 5, validation = phần có số dương gần 20% của phần còn lại (`dataset_v2/c4_split_k5.tsv`). Còn mở: cụm lớn nhất (27% số dương) nằm một mình ở fold 0 hay xử lý khác.
3. **Vùng chuỗi đầu vào:** chuỗi UniProt đầy đủ (đã chọn 2026-11-24). Hệ quả: 23 protein dài hơn 1.022 (giới hạn mỗi lượt ESM-2); cách xử lý mặc định ở `07_model_design.md` (cửa sổ trượt cho ESM-2; cờ "thiếu Boltz-2" cho protein vượt giới hạn bộ nhớ, giới hạn do M3 đo).
4. **Số seed: chạy 1 seed trước (bạn chốt 2026-11-24)**, tức 5 lần huấn luyện mỗi nhánh; thêm seed sau nếu cần (rẻ vì đặc trưng đóng băng). Còn mở: ngưỡng "có khác", chốt trước khi chạy.
5. **Ligand mẫu của cửa B:** kiểu CAFE (đã chọn); còn mở bảng mảnh ligand và số mảnh M (M là số mảnh; K = 5 là số fold); công cụ cấu trúc; MSA cục bộ hay máy chủ ngoài.
6. Rival của riêng bạn.
7. Có xây bộ ánh xạ KLIFS-85 như file giáo sư không, và có làm H3 (thăm dò) không.

## 10. Việc tiếp theo (nhỏ, chưa tốn huấn luyện lớn)

1. **M0′ (làm một phần 2026-11-24):** đã đọc `hits.tsv` trên server, gom cụm theo luật full, đo kích thước cụm và họ hàng vùng kinase còn lại (D2). **Còn lại:** chốt K và cách chọn validation, rồi đo họ hàng giữa các fold của split đã chốt.
2. **E0** (BL-AA, A0): chỉ cần ESM-2 đóng băng trên server và head nhỏ; không cần Boltz-2.
3. **M3** (Boltz-2 trên vài protein) rồi quyết định cửa A.
4. Chọn bảng mảnh ligand và M cho cửa B (M2 cần việc này trước).

Không chạy gì cho đến khi bạn đồng ý; không có số mô hình nào của chủ đề này.
