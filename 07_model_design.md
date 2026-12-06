# 7. Thiết kế mô hình chính: gắn đặc trưng Boltz-2 vào một mạng học sâu (bản nháp 2, 2026-11-24)

**Bản 2 khác bản 1:** bạn bỏ mốc thời gian và bỏ hẳn lát cắt theo thời gian (2026-11-24); dữ liệu là cả 117 protein với nhãn gộp mọi ngày, chia theo cụm độ giống, điểm là out-of-fold (`09_dataset_decision.md` mục 13). Các mục dữ liệu, độ dài, tham số trên mỗi đơn vị, kiểm ghi nhớ, rủi ro và quyết định bên dưới đã viết lại theo đó. Cách chia mới **chưa chạy** (chưa gom cụm, chưa chọn số fold).

**Cập nhật 2026-11-26:** mô hình chính đã đổi từ C3 (MLP) sang DeepCoF-MCNN (6 mô hình, quyết định đã chốt); xem `16_model_design_mcnn.md`. Các mục 7b và 11 (mô hình chính là MLP, "tạm bỏ đổi nền mạng") và số liệu 117 protein trong file này là lịch sử; mục 6 (giao diện đóng băng) và mục 9 (kiểm thử) vẫn dùng.

Trạng thái: **nháp cho người chịu trách nhiệm xem**. Chỉ là thiết kế: không có kết quả, không có dự báo điểm; mọi ô kết quả là "chưa đo". Soạn bằng skill `my-dl-model-design` (do bạn yêu cầu tạo ngày 2026-11-24; đường dẫn `~/.claude/skills/my-dl-model-design/`), một người soạn (Claude, AI), **không độc lập**. Dữ liệu và nhãn: `05_dataset_v2_and_folding.md` mục 17 đến 18 và `06_cach_lam_dataset.md`; cách chia mới: `09_dataset_decision.md` mục 13 (mục 19 đến 20 của `05_` là cách chia cũ theo thời gian, chỉ còn là lịch sử); giả thuyết và thí nghiệm: `03_new_topic.md`, `hypothesis_matrix.csv`.

## 0. Tóm tắt

- **Bài toán:** với mỗi residue của một kinase, dự đoán xác suất residue đó chạm một ligand ngoài khe ATP (nhãn V0: bất kỳ ligand Kincore Type III hoặc IV, mọi loại hóa học).
- **Cách gắn Boltz-2:** Boltz-2 và ESM-2 đều **đóng băng**; chỉ một mạng nhỏ phía sau học. Boltz-2 chạy **không ligand** trên chuỗi, cho đặc trưng đơn `s` và tóm tắt của đặc trưng cặp `z`; hai nguồn được ép xuống kích thước nhỏ rồi trộn bằng một cổng theo từng residue. Nhánh thêm: contact của ligand mẫu (Boltz-2 có ligand mẫu) và, nếu chọn, mặt nạ khe ATP.
- **Bốn ứng viên theo thang dung lượng, C0 đến C3**, từ 1.281 đến 115.907 tham số, so với 2.597 residue dương và 117 protein của toàn tập (mỗi lần huấn luyện dùng khoảng 80%). **Mô hình chính = C3** (bạn chọn ngày 2026-11-24): một MLP theo từng residue trộn ESM-2, đặc trưng Boltz-2 không ligand và contact của ligand mẫu bằng một cổng. Việc đổi nền mạng (MCNN, GNN, attention) tạm bỏ.
- **Đã chọn (2026-11-24):** đầu vào là chuỗi UniProt đầy đủ (mục 7: cửa sổ trượt cho ESM-2 và cờ "thiếu Boltz-2" cho protein quá dài). Cửa B theo kiểu CAFE (bạn chọn cùng ngày). **Cách chia (cùng ngày):** không mốc thời gian, chia theo cụm trên toàn 117 protein, điểm out-of-fold. **Đã chốt thêm:** K = 5 (split ở `dataset_v2/c4_split_k5.tsv`), chạy 1 seed trước. **Còn mở:** mảnh ligand cụ thể, nghĩa của "có khác" (mục 11). State đã bỏ.

## 1. Nhiệm vụ và dữ kiện

| Mục | Giá trị | Loại | Nguồn |
|---|---|---|---|
| Đơn vị dự đoán | residue; đầu ra một xác suất mỗi residue | quyết định | `03` mục 1 |
| Nhãn | residue trong 4 Å của bất kỳ ligand Kincore Type III hoặc IV, mọi loại hóa học, hai lớp gộp, **gộp mọi cấu trúc mọi ngày**; nhãn 0 gồm cả "chưa ai thấy" | quyết định | `05` dòng 12; `09` mục 13 |
| Số đơn vị | 117 protein, 90.570 residue, **2.597 dương (2,9%)**, trung vị 13 dương mỗi protein (1 đến 176). K = 5 đã chốt: các fold có 11, 23, 26, 26, 31 protein và 690, 478, 477, 476, 476 dương (fold 0 là cụm lớn nhất một mình, tỉ lệ dương 0,167) | đo | `c4_split_k5_summary.txt` | `c1_protein_labels.tsv`, đo 2026-11-24 |
| Cách chia | **không mốc thời gian**; gom cụm toàn tập (MMseqs2, luật full 0,30 mặc định, từ `hits.tsv` all-vs-all đã chạy) rồi chia K fold theo cụm; mỗi fold ngoài được chấm bởi mô hình huấn luyện trên các fold còn lại (train + validation tách theo cụm); điểm out-of-fold gộp. **Họ hàng vùng kinase còn lại giữa các fold: chưa đo** (cách chia cũ: 34/39) | quyết định (2026-11-24, post hoc thứ tư); split K = 5 đã tạo (`dataset_v2/c4_split_k5.tsv`), chưa huấn luyện | `09` mục 13; `03` mục 6 |
| Độ dài (chuỗi đầy đủ, đã chọn) | 117 protein: trung vị 561, ngắn nhất 298, dài nhất 7.158 (TWITCHIN). Dài hơn 1.022: 23 protein; dài hơn 1.500: 7. Residue dương ở vị trí trên 1.022: 128 trong 2.597. Số cửa sổ ESM-2 cho 23 protein dài (cửa sổ 1.022, bước 511): chưa tính lại | đo | `dataset_v2/c1_protein_labels.tsv`, đo 2026-11-24 |
| Công cụ đóng băng | ESM-2 650M; Boltz-2 (MIT, cutoff 2023-06-01) | tài liệu, dự án | `03` mục 0, D5 |
| Máy tính | RTX 4060 Ti 16 GB trên server; Boltz-2 chưa chạy, chi phí chưa đo | dự án | `03` M3 |
| Điểm | AUPR (macro theo protein, micro gộp residue), AUROC, precision, sensitivity, specificity, F1, MCC ở ngưỡng chọn trên validation của từng fold; trên dự đoán out-of-fold; luôn ghi tỉ lệ dương (0,029); báo độ lệch giữa seed và giữa fold; không lift, không bootstrap | quyết định | `03` mục 6 |
| Ràng buộc cứng | Boltz-2 và ESM-2 đóng băng; không mốc thời gian, không lát cắt; không cụm nào ở hai fold; ligand tinh thể của protein đang được chấm không vào đặc trưng | quyết định | `03` mục 3; `09` mục 13 |

## 2. Ý tưởng của bạn (nguyên văn) và cách dùng

| # | Ý tưởng (nguyên văn) | Dùng ở đâu | Trạng thái |
|---|---|---|---|
| U1 | "mục tiêu là tôi muốn tìm hướng để predict được type 3 và type 4 tùy thuộc protein kinase, hướng tôi đang là thế, liệu gắn với các mô hình như boltz hay alpha folding liệu có được không" | cả thiết kế; Boltz-2 ở cửa A, B; AlphaFold ở mục 6 (phương án thay) | dùng; AlphaFold để sau |
| U2 | "recent idea of incorporating structured binding information—such as that found in BOLTZ—is a highly innovative approach" (câu bạn trích từ giáo sư; không nằm trong file) | cửa A (biểu diễn apo) và cửa B (contact ligand mẫu) | dùng; cách đọc (a), (b), (c) chưa xác nhận |
| U3 | "tìm được những chỗ có thể gắn ligand (kể cả thuốc cũ, lẫn thuốc mới chưa được điều chế để nhắm vào residue ấy) trên mọi protein kinase ngoài khe ATP (tức là type3 hay type4)" | đầu ra theo residue, không có thuốc ở đầu vào | dùng; "thuốc mới" **không kiểm được** bằng dữ liệu cũ (mục 12) |
| U4 | "không cần bỏ những thứ không phải thuốc -> đổi sang tất cả là 1 residue có được ligand or not thôi, nhất là các residue không nằm trong khe ATP" | nhãn V0, một đầu ra | dùng |
| U5 | "đo giống nhau mm-seq để loại bỏ train và test, làm khác biệt nhau không leakage, mốc thời gian cái để đối chiếu dùng boltz2 thôi" | cách chia theo cụm MMseqs2 | dùng phần mm-seq; phần mốc thời gian bị bạn bỏ ngày 2026-11-24 (U10) |
| U6 | "cứ gộp trung vào với nhau -> không cần tách như này" | điểm out-of-fold gộp một điểm, không tách theo nhóm | dùng |
| U7 | "design lại model chính cho bài này của tôi, làm sao để gắn boltz vào 1 model deeplearining gì đó để học ... (cần tạo skill để thiết kế 1 model deep learning dựa trên các bài báo và ý tưởng của tôi) để có thể kết hợp được model deeplearning đó với boltz hoặc alpha folding" | tài liệu này và skill `my-dl-model-design` | dùng |
| U8 | từ đề bài cũ (`docs/problem_statement.md`, 2026-11-14): PLM đọc chuỗi **cộng state do người dùng đặt** làm đầu vào; mô hình P cũ: graph attention trên contact do ESM-2 đoán, FiLM theo state | không dùng | **bỏ** (bạn bỏ state ngày 2026-11-24) |
| U10 | "với dữ liệu cũ không cần đặt mốc time 2024 nữa mà dùng toàn bộ để chia train test, kia là đặt theo time của boltz, mà boltz như 1 frozen model chứ không liên quan data nên không sao" (2026-11-24); sau đó chọn "Bỏ hẳn lát cắt" | cách chia mục 1; kiểm ghi nhớ mục 8 (bỏ) | dùng; hệ quả: không tách được ghi nhớ khỏi thông tin thật của Boltz-2 (mục 10, 12) |

## 3. Bằng chứng (đợt tìm kiếm cho thiết kế này)

**Biên tìm kiếm.** Ngày 2026-11-24. Europe PMC (tìm trong tiêu đề và abstract, xuất bản từ 2022, xếp theo liên quan), arXiv (mọi trường, theo liên quan), OpenAlex (văn bản tự nhiên, từ 2022). Tám truy vấn A1 đến A8 (`tools/search_arch.py`), 24 lần gọi, mỗi lần chỉ **6 bản ghi đầu**; log `sources/search_log.tsv`, bản thô `sources/arch_search_2026-11-24.json`. Europe PMC trả 0 kết quả cho ba truy vấn nhiều nhóm (A2, A3, A7) và truy vấn arXiv bằng văn bản tự nhiên cho nhiều bản ghi lạc đề (A2, A3, A5, A7, A8). Chỉ đọc **abstract** (mức A), một người sàng (AI), không dò theo trích dẫn. Cái **không thấy trong biên này:** một head theo residue trên đặc trưng Boltz-2 đóng băng dành riêng cho kinase (khớp với `02_literature_review.md`; đó là "không thấy", không phải "chưa ai làm").

| Nguồn | Điều abstract nói | Liên quan tới thiết kế | Mức |
|---|---|---|---|
| Hybrid pLM + GNN, *Bioinformatics* 2025 (10.1093/bioinformatics/btaf431) | GAT trên cấu trúc 3D với embedding pLM làm đặc trưng nút; cấu trúc thường nâng độ chính xác tuyệt đối, nhưng khi pLM phức tạp hơn thì tác động tương đối của cấu trúc giảm | cho biết thêm cấu trúc có thể ít đổi điểm khi đã có pLM mạnh (cùng hướng với câu hỏi H1) | A |
| Limited contribution of structural information, ChemRxiv 2026 (10.26434/chemrxiv.15011675) | Dữ liệu ít, cùng họ kiến trúc: chỉ hình học ROC-AUC 0,498; chỉ ESM2+MLP 0,817; hợp nhất 0,835, khoảng tin cậy không phân biệt được; xác nhận trên CryptoBench | cùng câu hỏi với E1: đo xem phần thêm có hơn ESM-2 một mình không | A |
| Allosteric site prediction with pLMs and orthosteric conditioning, bioRxiv 2025 (10.1101/2025.06.27.662060) | Ba cách với Ankh, ProtT5, ESM-2: phân loại trên embedding tĩnh; LoRA với focal loss vì nhãn dương thưa và thiếu dữ liệu; **điều kiện theo vị trí orthosteric** gắn vào embedding đầu vào, tốt hơn hai cách đầu | gợi ý nhánh "mặt nạ khe ATP" và focal loss | A |
| Seq2Pocket, *Bioinformatics* 2026 (10.1093/bioinformatics/btag778) | pLM tinh chỉnh, bộ phân loại làm mượt dựa embedding và gom cụm để ra pocket liên tục trong không gian; ablation: cải thiện đến từ chất lượng dữ liệu huấn luyện hơn là kiến trúc | gợi ý mất mát làm mượt theo không gian (để sau) | A |
| AstraBIND, bioRxiv 2025 (10.1101/2025.11.10.687555) | GATv2 0,9 triệu tham số, huấn luyện trên hơn 250.000 phức, 16 lớp ligand | đối chiếu cỡ: 0,9 triệu tham số cho hơn 250.000 phức; thiết kế này có 2.597 residue dương (toàn tập, 117 protein) | A |
| AF2BIND, *Nat Methods* 2026 (10.1038/s41592-026-03011-2) | pair representation của AlphaFold2 + hồi quy logistic cho vị trí gắn, không cần ligand | tiền lệ cho đầu đọc đơn giản trên đặc trưng cặp; phương án thay Boltz-2 | A (từ `02`) |
| zPocket, arXiv 2610.17696 | đặc trưng đóng băng của co-folding → head theo residue; cách "trộn cặp" | mẫu cho nhánh tóm tắt `z` | A+ (từ `02`) |
| PairSAE, arXiv 2606.27440 | tóm tắt tensor cặp của Boltz-2 bằng N-mode SVD thành vai trò theo token, rồi autoencoder thưa | cách tóm tắt `z` khác trung bình hàng, cột, đường chéo | A |
| MMAllo, *J Cheminform* 2026 (10.1186/s13321-026-01284-5); Allo-PED, bioRxiv 2025 (10.1101/2025.03.28.645953); DeepAllo, *Bioinformatics* 2025 (10.1093/bioinformatics/btaf294); AllositeUltra, bioRxiv 2026 (10.64898/2026.11.09.765238) | các bộ dự đoán vị trí allosteric dùng embedding pLM kèm đặc trưng khác (ligand, FPocket, động học, CNN giãn); AllositeUltra nhắm vào cấu trúc apo | cho biết cách ghép pLM với đặc trưng khác trong họ bài toán allosteric; đa số theo pocket hoặc theo ligand cụ thể | A |
| YuelPocket, *PNAS* 2026 (10.1073/pnas.2524913123) | GNN dự đoán residue chạm và tâm pocket, huấn luyện trên PLINDER, vững trên cấu trúc AlphaFold dự đoán | tiền lệ GNN theo residue trên cấu trúc dự đoán (để sau) | A |
| KinConfBench (10.1038/s44386-026-00068-z); CAFE (10.64898/2026.07.19.739466); Bonbon (arXiv 2611.14504) | state kinase do co-folding đoán chỉ đúng khoảng 60 đến 80% và có apo-drift; dùng chất chặn orthosteric (ADP) để đặt mảnh ligand vào chỗ allosteric; mô hình nền chuỗi–ligand | đề tài không dùng state; cửa B theo kiểu CAFE | A, F, A+ (từ `02`; CAFE đọc toàn văn 2026-11-24) |

## 4. Ngân sách dung lượng

Số tham số huấn luyện (không tính ESM-2 và Boltz-2 đóng băng) tính bằng `scripts/param_count.py` của skill. Kích thước `s` và `z` của Boltz-2 dùng c_s = 384, c_z = 128 theo cấu hình huấn luyện `scripts/train/configs/structure.yaml` của kho Boltz (đọc 2026-11-24); siêu tham số trong checkpoint Boltz-2 chưa đọc (**UNVERIFIED cho Boltz-2**: xác nhận bằng `s.shape` và `z.shape` ở lần chạy đầu, `08` mục 7).

| Ứng viên | Mô tả ngắn | Tham số huấn luyện | Trên mỗi residue dương (toàn tập 2.597) | Trên mỗi protein (toàn tập 117) | Mỗi lần huấn luyện (khoảng 80%): trên dương / trên protein |
|---|---|---|---|---|---|
| C0 | probe tuyến tính trên ESM-2 | 1.281 | 0,5 | 11 | 0,6 / 14 |
| C1 | ESM-2 → Linear 1280→64 → MLP 64→64→1 | 86.337 | 33,2 | 738 | 41,6 / 922 |
| C2 | C1 + nhánh Boltz-2 apo `s` và tóm tắt `z`, trộn có cổng | 115.587 | 44,5 | 988 | 55,6 / 1.235 |
| C3 | C2 + contact ligand mẫu và mặt nạ khe ATP | 115.907 | 44,6 | 991 | 55,8 / 1.238 |

Số tham số là kết quả của `param_count.py` (bản 1); các cột chia cho số dương và số protein là phép chia mới tính ngày 2026-11-24 (toàn tập 2.597 dương, 117 protein; "khoảng 80%" là ước lượng cho một lần huấn luyện khi K = 5, chưa chốt). Các số này là phép tính, không phải kết luận về chất lượng; nhiều dương hơn so với cách chia cũ (668) nhưng cùng cỡ protein nhỏ. **Thang bước lên:** bắt đầu từ C0, chỉ lên bậc kế khi hiệu số điểm trên validation lớn hơn độ lệch giữa các seed của bậc dưới. Nghĩa của "lớn hơn" do bạn chốt trước khi chạy. **Bạn chốt chạy 1 seed trước (2026-11-24)**: độ lệch giữa seed chưa đo được, nên quy tắc bước lên chỉ dùng được như gợi ý (độ lệch giữa fold lẫn khác biệt giữa nhóm protein) cho đến khi có thêm seed.

## 5. Không gian thiết kế

| Quyết định | Phương án | Nguồn | Tham số | Rủi ro rò rỉ | Điểm yếu khi ít dữ liệu |
|---|---|---|---|---|---|
| Đặc trưng | ESM-2 | U1, P | 0 (đóng băng) | không | tín hiệu chuỗi lấn át (P: ChemRxiv 2026) |
| | Boltz-2 `s` | U2 | nhỏ | **có, không kiểm được nữa**: Boltz-2 đã thấy loại phức tạo ra nhãn, và không còn lát cắt "chưa thấy" | có thể mang đáp án ở mọi fold; hiệu số điểm chỉ là mô tả |
| | Boltz-2 `z` tóm tắt (hàng, cột, đường chéo) | U2, P (zPocket) | nhỏ | như trên | tóm tắt mất hình học |
| | Boltz-2 `z` bằng N-mode SVD | P (PairSAE) | nhỏ | như trên | phức tạp hơn |
| | contact ligand mẫu ngoài và ở khe ATP | U2, P (CAFE) | rất nhỏ | **kiểu CAFE đã chọn; mảnh ligand cụ thể là quyết định mở** | mọi ligand có thể rơi vào khe ATP |
| | mặt nạ khe ATP | P (orthosteric conditioning), AI | rất nhỏ | không nếu lấy từ chuỗi hoặc ligand mẫu | cần nguồn mặt nạ |
| Trộn | nối rồi MLP | AI | nhỏ | | một nguồn có thể lấn át |
| | cổng theo residue + modality dropout | AI | 258 | | cổng có thể bỏ qua nguồn yếu |
| Ngữ cảnh | không (từng residue) | U8 (đối chứng cũ) | 0 | | |
| | conv 1-D (để sau) | AI | k × vào × ra | | chỉ cục bộ theo chuỗi |
| | attention có thiên lệch từ `z` (để sau) | P (cơ chế AlphaFold 2) | 17.156 mỗi lớp | | quá khớp |
| | GAT trên đồ thị của cấu trúc Boltz-2 dự đoán (để sau) | U8, P (YuelPocket, hybrid pLM+GNN) | khoảng 3 × ẩn² mỗi lớp | | chất lượng cấu trúc apo |
| Mất mát | BCE có trọng số lớp dương | AI | 0 | | tỉ lệ dương toàn tập 2,9% (từng protein từ rất thấp đến cao; một số protein có đến 176 dương) |
| | focal loss | P (orthosteric conditioning) | 0 | | thêm siêu tham số |
| | thêm mất mát làm mượt theo không gian | P (Seq2Pocket), AI | 0 | | cần tọa độ |
| Suy luận | một seed | | | | không đo được độ lệch |
| | nhiều seed, trung bình xác suất | AI | 0 | | tốn thêm lần chạy rẻ (chưa dùng: chạy 1 seed trước, 2026-11-24) |

## 6. Giao diện của từng mô hình đóng băng

Khung đầy đủ từ chuỗi đến xác suất (các tầng, chỗ hai mô hình gặp nhau, công tắc của từng nhánh) nằm ở `08_framework_esm2_boltz2.md`.

| Trường | ESM-2 650M | Boltz-2 | AlphaFold 2 (phương án thay, hoãn) |
|---|---|---|---|
| Tensor lấy | embedding residue lớp cuối, N × 1280 | `s` (N × c_s) và `z` (N × N × c_z) của thân Pairformer, chạy **không ligand**; tùy chọn: tọa độ dự đoán, contact khi có ligand mẫu | pair representation (như AF2BIND) |
| Kích thước và nguồn | 1280 và 33 lớp: `config.json` của `facebook/esm2_t33_650M_UR50D` trên Hugging Face (đọc 2026-11-24) | `s` và `z` do `forward` của `boltz2.py` trả về sau thân Pairformer; cờ `--write_embeddings` (`main.py`) ghi `embeddings_<id>.npz` chứa `s` và `z` (`writer.py`); c_s = 384, c_z = 128 từ `structure.yaml` của kho Boltz, **checkpoint Boltz-2 chưa đọc: UNVERIFIED cho Boltz-2** (kho Boltz: phiên bản 2.2.1 ở `pyproject.toml`, nhánh main, đọc 2026-11-24) | UNVERIFIED |
| Tính ở đâu, khi nào | server, một lần mỗi chuỗi duy nhất, lưu đệm | server GPU, một lần mỗi chuỗi duy nhất. Lưu **toàn bộ** `z` không hợp lý: tổng bình phương độ dài của 117 protein là 128,9 triệu ô, khoảng 33 GB ở fp16 nếu c_z = 128 (phép tính, chưa đo), riêng TWITCHIN khoảng 13 GB. Chỉ lưu tóm tắt N × (c_s + 3 c_z); `writer.py` luôn ghi `z` đầy đủ vào đĩa nên mỗi protein phải chạy, tóm tắt rồi xóa tệp (`08` mục 3.1) | chưa |
| Khóa đệm | băm của chuỗi + phiên bản + cài đặt | như vậy, thêm: MSA, số recycle, seed | |
| Phiên bản | checkpoint ESM-2 650M của server (chưa ghi hash) | phiên bản `boltz` trên server: chưa kiểm | |
| Giấy phép | MIT (model card Hugging Face, đọc 2026-11-24) | MIT cho mã và trọng số (README đã đọc, `03` mục 0) | chưa kiểm |
| Giới hạn độ dài | khoảng 1.022 residue mỗi lượt (đặc tả mô hình). Chuỗi đầy đủ: cửa sổ trượt 1.022 residue, bước 511; embedding của một residue = trung bình các cửa sổ phủ nó (mặc định) | chưa đo (M3). Bộ nhớ tăng theo N²: `z` một mình ở N = 7.158 là khoảng 26 GB ở fp32 nếu c_z = 128 (phép tính), nên protein vượt giới hạn sẽ không có đặc trưng Boltz-2 và mang cờ "thiếu Boltz-2" | |
| Căn với nhãn | theo số UniProt (bảng `c1_protein_labels.tsv`) | như vậy | |
| Cutoff dữ liệu huấn luyện | chưa kiểm | cấu trúc PDB phát hành trước 2023-06-01 (đã đọc toàn văn); **không còn dùng để chia**, chỉ còn là thông tin về rủi ro ghi nhớ | |
| Cài đặt đổi đầu ra | không | nguồn MSA (máy chủ ngoài hay cục bộ: chưa quyết), số recycle, seed lấy mẫu | |
| Fold huấn luyện so với fold được chấm | chỉ chuỗi; chuỗi của mọi protein có trong dữ liệu huấn luyện ESM-2 (khó tránh, chưa đo) | **Boltz-2 đã thấy loại phức tạo ra nhãn ở cả fold huấn luyện lẫn fold được chấm** (ít nhất 96 trong 103 protein đã đo có cấu trúc trước mốc 2023-06-01; 14 protein chưa đo) → đặc trưng có thể mang đáp án ở mọi fold; **không còn điều khiển tách ghi nhớ** (mục 8) | |

AlphaFold 3: không dùng (điều kiện giấy phép của trọng số chưa kiểm).

## 6b. Ligand và Boltz-2: một protein đi qua mô hình thế nào

**Ví dụ chạy suốt:** SRC người (P12931), 536 residue, nằm trong một fold ngoài (chưa chia). Đáp án (chỉ để chấm): 17 residue dương, các vị trí 279 đến 284, 298, 300, 389, 391, 394, 407, 410, 411, 414, 419, 426 (nhãn gộp mọi ngày; cả 17 đến từ ba cấu trúc phát hành sau 2023-06-01, thông tin mô tả).

**Mô hình không bao giờ nhận thuốc của chính protein đó.** Có hai thứ khác hẳn nhau cùng gọi là "ligand":

| | ligand ở nhãn | ligand mẫu |
|---|---|---|
| Là gì | phân tử thật nằm trong tinh thể của protein (thuốc, phụ gia...) | một phân tử cố định, chọn trước, giống nhau cho mọi protein |
| Dùng để | tạo đáp án 0/1 và chấm điểm | cho Boltz-2 đặt vào protein để lấy đặc trưng |
| Vào mô hình? | **không bao giờ** | chỉ dưới dạng contact do Boltz-2 dựng |
| Chọn thế nào | Kincore xếp Type III hoặc IV, khoảng cách 4 Å | kiểu CAFE (bạn chọn 2026-11-24): ADP chặn khe ATP cộng một mảnh ligand; **mảnh cụ thể chưa chọn** (quyết định mở 4 của `03`) |

**Bốn đầu vào của C3 cho SRC** (N = 536):

| # | Nguồn | Chạy thế nào | Ra gì | Có ligand? |
|---|---|---|---|---|
| 1 | ESM-2 650M | đọc chuỗi (cửa sổ trượt nếu N hơn 1.022) | 536 × 1280 | không |
| 2 | Boltz-2, cửa A | đưa chuỗi, **không ligand**, lấy `s` và `z`; `z` tóm tắt thành một vector mỗi residue | `s`: 536 × c_s; `z` tóm tắt: 536 × 3 c_z | không |
| 3 | Boltz-2, cửa B, ligand mẫu **ở khe ATP** | đưa chuỗi + ligand mẫu ở khe ATP, dựng nhiều mẫu, đếm residue trong 4 Å của ligand | 536 số từ 0 đến 1 | ligand mẫu |
| 4 | Boltz-2, cửa B, ligand mẫu **ngoài khe ATP** | như trên, với ligand mẫu thứ hai (ADP chặn khe ATP cộng một mảnh ligand) | 536 số từ 0 đến 1 | ligand mẫu |

Mô hình trộn bốn nguồn thành một vector 64 số cho mỗi residue, rồi cho ra 536 xác suất; xác suất được so với 17 residue đáp án. Kênh 3 hỏi "Boltz-2 đặt ligand ở khe ATP gần residue này bao nhiêu lần", dùng làm đối chứng cho kênh 4 (câu hỏi H2: ligand ngoài khe ATP có cho thông tin riêng không); nó cũng đóng vai mặt nạ khe ATP.

**Ghi chú từ toàn văn CAFE** (`sources/CAFE_full_text_notes_2026-11-24.md`). Kênh 3 và 4 khớp hai nhánh của bài: không chặn (mảnh một mình) và ADP chặn. Bài dùng một thư viện mảnh (232 mảnh cắt từ ligand tinh thể cộng 300 mảnh Enamine) với 10 mẫu mỗi mảnh mỗi điều kiện, không có một mảnh chuẩn; mảnh nhiều nguyên tử N và vòng thơm hay rơi vào khe ATP khi không chặn. Ràng buộc cho thiết kế của ta: (1) mảnh cố định cho mọi protein và **không cắt từ ligand của cấu trúc nào trong tập nhãn** (bài lấy "mảnh allosteric bản địa" từ ligand tinh thể của chính kinase đang thử; ở ta đó là lộ đáp án); (2) không chọn mẫu theo ipTM (bài báo cáo ipTM không phân biệt hai vị trí); (3) không dùng "chặn đôi" (ADP cộng ligand allosteric đã biết) vì nó cần chính ligand của nhãn. Giới hạn: bài chỉ thử năm kinase; CDK2 thoát khỏi khe ATP nhưng gần như không rơi vào vị trí allosteric tham chiếu; bài không đo tần suất chạm theo residue và không đối chiếu nhãn Kincore. ADP chiếm thể tích khe ATP trong khi ligand Type III ở ta có residue chung với ligand khe ATP (99% chuỗi hỗn hợp Type III), nên kênh 4 có thể ít chạm residue sát ADP; kênh 3 cho thấy phần đó.

**Boltz-2 kết hợp với mạng học sâu thế nào, ba câu.** (1) ESM-2 và Boltz-2 **đóng băng**: chạy một lần cho mỗi protein, lưu đặc trưng, không học gì từ nhãn của bạn. (2) Mạng học sâu chỉ là phần nhỏ phía sau (C3: 115.907 tham số), nhận đặc trưng như đầu vào. (3) Mọi thứ Boltz-2 thấy về một protein là chuỗi và ligand mẫu, không phải đáp án.

**State: không dùng** (bạn bỏ ngày 2026-11-24). C3 không nhận state và không dùng template theo state. Boltz-2 tự dựng hình dạng của kinase, nên `s`, `z` và contact không đại diện state nào cụ thể (bài KinConfBench báo Boltz-2 đoán đúng state khoảng 60 đến 80% và hay trôi về trạng thái không ligand).

## 7. Mô hình chính (C3) và các ứng viên

**Sơ đồ khối** (N residue của một protein, trong vùng chuỗi đã chọn):

```
chuỗi
 ├─ ESM-2 650M (đóng băng) ── E: N×1280 ── Linear 1280→64 + LayerNorm ───────────┐
 ├─ Boltz-2, không ligand (đóng băng) ── s: N×c_s ── Linear →32 + LN ──┐          │ trộn có cổng theo từng residue
 │                                  └─ z: N×N×c_z → trung bình hàng, cột, đường chéo → Linear →32 + LN ┘  (modality dropout khi train) → h: N×64
 ├─ [cửa B] Boltz-2 + ligand mẫu ── tần suất chạm N×2 (ngoài khe ATP, ở khe ATP) ── Linear 2→64 ── cộng vào h
 └─ [tùy chọn] mặt nạ khe ATP N×1 ── Embedding 1→64 ── cộng vào h
h ──► mlp_head (64→64→1) ──► logit_i ──► p_i = sigmoid
mất mát = BCE có trọng số lớp dương
```

**Bảng hình dạng tensor (C3):**

| Khối | Vào | Ra |
|---|---|---|
| ESM-2 (đóng băng) | chuỗi, N | E: N × 1280 |
| `proj_esm` + LN | E | e: N × 64 |
| Boltz-2 `s` (đóng băng) | chuỗi | S: N × c_s |
| `proj_s` + LN | S | s': N × 32 |
| tóm tắt `z` | Z: N × N × c_z | [hàng ‖ cột ‖ đường chéo]: N × 3 c_z |
| `proj_zsum` + LN | N × 3 c_z | z': N × 32 |
| `lift_s`, `lift_z` | s', z' | N × 64 mỗi nhánh |
| `gate` | [e ‖ s' ‖ z'] (N × 128) | g: N × 2 (sigmoid) |
| trộn | e, lift_s, lift_z, g | h = e + g₁·lift_s + g₂·lift_z: N × 64 |
| nhánh B | contact N × 2, mặt nạ N × 1 | cộng N × 64 vào h |
| `mlp_head` | h | logit: N × 1 |

**Cách huấn luyện (mặc định đề xuất):** AdamW, lr 1e-3, weight decay 1e-2; mỗi lượt 8 protein có mặt nạ đệm; tối đa 100 epoch, dừng sớm theo AUPR trên validation; trọng số lớp dương theo tỉ lệ âm trên dương của phần train; modality dropout cho nhánh Boltz-2 (tỉ lệ là siêu tham số); ngưỡng chọn trên validation bằng cực đại F1; **5 fold theo cụm × 1 seed** (đã chốt 2026-11-24; 5 lần huấn luyện mỗi nhánh; thêm seed sau nếu cần), mỗi protein được chấm một lần ở fold của nó, báo độ lệch giữa fold (độ lệch giữa seed chưa đo); ESM-2 và Boltz-2 không tinh chỉnh.

**Chuỗi đầy đủ và nhánh Boltz-2 bị thiếu (mặc định).** ESM-2: cửa sổ trượt như mục 6. Boltz-2: chạy trên chuỗi đầy đủ nếu vừa 16 GB (giới hạn do M3 đo); protein vượt giới hạn có `s'` và `z'` đặt bằng 0 và cờ `m` = 1 (thiếu Boltz-2), cờ đi qua Linear 1→64 (thêm 128 tham số) và vào cổng; modality dropout lúc train dùng cùng cơ chế nên mạng đã gặp trường hợp thiếu. Báo số protein thiếu Boltz-2 ở mỗi fold; điểm của A1 và A2 báo cả trên toàn bộ dự đoán out-of-fold lẫn trên tập con protein có đủ Boltz-2, để so với A0 trên cùng tập con.

**Ứng viên và liên hệ với các nhánh của `03`:** C0 và C1 là nền A0 (C1 là bản chính của A0; C0 là mức sàn tuyến tính); C2 = A1 (cửa A); C3 = A2 (cửa B, gồm ligand mẫu ở khe ATP làm đối chứng của H2).

## 7b. Mạng học sâu của mô hình chính là gì

**Trả lời thẳng.** C3 là một **MLP theo từng residue** (mạng truyền thẳng nhiều lớp) có thêm một cổng trộn ESM-2 với Boltz-2. Nó **không** phải MCNN và **không** phải GNN: mạng chấm điểm từng residue riêng lẻ, không nhìn residue bên cạnh. Ngữ cảnh đã nằm sẵn trong vector đi vào, vì ESM-2 và Boltz-2 đã đọc cả chuỗi trước khi vào mạng.

**Quyết định (2026-11-24).** Giữ C3 (MLP) làm mô hình chính; **tạm bỏ** việc đổi nền mạng. Các nền mạng khác ghi lại để dùng khi bạn muốn đổi (số tham số tính bằng `param_count.py`, so với 2.597 residue dương và 117 protein của toàn tập):

| Nền mạng (để sau) | Mạng nhìn thấy gì | Tham số thêm vào C3 | Tổng |
|---|---|---|---|
| MCNN | cửa sổ 4, 8, 16 residue dọc chuỗi chạy song song rồi gộp | 127.360 (1 khối, rộng 64) | 243.267 |
| GNN | nút = residue, cạnh = cặp residue gần nhau trong không gian 3D của cấu trúc Boltz-2; cần tọa độ | 27.520 (2 lớp kiểu GATv2, rộng 64, đặc trưng cạnh 16) | 143.427 |
| Attention thiên lệch từ `z` | mọi residue nhìn mọi residue | 67.720 | 183.627 |

**Nguyên tắc khi đổi:** nền phải là **cùng mạng, chỉ bỏ phần Boltz-2**, để hiệu số chỉ do Boltz-2 (nền khớp: MLP 86.337 tham số; MCNN 213.697; GNN với đồ thị từ contact do ESM-2 đoán 113.857; attention không thiên lệch 153.025). Bộ mã hóa nền vẫn là ESM-2 650M.

**Đo trên nhãn (không phải dự đoán), đo lại 2026-11-24 trên nhãn gộp của 117 protein.** Residue dương xếp thành cụm dọc chuỗi: 92% residue dương có ít nhất một residue dương khác trong ±4 vị trí (nếu giữ số dương của từng protein rồi đặt ngẫu nhiên thì khoảng 49%); trong ±16: 97% (khoảng 75%). Số ngẫu nhiên được tính theo từng protein (giữ số dương mỗi protein) nên cao hơn số "khoảng 18%" của bản 1, vốn dùng tỉ lệ dương toàn cục của tập train cũ; hai cách tính không so trực tiếp được. Điều này **chưa** nói một khối đọc hàng xóm giúp được điểm. Cụm trong không gian 3D chưa đo (cần tọa độ).

## 8. Thí nghiệm, điều khiển và kiểm tra ghi nhớ

Các thí nghiệm E0 (sàn và nền), E1 (cửa A), E2 (cửa B) có bảng riêng trong `03` mục 6.

**Điều khiển cho cách thiết kế này** (thêm vào NC-RANDOM, NC-SHUFFLE của `03`; NC-LABEL-PERM đã bỏ 2026-11-24):
- **NC-RANDOM và NC-SHUFFLE:** như `03` (nhiễu cùng kích thước và thống kê; xáo giữa các residue trong protein), áp cho cả nhánh `s`, `z` và contact ligand mẫu.
- **NC-MASK-SHUFFLE:** mặt nạ khe ATP xáo trộn giữa các residue trong cùng protein (kiểm xem mặt nạ có mang thông tin thật).
- **NC-BOLTZ-OFF-AT-TEST:** huấn luyện có nhánh Boltz-2 nhưng tắt nhánh khi chấm fold ngoài (kiểm mức phụ thuộc).
- **Kiểm ghi nhớ (mẫu C7 của skill): không còn.** Bản 1 so hiệu số C2 trừ C1 trên validation (nhãn từ cấu trúc Boltz-2 đã thấy) với test (cấu trúc chưa thấy). Bạn bỏ hẳn lát cắt thời gian (2026-11-24), nên không còn phần dữ liệu nào "Boltz-2 chưa thấy"; **không phép đo nào trong dữ liệu này tách được ghi nhớ khỏi thông tin thật**. Mọi hiệu số của nhánh Boltz-2 ghi là mô tả và có thể gồm ghi nhớ. Muốn kiểm lại cần dữ liệu mới (ví dụ cấu trúc phát hành sau mốc huấn luyện của Boltz-2 và sau cả bộ dữ liệu này) hoặc một lát cắt thời gian; hiện **không có** (`09_` mục 4a: AlloSet không có dữ liệu sau 2024-04-03).

## 9. Kiểm thử tự động (đặc tả ở đây, dự án chạy)

1. Hình dạng: mọi khối đúng bảng ở mục 7 với N khác nhau (298, 626, 1.911, 7.158).
2. Mặt nạ đệm: kết quả của một protein không đổi khi ghép thêm protein khác vào cùng lượt.
3. Không rò rỉ: mỗi UniProt nằm trong đúng một fold ngoài; với mỗi fold ngoài, không protein train hoặc validation nào cùng cụm với protein được chấm theo luật full (cụm từ `hits.tsv` đầy đủ); mỗi cụm nằm trong đúng một fold ngoài. `scripts/dataset_audit.py split` kiểm phần mã protein và cụm khi bảng có cột cụm.
4. Khóa đệm: đặc trưng của hai chuỗi khác nhau không bao giờ trùng khóa; đổi phiên bản hoặc cài đặt Boltz-2 thì khóa đổi.
5. Không đặc trưng nào dẫn xuất từ nhãn, từ ligand hay từ cấu trúc của protein đang được chấm.
6. Chạy thử trên dữ liệu tổng hợp có tín hiệu cài sẵn: mô hình học được tín hiệu đó.
7. Số tham số khớp bảng ở mục 4 (`param_count.py`).
8. Cửa sổ trượt: với N ≤ 1.022 embedding bằng chạy một lượt; với N lớn, hai cửa sổ cùng phủ một residue cho embedding không lệch xa nhau ở chỗ nối (đo độ lệch, ghi lại).
9. Cờ thiếu Boltz-2 bằng 1 đúng với các protein vượt giới hạn của M3 và chỉ với chúng; với cờ bằng 1 thì đầu ra không phụ thuộc vào `s'`, `z'`.

## 10. Rủi ro và cách giải thích đối thủ

- **Dung lượng so với dữ liệu:** 2.597 residue dương trong 117 protein (khoảng 80% mỗi lần huấn luyện); C3 có 44,6 tham số mỗi residue dương toàn tập (55,8 ở phần train). Thang bước lên và các điều khiển nhằm thấy điều này, không loại trừ nó.
- **Tín hiệu chuỗi có thể lấn át:** hai bài (hybrid pLM+GNN; ChemRxiv 2026) báo ở abstract rằng khi đã có pLM thì phần cấu trúc đóng góp ít hoặc không phân biệt được. Đây là cùng câu hỏi với H1R-null, chưa phải dự đoán cho dữ liệu này.
- **Ghi nhớ, không kiểm được nữa:** đặc trưng Boltz-2 có thể mang chỗ gắn mà Boltz-2 đã thấy (nhãn từ cấu trúc trước 2023-06-01, và ít nhất 96/103 protein đã đo có cấu trúc trước mốc). Vì đã bỏ lát cắt thời gian, mạng có thể dựa vào điều này ở mọi fold và điểm out-of-fold không cho biết đó là thông tin tổng quát hay ghi nhớ.
- **State của cấu trúc apo do Boltz-2 dựng có thể sai** (KinConfBench), nên `z` và tọa độ không đại diện state nào cụ thể.
- **Nhãn:** gồm phụ gia kết tinh; nhãn 0 gồm "chưa ai thấy"; ở nhãn sau 2023-06-01 (cách cũ) 11 trong 39 protein chỉ có bằng chứng phụ gia hoặc mảnh nhỏ; trên nhãn gộp mọi ngày chưa đo.
- **Họ hàng ở vùng kinase vẫn còn** giữa các fold (cách chia cũ: 34 trong 39 protein test; cách mới chưa đo), nên điểm không nói về kinase khác họ.
- **Điểm gộp bị vài protein chi phối:** protein có nhiều dương (đến 176) có trọng số lớn trong micro AUPR; báo cả macro theo protein. **Fold 0 là cụm lớn nhất một mình** (11 protein, 690 dương, tỉ lệ dương 0,167; gồm các kinase nghiên cứu nhiều như CDK2, CSNK2A2, P38A): nó chiếm 27% số dương của micro AUPR gộp, và mô hình của fold 0 không thấy cụm này khi huấn luyện; điểm của fold 0 không so trực tiếp với fold khác. **Chạy 1 seed:** không đo được độ lệch giữa seed, nên mọi hiệu số chỉ là gợi ý.
- **Chiều dài (chuỗi đầy đủ):** ESM-2 giới hạn khoảng 1.022 residue mỗi lượt nên 23 protein cần cửa sổ trượt, và embedding ở chỗ nối cửa sổ có thể kém ổn định; 128 trong 2.597 residue dương nằm trên vị trí 1.022. Boltz-2 chưa đo: protein quá dài sẽ thiếu đặc trưng Boltz-2, và nếu thiếu tập trung ở một số fold thì các fold đó khác nhau về mức dùng Boltz-2.
- **Validation nhỏ:** 13 protein, 131 residue dương; ngưỡng chọn trên đó không ổn định.

## 11. Quyết định để trống (của bạn), kèm mặc định mình đề xuất

0. **Cách chia (mới, 2026-11-24): đã chốt** bỏ mốc thời gian và lát cắt; luật cụm full 0,30; K = 5; validation = phần có số dương gần 20% của phần còn lại (`dataset_v2/c4_split_k5.tsv`, `tools/c4_split_k5.py`). Còn mở: cụm lớn nhất (27% số dương) nằm một mình ở fold 0 hay xử lý khác; chưa huấn luyện.
1. **Vùng chuỗi đầu vào: đã chọn chuỗi UniProt đầy đủ (2026-11-24)** thay cho mặc định "vùng kinase" mình đề xuất; hệ quả ở mục 6, 7, 9, 10.
2. **Mô hình chính:** C3 với nền mạng **MLP**, bạn chọn ngày 2026-11-24; việc đổi nền mạng (MCNN, GNN, attention) tạm bỏ.
3. **Mặt nạ khe ATP:** mặc định không có nguồn thứ hai; kênh contact của ligand mẫu **ở khe ATP** (mục 6b) đóng vai mặt nạ. Embedding mặt nạ riêng trong bảng tham số (128 tham số) có thể bỏ.
4. **Hàm mất mát:** BCE có trọng số (mặc định) hay focal loss.
5. **Cách tóm tắt `z`:** trung bình hàng, cột, đường chéo (mặc định) hay N-mode SVD.
6. **Lưu `z`:** lưu toàn bộ không hợp lý (khoảng 33 GB ở fp16 cho 117 protein; phép tính). Mặc định: chỉ lưu tóm tắt; chờ M3.
7. **AlphaFold 2 thay Boltz-2:** để sau (mặc định).
8. **Số seed: chạy 1 seed trước (bạn chốt 2026-11-24)**; còn mở nghĩa của "lớn hơn" và ngưỡng, chốt trước khi chạy.
9. **Giáo sư đọc câu theo cách (a), (b) hay (c)**; rival của riêng bạn.
10. **Mảnh ligand của cửa B** (kiểu CAFE đã chọn ngày 2026-11-24): chưa chọn mảnh nào. Toàn văn CAFE không có một mảnh chuẩn (dùng thư viện, 10 mẫu mỗi mảnh mỗi điều kiện). Mặc định đề xuất: một bảng nhỏ gồm M mảnh cố định lấy từ thư viện thương mại độc lập (không cắt từ ligand của cấu trúc nào trong tập nhãn), 3 mẫu mỗi lần chạy (bạn chốt 2026-11-24; trước đó đề xuất 10); M = 3 (bạn chốt 2026-11-24). Số lần gọi Boltz-2 = 94 protein chạy được × M × 2 điều kiện = 188 × M (không giới hạn độ dài từ 2026-11-24: chạy cả 117; 23 protein dài hơn 1.000 residue có thể lỗi và khi đó nhận cờ sau khi chạy; M3b: một lần gọi cho 3 mẫu chạy được, 214,5 s với 536 residue).

## 12. Không hứa

- Không nói thêm Boltz-2 làm điểm tốt hơn; mọi ô kết quả "chưa đo". **Dù có cải thiện, không nói đó là thông tin thật của Boltz-2:** không còn dữ liệu "Boltz-2 chưa thấy" để tách ghi nhớ (bạn bỏ lát cắt, 2026-11-24).
- Không nói mô hình tìm được chỗ gắn **mới** cho thuốc chưa điều chế (U3): điểm đo trên dữ liệu cũ chỉ cho biết tìm lại được các chỗ đã biết trên protein mô hình chưa học; chỗ chưa có thuốc được ghi 0 nên bị tính sai.
- Không nói residue được dự đoán là "chỗ thuốc gắn được" (nhãn gồm phụ gia).
- Không nói mô hình khái quát cho kinase khác họ (D2).
- Không nói bất kỳ cải thiện nào đến từ vật lý gắn kết thay vì từ chuỗi, ghi nhớ hay dung lượng.
