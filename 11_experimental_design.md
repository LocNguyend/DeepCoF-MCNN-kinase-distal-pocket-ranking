# 11. Thiết kế thí nghiệm (experimental design) để bắt đầu chạy (bản nháp 4, 2026-11-24)

**Cập nhật 2026-11-26:** mô hình chính đổi sang DeepCoF-MCNN và có thêm các mô hình MCNN (6 mô hình, cặp khớp, so sánh khai báo đã chốt ở `16_model_design_mcnn.md` mục 5); bảng thí nghiệm E0 đến E3 và số mô hình, số lần chạy ở file này chưa được viết lại theo đó, và dữ liệu là 58 protein chứ không phải 117.

Trạng thái: **nháp cho người chịu trách nhiệm**. **E0 đã chạy (2026-11-24, mục 3); các thí nghiệm còn lại chưa chạy**: mọi ô điểm ngoài E0 là "chưa đo". Soạn theo skill `my-experimental-design` (nhất là `references/many_conditions_one_study.md`), dựa trên các thí nghiệm cũ E0 đến E3 của `03_new_topic.md` và phương pháp của `10_methodology_3d_fragments.md`. Người soạn: Claude (AI), không độc lập. Lịch chạy: `tools/e_schedule.py` → `experiments/run_schedule.csv`.

**Bản 2 khác bản 1 (theo ý bạn, 2026-11-24):**
1. **Bỏ thí nghiệm graph attention** (E5 cũ) và **bỏ thí nghiệm giai thừa 2³** (E6 cũ). Mỗi bảng đặc trưng (S, G, Q) được thử riêng, không đọc tương tác. Đánh số lại E0 đến E5.
2. **Không tính hiệu số.** Mỗi nhánh chỉ ghi các số đo của nó; so sánh là đặt các hàng cạnh nhau trong cùng một bảng. (Cập nhật 2026-11-24, theo ý bạn: danh sách bốn so sánh khai báo được đưa lại ở mục 4, vẫn không kiểm định.) Bỏ danh sách so sánh khai báo của bản 2, bỏ tiêu chí "có khác" và bỏ sàn nhiễu khỏi phần phân tích.
3. **Báo cả micro và macro** (như các bài báo trước, mục 2).
4. **Bỏ hẳn AlloSet (2026-11-24).** AlloSet là tập con của dữ liệu của ta nên không độc lập; làm tập giữ ra từ nó thì train chỉ còn 39 protein. Bạn chọn bỏ. Các file AlloSet được chuyển sang `archive_alloset_2026-11-24/` (không xóa). Thí nghiệm đánh số E0 đến E5: E3 hình học, E4 thang số mảnh M, E5 nguồn AlphaFold DB.

## 0. Tóm tắt

- Đơn vị chấm là **protein** (117), nằm trong **81 cụm độc lập**. Khối là **5 fold ngoài**; mọi nhánh chạy trên cả 5 fold (so cặp, cùng protein).
- **Sáu thí nghiệm có tên** (E0 đến E5), mỗi cái một câu hỏi, một bảng riêng. **35 lần huấn luyện cốt lõi** (7 nhánh × 5 fold, 1 seed), cộng 10 lần chấm không huấn luyện; **40 lần huấn luyện có điều kiện** (E4, E5). Tổng 85 dòng trong lịch (các điều khiển nhiễu, xáo, tắt và sàn amino-acid BL-AA đã bị xóa khỏi kế hoạch ngày 2026-11-24).
- **E0 đã chạy (2026-11-24)**: nhánh nền ESM-2 `Main-noSGQ` (mục 3). Phần còn lại đợi đặc trưng đóng băng của Boltz-2 (mục 7).

## 1. Câu hỏi, đơn vị, khối

| Mục | Quyết định |
|---|---|
| Câu hỏi chung | Mô hình đọc chuỗi kinase, và đặc trưng đóng băng từ Boltz-2 (S, G, Q), xếp residue chạm ligand ngoài khe ATP ra sao trên cụm chuỗi chưa học? Điểm của từng nhánh là bao nhiêu? |
| Nhánh không được "gán" cho protein | mọi nhánh chạy trên mọi protein; cái được ngẫu nhiên hóa là **thứ tự chạy** (mục 5) |
| Đơn vị độc lập | **cụm chuỗi** (81, luật full 0,30): protein cùng cụm không độc lập; residue càng không |
| Khối | 5 fold ngoài (`dataset_v2/c4_split_k5.tsv`); fold 0 là cụm C001 một mình (tỉ lệ dương 0,167) |
| Bản lặp | **1 seed** (bạn chốt); độ lệch giữa seed chưa đo |
| Cỡ mẫu | cố định bởi dữ liệu (117 protein, 81 cụm); không tính công suất |

**Chữ viết tắt:** S = `s` và tóm tắt `z` của Boltz-2 (cửa A); G = hình học từ cấu trúc apo (`10_` mục 3); Q = tần suất chạm của M mảnh ligand (cửa B, `10_` mục 5).

## 2. Thước đo: micro hay macro (các bài báo dùng gì)

**Các bài báo cùng bài toán báo cả hai:**
- **Riedlová và cs. (JCTC 2026)**, dữ liệu KinCoRe giống của ta: báo cả micro (residue của mọi chain nối vào một danh sách trước khi tính) và macro (tính riêng từng chain rồi lấy trung bình, kèm nửa khoảng tứ phân vị IQR/2); đường cong PR và ROC của họ là micro.
- **Gatlin và cs. (Protein Sci 2026)**, cùng nhóm bài toán: cũng dùng cả hai ("micro toàn cục, macro theo từng cấu trúc") để xử lý mất cân bằng lớp và tính không đồng nhất giữa các cấu trúc; báo cáo macro bằng trung vị và IQR.
- **Hướng dẫn của thầy Ou (2026):** thước chính là **AUPRC macro theo protein**, luôn kèm tỉ lệ dương; thước phụ gồm MCC ở ngưỡng chọn trên validation, độ chính xác và độ phủ, phân bố theo protein.
- **zPocket (arXiv 2610.17696):** AUPRC theo từng mục tiêu (mức đọc A+, qua agent); không rõ có báo micro.

Mức đọc: hai bài đầu qua bản toàn văn đổi sang markdown trong `data/processed/literature_md/`; hướng dẫn của thầy Ou qua bản đổi sang markdown; zPocket mức A+.

**Quyết định (theo ý bạn, "dùng cả hai"):** báo cả hai. Thước chính là **macro**, khớp hướng dẫn của thầy Ou; micro làm thước thứ hai, khớp hai bài cùng bài toán. Hai điều cần ghi:
- **Micro của ta gộp dự đoán của 5 mô hình khác nhau** (mỗi fold một mô hình), còn hai bài kia chỉ có một mô hình. Điểm của các mô hình khác nhau chưa chắc cùng thang; vì vậy ta báo thêm **micro AUPR riêng từng fold** (bảng ở mục 6).
- Macro ta báo theo **protein** và theo **cụm** (trung bình trong cụm rồi giữa các cụm), vì protein cùng cụm không độc lập.

**Các số đo mỗi nhánh:** macro AUPR theo cụm; macro AUPR theo protein; micro AUPR; AUROC (micro); luôn kèm tỉ lệ dương và mức ngẫu nhiên: micro AUPR 0,029, macro AUPR theo protein 0,057, macro AUPR theo cụm 0,043, AUROC 0,5 (đo bằng điểm ngẫu nhiên có hạt giống 2026 qua `tools/report_metrics.py`). Không dùng bootstrap, không dùng "lift" (quy ước dự án).

## 3. Các thí nghiệm

Mỗi nhánh thuộc một hoặc nhiều thí nghiệm và **được huấn luyện và chấm đúng một lần** (`Main` nằm trong E1 đến E5). **Không tính hiệu số:** mỗi bảng chỉ ghi số của từng nhánh (một số mỗi ô). Chú thích về thước đo (out-of-fold, 117 protein, tỉ lệ dương 0,029) chỉ nêu ở đây một lần. Mọi bảng dùng bốn cột như E0.

**Tên nhánh.** Mọi nhánh mang tiền tố `Main` (ESM-2 + S + G + Q, nền MLP có cổng, M = 3 mảnh, bạn chốt 2026-11-24). `-noX` bỏ công tắc X (số hạng bằng 0; bỏ hai công tắc thì mang hai nhãn); `Map-c0`, `Map-c1`: bản đồ Q chấm thô, không huấn luyện; **Đổi tên:** A0 = `Main-noSGQ`; A1 = `Main-noGQ`.

### E0. Nền ESM-2 (H0)

**Câu hỏi.** Chỉ đọc chuỗi đạt điểm bao nhiêu, cạnh mức ngẫu nhiên?
**Nhánh:** `Main-noSGQ` (ESM-2 một mình; nhánh nền của các thí nghiệm sau). (Nhánh nhãn xáo đã bỏ khỏi E0 theo ý bạn.)
(Sàn amino-acid `BL-AA` đã bỏ khỏi kế hoạch theo ý bạn, 2026-11-24; số đo của nó vẫn còn trong `experiments/report_E0.md` làm ghi chép.)

| Nhánh | macro AUPR theo cụm | macro AUPR theo protein | micro AUPR | AUROC |
|---|---|---|---|---|
| mức ngẫu nhiên (đo) | 0,043 | 0,057 | 0,029 | 0,5 |
| Main-noSGQ | 0,154 | 0,166 | 0,096 | 0,795 |

**Kết quả E0 (đo 2026-11-24 trên server; một lần chạy, 1 seed, 5 fold; chi tiết `experiments/report_E0.md`, `experiments/E0_provenance.txt`).** Micro AUPR theo từng fold ngoài (fold 0 đến 4): Main-noSGQ 0,253; 0,086; 0,104; 0,082; 0,083. Micro AUPR bỏ fold 0: Main-noSGQ 0,078 (mức ngẫu nhiên 0,023). Tỉ lệ dương của fold 0 là 0,167; của các fold 1 đến 4 từ 0,018 đến 0,025.

**Điều cần đọc kỹ ở bảng E0:**
- **Nhánh nhãn xáo (`Main-noSGQ-LabelPerm`) đã bỏ khỏi E0 theo ý bạn (2026-11-24).** Nó đã chạy một lần trước khi bị bỏ; số đo của nó vẫn còn trong `experiments/report_E0.md` làm ghi chép lịch sử (micro AUPR 0,044; AUROC 0,668, cao hơn mức ngẫu nhiên 0,505; nguyên nhân chưa tìm hiểu). Nó không còn trong kế hoạch, bảng hay lịch.
- Các hàng khác trong E1 đến E4 dùng cùng số của `Main-noSGQ` làm tham chiếu (không chạy lại).

### E1. Cửa A: `s` và tóm tắt `z` của Boltz-2 (S)

**Câu hỏi.** Điểm của nhánh có S là bao nhiêu, khi S thật, khi S bị thay bằng nhiễu hoặc xáo?
**Nhánh:** `Main-noSGQ`, `Main-noGQ` (chỉ S), `Main`.

| Nhánh | macro AUPR theo cụm | macro AUPR theo protein | micro AUPR | AUROC |
|---|---|---|---|---|
| Main-noSGQ | 0,154 | 0,166 | 0,096 | 0,795 |
| Main-noGQ | chưa đo | chưa đo | chưa đo | chưa đo |
| Main | chưa đo | chưa đo | chưa đo | chưa đo |

### E2. Cửa B: M mảnh ligand (Q)

**Câu hỏi.** Điểm của nhánh có Q là bao nhiêu; điều kiện có ADP và không ADP cho điểm ra sao; bản đồ Q thô (không huấn luyện) đạt bao nhiêu?
**Nhánh:** `Main-noSGQ`, `Main-noSG` (chỉ Q), `Main`, `Main-Qc0only`, `Main-Qc1only`, và hai bản đồ thô `Map-c0`, `Map-c1` (AUPR theo residue của bản đồ trên 117 protein).
**Đo thêm (không phải nhánh huấn luyện):** NC-REPEAT: chạy lại cùng mảnh với hạt giống khác trên 3 protein (pilot M3) để biết độ ồn của chính phép dựng; tỉ lệ ADP thật sự nằm ở khe ATP trong điều kiện có ADP.

| Nhánh | macro AUPR theo cụm | macro AUPR theo protein | micro AUPR | AUROC |
|---|---|---|---|---|
| Map-c0 | chưa đo | chưa đo | chưa đo | chưa đo |
| Map-c1 | chưa đo | chưa đo | chưa đo | chưa đo |
| Main-noSGQ | 0,154 | 0,166 | 0,096 | 0,795 |
| Main-noSG | chưa đo | chưa đo | chưa đo | chưa đo |
| Main-Qc0only | chưa đo | chưa đo | chưa đo | chưa đo |
| Main-Qc1only | chưa đo | chưa đo | chưa đo | chưa đo |
| Main | chưa đo | chưa đo | chưa đo | chưa đo |

### E3. Hình học 3D từ cấu trúc apo (G)

**Câu hỏi.** Điểm của nhánh có G là bao nhiêu, khi G thật, nhiễu, xáo?
**Nhánh:** `Main-noSGQ`, `Main-noSQ` (chỉ G), `Main`. Tách một đặc trưng của G (khoảng cách khe ATP) chưa đưa vào lịch vì phụ thuộc bộ tìm neo khe ATP chưa viết.

| Nhánh | macro AUPR theo cụm | macro AUPR theo protein | micro AUPR | AUROC |
|---|---|---|---|---|
| Main-noSGQ | 0,154 | 0,166 | 0,096 | 0,795 |
| Main-noSQ | chưa đo | chưa đo | chưa đo | chưa đo |
| Main | chưa đo | chưa đo | chưa đo | chưa đo |

### E4. Thang số mảnh M (có điều kiện)

**Câu hỏi.** Điểm thay đổi ra sao khi dùng 1, 2, 3 hoặc 10 mảnh? **Có điều kiện:** cần Boltz-2 chạy M = 10 cho 94 protein chạy được (1.880 lần gọi với 3 mẫu, khoảng 145 giờ GPU ngoại suy), chỉ làm nếu M3 cho phép; các tập M nhỏ lấy ngẫu nhiên từ 10 mảnh, ba lần bốc (a, b, c) cho M = 1 và M = 2.
**Nhánh (cập nhật 2026-11-24, sau khi chốt M = 3):** `Main-M1a`, `Main-M1b`, `Main-M1c` là từng mảnh một trong 3 mảnh; `Main-M2a`, `Main-M2b`, `Main-M2c` là từng cặp mảnh; `Main` dùng cả 3 mảnh. Các tập con này lấy từ chính 3 mảnh đã chạy nên **không cần gọi Boltz-2 thêm**; chỉ còn `Main-M10` (cần thêm 7 mảnh, khoảng 99 giờ GPU ngoại suy) là có điều kiện. Vì vậy phần M1 và M2 của E4 có thể chuyển vào lõi (khoảng 30 lần huấn luyện thêm); **bạn quyết**, lịch chạy chưa đổi. Bảng cùng bốn cột, tám hàng, "chưa đo".

### E5. Nguồn 3D khác: AlphaFold DB (có điều kiện)

**Câu hỏi.** Điểm của nhánh có G khi G tính từ cấu trúc AlphaFold DB thay cho Boltz-2? **Có điều kiện:** cần tải cấu trúc AlphaFold DB (phép riêng, giấy phép chưa kiểm).
**Nhánh:** `Main` và `Main-AFDB`. Bảng hai hàng, bốn cột, "chưa đo".

## 4. Cách báo cáo (không tính hiệu số)

- **Bốn so sánh khai báo (2026-11-24, theo ý bạn; báo cáo trước, theo thứ tự, chỉ đặt số cạnh nhau, không kiểm định, không khoảng tin cậy, không hiệu chỉnh vì không có kiểm định):** C1 `Main` với `Main-noSGQ`; C2, C3, C4 `Main-noGQ`, `Main-noSQ`, `Main-noSG` mỗi cái với `Main-noSGQ`. Câu hỏi 1 (ESM-2 một mình xếp hạng ra sao) không có so sánh khai báo: trả lời bằng điểm của `Main-noSGQ` cạnh mức ngẫu nhiên. Mọi so sánh khác là thăm dò. Cập nhật 2026-11-24: bạn bỏ các điều khiển nhiễu, xáo, tắt (`-randX`, `-shufX`, `-offX`) và sàn amino-acid `BL-AA` khỏi bài, nên bỏ so sánh với sàn và C6 đến C8; các nhánh này đã bị xóa khỏi kế hoạch, bảng và lịch chạy.
- Mỗi thí nghiệm một bảng, một số mỗi ô, như mục 3. **Hai nhánh được so bằng cách đặt hàng cạnh nhau**; mình không tính hiệu số và không kết luận "có khác" hay "không khác". Nếu sau này muốn kết luận thì cần một quy tắc đặt trước khi thấy số.
- Một bảng bổ sung (phụ lục) cho mọi nhánh đã chạy: micro AUPR riêng từng fold:

| Nhánh | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 |
|---|---|---|---|---|---|
| (mỗi nhánh một hàng) | chưa đo | chưa đo | chưa đo | chưa đo | chưa đo |

- Mỗi bảng ghi rõ có hay không **fold 0**: fold 0 là cụm C001 đứng một mình, tỉ lệ dương 0,167, chiếm 27% số dương; bảng phụ lục cho phép đọc kết quả không có nó.
- Không khoảng tin cậy ở mức residue, không bootstrap. Chỉ 1 seed nên chưa có độ lệch giữa các lần huấn luyện.

## 5. Ngẫu nhiên hóa và lịch chạy

- Cái được ngẫu nhiên hóa là **thứ tự chạy**: trong mỗi khối (giai đoạn, fold ngoài) thứ tự các nhánh là một hoán vị ngẫu nhiên có hạt giống (2026), để không nhánh nào luôn chạy trước hay sau (GPU nóng lên, bộ nhớ đệm, giờ trong ngày).
- **Lịch:** `experiments/run_schedule.csv`: **85 dòng** (17 nhánh × 5 fold), tất cả "not run". Giai đoạn 0: 5 huấn luyện; giai đoạn 1: 10 huấn luyện; giai đoạn 2: 20 huấn luyện + 10 chấm không huấn luyện; giai đoạn 3 (có điều kiện): 40 huấn luyện. **Huấn luyện cốt lõi: 35.**
- Một seed huấn luyện (2026) cho mọi nhánh, cùng thứ tự nạp dữ liệu.
- Phải ghi lại: phiên bản Python và thư viện, tệp đặc trưng đóng băng kèm băm, hạt giống, lịch đã chạy. Chưa ghi vì chưa chạy.

## 6. Chống nhân bản giả

- Residue không phải bản lặp (90.570 residue trong 117 protein); protein cùng cụm không độc lập, nên macro theo cụm có mặt cạnh macro theo protein.
- `tools/report_metrics.py` tính macro theo protein và theo cụm cạnh micro (selftest ok).

## 7. Thứ tự chạy và điều kiện

| Giai đoạn | Nhánh | Cần có | Phụ thuộc (`10_` mục 8) |
|---|---|---|---|
| **0 (đã chạy 2026-11-24)** | Main-noSGQ | đặc trưng ESM-2 650M của 117 chuỗi | ESM-2 (có sẵn trong cache HF trên server theo ghi chú cũ; máy này có GPU nhưng chưa kiểm có trọng số ESM-2) |
| 1 | Main-noGQ, Main-noSQ | `s`, `z` tóm tắt, hình học từ Boltz-2 apo | S0, S1 (M3), S4 |
| 2 | các nhánh còn lại của E1, E2, E3 | thêm Q: M mảnh × 2 điều kiện | S2, S3, S6 |
| 3 (có điều kiện) | E4, E5 | M = 10; cấu trúc AlphaFold DB | quyết định sau M3 và phép tải |

**Cổng trước mỗi giai đoạn:** kiểm hình dạng, mặt nạ, không rò rỉ giữa fold, băm đặc trưng (`07` mục 9); giai đoạn 1 và 2 thêm kiểm số token bằng N và tỉ lệ ADP ở khe ATP. Mọi bước ghi lên server hoặc tải cần phép riêng của bạn.

## 8. Việc cần làm trước khi chạy (công cụ chưa có)

1. **Công cụ chấm đã có:** `tools/report_metrics.py` (selftest ok; macro theo cụm, macro theo protein, micro, AUROC, micro theo fold, micro bỏ fold 0).
2. **BL-AA: đã bỏ khỏi kế hoạch (2026-11-24).** Mã `tools/e0_blaa.py` và `experiments/pred/BL-AA.tsv` đã xóa khỏi dự án (2026-11-24); số đo còn trong `experiments/report_E0.md` làm ghi chép.
3. **Bộ huấn luyện A0: xong và đã chạy trên server (2026-11-24).** `tools/e0_train.py` (công thức `07` mục 7; 86.337 tham số) và `tools/e0_embed.py`; selftest đạt cả ở máy này lẫn ở server (cùng số). Trên server (conda env `esm_env`, RTX 4060 Ti, ESM-2 650M trong cache Hugging Face): trích đặc trưng 117 protein trong 11 giây (1280 chiều, không giá trị vô hạn), huấn luyện 5 fold × 1 seed mỗi nhánh trong khoảng 10 giây. Chi tiết, băm và phiên bản: `experiments/E0_provenance.txt`.
4. **Kiểm self-test** theo `07` mục 9: đã có cho hình dạng, tham số, độ bất biến theo lô và tín hiệu cài sẵn (`e0_train.py`), cửa sổ (`e0_embed.py`), chấm điểm (`report_metrics.py`); còn thiếu: kiểm không rò rỉ giữa fold trên đặc trưng thật và băm bộ đệm (sẽ có trong `manifest.tsv`).

## 9. Rủi ro

- **Một seed:** không đo được độ lệch giữa seed; hai hàng cạnh nhau có thể khác chỉ do ngẫu nhiên huấn luyện.
- **Cụm lớn (27% số dương) đứng một mình ở fold 0:** micro gộp lệch về fold 0; bảng theo fold cho phép đọc không có nó.
- **Không có quy tắc "có khác":** kết quả chỉ là con số cạnh nhau; không nói được nhánh nào "có tác dụng".
- **Ghi nhớ không tách được** (`09_` mục 13): số của nhánh có đặc trưng Boltz-2 có thể gồm ghi nhớ.
- **Phụ thuộc đặc trưng chưa có:** sáu trong bảy thí nghiệm đợi Boltz-2 (chi phí chưa đo, M3).
- **E4, E5 có điều kiện:** không đưa vào kết luận cho đến khi chạy.

## 10. Quyết định để trống (của bạn), kèm mặc định

1. **Chi tiết BL-AA:** đã bỏ khỏi kế hoạch (2026-11-24).
2. **Nơi chạy ESM-2 và A0:** **server (bạn chốt 2026-11-24).** Máy này có GPU RTX 5060 Ti 16 GB và torch trong `.venv` của dự án nhưng thiếu `transformers` và trọng số ESM-2 650M (chỉ có bản 8M trong cache), nên không chạy ở đây.
3. **Thêm seed** cho nhánh nào, khi nào.
4. **Chạy E4, E5 không** (sau M3 và phép tải).

## 11. Không hứa

- Không nói nhánh nào tốt hơn; mọi ô "chưa đo".
- Không nói điểm của nhánh có Boltz-2 là thông tin thật: có thể là ghi nhớ.
- Không nói khái quát cho kinase khác họ (109/117 protein vẫn có họ hàng vùng kinase ở fold khác).
- Không nói "có khác" hay "không khác" ở bất kỳ cặp nào khi chưa có quy tắc đặt trước.
