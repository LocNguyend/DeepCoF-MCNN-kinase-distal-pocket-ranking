# 08. Khung hoàn chỉnh: Boltz-2 gắn vào ESM-2 như thế nào (bản nháp 1, 2026-11-24)

**Trạng thái (bản nháp 2, 2026-11-24):** thiết kế, chưa có số kết quả nào, chưa chạy gì. **Cập nhật 2026-11-24 (M3, bước S0):** chạy Boltz-2 thật trên server (CDK2, 298 residue) cho `s` (1, 298, 384) và `z` (1, 298, 298, 128), float32, hữu hạn: kích thước 384 và 128 **đã xác minh** cho Boltz-2; số token bằng số residue với protein này; cờ `--write_embeddings` có trong bản cài 2.2.1 và ghi `embeddings_<id>.npz` (`experiments/m3_notes.md`). Chỗ nào dưới đây còn ghi "UNVERIFIED" cho hai kích thước này là cũ.

**Bản 2 khác bản 1:** bạn bỏ mốc thời gian và bỏ hẳn lát cắt; dữ liệu là cả 117 protein, chia theo cụm, điểm out-of-fold (`09_dataset_decision.md` mục 13); các số về dữ liệu, bộ nhớ và cách chấm đã sửa theo. Số tham số, điều khiển, rủi ro nằm ở `07_model_design.md`; file này chỉ nói **đường đi từ chuỗi đến xác suất** và **chỗ hai mô hình gặp nhau**. Mọi việc dưới đây tuân theo các quyết định đã chốt: đầu vào là chuỗi UniProt đầy đủ, mô hình chính C3 với nền MLP, không dùng state, cửa B theo kiểu CAFE.

## 0. Trả lời một đoạn

Boltz-2 **không được gắn vào bên trong** ESM-2, và cũng không cần. Hai mô hình đều **đóng băng** (không học thêm), mỗi mô hình tự đọc chuỗi **một lần** và cho ra một bảng số cho từng residue. Một mạng nhỏ **có học** (khoảng 116 nghìn tham số) là chỗ duy nhất hai nguồn gặp nhau: nó đưa mỗi bảng về cùng cỡ, để mỗi residue tự quyết dùng bao nhiêu thông tin từ Boltz-2, cộng lại thành một vector 64 số, rồi cho xác suất "residue này chạm ligand ngoài khe ATP". ESM-2 là nền luôn bật; Boltz-2 là phần thêm có thể tắt, nên hiệu số giữa hai mạng chỉ do Boltz-2.

## 1. Bức tranh ba tầng

```
TẦNG A: ĐẶC TRƯNG (chạy một lần mỗi chuỗi, lưu đệm, không học)
  chuỗi UniProt đầy đủ (N residue)
   ├─ ESM-2 650M ........................................ E : N × 1280
   ├─ Boltz-2, KHÔNG ligand (cửa A)
   │     s ................................................ S : N × 384
   │     z (N×N×128) → trung bình hàng ‖ cột ‖ đường chéo . Zs: N × 384
   └─ Boltz-2, CÓ ligand mẫu (cửa B, kiểu CAFE)
         mảnh một mình (ở khe ATP) ..................... Q3 : N × 1
         ADP chặn + mảnh (ngoài khe ATP) ................ Q4 : N × 1

TẦNG B: MẠNG TRỘN (có học, C3 của 07)
  E  → Linear 1280→64 + LN ........................... e  (nền, luôn bật)
  S  → Linear 384→32 + LN → nâng lên 64 ................. a
  Zs → Linear 384→32 + LN → nâng lên 64 ................. b
  cổng g (N×2, sigmoid) nhìn [e ‖ s' ‖ z'] (N×128)
  h = e + g1·a + g2·b + Linear(2→64)(Q3, Q4)
  mlp_head 64→64→1 → logit → xác suất p_i

TẦNG C: HUẤN LUYỆN VÀ CHẤM
  BCE có trọng số lớp dương; K fold theo cụm trên 117 protein; validation tách theo cụm trong phần train; điểm out-of-fold gộp
```

## 2. Vì sao hai mô hình gặp nhau ở tầng đặc trưng theo residue

| Chỗ có thể gắn | Cách làm | Chọn? | Lý do |
|---|---|---|---|
| Vào Boltz-2 | đưa embedding ESM-2 vào đầu vào của Boltz-2 | không | trong `forward` của Boltz-2 (mình đọc `boltz2.py`) đầu vào là `feats` (chuỗi, MSA, ...), không thấy khe nhận embedding của mô hình ngôn ngữ; làm được thì phải huấn luyện lại Boltz-2, mất "đóng băng" |
| Bên trong thân Boltz-2 | sửa Pairformer | không | như trên |
| **Đặc trưng theo residue (sau khi cả hai chạy xong)** | **ghép `e`, `s`, tóm tắt `z`, contact (Q3, Q4) bằng mạng nhỏ có cổng** | **có (C3)** | rẻ, ít tham số so với 2.597 residue dương, mỗi nhánh tắt được độc lập |
| Quan hệ cặp trong mạng | attention thiên lệch từ `z`, hoặc GNN trên cấu trúc Boltz-2 | để sau | là đổi nền mạng, bạn tạm bỏ (`07` mục 7b) |
| Mức xác suất | ESM-2 đoán riêng, Boltz-2 đoán riêng, lấy trung bình | không làm mô hình chính | đơn giản hơn nhưng hai nguồn không tương tác; hiện **không** có nhánh thí nghiệm cho cách này, thêm là quyết định của bạn |

## 3. Từng tầng, kèm ví dụ SRC (P12931, N = 536)

### 3.1 Tầng A: tạo bảng đặc trưng

Bảng nguồn và kích thước. Cột "Nguồn kiểm" cho biết tôi đã đọc ở đâu trong phiên này (2026-11-24).

| Đặc trưng | Chạy thế nào | Ra gì (SRC) | Nguồn kiểm |
|---|---|---|---|
| E, ESM-2 650M | đọc chuỗi; nếu N lớn hơn 1.022 thì cửa sổ trượt 1.022, bước 511, lấy trung bình các cửa sổ phủ residue | 536 × 1280 | `config.json` trên Hugging Face: hidden_size 1280, 33 lớp, `max_position_embeddings` 1026 (tối đa 1.024 token gồm 2 token đặc biệt, nên còn 1.022 residue mỗi lượt; phép suy từ cấu hình và quy ước của ESM); giấy phép MIT (model card) |
| S, Z của Boltz-2 | `boltz predict` với `--write_embeddings`, không ligand | `s`: 536 × 384; `z`: 536 × 536 × 128 | `forward` của `boltz2.py` trả về `s`, `z` sau thân Pairformer và sau các vòng recycle; `main.py` có cờ `--write_embeddings`; `writer.py` lưu `embeddings_<id>.npz` với `s` và `z`. **384 và 128 lấy từ cấu hình huấn luyện `scripts/train/configs/structure.yaml` của kho Boltz (token_s 384, token_z 128, 48 khối Pairformer); siêu tham số trong checkpoint Boltz-2 chưa đọc: UNVERIFIED cho Boltz-2** |
| Zs, tóm tắt của `z` | với mỗi residue i: trung bình `z[i, :]`, trung bình `z[:, i]`, `z[i, i]`, ghép lại | 536 × 384 | phép tính từ hình dạng trên |
| Q3, contact mảnh một mình | `boltz predict --diffusion_samples 3` (chốt 2026-11-24; trước đó 10), mảnh ligand + protein; với mỗi residue: tỉ lệ mẫu có nguyên tử nặng của residue cách nguyên tử nặng của mảnh ≤ 4 Å, trung bình trên M mảnh | 536 × 1 | cờ `--diffusion_samples` (mặc định 1) có trong `main.py`; ngưỡng 4 Å là luật của nhãn (`b3_labels.py`); K chưa chọn |
| Q4, contact có ADP chặn | như Q3, thêm ADP là một chuỗi nữa (kiểu CAFE, `sources/CAFE_full_text_notes_2026-11-24.md`) | 536 × 1 | như Q3 |
| m, cờ thiếu Boltz-2 | bằng 1 nếu protein vượt giới hạn bộ nhớ (M3 sẽ đo), `s'`, `z'` đặt bằng 0 | N × 1 | thiết kế, chưa đo |

Các điều phải làm khi chạy, đã rút ra từ mã:

- **`writer.py` luôn lưu `z` đầy đủ của từng protein vào đĩa.** Với 117 protein, tổng N² là 128,9 triệu ô; ở 128 kênh và fp16 là khoảng 33 GB (phép tính, đo lại 2026-11-24). Vì vậy mỗi protein phải đi theo vòng: chạy, tóm tắt thành Zs, lưu Zs, **xóa** tệp `.npz`. Không lưu `z` đầy đủ.
- Số vòng recycle mặc định của `boltz predict` là 3, số bước lấy mẫu 200 (cả hai đọc từ `main.py`); các giá trị này ảnh hưởng đầu ra nên nằm trong khóa đệm.
- Boltz-2 cần MSA: mặc định có thể gọi máy chủ MMseqs2 bên ngoài (`--use_msa_server`) hoặc dùng MSA cục bộ. **Chưa quyết** (xem mục 6).
- Giả định chưa kiểm: với 20 amino acid chuẩn, một residue là một token, nên `s` có N hàng; test tự động ở mục 7.

Kích thước đệm (phép tính từ các hình dạng ở trên): mỗi residue có 1280 + 384 + 384 + 2 = 2.050 số; với 90.570 residue của 117 protein, ở fp16 khoảng **371 MB** (phép tính, đo lại 2026-11-24; không còn tách train, validation, test cố định). Khóa đệm: băm SHA-256 của chuỗi, phiên bản mô hình, số recycle, số bước, nguồn MSA, seed.

### 3.2 Tầng B: mạng trộn (chỗ hai mô hình gặp nhau)

Từng bước, kèm ý nghĩa đơn giản:

1. **Đưa về cùng cỡ.** E (1280 số) nén còn 64; S và Zs (384 số mỗi cái) nén còn 32, mỗi cái qua một Linear và một LayerNorm. Lý do: ít tham số hơn; việc cho Boltz-2 "nói ít" hơn ESM-2 (32 so với 64) là lựa chọn thiết kế, chưa so với kích thước khác.
2. **Cổng.** Với mỗi residue, mạng nhìn ba vector đã nén (128 số) và cho hai hệ số từ 0 đến 1: dùng bao nhiêu `s`, dùng bao nhiêu `z`. Hai hệ số này khác nhau theo từng residue.
3. **Cộng.** `h_i = e_i + g1_i · lift(s'_i) + g2_i · lift(z'_i) + W · [Q3_i, Q4_i]`, mỗi `lift` là một Linear đưa 32 lên 64. ESM-2 là nền; mọi thứ khác là phần cộng vào. Khi cờ `m` = 1 hoặc khi nhánh bị tắt, phần cộng bằng 0 và `h` chỉ còn `e`: mạng lùi về đúng A0.
4. **Đầu ra.** MLP 64 → 64 → 1 cho logit của từng residue; sigmoid cho xác suất. Mạng chấm từng residue riêng lẻ, không nhìn residue bên cạnh; ngữ cảnh đã nằm sẵn trong E, S, Zs vì hai mô hình đã đọc cả chuỗi.
5. **Modality dropout khi train:** thỉnh thoảng đặt cả nhánh Boltz-2 bằng 0 cho một protein, để mạng quen với trường hợp thiếu và không phụ thuộc vào Boltz-2 (tỉ lệ là siêu tham số chưa chọn).

Số tham số: A0 86.337; A1 115.587; A2 (C3) 115.907 (tính bằng `param_count.py`, bảng ở `07` mục 4); so với 2.597 residue dương và 117 protein của toàn tập (khoảng 80% mỗi lần huấn luyện).

### 3.3 Tầng C: huấn luyện, chọn ngưỡng, chấm điểm

- Mất mát BCE có trọng số lớp dương; AdamW; dừng sớm theo AUPR trên validation; ngưỡng là điểm cho F1 lớn nhất trên validation; chi tiết ở `07` mục 7.
- **Cách chia (mới, 2026-11-24; chưa chạy):** không mốc thời gian, không lát cắt. 117 protein, nhãn gộp mọi ngày; gom cụm toàn tập (luật full 0,30 từ `hits.tsv` all-vs-all đã chạy ở server), chia 5 fold theo cụm (**K = 5 đã chốt**; split ở `dataset_v2/c4_split_k5.tsv`, tạo bằng `tools/c4_split_k5.py`); với mỗi fold ngoài, một phần có số dương gần 20% của phần còn lại làm validation (chọn ngưỡng, dừng sớm), phần còn lại train; mỗi protein được chấm một lần; **chạy 1 seed trước** (5 lần huấn luyện mỗi nhánh, bạn chốt 2026-11-24). Điểm out-of-fold gộp một điểm (không tách theo nhóm hay loại ligand). Cách chia cũ `c3_split_mmseqs2_full30.tsv` (train 51, validation 13, test 39) chỉ còn là lịch sử.
- Điểm: AUPR và AUROC (micro gộp residue và macro theo protein), kèm tỉ lệ dương toàn tập (0,029) làm mốc; thêm độ nhạy, F1, MCC tại ngưỡng của validation từng fold; báo độ lệch giữa seed và giữa fold. Không bootstrap, không "lift" (quy tắc của dự án).
- **Hệ quả của việc bỏ lát cắt:** không còn phần dữ liệu "Boltz-2 chưa thấy"; hiệu số A1 trừ A0 và A2 trừ A1 chỉ là mô tả và có thể gồm ghi nhớ (`09_` mục 13).

### 3.4 Chạy trên một kinase mới (sau khi có mô hình)

Đưa chuỗi UniProt → nếu chưa có trong đệm thì chạy ESM-2 và Boltz-2 (ba lượt: apo, mảnh một mình, ADP cộng mảnh) → mạng trộn → 536 xác suất → so với ngưỡng. Mô hình không bao giờ nhận thuốc của chính protein đó; ligand mẫu là mảnh cố định chọn trước, giống nhau cho mọi protein (`07` mục 6b).

## 4. Mỗi nhánh thí nghiệm là một công tắc của cùng một mạng

| Nhánh | E | S, Zs (cửa A) | Q3, Q4 (cửa B) | Tham số | Câu hỏi |
|---|---|---|---|---|---|
| BL-AA | không | không | không | 0 (luật theo loại residue) | chuỗi amino acid thô đã đủ chưa |
| A0 | có | không | không | 86.337 | ESM-2 một mình |
| A1 | có | có | không | 115.587 | thêm thông tin Boltz-2 không ligand có đổi điểm out-of-fold không (H1, mô tả; có thể gồm ghi nhớ) |
| A2 | có | có | có | 115.907 | thêm contact của mảnh ligand có đổi điểm out-of-fold không (H2, mô tả; có thể gồm ghi nhớ) |

Vì A0, A1, A2 là cùng một mạng, chỉ khác công tắc, hiệu số chỉ do phần Boltz-2 đó. Các điều khiển (NC-RANDOM, NC-SHUFFLE, NC-MASK-SHUFFLE, NC-BOLTZ-OFF-AT-TEST) nằm ở `07` mục 8; phép kiểm ghi nhớ của bản 1 **không còn** (bỏ lát cắt thời gian).

## 5. Khung không làm gì

- Không tinh chỉnh ESM-2 hay Boltz-2; không dùng state; không đổi nền mạng (MCNN, GNN, attention) lúc này; không dùng AlphaFold (giấy phép AlphaFold 3 chưa kiểm).
- Không đưa ligand của nhãn, tọa độ của protein đang được chấm, hay đặc trưng dẫn từ nhãn vào đầu vào.
- Không dùng độ tin cậy ipTM của Boltz-2 để chọn mẫu (CAFE báo nó không phân biệt hai vị trí).
- Không hứa điểm nào: mọi ô kết quả vẫn "chưa đo".

## 6. Còn mở (của bạn, kèm mặc định đề xuất)

| # | Quyết định | Mặc định đề xuất |
|---|---|---|
| 1 | Bảng mảnh ligand và số mảnh M của cửa B | bảng nhỏ cố định từ thư viện thương mại độc lập, không cắt từ ligand của tập nhãn; 3 mẫu mỗi lần chạy (chốt 2026-11-24); M = 3 (chốt 2026-11-24) |
| 2 | Nguồn MSA cho Boltz-2: máy chủ MMseqs2 bên ngoài hay MSA cục bộ trên server của bạn | chưa có mặc định; chuỗi UniProt là dữ liệu công khai nhưng chọn là của bạn, và gọi máy chủ ngoài cần mạng ổn định cho hơn 100 chuỗi |
| 3 | Số seed, nghĩa của "có khác" | **đã chốt: 1 seed trước** (2026-11-24); nghĩa của "có khác" chốt trước khi chạy; độ lệch giữa seed chưa đo |
| 4 | Cách tóm tắt `z` | trung bình hàng, cột và đường chéo (mặc định); SVD là lựa chọn khác |
| 5 | Tỉ lệ modality dropout, hàm mất mát | do chạy thử trên validation (tách theo cụm trong phần train), không do fold được chấm |
| 6 | Cách chia mới: luật cụm, số fold K, cách chọn validation | **đã chốt 2026-11-24:** luật full 0,30; K = 5; validation = phần có số dương gần 20% của phần còn lại; còn mở: cụm lớn nhất (27% số dương) một mình ở fold 0 |

## 7. Việc phải kiểm trước khi tin khung này

Ngoài chín phép kiểm của `07` mục 9, thêm ba phép riêng cho khung:

1. **Hình dạng thật của Boltz-2:** ở lần chạy đầu trên một protein ngắn, đọc `embeddings_<id>.npz` và ghi lại `s.shape`, `z.shape` (384 và 128 là giả định cho đến lúc đó).
2. **Số token bằng N:** với mọi protein trong 117 protein, `s.shape[-2] == N`; nếu lệch thì ghi lại protein nào và vì sao (ký tự lạ như X, U).
3. **Vòng chạy không để lại `z` đầy đủ:** sau mỗi protein không còn tệp `embeddings_*.npz` trên đĩa, chỉ còn Zs.

Chưa đo: thời gian và bộ nhớ GPU của Boltz-2 trên chuỗi dài (M3); giới hạn độ dài để đặt cờ `m`; số mẫu và số mảnh M cho Q3, Q4.
