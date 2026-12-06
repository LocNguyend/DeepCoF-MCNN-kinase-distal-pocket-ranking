# 16. Thiết kế lại mô hình chính: ESM-2 + MCNN + đặc trưng Boltz-2 (bản nháp 3, 2026-11-26)

**Bản 3 (2026-11-26, bạn chốt):** bỏ lớp chiếu 1280→64 trước MCNN: ESM-2 giữ L×1280; S, G, Q vào **trước** MCNN bằng cách cộng như Phương trình 8 nhưng nâng lên 1280 (cách B); MCNN là tích chập **depthwise** (một bộ lọc mỗi kênh) cửa sổ 4, 8, 16, trung bình ba nhánh, có nối tắt; đầu MLP 1280→64→1; dropout 0,3 cho mọi mô hình (đổi từ 0,1). Mã đã viết (`tools/e0_train_typeIV.py`, `--net mcnn`, selftest qua). Các mục 0, 4, 5, 7, 8, 9 và 10 dưới đây đã sửa theo bản 3; **manuscript.md và README.md chưa sửa** (còn nói 64 chiều, 213.697 và 243.715). Chưa nối đặc trưng S, G, Q vào vòng huấn luyện (chưa có đặc trưng).

**Bản 2 khác bản 1:** bạn đã chốt các quyết định ở mục 10 (2026-11-26): 6 mô hình, cửa sổ 4, 8, 16, rộng 64, so sánh khai báo trên nền ESM2+MCNN, trộn Boltz-2 trước MCNN, có nối tắt, dropout 0,1 cho mọi mô hình, không thêm điều khiển. Mục 0, 4, 5, 7 và 10 viết lại theo đó.

Trạng thái: **nháp cho người chịu trách nhiệm xem**. Chỉ là thiết kế: không có kết quả, không dự báo điểm; mọi ô kết quả là "chưa đo". Soạn bằng skill `my-dl-model-design` theo lời bạn (2026-11-26), một người soạn (Claude, AI), **không độc lập**. File này **thay phần mô hình chính** của `07_model_design.md` mục 7b (C3 là MLP, "tạm bỏ đổi nền mạng"); các phần khác của `07` (giao diện ESM-2 và Boltz-2, mục 6; kiểm thử, mục 9) vẫn dùng. Dữ liệu là bản 58 protein (`14_dataset_design.md` mục 11, quyết định 12).

## 0. Tóm tắt

- **Đổi gì:** mô hình chính không còn là MLP theo từng residue mà là **ESM-2 + MCNN + SGQ**: đặc trưng ESM-2 và ba nhóm Boltz-2 (S, G, Q theo plan) được trộn thành một vector 1280 số mỗi residue (bản 3: không nén xuống 64; S, G, Q nâng lên 1280 rồi cộng, Phương trình 8), rồi một **khối MCNN** (ba tích chập depthwise 1-D song song, cửa sổ 4, 8, 16 residue dọc chuỗi, trung bình ba nhánh) cho mỗi residue nhìn thấy hàng xóm trước khi chấm điểm.
- **Sáu mô hình (bạn chốt 2026-11-26):** ESM2+MLP (MLP, đã có gói E0) và năm mô hình MCNN: ESM2+MCNN (nền khớp, không Boltz-2), +S, +G, +Q, +SGQ; **mô hình chính = DeepCoF-MCNN**. Bản MLP của S, G, Q, SGQ ("như plan") **bị bỏ** theo lựa chọn của bạn, nên không còn so sánh MLP với MCNN khi cùng có Boltz-2; 30 lần huấn luyện (6 × 5 fold), một seed.
- **Cỡ:** ESM2+MCNN có 124.289 tham số, DeepCoF-MCNN 251.587 (G giả định 6 số), so với 86.337 của ESM2+MLP; dữ liệu có 1.295 residue dương trong 58 protein. Xem mục 4.
- **Dropout 0,3 cho mọi mô hình** (bạn đổi từ 0,1 sang 0,3, 2026-11-26), đặt sau GELU của đầu MLP và sau GELU của ba tích chập, không thêm tham số. `tools/e0_train_typeIV.py` đã sửa (hằng `DROPOUT = 0.3`, selftest kiểm dropout chạy khi train, tắt khi eval); gói `server_package_e0/boltz_e0_typeIV58_dropout0.1_2026-11-26.zip` còn dropout 0,1 và mã MLP cũ, **đã lỗi thời**, cần build lại; gói không dropout cũ (gói cũ không được chạy; câu C063 của manuscript "no dropout is used" chưa sửa).
- **Chưa chạy được:** nhóm S và G của Boltz-2 chưa chạy trên server; nhóm Q mới chạy gần xong cho 58 protein. Mã MCNN đã viết (`tools/e0_train_typeIV.py --net mcnn`, selftest qua) nhưng mới chạy được ESM2+MCNN không Boltz-2; nhánh S, G, Q có trong lớp `MCNN` nhưng chưa nối vào vòng huấn luyện vì chưa có đặc trưng.

## 1. Nhiệm vụ và dữ kiện (đo, từ file đếm của bản 58 protein)

| Mục | Giá trị | Loại | Nguồn |
|---|---|---|---|
| Đơn vị dự đoán | residue; một xác suất mỗi residue | quyết định | `14` |
| Nhãn | residue trong 4,0 Å của ligand Kincore "Allosteric" ở bất kỳ cấu trúc nào; 0 = chưa ai thấy; Type 3 không dùng | quyết định | `14` mục 2 |
| Số đơn vị | 58 protein, 35.188 residue, 1.295 dương (3,7%), 45 cụm | đo | `dataset_v2/n1_type4_counts58_2026-11-26.txt` |
| Dương mỗi phần train theo fold (0 đến 4) | 631, 953, 882, 885, 819 (phần test 524, 193, 193, 193, 192) | đo | `c4_split_k5_human58_summary.txt`; `c4_split_k5_human58.tsv` |
| Chia | theo cụm MMseqs2 (identity ≥ 0,30, coverage ≥ 0,8), 5 fold, validation trong phần train, điểm out-of-fold | quyết định | `14` mục 5 |
| Độ dài | 298 đến 1.132; 4 protein dài hơn 1.022 (ESM-2 cần cửa sổ trượt) | đo | `methods_counts_typeIV58_2026-11-26.txt` |
| Công cụ đóng băng | ESM-2 650M; Boltz-2 (MIT) | tài liệu | `07` mục 6 |
| Máy tính | RTX 4060 Ti 16 GB; đặc trưng ESM-2 của 58 protein đã có trên server (kiểm 2026-11-26: đủ 58) | đo | server |
| Điểm | macro AUPR theo cụm và theo protein, micro AUPR, AUROC, một seed (2026), không kiểm định | quyết định | `manuscript.md` Methods |
| **Cấu trúc dọc chuỗi của nhãn (mới đo, 58 protein)** | 92,6% residue dương có ít nhất một residue dương khác trong ±4 vị trí (nếu đặt ngẫu nhiên, giữ số dương mỗi protein: 57,5%); trong ±8: 95,8% (69,4%); trong ±16: 97,8% (80,1%). Dương xếp thành 699 đoạn liền nhau, trung vị 1 residue, 60,5% là đoạn một residue, dài nhất 15; gộp các dương cách nhau ≤ 4: 328 cụm vị trí, trung vị bề rộng 3, bách phân vị 90 là 11, lớn nhất 65 | đo (script một lần, mã trong phiên, chưa lưu vào dự án) | `c1_protein_labels_typeIV58.tsv` |

Số đo cuối **chưa** nói rằng khối đọc hàng xóm giúp điểm; nó chỉ cho biết nhãn có cụm dọc chuỗi hơn mức ngẫu nhiên, và rằng cửa sổ 16 rộng hơn hầu hết các cụm (90% có bề rộng ≤ 11).

## 2. Ý của bạn (nguyên văn)

| # | Ý | Dùng ở đâu | Trạng thái |
|---|---|---|---|
| U11 | "model sau tôi dùng không chỉ mlp nữa, mà đổi sang thành mcnn từ esm2 kết hợp sqz từ boltz như plan -> thay đổi lại thiết kế" (2026-11-26) | mô hình chính ở mục 4 | dùng; "sqz" hiểu là SGQ của plan (bạn xác nhận ở U12) |
| U12 | "mô hình so sánh sẽ là esm2 + mlp, esm2 + mcnn + s, ... esm2 + sgq như plan, chỉ thay model chính của mình là esm2 + mcnn + sqg" (2026-11-26) | tập mô hình ở mục 5 | dùng; "esm2 + sgq như plan" hiểu là bản MLP của plan |
| U1 đến U10 | xem `07_model_design.md` mục 2 | không đổi (U8, state, đã bỏ) | |

Điểm mình hiểu và bạn nên xác nhận: (a) "esm2 + mlp" là mô hình nền ESM2+MLP của plan (86.337 tham số); (b) bạn đã chọn **bỏ** các mô hình S, G, Q, SGQ kiểu MLP (câu "esm2 + sgq như plan" của U12 không còn là một mô hình riêng).

## 3. Bằng chứng

**Không có đợt tìm văn liệu mới trong bản này.** Cơ sở là mục 3 của `07_model_design.md` (đợt tìm 2026-11-24, mức đọc A: abstract, biên tìm đã ghi ở đó) và đo trên nhãn ở mục 1. MCNN ở đây lấy từ ý của bạn và từ bảng "nền mạng để sau" của `07` mục 7b; mình **chưa** tìm bài dùng MCNN trên đặc trưng pLM đóng băng cho vị trí gắn, nên không viết "đã có tiền lệ" hay "mới". Hai bài trong biên cũ báo ở abstract rằng khi đã có pLM mạnh thì thêm cấu trúc đóng góp ít (hybrid pLM+GNN; ChemRxiv 2026): cùng câu hỏi với nhánh Boltz-2 ở đây, chưa phải dự đoán.

## 4. Mô hình chính: DeepCoF-MCNN (bản 3: giữ 1280, trộn kiểu B)

**Sơ đồ khối** (N residue của một protein; mã trong `tools/e0_train_typeIV.py`, lớp `MCNN`):

```
chuỗi
 ├─ ESM-2 650M (đóng băng) ─ x: N×1280 ─ LayerNorm(1280) ───────────────────────────────┐
 ├─ S: s (N×384), ζ (N×384) ─ V1, V2 (→32) + LN ─ cổng g1, g2 ─ U1, U2 (32→1280) ────────┤
 ├─ G: γ (N×d_G) ─ W_G (d_G→1280) ───────────────────────────────────────────────────────┤ cộng
 └─ Q: q (N×4) ─ W_Q (4→1280) ───────────────────────────────────────────────────────────┘
                                          h: N×1280  (Phương trình 8, bề rộng 1280, không nén xuống 64)
h ─► MCNN depthwise: u_k = Dropout(GELU(DWConv_k(h))), k = 4, 8, 16 (1280 kênh, mỗi kênh một bộ lọc dọc chuỗi, đệm 0 trong từng protein)
        z = h + (u_4 + u_8 + u_16) / 3
z ─► Linear 1280→64 + GELU + Dropout ─► Linear 64→1 ─► logit ─► sigmoid
mất mát = BCE có trọng số lớp dương (Phương trình 4), trung bình trên residue thật
```

Cổng của nhánh S: g = sigmoid(Linear(1344→2)) trên concat(LayerNorm(x), s̃, z̃). Tích chập **depthwise** vì Conv thường 1280→1280 với cửa sổ 4, 8, 16 cần khoảng 45,9 triệu tham số (1280 → 64 mỗi nhánh vẫn khoảng 2,29 triệu).

**Bảng hình dạng tensor (một protein, N residue; số tham số đã kiểm bằng `assert` trong `--selftest`):**

| Khối | Vào | Ra | Tham số |
|---|---|---|---|
| LayerNorm(1280) | N × 1280 | N × 1280 | 2.560 |
| nhánh S (V1, V2, 2 LN 32, U1, U2, cổng 1344→2) | s, ζ: N × 384; h: N × 1280 | N × 1280 | 111.938 |
| nhánh G (W_G) | N × d_G | N × 1280 | 1.280·d_G + 1.280 (d_G chưa chốt, Slot M3) |
| nhánh Q (W_Q) | N × 4 | N × 1280 | 6.400 |
| `DWConv` k = 4, 8, 16 | N × 1280 | N × 1280 mỗi nhánh | 6.400; 11.520; 21.760 |
| đầu MLP 1280→64→1 | N × 1280 | N × 1 | 82.049 |

**Điều bắt buộc của khối MCNN (đã làm trong mã, có kiểm thử).** Lô được đệm tới protein dài nhất kèm mặt nạ; h nhân với mặt nạ ngay trước tích chập (hàng đệm bằng 0, không phải đầu ra của LayerNorm), nên cửa sổ 16 không lấy residue của protein bên cạnh hay của phần đệm và điểm của một protein không phụ thuộc vào protein cùng lượt (câu C061 của manuscript). Cửa sổ chẵn đệm lệch: trái `(k-1)//2`, phải `k//2` để giữ chiều dài N; residue đệm không vào mất mát. Residue i của đầu ra đọc residue từ i − 7 đến i + 8 (cửa sổ 16); selftest kiểm đúng khoảng này.

**Ngân sách dung lượng** (số tham số tính tay và kiểm bằng `assert` trong `tools/e0_train_typeIV.py --selftest`, G với d_G = 6 chỉ để có số, **chưa chốt**; thương số là phép chia tính tay, chưa chạy bằng mã; nhãn 1.295 dương, 58 protein):

| Mô hình | Tham số | Trên dương (toàn tập 1.295) | Trên dương của phần train ít nhất (fold 0, 631) | Trên dương của phần train nhiều nhất (fold 1, 953) |
|---|---|---|---|---|
| ESM2+MLP | 86.337 | 66,7 | 136,8 | 90,6 |
| ESM2+MCNN | 124.289 | 96,0 | 197,0 | 130,4 |
| ESM2+Pairformer+MCNN | 236.227 | 182,4 | 374,4 | 247,9 |
| ESM2+Geometry+MCNN (d_G = 6) | 133.249 | 102,9 | 211,2 | 139,8 |
| ESM2+Probe+MCNN | 130.689 | 100,9 | 207,1 | 137,1 |
| **DeepCoF-MCNN (d_G = 6)** | **251.587** | 194,3 | 398,7 | 264,0 |

So với bản 2 (64 chiều): ESM2+MCNN giảm từ 213.697 xuống 124.289 (khối MCNN còn 39.680 nhưng đầu MLP lên 82.049), còn DeepCoF-MCNN tăng từ 243.715 lên 251.587 vì nhánh S nâng lên 1280 (111.938 tham số, 44% của mô hình). Các số trên là phép chia, không phải kết luận.

**Thang bước lên (đề xuất, bạn chốt "lớn hơn" và số seed trước khi chạy):** ESM2+MLP (MLP, 86.337) → ESM2+MCNN (124.289) → ESM2+Pairformer+MCNN/G/Q → DeepCoF-MCNN. Mỗi bước thêm đúng một thứ: bước thứ nhất đổi mạng, các bước sau thêm đặc trưng. Chỉ lên bậc kế khi điểm validation hơn bậc dưới nhiều hơn độ lệch giữa các seed; với **một seed** (đã chốt) độ lệch này chưa đo được, nên quy tắc chỉ là gợi ý.

## 5. Tập mô hình, cặp khớp và so sánh khai báo

| # | Tên | Mạng | Nhóm Boltz-2 | Tham số |
|---|---|---|---|---|
| 1 | ESM2+MLP | MLP | không | 86.337 |
| 2 | ESM2+MCNN | MCNN | không (nền khớp) | 124.289 |
| 3 | ESM2+Pairformer+MCNN | MCNN | S | 236.227 |
| 4 | ESM2+Geometry+MCNN | MCNN | G | 133.249 (d_G = 6) |
| 5 | ESM2+Probe+MCNN | MCNN | Q | 130.689 |
| 6 | **DeepCoF-MCNN** | MCNN | S, G, Q | **251.587** (d_G = 6) |

Tổng 6 mô hình × 5 fold = 30 lần huấn luyện, một seed. Mô hình 1 có gói E0 (đã upload, không dropout: phải làm lại nếu ESM2+MLP cũng có dropout), mô hình 2 đến 6 cần mã mới, mô hình 3 đến 6 cần đặc trưng S, G, Q (mục 7).

**Cặp khớp** (hiệu số chỉ do một thay đổi):

| Hiệu số | Thay đổi duy nhất |
|---|---|
| 2 so với 1 | mạng: MLP → MCNN, không Boltz-2 |
| 3, 4, 5, 6 so với 2 | thêm nhóm S, G, Q hoặc cả ba trong mạng MCNN |
| 6 so với 1 | **hai** thay đổi cùng lúc (mạng và Boltz-2): chỉ mô tả, không gán nguyên nhân |

Vì bản MLP của S, G, Q, SGQ đã bỏ, **không còn cặp nào cho biết nhóm Boltz-2 có tác dụng khác nhau giữa MLP và MCNN**.

**So sánh khai báo (bạn chốt 2026-11-26, trên nền ESM2+MCNN):** C1 = DeepCoF-MCNN so với ESM2+MCNN; C2, C3, C4 = ESM2+Pairformer+MCNN, +G, +Q so với ESM2+MCNN. Báo trước, theo thứ tự, đặt số cạnh nhau, không kiểm định. Cặp "đổi mạng" (2 so với 1) và 6 so với 1 là thăm dò. Bốn so sánh cũ của manuscript (mỗi mô hình so với ESM2+MLP) không còn là khai báo.

**Điều khiển.** Bạn đã bỏ các điều khiển nhiễu, xáo trộn, tắt nhóm và hoán vị nhãn (2026-11-24), và manuscript ghi rõ giới hạn: không có điều khiển thay một nhóm Boltz-2 bằng nhiễu, nên hiệu số có thể đến từ đầu vào và tham số thêm vào hơn là từ thông tin của nhóm. Với MCNN có **thêm tham số** (124.289 so với 86.337 của MLP) giới hạn này nặng hơn: mô hình 2 (MCNN không Boltz-2) chính là phần kiểm "chỉ thêm tham số" cho phần mạng, nhưng không có kiểm tương ứng cho tham số của nhánh Boltz-2. Bạn chốt không thêm điều khiển này (mục 10).

## 6. Giao diện đóng băng và rò rỉ

Không đổi so với `07` mục 6 và `08`: ESM-2 và Boltz-2 đóng băng; Boltz-2 chạy không ligand cho S, G; nhóm Q dùng ligand mẫu cố định, không cắt từ ligand của nhãn; không đặc trưng nào dẫn từ nhãn hoặc cấu trúc của protein được chấm. Hai điểm mới của MCNN:

1. **Biên protein:** mọi tích chập đệm 0 trong từng protein, kiểm bằng kiểm thử (mục 8).
2. **Nhóm G và Q là số đo theo từng residue** nên MCNN trộn chúng với hàng xóm trong cửa sổ 16; điều này không dùng thêm thông tin nào ngoài chuỗi của chính protein.

**Rò rỉ chưa kiểm được (không đổi):** không còn lát cắt thời gian (2026-11-25), nên không tách được ghi nhớ của Boltz-2 khỏi thông tin thật; mọi hiệu số của nhóm Boltz-2 chỉ là mô tả và có thể gồm ghi nhớ.

## 7. Việc phải làm trước khi chạy (đặc tả, chưa làm)

| Việc | Trạng thái |
|---|---|
| Mã huấn luyện MCNN: lô theo protein có mặt nạ, đệm 0, đệm lệch cho cửa sổ chẵn, nhánh S, G, Q và cổng, cờ "thiếu Boltz-2", tắt ngẫu nhiên nhánh Boltz-2 khi huấn luyện, dropout (tỉ lệ chưa đặt), nối tắt z = h + m | **viết một phần (2026-11-26)**: lô đệm có mặt nạ, đệm 0, đệm lệch, dropout, nối tắt, nhánh S, G, Q và cờ thiếu Boltz-2 trong lớp `MCNN` (selftest qua); **còn thiếu**: nối đặc trưng S, G, Q vào vòng huấn luyện, tắt ngẫu nhiên nhánh Boltz-2 khi huấn luyện (xác suất chưa đặt) |
| Đặc trưng nhóm Q cho 58 protein | đang chạy trên server; còn ULK1, ABL1, JAK2 (trạng thái 2026-11-26 04:05 UTC) |
| Đặc trưng nhóm S (s và tóm tắt z, 58 protein) | **chưa chạy**; chỉ có pilot (`m3_pilot.py`) |
| Đặc trưng nhóm G (hình học apo, d_G) | **chưa chạy**; danh sách số và công cụ chưa chốt (Slot M2, M3) |
| Chạy ESM2+MLP trên server | gói cũ (không dropout) đã upload ngày 2026-11-26 và **không dùng**; gói `boltz_e0_typeIV58_dropout0.1_2026-11-26.zip` còn dropout 0,1 và mã cũ, **lỗi thời**: cần build lại với dropout 0,3 và mã mới; tên arm mặc định `ESM2-MLP-p0.3`, `ESM2-MCNN-p0.3` |
| Script chấm điểm cho nhãn 58 | **chưa viết**; `report_metrics.py` đọc file chia cũ của 117 protein |

## 8. Kiểm thử tự động (đặc tả; dự án chạy)

1. **Hình dạng:** mọi khối đúng bảng mục 4 với N = 298, 626, 1.022, 1.132 và N nhỏ hơn cửa sổ lớn nhất (ví dụ N = 10).
2. **Biên protein:** điểm của một protein không đổi khi ghép nó với protein khác vào cùng lượt, và không đổi khi đảo thứ tự protein trong lượt; riêng với MCNN, kiểm với cửa sổ 16 ở hai đầu protein.
3. **Mặt nạ:** residue đệm không vào mất mát, không vào trung bình của LayerNorm theo residue, không đổi điểm của residue thật.
4. **Cửa sổ chẵn:** đầu ra có đúng N vị trí và residue thứ i của đầu ra tương ứng residue thứ i của đầu vào (kiểm bằng dữ liệu tổng hợp có tín hiệu ở một vị trí).
5. **Số tham số** khớp bảng mục 4, kể cả mô hình có G khi d_G đã chốt. **Đã làm** cho d_G = 6 bằng `assert` trong `--selftest`; selftest cũng đã làm các kiểm 2 (biên protein), 4 (khoảng nhìn i − 7 đến i + 8), 8 (cờ thiếu Boltz-2) và dropout, và chạy thử tổng hợp trên tín hiệu tại residue dương (kiểm 6 chỉ mới ở dạng này, chưa có phiên bản tín hiệu chỉ có ở hàng xóm); chưa làm kiểm 1 với N lớn.
6. **Chạy thử tổng hợp:** tín hiệu cài sẵn ở một cụm vị trí liền nhau; ESM2+MCNN học được, và MLP không học hết tín hiệu chỉ có ở hàng xóm (kiểm rằng khối MCNN thật sự nhìn hàng xóm).
7. **Không rò rỉ:** mỗi cụm nằm trong đúng một phần của mỗi fold (`dataset_audit.py split`, đã chạy cho bản 58); không đặc trưng nào dẫn từ nhãn.
8. **Nhóm Boltz-2 thiếu:** với cờ bằng 1 thì đầu ra không phụ thuộc vào số của nhóm đó.

## 9. Rủi ro và cách giải thích đối thủ

- **Dung lượng so với dữ liệu:** DeepCoF-MCNN có khoảng 399 tham số mỗi dương của phần train fold 0 (mục 4). Mạng có thể ghi nhớ protein thay vì học. Nhánh S nâng lên 1280 chiếm 111.938 tham số (44% của mô hình); bỏ cổng hoặc giảm 32 xuống 16 là hướng nhỏ hơn; dropout và weight decay mạnh hơn là hướng khác. Không tự chọn: quyết định ở dưới.
- **Hàng xóm có thể không giúp:** nhãn có cụm dọc chuỗi (mục 1) nhưng đó có thể vì embedding ESM-2 đã mang ngữ cảnh; MLP trên ESM-2 có thể đã dùng hết (embedding của residue i đã đọc cả chuỗi). Mô hình 6 so với 1 đo đúng điều này.
- **Depthwise:** mỗi kênh chỉ trộn hàng xóm của chính nó; trộn chéo kênh chỉ xảy ra ở đầu MLP 1280→64. Nếu hàng xóm không giúp, đây là một nguyên nhân có thể (chưa đo).
- **Đa số dương là đoạn một residue (60,5%):** cửa sổ 8 và 16 phần lớn gộp residue âm; MCNN có thể làm mờ điểm của dương đơn lẻ.
- **Sửa mạng sau khi xem dữ liệu:** việc đổi từ MLP sang MCNN do bạn quyết sau khi đã đo dữ liệu và thấy cụm dọc chuỗi; ghi là hậu nghiệm trong manuscript khi viết.
- **Ghi nhớ của Boltz-2:** không tách được (mục 6).
- **Một seed:** không đo độ lệch giữa seed; hiệu số giữa 6 mô hình chỉ là gợi ý.
- **Fold 0:** một cụm 9 protein có 40,5% số dương; điểm của fold 0 không so trực tiếp với fold khác.
- **Validation nhỏ:** 8 đến 10 protein mỗi fold (140 đến 284 dương); dừng sớm trên ít protein.
- **Chưa có Boltz S, G:** nên nhánh S và G chưa thể tính; nếu nhóm G cuối cùng không dựng được, bảng mô hình rút còn các mô hình không có G.

## 10. Quyết định (bạn chốt 2026-11-26)

| # | Quyết định | Chốt | Ghi chú |
|---|---|---|---|
| 1 | Tập mô hình | **6 mô hình**: ESM2+MLP, ESM2+MCNN, +S, +G, +Q, +SGQ | bản MLP của S, G, Q, SGQ bỏ; có mô hình nền khớp ESM2+MCNN |
| 2 | Cửa sổ MCNN | **4, 8, 16** | đệm lệch cho cửa sổ chẵn; 90% cụm vị trí rộng ≤ 11 nên 16 là rộng |
| 3 | Chiều rộng | **1280, không chiếu xuống 64 trước MCNN** (bản 3; ESM2+MCNN 124.289 tham số) | khoảng 197 tham số mỗi dương ở phần train của fold 0; chiếu 1280→64 chỉ còn ở đầu MLP |
| 4 | So sánh khai báo | **C1 = +SGQ so với ESM2+MCNN; C2, C3, C4 = +S, +G, +Q so với ESM2+MCNN** | các cặp còn lại là thăm dò |
| 5 | Thứ tự trộn | **trộn Boltz-2 trước, rồi MCNN; cách B: cộng có cổng như Phương trình 8, nâng S, G, Q lên 1280** (bản 3) | nhánh S 111.938 tham số; cách A (ghép cạnh) đã đề xuất và bạn không chọn |
| 6 | Nối tắt z = h + m | **có**; m = trung bình ba nhánh depthwise (bản 3, không còn Linear 192→64 + LN) | ESM2+MLP không còn là trường hợp riêng của mạng này (LayerNorm và đầu khác thứ tự) |
| 7 | Dropout | **0,3 cho mọi mô hình** (bạn đổi từ 0,1 sang 0,3, 2026-11-26) | vị trí do mình đặt (AI, mặc định): sau GELU của ba tích chập và sau GELU của đầu MLP; có cho ESM2+MLP; không dropout trên đầu vào ESM-2, trên nhánh Boltz-2 hay trên nối tắt; bạn đổi vị trí được |
| 8 | Điều khiển "chỉ thêm tham số" cho Boltz-2 | **không** | manuscript nêu giới hạn |
| 9 | d_G (số đặc trưng nhóm G) | **chưa chốt** | cần danh sách G cuối (Slot M2, M3) |
| 10 | Số seed và nghĩa của "lớn hơn" ở thang bước lên | **chưa chốt** (một seed đã chốt từ trước) | |
| 11 | Tích chập **depthwise** (một bộ lọc mỗi kênh), trung bình ba nhánh | **có** (bản 3) | Conv thường 1280→1280 cần khoảng 45,9 triệu tham số |

Hậu quả của việc bỏ bản MLP của S, G, Q, SGQ và có dropout: câu hỏi thứ hai của bài ("Boltz-2 thêm gì cho một mô hình chỉ đọc chuỗi") nay chỉ trả lời trong mạng MCNN; câu C063 của manuscript ("no dropout is used") không còn khớp; gói E0 chưa build lại cho dropout 0,3.

## 11. Không hứa

- Không nói MCNN hay Boltz-2 làm điểm tốt hơn; mọi ô kết quả "chưa đo".
- Không nói hiệu số nào đến từ thông tin thật của Boltz-2: không tách được ghi nhớ.
- Không nói mô hình tìm chỗ gắn mới cho thuốc chưa điều chế (U3).
- Không nói mô hình chính tốt hơn ESM2+MLP trước khi có số, và không nói mô hình 6 so với 1 là tác dụng của riêng Boltz-2 hay của riêng mạng.
- Không nói MCNN là "mới" hoặc "chưa ai làm": chưa tìm.
