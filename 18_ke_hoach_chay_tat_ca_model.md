# 18. Kế hoạch chạy hết các mô hình còn lại (bản nháp, 2026-11-27)

Trạng thái: **nháp để bạn duyệt, chưa làm bước nào.** Chỉ là kế hoạch việc: không có kết quả, không dự báo điểm. Giờ chạy là **ước**, không phải đo (ghi rõ ở mục 3).

## 0. Đang ở đâu

| Mô hình | Cần | Trạng thái (2026-11-27) |
|---|---|---|
| ESM2+MLP | đặc trưng ESM-2 | **đã huấn luyện và chấm test** (Slot 1 đã điền) |
| ESM2+MCNN | đặc trưng ESM-2 | **đã huấn luyện và chấm test** (Slot 2 chưa điền) |
| ESM2+Probe+MCNN | nhóm Q | Boltz **đã chạy xong 348/348 đầu vào của 58 protein**; **chưa** dựng đặc trưng q (N×4) và chưa nối vào vòng huấn luyện |
| ESM2+Pairformer+MCNN | nhóm S (s và ζ) | **chưa chạy Boltz apo** cho 58 protein; chỉ có pilot (`tools/m3_pilot.py`) |
| ESM2+Geometry+MCNN | nhóm G | **chưa chạy**; danh sách số, công cụ và d_G **chưa chốt** (Slot M2, M3) |
| DeepCoF-MCNN | S, G, Q | cần đủ ba nhóm trên |

## 1. Vì sao S và G chưa làm

Ba lý do, đều có nguồn trong dự án:

1. **GPU bận.** Server chỉ có một GPU 16 GB. Boltz nhóm Q chiếm nó từ 25/11 đến 16:07 ngày 27/11 (ULK1, ABL1, JAK2 mỗi protein khoảng 5 đến 6 giờ; `experiments/q/q_qc.tsv`). Boltz apo cho S và G cũng cần chính GPU đó, nên không chạy chồng được.
2. **Chưa có script chạy thật.** Mới có pilot đo giờ và hình dạng (`experiments/m3_notes.md`: s là N×384, z là N×N×128). Chưa có script chạy 58 protein, tóm tắt z thành ζ rồi xóa file thô, và chưa có script tính G (`16_model_design_mcnn.md` mục 7).
3. **G chưa chốt.** Danh sách số, công cụ tính độ lộ mặt ngoài (RSA) và bộ tìm "neo khe ATP" bằng mẫu chuỗi đều ghi "chưa chọn" (`10_methodology_3d_fragments.md` mục 3 và 9). d_G chưa có nên số tham số của +G và +SGQ chưa chốt.

S và G cùng đến từ **một lần chạy Boltz apo mỗi protein** (một mẫu, không ligand), nên làm chung một lượt GPU.

## 1b. Bài học từ lần chạy bù JAK2 (1.132 aa)

Đầu vào `O60674_F3_c1` chạy **riêng** xong trong 1.709,6 giây, trong khi cả lô 6 đầu vào của cùng protein chạy hơn 6 giờ và hết giờ ở đầu vào cuối. Vì vậy script apo gọi **một đầu vào mỗi lần** và có giới hạn giờ cho mỗi lần gọi.

## 2. Các bước

| # | Việc | Máy | Ra | Kiểm |
|---|---|---|---|---|
| B0 | `tools/q_features.py`: từ 348 bảng chạm, mỗi protein lấy trung bình và lớn nhất trên F1 đến F3 của tần suất chạm mảnh, cho c0 và c1 → 4 số mỗi residue | máy này + server | `experiments/features/q/<uniprot>.npy` (N×4) | đủ 58 protein; số dòng bảng = độ dài; giá trị chỉ là 0, 1/3, 2/3, 1; không đọc nhãn |
| B1 | Nối nhóm vào `e0_train_typeIV.py`: đọc đặc trưng nhóm, lô đệm có mặt nạ, cờ thiếu, tắt nhánh Boltz của cả protein với xác suất p khi huấn luyện, tên arm, tham số `--groups` | máy này | trainer mới + gói zip mới | selftest cũ vẫn qua; số tham số +Q = 130.689; nhóm tắt thì điểm không phụ thuộc đặc trưng |
| B2 | Huấn luyện ESM2+Probe+MCNN (5 fold) và chấm bằng `e1_score_typeIV58.py` | server | `pred/ESM2-MCNN+Q-p0.3.tsv`, bảng điểm | so cạnh ESM2+MCNN; không chỉnh theo điểm test |
| A0 | `tools/s_run.py`: Boltz apo cho 58 protein, từ ngắn đến dài, mỗi protein một lần gọi, một mẫu, `msa: empty`, seed 2026, `--write_embeddings`, `--no_kernels`; có giới hạn giờ, chạy tiếp được, ghi bảng QC. Sau mỗi protein: tóm tắt ζ (trung bình hàng, trung bình cột, đường chéo của z: 384 số), lưu s (384 số), giữ cif và pLDDT, **xóa z thô** (tối đa 626 MiB mỗi protein) | server (GPU) | `experiments/features/s/`, `experiments/apo/` | số token = độ dài; hình dạng khớp pilot |
| A1 | Thử A0 trên 3 protein ngắn (CDK2, SRC, một protein khoảng 700 aa) | server (GPU) | bảng QC | CDK2: s (298, 384), z (298, 298, 128), pLDDT trung bình gần 0,911 như pilot |
| A2 | Chạy A0 cho 58 protein | server (GPU) | đặc trưng S, cấu trúc apo | giờ chạy từng protein |
| G0 | Viết bộ tính G (trong lúc GPU chạy A2): pLDDT; số hàng xóm (Cβ trong 10 Å); RSA; khoảng cách tới tâm các neo khe ATP; i/N. Bộ tìm neo từ mẫu chuỗi | máy này | `tools/g_features.py` | thử trên CDK2 và SRC (khe ATP đã biết); script **không đọc nhãn** |
| G1 | Chạy G trên 58 cấu trúc apo | máy này hoặc server | `experiments/features/g/` | đủ 58; không NaN |
| T1 | Huấn luyện +S, +G, +SGQ (5 fold) và chấm | server (sau khi GPU rảnh) | `pred/*.tsv`, bảng điểm | như B2 |
| R0 | Điền manuscript **bằng script**: Slot 2, M1 đến M4, khung Results; ca AURKA (`tools/c6_score_case.py`, fold 2) bằng điểm của DeepCoF-MCNN | máy này | bản thảo, claims | hash claim; số khớp file |

B0, B1, B2 không cần GPU rảnh và làm được ngay sau khi chốt p. A0 đến A2 và G0 chạy song song. T1 chờ A2 và G1.

## 3. Ước giờ (extrapolation từ `m3_notes.md`, chưa đo)

| Việc | Ước |
|---|---|
| A2: Boltz apo 58 protein (298 đến 1.132 aa, trung vị 524; 6 protein trên 972 aa) | khoảng 3,7 giờ nếu theo luật lũy thừa của ba điểm đã đo; 4,5 đến 5,3 giờ nếu 6 protein dài tốn gấp 2 đến 3 lần. Ghi chú M3 nói trên 972 aa chi phí tăng nhanh hơn luật đó |
| Tóm tắt z và xóa file thô | không đáng kể so với Boltz |
| Một lần huấn luyện 5 fold (đo hôm nay với ESM2+MLP và ESM2+MCNN) | khoảng nửa phút trên GPU; với nhánh S, G, Q chưa đo |
| Viết B0 + B1, A0 + A1, G0 | công việc của mình, không tính giờ máy |

## 4. Quyết định cần bạn chốt (mỗi cái có mặc định do AI đề xuất)

| # | Quyết định | Mặc định đề xuất |
|---|---|---|
| 1 | Xác suất p tắt nhánh Boltz của một protein khi huấn luyện (Slot M3) | **0,2**, chốt trước khi chạy; không chỉnh theo điểm. Lúc chấm nhánh luôn bật vì 58 protein đều có đặc trưng Q |
| 2 | Danh sách G và d_G | **5 số** theo `10_` mục 3: pLDDT, số hàng xóm (Cβ, 10 Å), RSA, khoảng cách Cβ tới tâm neo khe ATP, i/N. Khi đó +G có 131.969 tham số, +SGQ có 250.307 (tính tay, chưa chạy bằng mã) |
| 3 | Công cụ RSA | tự viết Shrake–Rupley bằng numpy (bán kính dò 1,4 Å), không cài gói mới |
| 4 | Neo khe ATP | 3 neo tìm được bằng mẫu chuỗi: vòng giàu Gly, Lys của VAIK, Asp của DFG. Bỏ hinge vì khó tìm bằng chuỗi. Protein không tìm được neo nào nhận cờ "thiếu G" |
| 5 | Lưu trữ | giữ cif apo và pLDDT; xóa z thô ngay sau khi tóm tắt |
| 6 | Công thức huấn luyện cho mọi mô hình còn lại | giống ESM2+MCNN: AdamW 1e-3, dropout 0,3, tối đa 100 epoch, dừng sớm trên validation, một seed 2026 |
| 7 | Chỗ chạy huấn luyện | trên server **sau khi** A2 xong, để không tranh GPU với Boltz |

## 5. Rủi ro

- **Giờ apo của 6 protein trên 972 aa** có thể cao hơn ước; có giới hạn giờ mỗi lần gọi và cờ "thiếu Boltz" cho protein hỏng (như `07` mục 7).
- **Cấu trúc apo từ một mẫu, `msa: empty`**: Boltz-2 đoán đúng trạng thái kinase khoảng 60 đến 80% (`10_` mục 4, mức abstract), nên G nhiễu; pLDDT đi kèm để mạng thấy độ tin cậy.
- **Neo khe ATP bằng chuỗi** có thể không có ở kinase không điển hình (giả kinase).
- **Tín hiệu của ESM2+MLP chỉ khoảng gấp đôi ngẫu nhiên** (test 2026-11-27), nên hiệu số giữa các mô hình có thể nhỏ; một seed nên chỉ là mô tả, không kiểm định, không có điều khiển nhiễu (bạn đã bỏ).
- **Điểm test của ESM2+MLP và ESM2+MCNN đã được xem**: đổi công thức huấn luyện sau này là hậu nghiệm và phải ghi như vậy; vì thế mục 4 chốt công thức trước.
- **Mô hình chính chỉ có số khi G xong.** Nếu G không dựng được thì bảng rút còn các mô hình không có G (`16_` mục 9; thứ tự dự phòng +SGQ → +SQ → ESM2+MCNN ghi ở `17_` quyết định 6).

## 5b. Tiến độ (cập nhật 2026-11-27, khoảng 18:55 giờ máy)

Bạn duyệt kế hoạch với các mặc định ở mục 4 (p = 0,2; d_G = 5; RSA tự viết; 3 neo; xóa z thô; công thức cũ; huấn luyện sau Boltz).

| Bước | Trạng thái |
|---|---|
| B0 đặc trưng Q | **xong**: 58 file (35.188 residue) trên server, `experiments/features/q/`; không protein nào không có chạm |
| B1 nối nhóm vào trainer | **xong**, selftest qua ở máy này và trên server (kiểm có thêm: tín hiệu chỉ nằm ở q thì +Q học được, ESM2+MCNN không; protein thiếu q vẫn được chấm). Trên server file tên `tools/e0_train_typeIV_g.py` để không ghi đè bản cũ |
| B2 +Q | **xong**, chạy trên **CPU** để không tranh GPU với Boltz (p = 0,2, 5 fold, một seed); điểm ở dưới |
| A0, A1 | **xong**: `tools/s_run.py` (selftest, kiểm trên embeddings của pilot CDK2: s và ζ đều (298, 384)); chạy thật CDK2: 91,6 giây, pLDDT 0,908 (pilot: 115 giây, 0,911) |
| A2 Boltz apo 58 protein | **đang chạy** từ 10:35 UTC (18:35 giờ máy); 8/58 sau 17 phút, các protein ngắn khoảng 92 đến 110 giây. Một protein chậm 180 giây vì lúc đó mình chạy huấn luyện CPU cùng lúc |
| G0 bộ tính G | **xong** (`tools/g_features.py`), thử trên 3 cấu trúc thật: neo CDK2 đúng (G11, G13, G16, K33, D145). Bộ tìm neo bản đầu (chỉ `G.G..G`) bỏ sót 23/58 protein; bản sau tìm đủ 3 neo ở 49/58, một phần ở 6 (CSF1R, KIT, CK2α, CK2α′, RIPK1, VRK1: chỉ Asp), không có ở 3 (CLK1, BMPR2, MLKL: không file G, cờ thiếu G) |
| G1, T1, R0 | chưa; chờ A2 |

ESM2+Probe+MCNN, test, **mô tả, một seed, không kiểm định** (file `boltz_e0/experiments/results/e1_scores_typeIV58_2026-11-27_with_q.md` trên server, chưa chép về máy, chưa vào manuscript):

| Mô hình | AUPR theo cụm | AUPR theo protein | AUPR gộp | AUROC | gộp, bỏ fold 0 |
|---|---|---|---|---|---|
| ESM2+MLP | 0,0879 | 0,1075 | 0,0725 | 0,7390 | 0,0529 |
| ESM2+MCNN | 0,0846 | 0,1026 | 0,0715 | 0,7217 | 0,0482 |
| ESM2+Probe+MCNN | 0,1317 | 0,1443 | 0,1007 | 0,7902 | 0,0686 |
| ngẫu nhiên | 0,0434 | 0,0604 | 0,0372 | 0,5006 | 0,0246 |

+Q cao hơn ESM2+MCNN ở mọi cột và ở cả năm fold gộp (fold 0 đến 4: 0,251, 0,079, 0,115, 0,072, 0,052 so với 0,223, 0,064, 0,060, 0,056, 0,034). Mô hình +Q khác ESM2+MCNN ở **hai** điểm: đầu vào q và việc tắt nhánh Boltz ngẫu nhiên khi huấn luyện (p = 0,2); thêm nữa, +Q chạy trên CPU còn hai mô hình kia chạy trên GPU. Không có điều khiển thay q bằng nhiễu, nên chưa nói được hiệu số do thông tin của q hay do thêm đầu vào và tham số.

Lệnh tự động: một lịch một lần lúc 21:23 giờ máy sẽ kiểm Boltz, và nếu đủ 58 thì chạy G1, T1 và chấm theo đúng các bước đã duyệt (mất nếu phiên này đóng).

## 6. Không hứa

- Không nói Boltz-2 hay MCNN làm điểm tốt hơn; mọi ô kết quả của các mô hình mới là "chưa đo".
- Không hứa giờ chạy và không hứa G dựng được cho cả 58 protein.
