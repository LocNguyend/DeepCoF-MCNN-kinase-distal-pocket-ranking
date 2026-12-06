# 10. Phương pháp (methodology) kết hợp cấu trúc 3D của Boltz-2 hoặc AlphaFold và M mảnh ligand (bản nháp 1, 2026-11-24)

Trạng thái: **nháp để bạn đọc và hiểu trước khi thực nghiệm**. Chỉ là thiết kế: không có kết quả nào, mọi con số của mô hình là "chưa đo". Soạn bằng cách làm của skill `my-dl-model-design` và `my-experimental-design`; người soạn là Claude (AI), không độc lập. Ý của bạn (nguyên văn, 2026-11-24): *"giờ tôi muốn làm lại hướng về đoạn kết hợp 3D của boltz hay alpha folding vào đây, + với k mảnh để viết methodology hướng làm trước-> tôi cần hiểu rõ phần này trước khi thực nghiệm"*.

**Ký hiệu.** Để khỏi nhầm hai chữ K: **K = 5 là số fold** (chia dữ liệu, đã chốt); **M là số mảnh ligand** (cửa B). Các file 07, 08, 09 cũ gọi số mảnh là "K"; khi đồng bộ sẽ đổi thành M.

> **Cập nhật 2026-11-24 (sau khi thiết kế thí nghiệm, `11_experimental_design.md`):** bạn **bỏ nhánh T2 (đồ thị tiếp xúc, graph attention) và các nhánh A4, A5**, và bỏ thí nghiệm giai thừa. Phần còn hiệu lực của tài liệu này: T1 (hình học, ký hiệu G), T3 (M mảnh, ký hiệu Q), cửa A (S) và quy trình mục 5. Các đoạn nói về T2, A4, A5, NC-GRAPH và "A3 + A4" bên dưới là **lịch sử**, không còn trong kế hoạch.

> **Quyết định 2026-11-24 (sau pilot M3, `experiments/m3_notes.md`): Boltz-2 cũng nhận CHUỖI ĐẦY ĐỦ, không cắt miền kinase.** Hệ quả đã đo: gọi 10 mẫu với ADP + mảnh minh họa tốn 164 s (298 residue), 400 s (536), 1.318 s (972, GPU đỉnh 16.018 MiB trên 16.380); `msa: empty`. Ngoại suy (không đo): khoảng 13,5 giờ mỗi mảnh ở điều kiện có ADP cho 94 protein dài tối đa 1.000 residue; hai điều kiện, M = 5 khoảng 135 giờ GPU. Protein không chạy nổi trên GPU 16 GB nhận cờ **"thiếu đặc trưng Boltz" theo cả protein** (như thiết kế cũ ở `07` mục 7): giới hạn độ dài chưa chốt (đề xuất 1.000 residue, 23 protein dài hơn bị cờ; chờ kết quả A9VBW0 1.911 residue). **Số mẫu khuếch tán mỗi lần gọi = 3** (bạn chốt 2026-11-24 sau M3b: 214,5 s so với 400,3 s của 10 mẫu cho SRC); các chỗ ghi "10 mẫu" bên dưới nói về CAFE hoặc về phép đo, không phải kế hoạch. **M = 3 (chốt 2026-11-24). Ba mảnh đã chọn (bạn đồng ý 2026-11-24, chọn trước khi chạy, không đổi sau khi thấy điểm): F1 indole `c1ccc2[nH]ccc2c1`; F2 3-hydroxypyridine `Oc1cccnc1` (bạn chốt thay benzamide 2026-11-24, vì benzamide là ligand nhãn UNU của PRKACA 6SNX, Tanimoto 1,000; F2 mới: Tanimoto lớn nhất 0,364, chứa trong 1/626 ligand nhãn; số liệu `experiments/frag_independence_2026-11-24.txt`); F3 4-methylpiperidine `CC1CCNCC1`** (ba lớp tương tác: thơm kỵ nước, phân cực cho/nhận liên kết hydro, amin mang điện dương; chọn từ kiến thức hóa học chung, không từ thư viện, ban đầu ghi là không từ ligand của bất kỳ kinase nào, nhưng phép kiểm cho thấy câu đó sai với F2; F1 Tanimoto lớn nhất 0,462, chứa trong 45/626; F3 0,240, chứa trong 17/626; 43 ligand nhãn không có cấu trúc để kiểm). **MSA: chuỗi đơn (`msa: empty`), bạn chốt 2026-11-24; chuỗi không rời server; hệ quả: Boltz-2 không có thông tin tiến hóa nên cấu trúc và đặc trưng có thể kém hơn khi có MSA, chưa đo. Bộ chạy đã viết và thử trên P24941 (tools/q_run.py, 6 đầu vào trong một lần gọi: 361 giây, đỉnh GPU 4.799 MiB; xem experiments/m3_notes.md). Không đặt giới hạn độ dài: chạy cả 117 protein (bạn chốt 2026-11-24, "chắc chạy all vẫn chạy được"; đây là giả định, chưa đo trên protein dài hơn 1.911 residue); lần gọi nào lỗi (hết bộ nhớ hoặc quá thời gian) thì ghi cờ "thiếu đặc trưng Boltz" cho protein đó SAU khi chạy, kèm nguyên nhân. Còn mở: ngưỡng độc lập với ligand nhãn (chưa đặt)**; với chuỗi đầy đủ chi phí nằm ngoài ngân sách nếu M = 5 và 10 mẫu.

## 0. Hiểu trong năm phút

**Bài toán.** Cho chuỗi một kinase, dự đoán với **mỗi residue** xác suất nó chạm một phân tử ở ngoài khe ATP. Hiện ta có ESM-2 (đọc chuỗi, chưa biết hình học) và một ít tóm tắt từ Boltz-2.

**"3D" thêm được gì.** Hai residue xa nhau trong chuỗi có thể sát nhau trong không gian và cùng tạo một túi gắn thuốc. Mô hình chỉ đọc chuỗi phải *đoán* điều này; nếu có cấu trúc 3D dự đoán, ta *cho nó biết* residue nào là hàng xóm trong không gian, residue nào lộ ra mặt ngoài, residue nào ở xa khe ATP.

**Có ba cách đưa 3D vào, từ rẻ đến đắt, mỗi cách là một "nhánh" so được với nhau:**

| Nhánh | Ý tưởng bằng lời | Cần chạy gì | Cần ligand? |
|---|---|---|---|
| **T1. Hình học của cấu trúc apo** | Dự đoán cấu trúc kinase từ chuỗi (không ligand), rồi tính cho mỗi residue vài con số: lộ ra ngoài bao nhiêu, bao nhiêu hàng xóm, cách khe ATP bao xa, độ tin cậy cấu trúc | Boltz-2 (hoặc cấu trúc AlphaFold DB có sẵn) một lần mỗi protein | không |
| **T2. Đồ thị tiếp xúc** | Nối hai residue nếu sát nhau trong 3D; để mạng mỗi residue "hỏi ý" hàng xóm trong không gian (graph attention) | như T1 | không |
| **T3. M mảnh ligand (cửa B)** | Thả một mảnh phân tử nhỏ vào kinase bằng Boltz-2, nhiều mảnh, nhiều lần; residue nào hay nằm cạnh mảnh thì có thể là chỗ gắn | Boltz-2 dựng phức, 234 × M lần gọi | chỉ mảnh cố định, không phải thuốc của protein |

**Điều quan trọng cần nhớ.** Boltz-2 và AlphaFold đã học từ các phức trong PDB, trong đó có chính loại phức tạo ra nhãn của ta. Vì bạn bỏ lát cắt thời gian, ta **không tách được** "3D cho thông tin thật" khỏi "mô hình nhớ phức đã thấy" (xem `09_` mục 13). Mọi hiệu số giữa các nhánh chỉ được đọc là **mô tả**.

## 1. Bức tranh tổng thể của quy trình

```
chuỗi UniProt (117 protein)
 │
 ├─[A] ESM-2 650M ──────────────────────────────► E  : N × 1280        (đã có trong thiết kế)
 │
 ├─[B] Boltz-2, KHÔNG ligand ──┬─ s, z (tóm tắt) ─► S, Zs : N × 384 mỗi cái   (cửa A, đã có)
 │                             └─ tọa độ 3D (mmCIF) ─► [T1] đặc trưng hình học : N × g
 │                                                  └► [T2] đồ thị tiếp xúc : cạnh i–j nếu gần nhau
 │
 ├─[B′] (tùy chọn) cấu trúc AlphaFold DB của cùng UniProt ► cùng T1, T2 (nguồn 3D thứ hai)
 │
 └─[C] Boltz-2 + M mảnh × 2 điều kiện (có ADP chặn / không) × 10 mẫu ► [T3] q : N × 4
                                                                       (tần suất chạm, trung bình và lớn nhất theo mảnh)
        │
        ▼  mạng học (có học): trộn E, S, Zs, T1, q (cổng theo residue); T2 nếu dùng graph attention
        ▼  xác suất mỗi residue ► chấm bằng 5 fold theo cụm, 1 seed
```

Mọi thứ trong khung [A], [B], [B′], [C] **đóng băng**: chạy một lần mỗi protein, lưu đệm, không học gì từ nhãn của ta. Chỉ mạng ở cuối có học.

## 2. Nguồn 3D: Boltz-2 hay AlphaFold

| Nguồn | Cái nhận được | Giấy phép và truy cập (đã đọc 2026-11-24) | Ghi chú cho đề tài |
|---|---|---|---|
| **Boltz-2** (mặc định) | tọa độ mmCIF, `plddt_*.npz`, `s`, `z`, độ tin cậy; **dựng được phức có ligand** | mã và trọng số MIT (README repo, đã đọc trước); tài liệu dự đoán đã đọc: input YAML có `sequences` (protein, ligand bằng `smiles` hoặc `ccd`), `constraints` (`bond`, `pocket`, `contact`), cờ `--diffusion_samples` (mặc định 1), `--recycling_steps` (3), `--sampling_steps` (200), `--output_format` (mmcif mặc định), `--use_msa_server`, `--use_potentials` | cần GPU; M3 chưa đo; MSA nguồn chưa quyết |
| **AlphaFold DB** (cấu trúc AF2 có sẵn theo UniProt) | tọa độ + pLDDT, **không** dựng phức ligand | giấy phép **chưa kiểm** trong phiên này (kiến thức chung: CC-BY 4.0, phải xác nhận) | rẻ, không cần GPU; chỉ làm nguồn 3D apo (T1, T2), không làm được T3; protein quá dài có thể bị chia mảnh (chưa kiểm) |
| **AlphaFold 3** | dựng phức ligand | trọng số **chỉ cho tổ chức phi thương mại, phải xin qua biểu mẫu, không được chia sẻ lại**; kết quả cũng có điều khoản riêng (`WEIGHTS TERMS OF USE` và `OUTPUT TERMS OF USE`, đọc qua các bản sao, **chưa đọc trên trang gốc**); cutoff huấn luyện 2021-09-30 từ nguồn thứ cấp, chưa kiểm | **chưa dùng**: chưa có trọng số, phải xin phép Google, và điều khoản cần bạn đọc |
| **AlphaFold 2 pair representation** | `z` kiểu AF2BIND (hồi quy logistic trên đặc trưng cặp) | chưa kiểm | phương án thay Boltz-2 ở cửa A, hoãn (`07` mục 6) |

**Đề xuất (mặc định, bạn quyết):** Boltz-2 là nguồn chính cho cả T1, T2, T3 (một công cụ, một giấy phép, một lần cài). AlphaFold DB làm **nguồn 3D thứ hai chỉ cho T1 và T2**, như một đối chứng "3D từ mô hình khác": cùng mạng, đổi nguồn tọa độ, xem điểm có đổi không. AlphaFold 3 để sau.

## 3. T1: đặc trưng hình học từ cấu trúc apo

Với cấu trúc apo (tọa độ từ Boltz-2 không ligand, hoặc AlphaFold DB), tính cho mỗi residue i một vector g_i nhỏ (khoảng 6 đến 10 số), mọi con số **không dùng nhãn**:

| Đặc trưng | Nghĩa | Cách tính (đề xuất) | Công cụ |
|---|---|---|---|
| độ tin cậy | cấu trúc ở residue này đáng tin đến đâu | pLDDT của residue (Boltz-2: `plddt_*.npz`; AlphaFold DB: cột pLDDT) | có sẵn |
| số hàng xóm | residue nằm sâu hay lộ | số Cβ (Cα với Gly) trong 10 Å | tự viết, vài dòng numpy |
| độ lộ mặt ngoài | residue có ra bề mặt không | diện tích bề mặt tiếp xúc dung môi tương đối (RSA) | cần chọn công cụ (chưa chọn) |
| khoảng cách tới khe ATP | residue cách khe ATP bao xa | khoảng cách từ Cβ tới tâm các residue neo của khe ATP (hinge, vòng giàu Gly, Lys của VAIK, Asp của DFG), tìm **bằng mẫu chuỗi**, không bằng nhãn | cần viết bộ tìm mẫu; chưa làm |
| vị trí tương đối trong chuỗi | đầu hay cuối chuỗi | i/N | đã có ở BL-AA |

Lý do cần "khoảng cách tới khe ATP": nhãn của ta là chạm ligand **ngoài** khe ATP. Một mạng chỉ đọc chuỗi chưa biết khe ATP nằm đâu trong không gian. **Rủi ro rò rỉ:** neo khe ATP phải được định nghĩa từ chuỗi và motif kinase, không từ ligand nào trong tập nhãn.

## 4. T2: đồ thị tiếp xúc và graph attention

- **Nút** = residue; nút mang vector đã trộn h_i (ESM-2, S, Zs, T1).
- **Cạnh** i–j nếu khoảng cách Cβ–Cβ ≤ d₀ (đề xuất d₀ = 10 Å, siêu tham số chưa chọn).
- **Đặc trưng cạnh:** khoảng cách (mã hóa RBF), khoảng cách trong chuỗi (log |i−j|), và, tùy chọn, `z_ij` của Boltz-2 nén xuống 16 chiều.
- **Mạng:** 2 lớp graph attention (kiểu GATv2, rộng 64, đặc trưng cạnh 16): mỗi residue lấy trung bình có trọng số của hàng xóm trong không gian. Tham số thêm khoảng **27.520** (tính ở `07` mục 7b bằng `param_count.py`), tổng khoảng 143 nghìn.
- **Khác bản trước:** `07` chọn nền MLP và "tạm bỏ" đổi nền mạng. Việc bạn muốn kết hợp 3D mở lại quyết định đó: T2 là nhánh đổi nền mạng. Đề xuất giữ nguyên MLP làm nền so sánh và thêm T2 như một nhánh riêng, để hiệu số chỉ do 3D.

**Cảnh báo về chất lượng cấu trúc.** Boltz-2 dự đoán đúng state kinase khoảng 60 đến 80% và hay trôi về dạng không ligand (KinConfBench, mức abstract). Cạnh trong đồ thị vì thế là **xấp xỉ**; nút có pLDDT thấp (đề xuất dưới 50, ngưỡng chưa chọn) nên che hoặc giảm trọng số. Protein rất dài (TWITCHIN 7.158 residue) không chạy được Boltz-2 trong 16 GB (chưa đo): cờ "thiếu 3D" như cờ "thiếu Boltz-2" của `07` mục 7.

## 5. T3: M mảnh ligand (cửa B), từng bước

### 5.1. Mảnh ligand là gì và vì sao dùng

Một **mảnh** là một phân tử nhỏ (khoảng 8 đến 20 nguyên tử nặng, khoảng 150 đến 250 Da). Ý tưởng của CAFE (Purnomo, Sun, Head-Gordon, bioRxiv 2026, đã đọc toàn văn, chưa đọc supplementary): nếu ta cho Boltz-2 dựng kinase cùng một mảnh, mảnh sẽ nằm ở đâu đó trên protein. Không chặn gì thì mảnh thường rơi vào khe ATP (CAFE: chỉ khoảng 11,7% mẫu nằm ngoài khe ATP). **Nếu thêm ADP chiếm khe ATP trước**, mảnh bị đẩy sang chỗ khác, và tỉ lệ nằm ngoài khe ATP tăng lên 85,0%. Những chỗ mảnh hay nằm khi khe ATP đã bị chặn là **ứng viên túi ngoài khe ATP**.

### 5.2. Quy trình cho một protein

```
với mỗi mảnh m = 1..M:
    điều kiện c0 (không chặn):  YAML = [protein, mảnh m]                  ► 3 mẫu cấu trúc
    điều kiện c1 (ADP chặn):    YAML = [protein, ADP, mảnh m]            ► 3 mẫu cấu trúc
    với mỗi residue i, mỗi điều kiện c:
        f(i,m,c) = (số mẫu trong 3 mà có nguyên tử nặng của residue i cách nguyên tử nặng của mảnh m ≤ 4 Å) / 3
tổng hợp qua M mảnh:
    q_mean(i,c) = trung bình_m f(i,m,c)        q_max(i,c) = lớn nhất_m f(i,m,c)
► đặc trưng q(i) = [q_mean(i,c0), q_max(i,c0), q_mean(i,c1), q_max(i,c1)]   (N × 4)
```

- **Ngưỡng 4 Å** trùng với quy tắc của nhãn (`b3_labels.py`), nên "chạm mảnh" và "chạm ligand thật" cùng thước. CAFE chấm bằng khoảng cách tâm khối của mảnh, không theo residue: cách theo residue là lựa chọn của ta.
- **Với 3 mẫu, f(i,m,c) chỉ nhận 4 giá trị (0; 0,33; 0,67; 1)**: thô; sau khi lấy trung bình qua M mảnh thì q_mean mịn hơn nhưng vẫn là ước lượng thô. Chưa kiểm việc bớt từ 10 xuống 3 mẫu có làm đổi tần suất chạm không.
- **Điều kiện c0** vừa là đối chứng vừa cho thấy phần khe ATP; **c1** là điều kiện chính (kênh 4 trong `07`).
- **Không chọn mẫu theo ipTM:** CAFE báo ipTM không phân biệt hai loại vị trí. Dùng cả 3 mẫu.
- **Không dùng `pocket` hay `contact` constraint với residue lấy từ nhãn** (YAML của Boltz-2 có hai ràng buộc này; dùng chúng với residue đúng đáp án là rò đáp án). Nếu muốn ràng buộc để giữ ADP ở khe ATP thì chỉ dùng residue neo lấy từ mẫu chuỗi (mục 3), và coi là tùy chọn, không phải mặc định.
- **Kiểm chất lượng bước c1:** ADP có thật nằm ở khe ATP không (khoảng cách tới các residue neo, mục 3)? Nếu ADP trôi đi thì mẫu đó không chặn khe ATP; ghi lại tỉ lệ.
- **Dung lượng:** mỗi mẫu là một file mmCIF khoảng vài trăm KB; với M = 5 là 94 × 5 × 2 × 3 = **2.820 file** (phép tính, chưa đo; 94 protein chạy được). Quy trình phải **tính tần suất chạm ngay rồi xóa file**, giống cách xử lý `z`.

### 5.3. Chọn M mảnh

**Ràng buộc bắt buộc (từ đọc CAFE, `07` mục 6b):**
1. Mảnh **cố định cho mọi protein** và **không cắt từ ligand của bất kỳ cấu trúc nào trong tập nhãn** (CAFE lấy mảnh từ ligand tinh thể của chính kinase đang thử; ở ta đó là lộ đáp án).
2. Không chọn mảnh theo kết quả của protein đang được chấm.
3. Danh sách M mảnh được **chốt trước** khi chạy trên 117 protein.

**Cách chọn (đề xuất, bạn quyết):** lấy một danh sách mảnh từ thư viện thương mại độc lập (CAFE dùng thư viện Enamine High Fidelity 1.920 hợp chất dưới 250 Da, chọn 300 theo đa dạng max-min trên Morgan fingerprint); chọn M mảnh bằng **max-min đa dạng** để M mảnh khác nhau về hóa học. Vì CAFE báo hóa học của mảnh ảnh hưởng chỗ rơi (mảnh nhiều N và nhiều vòng thơm hay rơi vào khe ATP khi không chặn), đa dạng là có lý do. **Kiểm rò rỉ hóa học:** tính độ giống (Tanimoto, Morgan fingerprint) giữa từng mảnh và các ligand Type III/IV của 835 cấu trúc nhãn, **báo số đo**; ngưỡng chấp nhận là quyết định của bạn, chưa đặt. Danh sách thư viện cần tải: kích thước và giấy phép chưa biết; cần phép của bạn.

### 5.4. M bằng bao nhiêu và chi phí

**Số mẫu mỗi lần gọi = 3 (bạn chốt 2026-11-24).** **Chạy cả 117 protein, không giới hạn độ dài (bạn chốt 2026-11-24).** Số lần gọi Boltz-2 = 117 × M mảnh × 2 điều kiện = **234 × M** (M = 3: 702 lần). Các con số theo 94 protein ≤ 1.000 residue ở dưới là phần ngắn của việc này; 23 protein dài hơn 1.000 cộng thêm: một phép ngoại suy cũ cho 10 mẫu, một mảnh, một điều kiện là khoảng 37 giờ, nhưng chính m3_notes ghi con số này có lẽ quá thấp (protein dài tốn bộ nhớ theo N², GPU 16 GB; A9VBW0 1.911 residue chạy apo hơn 35 phút rồi tôi dừng; z của TWITCHIN 7.158 residue riêng đã khoảng 13 GB ở fp16). Ước lượng thô cận dưới cho phần dài ở M = 3 (nhân 0,54 cho 3 mẫu, nhân 2 điều kiện, nhân 3 mảnh, chưa kể gom lô): khoảng 120 giờ; tổng với phần ngắn khoảng 150 giờ trở lên, chưa tính lượt apo. Không đo, và các protein dài nhất có thể hết bộ nhớ. Cách xử lý: chạy từ protein ngắn đến dài, ghi lỗi từng lần gọi, protein nào lỗi thì nhận cờ "thiếu đặc trưng Boltz" kèm nguyên nhân; việc thiếu đặc trưng ở một số protein cần được báo cáo.

**Đã đo (M3 và M3b, `experiments/m3_notes.md`).** SRC (536 residue, ADP + indole, `msa: empty`): 1 mẫu 163,7 s; 3 mẫu 214,5 s; 5 mẫu 267,6 s; 10 mẫu 400,3 s, tức khoảng 136 s cố định cộng 26,35 s mỗi mẫu.

**Ngoại suy (không phải đo).** Lấy 13,5 giờ (ngoại suy cho 10 mẫu, 94 protein ngắn, một điều kiện) nhân tỉ lệ 214,5 / 400,3 = 0,54 của SRC (giả định tỉ lệ này đúng với mọi độ dài; chưa kiểm), rồi nhân 2 điều kiện (giả định điều kiện không ADP tốn bằng điều kiện có ADP; chưa đo):

| M | số lần gọi | thời gian GPU ước tính |
|---|---|---|
| 1 | 188 | khoảng 14,5 giờ |
| 2 | 376 | khoảng 29 giờ |
| 3 | 564 | khoảng 43 giờ |
| 5 | 940 | khoảng 72 giờ (3 ngày) |
| 10 | 1.880 | khoảng 145 giờ (6 ngày) |

**Gom nhiều YAML trong một tiến trình `boltz` (M3c, đã đo trên SRC):** 4 đầu vào mất 655,6 s; đầu vào đầu tiên khoảng 213 s (bằng gọi riêng), mỗi đầu vào sau khoảng 146 s. Khoảng 68 s mỗi lần gọi là phần khởi động dùng chung, 68 s còn lại là phần riêng của mỗi đầu vào. Nếu gom lô dài, mỗi đầu vào tiết kiệm tới 32% (214,5 → 146 s với SRC). Ngoại suy (không đo, nhân 0,68; protein dài tiết kiệm ít hơn): khoảng 9,9 giờ mỗi mảnh cho 94 protein, tức M = 1, 2, 3, 5, 10 khoảng 9,9; 20; 30; 49; 99 giờ.

Thêm: lượt apo (1 mẫu) cho 94 protein khoảng 5,3 giờ (ngoại suy). **Chưa tính** MSA thật (sẽ tốn thêm). M lớn cho ước lượng tần suất chạm ổn hơn nhưng tốn gần tuyến tính; CAFE dùng hàng trăm mảnh trên 5 kinase. **M = 3 (bạn chốt 2026-11-24):** 94 × 3 × 2 = 564 lần gọi, khoảng 30 giờ GPU ngoại suy khi gom lô (khoảng 43 giờ nếu gọi riêng từng lần), chưa tính MSA thật và lượt apo.

### 5.5. Ví dụ minh họa (số giả định để hiểu cách tính, **không phải đo**)

SRC người (P12931, 536 residue). Giả sử với mảnh m = 3 ở điều kiện c1, trong 3 mẫu có 2 mẫu mảnh nằm trong 4 Å của residue 280 thì f(280, 3, c1) = 0,67. Nếu qua M = 5 mảnh, f của residue 280 là 0,67; 0,0; 0,33; 0,0; 0,0 thì q_mean = 0,2 và q_max = 0,67. Vector q của residue 280 là [q_mean(c0), q_max(c0), 0,2, 0,67]; mạng học xem bốn số này có giúp đoán nhãn của residue 280 không. Nhãn thật của residue 280 (một trong 17 residue dương của SRC) **không bao giờ vào đặc trưng**.

## 6. Mạng học: các nhánh và cách so sánh

Nền (từ `07`, `08`): ESM-2 → Linear 1280→64 + LayerNorm → MLP; thêm nhánh bằng cổng theo residue. Các nhánh mới, **cùng mạng, chỉ khác công tắc** (hiệu số chỉ do phần được bật):

| Nhánh | Bật | Tham số (khoảng) | Câu hỏi | Trạng thái |
|---|---|---|---|---|
| A0 | ESM-2 | 86.337 | nền | đã đặc tả (`07`) |
| A1 | + `s`, Zs (cửa A) | 115.587 | thông tin cặp của Boltz-2 | đã đặc tả |
| **A2′** | + T3 (q: 4 kênh) | khoảng 115.9 nghìn, kênh q thay hai kênh cũ (`07` C3); số chính xác chưa tính lại | M mảnh có mang thông tin | **sửa**: 4 kênh thay 2 |
| **A3** | + T1 (hình học g) | cộng khoảng vài trăm tham số (Linear g→64), chưa tính bằng `param_count.py` | 3D apo cho thêm điều gì | **mới** |
| **A4** | + T2 (graph attention) | cộng khoảng 27.520 | hàng xóm trong không gian giúp không | **mới** |
| A5 | A3 + A4 + T3 | khoảng 145 nghìn | tổng hợp | chỉ sau khi các nhánh trên có số |

**Điều khiển (mỗi nhánh có một):**
- **NC-RANDOM:** thay đặc trưng bằng nhiễu cùng số chiều, cùng trung bình và phương sai.
- **NC-SHUFFLE:** xáo đặc trưng giữa các residue trong cùng protein.
- **NC-GRAPH:** (cho T2) dùng đồ thị tiếp xúc của **protein khác** hoặc đồ thị ngẫu nhiên cùng bậc: xem mạng có thật sự dùng hình học, hay chỉ dùng thêm tham số.
- **NC-FRAG-ATP:** (cho T3) kênh c0 coi như kênh mảnh "ở khe ATP"; so với c1 để xem chỗ ngoài khe ATP có thông tin riêng (H2).
- **NC-REPEAT:** chạy lại cùng một mảnh với hạt giống khác: đo độ ồn của chính phép dựng.
- **Nguồn 3D khác (AlphaFold DB):** đổi nguồn tọa độ, xem điểm có đổi không.

**Phép so và cách chấm:** như `03` mục 6: 5 fold theo cụm, 1 seed, điểm out-of-fold gộp (micro và macro AUPR, AUROC). Chỉ ghi số của từng nhánh (không tính hiệu số); macro AUPR theo protein ngẫu nhiên là 0,057 và theo cụm là 0,043, không phải 0,029 (`11_experimental_design.md`).

## 7. Rò rỉ và ghi nhớ (nói bằng lời đơn giản)

1. **Ghi nhớ của Boltz-2 và AlphaFold.** Cả hai đã học từ phức PDB trước 2023-06-01 (Boltz-2) hoặc 2021-09-30 (AlphaFold 3, từ nguồn thứ cấp) và AlphaFold 2 từ PDB trước đó nữa. Ít nhất 96 trong 103 protein đã đo đã có cấu trúc trước mốc Boltz-2. Một mảnh được đặt vào chỗ Boltz-2 "nhớ" có ligand thật, hay cấu trúc apo của nó mang dạng đã thấy ở tinh thể, đều có thể cho nhãn rất đúng mà không có "hiểu biết gắn kết". **Không còn lát cắt để tách điều này.** Điều khiển NC-REPEAT, NC-SHUFFLE, NC-GRAPH chỉ loại được lỗi dung lượng và lỗi quy trình, không loại được ghi nhớ.
2. **Tọa độ của protein đang được chấm.** Mọi cấu trúc 3D dùng là **dự đoán từ chuỗi**, không dùng tinh thể của chính protein (tinh thể có ligand nằm đúng chỗ nhãn).
3. **Mảnh ligand** không cắt từ ligand nhãn (mục 5.3).
4. **Khe ATP** định nghĩa từ mẫu chuỗi (mục 3), không từ ligand.
5. **Chia fold theo cụm** loại họ hàng ở mức chuỗi đầy đủ, nhưng 109/117 protein vẫn có họ hàng vùng kinase ở fold khác; cấu trúc 3D của họ hàng cũng gần nhau, nên T1 và T2 có thể "mượn" hình dạng của họ hàng đã thấy.

## 8. Kế hoạch thực hiện, từng bước (chưa làm bước nào)

| Bước | Việc | Cần | Ra | Kiểm |
|---|---|---|---|---|
| S0 | Cài và thử Boltz-2 trên server (hoặc máy khác), ghi phiên bản, kiểm `s.shape`, `z.shape` | phép ghi và chạy trên server; MSA: nguồn chưa quyết | một lần chạy thử trên một protein ngắn | hình dạng thật so với 384 và 128 |
| S1 | **M3:** đo giờ và GPU của Boltz-2 trên 3 protein (apo; M = 5 mảnh × 2 điều kiện) | S0 | bảng chi phí | ghi lại độ dài lớn nhất chạy được trên 16 GB |
| S2 | Chốt M, danh sách mảnh, độ giống với ligand nhãn | phép tải danh sách mảnh; bạn quyết ngưỡng | danh sách mảnh đã đóng băng | tính Tanimoto và báo |
| S3 | Bộ tìm neo khe ATP từ mẫu chuỗi; kiểm trên các protein đã biết khe ATP | tự viết | neo cho 117 protein | khớp tay trên vài protein |
| S4 | Chạy Boltz-2 apo cho 117 protein, lưu `s`→Zs, `plddt`, tọa độ→g_i và đồ thị, xóa file thô | S0, S1 | đặc trưng T1, T2, cửa A | kiểm số token bằng N |
| S5 | (tùy chọn) tải cấu trúc AlphaFold DB 117 protein, tính T1, T2 | phép tải, giấy phép | nguồn 3D thứ hai | kiểm khớp chuỗi UniProt |
| S6 | Chạy M mảnh × 2 điều kiện × 117 protein, tính q, xóa file thô | S2, S4 | đặc trưng T3 | tỉ lệ ADP ở khe ATP |
| S7 | M2: chấm thô bản đồ q (không huấn luyện) trên 117 protein | S6 | AUPR của q | độ ồn từ NC-REPEAT |
| S8 | Huấn luyện các nhánh (A0, A1, A2′, A3, A4) trên 5 fold, 1 seed; điều khiển | đặc trưng đã đóng băng | dự đoán out-of-fold | selftest hình dạng, mặt nạ, rò rỉ (`07` mục 9) |
| S9 | Báo cáo bằng `tools/report_metrics.py` | S8 | bảng E0 đến E5 của `11_` | ghi post hoc, 1 seed |

E0 (BL-AA, A0) không cần S0 đến S7 và có thể làm trước.

## 9. Quyết định để trống (của bạn), kèm mặc định đề xuất

1. **Nguồn 3D:** Boltz-2 làm chính; AlphaFold DB làm nguồn thứ hai cho T1 và T2 (cần phép tải, giấy phép chưa kiểm); AlphaFold 3 để sau.
2. **Nhánh nào vào bản đầu:** mặc định A2′ (T3), A3 (T1), A4 (T2), mỗi nhánh một điều khiển. Hoặc chỉ T3 và T1 trước, T2 sau (T2 là đổi nền mạng).
3. **M và danh sách mảnh:** mặc định chạy thử M = 5 trên 3 protein (M3), chốt M sau; chọn theo đa dạng max-min từ thư viện thương mại độc lập; ngưỡng độ giống với ligand nhãn: bạn đặt.
4. **Chất chặn:** ADP (như CAFE). Không dùng ADP cộng ligand allosteric đã biết ("chặn đôi", cần ligand nhãn).
5. **Siêu tham số 3D:** d₀ = 10 Å, che nút pLDDT dưới 50, 4 Å cho tiếp xúc mảnh (trùng nhãn): mặc định; bạn có thể đổi trước khi chạy.
6. **MSA cho Boltz-2:** máy chủ ngoài hay cục bộ trên server (chưa quyết).
7. **Công cụ RSA và tìm neo khe ATP:** chưa chọn.
8. **Nghĩa của "có khác" với 1 seed:** chưa đặt; độ lệch giữa seed chưa đo.

## 10. Rủi ro

- **Ghi nhớ không tách được** (mục 7, 1).
- **Cấu trúc apo sai state hoặc trôi:** cạnh đồ thị và hình học chỉ là xấp xỉ.
- **Điểm mù orthosteric:** nếu ADP không chặn được khe ATP, mọi mảnh rơi vào khe ATP, kênh c1 giống kênh c0 (H2R-lệch).
- **Chi phí:** 234 × M lần gọi, thời gian chưa đo; chuỗi dài không chạy được.
- **Dung lượng mô hình so với dữ liệu:** A4 có khoảng 143 nghìn tham số, so với 2.597 dương (khoảng 55 tham số mỗi dương ở phần train).
- **Chỉ 1 seed:** không đo được độ lệch giữa seed; nhánh này sang nhánh kia khác nhau có thể chỉ là nhiễu.
- **Số đơn vị độc lập nhỏ:** 81 cụm; cụm lớn nhất (27% số dương) đứng một mình ở fold 0.
- **Thông tin chưa kiểm:** `--write_embeddings` không có trong tài liệu dự đoán đã đọc ngày này (có trong mã `main.py`, đọc trước); số hiệu 384 và 128 chưa xác nhận cho Boltz-2.

## 11. Không hứa

- Không nói 3D hay mảnh ligand làm điểm tốt hơn; mọi ô kết quả "chưa đo".
- Không nói hiệu số của nhánh có Boltz-2 hoặc AlphaFold là "thông tin thật": có thể là ghi nhớ.
- Không nói tìm được túi **mới**; không nói residue dự đoán là "chỗ thuốc gắn được"; không nói khái quát cho kinase khác họ.
- Không dùng AlphaFold 3 khi chưa có phép và chưa đọc điều khoản trên trang gốc.

## 12. Nguồn đã đọc cho tài liệu này

- Tài liệu dự đoán của Boltz (`docs/prediction.md`, đọc 2026-11-24 qua WebFetch): cấu trúc YAML, ràng buộc, cờ và file đầu ra.
- AlphaFold 3: kết quả tìm kiếm về điều khoản trọng số và kết quả (các bản sao `WEIGHTS TERMS OF USE`, `OUTPUT TERMS OF USE` và README của kho `google-deepmind/alphafold3`; nguồn thứ cấp, **chưa đọc trang gốc**); giấy phép mã nguồn có hai bản tin mâu thuẫn, chưa kiểm.
- CAFE: toàn văn (`sources/CAFE_full_text_notes_2026-11-24.md`).
- Dự án: `03`, `07`, `08`, `09`, `dataset_v2/c4_split_k5_summary.txt`.
