# Quy tắc predicted pocket — khai báo ngày 2026-12-01, trước khi đọc bất kỳ điểm model nào

File này khoá hai mục còn lại của mục 0 trong `01_revision_plan.md`: **mục 1** (cách gom predicted pocket từ điểm residue) và **mục 2** (công thức điểm của một pocket). Bốn mục kia đã khoá ở `04_rules_pocket_2026-12-01.md` (P1–P6 và phụ lục A), và **không sửa gì ở đây**.

Lúc viết file này tôi đã kiểm kê định dạng dữ liệu trên server (tên file, tên cột, số protein, số fragment) nhưng **chưa đọc một giá trị điểm nào** của bất kỳ model nào. Các con số dùng để biện minh cho tham số dưới đây đều lấy từ **phía nhãn** — phân bố kích thước reference pocket của giai đoạn B — chứ không từ điểm dự đoán.

## Dữ liệu trên server GPU

Gốc: `C:/jupyter/Luck/ATPbinding-botlz/boltz_e0`.

| Thứ | Đường dẫn | Định dạng |
|---|---|---|
| Cấu trúc apo Boltz-2 (nhóm G) | `experiments/apo/structures/<UniProt>.cif` | 58 file, mmCIF, **số residue = vị trí UniProt** vì cấu trúc giữ nguyên chuỗi đầy đủ từ residue 1 |
| Điểm out-of-fold của các model | `experiments/pred/<model>.tsv` | cột `uniprot`, `position`, `score` |
| Tần số tiếp xúc probe (nhóm Q) | `experiments/q/contacts/<UniProt>_F<1-3>_c<0,1>.tsv` | cột `residue`, `f_fragment`, `f_adp`; 3 fragment × 2 điều kiện |
| P2Rank 2.5.1 (profile alphafold, chạy trên chính cấu trúc apo đó) | `external/p2rank_out/<UniProt>.cif_predictions.csv` và `..._residues.csv` | `predictions`: `rank`, `score`, `probability`, `center_x/y/z`, `residue_ids` (dạng `A_139`); `residues`: `chain`, `residue_label`, `score`, `zscore`, `probability`, `pocket` |

Bốn phương pháp của bảng chính, theo bảng tên model đã chốt:

1. **P2Rank** — pocket và **thứ hạng gốc của chính nó**, không dựng lại.
2. **Probe-only (nhóm Q, không mạng neural)** — baseline giáo sư nói là bắt buộc.
3. **ESM2+Probe+MCNN** = `experiments/pred/ESM2-MCNN+Q-p0.3*.tsv`.
4. **DeepCoF-MCNN** = `experiments/pred/ESM2-MCNN+SGQ-p0.3*.tsv` (model prespecified của bài).

## Q1. Điểm residue của baseline probe-only

Chưa từng dùng nhóm Q làm điểm trực tiếp, nên phải định nghĩa ở đây:

- Điểm của một residue = **lớn nhất** `f_fragment` trên các fragment có sẵn, tính **riêng cho mỗi điều kiện**: `c0` (không chặn) và `c1` (có ADP chiếm khe ATP). Hai dòng riêng trong bảng chính.
- Lấy `max` chứ không `mean` vì một khoang gắn được **bất kỳ** fragment nào cũng là ứng viên đáng xét; báo thêm bản `mean` làm phép kiểm độ bền, cùng lúc.
- Fragment thiếu thì bỏ qua và **ghi rõ**: `experiments/q/q_qc.tsv` cho thấy 563/565 lần chạy `ok`, hai lần thất bại là `O60674_F3_c1` (JAK2, thuộc tập 44) và `Q9NSY1_F3_c1`. Vậy JAK2 ở điều kiện `c1` chỉ có 2 trong 3 fragment.
- Cột `f_adp` **không** dùng làm điểm; nó để kiểm ADP có thật sự chiếm khe ATP hay không (giai đoạn E).

## Q2. Cách gom predicted pocket từ điểm residue (mục 1)

Áp **y nguyên** cho cả ba phương pháp có điểm theo residue (probe-only, ESM2+Probe+MCNN, DeepCoF-MCNN). P2Rank không qua bước này vì dùng pocket gốc của nó.

1. **Hạt giống**: **60 residue có điểm cao nhất** của kinase đó. Lấy **số** chứ không lấy **tỉ lệ** chiều dài, vì số reference pocket của một kinase là 1–3 và không tăng theo chiều dài chuỗi, trong khi tập 44 protein có chuỗi từ ~300 đến 1.132 residue; lấy 20% thì JAK2 được 226 hạt giống còn CDK2 được 60, không so được. Báo thêm **40** và **100** làm phép kiểm độ bền.
2. **Liên kết không gian**: hai residue hạt giống nối nhau khi khoảng cách nhỏ nhất giữa nguyên tử nặng của chúng **≤ 8 Å**, đo trên cấu trúc apo Boltz-2 của chính kinase đó.
3. **Pocket = thành phần liên thông** của đồ thị đó. Bỏ thành phần dưới **4 residue**.
4. **Phép kiểm của ngưỡng 8 Å, khai báo trước**: tính xem bao nhiêu phần trăm reference pocket của giai đoạn B là **liên thông bên trong** ở 8 Å, và báo cùng lúc con số ở 4, 5, 6, 10 Å. Ngưỡng chính vẫn là 8 Å; nếu ở 8 Å mà dưới 90% reference pocket liên thông thì ghi phụ lục có ngày rồi mới đổi, không đổi im lặng.
5. Residue trạng thái `unknown` **vẫn được** làm hạt giống và vẫn nằm trong pocket (chúng là residue thật, có điểm thật); chúng chỉ bị loại khỏi phép tính Jaccard theo P6.

## Q3. Trần kích thước và điểm của một pocket (mục 2)

- **Trần 10 residue**: một pocket được đại diện bởi **10 residue có điểm cao nhất** trong nó (ít hơn 10 thì lấy hết). Áp cho **cả bốn** phương pháp — với P2Rank thì chọn 10 residue theo cột `score` của `..._residues.csv`. Trần này là chỗ P4 đã hẹn trước ("trần kích thước cụ thể của predicted pocket thuộc mục 1–2 và sẽ khai báo trong 05").
- Con số 10 lấy từ **phía nhãn**: reference distal pocket của giai đoạn B có trung vị **8** residue, tứ phân vị trên 11, nhỏ nhất 1, lớn nhất 32 (84/119 pocket có ≤10 residue). Vậy trần 10 làm Jaccard ≥ 0,25 của P4 tương đương "thu hồi được khoảng một nửa reference pocket", chứ không thành phép thử gần như bất khả thi: với reference 8 residue và prediction 10 residue thì Jaccard ≥ 0,25 cần 4 residue trùng, còn nếu để prediction 20 residue thì phải trùng 6 trong 8.
- **Điểm của pocket = trung bình 5 điểm residue cao nhất** trong pocket (ít hơn 5 thì trung bình hết). **Chọn một công thức, không thử nhiều rồi lấy cái đẹp** (mục 2 của kế hoạch).
- **Xếp hạng**: điểm pocket giảm dần; hoà thì pocket nhiều residue hơn đứng trước, rồi tới pocket có vị trí UniProt nhỏ nhất. Với P2Rank: **giữ nguyên cột `rank` của nó**, không xếp lại.

## Q4. Bỏ ATP pocket khỏi danh sách ứng viên

Theo P5: predicted pocket khớp (P4: Jaccard ≥ 0,25 sau khi bỏ residue `unknown`) với `atp_core` của kinase đó bị bỏ khỏi danh sách — **chỉ bỏ một pocket**, cái khớp tốt nhất — và **hạng gốc của nó phải báo**. Nếu không pocket nào khớp `atp_core` thì không bỏ gì, và việc đó cũng phải báo: nghĩa là phương pháp đó không tìm ra cả khe ATP.

## Q5. Cái gì KHÔNG làm ở giai đoạn C

- Không huấn luyện lại, không chạy lại Boltz-2, không sửa file nào trong `experiments/` trên server. Chỉ **đọc** `pred/`, `q/contacts/`, `apo/structures/`, `external/p2rank_out/`.
- Không tuyên bố thắng thua giữa DeepCoF-MCNN và ESM2+Probe+MCNN trên tập này (giáo sư muốn câu đó trả lời trên test set mới). Bảng chính báo cả bốn dòng.
- Không dùng con số nào của package giáo sư.
- Script mới ghi vào `pocket_ranking/results/` ở máy local; trên server chỉ ghi vào một folder riêng `pocket_ranking_out/` của giai đoạn C, không chạm `experiments/`.

---

# Phụ lục E (2026-12-01): phép kiểm độ bền đã khai báo nhưng chạy chưa đủ

Phát hiện khi viết phần pocket vào manuscript. Chữ của Q1-Q5 và P1-P6 giữ nguyên.

- P4 khai báo Jaccard 0,1 và 0,5 **cho mọi phương pháp**; `c1_pocket_ranking.py` chỉ chạy cho DeepCoF-MCNN hạt giống 2026.
- Q2.1 khai báo thêm 40 và 100 hạt giống; `c1` chỉ chạy cho hai model, hạt giống huấn luyện 2026 (không chạy cho probe-only, không chạy hai seed còn lại).
- Q1 khai báo bản `mean` của baseline probe-only; **chưa chạy**.

Câu "thứ tự giữa các phương pháp không đổi" ở phần đọc bảng của `results/c1_main_table_2026-12-01.md` **không có số chống đỡ** (chỉ một phương pháp được chạy ở hai ngưỡng đó) và không được đưa vào bài. Manuscript (§2.9, §3.9) ghi đúng phần đã chạy và phần chưa chạy.

## Phụ lục F (2026-12-01): chạy bổ sung - phạm vi chốt TRƯỚC khi chạy

Tác giả cho chạy bổ sung ngày 2026-12-01. Lúc viết phụ lục này đã thấy bảng chính và sáu dòng độ bền cũ; **chưa chạy** bất kỳ tổ hợp nào còn thiếu. Các giá trị tham số (40, 100, 0,1, 0,5, mean) là của quy tắc gốc, không chọn lại.

- Mỗi biến thể đổi **đúng một thứ** so với quy tắc chính: V1 40 hạt giống; V2 100 hạt giống; V3 Jaccard 0,1; V4 Jaccard 0,5; V5 probe-only dùng mean. V0 là quy tắc chính, chạy cùng lượt để lấy mốc, độ phủ và hạng ATP pocket.
- V1, V2: mọi phương pháp có điểm theo residue (probe-only c0, c1; hai model, đủ 3 seed). P2Rank không qua bước hạt giống nên không áp dụng.
- V3, V4: mọi phương pháp kể cả P2Rank. Ngưỡng áp cho cả việc bỏ ATP pocket lẫn việc chấm trúng, đúng như `c1` đã làm.
- V5: probe-only c0 và c1.
- Split: file đã công bố, `gpuref-`, `clean-` (theo H1 của `07_rules_split_clean`). Hai split sau ra đời sau các quy tắc này.
- Báo cho mỗi biến thể: số ứng viên, Top-1/3/5/10, từng tầng T1/T2/T3 ở Top-3 và Top-10; thêm độ phủ ở mỗi cutoff (P5) và số kinase tìm thấy ATP pocket (Q4).
- Không thêm dòng điểm ngẫu nhiên: quy tắc gốc không khai báo nó cho các phép này.
- `d7_declared_checks.py --selftest`: V0 phải dựng lại đủ 9 dòng bảng chính (kèm khoảng bootstrap) và V1-V4 phải dựng lại đúng 6 dòng độ bền đã có.

### Kết quả phụ lục F (2026-12-01)

`d7_declared_checks.py --selftest` qua (9 dòng bảng chính và 6 dòng độ bền cũ). 105 lần chạy, số đếm ở `results/d7_counts_2026-12-01.tsv` (khớp server từng byte, 5.742 byte, hash32 `34373aa8`). Các thiếu sót nêu ở phụ lục E đã đóng.

Top-3 trên split cụm trình tự, trung bình 3 seed cho hai model:

| | chính | 40 | 100 | J 0,1 | J 0,5 | mean |
|---|---|---|---|---|---|---|
| P2Rank | 0,209 | - | - | 0,326 | 0,070 | - |
| probe c0 | 0,116 | 0,116 | 0,116 | 0,140 | 0,023 | 0,116 |
| probe c1 | 0,163 | 0,163 | 0,163 | 0,233 | 0,093 | 0,209 |
| ESM2+Probe+MCNN | 0,101 | 0,147 | 0,078 | 0,225 | 0,023 | - |
| DeepCoF-MCNN | 0,085 | 0,093 | 0,070 | 0,240 | 0,000 | - |

**Thứ tự giữa các phương pháp ĐỔI theo ngưỡng Jaccard** (0,1: DeepCoF-MCNN trên probe c1; 0,5: probe c1 trên P2Rank).

## Phụ lục G (2026-12-02): hai phép chạy thêm — phạm vi chốt TRƯỚC khi chạy

Chữ của Q1–Q5 và của phụ lục E, F **giữ nguyên**. Phụ lục này viết **trước** khi chạy hai phép dưới đây và trước khi xem bất kỳ con số mới nào. Lúc viết, các con số đã biết là bảng chính và sáu dòng độ bền của phụ lục E/F, cộng `results/c2_diag_pockets_2026-12-01.md`.

Lý do có phụ lục: bảng chính cho **ứng viên/kinase 1,2–1,3** ở cả hai model MCNN và 0,9–1,8 ở probe-only, nên Top-1 = Top-3 = Top-5 = Top-10 trùng nhau từng chữ số. Endpoint chính của bài là Top-3; với một ứng viên thì Top-3 không còn là một phép xếp hạng. Đây là vấn đề **đọc được bảng**, không phải vấn đề kết quả cao thấp.

### G1. Thi hành P6 ở phía dự đoán

P6 của `04_rules_pocket_2026-12-01.md` đã viết: "một pocket chỉ gồm residue `unknown` thì không phải reference pocket và cũng không tính là trượt". Phía nhãn thi hành đúng (`kind=unknown_pocket` không vào `refs`). Phía dự đoán **chưa**: `drop_atp` của `c1_pocket_ranking.py` chỉ bỏ một pocket khớp `atp_core`, rồi `crank` được đánh lại trên mọi pocket còn lại, kể cả pocket mà `res - unk` rỗng. Pocket như vậy không bao giờ khớp được reference nào (`jac` trả 0,0 khi cả hai tập rỗng) nhưng vẫn chiếm một hạng trong Top-k.

Phép chạy: đếm, rồi tái tính Top-k khi loại chúng khỏi danh sách ứng viên. Đây là **thi hành chữ đã khai báo**, không phải quy tắc mới, nên bảng chính được phép cập nhật nếu con số đổi — và phải ghi rõ là bản đã thi hành P6 đầy đủ.

Báo: số pocket toàn-`unknown` theo từng phương pháp, số đó trong Top-3 và Top-10, phân số `unknown` trung bình của pocket hạng 1, và Top-1/3/5/10 trước và sau khi loại.

### G2. Ngưỡng liên kết 6 Å — phép kiểm độ bền, không thay ngưỡng chính

**Ngưỡng chính vẫn là 8 Å.** Điều kiện đổi mà Q2.4 viết trước ("nếu ở 8 Å mà dưới 90% reference pocket liên thông") **không kích hoạt**: bảng chính đo được 111/119 = 93,3%. Vậy 6 Å ở đây là **một dòng độ bền thêm**, cùng loại với 40/100 hạt giống và Jaccard 0,1/0,5 của phụ lục F, chứ không phải ngưỡng mới của bài.

Giá của 6 Å đã đo sẵn ở phía nhãn và không được chọn lại sau khi thấy kết quả: reference pocket liên thông bên trong 102/119 = 85,7% ở 6 Å, so với 93,3% ở 8 Å.

- Áp cho **mọi phương pháp có điểm theo residue**: probe-only c0 và c1, hai model đủ 3 seed. P2Rank không qua bước gom nên không áp dụng; dòng của nó chỉ là mốc, lấy nguyên từ bảng chính.
- Đổi **đúng một thứ** so với quy tắc chính: `link` 8,0 → 6,0. `NSEED` 60, `MINPOCK` 4, `CAP` 10, `TOPSC` 5, Jaccard 0,25, cách bỏ ATP pocket, bootstrap seed 2026 — **không đổi gì**.
- Báo: Top-1/3/5/10 với khoảng bootstrap, ứng viên/kinase, và ba bảng con T1/T2/T3, cùng lúc, cho cả 8 Å (mốc) và 6 Å.

### G3. Cái gì KHÔNG làm ở phụ lục này

- Không đổi ngưỡng chính của bài, không chọn ngưỡng theo kết quả. Nếu sau khi xem số mà muốn 6 Å thành ngưỡng chính thì phải là một phụ lục khác, có ngày, viết sau.
- Không thêm thuật toán gom pocket nào khác (density-peaks, DBSCAN, linkage khác). Đó là quy tắc mới, cần khai báo riêng.
- Không đưa `unknown_pocket` hay `unknown-C` thành reference pocket. Chúng chỉ ở mức chẩn đoán, và không nằm trong phụ lục này.
- Không chạm `experiments/` trên server; chỉ đọc. Ghi vào `pocket_ranking_out/`.
- Không tuyên bố thắng thua giữa DeepCoF-MCNN và ESM2+Probe+MCNN (Q5 giữ nguyên).

**Dự đoán đã ghi trước, để sau không đọc ngược:** theo `c2_diag_pockets_2026-12-01.md`, pocket hạng 1 của hai model nằm cách nền khe ATP khoảng 10 Å còn reference distal ở 21,5 Å, nên ở 6 Å dự kiến **ứng viên/kinase tăng và Top-k ở T1 tăng, còn T3 vẫn 0,000**. Nếu T3 lên trên 0 thì đó là điều trái dự đoán và phải nói rõ là trái dự đoán.

### Kết quả phụ lục G (2026-12-02)

Script `tools/e1_link6_unknown.py` (11.753 byte, sha256 `781cc292…`, selftest qua), chạy trên server, bảng đầy đủ ở `results/e1_link6_unknown_2026-12-01.md`. Cột "trước" của G1 **tái dựng đúng từng chữ số** bảng chính `c1_main_table_2026-12-01_res3.md`, kể cả ứng viên/kinase, nên phép đếm ở đây là cùng một phép đếm với `run_method`.

**G1 — lỗ hở là thật nhưng gần như không đổi con số.** Hai model MCNN gần như không sinh pocket toàn-`unknown`: 0–2 pocket trên 50–56, và phân số `unknown` của pocket hạng 1 chỉ 0,009–0,034. Thi hành P6 **không đổi một chữ số nào** ở cả 6 dòng model. Chỗ duy nhất đổi là **P2Rank**: 44/473 pocket toàn-`unknown` (9 trong Top-3, 27 trong Top-10, f_unk hạng 1 = 0,269), ứng viên/kinase 11,0 → 10,0 và **Top-5 0,233 → 0,256**; Top-1, Top-3, Top-10 giữ nguyên. Probe-only cũng có nhiều pocket loại này (c0 9/40, c1 14/77) nhưng Top-k không đổi vì các kinase đó không có pocket khớp nào khác; ứng viên/kinase c0 0,9 → 0,7 và c1 1,8 → 1,5.

Vậy giả thuyết "pocket toàn-`unknown` chiếm chỗ Top-3 của model" **sai với hai model MCNN** và chỉ đúng một phần với P2Rank. Sửa code vẫn phải làm, vì P6 đã viết vậy, nhưng nó không phải nguyên nhân của kết quả thấp.

**G2 — 6 Å làm bảng đọc được hơn một chút, nhưng chưa đủ.** Ứng viên/kinase tăng: probe c0 0,9 → 1,2 · probe c1 1,8 → 2,1 · ESM2+Probe+MCNN 1,2–1,3 → 1,7–2,0 · DeepCoF-MCNN 1,2–1,3 → 1,7–1,9. **Vẫn dưới 3**, nên Top-3 vẫn gần như Top-1 và Top-5 = Top-10 ở mọi dòng. Top-3 trung bình 3 seed: ESM2+Probe+MCNN 0,101 → **0,124**; DeepCoF-MCNN 0,085 → **0,085** (không đổi một seed nào). Probe c0 0,116 → 0,163, probe c1 0,163 → 0,186. **Top-1 không đổi ở mọi dòng.**

| Top-3, 3 seed | 8 Å (chính) | 6 Å |
|---|---:|---:|
| Probe-only c0 | 0,116 | 0,163 |
| Probe-only c1 | 0,163 | 0,186 |
| ESM2+Probe+MCNN | 0,101 | 0,124 |
| DeepCoF-MCNN | 0,085 | 0,085 |

**Dự đoán ghi trước đã đúng.** T1 tăng (ESM2+Probe+MCNN s2026 và s2028: 0,065 → 0,129; probe c0 0,032 → 0,097), còn **T3 vẫn 0,000 ở cả 6 dòng model, ở cả hai ngưỡng**. T2 hầu như không đổi, một chỗ còn giảm (ESM2 s2026 0,118 → 0,059: khối bị tách làm pocket khớp mất residue nên tụt dưới Jaccard 0,25). Kết luận của `c2_diag_pockets` giữ nguyên: cách gom pocket không phải nguyên nhân gốc của T3 = 0.

**Ngưỡng chính của bài vẫn là 8 Å.** 6 Å không được lấy làm ngưỡng mới: nó mua thêm khoảng 0,5 ứng viên/kinase và vài phần trăm T1, đổi lấy 7,6 điểm phần trăm liên thông của reference pocket, và không chạm tới T3.

### G4 (2026-12-02): đã sửa `c1_pocket_ranking.py` để thi hành P6

Quyết định của tác giả sau khi xem G1: sửa code, vì P6 đã viết sẵn điều đó từ `04_rules_pocket_2026-12-01.md` và việc không thi hành là lỗi code, không phải lựa chọn.

Sửa **một dòng** trong `drop_atp`: `rest = [p for p in pockets if p is not best and p["res"] - unk]`, tức pocket mà `res - unk` rỗng bị loại khỏi danh sách ứng viên cùng lúc với pocket ATP, trước khi đánh `crank`. Selftest của `c1` thêm một assert cho đúng trường hợp đó. Không đổi gì khác: `drop_atp` vẫn bỏ **đúng một** pocket khớp `atp_core` và vẫn báo hạng gốc của nó.

Bản trước khi sửa giữ trên server ở `pocket_ranking_out/preP6_c1_main_table_2026-12-01_res3.md`, `preP6_c1_pockets_…tsv`, `preP6_c1_summary_…txt`.

**Bảng chính sau khi thi hành P6** (mẫu số vẫn 43 kinase, mọi tham số khác giữ nguyên):

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên/kinase |
|---|---|---|---|---|---:|
| P2Rank (hạng gốc) | 0,070 [0,000–0,143] | 0,209 [0,081–0,314] | **0,256 [0,128–0,368]** | 0,372 [0,216–0,512] | **10,0** |
| Probe-only c0 (max) | 0,116 | 0,116 | 0,116 | 0,116 | **0,7** |
| Probe-only c1 (max) | 0,140 | 0,163 | 0,163 | 0,163 | **1,5** |
| ESM2+Probe+MCNN [s2026] | 0,070 | 0,093 | 0,093 | 0,093 | 1,3 |
| ESM2+Probe+MCNN [s2027] | 0,070 | 0,140 | 0,140 | 0,140 | 1,3 |
| ESM2+Probe+MCNN [s2028] | 0,070 | 0,070 | 0,070 | 0,070 | 1,2 |
| DeepCoF-MCNN [s2026] | 0,070 | 0,093 | 0,093 | 0,093 | 1,2 |
| DeepCoF-MCNN [s2027] | 0,070 | 0,093 | 0,093 | 0,093 | 1,3 |
| DeepCoF-MCNN [s2028] | 0,070 | 0,070 | 0,070 | 0,070 | **1,1** |

Chỉ **hai ô** của bảng đổi: P2Rank Top-5 0,233 → 0,256 (khoảng bootstrap 0,108–0,343 → 0,128–0,368) và cột ứng viên/kinase của P2Rank, hai dòng probe-only và DeepCoF-MCNN s2028. **Không một dòng model nào đổi Top-k.** Con số này khớp đúng dự báo của G1, tính độc lập từ bảng pocket, nên hai đường tính xác nhận lẫn nhau.

**Chưa chạy lại với code mới** (phải làm trước khi dùng lại các con số đó): `d2_leak_sensitivity`, `d5_pocket_on_split` (bản `gpuref-` và `clean-`), `d6_measure_sensitivity`, `d7_declared_checks`, và bảng chính bản không có R10 (`c1_main_table_2026-12-01.md`, bản sao local). Tất cả đều gọi `drop_atp` qua `c1`, nên con số của chúng sẽ dịch đúng kiểu trên: hầu như không đổi ở các model, có thể đổi ở P2Rank.

`d7_declared_checks.py --selftest` đã chạy lại với code mới và **qua**: V0 dựng lại đủ 9 dòng bảng chính và V1–V4 dựng lại 6 dòng độ bền, kèm khoảng bootstrap. Nó lấy mốc từ chính `c1_main_table_2026-12-01_res3.md` nên mốc và code cùng ở bản mới; muốn đối chiếu với bản cũ thì dùng `preP6_…`.

## Phụ lục H (2026-12-02): gom pocket bằng density peaks — phạm vi chốt TRƯỚC khi chạy

Chữ của Q1–Q5 và của phụ lục E, F, G **giữ nguyên**. Viết trước khi chạy và trước khi xem con số nào của cách gom mới. G3 đã nói thuật toán gom khác là quy tắc mới và phải khai báo riêng; đây là khai báo đó.

**Ngưỡng chính và cách gom chính của bài vẫn là Q2: hạt giống 60, liên kết 8 Å, thành phần liên thông.** H là một dòng độ bền, cùng loại với 40/100 hạt giống, Jaccard 0,1/0,5 và liên kết 6 Å. Nếu sau khi xem số mà muốn đổi cách gom chính thì phải là một phụ lục khác, có ngày, viết sau.

### H1. Vì sao thử cách này

Cách gom của Q2 chính là **single-linkage cắt ở 8 Å** (tương đương DBSCAN `eps=8, min_samples=1`), tức biến thể dễ bị chaining nhất của họ đó. Phụ lục G đo được hậu quả: ứng viên/kinase 1,2–1,3 ở hai model, nên Top-3 trùng Top-1 từng chữ số và endpoint chính không còn là một phép xếp hạng. Hạ xuống 6 Å chỉ đưa con số lên 1,7–2,0, vẫn dưới 3.

Chỗ chưa dùng: **điểm residue không tham gia việc phân cụm**. Nó chỉ được dùng hai lần — chọn 60 hạt giống, và xếp hạng pocket sau khi đã gom. Hai khoang kề nhau có hai cực đại điểm riêng vẫn bị single-linkage nhập làm một, vì chỉ cần một chuỗi residue nối chúng trong 8 Å.

### H2. Quy tắc gom của H (density peaks, Rodriguez & Laio 2014)

Áp cho **mọi phương pháp có điểm theo residue**: probe-only c0 và c1, hai model đủ 3 seed. P2Rank giữ hạng gốc, không qua bước này.

1. Hạt giống: **60 residue điểm cao nhất**, y như Q2.1.
2. Xếp hạt giống theo điểm **giảm dần**.
3. Mỗi hạt giống nối vào hạt giống **có điểm cao hơn và gần nhất**, khoảng cách đo như Q2.2 (nhỏ nhất giữa nguyên tử nặng, trên cấu trúc apo Boltz-2). Nếu khoảng cách đó **> 8 Å**, hoặc không có hạt giống nào điểm cao hơn, thì hạt giống này là một **cực đại địa phương** và mở pocket mới.
4. Pocket = tập hạt giống cùng truy về một cực đại. Bỏ pocket dưới **4 residue** (Q2.3).
5. Trần 10 residue, điểm pocket = trung bình 5 điểm cao nhất, xếp hạng và hoà giải y như Q3. Bỏ ATP pocket và pocket toàn `unknown` theo Q4 và P6 (code sau sửa G4).

Đổi **đúng một thứ** so với quy tắc chính: bước gán residue vào cụm. Ngưỡng 8 Å, số hạt giống 60, `MINPOCK` 4, trần 10, trung bình 5, Jaccard 0,25, bootstrap 1000 lần seed 2026 — **không đổi**.

Vì sao chọn density peaks chứ không K-means, DBSCAN hay linkage khác: K-means, K-medoids, GMM và spectral đều đòi **k** mà số pocket thật của một kinase không biết trước, và đặt k cố định sẽ bơm số ứng viên nên Top-3 dễ lên vì lý do không liên quan tới model; K-means còn cho cụm cầu lồi, không hợp với khe lõm cong, và không có khái niệm nhiễu nên residue lẻ vẫn thành pocket. DBSCAN gần trùng cái đang dùng. Average/complete linkage buộc phải chọn lại ngưỡng, tức thêm một tham số hậu nghiệm. Density peaks là lựa chọn duy nhất **không thêm tham số nào** và dùng được chính điểm số.

### H3. Báo gì

Cho mỗi phương pháp, cạnh nhau: cách gom chính (single-linkage 8 Å) và density peaks 8 Å. Top-1/3/5/10 với khoảng bootstrap, ứng viên/kinase, ba bảng con T1/T2/T3, và số cực đại địa phương trung bình mỗi kinase.

### H4. Cái gì KHÔNG làm

- Không đổi cách gom chính của bài, không chọn cách gom theo kết quả.
- Không chạy density peaks ở ngưỡng khác 8 Å trong phụ lục này; 6 Å đã có ở G2 cho cách gom cũ, và thêm một ngưỡng nữa là thêm một chiều chọn lựa.
- Không chạm `experiments/`; chỉ đọc. Ghi vào `pocket_ranking_out/`.
- Không tuyên bố thắng thua giữa hai model (Q5).

**Dự đoán ghi trước:** theo `c2_diag_pockets_2026-12-01.md`, pocket hạng 1 của hai model nằm quanh vành khe ATP khoảng 10 Å còn reference distal ở 21,5 Å, nên dự kiến **ứng viên/kinase tăng rõ hơn 6 Å, T1 tăng, T3 vẫn 0,000**. Nếu T3 lên trên 0 thì phải nói rõ là trái dự đoán.

### Kết quả phụ lục H (2026-12-02)

Script `tools/e2_density_peaks.py` (8.226 byte, sha256 `785b4e32…`, selftest qua, trong đó có phép kiểm then chốt: trên cùng một tập điểm, single-linkage 8 Å cho **một** cụm còn density peaks cho **hai**). Bảng đầy đủ ở `results/e2_density_peaks_2026-12-01.md`.

**Đây là thay đổi lớn nhất từ đầu giai đoạn C, và nó đi ngược một phần dự đoán đã ghi trước.**

Số ứng viên cuối cùng đủ để Top-3 có nghĩa: **1,2–1,3 → 4,5–5,0 ứng viên/kinase** ở hai model (số cực đại địa phương trước khi lọc `MINPOCK` là 7,7–9,7). Probe-only 0,7 → 1,6 và 1,5 → 2,5. Đáng chú ý: 4,5–5,0 vẫn **ít hơn P2Rank (10,0)**, nên không thể nói cách gom này thắng bằng việc đề nghị nhiều pocket hơn đối thủ.

Top-3, trung bình 3 seed:

| | Q2 single-linkage | H density peaks |
|---|---:|---:|
| P2Rank (không qua bước gom) | 0,209 | 0,209 |
| Probe-only c0 | 0,116 | 0,233 |
| Probe-only c1 | 0,163 | 0,256 |
| ESM2+Probe+MCNN | 0,101 | **0,248** |
| DeepCoF-MCNN | 0,085 | **0,233** |

Hai model tăng khoảng **2,5–2,7 lần** và lần đầu đứng trên P2Rank ở Top-3 — nhưng khoảng bootstrap của từng seed vẫn rộng và chồng lên nhau (ví dụ ESM2+Probe+MCNN s2028 0,326 [0,171–0,441] so với P2Rank 0,209 [0,081–0,314]), nên đây **chưa phải là một tuyên bố thắng**. Phương sai giữa seed cũng lớn: ESM2+Probe+MCNN 0,186 / 0,233 / 0,326.

Top-5 và Top-10 lần đầu **khác** Top-3 ở các dòng model (ví dụ ESM2+Probe+MCNN s2026: 0,186 → 0,279 → 0,302), tức bảng chính cuối cùng đọc được như một phép xếp hạng. Độ phủ tăng theo: ESM2+Probe+MCNN s2028 từ 3/114 lên **14/114** reference pocket ở Top-3.

**Trái dự đoán ở T3 — phải nói rõ.** Tôi đã ghi trước rằng T3 sẽ vẫn 0,000. Không đúng hẳn: ESM2+Probe+MCNN s2027 đạt 0,071 và s2028 đạt **0,143** ở Top-3 (0,214 ở Top-5), DeepCoF-MCNN s2028 đạt 0,071 ở Top-5. Ba seed còn lại vẫn 0,000. Mẫu số T3 chỉ **14 kinase**, nên 0,071 là **một** kinase và 0,143 là hai; kết quả không đều giữa các seed. Vậy cách phát biểu đúng là: density peaks **bắt đầu chạm được tầng xa**, chứ chưa phải giải quyết nó.

T1 tăng mạnh và đều (0,065 → 0,194–0,323 ở Top-3). **T2 gần như đứng yên** ở mọi dòng — đó là chỗ khó hiểu nhất của bảng này và chưa có lời giải; T2 là 17 kinase.

**Cách gom chính của bài vẫn là Q2, theo H4.** Kết quả này không được lấy làm bảng chính, vì ngưỡng và cách gom phải cố định trước khi xem điểm, và H được khai báo rõ là một dòng độ bền. Muốn đưa density peaks thành cách gom chính thì phải là một quyết định riêng, có ngày, và phải nói rõ rằng nó được chọn **sau** khi thấy bảng này — tức bài sẽ mất tính prespecified ở mục 1, và chỗ trung thực để đặt nó là một phần "phân tích hậu nghiệm" hoặc một lần chạy lại trên test set mới mà giáo sư đã yêu cầu.

### H5. Quyết định của tác giả sau khi xem kết quả H (2026-12-02)

**Giữ density peaks làm một dòng độ bền. Cách gom chính của bài vẫn là Q2 (hạt giống 60, liên kết 8 Å, thành phần liên thông).** Bảng chính không đổi, `c1_pocket_ranking.py` không đổi cách gom; `e2_density_peaks.py` chạy riêng và kết quả của nó báo ở mục độ bền.

Lý do ghi lại để sau không phải đoán: con số của H đẹp hơn hẳn (Top-3 của hai model tăng 2,5–2,7 lần và vượt P2Rank), nhưng nó được nhìn thấy **sau** khi quy tắc gom đã khoá, nên lấy nó làm chính sẽ là chọn cách gom theo kết quả và làm mất tính prespecified ở mục 1 — đúng thứ mà §2.8 của bài đang dựa vào. Đổi lại, H được báo đầy đủ và trung thực như mọi dòng độ bền khác, kèm cả chỗ nó đi ngược dự đoán (T3) và chỗ nó không giải thích được (T2 đứng yên).

Chỗ đúng để density peaks được xét làm cách gom chính là **test set mới** mà giáo sư đã yêu cầu: ở đó nó được khai báo trước khi chạy, nên không mang tiếng hậu nghiệm.

### Chạy lại sau G4 (2026-12-02): `d5`, `d6`, `d7`, `d2` với `c1` đã thi hành P6

Bản `c1` trên server trùng bản ở máy (21.789 byte, hash32 `2d468edb`). Kết quả cũ giữ trên server dưới tên `preP6_*` (`preP6_d5_clean`, `preP6_d5_gpuref`, `preP6_d5_selftest`, `preP6_d6`, `preP6_d7`, `preP6_d2_leak_...`, và các file log); kết quả mới ở tên cũ. Cả bốn `--selftest` qua với `c1` mới (`d5` dựng lại giống từng byte bảng chính mới; `d7` dựng lại 9 dòng bảng chính và 6 dòng độ bền). Chưa copy kết quả mới về máy, và **bản thảo vẫn đang dùng số trước P6**.

Bảng chính theo quy tắc đã khai báo (K1 × M1), cả split cũ, `gpuref-` và `clean-`:
- **Không có dòng model hay probe-only nào đổi Top-1/3/5/10**; mọi dòng đó chỉ đổi cột ứng viên/kinase (P2Rank 11,0 → 10,0; probe c0 0,9 → 0,7; probe c1 1,8 → 1,5; vài dòng model giảm 0,1).
- Ô duy nhất đổi ở Top-k: **P2Rank Top-5 0,233 → 0,256** [0,128–0,368], độ phủ Top-5 11 → 12/114, tầng T1 Top-5 0,161 → 0,194. `d2` đổi đúng ba ô P2Rank Top-5 tương ứng.

Phép kiểm khai báo (`d7`): chỉ có **P2Rank** đổi Top-k, ở V0 (Top-5 10 → 11 kinase) và V3 / Jaccard 0,1 (Top-5 19 → 20, Top-10 28 → 30). Mọi dòng model và probe-only chỉ đổi số ứng viên.

Các tổ hợp thăm dò (`d6`, 74 dòng đổi): ở K1 chỉ P2Rank đổi Top-k. Ở K3 (bóc dần) và M2 (tâm-tâm) có dòng model đổi **một kinase** (Top-3 hoặc Top-5 thêm 0,007–0,008, và DeepCoF-MCNN split sạch M2 8 Å Top-3 0,380 → 0,403); dòng ngẫu nhiên đổi nhẹ vì pocket toàn-`unknown` bị loại khỏi danh sách.

## Phụ lục I (2026-12-02): residue `unknown` A và C trong pocket dự đoán — phạm vi chốt TRƯỚC khi chạy

Chữ của Q1–Q5, P4, P6 và phụ lục E–H **giữ nguyên**. Viết trước khi chạy và trước khi xem con số nào của phép này.

**Yêu cầu của tác giả (2026-12-02):** pocket tham chiếu giữ nguyên, toàn residue đã được kiểm chứng. Residue `unknown` loại A (có phân tử không giống thuốc) và loại C (có phân tử giống thuốc không có nhãn lớp Kincore) sau khi model cho điểm vẫn được **giữ lại** và kết hợp với residue dương để tạo thành pocket dự đoán, thay vì bị loại.

**Hiện trạng cần nói rõ:** hiện `unknown` đã được dùng làm hạt giống và nằm trong pocket (Q2.5) nhưng bị **loại khỏi cả hai tập trước khi tính Jaccard** (P4, P6). Yêu cầu trên đổi đúng bước đó, ở phía dự đoán.

### I1. Hai cách thi hành, khai báo cả hai vì yêu cầu chưa nói rõ

Ở cả hai: pocket dự đoán **giữ** residue `unknown` A và C; chỉ residue `unknown` B (không được resolve ở cấu trúc đạt chuẩn nào) bị loại khỏi tập dự đoán trước khi tính Jaccard, vì không có bằng chứng cấu trúc cho chúng. Pocket chỉ gồm residue B vẫn bị loại khỏi danh sách ứng viên (P6 chỉ giữ cho B). Ngưỡng Jaccard 0,25, hạt giống 60, liên kết 8 Å, `MINPOCK` 4, trần 10, trung bình 5, bootstrap seed 2026 — **không đổi**.

- **U1 (đọc theo chữ: reference toàn residue đã kiểm chứng).** Tập reference và `atp_core` chỉ gồm residue dương/âm đã được kiểm chứng (bỏ A, B, C). Residue A/C trong pocket dự đoán, vì không có trong reference, **hoạt động như phần dư của tập dự đoán** và làm Jaccard thấp hơn.
- **U2 (đối xứng).** Reference và `atp_core` giữ nguyên như bảng chính, tức gồm cả residue A/C mà các bản sao ligand chạm; hai tập đều chỉ bỏ B.

U1 trái với R6 ở phía dự đoán: nó khiến residue `unknown` A/C có tác dụng như âm khi khớp. Tác giả cần biết điều đó; U2 không có hệ quả này. Cả hai báo cạnh bảng chính và **bảng chính không đổi** (quy tắc chính vẫn là P4/P6 đã khai báo).

### I2. Phạm vi chạy

Giai đoạn B không đổi (reference pocket, mẫu số 114 pocket / 43 kinase). Giai đoạn C: file điểm đã công bố và `clean-` (split theo domain), mọi phương pháp, ba seed. Báo Top-1/3/5/10 với khoảng bootstrap, ứng viên/kinase, ba bảng con T1/T2/T3, độ phủ, và số pocket dự đoán chứa residue A/C. Chạy qua `c1_pocket_ranking.py` **không sửa code**, chỉ thay dữ liệu vào của `read_reference` (hai tập `unk` và reference).

### I3. Cái gì KHÔNG làm

- Không thêm `unknown_pocket` hay pocket unknown-C vào tập reference (G3 giữ nguyên): reference vẫn là `ref_distal`.
- Không đổi cách gom, ngưỡng hay số hạt giống; không chạy density peaks hay 6 Å với quy tắc này.
- Không lấy kết quả làm bảng chính.

**Dự đoán ghi trước, để sau không đọc ngược:** cùng ngưỡng 0,25, U1 chỉ có thể làm Jaccard thấp đi so với bảng chính, nên Top-k dự kiến **bằng hoặc thấp hơn** ở mọi dòng. U2 gần bảng chính hơn; dự kiến chênh nhỏ. Nếu một dòng tăng ở U1 thì đó là điều trái dự đoán và phải nói rõ.

**Tự kiểm viết trước:** (1) A ∪ B ∪ C của từng protein phải bằng tập `unk` trong `c0_inputs_2026-12-01_res3.tsv`; (2) chạy `c1` với đúng dữ liệu gốc qua cùng đường monkeypatch phải dựng lại **giống từng byte** `c1_main_table_2026-12-01_res3.md`.

### Kết quả phụ lục I (2026-12-02)

`tools/d9_unknown_ac.py` (4.478 byte, hash32 `8f3638d8`) và `results/d9_unknown_ac_2026-12-02.tsv` (1.637 byte, `c9fd31dc`), chạy trên server bằng CPU; self-test qua (A, B, C = 221, 6.555, 214 và hợp thành đúng tập `unk`; đường thay dữ liệu dựng lại **giống từng byte** `c1_main_table_2026-12-01_res3.md`). Kết quả trên server ở `pocket_ranking_out/d9_U1`, `d9_U2`, `d9_U1_clean`, `d9_U2_clean`, tổng hợp ở `d9_summary.txt`. Chưa copy về máy.

Số pocket dự đoán có chứa residue A hoặc C rất ít: P2Rank 32/431, probe-only c0 4/31, c1 8/64, ESM2+Probe+MCNN s2026 3/54, DeepCoF-MCNN s2026 4/52. Vì vậy ảnh hưởng nhỏ.

Top-k trung bình 3 seed (so với bảng chính cùng split):
- **P2Rank, probe-only c0 và c1: không đổi một chữ số nào** ở cả U1 và U2, cả hai split.
- **U1 và U2 cho cùng một Top-k** ở mọi dòng.
- Split cũ: ESM2+Probe+MCNN không đổi (Top-3 0,101); **DeepCoF-MCNN Top-3 0,085 → 0,078** (một kinase ở một seed), tầng T1 0,076 → 0,065.
- Split theo domain: DeepCoF-MCNN không đổi (0,039); **ESM2+Probe+MCNN Top-3 0,062 → 0,054**, T1 0,043 → 0,032.
- T3 không đổi ở mọi dòng.

Khớp dự đoán ghi trước (Top-k bằng hoặc thấp hơn, không dòng nào tăng). Số ứng viên/kinase không đổi.

### Chạy lại G2 sau G4 (2026-12-02): 6 Å với `c1` đã thi hành P6

Phần G2 ở trên là số chạy trước P6 (`e1`), nên không dùng làm số cuối. Đã chạy lại bằng `tools/d10_link6.py` (1.945 byte, hash32 `21341ef7`), dùng lại `run_all` và `counts` của `d7_declared_checks.py` và chỉ đổi `link` 8,0 → 6,0. Self-test qua: với `link` 8,0 script dựng lại đúng 21 dòng V0 của `d7_counts.tsv` (kể cả khoảng bootstrap). Kết quả: `results/d10_counts_link6_2026-12-02.tsv` (1.210 byte, hash32 `efa2ea83`, đã đối chiếu hai đầu); bản gốc trên server ở `pocket_ranking_out/d10/d10_counts.tsv`. Chưa sửa một quy tắc nào.

Top-3 trung bình 3 seed, 43 kinase, 8 Å (V0, bảng chính sau P6) → 6 Å:

| Dòng | Split cũ 8 Å → 6 Å | Split domain 8 Å → 6 Å |
|---|---:|---:|
| Probe-only c0 | 0,116 → 0,163 | – |
| Probe-only c1 | 0,163 → 0,186 | – |
| ESM2+Probe+MCNN | 0,101 → 0,124 | 0,062 → 0,062 |
| DeepCoF-MCNN | 0,085 → 0,085 | 0,039 → 0,070 |

- Số ở split cũ **trùng từng chữ số** với số chạy trước P6 của `e1` (nhất quán với G1: P6 không đổi gì ở các dòng này).
- Ứng viên/kinase ở split cũ tăng, 1,2–1,3 → 1,6–1,9 (ESM2+Probe+MCNN) và 1,1–1,3 → 1,6–1,9 (DeepCoF-MCNN), vẫn dưới 3, nên Top-5 vẫn bằng Top-10 ở mọi dòng.
- Top-1 ở split cũ không đổi ở mọi dòng model; ở split domain DeepCoF-MCNN Top-1 đổi (1/1/1 → 1/2/2 kinase theo ba seed).
- Dự đoán ghi trước ở G2 ("T3 vẫn 0,000") **đúng ở split cũ** (T3 = 0 ở cả 6 dòng model, hai ngưỡng). Ở split domain, DeepCoF-MCNN đã có 1 hit T3 mỗi seed ngay ở 8 Å, và ở 6 Å vẫn như vậy; điều này không mâu thuẫn với dự đoán vì dự đoán chỉ nói về split cũ.
- Một điều dự đoán không nói trước: ở split domain, DeepCoF-MCNN Top-3 tăng 0,039 → 0,070 ở 6 Å. Đây là một dòng độ bền, không đổi ngưỡng chính; xem như dao động theo cách gom pocket, không phải thắng thua (Q5 giữ nguyên).
- **Ngưỡng chính vẫn là 8 Å.**

### Bài đã cập nhật theo số sau P6 và theo phụ lục G2, H, I (2026-12-02)

`manuscript/checks/update_p6_2026-12-02.py` đã dựng lại các bảng pocket của bài từ các file `_p6`, thêm bảng 6 Å (S23, từ `d10`), density peaks (S24, từ `e2`) và unknown A/C (S25, từ `d9`; hai hướng "chỉ positive" và "positive cùng unknown", cùng cách đọc reference chỉ gồm residue đã kiểm chứng). Câu "bản thảo vẫn đang dùng số trước P6" ở mục "Chạy lại sau G4" không còn đúng. Cách gom chính của bài vẫn là Q2 (H5).
