# Quy tắc pocket — khai báo ngày 2026-12-01, trước khi chạy giai đoạn B

File này viết **trước** khi chạy giai đoạn B và trước khi xem bất kỳ con số pocket nào. Nó khoá bốn trong sáu mục của mục 0 trong `01_revision_plan.md`: **mục 3** (quy tắc khớp pocket), **mục 4** (ATP pocket và distal), **mục 5** (endpoint), **mục 6** (xử lý `unknown`). Đường dẫn tính từ gốc `boltz_direction/`.

Hai mục còn lại — **mục 1** (cách gom predicted pocket từ điểm residue) và **mục 2** (công thức điểm của một pocket) — chỉ chạm tới cấu trúc apo Boltz-2 và file điểm out-of-fold, cả hai hiện **nằm trên server GPU** chứ không có ở máy này (xem `experiments/E0_provenance.txt`). Hai mục đó sẽ viết thành `05_rules_predicted_pocket_<ngày>.md` **trước khi chạy giai đoạn C** và **trước khi đọc bất kỳ điểm model nào**. Quy tắc khớp pocket (P4) được khoá ngay ở đây, trước cả khi biết reference pocket trông thế nào, để không thể chọn ngưỡng theo kết quả.

Lý do phải có file này: bài hiện tại giữ được tính chất "quy tắc viết trước khi xem điểm" ở §2.8; endpoint pocket không được làm mất tính chất đó.

## Dữ liệu vào

- `dataset_v2/b3_ligand_contacts.tsv` — một dòng mỗi bản sao ligand mỗi chuỗi, kèm residue tiếp xúc trong 4,0 Å và `ligand_type` của Kincore.
- `dataset_v2/structures/*.cif.gz` — 835 entry Kincore, chỉ đọc. Đây là nguồn **duy nhất** của reference pocket, vì chỉ entry Kincore có nhãn lớp ligand.
- `dataset_v2/kincore_tables/Human_*.tab` — lớp ligand của Kincore theo `pdbchain`. **Bắt buộc phải dùng**: `b3_ligand_contacts.tsv` chỉ chứa ligand lớp `Type3` và `Allosteric`, hoàn toàn không có ligand ở khe ATP, nên P2 không tính được từ nó. Tiếp xúc 4,0 Å của ligand lớp ATP phải tự tính từ cấu trúc bằng hàm `contacts` của `tools/b3_labels.py` (cùng ngưỡng, cùng cách lọc alt-loc).
- `dataset_v2/structures_mut/*.cif.gz` — entry tải thêm ngày 2026-12-01. Với nhãn residue chúng **chỉ dùng cho độ phủ (R4)** (xem phụ lục của `02_rules_label_2026-12-01.md`). Với pocket, entry nào **có mặt trong bảng Kincore** thì có nhãn lớp ligand, nên được dùng để xác định **ATP pocket (P2)** — không có lý do loại chúng, vì cái thiếu trước đây là nhãn lớp chứ không phải cấu trúc. Chúng **không thể** thêm `ref_distal` pocket, vì `b2` đã tải toàn bộ entry Kincore có ligand `Type3`/`Allosteric` (chính 835 entry của `structures/`); script phải **assert** điều này và dừng nếu gặp entry `structures_mut/` mang ligand `Type3`/`Allosteric`.
- `pocket_ranking/results/a1_label_states_2026-12-01_*.tsv` — nhãn ba trạng thái của giai đoạn A.

Cách số residue và map sang UniProt **không đổi**: dùng lại `chain_map`, `sw_map`, `read_cat`, `parse_atoms`, `identity` của `tools/c1_merge_typeIV58.py`.

## P1. Reference pocket — gom bản sao ligand thành túi

Với mỗi protein, lấy mọi bản sao ligand trong `b3_ligand_contacts.tsv` (status `ok`, ≥1 residue tiếp xúc) của protein đó, đổi residue tiếp xúc sang vị trí UniProt, rồi gom các bản sao bằng **single-linkage trên Jaccard của tập residue, ngưỡng ≥ 0,5**. Residue của một pocket = hợp các bản sao trong pocket đó.

Ngưỡng 0,5 **không phải lựa chọn mới**: đó là ngưỡng `tools/b10_pocket_by_mutant.py` đã dùng từ 2026-11-27 và §2.8 đã công bố cho AURKA, kèm lý do đã ghi trong code — ở 0,3 hai túi kề nhau bị gộp (MEK1: 200/201 bản sao vào một túi), 0,5 và 0,6 cho kết quả y hệt trên cả 5 kinase đã đo, trên 0,7 thì vỡ vụn. Giai đoạn B **báo thêm** kết quả ở 0,3 và 0,6 cho toàn tập như §2.8 đã làm cho AURKA, và **không** đổi ngưỡng theo kết quả.

Loại của pocket, theo lớp ligand Kincore của các bản sao trong nó:

| Loại | Điều kiện | Dùng làm gì |
|---|---|---|
| `atp` | Xem P2 | Mốc tham chiếu, bị loại khỏi danh sách ứng viên |
| `ref_distal` | Có ≥1 bản sao lớp `Allosteric` **drug-like** (R1) | **Reference pocket của endpoint** |
| `proximal` | Chỉ có bản sao lớp `Type3` (và không có bản sao Allosteric drug-like) | Không là reference, dùng cho phân tầng |
| `unknown_pocket` | Chỉ có bản sao `Allosteric` **không** drug-like | Không là reference, **không** tính là trượt |
| `atp_site_other` | Chỉ có bản sao lớp ATP (`Type1`, `Type1.5_Back`, `Type1.5_Front`, `Type2`, `ATPlike`) nhưng không phải pocket được chọn ở P2 | Không là reference, dùng cho phân tầng |

Một pocket chứa cả bản sao Allosteric drug-like lẫn bản sao lớp khác vẫn là `ref_distal`: nhãn là phép hợp, giống nhãn residue của bài.

## P2. ATP pocket

Tổng quát hoá nguyên văn quy tắc §2.8 ("pocket giữ nhiều bản sao nucleotide nhất"), ba bước, dừng ở bước đầu tiên cho kết quả:

1. Pocket giữ **nhiều bản sao nucleotide nhất**. Danh sách mã nucleotide khoá tại đây: `ATP ADP AMP ANP ACP AGS APC ATR ADX GTP GDP GNP GSP`. Script phải in ra mọi mã nó xếp là nucleotide để kiểm lại được.
2. Nếu protein không có bản sao nucleotide nào: pocket giữ nhiều bản sao **lớp ATP của Kincore** nhất (`Type1`, `Type1.5_Back`, `Type1.5_Front`, `Type2`, `ATPlike`).
3. Nếu cũng không có: ATP pocket **không xác định**. Protein đó bị loại khỏi bảng Top-k, vì câu hỏi chính giả định "cho biết trước vị trí pocket ATP". Số protein bị loại theo đường này phải báo trong bảng chính.

Hoà cả hai bước đầu: nếu có đồng hạng thì lấy pocket nhiều residue hơn, rồi tới pocket có vị trí UniProt nhỏ nhất, để quy tắc tất định.

**Không dùng mặt nạ KLIFS.** Câu hỏi còn mở `M_ATP_core` (~48 residue) so với `M_ATP_strict` (21 vị trí KLIFS) là của package tham khảo và **không áp dụng cho hướng này**: ATP pocket ở đây lấy từ nucleotide và ligand lớp ATP **quan sát được trong chính cấu trúc của protein đó**, không từ một mặt nạ dựng sẵn. Nếu giáo sư vẫn muốn mặt nạ KLIFS thì báo thêm như một phép kiểm độ bền, không thay quy tắc này.

## P3. Phân tầng theo khoảng cách tới khe ATP

Mọi bảng Top-k phải báo phân tầng, không chỉ một con số gộp (quyết định 2026-12-01, mục F của `03_doc_package_giao_su_2026-12-01.md`). Khoảng cách của một pocket tới ATP pocket đo trên **một cấu trúc thực nghiệm đại diện** của protein: chuỗi có nhiều residue được resolve nhất trong số các chuỗi mang ligand lớp ATP; nếu không có chuỗi nào như vậy thì chuỗi có nhiều residue resolve nhất.

- `d_min` = khoảng cách nhỏ nhất giữa một nguyên tử nặng của residue thuộc pocket và một nguyên tử nặng của residue thuộc ATP pocket.
- Tầng: **T0** chồng lấp (≥1 residue dùng chung) · **T1** `d_min` < 5 Å · **T2** 5 ≤ `d_min` < 10 Å · **T3** `d_min` ≥ 10 Å.
- **"Distal" của endpoint chính = T2 hoặc T3**, tức không dùng chung residue nào với ATP pocket và `d_min` ≥ 5 Å.

Phải phân tầng vì lớp `Allosteric` của Kincore đo theo hinge và Glu+4 của helix C, không đo theo khe ATP quan sát được, và `tools/b7_atp_overlap.py` đã cho thấy có ligand Allosteric vẫn chồng residue với ligand ở khe ATP. Kết quả T0/T1 báo riêng, không gộp vào con số chính.

## P4. Quy tắc khớp predicted pocket với reference pocket

Khoá tại đây, trước khi biết reference pocket trông thế nào, và **áp y nguyên cho cả bốn phương pháp** của bảng chính (P2Rank, xếp hạng trực tiếp theo tần số tiếp xúc probe Boltz-2, ESM-2+Probe+MCNN, DeepCoF-MCNN):

- Hai tập residue (UniProt) khớp nhau khi **Jaccard ≥ 0,25**.
- Trước khi tính Jaccard, **bỏ khỏi cả hai tập** mọi residue trạng thái `unknown` của giai đoạn A (xem P6).
- Báo thêm ở **0,1** và **0,5** làm phép kiểm độ bền, cùng một lúc, cho mọi phương pháp.
- Một predicted pocket khớp được nhiều reference pocket thì tính cho reference pocket có Jaccard cao nhất, mỗi reference pocket chỉ được tính một lần.

Jaccard thay vì DCA (khoảng cách tâm tới ligand) vì predicted pocket nằm trên cấu trúc apo Boltz-2 còn reference pocket nằm trên cấu trúc thực nghiệm; so theo tập residue UniProt thì không cần superpose hai cấu trúc, nên không mang thêm sai số superposition vào endpoint. Hệ quả phải chặn: Jaccard phạt pocket quá lớn, nên một phương pháp **không** thể thắng bằng cách đề nghị một pocket khổng lồ; trần kích thước cụ thể của predicted pocket thuộc mục 1–2 và sẽ khai báo trong `05_rules_predicted_pocket`.

## P5. Endpoint

- **Chính: Top-3 pocket hit rate per-kinase.** Một kinase được tính "hit" khi ít nhất một `ref_distal` pocket của nó khớp (P4) với một predicted pocket nằm trong **3 hạng cao nhất** của danh sách ứng viên.
- Danh sách ứng viên **không có ATP pocket**: predicted pocket khớp với ATP pocket (cùng quy tắc P4) bị bỏ khỏi danh sách trước khi đánh hạng — chỉ bỏ **một** pocket, cái khớp tốt nhất. Hạng gốc của nó (trước khi bỏ) **phải báo**, vì giáo sư muốn biết pocket 2 của AURKA đứng thứ mấy trong toàn bộ pocket dự đoán kể cả ATP pocket.
- **Phụ: Top-1, Top-5, Top-10.**
- **Độ phủ**, báo ở mỗi cutoff: số `ref_distal` pocket khác nhau thu hồi được / tổng số `ref_distal` pocket, cộng số kinase có từ hai `ref_distal` pocket trở lên.
- **Mẫu số** của hit rate: số kinase có ≥1 `ref_distal` pocket **và** có ATP pocket xác định theo P2. Mọi bảng ghi mẫu số ra, và ghi số kinase bị loại theo từng lý do.
- **Phân tầng P3 báo cùng lúc**: hit rate tính riêng trong từng tầng của reference pocket, cộng con số gộp. Con số gộp không bao giờ đứng một mình.
- **Số reference pocket của từng kinase phải báo kèm**, vì giai đoạn A cho thấy 12 trong 44 protein có dưới 10 residue positive nên nhiều kinase sẽ chỉ có **một** reference pocket, và khi đó mẫu số của Top-3 đọc khác hẳn.
- **Khoảng tin cậy**: cluster bootstrap trên cụm chuỗi của `c4_split_k5_human58.tsv`, 1.000 lần lấy lại, seed **2026** (cùng seed với mọi phép ngẫu nhiên khác của bài).

## P6. Residue `unknown`

Residue trạng thái `unknown` (A hoặc B) của giai đoạn A bị loại khỏi **mọi** phép tính của endpoint: khỏi tập residue của predicted pocket, khỏi tập residue của reference pocket, và khỏi tử số lẫn mẫu số của Jaccard. Chúng **không** tính là âm, và một pocket chỉ gồm residue `unknown` thì không phải reference pocket và cũng không tính là trượt.

## Cái gì KHÔNG làm ở giai đoạn B

- Không chạm tới điểm của bất kỳ model nào. Giai đoạn B chỉ sinh reference pocket, ATP pocket và phân tầng từ cấu trúc thực nghiệm.
- Không sửa `dataset_v2/`. Kết quả vào `pocket_ranking/results/`.
- Không dùng entry của `structures_mut/` để sinh reference pocket.
- Không làm bước 2 của giai đoạn A (đọc tay publication để tách allosteric regulation đã chứng minh); khi bước đó xong, nó chỉ **thu hẹp** tập `ref_distal`, và bảng chính phải ghi rõ đang ở mức curate nào.

---

# Phụ lục A (2026-12-01, cùng ngày, sau phép thử một protein, trước mọi điểm model): sửa P2 và P3

Chữ của P1–P6 ở trên **giữ nguyên**. Phụ lục này ghi hai chỗ phải sửa, vì sao, và sửa thành gì. Cả hai nằm hoàn toàn ở **phía nhãn**: lúc viết phụ lục này chưa có predicted pocket nào, chưa đọc điểm của model nào, và file quy tắc giai đoạn C (`05_rules_predicted_pocket`) chưa viết.

## A1. Vì sao phải sửa

Chạy thử `b1_reference_pockets.py --only O14965` (AURKA). Hai điều cùng lúc:

- Pipeline **tái dựng đúng** hai con số đã công bố ở §2.8: ATP pocket 56 residue, pocket đích 14 residue vùng 166–206, và 64 bản sao Allosteric cho đúng tập vị trí của `c1_ligand_positions_typeIV58.tsv`, không lệch bản nào.
- Nhưng **mọi** `ref_distal` pocket đều ra tầng **T0**, kể cả pocket 2 — tức endpoint distal rỗng.

Nguyên nhân không phải dữ liệu mà là định nghĩa của tôi ở P2. "ATP pocket" ở P2 là **hợp** residue của mọi bản sao trong túi đó: với AURKA là 227 bản sao, trong đó 122 `Type1`, 86 `ATPlike`, 14 `Type1.5_Front`, 5 `Type1.5_Back`. Ligand `Type1.5` và `Type2` theo định nghĩa ăn qua gatekeeper vào **túi sau** — đúng vùng mà câu hỏi của bài muốn gọi là distal. Lấy hợp như vậy thì "khe ATP" phình ra trùm cả vùng distal, và mọi pocket kề đều thành T0. Đây là lỗi thiết kế, không phụ thuộc kết quả của bất kỳ model nào.

Đo lại trên AURKA, chỉ tính **tiếp xúc nucleotide của các bản sao nằm trong chính túi ATP** (86 bản sao ADP/ATP/ANP/ACP/AMP): residue có mặt ở ≥25% bản sao cho **19 residue**, và pocket 2 chung **0/14** residue với tập đó. Ở ngưỡng 50% còn 17 residue, ở 75% còn 13, pocket 2 vẫn chung 0. Ba residue từng làm pocket 2 thành T0 (178, 183, 199) xuất hiện ở **0/86** bản sao nucleotide của túi ATP — chúng đến từ ligand `Type1.5`/`Type2` và từ một bản sao nucleotide ngồi ở chính pocket 2 (1 trong 89 bản sao nucleotide của protein; đáng ghi lại nhưng không phải khe ATP).

## A2. P2 sửa lại — "residue nền của khe ATP"

Việc chọn **túi nào** là ATP pocket **không đổi** (vẫn là ba bước đếm bản sao của P2). Chỉ đổi **tập residue đại diện cho khe ATP**, dùng cho việc loại khỏi danh sách ứng viên và cho mọi phép đo khoảng cách:

- `atp_core` = residue được tiếp xúc bởi **bản sao nucleotide nằm trong túi ATP**, giữ residue có mặt ở **≥ 25%** các bản sao đó.
- Nếu túi ATP không có bản sao nucleotide nào: cùng quy tắc ≥ 25% nhưng trên các bản sao **lớp ATP của Kincore** trong túi đó.
- Ngưỡng đồng thuận **25%** là lựa chọn **bảo thủ nhất** trong ba mức đã đo (25% cho tập lớn nhất, tức tiêu chuẩn distal khắt khe nhất). Báo kèm 50% và 75% cho toàn tập làm phép kiểm độ bền, cùng một lúc, không chọn theo kết quả.
- Vẫn báo cả **hợp** residue của toàn túi ATP (`atp_union`) để thấy nó phình thế nào.

## A3. P3 sửa lại — phân tầng theo mức chồng lấp rồi mới theo khoảng cách

`f_ov` = |pocket ∩ `atp_core`| / |pocket|. `d_min` đo tới `atp_core` (không phải tới `atp_union`), trên cùng cấu trúc đại diện như P3 gốc.

| Tầng | Điều kiện |
|---|---|
| **T0** | `f_ov` ≥ 0,5 — pocket về cơ bản *là* khe ATP |
| **T1** | 0 < `f_ov` < 0,5, hoặc `f_ov` = 0 và `d_min` < 5 Å — kề khe ATP |
| **T2** | `f_ov` = 0 và 5 ≤ `d_min` < 10 Å |
| **T3** | `f_ov` = 0 và `d_min` ≥ 10 Å |

## A4. Endpoint chính sửa lại (P5)

- **Mẫu số chính**: kinase có ≥1 `ref_distal` pocket **không thuộc T0** (tức `f_ov` < 0,5), và có ATP pocket xác định.
- Bảng chính báo **con số gộp trên mẫu số đó, cộng cùng lúc ba bảng con T1 / T2 / T3**. Con số gộp không bao giờ đứng một mình (quyết định mục F ngày 2026-12-01).
- Lý do không lấy "distal = T2 hoặc T3" làm mẫu số chính: lớp `Allosteric` của Kincore đo theo hinge và Glu+4 nên nhiều site của nó **kề** khe ATP chứ không xa; nếu bỏ T1 khỏi mẫu số thì bảng chính còn quá ít kinase để đọc. Tầng T1 vẫn báo riêng, không gộp lẫn T2/T3.

## Phụ lục B (2026-12-01): giai đoạn B sau R9 và R10 — có phải chạy lại không

Chạy lại nguyên `tools/b1_reference_pockets.py` trên nhãn mới (`a1_label_states_2026-12-01_pdbfull_res3.tsv`, sau R9 và R10), ra `b1_pockets_2026-12-01_res3.tsv`. `b1` có sửa hai chỗ nhỏ: nhận `--labels` để chỉ đúng file nhãn, mặc định lấy bản `_pdbfull` mới nhất theo tên (nên bản có R10 được ưu tiên), và cột `n_unknown` giờ tính cả `unknown-C`. Tên file ra có hậu tố theo file nhãn nên **không ghi đè** bản cũ.

**Kết quả: 0 ô khác nhau.** So từng pocket giữa `b1_pockets_2026-12-01.tsv` và `b1_pockets_2026-12-01_res3.tsv` trên các cột `kind`, `n_res`, `stratum`, `residues`, `n_copies`, `d_min`, `f_ov`: 256 pocket ở cả hai bản, không pocket nào mất, không pocket nào mới, **không một ô nào khác**. Phân tầng vẫn T0 3 · T1 58 · T2 23 · T3 33, mẫu số endpoint vẫn **114 pocket trên 43 kinase**, AURKA vẫn đúng hai con số của §2.8.

**Lý do phải nói rõ: giai đoạn B không ăn R10.** Pocket dựng từ bản sao ligand trong bảng Kincore đọc thẳng từ cấu trúc, còn file nhãn chỉ dùng để lấy danh sách 44 protein và tập `unknown`. Vậy "0 ô khác" nghĩa là R10 **không chạm tới** đường dựng pocket, chứ không phải R10 không có tác dụng ở đó. Đã đo xem nếu áp R10 cho cả bản sao của giai đoạn B thì sao:

- **0 / 119** reference distal pocket biến mất (không pocket nào chỉ dựa vào entry trượt R10).
- **2 / 119** pocket nhỏ lại: `P54646_p2` PRKAA2 (9 entry, trượt 3: 4CFE 3,02 Å · 4CFF 3,92 Å · 6B2E 3,80 Å) và `Q13131_p2` PRKAA1 (4 entry, trượt 1: 6C9J 3,05 Å). Cả hai đều còn entry đạt chuẩn nên vẫn tồn tại.
- Mẫu số endpoint không đổi.

Vậy **giai đoạn B và C không phải chạy lại** vì R9 hay R10, và kết luận này không phụ thuộc vào việc có mở rộng R10 sang giai đoạn B hay không. Nếu sau này muốn thống nhất tuyệt đối thì chỉ cần lọc bản sao theo `a4_quality` trước khi gom pocket; ảnh hưởng tối đa là hai pocket trên.
