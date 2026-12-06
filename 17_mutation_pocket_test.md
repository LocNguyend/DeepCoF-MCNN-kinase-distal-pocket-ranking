# 17. Phép thử vị trí túi qua các dạng đột biến của cùng một kinase: ABL1, EGFR, TYK2, MEK1 (bản 2, 2026-11-27)

Trạng thái: **nháp cho người chịu trách nhiệm xem**. Người soạn: Claude (AI), không độc lập; mọi số phải được Nguyễn Đức Lộc kiểm. Mọi con số đánh **đo** đều do script trong dự án ghi ra file, nêu ở mục 9; mọi câu về dược lý đánh **trí nhớ, chưa kiểm** vì chưa tra lại bài báo gốc.

Ý tưởng là của Lộc (2026-11-26): *"có nhiều thuốc gắn vào túi ATP của các protein kinase, và nếu bị đột biến sẽ có nhiều dạng của một protein kinase đó. Tôi muốn test trên nhiều dạng đột biến của cùng một protein kinase để xem vị trí có ligand có giống nhau ở cùng residue allosteric không."*

File này **chỉ dùng cấu trúc thực nghiệm**. Không có Boltz, không có ESM-2, không có mô hình nào, nên không có vấn đề rò rỉ dữ liệu huấn luyện. Nó không thay file nào; nó bổ sung cho `15_application_story.md` (ca ứng dụng) bằng số đo thật.

## 0. Tóm tắt

- **Phép thử như phát biểu ban đầu (độ chồng residue) không đo được kháng thuốc.** Trên ABL1, nilotinib giữ **25/25 residue y hệt nhau** giữa dạng bình thường và dạng mang T315I (Jaccard 1,00), dù T315I là đột biến phá hiệu lực của nó trên lâm sàng (trí nhớ, chưa kiểm). Asciminib chỉ giữ 16/20 (Jaccard 0,80). Tức thuốc *bị kháng* lại ổn định hơn thuốc *không bị kháng* theo thước đo này. Độ chồng residue đo **hình dạng túi**, không đo hiệu lực.
- **Thước đo thay thế phân biệt được: residue bị đột biến có NẰM TRONG bộ residue mà thuốc chạm hay không.** Nhị phân, tính từ đúng dữ liệu đó, và trên ABL1 khớp 4/4 với dược lý đã biết, gồm cả ca khó là axitinib.
- **ABL1 là ca đặc biệt, EGFR không phải.** Túi myristoyl của ABL1 là một túi riêng (cách khe ATP 26 đến 28 Å, không chung residue nào). Các chất "allosteric" của EGFR (EAI045, JBJ, VNS, 9LL, YY3, YW5) **không tạo thành túi riêng** — 516 trong 525 bản sao ligand của EGFR rơi vào cùng một túi — và **cả 5 chất đều chạm residue 790**, tức không được hình học che chắn khỏi T790M.
- **Thước đo còn tách được hai loại cơ chế đột biến** trên EGFR: T790M nằm trong túi ở 102/107 lần (kháng do cản trở không gian), còn L858R nằm ngoài túi ở 62/67 lần (đột biến hoạt hóa, không chạm thuốc).
- **Số đơn vị vẫn nhỏ cho một tuyên bố chung:** ABL1 chỉ có 3 đột biến, EGFR có 9 (trong đó 5 là đột biến nhân tạo để kết tinh). Đây là hai ca, không phải một mẫu.
- **Asciminib mới chỉ được kết tinh trên MỘT đột biến lâm sàng** (đo, mục 3d): hai cấu trúc, một WT (8SSN) và một T315I (5MO4). Dù ABL1 trên lâm sàng có rất nhiều đột biến kháng thuốc (E255K, M351T, Y253H, F317L… trí nhớ, chưa kiểm), **không đột biến nào trong số đó có cấu trúc kèm asciminib**. Nên câu "ABL1 nhiều dạng đột biến mà thuốc allosteric vẫn gắn được" **chưa có trong dữ liệu**: nó dựa trên một cấu trúc duy nhất.
- **Ngược lại, các chất allosteric của EGFR được kết tinh trên NHIỀU dạng đột biến hơn asciminib** (đo, mục 4d): YY3 có 7 dạng (5 dạng lâm sàng) trên 10 entry; 8JC, 9LL, VNS mỗi chất 2 dạng lâm sàng. Về độ phủ đột biến, EGFR mạnh hơn ABL1, không yếu hơn.
- **Bản 2 thêm hai kinase ở hai bệnh khác và đổi hai kết luận** (đo, mục 5):
  - **TYK2 (vảy nến, bệnh tự miễn) có nhiều dữ liệu nhất cho câu chuyện hai túi**: 43 bản sao ligand trên **21 entry** ở domain không xúc tác (so với asciminib 2 entry), hai túi ở hai domain cách nhau ~300 residue nên không chung residue nào, và 4OLI chuỗi A có cùng một hợp chất chiếm cả hai túi một lúc.
  - **Nhưng sau khi tra bài báo gốc của 4OLI (mục 5a-bis), hợp chất đó là một chất cạnh tranh ATP, và chỗ nó gắn trong JH2 được bài báo gọi là "active site of the pseudokinase".** Nên 4OLI chứng minh "hai khe nucleotide tách biệt chiếm được đồng thời", **không** chứng minh "thuốc allosteric cùng tồn tại với thuốc khe ATP". Câu tôi viết ở bản trước, rằng 4OLI mạnh hơn 5MO4 của ABL1, là **sai và đã sửa**.
  - **MEK1 (u hắc tố) lộ ra một lỗi của bước gom túi**: ở ngưỡng Jaccard 0,3 mà `15_application_story.md` mục 2b khai, 200/201 bản sao ligand của MEK1 bị gộp thành **một** túi — ATP và các chất ức chế MEK allosteric đã duyệt nằm chung cụm. **Đổi ngưỡng lên 0,5 chữa được** và không đổi ABL1, TYK2, EGFR (đo, mục 5c).
  - **M-B không chạy được trên hai kinase mới**: TYK2 và MEK1 **không có đột biến lâm sàng nào** được kết tinh kèm thuốc trong PDB; toàn bộ đột biến của chúng là đột biến nhân tạo. Nên M-B không phải thước đo mở rộng được cho nhiều kinase (xem lại quyết định 2 ở mục 8).

## 1. Hai thước đo và vì sao cần thước đo thứ hai

| Mã | Thước đo | Tính thế nào | Đo cái gì |
|---|---|---|---|
| **M-A** | độ chồng residue | Jaccard giữa bộ residue mà **cùng một mã ligand** chạm, ở hai dạng đột biến khác nhau của cùng protein | túi có đổi hình dạng không |
| **M-B** | đột biến nằm trong túi | vị trí residue bị đột biến (số UniProt) có thuộc bộ residue mà ligand chạm trong **chính cấu trúc mang đột biến đó** hay không | đột biến có chạm thuốc không |

M-A là cách phát biểu ban đầu. Kết quả mục 3 cho thấy nó **không** mang tín hiệu kháng thuốc, nên không dùng một mình. M-B là thay thế, và mục 3 cho thấy nó khớp với dược lý.

**Vì sao M-A thất bại:** một đột biến có thể giữ nguyên hình dạng túi mà vẫn phá liên kết — đổi một nguyên tử, thêm một nhóm methyl, mất một liên kết hydro — mà danh sách residue trong 4,0 Å không đổi. T315I đổi threonine thành isoleucine ở đúng residue nilotinib chạm; residue vẫn ở đó, vẫn trong 4 Å, nên M-A không thấy gì.

## 2. Dữ liệu (đo)

| Mục | ABL1 (P00519) | EGFR (P00533) | Nguồn |
|---|---|---|---|
| Entry PDB có ở RCSB | 87 | 394 | RCSB Search API, 2026-11-26 |
| Đã tải về | 87 (77 mới, 10 đã có) | 394 (355 mới, 39 đã có) | `dataset_v2/structures_mut_manifest.tsv` |
| Cấu trúc dùng được sau kiểm identity | **72** | **357** | file đo mục 9 |
| Chuỗi bị bỏ (không map được hoặc identity < 0,9) | 16 | 19 | như trên |
| Bản sao ligand ≥ 15 nguyên tử nặng | 100 | 525 | như trên |
| Số mã ligand khác nhau | 29 (túi 1) | 199 (túi 1) | như trên |
| Cấu trúc có đột biến | **21** | **170** | như trên |
| Đột biến không chuyển được sang số UniProt | 1 (`H59Q`) | 8 (`A865E`, `A866E`, `A867K`, `E158G`, `E164G`, `E666G`, `E909G`, `F973A`) | như trên |

**Các dạng đột biến tìm thấy** (đo; cột "loại" là trí nhớ, chưa kiểm):

| Protein | Đột biến | Số dòng trong bảng M-B | Loại |
|---|---|---|---|
| ABL1 | T315I | 5 | lâm sàng, kháng thuốc (gatekeeper) |
| ABL1 | H396P | 3 | lâm sàng, hoạt hóa |
| ABL1 | D363N | 2 | **nhân tạo** (aspartate xúc tác của motif HRD, làm enzyme mất hoạt tính để dễ kết tinh) |
| EGFR | T790M | 107 | lâm sàng, kháng thuốc (gatekeeper) |
| EGFR | L858R | 67 | lâm sàng, hoạt hóa |
| EGFR | V948R | 51 | **nhân tạo** (chặn tạo dimer) |
| EGFR | E865A, E866A, K867A | 39 mỗi cái | **nhân tạo** (bộ ba, phá giao diện dimer) |
| EGFR | C797S | 21 | lâm sàng, kháng osimertinib |
| EGFR | G719S | 2 | lâm sàng, hoạt hóa |
| EGFR | I706Q | 1 | chưa rõ |

Nghĩa là trong 9 dạng của EGFR chỉ có 4 là đột biến lâm sàng; 5 dạng còn lại là đột biến người làm thí nghiệm tự đưa vào. Mọi con số dưới đây về cơ chế chỉ đọc trên 4 dạng lâm sàng.

## 3. Kết quả ABL1

### 3a. Các túi (đo)

Gom bản sao ligand thành túi bằng single-linkage trên độ chồng residue (Jaccard ≥ 0,3, cùng luật với `15_application_story.md` mục 2b). Ra 5 túi; hai túi đáng kể:

| Túi | Vùng residue (số UniProt) | Bản sao | Mã ligand | Dạng đột biến | Lõi/hợp | Jaccard nhỏ nhất | Đọc là |
|---|---|---|---|---|---|---|---|
| 1 | 248–387 | 79 | 29 | 5 | 9/44 | 0,28 | **khe ATP** |
| 2 | 332–510 | 14 | 6 | 2 | **17/24** | **0,71** | **túi myristoyl** |

Lõi 17 residue của túi myristoyl, có mặt ở **cả dạng bình thường và dạng mang T315I**: 332, 337, 340, 341, 344, 429, 432, 433, 434, 435, 462, 464, 465, 468, 493, 502, 506.

Bốn residue mà hai dạng khác nhau đều ở rìa túi. Các vị trí mà đột biến kháng asciminib đã biết rơi vào (A337V, P465S, V468F, I502L — trí nhớ, chưa kiểm) đều nằm trong lõi 17 residue này.

**Hai túi cách nhau bao xa** (đo trong phiên, mã chưa lưu vào dự án): trong 5MO4, tâm khối của asciminib và của nilotinib cách nhau **27,8 Å**, không chung residue nào; trong 8SSN, asciminib và một quinazoline cách nhau 26,2 Å; trong 7N9G, imatinib và dasatinib cách nhau 26,4 Å. Cả ba cấu trúc đều có **hai thuốc gắn đồng thời trên cùng một chuỗi protein**.

### 3b. M-A: cùng một ligand, hai dạng đột biến (đo)

| Túi | Thuốc | Dạng | Lõi/hợp | Jaccard |
|---|---|---|---|---|
| 1 (ATP) | nilotinib (NIL) | WT so với T315I+D363N | 25/25 | **1,00** |
| 1 (ATP) | A1CZ6 | WT so với T315I | 17/19 | 0,89 |
| 1 (ATP) | 919 | WT so với T315I | 21/25 | 0,84 |
| 2 (myristoyl) | asciminib (AY7) | T315I+D363N so với WT | 16/20 | **0,80** |
| 1 (ATP) | axitinib (AXI) | T315I so với WT | 13/19 | 0,68 |

Thứ tự này là bằng chứng chống lại M-A: thuốc bị kháng (nilotinib) đứng đầu, thuốc không bị kháng (asciminib) đứng thứ tư.

### 3c. M-B: đột biến có nằm trong túi của thuốc không (đo)

| Túi | Thuốc | Đột biến | Nằm trong túi | Cấu trúc | Dược lý đã biết (trí nhớ, chưa kiểm) |
|---|---|---|---|---|---|
| 1 | nilotinib | T315I | **TRONG** | 5MO4 | T315I phá hiệu lực — khớp |
| 1 | 919 | T315I | **TRONG** | 3QRJ | thuốc khe ATP — khớp |
| 1 | A1CZ6 | T315I | **TRONG** | 9YUB | thuốc khe ATP — khớp |
| 1 | axitinib | T315I | ngoài | 4TWP | **axitinib còn tác dụng trên T315I** — khớp |
| 2 | **asciminib** | **T315I** | **ngoài** | 5MO4 | còn tác dụng trên T315I — khớp |
| 2 | asciminib | D363N | ngoài | 5MO4 | đột biến nhân tạo, không liên quan |
| 1 | ADP, AGS, P16 | H396P | ngoài | 2G2I, 2G2F, 2G2H | H396P là đột biến hoạt hóa, không chạm ligand — khớp |

**Bốn trên bốn khớp**, chỉ từ hình học. Ca đáng chú ý nhất là axitinib: nó là thuốc cạnh tranh ATP nhưng M-B xếp vào "ngoài túi", và theo trí nhớ thì axitinib thật sự còn tác dụng trên BCR-ABL T315I. Nghĩa là M-B không phân biệt "ATP so với allosteric" mà phân biệt **đột biến có chạm thuốc hay không** — đúng cơ chế hơn. Nhưng xem mục 4d: EGFR cho phản ví dụ, nên M-B chỉ là điều kiện cần.

### 3d. Độ phủ đột biến của từng thuốc ABL1 (đo) — chỗ yếu nhất của ca này

| Thuốc | Entry | Số dạng | Trong đó lâm sàng | Các dạng |
|---|---|---|---|---|
| **asciminib (AY7)** | **2** | **2** | **1** | WT; T315I+D363N |
| nilotinib (NIL) | 2 | 2 | 1 | WT; T315I+D363N |
| axitinib (AXI) | 2 | 2 | 1 | WT; T315I |
| imatinib (STI) | 6 | 1 | 0 | WT |
| 3YY, KWD, KWV, KWP | 1 mỗi cái | 1 | 0 | WT |

**Toàn bộ kết luận về asciminib đứng trên một cấu trúc đột biến duy nhất (5MO4).** Các ligand khác của túi myristoyl (imatinib, 3YY, họ KWD/KWV/KWP) chỉ có cấu trúc trên dạng bình thường, nên không đóng góp gì cho phép thử. Đây là giới hạn nghiêm trọng nhất của ca ABL1, và tải thêm PDB **không** chữa được: 87 entry đã là toàn bộ ABL1 có ở RCSB (đo 2026-11-26).

## 4. Kết quả EGFR

### 4a. EGFR gần như chỉ có một túi (đo)

| Túi | Vùng residue | Bản sao | Mã ligand | Dạng đột biến | Lõi/hợp | Jaccard nhỏ nhất |
|---|---|---|---|---|---|---|
| 1 | 716–1006 | **516** | 199 | 20 | 3/63 | 0,16 |
| 2 | 772–1015 | 8 | 1 (`PE5`, phụ gia PEG) | 2 | 8/9 | 0,89 |
| 3 | 750–753 | 1 | 1 | 1 | 4/4 | 1,00 |

516 trong 525 bản sao rơi vào một túi duy nhất. Các chất allosteric của EGFR **không tách ra thành túi riêng** ở luật gom Jaccard ≥ 0,3: chúng liền kề khe ATP. Đây là xác nhận bằng hình học cho điều `15_application_story.md` mục 1 đã ghi từ bảng Kincore ("các chất allosteric kiểu JBJ, VNS, 9LL, YW5 bị Kincore xếp Type 3").

Hệ quả: **không thể kể cho EGFR cùng câu chuyện hai túi như ABL1.**

### 4b. M-B trên 4 đột biến lâm sàng của EGFR (đo)

| Đột biến | Nằm trong túi | Nằm ngoài túi | Đọc là |
|---|---|---|---|
| **T790M** | **102** | 5 | đột biến **chạm thuốc**: kháng do cản trở không gian |
| **L858R** | 5 | **62** | **không chạm thuốc**: đột biến hoạt hóa, đổi cân bằng cấu hình |
| C797S | 5 | 16 | mất liên kết cộng hóa trị, không phải cản trở |
| G719S | 2 | 0 | ít dữ liệu, chưa đọc |

Thước đo tách được hai cơ chế mà không cần biết trước cơ chế nào là cơ chế nào.

### 4c. Mọi chất allosteric của EGFR đều chạm residue 790 (đo)

| Chất | T790M nằm trong túi | Cấu trúc |
|---|---|---|
| 9LL | **TRONG** | 7JXM |
| JBJ | **TRONG** | 7JXP |
| VNS | **TRONG** | 7LG8 |
| YW5 | **TRONG** | 8GK5 |
| YY3 | **TRONG** | 7JXW |

Trái ngược với asciminib (ngoài túi). Đây là kết quả chính của việc thêm EGFR: **"allosteric" trên nhãn không đồng nghĩa với "được hình học che chắn khỏi đột biến kháng thuốc"**.

### 4d. Độ phủ đột biến của từng chất, và một phản ví dụ cho M-B (đo)

| Chất | Entry | Số dạng | Trong đó lâm sàng | Các dạng |
|---|---|---|---|---|
| YY3 | 10 | 7 | **5** | T790M; L858R; L858R+V948R; C797S+E865A+E866A+K867A+L858R+T790M; E865A+E866A+K867A |
| 9LL | 4 | 2 | 2 | C797S+T790M+V948R; T790M+V948R |
| VNS | 5 | 2 | 2 | L858R+V948R; T790M+V948R |
| 8JC | 2 | 2 | 2 | L858R; T790M |
| JBJ | 3 | 1 | 1 | T790M+V948R |
| YW5 | 2 | 1 | 1 | T790M+V948R |

**Đây là phản ví dụ cho M-B, phải ghi rõ.** Cả 6 chất đều chạm residue 790 (mục 4c), tức M-B xếp là "đột biến trong túi". Nhưng họ EAI045 và JBJ được phát triển **để dùng trên EGFR mang T790M**, và một số chất cần đúng nền T790M hoặc L858R mới có hiệu lực (trí nhớ, chưa kiểm; `02_literature_review.md` và `15_` mục 1 ghi chúng còn ở mức nghiên cứu). Nghĩa là:

> M-B chỉ nói đột biến **có thể tác động** đến liên kết, **không** nói tác động theo hướng nào. Một đột biến trong túi có thể phá liên kết (T315I với nilotinib) **hoặc tạo ra chính cái túi đó** (T790M với họ EAI045).

Vậy M-B không phải thước đo kháng thuốc. Nó là thước đo "đột biến có nằm trong vùng tiếp xúc hay không", và chỉ là **điều kiện cần** cho kháng thuốc theo cơ chế cản trở không gian, không phải điều kiện đủ. Bốn ca khớp ở mục 3c là trên một protein; EGFR cho ít nhất 6 ca mà hướng tác động đi ngược.

## 5. Kinase thứ ba và thứ tư: TYK2 (bệnh tự miễn) và MEK1 (u hắc tố)

Chọn theo quyết định 3 của bản 1. Lý do chọn hai cái, không một: TYK2 có túi allosteric ở **domain khác**, MEK1 có túi allosteric **ngay cạnh khe ATP** — hai hình học đối lập, nên một mình cái nào cũng không nói được bước gom túi có chịu được hay không.

| Mục | TYK2 (P29597) | MEK1 / MAP2K1 (Q02750) |
|---|---|---|
| Bệnh | vảy nến, bệnh tự miễn | u hắc tố, ung thư đại trực tràng |
| Thuốc allosteric đã duyệt | có (deucravacitinib, trí nhớ, chưa kiểm) | có (trametinib, cobimetinib, selumetinib, binimetinib — trí nhớ, chưa kiểm) |
| Entry PDB ở RCSB | 52 | 102 |
| Entry có đột biến | 24 | 60 |
| Cấu trúc dùng được sau kiểm identity | **50** | **96** |
| Chuỗi bị bỏ | 2 | 4 |
| Bản sao ligand ≥ 15 nguyên tử nặng | 73 | 201 |
| Cấu trúc có đột biến | 20 | 32 |
| Đột biến không chuyển được sang số UniProt | 1 (`S1016A`) | 8 (`D587E`, `F559E`, `Q156R`, `R563A`, `S265N`, `S266K`, `S365A`, `Y267F`) |

Tám đột biến không chuyển được của MEK1 phần lớn là của **protein khác trong cùng entry** (BRAF, KSR1 đồng kết tinh): `b10` đọc `_entity.pdbx_mutation` của mọi entity polymer, không chỉ entity của MEK1. Bước kiểm residue gốc khớp chuỗi UniProt đã loại chúng, nên không sai số, nhưng đây là một lỗi cần sửa (mục 10).

### 5a. TYK2: hai túi tách sạch, ở hai domain khác nhau (đo)

| Túi | Vùng residue | Bản sao | Mã ligand | Dạng đột biến | Lõi/hợp | Jaccard nhỏ nhất | Đọc là |
|---|---|---|---|---|---|---|---|
| 1 | 595–775 | **43** | **21** | 2 | 15/29 | 0,52 | **domain JH2** (pseudokinase, không xúc tác) |
| 2 | 901–1041 | 29 | 27 | 6 | 12/26 | 0,52 | **domain JH1** (xúc tác), khe ATP |

Hai túi cách nhau khoảng 300 residue trong chuỗi, thuộc hai domain riêng, **không chung residue nào**.

**Đây là ca hai túi có nhiều dữ liệu nhất trong bốn kinase.** Túi không xúc tác của TYK2 có **21 entry** mang ligand, so với túi myristoyl của ABL1 chỉ có 2 entry mang asciminib (mục 3d). Chỗ yếu nhất của ca ABL1 không còn ở đây.

**4OLI chuỗi A mang ligand `2TT` ở CẢ HAI túi cùng một lúc** (đo). Đã kiểm lại trong chính file: chuỗi A trải từ residue UniProt **579 đến 1177**, 539 residue có tọa độ, identity **1,00** — một chuỗi polymer duy nhất đi qua cả hai domain. Hai bản sao `2TT` (resnum 1201 và 1202) chạm hai bộ residue **không chung một residue nào**: 595–741 (15 residue) và 901–1041 (18 residue).

### 5a-bis. Đã đối chiếu 4OLI với bài báo gốc (2026-11-27) — và bài báo sửa cách đọc của tôi

Nguồn: Lupardus PJ, Ultsch M, Wallweber H, Bir Kohli P, Johnson AR, Eigenbrot C. *Structure of the pseudokinase–kinase domains from protein kinase TYK2 reveals a mechanism for Janus kinase (JAK) autoinhibition.* PNAS 2014;111(22):8025–8030. PMID 24843152, DOI 10.1073/pnas.1401180111. Đọc toàn văn trên Europe PMC (`europepmc.org/article/PMC/PMC4050602`).

**Những gì bài báo xác nhận:**

- Hợp chất `2TT` là **"compound 7012"**, lấy từ Liang J và cs., *J Med Chem* 2013;56:4521 ("4-aminopyridine benzamide scaffold... TYK2 inhibitors") — khớp với công thức RCSB cho `2TT`: 2-chloro-N-{2-[(cyclopropylcarbonyl)amino]pyridin-4-yl}benzamide, C₁₆H₁₄ClN₃O₂, 316 Da.
- Bài báo nói rõ hợp chất gắn **cả hai** domain. Ở domain xúc tác: *"compound 7012 interacts with the kinase hinge via both the amide nitrogen and carbonyl oxygen atoms of residue Val981."* Ở pseudokinase: *"We also find compound 7012 bound within the active site of the pseudokinase... with the pyridyl-amide moiety interacting with residue Val690."*
- **Hai residue bản lề đó nằm đúng trong bộ residue tôi đo được**: 981 trong bộ của bản sao JH1 (901–1041) và 690 trong bộ của bản sao JH2 (595–741). Phép đo của tôi khớp độc lập với bài báo.
- Construct là **kinase-inactive D1023N**, residue 566–1187, biểu hiện ở tế bào côn trùng. Xác nhận phỏng đoán ở mục 5b: `D1023N` là đột biến nhân tạo làm mất hoạt tính, cùng mẹo với `D363N` của ABL1.

**Những gì bài báo bác bỏ, và phải sửa:**

> Compound 7012 được bài báo gọi là **"a TYK2-specific ATP-competitive inhibitor"**: *"Addition of a TYK2-specific ATP-competitive inhibitor (24) to the protein sample enabled crystallization."* Và chỗ nó gắn trong JH2 được gọi là **"the active site of the pseudokinase"**, tức **khe nucleotide của pseudokinase**, không phải một túi allosteric. Hình 2A của bài báo còn đặt compound 7012 trong JH2 của TYK2 chồng lên **ATP** gắn trong JH2 của JAK2 (PDB 4FVQ).

Nên **4OLI không phải ca tương đương 5MO4 của ABL1**, và câu tôi viết ở bản trước ("mạnh hơn một bậc") là sai. Ở 5MO4 là một thuốc khe ATP cộng một thuốc ở túi myristoyl — hai loại túi khác nhau. Ở 4OLI là **một hợp chất cạnh tranh ATP vừa cả hai khe ATP của hai domain**. Nó chứng minh "hai khe nucleotide tách biệt, chiếm được đồng thời trên một chuỗi", **không** chứng minh "một thuốc allosteric cùng tồn tại với một thuốc khe ATP".

**Cảnh báo ở bản trước giờ đã được xác nhận bằng chính lời bài báo.** Domain JH2 là pseudokinase và nó có khe nucleotide riêng — tôi đã thấy `AGS` (ATP-γ-S) ×2 trong 43 bản sao của túi 1 (đo), và bài báo gọi thẳng chỗ đó là active site của pseudokinase. Nên với TYK2, "allosteric" chỉ có nghĩa **so với domain xúc tác**. Câu "túi allosteric không phải khe ATP" là **sai** với TYK2, và phải không bao giờ xuất hiện trong manuscript.

Bài báo **không** đề xuất JH2 làm đích thuốc, và **không** nhắc deucravacitinib (bài năm 2014, trước khi thuốc đó có). Nên việc deucravacitinib gắn JH2 vẫn là **trí nhớ, chưa kiểm** — chưa có nguồn nào trong dự án chứng minh nó.

### 5b. TYK2 và MEK1 không có đột biến lâm sàng nào trong PDB, nên M-B không đo được (đo)

| Protein | Các đột biến tìm thấy | Loại (trí nhớ, chưa kiểm) |
|---|---|---|
| TYK2 | C936A, Q969A, E971A, K972A, C1142A | **nhân tạo**: bỏ cysteine và điện tích bề mặt cho dễ kết tinh |
| TYK2 | D1023N | **nhân tạo**: aspartate xúc tác của motif HRD, làm mất hoạt tính — cùng mẹo với D363N của ABL1 |
| TYK2 | I1114L | chưa rõ |
| MEK1 | S218A+S222A, S218D+S222D | **nhân tạo**: hai serine của activation loop, bắt chước hoặc chặn phosphoryl hóa |
| MEK1 | S298A, T292A, T286A, S298N+S299K+Y300F, S298N+S299K+Y300K | **nhân tạo**: bỏ các vị trí phosphoryl hóa |

**Toàn bộ 100 dòng M-B của TYK2 và 45 dòng M-B của MEK1 đều ra "ngoài túi"** (đo). Không có một dòng nào "trong túi", vì không có đột biến lâm sàng nào để đo. Biến thể tự nhiên nổi tiếng của TYK2 (P1104A) **không có** trong PDB; các đột biến lâm sàng của MEK1 (P124L, C121S, F53L, K57N — trí nhớ, chưa kiểm) cũng không.

**Hệ quả cho quyết định 2 ở mục 8:** M-B cần **đột biến kháng thuốc lâm sàng được kết tinh kèm thuốc**. ABL1 và EGFR có; TYK2 và MEK1 — dù có 24 và 60 entry "có đột biến" — thì không có cái nào. Nên M-B không mở rộng được thành phép đo trên nhiều kinase chỉ bằng cách tải thêm PDB. Hai trên bốn kinase là trần dữ liệu, không phải trần công sức.

### 5c. MEK1 làm lộ một lỗi của bước gom túi — và chữa được bằng một con số (đo)

Ở ngưỡng Jaccard ≥ 0,3 mà `15_application_story.md` mục 2b khai:

| Túi | Vùng residue | Bản sao | Mã ligand | Dạng | Lõi/hợp | Jaccard nhỏ nhất |
|---|---|---|---|---|---|---|
| 1 | 74–234 | **200** | 51 | 8 | 13/55 | **0,34** |
| 2 | 87–130 | 1 | 1 | 1 | 5/5 | 1,00 |

200 trong 201 bản sao vào **một** túi. Trong cùng cụm đó có `ANP` (đồng đẳng ATP) ×56 **và** `CHU`, `LCJ`, `EUI`, `A1AHE` — các chất ức chế MEK không phải nucleotide. Jaccard nhỏ nhất là 0,34, tức cụm này được nối lại nhờ đúng vài cặp vừa quá ngưỡng 0,3.

Nhưng hai vị trí có thật: **4MNE chuỗi H mang `573` và `ACP` cùng lúc** (đo).

Quét ngưỡng (đo; "tách" = hai ligand mốc rơi vào hai cụm khác nhau):

| Ngưỡng | MEK1: `ANP` so với `CHU` | Cụm ≥5 của MEK1 | ABL1: `NIL` so với `AY7` | TYK2: `AGS` so với `IZA` | EGFR: `ANP` so với `YY3` |
|---|---|---|---|---|---|
| 0,3 | **cùng cụm** | 1 | tách | tách | **cùng cụm** |
| 0,4 | **cùng cụm** | 1 | tách | tách | **cùng cụm** |
| **0,5** | **tách** | 2 | tách | tách | **cùng cụm** |
| **0,6** | **tách** | 2 | tách | tách | **cùng cụm** |
| 0,7 | tách | 2 | tách | tách | cùng cụm |
| 0,8 | tách | 3 (vỡ vụn: 10 cụm ≥2) | tách (vỡ: 8 cụm ≥2) | tách | cùng cụm (vỡ: 7 cụm ≥2) |

Ở ngưỡng 0,5 và 0,6 MEK1 tách **y hệt nhau**, nên lựa chọn này không nằm trên lưỡi dao:

| Cụm | Bản sao | Mã ligand | Dạng | Lõi/hợp | Jmin | Vùng residue | Mã ligand nhiều nhất | Đọc là |
|---|---|---|---|---|---|---|---|---|
| 1 | 114 | 15 | 8 | 12/40 | 0,52 | 74–225 | `ANP`×56, `ATP`×13, `ADP`×13, `AGS`×12, `ACP`×8 | **khe ATP** |
| 2 | 86 | 36 | 3 | 25/39 | 0,68 | 77–234 | `A1AHE`×14, `LCJ`×12, `CHU`×12, `4BM`×5, `573`×4, `EUI`×3 | **túi allosteric** |

Cụm 1 gom đúng toàn bộ nucleotide (102 trong 114 bản sao là ATP/ADP và đồng đẳng); cụm 2 gom đúng các chất ức chế không phải nucleotide. **Không có bước nào biết trước thuốc nào thuộc loại nào** — việc tách là từ hình học thuần.

**Đề xuất cụ thể: đổi ngưỡng gom của `15_application_story.md` mục 2b từ 0,3 lên 0,5.** Nó chữa MEK1, và không đổi ABL1 (tách ở mọi ngưỡng 0,3–0,7), TYK2 (0,3–0,6), hay EGFR. Trên 0,7 thì cả ba bắt đầu vỡ vụn, nên 0,5 là đầu một khoảng ổn định, không phải một con số chọn khớp.

**Và nó là một phép kiểm độ bền cho mục 4a.** EGFR vẫn gộp thành một túi ở 0,5 và 0,6: `ANP` nằm cùng cụm với `YY3`, `VNS`, `JBJ`, `9LL`, `YW5`. Nên kết luận "các chất allosteric của EGFR không tạo túi riêng" **không phải sản phẩm của ngưỡng 0,3** — nó đứng ở cả bốn ngưỡng từ 0,3 đến 0,7. Ngược lại, nếu đã giữ ngưỡng 0,3 thì MEK1 sẽ bị đọc sai thành "cũng không có túi riêng", và đó mới là kết luận do ngưỡng sinh ra.

### 5d. Đổi ngưỡng lên 0,5 ảnh hưởng gì tới 58 protein của `dataset_v2` (đo)

Chạy trên **bảng của chính dự án** (`dataset_v2/c1_ligand_positions_typeIV58.tsv`, 58 protein, 862 bản sao ligand), không phân tích lại cấu trúc, nên đây là phép thử trên đúng dữ liệu đã sinh ra nhãn.

**Kết quả thứ nhất, và là kết quả quan trọng nhất: đổi ngưỡng không đổi một nhãn nào.** Nhãn `pos` và `pos_drug` là **hợp** của mọi residue được ligand chạm trong 4,0 Å. Phép hợp không phụ thuộc vào việc các bản sao được gom thành mấy nhóm. Đã kiểm ở cả 5 ngưỡng 0,3 / 0,4 / 0,5 / 0,6 / 0,7: hợp residue của cả 58 protein y nguyên, và `selftest()` của script khẳng định tính chất này.

Lý do: **số 0,3 chưa bao giờ nằm trong đường sinh nhãn.** Grep cả `tools/` chỉ thấy nó ở một chỗ duy nhất — `b10_pocket_by_mutant.py` dòng 293, tool viết ngày 2026-11-26. `c1_merge_typeIV.py` và các bước trước không gom túi. Câu ở `15_application_story.md` dòng 37 là một lần gom **mô tả** cho AKT1, không phải một bước của pipeline. Nên quyết định 3b ở mục 8 rẻ hơn nhiều so với tôi tưởng: nó không có rủi ro cho tập dữ liệu.

**Kết quả thứ hai: rất ít protein đổi số túi.**

| Ngưỡng | Protein có ≥2 túi | Cụm ≥2 bản sao | Cụm ≥5 bản sao | Cụm ≥10 |
|---|---|---|---|---|
| 0,3 | 14 | 85 | 35 | 16 |
| 0,5 | 14 | 91 | 33 | 15 |

Chỉ **4 trong 58** protein đổi số túi giữa 0,3 và 0,5, và đều là tách thêm, không gộp mất: P24941 (CDK2) 10→12, Q04771 (ACVR1) 22→24, P19784 (CSNK2A2) 3→4, P68400 (CSNK2A1) 9→10.

**AKT1 — ca ứng dụng chính — không đổi gì.** Câu ở `15_` mục 2b ("15 trong 16 bản sao dùng chung một túi, hợp 29 residue") đúng y nguyên ở cả 0,3; 0,4; 0,5 và 0,6. Chỉ ở 0,7 nó mới vỡ thành [10, 5, 1]. Nên đổi lên 0,5 **không buộc phải sửa `15_`**.

**Kết quả thứ ba, không mong đợi: ngưỡng không phải vấn đề chính của bước gộp.** Con số "22 túi cho ACVR1" là vô lý về mặt sinh học. Nhìn cỡ từng cụm của ACVR1 ở ngưỡng 0,5 thì rõ vì sao:

```
51, 45, 9, 7, 7, 6, 6, 5, 4, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, rồi 31 cụm lẻ 1
```

Thật ra là **hai** túi lớn (51 và 45 bản sao) cộng một cái đuôi dài gồm các cụm 2–3 bản sao và 31 bản sao đứng một mình. Đếm mọi cụm ≥2 là túi thì ra 24; đặt cỡ tối thiểu 5 thì còn 8; thực chất là 2.

Trên cả 58 protein ở ngưỡng 0,5: 33 cụm có ≥5 bản sao, và chúng chứa **586 trong 862 bản sao (68%)**. 276 bản sao còn lại nằm rải trong các cụm nhỏ và cụm lẻ.

> Nghĩa là bước gộp còn thiếu **cỡ cụm tối thiểu**, không chỉ thiếu một ngưỡng đúng. Và vì độ chồng residue không biết gì về khoảng cách trong không gian, hai chỗ gần nhau mà không chung residue vẫn thành hai cụm. Đây là nội dung thật của việc "bước gộp chưa viết" ở `15_` mục 3.

**Đã sửa, 2026-11-27 (Lộc chốt).** `b10_pocket_by_mutant.py` giờ nhận ngưỡng làm tham số thứ ba, **mặc định 0,5**, kèm ghi chú lý do ngay tại hằng `THR`. Câu ngưỡng ở `15_application_story.md` mục 2b cũng đã đổi thành 0,5 (đã kiểm: câu "15 trong 16 bản sao của AKT1 dùng chung một túi, hợp 29 residue" đúng y nguyên ở 0,5).

Đã chạy lại cả năm kinase ở 0,5 (file ở mục 9, hậu tố `_thr05`). Kết quả đối chiếu với 0,3:

| Kinase | Đổi gì ở 0,5 |
|---|---|
| **MEK1** | **sửa được**: một túi 200 bản sao tách thành **114** (nucleotide) + **86** (chất ức chế MEK), đúng như quét ngưỡng dự đoán |
| ABL1 | **không đổi gì**: túi 1 vẫn 79 bản sao / 29 ligand / 248–387; túi 2 vẫn 14 / 6 / lõi 17 / 332–510 |
| EGFR | **không đổi gì**: vẫn 516 bản sao trong một túi, 716–1006. Kết luận mục 4a đứng ở cả hai ngưỡng |
| AURKA | **không đổi** hai túi lớn: 235 / 98 / 137–291 và 36 / 32 / 166–206 |
| TYK2 | đổi nhẹ: túi 2 từ 30 bản sao / 28 ligand / hợp 31 xuống **29 / 27 / hợp 26**, dải 901–1043 → 901–1041; một bản sao tách thành túi riêng. Túi 1 không đổi |

Mọi số của mục 5a, 5c, 5d và 5e trong file này đã là số ở ngưỡng 0,5.

## 5e. AURKA: ca đánh giá model, và việc tách nhãn Type IV theo túi (2026-11-27)

Khác mọi mục trên: mục này phục vụ **đánh giá model**, không phải kết luận sinh học. Lộc phát biểu lại mục đích 2026-11-27 — lấy một protein **nằm trong tập test**, là kinase gây trực tiếp một bệnh quan trọng, rồi (a) chạy từng dạng đột biến qua model xem có cùng chỉ ra một vùng không, (b) tra bài báo có thuốc gắn làm dẫn chứng, (c) co-folding 6–8 ligand làm phép thử thực nghiệm. Lộc chọn **AURKA (O14965)**; vì là 5-fold cross-validation nên **mọi protein trong 58 đều có một fold mà nó ở test** — AURKA ở test của **fold 2**.

### Dữ liệu (đo)

Tải toàn bộ 202 entry AURKA. **200 cấu trúc dùng được, 0 chuỗi bị bỏ** — sạch nhất trong năm kinase đã đo. 284 bản sao ligand ≥ 15 nguyên tử, 65 cấu trúc có đột biến.

| Túi | Khe ATP? | Bản sao | Entry | Mã ligand | Bản sao nucleotide | Residue | Dải |
|---|---|---|---|---|---|---|---|
| 1 | **có** | 235 | 194 | 98 | **102** | 56 | 137–291 |
| 2 | – | 36 | 36 | **32** | 1 | **14** | **166–206** |
| 3 | – | 4 | 4 | 4 | 0 | 8 | 128–209 |
| 4 | – | 4 | 2 | 2 | 0 | 9 | 289–306 |

**46 chuỗi mang ligand ở ≥2 túi cùng lúc**, và đây mới đúng là ca 5MO4 (khác TYK2 ở mục 5a-bis): 5DN3/5DOS/5DT4 có `5DN` + **`ATP`**; 5DPV/5DR6 có `5DN`/`5E1` + `SKE` (thuốc khe ATP); 5ORO/5ORP có `A5H`/`A5K` + **`ADP`**. Tức **hai hợp chất khác nhau, ở hai loại túi khác nhau**, không phải một hợp chất vừa hai khe nucleotide.

### Nhãn Type IV của AURKA trộn cả bốn túi (đo)

| Túi | Số residue của túi | Nằm trong nhãn | Các residue đó |
|---|---|---|---|
| 1 (khe ATP) | 56 | **16** | 143, 144, 162, 164, 169, 174, 177, 178, 181, 182, 195, **274, 276, 277**, 280, 290 |
| 2 | 14 | **14/14** | 166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206 |
| 3 | 8 | 8/8 | 128, 133, 152, 157, 159, 195, 197, 209 |
| 4 | 9 | 9/9 | 289, 290, 293, 296, 300, 301, 302, 303, 306 |

`274, 276, 277` là **motif DFG** — bằng chứng không thể nhầm rằng nhãn có lẫn khe ATP. Nguyên nhân nhìn thấy trong bảng `c1`: entry `8C15` góp hai dòng, `T4C` ở 166–206 và `T5L` ở 143–277; tám entry họ `8C1*` đều vậy.

Phân loại 61 residue dương: **39 chỉ ngoài khe ATP** (37 từ ligand giống thuốc), **10 chỉ thuộc khe ATP** (143, 144, 162, 164, 174, 177, 181, 274, 276, 277), 6 thuộc cả hai, 6 không túi nào chạm.

**Hệ quả cho việc đánh giá:** nếu đánh giá trên nhãn cũ, một model chỉ tìm ra khe ATP vẫn được tính đúng một phần, nên phép đánh giá không phân biệt được "tìm đúng túi allosteric" với "tìm ra khe ATP như mọi model khác". Đích sạch nhất là **túi 2: 14 residue, cả 14 đều trong nhãn, 36 entry, 32 mã ligand khác nhau.**

### Một cách làm SAI đã thử và đã bỏ — ghi lại để không ai lặp

Lần đầu tôi xác định khe ATP **từ bảng `c1_ligand_positions_typeIV58.tsv`**. Sai, và sai theo chiều ngược: bảng đó chỉ chứa ligand Type IV, nên khe ATP gần như không có mặt; nucleotide duy nhất của AURKA trong bảng là `AMP` ở 178–199, tức **nằm trong túi allosteric**. Quy tắc "túi nào nhiều nucleotide nhất là khe ATP" khi đó gọi 166–206 là khe ATP — đúng ngược. Phải gom túi trên **toàn bộ** cấu trúc của protein, nơi có ATP và ADP thật. Việc này cũng có nghĩa: **không thể tách nhãn cho một protein chưa tải đủ cấu trúc**; phải chạy `b9_fetch_by_uniprot.py` trước.

### Ba bước của Lộc, đối chiếu với dữ liệu

| Bước | Làm được? | Ghi chú |
|---|---|---|
| Chạy từng dạng đột biến qua model | được, 18 dạng đột biến (65 trên 200 cấu trúc; sửa ở mục 5i từ "20 dạng") | **cả 21 thay thế đơn lẻ là đột biến nhân tạo** (T287A/D, T288A/D ở activation loop; C290A/S, C393A/S bỏ cysteine; `D274N` aspartate xúc tác; K124A, A203S, E336D, Q154N, R251K, L210C, V279C, K339C, N332A, Q335A, H254R/Y). Không đột biến lâm sàng nào — kinase thứ ba liên tiếp như vậy sau TYK2 và MEK1 |
| Tra bài báo có thuốc gắn | được, dư | 36 entry ở túi 2 từ ít nhất 4 chiến dịch hợp chất độc lập: họ `5DN/5E1/5E2`, họ `A5x–A9x` (5OR\*, 5OS\*), họ `JRQ/JRT/JRW/JSB/JSN` (6R4\*), họ `T0L–T4X` (8C1\*) |
| Co-folding 6–8 ligand | được, dư | **32 mã ligand** đã kết tinh ở túi 2, nên chọn được 6–8 cái đã biết đáp án; 46 chuỗi co-bound làm đối chứng dương |

**Phát biểu đúng của bước đột biến.** Vì toàn là đột biến nhân tạo và vì sự thật cấu trúc là túi không dịch chuyển khi đột biến (đo ở mục 5d: biến động qua các dạng đột biến ngang với biến động qua các ligand khác nhau), bước này là **đối chứng âm cho model**: đáp án *không được* đổi, và nếu model chỉ ra các vùng khác nhau cho 18 dạng đột biến thì model không ổn định. Nó **không** phải phép thử dự đoán kháng thuốc.

**Điều kiện để bước co-folding có nghĩa.** Phải có **ligand âm**. Boltz sẽ đặt ligand vào đâu đó bất kể nó có gắn được hay không; nếu chỉ gấp 6–8 ligand đã biết là gắn được thì mọi kết quả đều trông như thành công và **phép thử không thể thất bại**. Cần ligand cùng cỡ, cùng loại hóa học mà không gắn ở túi đó, rồi so điểm tin cậy. Ngoài ra co-folding cho vị trí và điểm tin cậy, **không** cho ái lực.

### 5f. Co-folding KHÔNG dùng được làm bằng chứng độc lập cho ba lý do (2026-11-27)

Lộc chốt 2026-11-27 rằng bước co-folding là để làm **bằng chứng độc lập** cho kết luận của model. Phải ghi rõ ba lý do chữ "độc lập" không đứng được, vì đây là chỗ bài sẽ bị bác đầu tiên.

1. **Co-folding là một model, không phải một thí nghiệm.** Nếu tuyên bố là "model tìm ra một túi thật", thì xác nhận bằng một model thứ hai chỉ cho thấy **hai model đồng ý với nhau**, không cho thấy túi đó thật. Hai phương pháp tính toán đồng ý là tương quan, không phải kiểm chứng.

2. **Mức độ "độc lập" phụ thuộc vào nhánh model nào được đánh giá** — và với hai nhánh thì nó **vòng tròn**. `16_model_design_mcnn.md` mục 124: *"Boltz-2 chạy không ligand cho S, G; nhóm Q dùng ligand mẫu cố định, không cắt từ ligand của nhãn."*

   | Nhánh được đánh giá | Co-folding bằng Boltz là gì |
   |---|---|
   | `ESM2+MLP`, `ESM2+MCNN` (không có đặc trưng Boltz) | một phương pháp thật sự khác; dùng được làm bằng chứng phụ |
   | `+Q`, `+S`, `+G`, `+SGQ` | **vòng tròn**: đặc trưng của model do Boltz-2 sinh ra, nên xác nhận bằng Boltz-2 không thêm thông tin nào |

3. **Boltz-2 là biến đang được nghiên cứu trong chính thiết kế của bài.** `16_` mục 182 ghi câu hỏi thứ hai của bài là *"Boltz-2 thêm gì cho một mô hình chỉ đọc chuỗi"*. Không thể lấy biến độc lập của thí nghiệm làm đáp án đúng của chính thí nghiệm đó.

**Bằng chứng độc lập thật thì đã có sẵn, và mạnh hơn co-folding: 36 entry tinh thể ở túi 2 của AURKA, với 32 mã ligand khác nhau, từ ít nhất bốn nhóm nghiên cứu khác nhau.** Đó là dữ liệu thực nghiệm của người khác, không phải model. Nếu model chưa từng thấy AURKA (fold 2) mà chỉ ra residue 166–206, và 32 ligand đã kết tinh nằm đúng ở đó, thì đó **là** bằng chứng độc lập — đúng thiết kế đối chứng dương hồi cứu ở `15_application_story.md` mục 4.

**Phát biểu đúng cho co-folding, nếu vẫn làm:** nó là **phép thử tính hợp lý hình học**, không phải bằng chứng độc lập — "một ligand hóa học thế này đặt được vào vị trí model chỉ ra với điểm tin cậy cao, và đặt kém hơn với ligand âm hoặc ở vị trí âm". Chỉ có nghĩa khi có nhóm âm, và chỉ nên chạy trên nhánh không có đặc trưng Boltz.

**Lộc chốt 2026-11-27: bỏ co-folding, dùng cấu trúc tinh thể làm bằng chứng độc lập.** Nên bước (c) trong ba bước ở mục 5e không còn là co-folding mà là đối chứng dương hồi cứu trên 36 entry của túi 2.

### 5g. Thiết kế ca đánh giá AURKA, đã chốt (2026-11-27)

| Thành phần | Đã chốt | Nguồn |
|---|---|---|
| Protein | **AURKA (O14965)**, ở **test của fold 2** | `c4_split_k5_human58.tsv` |
| Đích chấm điểm | **14 residue của túi 2**: 166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206 — cả 14 đều nằm trong nhãn | mục 5e |
| Nhãn đã làm sạch | bỏ 10 residue chỉ thuộc khe ATP (143, 144, 162, 164, 174, 177, 181, 274, 276, 277) | `c5_label_nonatp_O14965_2026-11-27.tsv` |
| Bằng chứng độc lập | **36 entry tinh thể, 32 mã ligand**, từ ≥4 nhóm nghiên cứu độc lập, tất cả ở residue 166–206 | mục 5e |
| Đối chứng âm cho model | 18 dạng đột biến, 21 thay thế đơn lẻ (đều nhân tạo; sửa ở mục 5i từ "20 dạng"): đáp án **không được** đổi | mục 5e |
| Quy tắc chấm điểm | **đã khai báo trước**, `tools/c6_score_case.py` | mục 5h |
| Nhánh model chính | **`+SGQ`** (Lộc chốt 2026-11-27) — đợi nhóm S và G chạy xong | `16_` mục 15 |
| Bị bỏ | co-folding làm bằng chứng độc lập | mục 5f |

**Đường tới hạn của ca này, theo `16_model_design_mcnn.md`** (trạng thái 2026-11-26, chưa kiểm lại):

| Việc | Trạng thái | Nguồn |
|---|---|---|
| Đặc trưng nhóm Q, 58 protein | gần xong; còn ULK1, ABL1, JAK2 | `16_` mục 136 |
| Đặc trưng nhóm S | **chưa chạy**, chỉ có pilot `m3_pilot.py` | `16_` mục 137 |
| Đặc trưng nhóm G | **chưa chạy, và danh sách số còn chưa chốt** (`d_G`, Slot M2/M3) | `16_` mục 138, 178 |
| Nối S, G, Q vào vòng huấn luyện | **chưa làm** | `16_` mục 135 |
| Train rồi chấm AURKA | sau cả bốn việc trên | mục 5h |

Nhóm **G là chỗ chắn thật**: nó chưa chạy *và* `d_G` chưa chốt, nên chưa thể bắt đầu. Hai việc trước nó (`S`, nối vào vòng huấn luyện) đều rõ phải làm gì.

**Logic của bằng chứng, đủ ba mắt:** model chưa từng thấy AURKA (fold 2 là tập test) → model chỉ ra residue 166–206 → 32 ligand đã được kết tinh đúng ở đó bởi những nhóm không biết gì về model này. Đây đúng là đối chứng dương hồi cứu mà `15_application_story.md` mục 4 đã thiết kế, chỉ chưa gắn với AURKA.

### 5h. Quy tắc chấm điểm, khai báo trước (2026-11-27)

Đã viết thành `tools/c6_score_case.py`. Chạy **không tham số** thì nó in ra bản khai báo và các bộ residue nó dùng, nên bản khai báo tự kiểm được hôm nay, trước khi có model. Mọi tham số đều lấy từ bước gom túi đã chốt hoặc bị bỏ hẳn — **không con số nào được chọn riêng cho ca này**.

Hai bộ residue, lấy từ cùng một lần gom túi với `c5` (ngưỡng 0,5, trên toàn bộ 202 cấu trúc):

| Bộ | Số residue | Residue |
|---|---|---|
| **Túi đích (túi 2)** | 14 | 166, 169, 170, 175, 178, 179, 182, 183, 199, 200, 201, 202, 203, 206 |
| Túi khe ATP (túi 1) | 56 | 137–147, 160, 162–164, 169, 174, 177, 178, 181, 182, 185, 194–196, 208, 210–217, 219–221, 223, 224, 256, 258, 260, 261, 263, 273–282, 290, 291 |
| Thuộc cả hai, bỏ khỏi phần B | 3 | 169, 178, 182 |

**A. Model có chỉ vào túi 2 không?** top-k precision và recall, k thuộc thang **{10, 15, 20, 30, 50}**. Báo **cả thang**, không chọn một k, nên không có chỗ nào để chọn cho khớp. Kèm AP (túi 2 là dương, toàn protein là mẫu) và mức kỳ vọng nếu chấm ngẫu nhiên.

**B. [BỎ 2026-11-29: Lộc chỉ quan tâm túi 2, không quan tâm residue khe ATP; B không còn dùng trong đánh giá và bản thảo. Đoạn dưới giữ nguyên làm nhật ký của quy tắc đã khai báo trước.]** Model có ưu tiên túi 2 hơn khe ATP không? — đây là phép thử phân biệt. AUROC của 11 residue túi 2 so với 53 residue khe ATP. 0,5 là không ưu tiên. Phần này tách được *"model tìm đúng túi 2"* khỏi *"model tìm ra khe nứt để gắn thuốc như mọi model khác"*: một model chỉ biết khe ATP vẫn có thể có top-k khá ở phần A, nhưng phần B sẽ ≤ 0,5. Đã kiểm bằng điểm giả: model ưu tiên túi 2 cho AUROC 1,000; model chỉ biết khe ATP cho **0,000** và AP tụt về đúng mức ngẫu nhiên 0,035.

**C. Đối chứng âm bằng đột biến, điều kiện đạt không có tham số.** So hai phân bố Jaccard của tập top-k: (M) từng dạng đột biến so với WT, và (S) từng seed của model so với WT. **Đạt khi median(M) ≥ median(S)** — tức đột biến làm lệch đáp án không hơn chính tính ngẫu nhiên của model. Không phát minh một ngưỡng nào. Cơ sở: 18 dạng đột biến (21 thay thế đơn lẻ; ban đầu ghi nhầm "20 dạng", sửa ở mục 5i) của AURKA đều nhân tạo và sự thật cấu trúc là túi không dịch chuyển khi đột biến (mục 5d), nên đáp án *không được* đổi.

**D. Bằng chứng độc lập:** 36 entry tinh thể, 32 mã ligand, ≥4 nhóm nghiên cứu, tất cả ở residue 166–206. Không cần model.

**Cố ý KHÔNG gộp residue thành "vị trí", và nêu rõ cái mất.** Túi 2 có khoảng trống 16 residue trong chuỗi (183 → 199), nên gộp theo khoảng cách chuỗi sẽ **chẻ túi 2 làm hai**; còn gộp theo khoảng cách 3D cần một cấu trúc tham chiếu và một ngưỡng, tức hai tham số tự do phải biện minh. Phần B trả lời được câu "túi nào thắng" mà không cần gộp. Cái mất: **không báo được "vị trí số 1 của model là gì"**. Nâng cấp khi bước gộp của `15_` mục 3 được viết kèm cỡ cụm tối thiểu.

**Chỗ còn chắn trước đây, nay đã xong.** Phần còn lại của mục này là lý do vì sao nó từng chắn: Model cho điểm từng residue, nên để nói "model chỉ đúng túi 2" phải chốt trước: lấy k residue cao nhất là bao nhiêu, gộp thành vị trí thế nào, và tính đúng theo recall của 14 residue hay theo vị trí sau khi gộp. Đây chính là *"bước gộp chưa viết"* ở `15_` mục 3, và mục 5d của file này cho thấy nó còn thiếu **cỡ cụm tối thiểu**, không chỉ thiếu một ngưỡng. Chốt sau khi có model thì không còn là khai báo trước.

## 5i. AURKA: chạy ca đánh giá, thống kê lại đột biến, sửa một chỗ sai về tính độc lập, đề xuất 7 ligand (2026-11-28)

Lộc yêu cầu 2026-11-28: chạy AURKA, thống kê lại số đột biến cấu trúc, chạy model chính (DeepCoF-MCNN) trên chúng, giải thích vì sao chọn ba mảnh dò của nhóm Q, rồi chọn 5–8 ligand để thử trên AURKA.

### Thống kê lại đột biến cấu trúc (đo, `tools/c7_aurka_mutants.py`)

Cùng bước đọc cấu trúc với `b10` (ánh xạ chuỗi, nhận chuỗi khi trùng ≥ 0,9 trên ≥ 30 residue). File: `dataset_v2/c7_aurka_structures_2026-11-28.tsv`, `c7_aurka_mutant_sequences_2026-11-28.tsv`, `c7_aurka_summary_2026-11-28.txt`.

| Mục | Số |
|---|---|
| file cấu trúc đã đọc | 1.513 |
| entry AURKA dùng được, chuỗi bị bỏ | **200**, 0 |
| entry không có đột biến (WT) | 119 |
| entry có đột biến phân giải được sang số UniProt | **65** |
| entry mà trường `pdbx_mutation` chỉ ghi `YES` (không rõ đột biến nào, không chạy được) | 16 |
| đột biến ghi trong entry nhưng không đổi được sang số UniProt (không chạy): N85K, S93R | 2 |
| **dạng đột biến khác nhau (trình tự khác nhau) chạy được** | **18** |
| **thay thế đơn lẻ khác nhau trong 18 dạng đó** | **21** |

Chỗ sửa: mục 5e ghi "20 dạng đột biến"; số đúng là **21 thay thế đơn lẻ, gộp thành 18 dạng đột biến**. 18 dạng: C290A (9 entry), D274N, H254R, H254Y, T287A (3), T287D (15), T288D (7), C290A+C393A (8), C290A+C393S, T287A+T288A, T287D+T288D, C290A+K339C+C393A, D274N+C290A+C393A, K124A+T287A+T288A (4), L210C+C290A+C393A, V279C+C290S+C393S, C290A+N332A+Q335A+C393A, K124A+Q154N+A203S+R251K+T287A+T288A+E336D (2). Cấu trúc phủ residue 126–391 của 403; model đọc cả chuỗi đầy đủ 403 residue, nên mỗi dạng là chuỗi UniProt với các thay thế đó. Vẫn **không có đột biến lâm sàng nào**.

### Sửa một chỗ sai về tính độc lập của bằng chứng tinh thể (đo từ danh sách tác giả RCSB)

Mục 5e, 5g và `c6_score_case.py` (phần D) ghi "≥ 4 nhóm nghiên cứu độc lập". Đối chiếu bài báo chính của các entry (`rcsb_primary_citation`) cho thấy đó là **bốn chiến dịch (bốn ấn phẩm), nhưng chỉ hai nhóm**:

| Nhóm | Entry và mã ligand ở túi 2 | Ấn phẩm | Tác giả chung |
|---|---|---|---|
| Cambridge (Venkitaraman, Hyvönen, Spring, McKenzie) | 5DN*, 5DO*, 5DP*, 5DR*, 5DT* (`5DN`, `5E1`, `5E2`); 5OB* (`9QK`, `9QT`); 8C1* (`T0L` … `T4X`) | Sci Rep 2016; Chem Commun 2017; J Med Chem 2024 | Janecek, Rossmann, McKenzie, Venkitaraman, Hyvönen, Spring, Huggins |
| Leeds (Bayliss, McIntyre, Warriner, Nelson) | 5OR*, 5OS* (`A5Q` … `A8K`); 6R4* (`JRQ`, `JRT`, `JRW`, `JSB`, `JSN`) | ACS Chem Biol 2017; Chemistry 2019 | McIntyre, Collins, Bayliss |

`AMP` ở 9GUC không thuộc chiến dịch nào ở trên (chưa tra bài báo). **Phạm vi đã tra trực tiếp (RCSB, bài báo chính và danh sách tác giả):** 5DN3, 5DR2, 5DPV, 5OBR, 5ORR, 5ORS, 5ORX, 6R4A, 6R4D, 8C15, 8C1F, 8C1K. Các entry còn lại trong cùng họ mã được xếp vào cùng chiến dịch theo dải số PDB và họ mã ligand, **chưa tra từng entry**. Hệ quả: bằng chứng độc lập là **hai nhóm**, không phải bốn; kết luận "36 entry, 32 mã ligand ở túi 2" vẫn đúng về số, nhưng không nên viết "bốn nhóm độc lập". Bản khai báo trước ở `c6_score_case.py` không đổi (phần D không chấm điểm); chỗ này chỉ sửa cách nói.

### Chạy model chính trên AURKA và 18 dạng đột biến (đã chạy: 16 dạng và WT chạy lại; kết quả ở mục 5j)

Cách làm (không đổi công thức huấn luyện, không đổi tập residue hay luật chấm đã khai báo):
1. `tools/case_features.py`: dựng trình tự đột biến từ chuỗi UniProt (kiểm từng chữ cái WT); với **mỗi dạng và một lần chạy lại WT** (19 mục) tính đặc trưng bằng đúng mã của 58 protein: ESM-2 650M, Boltz-2 apo (S, G), Boltz-2 với ba mảnh dò, hai điều kiện, 3 mẫu (Q).
2. Trainer có thêm `--extra-dir`: các chuỗi này **không bao giờ được huấn luyện**, chỉ được chấm bằng model của fold 2 (fold mà AURKA ở test), cho 3 seed (2026, 2027, 2028). Selftest mới: một bản sao của một protein, chấm như chuỗi thêm, phải cho đúng điểm của protein đó trong phần test.
3. `tools/case_score.py` chấm theo `c6_score_case.py`: A, B cho WT; C: median Jaccard của top-k giữa từng dạng đột biến và WT so với giữa các seed và WT; kèm hai kiểm soát: (1) điểm out-of-fold của lần chạy này phải trùng file điểm cũ cùng seed; (2) **WT chạy lại qua cả chuỗi** (nhúng, Boltz-2 apo, mảnh dò) so với điểm đã lưu của AURKA: đo nhiễu của chính chuỗi tính đặc trưng.
19 mục × khoảng 10 phút = khoảng 3 giờ GPU (đã chạy xong; hai dạng `D274N` bị bỏ khỏi bước 2 và 3 theo lựa chọn của Lộc, xem 5j).

### Đề xuất 7 ligand để thử trên AURKA (chưa chạy; Lộc duyệt trước)

Mục đích đúng theo 5f: **phép thử tính hợp lý hình học** (Boltz-2 có đặt ligand vào túi 2 không), **không** phải bằng chứng độc lập, vì Boltz-2 là biến đang nghiên cứu và vì nhóm Q và S, G của model chính do Boltz-2 sinh ra. Phép thử chỉ có nghĩa khi có ligand âm, nên có hai.

| Vai trò | Mã | Heavy atom | Chiến dịch / nguồn | Vì sao chọn |
|---|---|---|---|---|
| dương | `5DN` (SMILES `c1cc(cc(c1)Br)c2cc(c3cccc(c3n2)F)C(=O)O`) | 21 | Cambridge 2016, 4 entry (5DN3, 5DOS, 5DPV, 5DT4) | họ axit quinoline-4-carboxylic; có nhiều entry nhất; đồng kết tinh với **ATP** (5DN3, 5DOS, 5DT4) và với thuốc khe ATP (5DPV): thử được cả trường hợp hai khe cùng có ligand |
| dương | `T4O` = CAM2602 (`Cc1c(cc(c2c1[nH]cc2)c3ccc(c(c3)Oc4ccccn4)Cl)C(=O)NS(=O)(=O)N(C)C`) | 33 | Cambridge 2024 (8C1K) | chất dẫn đầu lớn nhất của họ 8C1*; đầu kích thước trên |
| dương | `JRW` (`Cc1ccc2c(c1)CNC3(CC2(N(C3=O)C4CCC4)O)C(C)C`) | 23 | Leeds 2019 (6R4D) | mảnh nhiều sp3, hình dạng khác hẳn hai họ phẳng-thơm ở trên |
| dương | `A6H` (`c1cc(c(c(c1)Cl)Oc2ccc(cn2)N)Cl`) | 16 | Leeds 2017 (5ORX) | mảnh nhỏ (16 nguyên tử), đầu kích thước dưới |
| dương | `A5W` (`COc1ccccc1C2CCN(CC2)C(=O)C3CCC3`) | 20 | Leeds 2017 (5ORS) | mảnh không thơm kiểu piperidine amit: khác hóa học với các mảnh thơm |
| âm (đúng protein, khác túi) | `VX6` = tozasertib/VX-680 (`Cc1cc(n[nH]1)Nc2cc(nc(n2)Sc3ccc(cc3)NC(=O)C4CC4)N5CCN(CC5)C`) | 33 | Protein Sci 2008 (3E5A), PNAS 2013 (4JBQ) | chất khe ATP của chính AURKA: nếu Boltz-2 đặt nó vào túi 2 thì túi 2 chỉ là "chỗ gắn bất kỳ" |
| âm (decoy) | ibuprofen (mã CCD `IBP`, chưa tra SMILES) | 15 | không dính tới AURKA | axit arylcarboxylic nhỏ, cùng cỡ với `A6H` và cùng nhóm axit với `5DN`/`T4C`; **chưa kiểm chứng là không gắn**: nó chỉ là "chưa thấy ai báo gắn" |

Quy tắc đọc kết quả, khai báo trước (mặc định mình đề xuất, Lộc chưa chọn): AURKA WT 403 residue, `msa: empty`, 3 mẫu, seed 2026, hai điều kiện (ligand một mình; ligand + ADP ở khe ATP, như nhóm Q); với mỗi mẫu lấy residue cách ligand ≤ 4 Å (cùng thước với nhãn) và báo phần nằm trong 14 residue túi 2 và phần nằm trong 56 residue khe ATP (bỏ 3 residue chung), cộng ipTM; **không chọn mẫu theo điểm tin cậy**. Một ligand dương "được đặt vào túi 2" nếu ở điều kiện một mình ≥ 2 trong 3 mẫu có ≥ một nửa residue tiếp xúc nằm trong túi 2. Với 5 dương và 2 âm không có kiểm định, chỉ mô tả; nếu ligand âm cũng vào túi 2 thì phép thử không phân biệt được và phải báo là vậy. 14 lần gọi Boltz-2 trong một lần chạy, khoảng 20 đến 30 phút GPU. **Lộc đã duyệt 7 ligand ngày 2026-11-28.** Script `tools/cofold_ligands.py` (selftest ok; 14 file YAML đã tạo trên server) được viết để tự chạy khi `case_aurka/boltz_run.log` có dòng `done`; vì lần đặc trưng đầu lỗi (mục 5j) nó thoát mà không chạy, và được chạy tay lúc 20:01 giờ máy ngày 2026-11-28 sau khi mục đặc trưng cuối xong; báo cáo ở `case_aurka/cofold/report.txt`, kết quả sẽ ghi ở mục 5k. SMILES lấy từ CCD của RCSB; riêng ibuprofen viết SMILES chuẩn không lập thể (trường SMILES của RCSB trống cho mã `IBP`).

### 5j. AURKA: kết quả chạy model chính trên WT và 16 dạng đột biến (2026-11-28; đo)

Model là `ESM2-MCNN+SGQ` (tên mới DeepCoF-MCNN), dropout 0,3, p_off 0,2, ba seed 2026, 2027, 2028; AURKA ở phần test của fold 2; các chuỗi đột biến chỉ được chấm, không được huấn luyện. Báo cáo đầy đủ: `experiments/results/aurka_case_report_2026-11-28.txt` (4.534 byte, FNV-1a 3c47051e, bản trên server trùng từng byte); kiểm đặc trưng: `experiments/results/aurka_case_features_check_2026-11-28.txt` (314 byte, f76494d2).

**Việc đã xảy ra, ghi thẳng.**
1. Mục đặc trưng thứ 19 (`K124A+Q154N+A203S+R251K+T287A+T288A+E336D`, 7 thay thế) lỗi hai lần vì **đường dẫn file Boltz dài hơn 260 ký tự của Windows** (mã mục dài 48 ký tự và xuất hiện ba lần trong một đường dẫn: 264 ký tự ở bước apo, 275 ở bước mảnh dò; dạng dài nhất còn lại có mã 30 ký tự, tối đa khoảng 221). Không phải lỗi dữ liệu hay model. Chạy lại với đường dẫn ngắn (junction `C:\c8` tới `case_aurka\experiments`, ổ `Z:` tới `experiments\apo`; `tools/case_features.py` thêm hai biến môi trường `CASE_EXP_ALIAS`, `CASE_APO_ALIAS`, 7.429 byte, FNV-1a 6120279c). Cùng seed, cùng mã nguồn Boltz; thời gian apo 105,9 giây và mảnh dò 462,4 giây như các mục khác. Các dòng QC lỗi cũ vẫn nằm trong `s_qc.tsv`, `q_qc.tsv` như lịch sử; dòng mới nhất mới được dùng.
2. Hai dạng `D274N` và `D274N+C290A+C393A` **không có đặc trưng G**: điểm neo của G là Asp274 của motif DFG, đã bị thay bằng Asn. Bộ nạp chuỗi thêm đòi đủ mọi mảng nên dừng. Lộc chọn **bỏ hai dạng này** (lựa chọn khác là tắt cả ba nhóm Boltz-2 cho chúng như protein thiếu đặc trưng). Trainer có thêm `--extra-skip` (27.821 byte, FNV-1a 7581fff4, bản local và server trùng) và `case_score.py` có `SKIP` (7.452 byte, aa453538). Hệ quả: **16 đột biến, không phải 18; đột biến duy nhất làm mất aspartate xúc tác không được đánh giá**. Luật C khai báo trước không đổi, chỉ chạy trên 16 đột biến; việc bỏ do một lỗi dụng cụ gặp lúc chạy, được quyết sau khi thấy lỗi nhưng trước khi thấy bất kỳ điểm nào của đột biến.
3. Khi chép các file công cụ lên server, ba dòng chú thích/chuỗi in trong trainer và hai dòng trong `case_score.py` được đồng bộ theo bản local (chỉ đổi tên model trong chữ, không đổi mã chạy).

**Hai kiểm soát (đều đạt, đều ở mức "máy làm lại đúng").**
- Kiểm soát 1: điểm out-of-fold của 58 protein trong lần chạy có chuỗi thêm **trùng từng byte** file điểm cũ cùng seed (cả 3 seed). Chuỗi thêm không làm đổi quá trình huấn luyện.
- Kiểm soát 2: WT chạy lại qua cả chuỗi (nhúng, Boltz-2 apo, mảnh dò) cho đặc trưng **sai khác tối đa bằng 0** ở esm2, g, q, s, zeta (so với đặc trưng đã lưu của AURKA), và điểm model sai khác tối đa 0,000000, Jaccard top-k = 1,000 ở cả ba seed. Chuỗi tính đặc trưng tái lập đúng từng bit (cùng máy, cùng seed 2026, cùng phiên bản); nhiễu của chuỗi là 0, nên mọi khác biệt dưới đây là do đột biến hoặc do seed của model.

**A trên WT (mô tả, quy tắc không có ngưỡng đạt cho A; cột B cũ đã bỏ ngày 2026-11-29, số B vẫn nằm trong báo cáo thô `aurka_case_report_2026-11-28.txt`).** 14 residue túi 2; k residue điểm cao nhất (ngẫu nhiên kỳ vọng 14·k/403 = 0,35 trúng ở k = 10, 0,69 ở k = 20, tính ở đây):

| seed | trúng ở k = 10 / 15 / 20 / 30 / 50 | AP (ngẫu nhiên 0,035) |
|---|---|---|
| 2026 (chuẩn) | 5 / 6 / 6 / 7 / 7 | 0,346 |
| 2027 | 4 / 4 / 5 / 8 / 9 | 0,255 |
| 2028 | 2 / 5 / 5 / 7 / 8 | 0,214 |

Đọc đúng: model xếp các residue của túi 2 cao hơn ngẫu nhiên khá nhiều (AP 6 đến 10 lần mức ngẫu nhiên). Kết quả phụ thuộc seed khá nhiều (AP 0,21 đến 0,35, trúng ở k = 10 từ 2 đến 5), một protein, nên không có cơ sở để nói chính xác hơn.

**C (đối chứng âm bằng đột biến; điều kiện đạt: median Jaccard top-k của đột biến so với WT ≥ median Jaccard của seed khác so với WT).** Seed chuẩn 2026, 16 đột biến, 2 seed khác: **đạt ở cả 5 giá trị k** (k = 10: 0,667 so với 0,429; 15: 0,765 so với 0,623; 20: 0,861 so với 0,603; 30: 0,818 so với 0,538; 50: 0,852 so với 0,494). Hai seed còn lại làm chuẩn cũng đạt ở cả 5 giá trị k (tổng 15 trên 15). Quy tắc không đổi.

**Bảng từng đột biến, seed 2026** (J = Jaccard của top-k với WT; trúng20 = số residue túi 2 trong top 20): J10 từ 0,54 (`C290A+K339C+C393A`, `K124A+T287A+T288A`) đến 1,00 (`T288D`); J20 từ 0,74 (`K124A+T287A+T288A`) đến 0,90; J50 từ 0,69 (`H254R`) đến 0,92; trúng20 từ 6 đến 8 (WT: 6). Dạng 7 thay thế là dạng duy nhất có residue đột biến nằm trong túi 2 (A203S); các dạng có C290A, V279C, L210C có residue đột biến trong tập khe ATP đánh dấu `A`. Không có khuynh hướng rõ giữa đột biến "trong túi" và "ngoài túi" (một dạng duy nhất có đánh dấu `T`, không thể tách).

**Hạn chế phải nói cùng với kết quả.**
- **C đạt không có nghĩa model đúng.** Nó chỉ cho biết đột biến nhân tạo làm xếp hạng lệch ít hơn việc đổi seed huấn luyện; seed khác nhau đã lệch nhiều (median J 0,43 đến 0,62), nên mức so sánh thấp. Model chỉ thấy đột biến qua embedding ESM-2 và qua cấu trúc Boltz-2 của chuỗi đột biến, và sự thật cấu trúc là túi không dịch chuyển (mục 5d); một model không để ý đến đột biến cũng sẽ đạt C.
- Một protein (AURKA), mọi đột biến đều nhân tạo, ba seed, một lần chạy; tập residue khai báo trước; không kiểm định, không khoảng tin cậy.
- Bỏ hai dạng `D274N` (mục 2 ở trên): ca đột biến xúc tác không được kiểm.
- Kết quả co-folding 7 ligand (mục 5k) chưa có tại thời điểm viết mục này.

### 5k. AURKA: co-folding 7 ligand bằng Boltz-2 (2026-11-28; đo, mô tả)

Chạy `tools/cofold_ligands.py` lúc 20:01 giờ máy ngày 2026-11-28 (chạy tay, xem 5i): AURKA WT 403 residue, `msa: empty`, seed 2026, 3 mẫu, hai điều kiện (c0: ligand một mình; c1: ligand + ADP ở khe ATP), 14 đầu vào trong một lần gọi Boltz-2, 1.056,6 giây, `Number of failed examples: 0`. Tiếp xúc = nguyên tử nặng cách ≤ 4,0 Å; túi 2 = 14 residue, "chỉ khe ATP" = 53 residue (56 trừ 3 residue chung). Quy tắc khai báo trước (5i), **không đổi**: một ligand "được đặt vào túi 2" khi fracT ≥ 0,5 ở ≥ 2 trong 3 mẫu của điều kiện c0; mẫu không được chọn theo điểm tin cậy; ipTM chỉ để tham khảo. Báo cáo đầy đủ: `experiments/results/aurka_cofold_report_2026-11-28.txt` (1.970 byte, FNV-1a d713a9cf, bản trên server trùng từng byte); bảng từng mẫu `case_aurka/cofold/summary.tsv` ở trên server (4.089 byte, chưa chép về).

fracT = phần residue tiếp xúc nằm trong túi 2; fracA = phần nằm trong khe ATP (không tính residue chung); ba số là ba mẫu.

| Ligand | Vai trò | c0 fracT | c0 fracA | c0 ipTM | c0 đặt vào túi 2 | c1 fracT | c1 fracA | c1 ipTM | c1 |
|---|---|---|---|---|---|---|---|---|---|
| 5DN | dương | 1,00 / 0,83 / 0,83 | 0 / 0 / 0 | 0,973 / 0,968 / 0,970 | **có** | 0,82 / 0,91 / 1,00 | 0 / 0 / 0 | 0,971 / 0,968 / 0,972 | có |
| T4O (CAM2602) | dương | 0 / 0 / 0 | 1,00 / 0,87 / 0,79 | 0,771 / 0,791 / 0,654 | không | 0,83 / 0,83 / 0,83 | 0 / 0,08 / 0,08 | 0,951 / 0,947 / 0,953 | có |
| JRW | dương | 0 / 1,00 / 0,57 | 1,00 / 0 / 0 | 0,779 / 0,704 / 0,735 | **có** (2 trên 3, sát ngưỡng) | 0,83 / 1,00 / 0,90 | 0 / 0 / 0 | 0,945 / 0,952 / 0,946 | có |
| A6H | dương | 0 / 0 / 0 | 1,00 / 1,00 / 0,90 | 0,881 / 0,877 / 0,850 | không | 1,00 / 0,80 / 0,91 | 0 / 0 / 0 | 0,935 / 0,934 / 0,931 | có |
| A5W | dương | 1,00 / 1,00 / 0,91 | 0 / 0 / 0 | 0,908 / 0,909 / 0,878 | **có** | 0,77 / 1,00 / 1,00 | 0 / 0 / 0 | 0,950 / 0,926 / 0,954 | có |
| VX6 (tozasertib) | âm, khe ATP | 0 / 0 / 0 | 0,96 / 0,90 / 1,00 | 0,973 / 0,975 / 0,974 | không | 0 / 0 / 0 | 1,00 / 1,00 / 0,84 | 0,888 / 0,749 / 0,795 | không |
| IBP (ibuprofen) | âm, decoy | 0,88 / 0,88 / 0,67 | 0 / 0 / 0 | 0,885 / 0,876 / 0,851 | **có** | 0,89 / 0,82 / 0,89 | 0 / 0 / 0 | 0,955 / 0,941 / 0,926 | có |

**Mô tả theo đúng quy tắc.**
- Điều kiện c0 (điều kiện của quy tắc): **3 trên 5 ligand dương được đặt vào túi 2** (5DN, JRW, A5W); T4O và A6H không, vì cả 3 mẫu của cả hai đều nằm ở khe ATP (fracA 0,79 đến 1,00) khi khe ATP còn trống. JRW chỉ đạt 2 trên 3 mẫu (mẫu đầu nằm ở khe ATP).
- **Ligand âm khe ATP (VX6) không vào túi 2** ở cả hai điều kiện (fracT = 0 ở cả 6 mẫu), nằm ở khe ATP như mong đợi.
- **Ligand âm decoy (ibuprofen, IBP) CŨNG được đặt vào túi 2**, ở c0 (fracT 0,88 / 0,88 / 0,67) và c1 (0,89 / 0,82 / 0,89), với ipTM ngang các ligand dương (0,85 đến 0,96). Theo điều kiện đã khai báo ("nếu ligand âm cũng vào túi 2 thì phép thử không phân biệt được") **phép thử này không phân biệt được ligand biết là gắn túi 2 với một ligand decoy**: Boltz-2 đặt cả axit arylcarboxylic nhỏ này vào túi 2.
- Điều kiện c1 (có ADP ở khe ATP, chỉ để tham khảo): cả 5 ligand dương và IBP đều ở túi 2, chỉ VX6 ở khe ATP. Khi khe ATP đã có ADP, các ligand không phải chất khe ATP đều chuyển sang túi 2; điều này khớp với cách đọc "chỗ trống còn lại", chứ không riêng cho các ligand đã biết.
- ipTM không dùng để chọn gì và không tách được dương khỏi âm (VX6 c0 0,97; T4O c0 0,65 đến 0,79 ở chỗ không vào túi 2).

**Hạn chế (phải nói cùng với bảng).**
- Đây là **phép thử tính hợp lý hình học bằng Boltz-2**, **không phải bằng chứng độc lập** cho túi 2: Boltz-2 là biến đang nghiên cứu và sinh ra đặc trưng S, G, Q của model chính; nó chỉ cho biết Boltz-2 có đặt ligand vào chỗ đó không, không cho biết ligand có gắn thật.
- 5 ligand dương, 2 ligand âm, một seed, 3 mẫu mỗi điều kiện; không kiểm định, không khoảng tin cậy; JRW sát ngưỡng, và kết quả của T4O, A6H thay đổi hoàn toàn giữa c0 và c1.
- Ibuprofen mới chỉ là "chưa thấy ai báo gắn AURKA", **chưa kiểm chứng là không gắn**; vì vậy việc nó vào túi 2 không phải bằng chứng Boltz-2 sai, chỉ là phép thử không phân biệt được. SMILES của ibuprofen viết thủ công (RCSB không có SMILES cho mã `IBP`).
- Không chọn mẫu theo điểm tin cậy; quy tắc, danh sách ligand và ngưỡng không đổi sau khi thấy kết quả.

### 5l. AURKA: so sánh phần A giữa 6 model của dự án và 2 model ngoài (2026-11-29; đo, mô tả, không khai báo trước)

Lộc yêu cầu 2026-11-29: so DeepCoF-MCNN với các model do bài báo khác công bố (LBS-pLM, tức ESM-2 tinh chỉnh của Riedlová; P2Rank) và chạy nốt 5 model còn lại của dự án. Chỉ chấm **phần A** (số residue túi 2 trong top-k, k = 10, 15, 20, 30, 50, và AP), vì phần B đã bỏ. Dùng chính hàm của `c6_score_case.py` (cùng thứ tự gỡ hòa theo vị trí nhỏ hơn), đọc các file dự đoán đã có của 58 protein, lấy 403 dòng của AURKA; **không huấn luyện lại, không tính đặc trưng mới**. Script `tools/case_compare_models.py` (có `--selftest`, 3.764 byte, FNV-1a 08e01f3e, bản trên server trùng), kết quả `experiments/results/aurka_model_compare_2026-11-29.txt` (1.983 byte, FNV-1a 0110cf26, bản trên server trùng từng byte). Kiểm: dòng DeepCoF-MCNN trùng số đã báo ở 5j (5/6/6/7/7, AP 0,346 ở seed 2026).

Phép so sánh này **không nằm trong quy tắc khai báo trước** (5h) và chỉ trên một protein; đọc là mô tả. Model nào đứng đầu ở đây không phải lý do để đổi model chính, vì model chính đã chốt trước khi có ca này.

| Model (số lần chạy) | trúng ở k = 10 (các seed) | trúng ở k = 50 (các seed) | AP (các seed; trung bình) | AP / ngẫu nhiên |
|---|---|---|---|---|
| ESM2+MLP | 1, 1, 0 | 6, 6, 5 | 0,107; 0,096; 0,088 (0,097) | 2,8 |
| ESM2+MCNN | 1, 1, 1 | 5, 7, 9 | 0,110; 0,184; 0,149 (0,148) | 4,2 |
| ESM2+Pairformer+MCNN | 0, 2, 0 | 6, 7, 5 | 0,087; 0,151; 0,083 (0,107) | 3,1 |
| ESM2+Geometry+MCNN | 0, 0, 0 | 4, 5, 4 | 0,089; 0,097; 0,088 (0,091) | 2,6 |
| **ESM2+Probe+MCNN** | 6, 7, 5 | 8, 9, 9 | 0,367; 0,439; 0,322 (0,376) | 10,7 |
| **DeepCoF-MCNN** (model chính) | 5, 4, 2 | 7, 9, 8 | 0,346; 0,255; 0,214 (0,272) | 7,8 |
| LBS-pLM (nguyên bản, 1 lần chạy) | 0 | 0 | 0,048 | 1,4 |
| P2Rank (nguyên bản, xác suất, 1 lần chạy) | 0 | 0 | 0,033 | 0,9 |
| Ngẫu nhiên (kỳ vọng) | 0,35 | 1,74 | 0,035 | 1 |

**Mô tả.**
- Chỉ hai model nhìn thấy túi 2 rõ: những model có nhóm Q (mảnh dò Boltz-2): ESM2+Probe+MCNN (AP gấp 10,7 lần ngẫu nhiên, 5 đến 7 trong top 10) và DeepCoF-MCNN (gấp 7,8 lần, 2 đến 5 trong top 10). Bốn model còn lại (không Q, hoặc chỉ S hoặc G) có AP gấp 2,6 đến 4,2 lần ngẫu nhiên và 0 đến 2 trúng trong top 10.
- **Trên AURKA, ESM2+Probe+MCNN cao hơn DeepCoF-MCNN** ở cả 3 seed (AP 0,322 đến 0,439 so với 0,214 đến 0,346; trúng ở k = 10 là 5 đến 7 so với 2 đến 5). Đây là quan sát một protein; không đổi model chính. Nó khớp với kết quả 58 protein ở file `e1_scores_typeIV58_2026-11-27_all_models.md` (ESM2+Probe+MCNN micro AUPR 0,1007 so với 0,0900 của DeepCoF-MCNN, seed 2026).
- **LBS-pLM và P2Rank, chạy nguyên bản, không có residue nào của túi 2 trong 50 điểm cao nhất**, AP bằng mức ngẫu nhiên (0,048 và 0,033). Điểm cao nhất của hai model này nằm ở khe ATP (LBS-pLM: 274, 210, 162, 212, 211; P2Rank: 162, 277, 275, 260, 261) còn residue túi 2 xếp từ hạng 82 đến 236 (LBS-pLM) và 79 đến 296 (P2Rank). Tức hai model tìm ra khe ATP của AURKA chứ không phải túi 2. Hạng này tính ở phiên làm việc, chưa lưu file riêng.

**Ghi chú 2026-11-29:** Lộc yêu cầu bảng so sánh trong bản thảo dùng các độ đo trên tập test 58 protein (AUPR, AUROC), nên bảng top-k ở đây **không** đưa vào bản thảo; bản thảo có Bảng 4 (6 model + LBS-pLM + P2Rank + ngẫu nhiên, 58 protein). Bảng của mục này chỉ để trong nhật ký.

**Hạn chế.**
- Một protein; model của dự án có 3 seed, hai model ngoài chỉ một lần chạy; không kiểm định, không khoảng tin cậy.
- LBS-pLM được huấn luyện bởi tác giả của nó; kho mã liệt kê các protein huấn luyện và validation nhưng không nói file nào đã huấn luyện trọng số phát hành. **AURKA không có trong file nào** (kiểm 2026-11-28, `experiments/results/ext_lbsplm_scores_2026-11-28.md`); với 58 protein, 22 nằm trong train hoặc validation của bộ LIGYSIS đã lọc và 39 nằm trong train của bộ không lọc, nên điểm LBS-pLM trên 58 protein không phải out-of-fold cho các protein đó. P2Rank đọc cấu trúc apo do Boltz-2 dự đoán (cấu trúc của nhóm G), không đọc cấu trúc tinh thể.
- Các model của dự án được chọn và chấm trên nhãn "ngoài khe ATP" của Kincore; hai model ngoài được huấn luyện cho mục tiêu "vị trí gắn ligand" nói chung (chưa kiểm kỹ mục tiêu của từng model), nên chúng không được tối ưu cho đúng nhãn này; so sánh với chúng đo mức "model chung chung không thấy túi 2", không đo mức "model nào tốt hơn trên bài toán của họ".

### 5m. LBS-pLM và các model khác trên 19 protein không nằm trong danh sách huấn luyện của LBS-pLM (2026-11-29; đo, mô tả)

Lộc yêu cầu chấm LBS-pLM riêng trên các protein không nằm trong danh sách huấn luyện. `tools/ext_lbsplm_clean_subset.py` (5.241 byte, FNV-1a def0e228, bản trên server trùng; có `--selftest`) đọc ba file danh sách của kho mã LBS-pLM (`filtered-LIGYSIS/train.txt`, `validation.txt`, `unfiltered-LIGYSIS/train.txt`), so theo mã UniProt (trường đầu của mỗi dòng), rồi chấm cùng các độ đo và cùng hàm với `e1_score_typeIV58.py` (macro AUPR theo cluster và theo protein, micro AUPR, AUROC; không có cột theo fold vì tập con có thể bỏ trống một fold). Kết quả: `experiments/results/ext_lbsplm_clean_subset_2026-11-29.md` (2.526 byte, FNV-1a a37583a7, bản trên server trùng từng byte).

**Sửa một con số đã nói trước đó.** Bản trước ghi "36 protein nằm ngoài danh sách" (58 trừ 22 của bộ đã lọc). Danh sách đầy đủ gồm cả bộ không lọc: **hợp của ba danh sách có 39 trong 58 protein, nên tập con chỉ có 19 protein** (16 cluster, 10.841 residue, 516 dương, tỉ lệ 0,0476; có đủ 5 fold; có AURKA). So theo mã UniProt, nên **họ hàng của protein trong danh sách không bị loại**: số 39 là cận dưới của mức trùng.

| Model | Chạy | macro AUPR theo cluster | macro AUPR theo protein | micro AUPR | AUROC |
|---|---|---|---|---|---|
| ESM2+MLP | 3 seed | 0,1322 ± 0,0117 | 0,1437 ± 0,0159 | 0,0989 ± 0,0136 | 0,7442 ± 0,0378 |
| ESM2+MCNN | 3 seed | 0,1302 ± 0,0027 | 0,1406 ± 0,0020 | 0,1038 ± 0,0036 | 0,7684 ± 0,0052 |
| ESM2+Pairformer+MCNN | 3 seed | 0,1486 ± 0,0059 | 0,1572 ± 0,0060 | 0,1480 ± 0,0186 | 0,8164 ± 0,0170 |
| ESM2+Geometry+MCNN | 3 seed | 0,1344 ± 0,0060 | 0,1423 ± 0,0054 | 0,1145 ± 0,0143 | 0,7942 ± 0,0172 |
| ESM2+Probe+MCNN | 3 seed | 0,1561 ± 0,0047 | 0,1653 ± 0,0033 | 0,1270 ± 0,0065 | 0,7972 ± 0,0145 |
| DeepCoF-MCNN | 3 seed | 0,1431 ± 0,0078 | 0,1513 ± 0,0069 | 0,1201 ± 0,0087 | 0,7646 ± 0,0161 |
| LBS-pLM (đã công bố) | 1 | 0,0871 | 0,1024 | 0,0922 | 0,7325 |
| P2Rank (đã công bố) | 1 | 0,0879 | 0,1127 | 0,0706 | 0,6223 |
| Ngẫu nhiên | 200 lần | 0,0603 | 0,0703 | 0,0482 | 0,4991 |

**Mô tả.**
- Trên 19 protein, LBS-pLM thấp hơn cả 6 model của dự án ở cả 4 độ đo (macro AUPR theo cluster 0,0871 so với 0,1302 đến 0,1561; AUROC 0,7325 so với 0,7442 đến 0,8164) và cao hơn mức ngẫu nhiên ở cả 4. Trên cả 58 protein (Bảng 4 của bản thảo) LBS-pLM cao hơn trung bình ESM2+MLP ở micro AUPR và AUROC; trên 19 protein này thì không còn (micro AUPR 0,0922 so với 0,0989; AUROC 0,7325 so với 0,7442).
- P2Rank thấp hơn cả 6 model ở cả 4 độ đo và cao hơn ngẫu nhiên ở cả 4.
- DeepCoF-MCNN không đứng đầu trên tập con này: ESM2+Probe+MCNN và ESM2+Pairformer+MCNN cao hơn ở macro AUPR theo cluster; không rút kết luận về thứ tự giữa các model của dự án từ 19 protein.

**Hạn chế.**
- 19 protein và 516 dương (AURKA chiếm 61; hai protein chiếm 106 và 166), nên điểm số thay đổi theo vài protein; không khoảng tin cậy, không kiểm định, và độ lệch chuẩn chỉ phản ánh 3 seed.
- Chỉ so theo mã UniProt; kho mã không nói file nào đã huấn luyện trọng số phát hành; protein họ hàng của protein trong danh sách vẫn còn trong tập con.
- Việc các điểm số của LBS-pLM trên tập con thấp hơn trên 58 protein **phù hợp với** việc trùng dữ liệu làm tăng điểm, nhưng không chứng minh; tập con khác về thành phần (tỉ lệ dương 0,0476 so với 0,0368), và các model của dự án cũng đổi điểm trên tập con này.

## 6. Năm lỗi dữ liệu đã tìm và đã xử lý

| Lỗi | Hậu quả nếu bỏ qua | Đã xử lý thế nào |
|---|---|---|
| Cột `Chain_mut` của Kincore ghi `None` cho 5MO4 dù PDB ghi `T334I D382N` | Kết luận sai là ABL1 không có dạng đột biến nào, phép thử coi như không làm được | Lấy đột biến từ `_entity.pdbx_mutation` của mmCIF; đọc được 835/835 file cũ |
| `T334I` (isoform 1b) và `T315I` (isoform 1a) là **cùng một đột biến** viết theo hai cách đếm | Một đột biến bị đếm thành hai dạng, Jaccard và số dạng đều sai | Chuẩn hóa sang số UniProt qua `auth_seq_id` → `label_seq_id` → UniProt, kiểm residue gốc khớp chuỗi UniProt |
| Amino acid đã biến đổi (`PTR` = phosphotyrosine ở activation loop) bị tính là thuốc | Sinh một "túi" giả 21 bản sao | Chỉ nhận HETATM có `label_seq_id` rỗng, tức không thuộc chuỗi polymer |
| Alignment người gửi lệch 19 vị trí ở một số entry ABL1 | Sinh một "túi" giả trùng vùng với túi thật | Thêm bước kiểm identity như `c1_merge_typeIV.py`: loại residue của cấu trúc phải khớp residue UniProt ở vị trí đã map, dưới 0,9 thì bỏ chuỗi |
| Một entry ABL1 khai `pdbx_mutation = "YES"` | Một chuỗi rác thành một "dạng đột biến" | Không phân tích được thì thành `?`, không tính là dạng |

## 7. Không hứa

- Không nói asciminib hay axitinib "có tác dụng": file này không có một số IC50 hay Ki nào. Mọi câu về hiệu lực là trí nhớ, chưa tra bài báo.
- Không nói M-B dự đoán được kháng thuốc. M-B khớp 4/4 trên ABL1 và tách được hai cơ chế trên EGFR, nhưng đó là **hồi cứu trên hai protein**, không có tập kiểm độc lập, không có khoảng tin cậy.
- **Không nói M-B cho biết hướng tác động.** Mục 4d: sáu chất allosteric của EGFR đều chạm residue 790, nhưng chúng được phát triển để dùng trên nền T790M. Đột biến trong túi có thể phá liên kết hoặc tạo ra túi; M-B không phân biệt được hai chiều đó. M-B là **điều kiện cần**, không phải điều kiện đủ, cho kháng thuốc theo cơ chế cản trở.
- **Không nói "ABL1 có nhiều dạng đột biến mà thuốc allosteric vẫn gắn được".** Mục 3d: asciminib chỉ có hai cấu trúc, một WT và một T315I. Một cấu trúc đột biến không phải "nhiều dạng".
- Không nói "túi allosteric miễn nhiễm kháng thuốc". Asciminib có đột biến kháng riêng trong chính túi myristoyl (A337V, P465S, V468F, I502L — trí nhớ, chưa kiểm), và cả bốn vị trí đó nằm trong lõi 17 residue đo được ở mục 3a.
- Không khái quát cho kinase khác: bốn protein, và bốn kết quả khác nhau về mặt túi (ABL1 hai túi xa nhau, TYK2 hai túi ở hai domain, MEK1 hai túi kề nhau chỉ tách được khi đổi ngưỡng, EGFR một túi).
- **Không nói "túi allosteric của TYK2 không phải khe ATP".** Mục 5a: domain JH2 là pseudokinase có khe nucleotide riêng, và `AGS` (ATP-γ-S) được kết tinh ở đó. "Allosteric" ở TYK2 là so với domain xúc tác, không phải so với nucleotide.
- **Không nói ngưỡng 0,5 là ngưỡng đúng.** Mục 5c chỉ cho thấy 0,5 tốt hơn 0,3 trên bốn kinase này, và 0,5 với 0,6 cho kết quả y hệt. Bốn protein không phải một mẫu để hiệu chỉnh tham số; và chưa chạy lại ngưỡng này trên 58 protein của `dataset_v2`.
- **Không nói M-B mở rộng được cho nhiều kinase.** Mục 5b: TYK2 và MEK1 có 24 và 60 entry mang đột biến nhưng **không một đột biến lâm sàng nào**. M-B chỉ chạy được ở nơi có đột biến kháng thuốc lâm sàng đã kết tinh kèm thuốc.
- Không nói cấu trúc nào chứng minh hai thuốc cùng ức chế. 5MO4 cho thấy hai thuốc **cùng gắn** ở nồng độ kết tinh, trên một construct đã mang thêm D363N làm mất hoạt tính xúc tác. Gắn không phải là ức chế.
- Không dùng và không cần Boltz-2 hay ESM-2, nên không có tuyên bố nào về mô hình.

## 8. Quyết định để Lộc chốt

1. **M-B có vào manuscript không**, và ở đâu. Mặc định đề xuất: Discussion, như phân tích hồi cứu, nói rõ n = 2 protein.
2. **Có mở rộng M-B thành một phép đo trên nhiều kinase không?** Bản 2 trả lời được một nửa: **không mở rộng được chỉ bằng cách tải thêm PDB.** Mục 5b cho thấy TYK2 và MEK1 không có đột biến lâm sàng nào trong PDB, nên 2/4 kinase đã thử là trần dữ liệu. Nếu vẫn muốn làm thì cần một nguồn đột biến kháng thuốc có nhãn (COSMIC, cBioPortal, hoặc bảng trong các bài tổng quan) **và** phải chấp nhận rằng chỉ một ít kinase có cấu trúc để đo. Đây là một đề tài riêng, không phải một mục của đề tài hiện tại.
3. ~~**Kinase thứ ba?**~~ **Lộc đã chốt 2026-11-27: một ca duy nhất, là TYK2.** Lý do chọn: 21 entry có ligand ở domain không xúc tác so với 2 entry của asciminib (mục 5a), bệnh tự miễn chứ không phải ung thư, và 4OLI có một hợp chất ở cả hai túi. **Kèm một điều kiện sau khi tra bài báo (mục 5a-bis):** phải tra 19 mã ligand còn lại của túi JH2 trước khi chốt hẳn. Nếu phần lớn chúng chỉ là chất cạnh tranh ATP vừa cả hai khe — như `2TT` — thì ca TYK2 không kể được chuyện "túi khác loại".

**Lộc đã chốt 2026-11-27 cho trường hợp đó: KHÔNG quay lại ABL1 — bỏ hẳn câu chuyện hai túi.** ABL1 không giữ làm ca dự bị. Lý do chốt được: câu chuyện hai túi là phần **kể**, không phải phần **chịu lực**. `15_application_story.md` đã có AKT1 làm ca ứng dụng chính và đối chứng dương hồi cứu trên fold test; cả hai không phụ thuộc vào ABL1 hay TYK2. Bỏ câu chuyện hai túi thì mất một ví dụ dễ hiểu, không mất một kết quả nào.

**Những gì file này đóng góp mà KHÔNG phụ thuộc vào ca nào được chọn** (nên giữ lại dù bỏ cả ABL1 và TYK2): M-A không đo được kháng thuốc (mục 3b) nên tránh được một tuyên bố sai; lỗi ngưỡng gom túi 0,3 và cách chữa (mục 5c, 5d); và năm lỗi dữ liệu ở mục 6. Ba thứ này không cần tra thêm gì. **MEK1 không phải một ca** — nó ở lại file này chỉ với vai trò phép kiểm phương pháp đã sinh ra phát hiện về ngưỡng gom túi (mục 5c, 5d). ABL1 giữ nguyên vị trí nó đã có trong `15_`, không nâng thành ca song song.
3b. **Có đổi ngưỡng gom túi từ 0,3 lên 0,5 không?** Đã chạy trên 58 protein (mục 5d): **không đổi một nhãn nào** ở bất kỳ ngưỡng nào, vì nhãn là phép hợp và số 0,3 chỉ nằm trong `b10`, không nằm trong đường sinh nhãn. Chỉ 4/58 protein đổi số túi, và AKT1 không đổi. Đề xuất mặc định: **đổi**, chi phí bằng không, và sửa luôn câu ở `15_` mục 2b thành ngưỡng đã dùng để không còn hai số khác nhau trong dự án.
3c. **Bước gộp residue thành vị trí cần thêm cỡ cụm tối thiểu và một tiêu chí khoảng cách, không chỉ một ngưỡng.** Mục 5d: ACVR1 ra 24 "túi" ở ngưỡng 0,5, thật ra là 2 túi lớn cộng một đuôi dài cụm nhỏ. Đây là `15_` mục 3 ("bước gộp chưa viết"), và nó là việc chắn trước bước áp dụng sau khi có mô hình. Cần Lộc chốt: cỡ tối thiểu bao nhiêu bản sao, và có dùng khoảng cách 3D trong cấu trúc apo hay chỉ dùng độ chồng residue.

4. ~~**Quy tắc chấm điểm cho ca AURKA.**~~ **Đã viết 2026-11-27, mục 5h**, thành `tools/c6_score_case.py`.
5. ~~**Nhánh model nào là nhánh chính của ca AURKA?**~~ **Lộc chốt 2026-11-27: nhánh `+SGQ`, đợi S và G.** Quyết định này nhất quán với mục 5f (đã bỏ co-folding), vì `+SGQ` đúng là nhánh mà co-folding bằng Boltz sẽ vòng tròn.
6. **Nhánh dự phòng cho ca AURKA, phải khai báo NGAY, không phải khi S hoặc G thất bại.** `16_model_design_mcnn.md` mục 164 đã ghi: *"nếu nhóm G cuối cùng không dựng được, bảng mô hình rút còn các mô hình không có G"* — tức `+SGQ` có thể không bao giờ tồn tại. Nếu đến lúc đó mới đổi sang nhánh khác thì đó lại đúng là lỗi "chọn sau khi thấy kết quả" mà cả mục 5h được viết ra để tránh. Đề xuất mặc định, chốt trước: chính `+SGQ`; nếu nhóm G không dựng được thì `+SQ`; nếu nhóm S cũng không xong thì `ESM2+MCNN`. Thứ tự này cố định, không đổi theo kết quả.
4. **Có tách đột biến nhân tạo khỏi đột biến lâm sàng bằng một bảng khai báo trước không**, thay vì đọc từng cái như mục 2. Mặc định đề xuất: có, vì 5 trong 9 dạng của EGFR là nhân tạo.
5. **Có lưu script đo khoảng cách hai túi vào `tools/` không** (hiện mã chỉ có trong phiên; ba số 27,8 / 26,2 / 26,4 Å ở mục 3a chưa tái lập được từ dự án).

## 9. Chạy lại (từ thư mục này; Python của dự án là `../.venv/Scripts/python.exe`)

```
python -I -X utf8 tools/b9_fetch_by_uniprot.py P00519 200       # tải 87 entry ABL1
python -I -X utf8 tools/b9_fetch_by_uniprot.py P00533 700       # tải 394 entry EGFR
python -I -X utf8 tools/b9_fetch_by_uniprot.py P29597,Q02750 300  # tải TYK2 + MEK1
python -I -X utf8 tools/b9_fetch_by_uniprot.py O14965 400        # tải 202 entry AURKA
python -I -X utf8 tools/b10_pocket_by_mutant.py P00519          # đo ABL1 (ngưỡng 0,5)
python -I -X utf8 tools/b10_pocket_by_mutant.py P00533          # đo EGFR
python -I -X utf8 tools/b10_pocket_by_mutant.py P29597          # đo TYK2
python -I -X utf8 tools/b10_pocket_by_mutant.py Q02750          # đo MEK1
python -I -X utf8 tools/b10_pocket_by_mutant.py O14965          # đo AURKA
python -I -X utf8 tools/b10_pocket_by_mutant.py Q02750 15 0.3   # dựng lại số ở ngưỡng cũ
python -I -X utf8 tools/c5_split_label_by_pocket.py O14965      # tách nhãn AURKA
```

| File | Nội dung |
|---|---|
| `tools/b9_fetch_by_uniprot.py` | tải mọi entry PDB của một UniProt accession (khác `b2`: `b2` chỉ lấy entry có ligand Type3 hoặc Allosteric). Có cap dung lượng, manifest, kiểm gzip, ghi một dòng vào `sources/search_log.tsv` |
| `tools/b10_pocket_by_mutant.py` | gom túi, M-A, M-B; có `selftest()` chạy trước mỗi lần |
| `dataset_v2/structures_mut/`, `structures_mut_manifest.tsv` | 530 file mmCIF mới (103 MB), id, uniprot, bytes, sha256, status. **Không chạm** 835 file của `b2` hay manifest của chúng |
| `dataset_v2/b10_pocket_by_mutant_P00519_2026-11-26.txt` | **file đo duy nhất** mà mọi số ABL1 của file này lấy ra |
| `dataset_v2/b10_pocket_by_mutant_P00533_2026-11-26.txt` | **file đo duy nhất** mà mọi số EGFR của file này lấy ra |
| `dataset_v2/b10_pocket_by_mutant_{P29597,Q02750,O14965}_2026-11-27.txt` | lần chạy đầu, ở ngưỡng **0,3**; giữ lại để đối chiếu, **không** còn là nguồn số |
| `dataset_v2/b10_pocket_by_mutant_{P00519,P00533,P29597,Q02750,O14965}_thr05_2026-11-27.txt` | **file đo mà mọi số về túi trong file này lấy ra**, ngưỡng 0,5 |
| `tools/c5_split_label_by_pocket.py`, `dataset_v2/c5_label_split_O14965_2026-11-27.txt`, `c5_label_nonatp_O14965_2026-11-27.tsv` | tách nhãn Type IV theo túi; nguồn của mọi số ở mục 5e. Nhãn mới cùng định dạng `c1`, train được; **không sửa file `c1` nào** |

**Ba bảng của mục 5 chưa tái lập được từ dự án**, vì script sinh ra chúng chỉ có trong phiên làm việc, không nằm trong `tools/`: bảng ligand theo túi và ca "một chuỗi hai túi" (4OLI, 4MNE), bảng quét ngưỡng 0,3–0,8, và hai cụm của MEK1 ở ngưỡng 0,5. Chúng chỉ dùng lại hàm của `b10`, không thêm logic mới, nên lưu lại là việc nhỏ — xem mục 10.

## 10. Chưa làm

- Chưa tra bài báo gốc cho bất kỳ câu dược lý nào (axitinib trên T315I, asciminib trên T315I, EAI045 và họ JBJ là allosteric, các đột biến nhân tạo V948R và E865A/E866A/K867A, D363N làm mất hoạt tính, deucravacitinib gắn JH2, các chất ức chế MEK đã duyệt là allosteric). `D1023N` của TYK2 **đã kiểm xong** ở mục 5a-bis: bài báo gốc gọi construct là "kinase-inactive (D1023N)".
- Chưa xác nhận túi 1 của TYK2 (residue 595–775) đúng là domain JH2 bằng một nguồn khai báo domain (UniProt feature hay Pfam); hiện chỉ suy từ vùng residue và từ việc nó cách túi xúc tác 300 residue.
- ~~Chưa đối chiếu 4OLI với bài báo của nó.~~ **Đã tra 2026-11-27, mục 5a-bis.** Phép đo khớp, nhưng cách đọc của tôi sai và đã sửa. (4MNE của MEK1 không cần kiểm vì MEK1 không còn là một ca.)
- **Chưa biết trong 21 mã ligand của túi 1 (JH2) có bao nhiêu cái là chất gắn JH2 có chọn lọc, bao nhiêu cái chỉ là chất cạnh tranh ATP vừa cả hai khe.** Đây giờ là câu hỏi quan trọng nhất của ca TYK2: `2TT` đã xác nhận là loại thứ hai, `AGS` là ATP-γ-S, còn 19 mã kia (`ZRU`, `ZS3`, `ZSB`, `L8Y`, `L91`, `L9A`, `LB7`, `LB4`, `LAJ`, `NM7`, `VZJ`, `VZG`, `ZOQ`, `ZOI`, `KZJ`, `7GL`, `3SM`, `IK1`, `UNL`) chưa tra. Nếu phần lớn là loại thứ hai thì ca TYK2 yếu đi nhiều; nếu phần lớn là chất gắn JH2 chọn lọc (họ deucravacitinib) thì ca này đứng vững.
- **Chưa có nguồn nào trong dự án chứng minh deucravacitinib gắn JH2.** Bài báo 4OLI không nhắc tới nó. Đây vẫn là trí nhớ, chưa kiểm, và nó là nền của cả lý do chọn TYK2.
- Chưa sửa `b10`: nó đọc `_entity.pdbx_mutation` của **mọi** entity polymer trong entry, kể cả protein đồng kết tinh (BRAF, KSR1 với MEK1). Bước kiểm residue gốc đang chặn được, nhưng một đột biến của protein khác trùng cả vị trí và residue gốc với chuỗi đang xét thì sẽ lọt. Cách sửa: chỉ lấy `pdbx_mutation` của entity mà chuỗi đang xét thuộc về, qua `_struct_asym` hoặc `_atom_site.label_entity_id`.
- Chưa lưu vào `tools/` ba script của mục 5 (ligand theo túi, quét ngưỡng, hai cụm MEK1 ở 0,5), nên các bảng 5a, 5c chưa tái lập được.
- Chưa lưu script quét 58 protein (mục 5d) vào `tools/`; nó đọc `c1_ligand_positions_typeIV58.tsv` và có `selftest()`, nên lưu lại là việc nhỏ.
- ~~Chưa đổi số 0,3 trong `b10` và chưa sửa câu ngưỡng ở `15_` mục 2b.~~ **Đã sửa 2026-11-27**: `b10` nhận ngưỡng làm tham số, mặc định 0,5; `15_` mục 2b đã đổi; cả năm kinase đã chạy lại (bảng đối chiếu ở cuối mục 5c).
- Chưa chọn cỡ cụm tối thiểu cho bước gộp, nên con số "số túi" trong file này (gồm 24 túi của ACVR1) là đếm mọi cụm ≥2 bản sao, không phải số túi sinh học.
- Chưa đối chiếu 7N9G với bài báo của nó. Theo `_struct.title` thì đó là "Abl 1b Kinase domain in complex with Dasatinib and Imatinib", và đo được imatinib nằm ở túi myristoyl, cách dasatinib 26,4 Å. Nếu đúng thì đây là một thuốc cạnh tranh ATP chiếm túi allosteric, cần kiểm trước khi dùng.
- Chưa dùng đường Smith-Waterman dự phòng của `c1_merge_typeIV.py`, nên 16 chuỗi ABL1 và 19 chuỗi EGFR bị bỏ hẳn thay vì cứu lại.
- Chưa kiểm giấy phép của dữ liệu RCSB cho việc tải khối lượng này.
- Chưa nối M-B với nhãn Type IV hay với bất kỳ phần nào của mô hình.
