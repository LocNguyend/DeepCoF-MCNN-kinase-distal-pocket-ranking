# 5. Dựng dataset mới cho Type III và IV, và cách kết hợp với folding (bản nháp 1, 2026-11-21)

> **Cập nhật 2026-11-24.** Bạn bỏ mốc thời gian và bỏ hẳn lát cắt theo thời gian. Phần **dựng dữ liệu và nhãn** (mục 10 đến 18) còn nguyên giá trị. Phần **cách chia và đánh giá theo thời gian** (dòng 11 và 13 của mục 9, mục 16 phần "Thiết kế đánh giá", mục 19 và 20) là **cách chia cũ, chỉ còn là lịch sử**; cách chia hiện tại: không mốc thời gian, nhãn gộp mọi ngày, gom cụm toàn 117 protein rồi chia K fold theo cụm, điểm out-of-fold (`09_dataset_decision.md` mục 13; dòng 14 của mục 9 bên dưới). Tầng "pocket mới trên kinase quen" và quy tắc dừng 10 protein là của thiết kế cũ.

Trạng thái: **thiết kế; các quyết định đã chốt ở mục 9; B0 (một phần) và B1 đã làm, kết quả ở mục 10**. Mọi số về nhãn Type III và IV của dataset mới là **chưa đo**. Soạn bằng `my-scientific-brainstorming` và `my-experimental-design` (Kassis, Agarwal, He, Patel, Brueckner 2026, arXiv:2609.00065). Người soạn là Claude (AI); phần phản biện ở mục 7 do cùng một tác giả nên **không độc lập**. Quyết định để trống cho bạn (mục 9).

## 1. Phạm vi

**Câu hỏi.** Dựng một dataset từ đầu chỉ để tìm **chỗ gắn thuốc Type III và Type IV (allosteric) theo từng protein kinase**, bỏ dataset cũ, và kết hợp với mô hình folding (Boltz, AlphaFold) sao cho kết quả không bị "ghi nhớ" của mô hình folding che đi.

**"Bỏ dataset cũ" mình hiểu là:** đề tài mới **không dùng** dataset, nhãn và kết quả chạy cũ để huấn luyện hay so sánh. Mình **không xoá file nào**: dataset cũ đang là nền của 14 lần chạy đã xong, bản thảo và bộ slide; xoá là không hoàn tác được nên cần bạn nói riêng. Có một cách dùng nhỏ nên cân nhắc giữ (mục 9, câu 1): dùng nhãn cũ làm **đáp án để kiểm bộ gán nhãn mới**, không phải dữ liệu huấn luyện.

Public data (PDB, UniProt), không người, không động vật, không dual-use → không cần IRB, IACUC, IBC.

## 2. Điều thay đổi khi bỏ dataset cũ (quan trọng nhất)

Ở `04_type34_test_set.md`, cửa sổ kiểm tra sạch là "sau 2024-04-03" **vì dữ liệu huấn luyện cũ kết thúc ở ngày đó**. Dataset mới không bị ràng buộc này, nên ràng buộc duy nhất còn lại là cutoff của mô hình folding. Với **Boltz-2 (PDB phát hành trước 2023-06-01, đọc trong toàn văn)**, cửa sổ sạch mở từ **2023-06-01**: thêm khoảng 10 tháng dữ liệu hiếm (2023-06-01 đến 2024-04-03). Ở dữ liệu cũ, khoảng đó có Type IV 37 entry (14 protein) và Type III 12 entry (6 protein), là **sàn**, vì KinCoRe không thu hết PDB. Cutoff của công cụ folding khác (AF3, ESMFold, AF2) **chưa kiểm** trong báo cáo gốc; chọn công cụ nào thì cửa sổ đổi theo đó.

## 3. Điều dữ liệu cũ cho biết về hình dạng bài toán (đo cục bộ, `m0/d0_summary_2023-06-01.txt`)

Chỉ dùng để **lập kế hoạch**; "protein" ở đây là trường `uniprot` của dữ liệu cũ nên tính cả ortholog (ví dụ `MK14_HUMAN` và `MK14_MOUSE` là hai "protein"), nên số protein độc lập thật nhỏ hơn.

| | Type III | Type IV (ALLO) |
|---|---|---|
| chain, entry, protein | 293, 201, 30 | 621, 477, 87 |
| 5 protein nhiều chain nhất | EGFR 69, MEK1 52, RIPK1 25, p38α người 19, p38α chuột 17: **62%** số chain | CK2α 102, ACVR1 76, AURKA 48, p38α chuột 43, p38α người 27: **48%** |
| protein theo họ kinase | TYR 11, CMGC 6, STE 5, TKL 4, OTHER 2, CAMK 1, AGC 1 | OTHER 20, TYR 20, CMGC 13, CAMK 12, AGC 10, TKL 6, STE 4, CK1 2 |
| protein có entry sau 2023-06-01 | 6: 3 đã có entry trước, 3 mới hoàn toàn | 14: 8 đã có entry trước, 6 mới hoàn toàn |

Ba hệ quả cho thiết kế:
1. **Giả lặp (pseudoreplication) rất nặng:** vài protein chiếm gần nửa đến hơn nửa số chain. Nếu chấm gộp theo chain hoặc residue thì điểm là điểm của EGFR, MEK1, CK2α. Đơn vị đánh giá phải là **protein (cụm)**, tính điểm từng protein rồi lấy trung bình.
2. Type III gần như chỉ có ở vài họ (TYR, CMGC, STE, TKL); CAMK và AGC mỗi họ có một protein. Kiểu "bỏ ra một họ rồi thử" chỉ khả thi cho vài họ.
3. Số protein sau cutoff rất nhỏ (III: 6, IV: 14). **Mọi so sánh giữa hai mô hình trên tập test sẽ dựa vào vài chục protein**; phải biết số này trước khi tốn công huấn luyện.

## 4. Dataset v2: định nghĩa và các lựa chọn

Mình đề xuất một mặc định cho mỗi dòng; bạn quyết (mục 9).

| Hạng mục | Mặc định đề xuất | Lựa chọn khác | Ghi chú |
|---|---|---|---|
| Vũ trụ | mọi entry PDB có miền protein kinase (lọc đầu bằng EC 2.7.10, 2.7.11, 2.7.12, bổ sung kinase không có EC theo UniProt) | chỉ kinase người | RCSB đếm 1.971 entry có thành phần không-polymer sau 2023-06-01 (cận trên) |
| Bộ gán nhãn lớp ligand | **Kincore-standalone2** (Dunbrack lab, GitHub): cùng tiêu chí Kincore với nhãn cũ (Type III: xa hinge hơn 6,0 Å và ít nhất ba tiếp xúc với túi sau; Type IV: xa hinge và Glu(+4) của helix αC hơn 6,5 Å, theo Riedlová 2026) | tự cài tiêu chí hình học | cùng chương trình gán luôn nhãn hình dạng (DFG, αC). README mẫu gán cả ion MG là "Allosteric" → **phải lọc ligand** |
| Lọc ligand | chỉ ligand giống thuốc: loại ion, cofactor, dung môi, chất kết tinh; có thể dùng danh sách "ligand liên quan sinh học" của BioLiP2 và cỡ 10 đến 50 nguyên tử nặng (zPocket dùng khoảng đó) | chỉ dùng danh sách chất | dự án cũ đã có `src/cofactor_vs_drug.py` |
| Nhãn residue | nguyên tử nặng của residue trong **4 Å** của nguyên tử nặng ligand (như nhãn cũ, để mô tả được) | 5 Å như zPocket | số residue dương đổi theo bán kính; chọn rồi cố định |
| Nhãn theo pocket | gom residue của các ligand cùng protein thành **pocket** (gom theo tâm ligand, kiểu zPocket), mỗi pocket mang loại III hoặc IV | chỉ nhãn residue | cho phép chấm theo pocket (ví dụ DCC, recall top-N+2 như Seq2Pocket, zPocket) ngoài AUPR residue |
| Nhãn âm | nhãn **hợp theo protein**: residue dương nếu **bất kỳ** cấu trúc nào của protein đó có ligand III hoặc IV chạm; còn lại âm | nhãn theo từng cấu trúc | "âm" chỉ là *chưa thấy*; protein ít cấu trúc có nhiễu nhãn âm; ghi số entry độc lập của mỗi protein để che hoặc giảm trọng số |
| Đơn vị | một dòng một protein (cụm): chuỗi + nhãn hợp + danh sách cấu trúc | một dòng một chain như dữ liệu cũ | chống giả lặp (mục 3) |
| State (DFG, αC) | **không dùng** (bạn bỏ ngày 2026-11-24) | giữ làm đầu vào hoặc biến phân tầng | nhãn gộp theo protein không còn state của từng protein |

### Cách chia (ba ràng buộc lồng nhau)
1. **Thời gian:** huấn luyện và validation trước 2023-06-01 (nằm trong dữ liệu huấn luyện Boltz-2); test sau 2023-06-01 (nếu dùng Boltz-2).
2. **Cụm protein:** nhóm theo MMseqs2 ở 30% identity, **ortholog vào cùng cụm**; không cụm nào có mặt ở cả hai phía khi đánh giá tầng "kinase mới".
3. **Họ kinase:** phụ, chỉ cho họ đủ protein.

Ba tầng test, cùng một dataset (cách zPocket phân tầng theo độ giống chuỗi, cấu trúc và tính cryptic gợi ý cách làm):
| Tầng | Nghĩa | Hỏi gì |
|---|---|---|
| T-known | protein đã có pocket III hoặc IV trước 2023-06-01, cấu trúc hoặc ligand mới | mô hình có khôi phục pocket đã biết khi gặp ligand mới? |
| T-pocket | protein đã có trước, nhưng pocket III hoặc IV này chưa từng thấy | mô hình có tìm được pocket mới trên kinase quen? |
| T-protein | cụm 30% chưa có trước 2023-06-01 | "tùy kinase": mô hình có suy ra được cho kinase mới? |

Số protein mỗi tầng **chưa biết**; ở dữ liệu cũ sau cutoff, Type IV có 8 protein "đã biết" và 6 "mới hoàn toàn", Type III có 3 và 3 (**sàn**).

## 5. Kết hợp với folding: các cách và quy tắc thiết kế

Công cụ folding đóng vai nào? Năm vai (mỗi vai một câu hỏi riêng):

| Vai | Làm gì | Cần Boltz-2? | Nguồn tài liệu |
|---|---|---|---|
| **F1. Trích đặc trưng đóng băng** | chạy Boltz-2 không ligand trên mỗi chuỗi một lần, lấy `s`, `z` (trộn cặp), lưu đệm; head dự đoán residue | có | zPocket (Protenix-v2/ESMFold2; AUPRC theo mục tiêu 0,745 so với P2Rank 0,477 trên bộ PocketWatch, không phải kinase) |
| **F2. Dò bằng ligand mẫu** | co-fold với ADP chặn khe ATP cộng mảnh ligand; tần suất tiếp xúc theo residue làm đặc trưng | có | CAFE (preprint, đã đọc toàn văn: Boltz-2, ADP cho kinase, 10 mẫu mỗi mảnh mỗi điều kiện, thử trên 5 kinase) |
| **F3. Tạo tập hợp cấu hình** | nhiều mẫu Boltz-2, có và không "pair scaling"; đo độ biến thiên theo residue và độ mở pocket | có | Suzuki và Amagasa (86 mục tiêu hai trạng thái, không phải kinase); Boltz-Perturb |
| **F5. Chỉ làm hạng mục so sánh** | cấu trúc dự đoán qua công cụ tìm pocket hiện có (P2Rank) | có hoặc công cụ khác | như Q5, tùy chọn |

**Quy tắc thiết kế bắt buộc** (từ tài liệu và từ phép đo M0):
1. **Chấm theo tầng "đã thấy" và "chưa thấy"** như M0, bằng ngày phát hành của chính cấu trúc và của pocket (mục 4).
2. **Lệch phân phối giữa huấn luyện và test:** với chain trước 2023-06-01 Boltz-2 đã thấy, đặc trưng của nó có thể gần tinh thể; với chain sau cutoff thì không. Cách giảm (đều là **ứng viên**, chưa thử): huấn luyện trên đặc trưng chạy với MSA bị lấy mẫu con, không template, ít recycle; dropout đặc trưng; chấm riêng theo tầng.
3. **Mô hình nền huấn luyện lại trên dataset v2** (ESM-2 một mình) trước khi thêm folding, để phần đóng góp của folding đo được trên **cùng** dữ liệu.
4. **Hai điều khiển giữ nguyên từ `03_new_topic.md`:** NC-RANDOM (nhiễu cùng số chiều) và NC-SWAP (đặc trưng của protein khác).
5. **Cánh "tinh thể oracle"** (đặc trưng lấy thẳng từ cấu trúc thực nghiệm của chính protein): chỉ để biết trần của thông tin cấu trúc, **không dùng được khi dự đoán**.

**Chọn công cụ folding** (đây là bảng cần kiểm, không phải kết luận):
| Công cụ | Cutoff | Giấy phép | Ghi chú |
|---|---|---|---|
| Boltz-2 | PDB trước 2023-06-01 (đã đọc trong toàn văn) | MIT (README) | có template, ràng buộc khoảng cách; mặc định đề xuất |
| AlphaFold 3 | 2021-09-30 (nguồn thứ cấp, chưa kiểm) | chưa kiểm | cửa sổ sạch dài hơn nếu cutoff sớm hơn |
| ESMFold, AF2 | chưa kiểm | chưa kiểm | chưa rõ |
| Protenix-v2 | chưa kiểm | chuyển sang giấy phép sở hữu theo zPocket | không dùng |

## 6. Thứ tự làm (đo trước, huấn luyện sau)

| Bước | Việc | Tải gì | Ra gì |
|---|---|---|---|
| B0 | Cài Kincore-standalone2; chốt công cụ folding và cutoff | chương trình từ GitHub | môi trường chạy được |
| B1 | Liệt kê entry kinase từ RCSB (ID, ngày phát hành, UniProt) | **chỉ metadata** | danh sách vũ trụ, số entry theo ngày |
| B2 | Tải cấu trúc | **cần phép**: kích thước chưa biết, dữ liệu cũ có 5.476 entry; vũ trụ đầy đủ lớn hơn | cấu trúc cục bộ |
| B3 | Gán nhãn bằng Kincore-standalone2; lọc ligand; nhãn residue; gom pocket | không | bảng nhãn |
| B4 | **Kiểm bộ gán nhãn:** độ khớp với nhãn cũ trên entry chung (đáp án), và với AlloSet | không | tỉ lệ khớp theo lớp (**chưa đo**) |
| B5 | **Đếm:** số protein, cụm, pocket III và IV theo cửa sổ thời gian và theo tầng T-known, T-pocket, T-protein | không | quyết định đủ lớn hay không (ngưỡng bạn chốt **trước** khi đếm) |
| B6 | Đóng băng chia, ghi thẻ dataset (băm, phiên bản công cụ, ngày) | không | dataset v2 v1.0 |
| B7 | Phép M3 (chi phí Boltz-2), M2 (ligand mẫu), mô hình nền, rồi F1 đến F4 | GPU | các bảng kết quả rỗng (**chưa đo**) |

`03_new_topic.md` và `hypothesis_matrix.csv` được viết cho dữ liệu cũ (nhánh A0 huấn luyện lại trên KinCoRe, test BioLiP). Chúng sẽ được viết lại sau B5 khi dataset v2 tồn tại; chưa sửa vì chưa có dữ liệu mới và bạn chưa chốt các điểm ở mục 9.

## 7. Phản biện (cùng tác giả, không độc lập)

| Điểm yếu | Hậu quả | Cách xử lý |
|---|---|---|
| Phụ thuộc bộ gán nhãn mới; README mẫu gán ion là "Allosteric" | nhãn dương sai | B3 lọc ligand; B4 đo độ khớp; xem 50 mẫu ngẫu nhiên bằng mắt |
| Nhãn âm là "chưa thấy" | protein ít cấu trúc cho nhiễu âm | ghi số entry độc lập; che hoặc giảm trọng số |
| Quá ít protein sau cutoff | điểm so sánh chỉ là mô tả | đếm ở B5 **trước** khi huấn luyện; chỉ đi tiếp khi số đạt ngưỡng bạn đặt |
| Chia theo thời gian chưa chặn pocket đồng đẳng | rò rỉ qua pocket tương đồng giữa protein họ hàng | chia theo cụm 30% và tầng T-known, T-pocket, T-protein |
| Bỏ dữ liệu cũ là bỏ nhãn đã kiểm | mất độ tin cậy | dùng nhãn cũ làm đáp án kiểm bộ gán nhãn (không huấn luyện) |
| Công sức dựng lại lớn, kết quả chưa biết | có thể không đủ dữ liệu | B1 đến B5 chỉ tốn metadata, một chương trình và cấu trúc; chưa tốn GPU |

## 8. Bằng chứng (mức abstract, chưa dò theo trích dẫn; `02_literature_review.md`)

Không bài nào đo folding cho **Type III và IV riêng từng kinase**. Có công thức chia dữ liệu theo ngày, cụm và cấu trúc (zPocket/PocketWatch), công thức khai thác allosteric bằng ADP chặn (CAFE), và bằng chứng hạn chế: điểm mù allosteric chung của co-folding (Obendorf, Parikh, AlloSet), ghi nhớ (Škrinjar). `search-incomplete`; không phải khẳng định "chưa ai làm".

## 9. Quyết định (2026-11-21)

| # | Quyết định | Chốt |
|---|---|---|
| 1 | Dữ liệu cũ | **Giữ file**, không huấn luyện hay so sánh với nó; dùng nhãn cũ làm đáp án để kiểm bộ gán nhãn mới (B4). Không xoá gì |
| 2 | Tuyên bố chính | **Pocket mới trên kinase quen (T-pocket)** là tuyên bố chính. Mục tiêu dùng thật, "tìm pocket trên một kinase bất kỳ" (T-protein), báo như tầng thứ hai và chỉ đọc khi đạt ngưỡng ở dòng 6. Mình đọc câu của bạn như vậy; sai thì sửa |
| 3 | Công cụ folding | **Boltz-2**; cửa sổ test sạch: phát hành sau 2023-06-01 |
| 4 | State (DFG, αC) | **Bỏ**: không dùng state (2026-11-24; trước đó chốt là đầu vào tùy chọn và biến phân tầng) |
| 5 | Bán kính nhãn | **4 Å** (cùng quy cách nhãn cũ, nên B4 so được) |
| 6 | Ngưỡng đi tiếp | **Tối thiểu 10 protein độc lập (cụm 30%) mỗi lớp III và IV ở tầng chính.** Dưới ngưỡng thì không huấn luyện, chỉ báo dataset và số đếm. Chốt trước B5. Ngưỡng này là quy tắc dừng hay đi do bạn đặt, không có cơ sở thống kê chung |
| 7 | Phép tải | **Cho phép B0** (chương trình Kincore, từ GitHub) **và B1** (API metadata RCSB). B2 (tải cấu trúc) chưa được phép. Phép tải bảng TSV của Kincore và bản standalone3: **chưa xin** (mục 10) |
| 8 | Định nghĩa "protein độc lập" | **Cụm chặt theo chiều dài đầy đủ**: 30% identity, phủ ≥ 0,8 cả hai chuỗi (như MMseqs2 mặc định). Số thật đo lại bằng MMseqs2 trên server; số trong mục 11 là ước lượng |
| 9 | Type III dưới ngưỡng ở tầng chính | Bạn chọn **mở rộng sang kinase không phải người rồi đếm lại**. Đã làm (mục 11, phần 6): vẫn 3 cụm. Sau đó bạn chọn **giữ quy tắc: chỉ huấn luyện Type IV**; Type III chỉ báo dataset và số đếm, không so sánh mô hình |
| 10 | Tải cấu trúc (B2) | **Đã cho phép** tải 835 entry có ligand Type3 hoặc Allosteric (người và không phải người), dạng `.cif.gz`, ước khoảng 166 MB, vào `dataset_v2/structures/` (thư mục riêng, không chạy mã trong đó); script `tools/b2_fetch_structures.py` có trần tự dừng 400 MB. Kết quả: mục 12 |
| 11 | Cách đánh giá (2026-11-24, **sau khi thấy** số đếm ở mục 15) | Bạn chọn **cách B, theo thời gian**: train trên cấu trúc cũ, test trên cấu trúc phát hành sau 2023-06-01 (Boltz-2 chưa thấy). Đánh giá luân phiên trên toàn tập (mục 16) không còn là cách đánh giá chính; số đếm của nó giữ lại để tham khảo. Đây là thay đổi sau khi thấy số đếm (post hoc). Hai câu hỏi về nhãn bạn nêu cùng ngày (làm sao biết ligand không ở khe ATP; bỏ bộ lọc ligand, dùng một nhãn chung "residue có ligand hay không" ngoài khe ATP): mục 17, **chưa chốt** |
| 12 | Nhãn (2026-11-24, **sau khi thấy** số đếm của mục 17) | Bạn chọn **bỏ bộ lọc ligand** (V0): residue = 1 nếu trong 4 Å của bất kỳ ligand nào Kincore xếp Type3 hoặc Allosteric, mọi loại hóa học; hai lớp gộp một nhãn (mình đọc câu "tất cả là 1 residue có ligand hay không" như vậy; sai thì sửa). Đo: nhóm "pocket mới trên kinase quen" có 15 protein, ít nhất 13 cụm chặt: đạt ngưỡng 10 của dòng 6, trong khi nhãn giống thuốc (V2) chỉ có 8 protein. Đổi nhãn sau khi V2 không đạt là post hoc. Báo một điểm gộp trên toàn test, không tách theo nhóm hay theo loại bằng chứng (bạn chọn, 2026-11-24) |
| 13 | Luật tách train và test (2026-11-24, **sau khi thấy** bảng của mục 20) | Bạn chọn luật **full**: protein train bị loại nếu giống một protein test từ 30% và phủ ít nhất 0,8 cả hai chuỗi (quy ước của dòng 8, đo bằng MMseqs2). Test vẫn là 39 protein có residue dương sau mốc 2023-06-01, gộp chung. Kết quả: train 51, validation 13, test 39 (`dataset_v2/c3_split_mmseqs2_full30.tsv`), mục 19. Giới hạn đo được: 34 trong 39 protein test vẫn có protein train hoặc validation giống từ 30% ở vùng kinase; tỷ lệ residue dương của train (1,4%) thấp hơn test (3,3%) |
| 14 | Bỏ mốc thời gian và lát cắt (2026-11-24, sau khi thấy mọi số đếm trên; **post hoc thứ tư**) | Bạn chọn: dùng toàn bộ dữ liệu cũ, không mốc 2024 và không mốc Boltz-2; nhãn gộp mọi ngày (117 protein, 90.570 residue, 2.597 dương, 2,9%); chia **chỉ theo cụm độ giống** (MMseqs2, luật full 0,30 mặc định); **bỏ hẳn lát cắt** nhãn sau 2023-06-01 mà mình đề xuất giữ làm báo cáo phụ. Hệ quả: không còn tách được ghi nhớ khỏi thông tin thật của Boltz-2; hiệu số của nhánh Boltz-2 chỉ là mô tả. Chưa chạy: cần chép `hits.tsv` đầy đủ từ server, gom cụm, chọn K fold. Chi tiết: `09_dataset_decision.md` mục 13 |

Mặc định mình giữ, chưa hỏi (nói nếu muốn đổi): đơn vị đánh giá là protein (cụm), điểm trung bình theo protein; lọc ligand là danh sách giống thuốc và 10 đến 50 nguyên tử nặng, kiểm ở B3 bằng đáp án cũ. Còn trống: rival giả thuyết của riêng bạn.

## 10. Kết quả B0 và B1 (2026-11-21)

**B1 (đã làm).** RCSB, entry có ít nhất một thành phần không-polymer. Tệp: `dataset_v2/b1_kinase_entries_2026-11-21.tsv` (mã entry, ngày phát hành, UniProt), `dataset_v2/b1_counts_2026-11-21.tsv`; script `tools/b1_universe.py`; log trong `sources/search_log.tsv`.

| Định nghĩa kinase | tất cả | ≤ 2023-06-01 | 2023-06-01 đến 2024-04-03 | > 2024-04-03 |
|---|---|---|---|---|
| EC 2.7.10, 2.7.11, 2.7.12 | 9.971 | 8.000 | 460 | 1.511 |
| Pfam PF00069 hoặc PF07714 | 7.600 | 6.182 | 339 | 1.079 |
| Hợp của hai | 10.027 | 8.038 | 462 | 1.527 |

Vũ trụ (hợp) có **10.027 entry**, 2.222 mã UniProt, phát hành mới nhất 2026-11-18; **sau 2023-06-01 có 1.989 entry** (1.182 UniProt). Pfam chỉ thêm 56 entry so với EC. Dataset cũ có 5.476 entry, khoảng 64% của 8.500 entry kinase có thành phần không-polymer phát hành đến 2024-04-03. Các số này gồm cả ion, đệm và kinase không phải người; **chưa lọc ligand** (đó là B3).

**B0 (một phần).** Đã tải **Kincore-standalone2** (9,6 MB, commit 2023-09-18, không có file LICENSE) vào `third_party/Kincore-standalone2/`; **chưa chạy**. Phát hiện:
1. Có bản mới hơn, **Kincore-standalone3** (GitHub DunbrackLab, cập nhật 2026-07-27, tiêu chí tháng 2/2026, hỗ trợ pixi, không khai báo giấy phép). Nên dùng bản này thay bản 2. **Chưa tải** (nằm ngoài phép đã cho).
2. Cả hai cần `hmmsearch` (HMMER). Máy này không có `hmmsearch` hay conda, và WSL chưa có bản phân phối nào. Chạy cục bộ phải cài WSL (thay đổi hệ thống, cần phép) hoặc chạy ở nơi có Linux.
3. README mẫu của cả hai vẫn gán ion MG là "Allosteric", nên lọc ligand là bắt buộc.

**Đường tắt có thể thay việc chạy chương trình.** Trang Kincore phát hành bảng TSV (chỉ kinase người), cập nhật trong hai ngày qua, theo loại ligand (đã kiểm bằng yêu cầu HEAD, **chưa tải nội dung**): `Human_Allgroups_Allspatials_Alldihedrals_Type3.tab` 115.378 byte; `..._Allosteric.tab` 85.629 byte; `..._ATPlike.tab` 0,6 MB; `..._Type1.tab` 5,2 MB; `..._All.tab` 9,5 MB. Định nghĩa của Kincore: Type 3 chiếm vị trí helix C và không chiếm khe ATP; Allosteric không ở khe ATP hay vị trí helix C. Nếu hai bảng nhỏ (khoảng 200 KB) đã loại ion, việc **đếm III và IV (B5) làm được ngay**, không cần HMMER. **Chưa biết** bảng có loại ion không, có những cột nào, và không có bảng "All" cho kinase không phải người. Cần phép tải hai bảng đó.

## 11. Bảng Kincore của kinase người, đã tải và đếm (2026-11-21)

**Tệp** trong `dataset_v2/kincore_tables/`: `..._Type3.tab` (115.378 byte), `..._Allosteric.tab` (85.629 byte) và `..._All.tab` (9.546.277 byte; SHA-256 `3962d787…`; 11.162 chain; đầy đủ trong log). Script `tools/b5_preview_counts.py` (đối số `All` dùng bảng đầy đủ), `tools/b5_clusters.py`; kết quả `dataset_v2/b5_preview_all_2026-11-21.txt`, `b5_tiers_all.json`, `b5_clusters_2026-11-21.txt`, `old_labels_junk_check.txt`. Nội dung bảng được đọc như dữ liệu bên ngoài, chỉ theo cột. Trong bảng, cả cột `Ligand` lẫn `Ligand_type` được ngăn bằng **dấu phẩy** ("ATP:535,5EA:1001", "ATPlike,Type3"); lần chạy đầu của mình tách theo khoảng trắng và báo sai là "không có chain hỗn hợp", đã sửa và kiểm hồi quy trên hai bảng nhỏ (kết quả không đổi). Hai bảng nhỏ chỉ chứa chain mà mọi ligand cùng một loại (132 chain Type3, 99 chain Allosteric); bảng `All` mới có cả chain hỗn hợp.

**1. Số đếm từ bảng `All` (người): chain có ít nhất một ligand Type3 hoặc Allosteric, ligand không thuộc danh sách ion ngắn (mọi chain đều qua).**

| | Type III (Type3) | Type IV (Allosteric) |
|---|---|---|
| chain (trong đó chain hỗn hợp), entry, protein (UniProt) | 305 (173), 196, 27 | 622 (501), 475, 68 |
| entry, chain, protein: ≤ 2023-06-01 | 163, 246, 24 | 353, 470, 53 |
| entry, chain, protein: 2023-06-01 đến 2024-04-03 | 10, 18, 4 | 34, 40, 11 |
| entry, chain, protein: > 2024-04-03 | 23, 41, 4 | 87, 111, 23 |
| protein có chain sau 2023-06-01 | 6 | 30 |
| "đã có cùng lớp trước" (T-known, xấp xỉ) | 3: EGFR, MAP2K1, RIPK1 | 15: ABL1, ACVR1, AKT1, AURKA, CDK2, CSNK2A1, CSNK2A2, EGFR, MAPK1, MAPK10, MAPK14, MAPK8, MET, PDPK1, PRKAA2 |
| "đã có entry trước, chưa có lớp này" (**T-pocket**, xấp xỉ) | **3: AKT2, MAP4K1, MET** | **14: AKT2, CDK7, DAPK1, FGFR2, FGFR3, GSK3B, KIT, MAP3K14, MAP4K1, MARK3, PRKG1, RIPK1, SRC, VRK1** |
| "chưa có entry nào trước" (T-protein, xấp xỉ) | 0 | 1: PAK2 |

Phân tầng chỉ theo protein (mã UniProt) và loại ligand; tầng theo **pocket** thật cần residue tiếp xúc, tức cần cấu trúc (B2). Bảng gán sẵn nhãn Type3 và Allosteric, nên bước gán nhãn lớp ligand **không cần chạy chương trình HMMER**; residue tiếp xúc thì mình tự tính từ cấu trúc, **theo từng ligand** (cột `Ligand` cho mã ligand và số residue).

**2. Số cụm 30% ước lượng trong từng tầng (không phải MMseqs2).** `tools/b5_clusters.py`: căn chỉnh cục bộ Smith–Waterman (BLOSUM62, phạt gap tuyến tính), nối hai protein khi identity ≥ 0,30, cụm là thành phần liên thông (nên mỗi số là cận dưới của quy tắc đó). Hai quy tắc phủ để chặn hai đầu:

| Lớp, nhóm | số protein | cụm, quy tắc **chặt** (phủ ≥ 0,8 cả hai chuỗi, như MMseqs2 mặc định) | cụm, quy tắc **lỏng** (≥ 150 cột căn chỉnh, tức nửa miền xúc tác) |
|---|---|---|---|
| III, T-pocket | 3 | 3 | 3 |
| III, T-pocket + T-known | 6 | 6 | 2 |
| IV, T-pocket | 14 | **12** | **2** |
| IV, T-known | 15 | 9 | 1 |
| IV, T-pocket + T-known | 29 | 19 | 2 |

Quy tắc lỏng gộp gần như cả kinome thành 1 đến 2 cụm vì mọi kinase chia sẻ miền xúc tác (đúng như ghi chú cũ trong log lưu trữ: cắt 30% trong tập chỉ có kinase gần như gộp hết). Quy tắc chặt phụ thuộc chiều dài đầy đủ và độ phủ. **Số protein độc lập vì thế phụ thuộc vào định nghĩa "cụm", mà định nghĩa này chưa được chốt cho đề tài mới.**

**3. Quy tắc đi tiếp ở mục 9 (≥ 10 protein độc lập mỗi lớp ở tầng chính T-pocket).**
- **Type III:** 3 protein (3 cụm theo cả hai quy tắc): **dưới ngưỡng**, không phụ thuộc quy tắc cụm. Gộp cả T-known cũng chỉ 6 protein.
- **Type IV:** 14 protein theo mã UniProt; 12 cụm theo quy tắc chặt (đạt), 2 cụm theo quy tắc lỏng (không đạt). **Chưa quyết được** cho tới khi chốt định nghĩa "độc lập".
- Bảng ở đây chỉ gồm kinase người (kinase không phải người ở phần 6); tầng T-pocket mới xấp xỉ theo protein và loại ligand, chưa theo pocket.
- Ngưỡng 10 do bạn đặt trước khi đếm; mọi thay đổi ngưỡng bây giờ là thay đổi sau khi thấy số (post hoc) và nên được ghi như vậy.

**4. Kiểm bộ gán nhãn (B4), với Kincore làm bộ gán nhãn.** Mọi chain III và IV của người trong dataset cũ đều được bảng đầy đủ gán cùng loại: Type III **263 trên 263**, Type IV **479 trên 479**, không chain nào chỉ có ở cũ. Bảng có thêm chain mà dữ liệu cũ không có: Type III 42 (41 phát hành sau 2024-04-03, nên không thể có ở dữ liệu cũ; 1 còn lại cần xem), Type IV 143 (111 sau 2024-04-03; **32 phát hành trước đó mà dữ liệu cũ không có, nguyên nhân chưa biết**). Nhãn cũ không dựa vào ion: 0 trên 294 dòng Type III và 1 trên 675 dòng ALLO có ligand cùng loại chỉ gồm ion hay chất đệm. Lưu ý B4 so với **bảng của Kincore**, không phải với chương trình mình tự chạy (chưa chạy được ở đây).

**5. Chưa biết.** Cụm 30% thật (MMseqs2; server có `mmseqs.exe`). Tầng theo pocket thật. Lý do 32 chain Type IV nói trên. Kích thước B2: 835 entry (người và không phải người) chứa ligand Type3 hoặc Allosteric, ước khoảng 166 MB dạng `.cif.gz` (mẫu ngẫu nhiên 20 tệp bằng HEAD, trung bình 198 KB, lớn nhất 660 KB).

**6. Thêm kinase không phải người (2026-11-21).** Tệp `Nonhuman_Allgroups_Allspatials_Alldihedrals_All.tab` (1.737.187 byte, SHA-256 `25e2d2cf…`, 1.999 chain). Lệnh `python -I -X utf8 b5_preview_counts.py AllNH` và `b5_clusters.py allnh`; kết quả `dataset_v2/b5_preview_allnh_2026-11-21.txt`, `b5_tiers_allnh.json`, `b5_clusters_allnh_2026-11-21.txt`. Gộp người và không phải người:

| | Type III | Type IV |
|---|---|---|
| chain (hỗn hợp), entry, protein | 335 (186), 225, 31 | 819 (621), 633, 104 |
| entry: ≤ 2023-06-01 / 2023-06 đến 2024-04 / > 2024-04-03 | 190 / 12 / 23 | 468 / 38 / 116 |
| protein có chain sau 2023-06-01 | 8 | 37 |
| T-known | 4 (EGFR, MAP2K1, MAPK14, RIPK1) | 17 |
| **T-pocket** | **3 (AKT2, MAP4K1, MET)** | **15** (14 của người và CKA1) |
| T-protein | 1 (DSOR1, ruồi giấm) | 5 (CK2024380, PAK2, RIPK, RTKC8, TCUR0376) |
| cụm ước lượng, T-pocket: chặt / lỏng | **3** / 3 | **13** / 2 |
| cụm ước lượng, T-pocket + T-known: chặt / lỏng | 7 / 2 | 20 / 2 |
| cụm ước lượng, cả ba tầng: chặt | 7 | 25 |

Đối chiếu nhãn cũ (mọi loài): Type III **293 trên 293**, Type IV **621 trên 621** chain cũ có cùng loại trong bảng, không chain nào chỉ có ở cũ; bảng có thêm Type III 42 chain (41 sau 2024-04-03), Type IV 198 chain (141 sau 2024-04-03; 57 phát hành trước đó mà dữ liệu cũ không có, nguyên nhân chưa biết). Có 10 entry Type IV không nằm trong vũ trụ B1 (ví dụ 3OHT, 3Q6U, 4O1O); chưa rõ vì sao.

**7. Theo quy tắc đã chốt** (≥ 10 protein độc lập mỗi lớp ở T-pocket; cụm chặt theo chiều dài đầy đủ): Type IV **đạt theo ước lượng** (13 cụm; số thật đo bằng MMseqs2; 13 còn có thể giảm khi kiểm pocket thật); Type III **không đạt** (3 cụm), kể cả khi gộp mọi protein có chain sau cutoff (7 cụm). Mở rộng sang kinase không phải người **không đổi** kết luận cho Type III. Các số là xấp xỉ theo protein và loại ligand, chưa theo pocket.

**Đã quyết** (mục 9, dòng 9 và 10): Type III giữ quy tắc, chỉ huấn luyện Type IV; được phép tải cấu trúc B2 cho 835 entry.

## 12. B2: tải cấu trúc (xong, 2026-11-21)

Đã tải **835 trên 835** entry có ligand Type3 hoặc Allosteric (người và không phải người) từ RCSB, dạng `.cif.gz`, vào `dataset_v2/structures/` (thư mục riêng; không chạy mã trong đó). Tổng **162.524.903 byte (163 MB)**, trung bình 195 KB mỗi tệp, ước lượng trước là 166 MB; không lỗi nào. Mỗi tệp được kiểm khi tải (giải nén được, bắt đầu bằng `data_`) và kiểm lại sau đó: số tệp trên đĩa bằng số dòng `ok` trong `dataset_v2/structures_manifest.tsv` (id, byte, SHA-256), 0 tệp sai SHA-256, kích thước hay tiêu đề. Script `tools/b2_fetch_structures.py`.

Bước tiếp theo trong thiết kế là B3: tính residue trong 4 Å của **từng ligand** Type3 hoặc Allosteric để ra nhãn 0/1, thử trước trên chain `3DV3A` (MEK1, Type III, 16 residue có nhãn 1 ở dữ liệu cũ). **Chưa làm.**

## 13. B3, bước 4: nhãn residue theo từng ligand (xong, 2026-11-21)

Script `tools/b3_labels.py`; kết quả `dataset_v2/b3_ligand_contacts.tsv` (một dòng mỗi cặp chain và ligand, cột `contacts` là các số residue) và `dataset_v2/b3_validation_2026-11-21.txt`. Quy tắc: residue dương khi có một nguyên tử nặng cách một nguyên tử nặng của **chính ligand đó** không quá 4,0 Å (chain protein, mô hình đầu tiên, bỏ hydro; số residue là số của tác giả).

**Hai chi tiết kỹ thuật phải xử lý để khớp dữ liệu cũ:**
1. Kincore **cộng thêm 60000** vào số residue của nhiều ligand (ví dụ `WO4:60400` là residue 400, `MRA:69000` là residue 9000). Code thử số như ghi, rồi trừ 60000. Không xử lý thì 26% dòng ligand bị coi là "không tìm thấy" và ví dụ MEK1 ra 0 residue.
2. **Alt-loc (vị trí nguyên tử thay thế): chọn vị trí có độ chiếm chỗ (occupancy) cao nhất trên từng nguyên tử.** Ba cách chọn được thử với nhãn cũ: alt-loc đầu tiên của entry khớp 287/293 (III) và 604/621 (IV) chain; alt-loc đầu tiên của từng residue khớp 287 và 612; **độ chiếm chỗ cao nhất khớp 291 và 621**; giữ mọi alt-loc chỉ khớp 280 và 569. Quy tắc đã chọn là cách thứ ba (mặc định của script).

**Kiểm tra bằng nhãn cũ (chain-level, cùng mã chain, cùng lớp):**

| | chain cũ | có nhãn mới | trùng hệt tập residue | khác |
|---|---|---|---|---|
| Type III | 293 | 293 | **291 (99,3%)** | 2 chain (`5KMNA`, `5KMLA`) mà nhãn mới có thêm đúng một residue mang số 0, dữ liệu cũ không có residue số 0 |
| Type IV | 621 | 621 | **621 (100%)** | 0 |

**Ví dụ MEK1 `3DV3A`, Type III: 16 residue mới = 16 residue cũ, trùng hệt.** Nghĩa là quy tắc 4 Å và cách tìm ligand tái tạo đúng cách làm của dữ liệu cũ trên mọi chain cũ có nhãn. Có thêm nhãn mới cho 42 chain Type III và 192 chain Type IV mà dữ liệu cũ không có (phần lớn là cấu trúc phát hành sau 2024-04-03).

**Thống kê nhãn mới** (1.484 dòng ligand trong 1.129 chain, 835 entry, 667 mã ligand khác nhau):
- Tìm thấy ligand ở 1.478 dòng (99,6%), **6 dòng không tìm thấy**: `3Q6UA` và `4IWDA` (ligand `AME`, số 50001), `7C2WA` đến `7C2WD` (ligand `YTH`, số 345).
- Type III: 335 dòng ligand, mỗi ligand chạm trung vị 16 residue (nhỏ nhất 6, lớn nhất 22), không dòng nào có 0 residue.
- Type IV: 1.143 dòng ligand, trung vị 7 residue (0 đến 25); **7 dòng có 0 residue** chạm.
- Alt-loc: quy tắc "mọi alt-loc" sẽ thêm residue ở 90 trong 1.478 dòng ligand; đây là độ nhạy của nhãn với cách chọn.

**Điều cần cẩn thận ở bước sau: chưa lọc ligand.** 222 trên 1.143 dòng ligand Type IV (19%) có **dưới 10 nguyên tử nặng** (mảnh ligand và phụ gia, ví dụ `PDO`, `WO4`, các mảnh `XGS`, `BYZ`); với Type III chỉ 6 trên 335 (2%). Nếu áp quy tắc mặc định "10 đến 50 nguyên tử nặng": còn 698 trên 813 chain Type IV (86%) và 328 trên 335 chain Type III. **Chưa biết** bộ lọc làm đổi bao nhiêu protein ở tầng chính (số 13 cụm của Type IV được đếm khi chưa lọc ligand); đó là phép đo kế tiếp.

**Chưa làm:** lọc ligand; gộp theo protein (một dòng một protein); tính lại số protein ở tầng chính sau khi lọc; chia train, validation, test.

## 14. Bộ lọc ligand và đếm lại (2026-11-21)

Script `tools/b3_filter_recount.py` (và `tools/b5_clusters.py filtered`); kết quả `dataset_v2/b3_filter_recount_2026-11-21.txt`, `b5_tiers_filtered.json`, `b5_clusters_filtered_2026-11-21.txt`.

**Bộ lọc (mặc định ở mục 4, bạn không đổi):** giữ dòng ligand khi đã tìm thấy, có **10 đến 50 nguyên tử nặng**, mã không thuộc danh sách ion và phụ gia ngắn, và chạm ít nhất một residue. Một chain thuộc lớp III hoặc IV nếu có ít nhất một ligand được giữ của lớp đó. Giữ 1.224 trên 1.478 dòng ligand đã tìm thấy. Ngày phát hành đọc từ chính tệp cấu trúc (khớp danh sách B1 ở mọi entry có mặt ở cả hai).

| | Type III trước lọc → sau lọc | Type IV trước lọc → sau lọc |
|---|---|---|
| chain, entry, protein | 335, 225, 31 → **328, 218, 29** | 813, 630, 104 → **698, 567, 86** |
| entry ≤ 2023-06-01 | 190 → 184 | 476 → 438 |
| entry 2023-06 đến 2024-04 | 12 → 11 | 38 → 34 |
| entry > 2024-04-03 | 23 → 23 | 116 → 95 |
| protein có chain sau 2023-06-01 | 8 → 8 | 37 → 29 |
| "đã có cùng lớp trước" | 4 → 4 | 16 → 15 |
| **"pocket mới trên kinase quen" (tầng chính)** | **3 → 3** (AKT2, MAP4K1, MET) | **16 → 11** (AKT2, CDK7, CKA1, FGFR2, GSK3B, KIT, MAP3K14, MAP4K1, MET, PRKG1, SRC) |
| "chưa có entry nào trước" | 1 → 1 (DSOR1) | 5 → 3 (CK2024380, RTKC8, TCUR0376) |

Năm protein rơi khỏi tầng chính của Type IV vì ligand Type IV sau cutoff của chúng chỉ là mảnh nhỏ: DAPK1, FGFR3, MARK3, RIPK1, VRK1. Số "trước lọc" ở bảng này hơi khác số ở mục 11 (Type IV 16 thay vì 15 protein ở tầng chính) vì đây tính theo từng dòng ligand đã tìm thấy: MET trước kia được xếp "đã có cùng lớp" do một chain có residue biến đổi trong chuỗi (xem dưới) bị tính như ligand.

**Số cụm ước lượng (cụm chặt, phủ ≥ 0,8 cả hai chuỗi, như đã chốt; không phải MMseqs2):**

| Tầng chính (pocket mới trên kinase quen) | protein | cụm chặt | cụm lỏng |
|---|---|---|---|
| Type III | 3 | **3** | 3 |
| Type IV | 11 | **10** | 1 |

Độ nhạy của số 10 (Type IV, tầng chính): 10 cụm khi ngưỡng identity là 0,25, 0,30 và 0,35; 11 cụm khi 0,40. Chỉ có một cặp bị gộp ở 0,30: GSK3B và CDK7 (identity 0,38, phủ 0,80). **Số 10 đứng vững nhờ điều kiện phủ chiều dài đầy đủ, không nhờ các protein khác nhau ở miền xúc tác:** KIT và FGFR2 giống nhau 52% ở đoạn miền xúc tác căn chỉnh được (phủ chỉ 0,18 chiều dài), MET–KIT 41%, KIT–SRC 40%, SRC–FGFR2 38%, mà vẫn được tính là độc lập theo định nghĩa đã chọn.

**Mức 1 (chỉ lọc theo số nguyên tử) chưa loại phụ gia, nên con số 11 protein và 10 cụm của Type IV ở đây không dùng để kết luận.** Khi xem tên hóa học của các ligand giữ lại, 4 trong 11 protein đó chỉ có ligand là polyethylene glycol (phụ gia kết tinh). Kết luận đã được sửa ở mục 15.

**Sáu dòng ligand "không tìm thấy" ở mục 13** là residue biến đổi nằm **trong chuỗi protein** (HETATM có số thứ tự trong polymer), không phải thuốc tự do: `AME` ở vị trí 1047 của `3Q6UA` và `4IWDA`, `YTH` ở vị trí 345 của `7C2WA` đến `7C2WD`. Bỏ chúng đi là đúng với định nghĩa ligand tự do; chúng không ở trong bộ lọc 10 đến 50 nguyên tử.

**Chưa làm:** gộp theo protein (một dòng một protein), chia train, validation, test, đo số cụm bằng MMseqs2, xem số pocket thật ở tầng chính.

## 15. Lọc theo bản chất hóa học: kết luận về quy tắc 10 protein được sửa (2026-11-21)

**Vì sao.** Sau mức 1, mình liệt kê ligand đang giữ từng protein ở tầng chính của Type IV (tra tên và công thức từ RCSB). Bốn protein chỉ có ligand Type IV là **polyethylene glycol, phụ gia kết tinh**: MET (`12P`, `15P`), GSK3B (`PG6`), CDK7 (`PE3`), MAP3K14 (`PE8`). FGFR2 chỉ có glutathione (`GSH`), CKA1 chỉ có inositol hexakisphosphate (`IHP`); PRKG1 có cGMP (`PCG`) nhưng cũng có ba ligand giống thuốc (`EX6`, `EXZ`, `EZJ`). Bộ lọc theo số nguyên tử để lọt các chất này vì PEG có 10 đến 50 nguyên tử nặng.

**Cách làm.** `tools/b3_chem.py`: lấy tên và công thức của 583 mã ligand qua được mức 1 (RCSB chem-comp API, một lệnh gọi mỗi mã, có lưu đệm) rồi xếp loại bằng quy tắc nêu rõ trong file: **phụ gia** (12 mã: họ PEG, đệm `BTB`...), **chất tự nhiên** (8 mã: `ADN`, `ADP`, `AMP`, `ATP`, `GSH`, `IHP`, `PCG`, `U5P`), **còn lại** (563 mã, coi là giống thuốc). Đây là xấp xỉ theo tên; `b3_filter_recount.py` in danh sách ligand còn lại của từng protein ở tầng chính để kiểm bằng mắt (`dataset_v2/b3_filter_recount_L2_*.txt`, `..._L3_*.txt`). Ba mức: **L1** chỉ lọc theo số nguyên tử; **L2** loại thêm phụ gia; **L3** loại thêm chất tự nhiên (cGMP, glutathione, IHP, nucleotide).

| | L1 | L2 (loại phụ gia) | L3 (loại phụ gia và chất tự nhiên) |
|---|---|---|---|
| **Type IV**: chain, entry, protein | 698, 567, 86 | 673, 545, 76 | 645, 526, 71 |
| protein có chain sau 2023-06-01 | 29 | 23 | 20 |
| "đã có cùng lớp trước" | 15 | 14 | 13 |
| **tầng chính: protein** | 11 | **7**: AKT2, CKA1, FGFR2, KIT, MAP4K1, PRKG1, SRC | **5**: AKT2, KIT, MAP4K1, PRKG1, SRC |
| tầng chính: số cụm ước lượng (chặt) | 10 | **7** | **5** |
| tầng chính + "đã có cùng lớp": protein / cụm chặt | 26 / 15 | 21 / 12 | 18 / 11 |
| **Type III**: chain, entry, protein | 328, 218, 29 | 327, 217, 28 | 327, 217, 28 |
| **tầng chính: protein (cụm)** | **3 (3)**: AKT2, MAP4K1, MET | **3 (3)** | **3 (3)** |
| tầng chính + "đã có cùng lớp": protein / cụm | 7 / 7 | 7 / 7 | 7 / 7 |

Ligand giữ ba protein của tầng chính Type III đều giống thuốc (MET: `W40`, `W49`, `W3R`, `W3N`...; AKT2: `K06`; MAP4K1: `A1BWC`), nên Type III không đổi.

**Theo quy tắc đã chốt (≥ 10 protein độc lập mỗi lớp ở tầng chính: pocket mới trên kinase quen):** **cả hai lớp đều dưới ngưỡng**: Type IV 7 (L2) hoặc 5 (L3), Type III 3. Số cụm không thể vượt số protein, nên không thể đạt 10 dù đo lại bằng MMseqs2. Kết luận này **thay thế** câu "Type IV đạt" ở mục 11 (13 cụm), mục 14 (10 cụm) và Q&A 8.13, 8.14, 8.17: các số đó được đếm khi còn tính phụ gia PEG là ligand Type IV. Theo quy tắc bạn đặt trước khi đếm, dưới ngưỡng thì không huấn luyện, chỉ báo dataset và số đếm.

**Số nào đạt nếu mở rộng tầng.** Nếu tầng gồm cả "đã có cùng lớp trước" (kinase quen, pocket mới **hoặc** ligand mới), Type IV có 18 đến 21 protein, 11 đến 12 cụm chặt (≥ 10). Nhưng đó là một tuyên bố khác với tuyên bố bạn chọn (pocket mới trên kinase quen), và việc đổi bây giờ là đổi sau khi thấy số (post hoc).

**Các hướng có thể chọn** (quyết định của bạn; mình chưa chọn):
1. **Theo đúng quy tắc:** không huấn luyện; giao dataset, số đếm và các bảng này. Trung thực nhất, nhưng không có mô hình.
2. **Mở rộng tầng cho Type IV** thành kinase quen (pocket mới hoặc ligand mới): đủ ngưỡng, ghi rõ là thay đổi sau khi thấy số, và đổi câu hỏi nghiên cứu.
3. **Gộp III và IV** thành một lớp allosteric: protein ở tầng chính là AKT2, MAP4K1, MET, KIT, PRKG1, SRC (cộng CKA1 và FGFR2 nếu giữ chất tự nhiên) = 6 đến 8 protein, vẫn dưới 10.
4. **Đổi cách đánh giá:** thay vì chỉ dùng tầng sau cutoff, đánh giá bằng "bỏ ra từng nhóm protein" trên mọi protein (Type IV có 71 đến 76 protein), còn các protein sau cutoff báo riêng như một lớp; đổi thiết kế đánh giá, vì đặc trưng Boltz của protein trước cutoff có thể là trí nhớ.
Cũng cần chọn **mức L2 hay L3** (cGMP, inositol hexakisphosphate, glutathione có tính là "ligand allosteric" không).

**Chưa làm:** gộp theo protein, chia train/validation/test, đo số cụm bằng MMseqs2, xem số pocket thật.

## 16. Số đếm trên toàn bộ tập và thiết kế đánh giá theo thời gian (2026-11-24)

**Mục tiêu bạn nêu.** Một mô hình tìm chỗ có thể gắn ligand ngoài khe ATP (Type III và IV) trên mọi protein kinase, kể cả chỗ chưa có thuốc nhắm tới. Cách đánh giá bạn chọn: **theo thời gian** (dòng 11 của mục 9). Đầu vào của mô hình là **protein** (chuỗi, đặc trưng Boltz-2 tùy chọn), không có thuốc nào là đầu vào; thuốc chỉ tạo nhãn 0/1. Nhãn 0 gồm cả "chưa có ai thấy thuốc gắn".

**Đo** (`tools/b6_whole_set.py`, `dataset_v2/b6_whole_set_2026-11-24.txt`): mọi protein còn ligand giữ lại sau bộ lọc, mọi ngày phát hành; cụm 30% ước lượng bằng bộ so trình tự riêng của `b5_clusters.py` (nối đơn, **cận dưới** của số cụm, chưa phải MMseqs2). Luật chặt: giống ≥ 30% và phủ ≥ 0,8 cả hai chuỗi (dòng 8 của mục 9). Luật lỏng: giống ≥ 30% trên ≥ 150 vị trí.

| | chain | protein | cụm chặt | nhóm lớn nhất (chặt) | protein đứng một mình | cụm lỏng |
|---|---|---|---|---|---|---|
| Type IV, L2 | 673 | 76 | **52** | 11, 3, 3, 3, 3 | 41 | 2 |
| Type IV, L3 | 645 | 71 | **49** | 10, 3, 3, 3, 2 | 38 | 3 |
| Type III (L2 = L3) | 327 | 28 | **22** | 4, 3, 2, 1, 1 | 19 | 1 |
| III hoặc IV, L2 | 981 | 92 | 61 | 11, 4, 3, 3, 3 | 46 | 2 |
| III hoặc IV, L3 | 954 | 87 | 58 | 10, 4, 3, 3, 3 | 43 | 3 |

12 protein có cả hai lớp (L2 và L3). Một accession (A9UJZ9, p38α của cá hồi trong 3OHT) là entry rỗng trong UniProt; chuỗi 389 residue lấy từ chính file cấu trúc.

**Đọc.** Theo định nghĩa "độc lập" đã chốt (dòng 8), toàn bộ tập có 52 (hoặc 49) nhóm Type IV và 22 nhóm Type III, nên đủ đơn vị để đánh giá bằng bỏ ra từng nhóm (khác với tầng chính sau 2023-06-01, chỉ có 7 hoặc 5 và 3 protein). Nhưng luật lỏng gộp cả tập thành 1 đến 3 cụm vì nối đơn xâu các domain kinase thành một họ: "độc lập" ở mức chuỗi đầy đủ **không** có nghĩa là domain kinase khác protein đã học (KIT và FGFR2 giống 52% trong vùng domain mà vẫn là hai nhóm). Số ước lượng này cũng chưa phải số của MMseqs2.

**Thiết kế đánh giá, cách B theo thời gian (chưa chạy, chưa có điểm nào):**
1. Đơn vị là protein; gộp mọi cấu trúc, chain và thuốc của protein, đổi số residue về số UniProt (chưa làm).
2. Mốc 2023-06-01 (Boltz-2 đã thấy cấu trúc phát hành trước ngày đó). **Phần train và validation:** nhãn từ cấu trúc phát hành trước hoặc đúng mốc, sau khi loại protein giống một protein test (mục 19, 20). **Phần test:** nhãn từ cấu trúc phát hành sau mốc, giấu kín; protein test là protein có ligand của lớp này phát hành sau mốc.
3. **Test gộp chung** (bạn chọn, 2026-11-24): mọi protein có residue dương sau mốc nằm trong một test, một điểm trung bình; không báo tách theo nhóm. Bảng vẫn ghi nhóm của từng protein (pocket mới trên kinase quen, đã có lớp này trước mốc, kinase hoàn toàn mới) để tra lại.
4. Điểm: AUPR, AUROC và điểm ở ngưỡng chọn trên validation, tính theo protein rồi lấy trung bình (các dòng 1 đến 8 của mục 9). Độ giống ở vùng kinase giữa protein test và protein train hoặc validation gần nhất được đo ở mục 19, không dùng để lọc hay tách điểm.
5. Giới hạn: chỗ chưa có thuốc được ghi 0, nên mô hình tìm đúng một chỗ mới vẫn bị tính sai; chỉ cấu trúc xác định sau này mới xác nhận. Số protein test chỉ vài chục (mục 17).

**Kiểm pocket thật của tầng chính** (làm tay, chưa lưu thành script, cần chạy lại trước khi trích): AKT2 không phải pocket mới (AKT1 giống AKT2 82% đã có thuốc Type IV từ 2010, residue chạm gần trùng: khoảng 80, 84, 271 đến 274, 291 đến 293); SRC là pocket mới (cấu trúc Src gà 2QLQ, Type IV duy nhất trước 2023, chạm residue 483 đến 489, một vùng khác với thuốc mới của SRC người); CKA1, KIT, FGFR2, PRKG1 và MAP4K1 chưa so (kinase họ hàng gần nhất có Type IV giống 43 đến 74%). Nên số pocket thật sự mới nhiều nhất là 6 (L2) hoặc 4 (L3).

**Chưa làm:** gộp theo protein, chia phần, MMseqs2 trên server, độ giống domain với protein học gần nhất, M3 (chi phí Boltz-2), bất kỳ lần chạy Boltz-2 hay huấn luyện nào; chọn L2 hay L3.

## 17. Ligand Type III/IV có thật sự ngoài khe ATP không, và bỏ bộ lọc ligand (2026-11-24)

Hai câu hỏi của bạn sau khi chọn cách B. Script: `tools/b7_atp_overlap.py`; kết quả `dataset_v2/b7_atp_overlap_2026-11-24.txt`, `b7_atp_overlap_rows.tsv`.

**Câu 1: sao biết một ligand không nằm ở khe ATP?** Mình không biết trực tiếp; Kincore suy ra bằng khoảng cách (`third_party/Kincore-standalone2/modules/classify_ligands.py`, dòng 202 đến 206): **Allosteric** = cách xương sống vùng hinge ≥ 6,5 Å **và** cách chuỗi bên Glu của helix αC (Glu4) ≥ 6,5 Å; **Type3** = cách hinge ≥ 6 Å và chạm ≥ 3 residue của túi sau (back pocket). Ligand còn lại (gần hinge) là Type1, 1.5, 2. Đây là luật theo khoảng cách tới hai điểm, không phải bản đồ khe ATP: một ligand ở đầu phosphate của khe ATP (xa hinge) có thể lọt qua. README của chính Kincore có ví dụ ion Mg đi kèm ADP bị gán "Allosteric".

Kiểm bằng dữ liệu của mình: 767 chain có **cả** ligand khe ATP (Type1, 1.5, 2, ATPlike) **lẫn** ligand Type3/Allosteric. Lấy các residue trong 4 Å của ligand khe ATP, rồi xem ligand III/IV chung bao nhiêu residue với chúng (1.039 ligand):

| lớp | loại ligand | số ligand | chung ≥ 1 residue | chung ≥ 50% | trung vị phần chung |
|---|---|---|---|---|---|
| III | giống thuốc (10 đến 50 nguyên tử) | 166 | 164 (99%) | 0 | 0,25 |
| IV | giống thuốc | 609 | 44 (7%) | 2 | 0,00 |
| IV | nhỏ (dưới 10 nguyên tử) | 193 | 21 (11%) | 9 (5%) | 0,00 |
| IV | phụ gia họ PEG | 27 | 3 (11%) | 0 | 0,00 |
| IV | chất tự nhiên (ADP, cGMP...) | 21 | 2 (10%) | 0 | 0,00 |
| IV | lớn (trên 50 nguyên tử) | 17 | 0 | 0 | 0,00 |

Đọc: Type IV hầu như không chung residue với ligand khe ATP; mã hay chung ≥ nửa residue nhất là BEF (beryllium fluoride, 2 ligand). Type III gần như luôn chung vài residue (túi sát khe ATP) nhưng không bao giờ chung quá nửa, đúng với định nghĩa túi nằm cạnh khe ATP. **Giới hạn:** chỉ kiểm được ở 767 trong 1.129 chain, còn 362 chain không có ligand khe ATP đi kèm nên không kiểm được cách này; và tập residue khe ATP chỉ gồm chỗ ligand khe ATP *của chain đó* chạm, nên số chung là cận dưới.

**Câu 2: bỏ bộ lọc ligand, một nhãn chung "residue có ligand hay không" ngoài khe ATP.** Đã tính nhãn đó (V0): mọi ligand Kincore xếp Type3 hoặc Allosteric, mọi loại hóa học, hai lớp gộp (và tách để so). V1 là V0 bỏ các ligand chung ≥ 1 residue với ligand khe ATP (làm Type III mất gần nửa vì túi III vốn sát khe ATP, nên V1 không phải bộ lọc tốt cho III). V2 là bộ lọc giống thuốc cũ (L2). Cắt theo thời gian, mốc 2023-06-01:

| nhãn | chain | protein | protein có chain sau mốc | đã có lớp trước | **pocket mới trên kinase quen** | kinase mới |
|---|---|---|---|---|---|---|
| V0 gộp III hoặc IV | 1.121 | 117 | 39 | 18 | **15** | 6 |
| V0 Type IV | 811 | 104 | 37 | 16 | 16 | 5 |
| V0 Type III | 335 | 31 | 8 | 4 | 3 | 1 |
| V1 gộp | 931 | 103 | 37 | 17 | 14 | 6 |
| V2 gộp (giống thuốc, L2) | 981 | 92 | 28 | 17 | **8** | 3 |
| V2 Type IV | 673 | 76 | 23 | 14 | 7 | 2 |
| V2 Type III | 327 | 28 | 8 | 4 | 3 | 1 |

Bỏ bộ lọc đưa nhóm "pocket mới trên kinase quen" từ 8 lên 15 protein (gộp). **Bảy protein thêm** (CDK7, DAPK1, FGFR3, GSK3B, MAP3K14, MARK3, VRK1) mỗi protein chỉ dựa trên **một** cấu trúc sau mốc có một phụ gia hoặc mảnh nhỏ chạm 1 đến 10 residue: PEG (`PE3`, `PG6`, `PE8`), boric acid (`BO3`), malate (`MLT`), benzoate (`BEZ`), acetonitrile (`ACN`), `GG0` (9 nguyên tử). Vậy ngưỡng 10 đạt được, nhưng bằng nhãn "chạm bất kỳ chất nào ở ngoài khe ATP", gồm cả phụ gia kết tinh; chất kết tinh có thể nằm ở chỗ tiếp xúc giữa các phân tử trong tinh thể, nên một nhãn dương cho biết "một phân tử đã nằm ở đây trong tinh thể", chưa cho biết "chỗ này thành túi thuốc". Đổi nhãn sau khi quy tắc 10 protein không đạt là thay đổi post hoc và phải ghi như vậy khi báo kết quả.

**Chưa làm và cần bạn chọn:** (a) giữ nhãn giống thuốc (V2) hay bỏ bộ lọc (V0), hay một nhãn ở giữa; (b) nếu muốn "ngoài khe ATP" ở mức residue (bỏ residue thuộc khe ATP thay vì bỏ cả ligand) thì cần danh sách residue khe ATP của từng protein; chỉ lấy được từ chain có ligand khe ATP đi kèm, chưa làm; (c) số cụm 30% của nhóm pocket mới (V0) chưa đo, nhưng không thể vượt số protein (15).

**Chọn nhãn: bỏ bộ lọc (V0), 2026-11-24.** Residue = 1 nếu trong 4 Å của bất kỳ ligand nào Kincore xếp Type3 hoặc Allosteric, mọi loại hóa học, hai lớp gộp một nhãn. Tầng theo thời gian (mốc 2023-06-01) và số cụm 30% ước lượng (`tools/b8_v2_tier_clusters.py V0|V2`, `dataset_v2/b8_tier_clusters_V0_2026-11-24.txt` và `..._V2_...`; so trình tự riêng, nối đơn, cận dưới; không phải MMseqs2):

| nhãn | nhóm | protein | cụm chặt | cụm lỏng |
|---|---|---|---|---|
| V0 gộp | **pocket mới trên kinase quen** | 15 | **13** | 2 |
| V0 gộp | đã có lớp trước mốc | 18 | 11 | 1 |
| V0 gộp | kinase hoàn toàn mới | 6 | 6 | 6 |
| V0 gộp | pocket mới + đã có lớp trước | 33 | 21 | 2 |
| V2 gộp (giống thuốc) | pocket mới trên kinase quen | 8 | 8 | 3 |
| V2 gộp | đã có lớp trước mốc | 17 | 10 | 1 |
| V2 gộp | kinase hoàn toàn mới | 3 | 3 | 3 |
| V2 gộp | pocket mới + đã có lớp trước | 25 | 16 | 1 |

Tách lớp với V0: Type IV nhóm pocket mới 16 protein, 14 cụm chặt; Type III 3 protein, 3 cụm.

**Đọc.** Với V0, nhóm test chính có 15 protein và ít nhất 13 cụm chặt, nên **đạt ngưỡng ≥ 10** (theo ước lượng; 13 là cận dưới vì nối đơn, 15 là cận trên; chưa đo bằng MMseqs2). Với V2 nhóm này chỉ có 8, không đạt, nên việc đạt ngưỡng đến sau khi bỏ bộ lọc: đó là thay đổi **post hoc**. Bảy protein thêm (CDK7, DAPK1, FGFR3, GSK3B, MAP3K14, MARK3, VRK1) mỗi protein dựa trên một cấu trúc với một phụ gia hoặc mảnh nhỏ. Theo luật lỏng (giống ≥ 30% trên ≥ 150 vị trí), nhóm chính chỉ còn 2 cụm: "độc lập" ở đây chỉ nghĩa là chuỗi đầy đủ khác nhau (mục 16).

## 18. Gộp theo protein, số residue theo UniProt (xong, 2026-11-24)

Script `tools/c1_merge_by_protein.py`; bảng `dataset_v2/c1_protein_labels.tsv` (117 dòng), báo cáo kiểm `dataset_v2/c1_validation_2026-11-24.txt`.

**Cách làm.** Mỗi residue chạm ligand trong `b3_ligand_contacts.tsv` (1.471 dòng ligand có ít nhất một residue chạm, 831 cấu trúc, 1.121 chain, nhãn V0 của dòng 12) có số do tác giả cấu trúc đặt (`auth_seq_id`). Đổi sang số UniProt qua `label_seq_id` và bảng căn trình tự mà chính file mmCIF ghi (`_struct_ref_seq`: đoạn trong cấu trúc ↔ đoạn trong UniProt, chỉ dùng hàng đúng accession và đúng chain, đoạn không có gap). Kiểm cho **từng chain**: loại residue của cấu trúc phải trùng residue UniProt ở vị trí đã đổi (đổi lệch thì chỉ trùng khoảng 6%). Nếu bảng của tác giả cho độ trùng dưới 0,9 (căn có gap, lệch số, accession không được liệt kê) thì căn chain với chuỗi UniProt bằng căn cục bộ (BLOSUM62, gap tuyến tính -6, bộ căn của `b5_clusters.py`); nếu vẫn dưới 0,9 thì bỏ chain đó. Mỗi protein một dòng, gộp mọi cấu trúc, chain và ligand; residue dương tách theo ngày phát hành so với mốc 2023-06-01: `pos_pre` (cấu trúc đến hết mốc, phần train), `pos_post` (sau mốc, đáp án test), `pos_post_drug` (sau mốc, chỉ ligand giống thuốc, cho báo cáo tách ở mục 17), `pos_post_new` (= `pos_post` trừ `pos_pre`).

**Kết quả.**
- 13.912 residue chạm (đếm theo dòng ligand), **13.900 đổi được** sang số UniProt, 12 không đổi được (0,09%).
- 1.121 chain: 1.059 dùng bảng của tác giả, **60 phải căn lại** (bảng của tác giả lệch số hoặc có gap, ví dụ 4G5J EGFR, 3SLS MEK1), 2 là protein không còn chuỗi trong UniProt (A9UJZ9, p38α cá hồi, dùng số và chuỗi của cấu trúc). Không chain nào bị bỏ. Độ trùng loại residue với UniProt: trung vị 1,000; 1.120 chain từ 0,95 trở lên, 1 chain 0,90 đến 0,95.
- Kiểm với ví dụ cũ: các residue của ligand Type III trong 3DV3 chain A (MEK1), sau khi đổi, đúng 16 residue của ví dụ cũ (G80, K97, ..., M219).
- Nhóm theo thời gian (khớp với số đếm của `b8`): pocket mới trên kinase quen 15, đã có lớp trước 18, kinase mới 6, chỉ có bằng chứng đến hết mốc 78 (tổng 117 protein).
- 96 protein có residue dương từ cấu trúc đến hết mốc (2.131 residue dương trên 74.657 residue, 2,9%); 39 protein có residue dương sau mốc (840 trên 25.178, 3,3%); 18 protein có cả hai. Trong 840 residue dương sau mốc, 466 chưa dương trước mốc.
- 28 trong 39 protein sau mốc có residue dương từ ligand giống thuốc; 11 chỉ có phụ gia hoặc mảnh nhỏ (CK2024380, RIPK, FGFR3, MARK3, GSK3B, CDK7, DAPK1, ACVR1, PAK2, MAP3K14, VRK1).
- Ví dụ SRC người (P12931, nhóm pocket mới): 536 residue, 0 dương trước mốc, 17 dương sau mốc (279 đến 284, 298, 300, 389, 391, 394, 407, 410, 411, 414, 419, 426). Src gà (P00523) là accession riêng, có 23 dương trước mốc và nằm ở nhóm "chỉ đến hết mốc": nhóm tính theo accession, không nối ortholog với nhau.

**Giới hạn.**
- Bảng chỉ có protein từng có ít nhất một ligand Type III/IV trong 835 cấu trúc: kinase **không** có ligand ngoài khe ATP chưa nằm trong bảng, nên chưa có protein âm tính thật; kinase không có bằng chứng chưa chắc là "không có chỗ gắn". Có đưa các kinase đó vào làm protein toàn nhãn 0 hay không: bạn chọn **không thêm** (2026-11-24); bảng giữ 117 protein.
- Protein trong nhóm pocket mới dài (trung vị 753 residue) và ít dương (trung vị 10 sau mốc), nên tỷ lệ dương thấp.
- Số trong cụm (13 nhóm độc lập) vẫn là ước lượng; chưa đo bằng MMseqs2.

## 19. Train, validation, test cuối cùng (2026-11-24; **cách chia cũ theo thời gian, đã thay bằng chia theo cụm trên toàn tập: `09_` mục 13**)

Luật giống nhau bạn chọn: **full** (giống từ 30% và phủ ít nhất 0,8 cả hai chuỗi, dòng 8 và dòng 13 của mục 9); số liệu và các luật khác ở mục 20. Script `tools/c3_remove_similar.py`; file `dataset_v2/c3_split_mmseqs2_full30.tsv` (117 dòng: `role` là train, validation, test hoặc "not used", kèm lý do loại).

**Quy tắc.**
- **Test:** mọi protein có residue dương từ cấu trúc phát hành sau 2023-06-01 (39 protein), gộp chung một test, một điểm. Nhãn test = `pos_post` của `c1_protein_labels.tsv`.
- **Train pool:** mọi protein có residue dương từ cấu trúc đến hết mốc (96 protein); nhãn = `pos_pre`. Bỏ khỏi train pool: 18 protein có ở cả hai khoảng thời gian (cùng protein với protein test) và 14 protein giống một protein test theo luật full ("not used").
- **Validation:** 13 trong 64 protein còn lại (20%), bốc ngẫu nhiên với seed 2026, dùng để chọn ngưỡng; train là 51 protein còn lại.

| | protein | residue | residue dương | tỷ lệ dương | trung vị dương mỗi protein |
|---|---|---|---|---|---|
| train | 51 | 48.608 | 668 | 1,4% | 11 |
| validation | 13 | 8.697 | 131 | 1,5% | 8 |
| test | 39 | 25.178 | 840 | 3,3% | 13 |

Train gồm ALK, BMPR2, BRAF, BTK, BUD32, CDC42BPA, CDC42BPB, CDC7, CIPK23, CLK1, CSNK1D, CSNK1G1, DAPK2, DDR1, EPHA3, ERN1, FES, IGF1R, IRAK4, IRE1, ITK, JAK1, JAK2, LIMK1, LIMK2, MAP2K7, MAPK7, MAPKAPK2, MERTK, MLKL, NTRK1, PBL2, PIM1, PKNA, PKNG, POMK, PTK2, RNASEL, RPS6KA3, RPS6KA5, RPS6KA6, STK16, STK4, TTK, TWITCHIN, TYK2, ULK1, WNK1 (một số có hai accession). Validation: AAK1, BIR2, BMP2K, CAMK1D, CDC7, CDK8, CHEK1, DYRK1A, GAK, PKNB, POMK, ROP18, ULK3.

**Giới hạn đo được.**
- Luật full không loại protein chỉ giống nhau ở vùng kinase. Với mỗi protein test, độ giống cao nhất ở vùng kinase (≥ 150 vị trí căn) với một protein train hoặc validation: từ 0,50 trở lên: 3 protein; 0,40 đến 0,50: 13; 0,30 đến 0,40: 18; không có cặp nào từ 0,30: 5. Tức 34 trong 39 protein test vẫn có họ hàng ở vùng kinase từ 30% trong train hoặc validation (bảng hit đã cắt ở 0,30 nên không biết giá trị dưới đó).
- Các protein test nhiều residue dương và đã quen (CDK2, PRKACA, MAPK14, EGFR...) bị loại khỏi train, nên tỷ lệ dương của train (1,4%) thấp hơn test (3,3%): ngưỡng chọn trên validation (1,5%) và điểm AUPR phụ thuộc tỷ lệ dương, cần báo kèm tỷ lệ.
- Validation bốc một lần (seed 2026); validation có thể còn họ hàng trong train.

## 20. Loại protein train giống protein test, đo bằng MMseqs2 (2026-11-24; kết quả all-vs-all trên 117 chuỗi vẫn dùng được để gom cụm cho cách chia mới)

Yêu cầu của bạn: đo độ giống bằng MMseqs2, loại protein train giống protein test để train và test không rò rỉ; mốc thời gian chỉ để khớp với Boltz-2. Mình đọc là: test vẫn là 39 protein có residue dương sau mốc 2023-06-01; train là protein có nhãn trước mốc **sau khi bỏ** những protein giống protein test; validation lấy từ phần còn lại. Sai thì sửa.

**Chạy MMseqs2 trên server của bạn** (máy này không có chương trình): `mmseqs.exe` ở `C:/jupyter/Luck/ligcys/tools/mmseqs/mmseqs/bin/` (phiên bản 8cc5ce367b56), lệnh `easy-search c3_sequences.fasta c3_sequences.fasta hits.tsv tmp --format-output query,target,fident,alnlen,qcov,tcov,evalue,bits -s 7.5 -e 1e-3 --max-seqs 1000 --threads 4`, thoát mã 0. File FASTA (91.631 byte, bạn tải lên) ở `Luck/ATPbinding-botlz/`; kết quả ở `Luck/ATPbinding-botlz/mmseqs_out/` (`hits.tsv` 11.182 dòng, 551.282 ký tự, FNV-1a 50f88e2e; `run.log`). Mình chỉ tạo thư mục `mmseqs_out` và một cửa sổ terminal (số 35; mình đã gửi lệnh xóa và lệnh thoát, nhưng Jupyter vẫn liệt kê nó, như 34 cửa sổ cũ), không sửa file nào khác của server.

**Chuyển về máy.** `hits.tsv` lớn, nên chỉ chép các cặp có ít nhất một protein test và giống từ 0,30, mỗi cặp một dòng tốt nhất theo từng luật: 773 dòng, 731 cặp (`dataset_v2/mmseqs_pairs_index.csv`, số theo thứ tự FASTA; `mmseqs_hits_test_pairs.tsv` dạng đọc của `c3_remove_similar.py`). Checksum FNV-1a 645fc07a giống nhau ở server và ở máy này. File gốc đầy đủ vẫn ở server.

**Kết quả** (`tools/c3_remove_similar.py`; test luôn 39 protein, 840 residue dương; 18 protein có ở cả hai khoảng thời gian luôn bị loại khỏi train vì là cùng protein):

| luật giống nhau | T | train pool bị loại (trên 96) | train | validation | residue dương train / validation | protein test có họ hàng trong train pool nếu không loại |
|---|---|---|---|---|---|---|
| domain (giống ≥ T trên ≥ 150 vị trí căn) | 0,30 | 86 | 8 | 2 | 113 / 10 | 36 |
| domain | 0,40 | 50 | 37 | 9 | 489 / 106 | 29 |
| domain | 0,50 | 34 | 50 | 12 | 652 / 129 | 18 |
| full (giống ≥ T và phủ ≥ 0,8 cả hai chuỗi) | 0,30 | 32 | 51 | 13 | 668 / 131 | 18 |
| full | 0,40 | 32 | 51 | 13 | 668 / 131 | 17 |
| full | 0,50 | 31 | 52 | 13 | 636 / 167 | 15 |

Mỗi dòng cho một file `dataset_v2/c3_split_mmseqs2_<luật><T>.tsv` (vai trò từng protein: train, validation, test, và lý do bị loại). Số tạm trước đó bằng bộ căn riêng của mình cùng cỡ (domain 0,30 còn 3 trên 96; full 0,30 còn 63).

**Đọc.** Ở mức domain kinase với ngưỡng 0,30, loại hết họ hàng của 39 protein test chỉ để lại 10 protein, không đủ để train. Domain 0,40 để lại 46; domain 0,50 để lại 62; luật full (quy ước của dòng 8) để lại 64 nhưng cho phép domain kinase giống nhau 30% đến 50% nằm ở cả hai phía. Chọn luật và ngưỡng là quyết định của bạn.

**Giới hạn.** Validation là 20% protein còn lại, bốc ngẫu nhiên một lần (seed 2026); chúng đã không giống protein test nào theo luật đã chọn nhưng có thể còn họ hàng trong train. File hit đã cắt (chỉ cặp có protein test, giống từ 0,30) nên chỉ đủ cho ngưỡng từ 0,30 trở lên. MMseqs2 căn cục bộ nên "giống" tính trên vùng căn; một lần chạy với `-s 7.5 -e 1e-3`.
