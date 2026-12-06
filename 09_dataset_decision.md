# 9. Quyết định dataset: residue chạm ligand ngoài khe ATP của kinase (bản nháp 1, 2026-11-24)

Trạng thái: **nháp cho người chịu trách nhiệm xem**. Soạn bằng skill `my-dataset-selection` (do bạn yêu cầu tạo ngày 2026-11-24). Người soạn: Claude (AI), **không độc lập**. Đây là bản **rà soát lại** dataset đã dựng ở `05_` và `06_`, không dựng thêm gì và **không tải gì**. Số đo mới của tài liệu này nằm ở mục 9 và ghi rõ lệnh; ô nào chưa đo ghi "chưa đo".

> **Cập nhật cuối 2026-11-24.** Cách chia hiện tại là K = 5 fold theo cụm trên 117 protein, chạy 1 seed (mục 13). Các số "đo mới hôm nay" ở mục 0 và các mục 8, 9, 10 (39 protein test, 28 cụm, 33/39 phơi nhiễm, quy tắc dừng) thuộc **cách chia cũ theo thời gian**, giữ làm lịch sử. **AlloSet đã đọc và bị bỏ khỏi kế hoạch** (mục 4a); các file riêng của nó nằm trong `archive_alloset_2026-11-24/` (chuyển, không xóa).

## 0. Tóm tắt

- **Quyết định đề xuất:** giữ dataset v2 đã dựng (tự dựng từ PDB + bảng Kincore) làm dữ liệu chính; dùng nhãn KinCoRe cũ như đáp án kiểm bộ gán nhãn (đã làm, 621/621 và 291/293); **chưa có tập kiểm độc lập thứ hai**, đây là khoảng trống lớn nhất của dataset hiện tại.
- **Đo mới hôm nay:** (1) kiểm rò rỉ train/validation với test theo luật full từ file cặp MMseqs2: **0 cặp** vi phạm; (2) 34/39 protein test vẫn có họ hàng vùng kinase ≥ 0,30 trong train hoặc validation (khớp mục 19 của `05_`); (3) 39 protein test gộp thành **28 cụm** theo luật full; (4) **33/39 protein test** đã có ít nhất một cấu trúc kinase kèm thành phần không-polymer phát hành trước 2023-06-01, nên Boltz-2 có thể đã thấy protein (chưa thấy phức ligand sau mốc).
- **AlloSet đã đọc và bỏ khỏi kế hoạch (2026-11-24, mục 4a):** không là tập kiểm độc lập (cấu trúc mới nhất phát hành 2024-01-31; mọi entry Type3/Allosteric, 360 entry, đã nằm trong 835 entry của dataset v2; nhãn loại ligand trùng 373/373 với Kincore). Làm tập giữ ra từ nó thì train chỉ còn 39 protein; bạn chọn bỏ.
- **Tập kiểm độc lập:** hiện không có; chấp nhận mọi nhãn đến từ một bộ gán nhãn (Kincore) và ghi giới hạn. Dựng tập sau 2024-04-03 từ PDB (khoảng 1.511 entry kinase, cần tải và gán nhãn) là hướng nếu sau này cần.

## 1. Bảng yêu cầu của đề tài

| Mục | Giá trị | Loại | Nguồn |
|---|---|---|---|
| Đơn vị dự đoán | residue của chuỗi UniProt đầy đủ | quyết định | `03` mục 1, `07` mục 1 |
| Nhãn | 1 nếu trong 4 Å (nguyên tử nặng) của bất kỳ ligand nào Kincore xếp Type3 hoặc Allosteric; hai lớp gộp; mọi loại hóa học | quyết định (2026-11-24) | `05` dòng 12 |
| **Nghĩa của nhãn 0** | "chưa ai thấy phân tử ở đó trong tinh thể", không phải "không gắn được"; nhãn 1 gồm cả phụ gia kết tinh | đo, dự án | `05` mục 17, 18 |
| Test khác train ở | thời gian (nhãn test từ cấu trúc phát hành sau 2023-06-01) và độ giống chuỗi (MMseqs2, full: ≥ 0,30 và phủ ≥ 0,8 cả hai chuỗi) | quyết định | `05` dòng 11, 13 |
| Công cụ đóng băng và mốc | Boltz-2: cấu trúc PDB phát hành trước 2023-06-01 (toàn văn), MIT. ESM-2 650M: MIT (model card), mốc dữ liệu huấn luyện **chưa kiểm** | tài liệu / chưa kiểm | `03` D5, `07` mục 6 |
| Cỡ cần và quy tắc dừng | **ngưỡng đặt trước khi đếm (2026-11-21): tối thiểu 10 protein độc lập mỗi lớp ở tầng chính "pocket mới trên kinase quen"** | quyết định | `05` dòng 6, 8 |
| Điểm | AUPR (macro, micro), AUROC, ngưỡng chọn trên validation; ghi tỉ lệ dương; không lift, không bootstrap; test gộp một điểm | quyết định | `03` mục 6 |
| Giấy phép dữ liệu | PDB, UniProt công khai; bảng Kincore: giấy phép chưa kiểm; chương trình Kincore-standalone2 không khai báo giấy phép | tài liệu | `05` mục 10 |
| Ràng buộc cứng | không dùng state; không đưa ligand hay tọa độ của protein test vào đặc trưng; không tải khi chưa có phép | quyết định | `03`, `07` |

## 2. Ý tưởng của bạn về dữ liệu (nguyên văn)

| # | Ý tưởng | Dùng ở | Trạng thái |
|---|---|---|---|
| U4 | "không cần bỏ những thứ không phải thuốc -> đổi sang tất cả là 1 residue có được ligand or not thôi, nhất là các residue không nằm trong khe ATP" | nhãn V0 | dùng |
| U5 | "đo giống nhau mm-seq để loại bỏ train và test, làm khác biệt nhau không leakage, mốc thời gian cái để đối chiếu dùng boltz2 thôi" | cách chia | dùng |
| U6 | "cứ gộp trung vào với nhau -> không cần tách như này" | test gộp một điểm | dùng |
| U9 | "có những data nào liên quan đến ligand này, sao dùng kincore" (2026-11-24) | mục 4 và 6 | dùng |

## 3. Biên tìm kiếm

Không chạy tìm kiếm mới hôm nay. Biên là của `02_literature_review.md` (Europe PMC, OpenAlex, arXiv, 2026-11-21, trang đầu mỗi truy vấn, mức abstract, một người sàng là AI) và `04_type34_test_set.md` (Europe PMC, Zenodo metadata, RCSB đếm, trang Kincore, README Kincore). **Chưa dò theo trích dẫn.** Nhóm nguồn bên dưới chưa đủ: chưa tìm kiếm riêng "dataset allosteric kinase" ngoài hai file trên; chưa tra ASD, ChEMBL, BindingDB (không cần cho nhãn "chạm ligand", cần cho ái lực, đề tài này không làm). IEDB (epitope miễn dịch) không liên quan đến đề bài.

## 4. Thẻ kiểm cho từng nguồn

| Nguồn | Đơn vị | Nhãn | Cỡ (đo?) | Khoảng ngày | Cắt sẵn | Chồng với dữ liệu huấn luyện công cụ | Giấy phép | Chi phí | Mức đọc |
|---|---|---|---|---|---|---|---|---|---|
| **PDB/RCSB metadata** | entry | không (chỉ ngày, UniProt, thành phần) | 10.027 entry kinase; 1.989 sau 2023-06-01 (đo, B1) | đến 2026-11-18 | không | Boltz-2 thấy mọi entry ≤ 2023-06-01 | công khai | metadata | đo |
| **Bảng Kincore (người + không phải người)** | chain | loại ligand theo hình học (hinge, Glu αC) | 11.162 + 1.999 chain (đo) | cập nhật trong 2 ngày trước 2026-11-21 | không | Kincore không phải mô hình học | chưa kiểm | 9,5 MB + 1,7 MB (đã tải) | đo |
| **KinCoRe (dữ liệu cũ)** | chain | cùng hệ Kincore | 293 chain III, 621 chain IV (đo) | đến 2024-04-03 | có (cũ) | n/a | của dự án | đã có | đo |
| **AlloSet** | complex | tiêu chí Modi–Dunbrack | 5.261 complex (5.038 mã PDB); trong file nhãn: Type3 149, Allosteric 224 dòng (đo, mục 4a); bài báo: III 139, IV 208 | cấu trúc phát hành đến 2024-01-31 (đo); đăng Zenodo 2025-10-16 | thời gian 2019 (bài báo) | n/a | CC-BY 4.0 (record Zenodo) | đã đọc danh sách + một CSV 0,6 MB; **chưa tải** 788 MB | đo (metadata) |
| **AlloGNN** | chain | allosteric theo protein | 9.217 chain (mô tả) | không rõ | gene-cold | n/a | CC-BY 4.0 | 14,8 GB (chưa tải) | A |
| **BioLiP (cũ)** | chain | residue chạm ligand liên quan sinh học | 130 chain sau 2024-04-03 (log cũ) | đến 2024+ | thời gian | n/a | chưa kiểm | trên server | đo (cũ) |
| **KinConfBench** | chain | state kinase, không phải vị trí ligand | 2.225 chain (mô tả) | n/a | n/a | n/a | chưa kiểm | chưa | A |
| **LIGYSIS / PocketWatch / CryptoBench / PLINDER** | chain hoặc pocket | vị trí ligand, không riêng kinase | chưa đo | khác nhau | một số có | PLINDER, PocketWatch có thể chồng Boltz-2 | chưa kiểm | chưa | A |

## 4a. AlloSet: đã đọc, đã bỏ khỏi kế hoạch (2026-11-24, đo; giữ làm lịch sử và lý do loại)

Cách làm: yêu cầu byte-range vào zip `KinaseLigand_Dataset.zip` trên Zenodo (record 17373044, DOI 10.5281/zenodo.17373043 chuyển hướng sang đó; 787.817.650 byte). Chỉ đọc mục lục (mục lục zip) và **một** file nhãn nhỏ; tổng cộng tải 4.531.378 byte; **không giải nén, không chạy gì từ zip**. File nhãn: `union_binders_241120_nudupchain_mdformat.csv` (609.385 byte). Ghi chú: phép bạn cho là "đọc danh sách"; việc đọc thêm file CSV nhãn 0,6 MB là mở rộng nhỏ để có loại ligand, mình đã nói ngay khi làm. Script `zip_listing.py` và các file thô nằm trong thư mục tạm của phiên, không lưu vào dự án.

| Đo | Kết quả |
|---|---|
| Thành phần zip | 38.078 mục; 5.261 thư mục complex `{PDB}_{chain}_{ligand}_{số}`; mỗi complex có protein (cif, pdb), ligand (sdf, pdb) |
| Mã PDB duy nhất | 5.038; 5.037 có ngày phát hành trong bảng B1, 1 mã (8SOR) chưa tra |
| Cột "Date" trong CSV | **không phải ngày phát hành**: sớm hơn ngày phát hành của B1 ở cả 5.261 dòng có mặt ở B1 (không dòng nào bằng); nhiều khả năng là ngày lắng đọng, **chưa xác nhận**. Dùng ngày phát hành từ B1 |
| Ngày phát hành mới nhất | 2024-01-31 (8U2E, 8U7L, 8U8B) → **0 complex sau 2024-04-03** |
| Loại ligand (5.262 dòng) | Type1 4.135, Type2 366, Type1.5_Back 287, Allosteric 224, Type3 149, Type1.5_Front 101 |
| Sau 2023-06-01 (ngày phát hành B1) | 261 dòng: Type1 189, Allosteric 33 (25 entry), Type2 19, Type1.5_Back 10, Type3 7 (7 entry), Type1.5_Front 3 |
| Chồng với dataset v2 | cả 360 entry Type3/Allosteric của AlloSet nằm trong 835 entry của ta; ta có thêm 441 entry AlloSet không có |
| Nhãn loại ligand so với của ta | 373/373 dòng Type3/Allosteric trùng loại với `b3_ligand_contacts.tsv` ở mức (PDB, chain, ligand) |

**Đọc.** AlloSet khớp nhãn nhưng **không** cho dữ liệu mới nào so với dataset v2 trong cửa sổ test, và cửa sổ sau 2024-04-03 của nó rỗng. Nó có ích như một xác nhận độc lập về *bộ gán nhãn* (hai nhóm cùng tiêu chí Modi–Dunbrack, 373/373 trùng), không phải như tập kiểm độc lập về *dữ liệu*. Giới hạn: hai bên cùng tiêu chí và có thể cùng nguồn bảng Kincore, nên 373/373 chưa phải kiểm độc lập hoàn toàn.

## 5. Cổng cứng và độ khớp

**Cổng cứng, từng nguồn:**

| Nguồn | (a) nhãn khớp | (b) giấy phép | (c) không đường rò rỉ | (d) đơn vị độc lập đếm theo cụm |
|---|---|---|---|---|
| PDB + bảng Kincore (dataset v2) | đạt (đó là định nghĩa nhãn) | bảng Kincore: **chưa kiểm** | đạt có điều kiện: nhãn test từ cấu trúc sau mốc; xem mục 8 | đạt (mục 9: 28 cụm) |
| KinCoRe cũ | cùng hệ nhưng chia theo tập cũ | của dự án | **không**: train cũ gồm mọi entry đến 2024-04-03, chồng Boltz-2 | n/a |
| AlloSet | khớp hệ nhãn | CC-BY | đạt về ngày (đến 2024-01-31) nhưng **không thêm dữ liệu** ngoài dataset v2 | không áp dụng (tập con của v2) |
| AlloGNN | không khớp (nhãn allosteric theo protein, không theo residue ligand) | CC-BY | chia theo gene, không theo ngày | n/a |
| BioLiP cũ | không khớp (ligand liên quan sinh học, không xếp Type III/IV) | chưa kiểm | không đo theo lớp | n/a |
| KinConfBench | không khớp (state) | chưa kiểm | n/a | n/a |

**Bảng độ khớp (nguồn qua cổng):**

| Yêu cầu | PDB + Kincore (v2) | AlloSet |
|---|---|---|
| Nhãn Type III/IV theo residue ≤ 4 Å | đạt (tự tính từ cấu trúc, `b3_labels.py`) | một phần: nhãn theo complex, residue phải tính lại |
| Mốc sau 2023-06-01 | đạt (đọc ngày từ chính file mmCIF) | chưa biết |
| Số UniProt theo residue | đạt (đã kiểm chain; 12/13.912 residue không đổi được) | chưa biết |
| Giấy phép | chưa kiểm cho Kincore | đạt (CC-BY) |
| Độc lập với bộ gán nhãn của train | không (cùng Kincore) | không (cùng tiêu chí Modi–Dunbrack) |

## 6. Quyết định: dùng lại, chỉnh lại hay dựng mới

| Nguồn | Quyết định đề xuất | Lý do |
|---|---|---|
| PDB + Kincore → dataset v2 | **giữ, đã dựng** | không nguồn nào cho đồng thời: nhãn residue Type III/IV, ngày phát hành sau mốc Boltz-2, số UniProt |
| KinCoRe cũ | chỉ làm đáp án kiểm bộ gán nhãn (đã làm); **không** huấn luyện | rò rỉ qua Boltz-2 và đã chốt ở `05` dòng 1 |
| AlloSet | **đã bỏ khỏi kế hoạch (2026-11-24)** | đã đọc (mục 4a): 0 complex sau 2024-04-03, mọi entry III/IV đã có trong v2, loại ligand trùng 373/373; làm tập giữ ra thì train chỉ còn 39 protein. Không tải 788 MB |
| AlloGNN | bỏ | không khớp nhãn, 14,8 GB |
| BioLiP cũ, KinConfBench, PLINDER, PocketWatch | không dùng làm nhãn | không khớp nhãn; có thể để tham khảo hoặc kiểm chéo |

**Lý do Kincore (đọc lại từ tài liệu, không có phép so sánh KLIFS trong file):** cùng hệ nhãn với dữ liệu cũ (263/263 và 479/479 chain người; 293/293 và 621/621 mọi loài), gán tự động bằng hình học nên gán được cấu trúc sau 2023-06-01, và AlloSet dùng cùng tiêu chí Modi–Dunbrack nên so sánh về sau được. Điểm yếu: luật chỉ đo khoảng cách tới hinge và Glu αC (ion, PEG, phụ gia lọt qua), và không phải bản đồ khe ATP.

## 7. Kế hoạch dựng (đã làm; tóm tắt, chi tiết `05_` mục 10–20)

| Bước | Việc | Kiểm | Trạng thái |
|---|---|---|---|
| B1 | liệt kê entry kinase từ RCSB (ngày, UniProt) | số đếm theo ngày | xong |
| B2 | tải 835 cấu trúc có ligand Type3/Allosteric (163 MB) | SHA-256 từng tệp, 0 tệp sai | xong (có phép) |
| B3 | nhãn residue ≤ 4 Å theo từng ligand; sửa lệch Kincore +60000; alt-loc theo occupancy cao nhất | tái tạo nhãn cũ 621/621 IV, 291/293 III | xong |
| C1 | gộp theo protein, đổi số về UniProt | kiểm từng chain; 13.900/13.912 residue đổi được | xong |
| C3 | MMseqs2 loại protein train giống protein test | mục 8 | xong |
| (mới) | tập kiểm độc lập | chưa có | **chưa làm** |

## 8. Thiết kế chia

- **Mốc thời gian:** test = 39 protein có residue dương từ cấu trúc phát hành sau 2023-06-01, nhãn = `pos_post`; train/validation = nhãn từ cấu trúc đến hết mốc (`pos_pre`).
- **Độ giống:** MMseqs2 `easy-search -s 7.5 -e 1e-3`, luật full (fident ≥ 0,30, phủ ≥ 0,8 cả hai chuỗi); loại 32 protein khỏi train pool (18 cùng protein với test + 14 giống test); validation 13 protein bốc ngẫu nhiên, seed 2026.
- **Đơn vị chấm:** protein (gộp một điểm theo quyết định của bạn).
- **Còn chung giữa train/validation và test (đo):** 34/39 protein test có họ hàng vùng kinase (≥ 0,30 trên ≥ 150 vị trí căn) trong train hoặc validation. Nghĩa là điểm test **không** nói về kinase khác họ.
- **Phơi nhiễm với Boltz-2 (đo hôm nay):** 33/39 protein test có ít nhất một cấu trúc kinase kèm thành phần không-polymer phát hành trước 2023-06-01; train 50/51, validation 13/13. Boltz-2 chưa thấy phức ligand sau mốc, nhưng thường đã thấy protein. Hiệu số A1 trừ A0 trên test vì thế **không** là phép đo trên protein Boltz-2 chưa từng gặp.

## 9. Đếm và quy tắc dừng (đo hôm nay, 2026-11-24)

Lệnh (bảng đầu vào dựng từ `c1_protein_labels.tsv` và `c3_split_mmseqs2_full30.tsv`, lưu ở thư mục tạm của phiên, **không** lưu vào dự án):

```
python -I dataset_audit.py count units.csv --cutoff 2023-06-01 --min-clusters 10
python -I dataset_audit.py split split.tsv
```

| Phần | protein | protein có residue dương | cụm (script: = protein) | cụm theo luật full (đo từ file cặp) |
|---|---|---|---|---|
| nhãn đến hết 2023-06-01 | 117 | 96 | 96 | chưa đo |
| nhãn sau 2023-06-01 (test) | 117 | 39 | 39 | **28** (39 protein test, luật full, từ `mmseqs_hits_test_pairs.tsv`) |

- `split`: không protein nào ở hai phần; **script chỉ kiểm mã protein vì bảng đầu vào không có cột cụm**.
- Kiểm rò rỉ theo độ giống (script riêng, từ `mmseqs_hits_test_pairs.tsv`, 773 dòng): **0 cặp** test–train/validation thỏa luật full. Giới hạn: file đã cắt (chỉ cặp có protein test, giống từ 0,30), nên chỉ kiểm được ngưỡng từ 0,30 trở lên.
- **Quy tắc dừng.** Quy tắc đã đặt trước khi đếm (2026-11-21): ≥ 10 protein độc lập ở tầng "pocket mới trên kinase quen" **cho mỗi lớp**. Nhãn giống thuốc (V2) **không đạt** (8 protein; Type IV 7 hoặc 5, Type III 3). Sau khi thấy số, bạn đổi nhãn sang V0 (15 protein, ≥ 13 cụm chặt ước lượng), rồi đổi cách đánh giá và test gộp: **đây là thay đổi post hoc và phải ghi khi báo kết quả**. Dòng PASS của script ở trên áp ngưỡng 10 lên **toàn bộ test gộp** (39 protein, 28 cụm), không phải tầng chính đã đặt ban đầu: không dùng dòng PASS đó để nói quy tắc ban đầu được thỏa.

## 10. Rủi ro và đối thủ giải thích

- **Một bộ gán nhãn duy nhất.** Mọi nhãn train và test đều đến từ Kincore; lỗi hệ thống của Kincore (ví dụ ion lọt vào "Allosteric") nằm ở cả hai phía và không lộ ra khi so train với test.
- **Nhãn dương gồm phụ gia kết tinh** (11/39 protein test chỉ có phụ gia hoặc mảnh nhỏ; 141/840 residue dương chỉ do phụ gia hoặc mảnh nhỏ). Điểm đo "tìm lại chỗ một phân tử từng nằm", chưa phải "túi thuốc".
- **Nhãn 0 nhiễu:** chỗ chưa có thuốc ghi 0, nên đoán đúng chỗ mới bị tính sai.
- **Số đơn vị độc lập nhỏ:** 28 cụm test, trung vị 13 residue dương mỗi protein; train 51 protein, 668 dương; validation 13 protein (ngưỡng chọn trên đó không ổn định).
- **Chênh tỉ lệ dương:** train 1,4%, validation 1,5%, test 3,3%; AUPR phụ thuộc tỉ lệ này.
- **Họ hàng còn lại:** 34/39 protein test; luật full không loại protein chỉ giống ở vùng kinase.
- **Phơi nhiễm Boltz-2:** 33/39 protein test đã có cấu trúc trước mốc; kiểm ghi nhớ so validation với test (`07` mục 8) cần thêm ý nghĩa này.
- **Chọn lọc "có ligand ngoài khe ATP":** bảng chỉ có protein từng có ít nhất một ligand Type III/IV (bạn chọn không thêm kinase nhãn 0); mô hình chưa từng thấy protein "âm tính thật".

## 11. Quyết định để trống (của bạn), kèm mặc định đề xuất

1. **Tập kiểm độc lập thứ hai:** AlloSet đã đọc và bỏ khỏi kế hoạch (mục 4a). Hiện chấp nhận không có tập độc lập và ghi rõ giới hạn; dựng tập sau 2024-04-03 từ PDB (B1: 1.511 entry kinase có thành phần không-polymer; cần tải cấu trúc và gán nhãn Kincore, số Type III/IV thật chưa biết) là hướng nếu sau này cần.
2. **Giấy phép bảng Kincore và chương trình standalone:** chưa kiểm; mặc định: đọc điều khoản trang Kincore trước khi công bố.
3. **Kiểm mốc ESM-2:** mặc định: đọc model card UniRef50 và ghi ngày; sequence-level overlap với test gần như chắc chắn (`07` mục 6).
4. **Báo tách phụ gia hay không:** bạn chọn một điểm gộp. Mặc định giữ cột `pos_post_drug` trong `c1_protein_labels.tsv` để tra lại, không đưa vào bảng kết quả.
5. **(Cách chia cũ.) Phơi nhiễm Boltz-2:** báo kèm "33/39 protein test đã có cấu trúc trước mốc" khi báo kết quả; mặc định thêm một điều khiển so protein test chưa từng có cấu trúc kinase trước mốc (6 protein, số quá nhỏ để chấm riêng; chỉ báo số đếm).
6. **(Đã làm cho toàn tập ở mục 13.) Đếm cụm cho nửa train/validation:** chưa đo cụm theo luật full; mặc định: đo từ `hits.tsv` đầy đủ trên server khi cần.

## 13. Đổi của bạn: bỏ mốc thời gian và lát cắt, chia toàn bộ dữ liệu theo độ giống (2026-11-24, **đã chốt; chưa áp dụng vào chia và các tài liệu khác**)

**Ý của bạn (nguyên văn):** "với dữ liệu cũ không cần đặt mốc time 2024 nữa mà dùng toàn bộ để chia train test, kia là đặt theo time của boltz, mà boltz như 1 frozen model chứ không liên quan data nên không sao".

**Phần đúng.** Mốc 2024-04-03 chỉ gắn với dữ liệu huấn luyện cũ, nay đã bỏ; không còn lý do giữ. Boltz-2 đóng băng nên không học gì từ nhãn của bạn.

**Phần cần cân nhắc (rò rỉ qua mô hình đóng băng, cổng (c) của skill).** "Đóng băng" chỉ nghĩa là Boltz-2 không học từ nhãn của ta. Nó **đã học** từ các phức PDB phát hành trước 2023-06-01, và nhiều phức đó chính là nguồn nhãn của ta. Nếu một protein nằm ở test mà nhãn của nó lấy từ cấu trúc Boltz-2 đã thấy, thì `s`, `z` và contact của Boltz-2 trên protein đó có thể đã mang sẵn vị trí gắn. Khi đó hiệu số A1 trừ A0 đo ghi nhớ chứ không đo thông tin tổng quát (đây là H1R-nhớ của `03`). ESM-2 một mình (A0) không bị ảnh hưởng chuyện này vì mốc thời gian không liên quan nhãn. Vậy: bỏ mốc **không sai** cho A0 và cho bài toán "đoán trên kinase chưa gặp"; nó chỉ làm **mất phép tách** "Boltz thêm thông tin thật" khỏi "Boltz nhớ".

**Số đo để tham chiếu (từ `c1_protein_labels.tsv`, đo hôm nay).** Gộp nhãn đến hết mọi ngày: 117 protein, 90.570 residue, 2.597 residue dương (2,9%), trung vị 13 dương mỗi protein (1 đến 176). Chỉ có nhãn trước mốc 78 protein, chỉ sau mốc 21, cả hai 18.

**Đề xuất mặc định (của mình, bạn quyết).** Bỏ mốc thời gian; chia **theo cụm độ giống** trên toàn 117 protein (MMseqs2, luật full 30% như cũ, hoặc luật domain nếu bạn muốn chặt hơn), vì với chỉ 117 protein, chia theo cụm và lặp nhiều lần (ví dụ k-fold theo cụm) cho điểm ổn định hơn một test cố định 39 protein. **Giữ một báo cáo phụ rẻ:** chấm riêng nhóm protein có nhãn từ cấu trúc sau 2023-06-01 (Boltz-2 chưa thấy phức đó); không cần huấn luyện thêm, chỉ là một lát cắt của kết quả. Như vậy vẫn tách được ghi nhớ khỏi tín hiệu mà không giữ mốc làm luật chia.

**Việc cần làm nếu bạn đồng ý.** (1) Chạy MMseqs2 all-vs-all trên server và gom cụm (file `hits.tsv` đầy đủ nằm trên server; bản cục bộ chỉ còn các cặp có protein test, nên không đủ để gom cụm toàn tập); (2) chốt số fold và cách chọn validation; (3) viết lại phần chia ở `07` mục 1 và `08` mục 3.3 và các bảng E0 đến E2 (test cố định 39 protein sẽ thành điểm gộp qua các fold); (4) ghi đây là thay đổi **post hoc** thứ tư (sau nhãn V0, cách đánh giá theo thời gian, luật full). **Chưa làm gì trong số này.**

**Ảnh hưởng đến số đã đo ở mục 9.** Số 0 cặp rò rỉ, 28 cụm test và 33/39 phơi nhiễm Boltz-2 gắn với cách chia cũ (test 39 protein); chia mới cần đo lại.

### Quyết định của bạn (2026-11-24): bỏ hẳn lát cắt

Mình đề xuất giữ lát cắt nhãn sau 2023-06-01 làm báo cáo phụ; **bạn chọn bỏ hẳn**. Ghi lại như quyết định của bạn:
- Không còn mốc thời gian nào trong luật chia và không còn báo cáo theo thời gian. Chia toàn bộ 117 protein (nhãn gộp mọi ngày: 2.597 residue dương) **chỉ theo cụm độ giống chuỗi** (MMseqs2; luật full 30% là mặc định cũ, chưa chốt lại).
- **Hệ quả cần ghi khi báo kết quả (không phải ý kiến, là hệ quả logic):** không còn cách nào trong dữ liệu để tách "Boltz-2 thêm thông tin thật" khỏi "Boltz-2 đã thấy phức tạo nhãn". Hiệu số A1 trừ A0 và A2 trừ A1 chỉ đọc như **mô tả**, có thể gồm ghi nhớ; phép kiểm ghi nhớ của `07` mục 8 (so validation với test theo cấu trúc Boltz-2 đã thấy hay chưa) **không còn dùng được**; H1R-nhớ **không thể bác** bằng dữ liệu này. NC-RANDOM, NC-SHUFFLE, NC-LABEL-PERM vẫn dùng được (kiểm dung lượng và vị trí, không kiểm ghi nhớ). A0 (ESM-2 một mình) không bị ảnh hưởng.
- Đây là thay đổi **post hoc** thứ tư (sau nhãn V0, cách đánh giá theo thời gian, luật full) và sau khi thấy số đếm; phải ghi như vậy ở mọi nơi báo kết quả.
- **Việc chưa làm (cần bạn cho chạy):** (1) **xong 2026-11-24:** đọc `hits.tsv` đầy đủ trên server (chỉ đọc), chép về phần luật full và gom cụm toàn tập (kết quả ở mục "Kết quả gom cụm" bên dưới); (2) **xong 2026-11-24:** chốt K = 5 và cách chọn validation (mục "Split K = 5" bên dưới); (3) **xong 2026-11-24:** viết lại `03`, `07`, `08`, các bảng E0 đến E2 và `hypothesis_matrix.csv`; (4) số cụm đã đo (mục dưới); họ hàng vùng kinase giữa các fold của split đã chốt **chưa đo riêng**.

### Kết quả gom cụm (2026-11-24, đo; chi tiết `dataset_v2/c4_summary_2026-11-24.txt`, `tools/c4_clusters.py`)

- Nguồn: `hits.tsv` trên server, 551.282 byte, 11.182 dòng, FNV-1a `50f88e2e` (trùng bản chép trước); chỉ đọc, không ghi hay xóa gì trên server. Đã chép về 126 dòng thỏa luật full (4.550 byte, FNV-1a `c4a67950`, kiểm lại sau khi chép); các dòng còn lại ở lại server.
- **Luật full (giống ≥ 0,30 và phủ ≥ 0,8 cả hai chuỗi), nối đơn: 117 protein thành 81 cụm, 63 cụm một protein, cụm lớn nhất 11 protein**, kế tiếp 4, 4, 3, 3...
- **Cụm lớn nhất (C001: 11 protein gồm CDK2, CSNK2A2, P38A...) chứa 690 trong 2.597 residue dương (26,6%)**; bốn cụm dương nhiều kế tiếp chứa 176, 167, 111, 96. Ví dụ xếp thử K = 5 (tham lam theo số dương, **chưa phải split chốt**): (dương, protein, cụm) = (690, 11, 1), (478, 23, 20), (477, 26, 20), (476, 26, 20), (476, 31, 20). Tức một fold luôn là cụm C001 một mình (27% số dương), các fold còn lại cân đối.
- **Họ hàng vùng kinase còn lại (luật domain: giống ≥ 0,30 và căn ≥ 150 vị trí):** 109/117 protein có ít nhất một họ hàng ở cụm khác (trung vị 15 cụm khác, nhiều nhất 32); theo luật domain 109/117 protein nối thành một thành phần liên thông. Với bất kỳ cách chia theo cụm full nào, khoảng 93% protein vẫn có họ hàng vùng kinase ở fold khác: cách chia tách **chuỗi đầy đủ**, không tách domain kinase.
- Giới hạn: nối đơn gộp theo chuỗi họ hàng nên cụm có thể lớn hơn thật; số 81 cụm thuộc quy tắc full; K = 5 và validation đã chốt sau đó (mục "Split K = 5" bên dưới); họ hàng vùng kinase giữa các fold của split đã chốt chưa đo riêng.

### Split K = 5 đã tạo, chạy 1 seed trước (2026-11-24, đo; `dataset_v2/c4_split_k5.tsv`, `c4_split_k5_summary.txt`, `tools/c4_split_k5.py`)

Bạn chốt **K = 5** và **chạy 1 seed trước** (chưa chạy nhiều seed). Quy tắc xếp tất định (không số ngẫu nhiên): cụm xếp theo số dương giảm dần, mỗi cụm vào fold đang có ít dương nhất; validation của mỗi fold ngoài = phần (trong 5 phần tham lam của phần còn lại) có số dương gần 20% của phần còn lại.

| fold ngoài (phần được chấm) | cụm | protein | residue | dương | tỉ lệ dương | protein dài hơn 1.022 |
|---|---|---|---|---|---|---|
| 0 | 1 | 11 | 4.124 | 690 | 0,167 | 0 |
| 1 | 20 | 23 | 20.789 | 478 | 0,023 | 3 |
| 2 | 20 | 26 | 18.842 | 477 | 0,025 | 4 |
| 3 | 20 | 26 | 20.994 | 476 | 0,023 | 7 |
| 4 | 20 | 31 | 25.821 | 476 | 0,018 | 9 |

Trong mỗi lần chạy: test 11 đến 31 protein; validation 16 đến 20 protein (358 đến 381 dương); train 70 đến 86 protein (1.526 đến 1.763 dương). `dataset_audit.py split` chạy cho cả 5 lần: không protein nào ở hai vai trò, không cụm nào nằm ở hai vai trò (**0 vấn đề**).

**Điều cần biết khi đọc điểm:**
- **Fold 0 là cụm C001 một mình** (11 protein gồm CDK2, CSNK2A2, P38A, các kinase nghiên cứu nhiều; 690 dương, tỉ lệ 0,167): chiếm 27% số dương của micro AUPR gộp; mô hình của fold 0 không thấy cụm này lúc huấn luyện. Điểm riêng của fold 0 không so trực tiếp với các fold khác (tỉ lệ dương 0,167 so với 0,018 đến 0,025).
- **1 seed:** độ lệch giữa seed chưa đo được; chỉ đo được độ lệch giữa fold, vốn lẫn khác biệt giữa các nhóm protein. Mọi hiệu số (A1 trừ A0, A2 trừ A1) chỉ là gợi ý cho tới khi có thêm seed; thêm seed rẻ vì đặc trưng đóng băng.
- Họ hàng vùng kinase giữa các fold của split này **chưa đo riêng**; theo toàn tập, 109/117 protein có họ hàng vùng kinase ở cụm khác, nên phần lớn protein được chấm đều có họ hàng ở phần train.
- Là một phần của thay đổi post hoc thứ tư (bỏ mốc thời gian); không còn lát cắt "Boltz-2 chưa thấy".

## 12. Không hứa

- Không nói dataset này đo "chỗ thuốc gắn được" hay "chỗ mới"; không nói khái quát sang kinase khác họ (D2); không nói Boltz-2 chưa thấy các protein test.
- Không nói độc lập: nhãn train và test cùng một bộ gán nhãn.
- Quy tắc dừng ban đầu của bạn **không** được thỏa với nhãn giống thuốc; việc chuyển sang V0 là post hoc.
