# 4. Tìm tập kiểm tra thời gian cho Type III và IV (2026-11-21)

> **Đã thay thế (2026-11-24).** Bạn bỏ mốc thời gian và bỏ hẳn lát cắt theo thời gian; chia toàn bộ 117 protein theo cụm độ giống (`09_dataset_decision.md` mục 13). File này giữ làm **lịch sử** của việc tìm tập kiểm theo thời gian. AlloSet cũng đã bị **bỏ khỏi kế hoạch** (2026-11-24, `09_` mục 4a). Kết luận còn dùng được: AlloSet đã đọc bằng byte-range (`09_` mục 4a): 0 complex phát hành sau 2024-04-03, mọi entry Type3/Allosteric của nó đã nằm trong 835 entry của dataset v2, nhãn loại ligand trùng 373/373; nên không phải tập kiểm độc lập. Các "bước tiếp" ở cuối file này không còn cần làm cho mục đích chia.

**Yêu cầu của tập.** (1) Có ligand Type III và IV; (2) nhãn cùng hệ với dữ liệu của bạn (tiêu chí Kincore); (3) cấu trúc phát hành sau cutoff huấn luyện của Boltz-2 (**2023-06-01**, đọc trong toàn văn); (4) không trùng với train của bạn, mà train gồm mọi entry đến **2024-04-03** (`m0/`). Hai điều kiện sau gộp lại: cửa sổ sạch là **phát hành sau 2024-04-03**.

**Cách tìm.** Europe PMC (AlloSet), Zenodo API (chỉ metadata), RCSB Search API (chỉ đếm), trang Kincore, README của Kincore-standalone2. Log: `sources/search_log.tsv`, dòng D1 đến D8. **Chưa tải file nào**; mọi số dưới đây là số đếm hoặc metadata.

## Các nguồn ứng viên

| # | Nguồn | Có gì (đã kiểm) | Chia theo | Dùng cho III/IV sau 2024-04-03? | Cần gì |
|---|---|---|---|---|---|
| A | Dữ liệu của bạn (KinCoRe) | sau 2023-06-01: Type IV 37 entry (14 protein), Type III 12 entry (6 protein); **đều trong train** (M0) | snapshot đến 2024-04-03 | không: nằm trong train, không có entry nào sau 2024-04-03 | chỉ dùng được nếu chia lại và train lại; rất nhỏ |
| B | **AlloSet** (Chen, Green, Zhang, JCIM 2026; Zenodo `10.5281/zenodo.17373043`, CC-BY 4.0, `KinaseLigand_Dataset.zip` 788 MB, đăng 2025-10-16) | gộp KLIFS và bộ Modi–Dunbrack; nhãn theo tiêu chí Modi–Dunbrack (cùng hệ Kincore với nhãn của bạn). Số complex: Type III 139 (49 từ 2019), Type IV 208 (89 từ 2019), cùng Type I 3.985, I½ 382, II 354 | thời gian, mốc **2019-01-01** | **một phần**: chỉ các complex phát hành sau 2024-04-03; số này **chưa biết** (bảng bài báo không chia theo ngày đó) | danh sách tên complex (`{PDB}_{chain}_{ligand}`) trong gói zip, rồi tra ngày phát hành |
| C | **Dựng mới từ PDB** | RCSB (2026-11-21): 1.971 entry kinase (EC 2.7.10, 2.7.11, 2.7.12) có thành phần không-polymer phát hành sau 2023-06-01, trong đó 1.511 sau 2024-04-03. Đây là **cận trên**: gồm cả ion, đệm; chưa lọc ligand giống thuốc | tùy ý | **có thể**, nếu gán nhãn: chương trình Kincore-standalone2 (GitHub, Dunbrack lab) in loại ligand mỗi cấu trúc ("Type1, ..., Allosteric") | tải chương trình và khoảng 1,5 nghìn cấu trúc; lọc ion và cofactor (ví dụ README gán cả MG là "Allosteric"); số Type III/IV thật sự **chưa biết** |
| D | AlloGNN (nhóm Riedlová; Zenodo `10.5281/zenodo.21978244`, CC-BY 4.0, 14,8 GB; mã `srajalcodes/AlloGNN`) | 9.217 chain, có tập "gene-cold" 812 chain | theo gene | không: mô tả không nói chia theo ngày | không đáng tải cho mục đích này |
| E | BioLiP của bạn (130 chain sau 2024-04-03, trên server) | ligand hàng đầu ở log cũ: MG, ANP, ATP, ADP | thời gian | không được xây để chấm III/IV; chưa đo theo lớp | file ở server |

Ba điều đáng nhớ:
1. **Không có tập sẵn khớp cả bốn yêu cầu.** AlloSet khớp hệ nhãn và có dữ liệu mở nhưng chia ở 2019, nên phải lọc lại theo ngày. Dựng mới (C) khớp nhất nhưng tốn công và chưa biết sẽ ra bao nhiêu Type III/IV.
2. **Cửa sổ sau 2024-04-03 là cửa sổ duy nhất vừa sau cutoff Boltz-2 vừa không đụng train của bạn.** Hạn chế: AlloSet đăng 2025-10 nên phần của nó trong cửa sổ này nhiều nhất là ~18 tháng.
3. Cũng cần Type III và IV **trong các protein chưa có trong train** để đo "tùy kinase"; chưa kiểm (cần UniProt của từng complex).

## Chưa biết (chưa đo)

- Số complex Type III và IV của AlloSet phát hành sau 2023-06-01 và sau 2024-04-03.
- Số entry Type III và IV thật sự trong 1.511 entry của (C); cần chạy Kincore-standalone2.
- AlloSet có nhãn kèm trong gói zip hay chỉ tên thư mục; cutoff ngày tạo của nó.
- Bao nhiêu protein của tập này nằm ngoài train (cụm 30%) của bạn.

## Bước tiếp, theo thứ tự tăng dần về dung lượng tải (mỗi bước cần bạn cho phép)

1. **Đọc danh sách file của AlloSet** bằng yêu cầu byte-range vào đuôi file zip (khoảng dưới 1 MB trong 788 MB, từ Zenodo), rồi tra ngày phát hành từng PDB ID bằng RCSB. Ra: số complex III/IV của AlloSet theo cửa sổ ngày.
2. Nếu chưa đủ: **tải Kincore-standalone2** và các cấu trúc của 1.511 entry sau 2024-04-03 từ RCSB, gán nhãn, lọc ion và cofactor như `src/cofactor_vs_drug.py`, đếm III/IV và protein.
3. Chỉ sau khi biết số lượng: quyết định tập đủ lớn cho Type III và IV hay không.
