# 2. Review tài liệu có phạm vi: thông tin gắn kết có cấu trúc từ co-folding (Boltz) cho dự đoán vị trí gắn thuốc của kinase (2026-11-21)

Loại: **scoping/narrative review**, không phải systematic review. Soạn bằng `my-literature-review` và `my-paper-lookup` (Kassis, Agarwal, He, Patel, Brueckner 2026, arXiv:2609.00065). Người soạn: Claude (AI), một người đọc, **không độc lập**. Mọi nguồn phải được bạn kiểm; mức độ đã đọc ghi ở từng dòng.

## 1. Câu hỏi

1. Đã có công trình nào đưa thông tin từ một mô hình co-folding (Boltz-2, AlphaFold 3, Protenix...) vào dự đoán vị trí gắn thuốc **theo residue** chưa?
2. Nếu có, đã có công trình nào làm riêng cho **kinase**, có **state** (DFG, αC) làm đầu vào, hoặc chia theo **lớp ligand** chưa?
3. Rủi ro nào đã được ghi nhận khi dùng thông tin từ co-folding (rò rỉ, trạng thái sai, điểm mù allosteric)?
4. Từ đó, hướng "gắn đề tài kinase của bạn với thông tin kiểu Boltz" khả thi đến đâu?

## 2. Biên bằng chứng (có ngày)

| Hạng mục | Nội dung |
|---|---|
| Ngày tìm | 2026-11-21 |
| Nguồn | Europe PMC (MEDLINE, PMC, preprint), OpenAlex, arXiv; Crossref chỉ để kiểm DOI. **Không** tra PubMed riêng, Semantic Scholar, Google Scholar |
| Khoảng thời gian | 2023 đến 2026 |
| Truy vấn | 10 truy vấn S1 đến S10 (Europe PMC tìm trong tiêu đề và abstract; OpenAlex tìm văn bản tự nhiên) và 2 truy vấn arXiv. Nguyên văn trong `tools/search_scan.py`; log từng lệnh gọi (ngày, DB, truy vấn, số khớp, số lấy về) trong `sources/search_log.tsv`; phản hồi thô trong `sources/` |
| Chỉ lấy trang đầu | Europe PMC 15 bản ghi mỗi truy vấn, OpenAlex 10, arXiv 10. Số khớp được báo, nhưng **không** duyệt hết |
| Lần chạy bị bỏ | Lần đầu mình tìm cả toàn văn và xếp theo số trích dẫn, trả về nhiễu (thống kê bệnh tim...). Đã bỏ, chạy lại chỉ trong tiêu đề và abstract, xếp theo độ liên quan |

**Đối chiếu số (kiểu PRISMA đơn giản):**

| Bước | Số |
|---|---|
| Bản ghi lấy về, Europe PMC | 106 (81 duy nhất) |
| Bản ghi lấy về, OpenAlex | 100 |
| Gộp Europe PMC và OpenAlex, bỏ trùng theo DOI | 206 lấy về, 146 duy nhất |
| arXiv | 3 (zPocket và Emergent trùng một phần với OpenAlex) |
| Sàng theo tiêu đề | tất cả, bởi một người (mình) |
| Đã đọc abstract | 22 (`sources/abstracts.json`) |
| Đã đọc toàn văn | **0 bài đọc trọn** (riêng Boltz-2: lấy toàn văn từ Europe PMC, chỉ tìm câu về cutoff). Riêng zPocket và Bonbon: một agent đọc trang abstract và khoảng 40.000 ký tự đầu của bản HTML, phần còn lại chỉ là tóm tắt do mô hình trích; mục "chưa đọc" ghi rõ |
| Dò theo trích dẫn (snowballing) | **chưa làm** |

Số khớp theo truy vấn (Europe PMC; OpenAlex): S1 co-folding + kinase + ligand 39; 161. S2 + trạng thái kinase 12; 23. S3 biểu diễn AlphaFold → vị trí gắn 5; 6.388. S4 Boltz + pocket 214; 636. S5 allosteric kinase 140; 1.377. S6 PLM + kinase + vị trí gắn 3; 7.030. S7 rò rỉ co-folding 40; 184. S8 Boltz-2 + kinase + ái lực 9; 685. S9 pair-scaling 3; 465. S10 embedding co-folding cho tác vụ sau 14; 66. Truy vấn rộng (S3, S6 trong OpenAlex) chỉ xem 10 kết quả đầu nên **độ phủ thấp**.

## 3. Phát hiện theo chủ đề

Mức đọc: **A** = abstract (qua API Europe PMC hoặc arXiv); **A+** = abstract và một phần toàn văn qua agent; **T** = chỉ tiêu đề (chưa đọc, chỉ ghi nhận).

### A. Tiền lệ: đặc trưng đóng băng của mô hình cấu trúc → head dự đoán vị trí gắn theo residue

| Nguồn | Nội dung | Mức |
|---|---|---|
| **zPocket** (arXiv 2610.17696, 2026-10-13) | Huấn luyện head dự đoán pocket trên đặc trưng **đóng băng** của mô hình co-folding. Đầu vào là chuỗi; mỗi protein gấp một lần, đặc trưng được lưu. Hai thân: Protenix-v2 (s và z) và ESMFold2 (z và ESMC-6B); bản chính dùng ESMFold2 vì trọng số Protenix-v2 chuyển sang giấy phép sở hữu. Nhãn: residue nằm trong site của ligand (≤ 5 Å). Bộ test PocketWatch tách theo ngày (site xuất hiện từ 2024-01-01), độ giống chuỗi, độ giống cấu trúc, tính "cryptic"; 1.275 chain, 1.562 pocket. AUPRC theo mục tiêu: P2Rank 0,477; VN-EGNN và UniSite-1D huấn luyện lại 0,598 và 0,595; zPocket tốt nhất 0,745. Trộn cặp (pair mixing) hơn đọc gộp 0,08 đến 0,12; đặc trưng đơn (single) thấp hơn. Tự ghi hạn chế: 71,6% pocket nằm ở nhóm có độ phủ cao nhất; AUPRC theo pocket tụt từ 0,803 (nhóm phủ cao nhất) xuống 0,327 (độ phủ dưới 20%); một seed; chỉ monomer. Kinase chỉ thấy một lần ở phụ lục; **không** có kết quả theo kinase, allosteric hay state (theo phần agent đã đọc) | A+ |
| **AF2BIND** (Nat Methods 2026; bản preprint 2023) | Đặc trưng pair representation của AlphaFold2 + hồi quy logistic cho vị trí gắn de novo, không cần MSA hay biết ligand | A |
| **Seq2Pocket** (Bioinformatics 2026-10) | Fine-tune PLM, làm mượt theo cấu trúc; đo trên LIGYSIS và CryptoBench | A |
| **Bonbon** (arXiv 2611.14504) | Mô hình nền 1,6 tỷ tham số huấn luyện trên cặp chuỗi protein–ligand, không dùng cấu trúc; zero-shot phân biệt orthosteric và allosteric (AUROC 0,834 ngoài phân phối); định vị residue bằng attention; có họ kinase (213 phức). Dùng AlphaFold 3 và Boltz-2 chỉ làm đối chứng | A+ |

**Đọc.** Ý tưởng chung "đặc trưng co-folding đóng băng → head theo residue" **đã có tiền lệ công bố** (zPocket, AF2BIND). Trong biên đã tìm, mình **không thấy** bản dùng Boltz-2, bản dành riêng cho kinase, bản nhận state làm đầu vào, hay bản chia 5 lớp ligand. Đây là "không thấy trong phạm vi đã tìm", **không** phải "chưa ai làm". `novelty_status = not_assessed`.

### B. Co-folding và trạng thái hình dạng của kinase

| Nguồn | Nội dung | Mức |
|---|---|---|
| **KinConfBench** (Sun và Head-Gordon, npj Drug Discov 2026-09) | 2.225 chain kinase, bốn mô hình (Boltz-2, Chai-1, Protenix, RoseTTAFold-All-Atom). Độ chính xác phân loại trạng thái khoảng 60 đến 80%; "mode collapse" khi lấy mẫu nhiều lần; đa dạng cấu trúc không đáng kể; **"apo-drift"**: đa số dự đoán kinase ở trạng thái không ligand | A |
| **Obendorf và cs.** (JCIM 2026-11-01; preprint 2026-05) | Chỉ dùng phức phát hành sau cutoff huấn luyện của mọi mô hình. Dấu hiệu trạng thái (activation loop, DFG/DYG) thường sai dù RMSD ligand thấp; template gắn nhãn trạng thái và MSA đã lọc giúp ở vài trường hợp, ít tác dụng ở trường hợp khác; ligand allosteric là điểm mù chung | A |
| **VsNsbench** (Acta Pharmacol Sin 2026) | AF3 dựng được cấu hình theo từng chất ức chế ở motif DFG với 75% thành công trong một ca khảo sát | A |
| **Suzuki và Amagasa** (JCIM 2026-09) | Nhân biểu diễn cặp với một số vô hướng trước thân Pairformer để lệch lấy mẫu cấu hình, trên AF3 và Boltz-2; 86 mục tiêu hai trạng thái (chuyển động domain, kênh vận chuyển). Không nhắc kinase trong abstract | A |
| Gorantla và cs. (bioRxiv 2026-09); Boltz-Perturb (bioRxiv 2026-08) | Fine-tune Boltz-1 để học trạng thái và vị trí allosteric của helicase WRN; nhiễu điều kiện lúc suy luận để tăng đa dạng pose | A |

**Đọc.** Thân co-folding **không đáng tin để tự cung cấp state** của kinase (KinConfBench, Obendorf). Điều này khớp với quyết định đã chốt của đề bài: state do người dùng đặt, không do mô hình đoán. Template gắn nhãn trạng thái là một đòn bẩy có bằng chứng một phần.

### C. Điểm mù allosteric (co-folding và PLM)

| Nguồn | Nội dung | Mức |
|---|---|---|
| Obendorf (mục B); **Parikh và cs.** (Cell Rep Phys Sci 2026-07) | AF3, Protenix, Boltz-2, Chai-1, DynamicBind đều có khoảng cách hiệu năng rõ giữa phức orthosteric và allosteric; giải thích bằng cảnh quan năng lượng (frustration) | A |
| **AlloSet và DiffDock-L-Allo** (Chen và cs., JCIM 2026-03) | Docking và co-folding huấn luyện chủ yếu trên phức orthosteric hay đặt ligand allosteric vào khe ATP; fine-tune cải thiện pose Type III/IV | A |
| **CAFE** (Purnomo, Sun, Head-Gordon, bioRxiv 2026-07) | Dùng chất chặn orthosteric (ADP cho kinase) để chuyển mảnh ligand sang vị trí allosteric và cryptic với Boltz-2, không tinh chỉnh sau. Toàn văn (2026-11-24, `sources/CAFE_full_text_notes_2026-11-24.md`): năm kinase, thư viện 232 mảnh cắt từ ligand tinh thể cộng 300 mảnh Enamine, 10 mẫu mỗi mảnh mỗi điều kiện; tỉ lệ mẫu ngoài khe ATP từ 11,7% lên 85,0%; không có nhãn theo residue và không có mô hình học | F (không gồm supplementary) |
| **Riedlová và cs.** (JCTC 2026-05); **Gatlin và cs.** (Protein Sci 2026-08) | PLM fine-tune và P2Rank trên 453 kinase: orthosteric (Type I, I½, II) bắt tốt, allosteric (Type IV) kém; frustration giải thích: site orthosteric nằm trong vùng ít frustration, site allosteric trong vùng frustration trung tính, cho dự đoán lan toả. Đây là dòng gốc của bộ dữ liệu của bạn | A |

**Đọc.** Điểm mù allosteric là **chung** cho PLM và co-folding. Vì vậy chưa có lý do từ tài liệu để chắc rằng thêm thông tin co-folding sẽ cứu được Type IV; CAFE cho một cách khai thác (chất chặn ADP) với bằng chứng trên năm kinase, là bài preprint đã đọc toàn văn nhưng chưa đọc supplementary; bài không thử trên kinome, không đối chiếu nhãn Kincore và không huấn luyện mô hình, nên chưa cho biết tần suất chạm theo residue có xếp hạng được residue dương của ta hay không.

### D. Ghi nhớ và rò rỉ của co-folding

| Nguồn | Nội dung | Mức |
|---|---|---|
| **Škrinjar và cs.** (Nat Struct Mol Biol 2026-05; preprint 2025) | Runs N' Poses: 2.600 phức phát hành sau cutoff huấn luyện; co-folding chủ yếu **ghi nhớ** pose ligand từ dữ liệu huấn luyện | A |
| **Masters và cs.** (Nat Commun 2025-10) | Ví dụ đối kháng: dự đoán đổi sai khi nhiễu hợp lý về hoá học và vật lý; gợi ý quá khớp với đặc điểm dữ liệu | A |
| **Klamt, PLI-Parallax** (bioRxiv 2026-09) | Kho toạ độ dự đoán (Chai-1, hai cấu hình Boltz-2, smina) cùng khoảng cách residue–ligand và 646 cấu hình đánh giá theo bảy họ cách chia; **có thể dùng cho chia dữ liệu chống rò rỉ** | A |

**Đọc.** Với một đặc trưng lấy từ Boltz-2 áp lên chain mà cấu trúc đã nằm trong dữ liệu huấn luyện của Boltz-2 (toàn bộ chain huấn luyện KinCoRe), đặc trưng của chain huấn luyện và của chain test **không cùng chất lượng**. Đây là rủi ro thiết kế số một và cần phép đo riêng (xem `03_new_topic.md`).

### E. Boltz-2 làm công cụ

Boltz-2 (Passaro và cs., bioRxiv 2025-06; abstract): có điều khiển bằng điều kiện phương pháp thực nghiệm, ràng buộc khoảng cách và template nhiều chuỗi; trọng số, suy luận, mã huấn luyện phát hành theo giấy phép mở. Đây là các "tay nắm" để đặt điều kiện theo state hoặc theo vị trí. Cutoff huấn luyện cấu trúc: PDB phát hành trước **2023-06-01**, đọc trong toàn văn preprint (Europe PMC PPR1039145) ngày 2026-11-21; mã và trọng số theo giấy phép MIT (README của repo).

Boltz-2 affinity và BoltzOmics (Ngo và cs. 2026): thuộc bài toán ái lực/biến thể, ngoài đề bài này.

## 4. Khả thi đến đâu (kết luận bị chặn bởi biên ở mục 2)

| Câu hỏi | Điều biên đã tìm cho thấy | Mức chắc |
|---|---|---|
| Có kỹ thuật làm được không? | Có tiền lệ đặc trưng đóng băng → head theo residue (zPocket, AF2BIND); Boltz-2 mở và có tay nắm điều kiện; dự án có GPU RTX 4060 Ti 16 GB, chi phí một lượt Boltz-2 **chưa đo** | trung bình |
| Có chỗ trống không? | Không thấy bản kinase-specific, có state, chia 5 lớp ligand, dùng Boltz-2. Chỉ trong biên đã tìm, chưa dò trích dẫn | thấp đến trung bình |
| Có rủi ro đã được ghi nhận không? | Có bốn: ghi nhớ (D), state sai (B), điểm mù allosteric chung (C), và lợi ích của zPocket tập trung ở pocket quen (A) | cao (nhiều nguồn, mức abstract) |

**Điểm quyết định:** lợi ích của đặc trưng co-folding có thể chỉ tồn tại ở nơi mô hình co-folding đã từng thấy pocket, tức ngược với mục tiêu của bạn (kinase chưa thấy, Type IV). Vì vậy câu hỏi nghiên cứu phải được đặt sao cho **phân biệt được** "thêm thông tin thật sự" với "ghi nhớ" (xem H1 trong `03_new_topic.md`).

## 5. Chưa làm, chưa chắc

- Chưa đọc toàn văn bài nào (zPocket và Bonbon một phần). Mọi số từ zPocket do agent đọc và có phần là tóm tắt do mô hình trích; cần mở lại bài trước khi dùng.
- Chưa mở kho mã, trọng số, dữ liệu mà zPocket liệt kê; chưa kiểm giấy phép ESMFold2.
- Chưa dò theo trích dẫn xuôi và ngược từ zPocket, Boltz-2, Obendorf; một người sàng; chỉ trang đầu mỗi truy vấn.
- Cutoff của Boltz-2 đã kiểm trong toàn văn; cutoff 2021-09-30 của AF3 vẫn từ nguồn thứ cấp.

## 6. Danh sách tài liệu

| Nguồn | DOI hoặc ID | Mức |
|---|---|---|
| zPocket, arXiv | arXiv:2610.17696 | A+ |
| AF2BIND, Nat Methods 2026 | 10.1038/s41592-026-03011-2 | A |
| Seq2Pocket, Bioinformatics 2026 | 10.1093/bioinformatics/btag778 | A |
| Bonbon, arXiv | arXiv:2611.14504 | A+ |
| KinConfBench, npj Drug Discov 2026 | 10.1038/s44386-026-00068-z | A |
| Obendorf và cs., JCIM 2026 | 10.1021/acs.jcim.6c02169 (preprint 10.64898/2026.05.06.723350) | A |
| VsNsbench, Acta Pharmacol Sin 2026 | 10.1038/s41401-025-01732-2 | A |
| Suzuki và Amagasa, JCIM 2026 | 10.1021/acs.jcim.6c02094 | A |
| Gorantla và cs., bioRxiv 2026 | 10.64898/2026.09.21.752570 | A |
| Boltz-Perturb, bioRxiv 2026 | 10.64898/2026.08.05.742877 | A |
| Parikh và cs., Cell Rep Phys Sci 2026 | 10.1016/j.xcrp.2026.103448 | A |
| Chen và cs. (AlloSet, DiffDock-L-Allo), JCIM 2026 | 10.1021/acs.jcim.5c02846 | A |
| CAFE, bioRxiv 2026 | 10.64898/2026.07.19.739466 | F |
| Riedlová và cs., JCTC 2026 | 10.1021/acs.jctc.6c00427 | A |
| Gatlin và cs., Protein Sci 2026 | 10.1002/pro.70714 | A |
| Škrinjar và cs., Nat Struct Mol Biol 2026 | 10.1038/s41594-026-01797-5 | A |
| Masters và cs., Nat Commun 2025 | 10.1038/s41467-025-63947-5 | A |
| Klamt (PLI-Parallax), bioRxiv 2026 | 10.64898/2026.09.06.749709 | A |
| Boltz-2, bioRxiv 2025 | 10.1101/2025.06.14.659707 | A |
| Kassis và cs. 2026 (các skill đã dùng) | arXiv:2609.00065 | bản ghi arXiv đã kiểm |
