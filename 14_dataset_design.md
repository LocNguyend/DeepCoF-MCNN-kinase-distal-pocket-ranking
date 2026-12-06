# 14. Thiết kế dataset: residue gắn ligand ngoài khe ATP của kinase (Type IV), bản nháp 1, 2026-11-25

Trạng thái: nháp cho Nguyễn Đức Lộc quyết. Mọi số đếm lấy từ một file do script ghi: `dataset_v2/n1_type4_counts_2026-11-25.txt` (script `tools/n1_type4_counts.py`). Chỗ nào không có số đo thì ghi "chưa đo". Soạn bằng `my-dataset-selection`. Tài liệu coi đây là **đề tài mới**; các file 01 đến 13 không dùng làm căn cứ, chỉ lấy lại số đo khi nói rõ nguồn.

## 0. Tóm tắt

- **Cần gì:** một bảng theo từng residue của kinase: residue đó có nằm trong 4 Å của ligand Type IV (ngoài khe ATP, Kincore gọi là "Allosteric") trong một cấu trúc tinh thể hay không.
- **Dùng để làm gì:** (1) huấn luyện và chấm ESM-2 chạy riêng; (2) chấm phương pháp Boltz-2 đặt mảnh dò; (3) đặt kết quả cạnh mốc Type IV AUPR 0,072 của Riedlová–Gatlin.
- **Quyết định:** dùng bảng `dataset_v2/c1_protein_labels_typeIV58.tsv` (**58 protein người** dài ≤ 1.132 aa, 45 cụm, 1.295 residue dương trên 35.188 residue, tỉ lệ dương 0,0368; bảng 68 protein `c1_protein_labels_typeIV.tsv` giữ làm lịch sử, xem quyết định 12 ở mục 11). Ba tầng chấm: toàn bộ (T0), chỉ ligand giống thuốc (T1), đối chứng từng thuốc (T2).
- **Giới hạn lớn nhất:** Boltz-2 học từ PDB nên có thể đã thấy các cấu trúc tạo ra nhãn. Thiết kế này **không có tầng nào tách việc đó** (Lộc bỏ tầng theo mốc ngày, 2026-11-25); kết quả Boltz-2 phải được đọc kèm giới hạn này.

## 1. Dataset cần đáp ứng gì (bảng yêu cầu)

| Mục | Giá trị | Loại | Nguồn |
|---|---|---|---|
| Đơn vị dự đoán | residue của chuỗi UniProt đầy đủ | quyết định | Lộc, 2026-11-25 |
| Nhãn | dương = trong 4,0 Å của một ligand mà Kincore xếp Type IV, ở bất kỳ cấu trúc nào, mọi ngày | quyết định | `c1_merge_typeIV.py` |
| Số 0 nghĩa là | **chưa có ai kết tinh ligand ở đó**, không phải "không gắn được"; residue chỉ chạm Type III cũng là 0 (đã đếm 18 protein trên bảng 104 cũ; chưa đếm lại cho 58) | quyết định | Lộc chọn "Coi là 0" |
| Nhiễu nhãn đã biết | nhãn gồm cả phụ gia và chất nhỏ; 14 trong 58 protein không có ligand Type IV nào giống thuốc | đo | counts, mục "whose every Type IV ligand" |
| Test khác train ở | độ giống chuỗi (cụm 30%), theo protein | quyết định | split k5 |
| Công cụ đóng băng | **ESM-2 650M**: chỉ đọc chuỗi, không thấy nhãn. **Boltz-2**: học từ PDB, mốc huấn luyện không dùng trong thiết kế này | văn liệu / dự án | mốc ESM-2 chưa kiểm lại |
| Cỡ cần | không đặt luật dừng; Lộc bỏ ngày 2026-11-25 | quyết định | Lộc |
| Giấy phép | PDB mở theo hiểu biết chung, chưa kiểm lại; Kincore, LIGYSIS chưa kiểm | chưa đo | |

## 2. Ý của Lộc (nguyên văn)

| # | Ý | Dùng ở | Trạng thái |
|---|---|---|---|
| U1 | "tìm ra các binding site (residue) có gắn kết tinh của toàn bộ protein kinase" | mục 1, 6 | dùng, thu hẹp bởi U2 |
| U2 | "làm hướng B" (chỉ túi ngoài khe ATP) | nhãn Type IV | dùng |
| U3 | "có ví dụ làm với 1 protein kinase cụ thể không -> gắn với 1 loại bênh nào đó" | tầng T2 (ABL1, bệnh CML) | dùng |
| U4 | "bỏ luôn type 3 khỏi dataset đi" | nhãn | dùng |
| U5 | "Coi là 0" (residue chỉ chạm Type III) | mục 1, 10 | dùng |
| U6 | "không cần luật này -> cứ làm thôi" (luật dừng) | mục 9 | dùng |
| U7 | "vẫn đặt [mốc Riedlová–Gatlin]", "vẫn phải so với dùng esm 2 riêng" | mục 8, 11 | dùng |
| U8 | "không so sánh gì cả, làm như 1 đề tài mới" | cả tài liệu | dùng, trừ phần U7 |
| U9 | "104 protein kinase đấy là của người" rồi "Chỉ lấy người" | bảng nhãn: 68 protein người, rồi 58 sau quyết định 12 (2026-11-26) | dùng |
| U10 | "xóa tất cả thứ liên quan theo mốc 2023-06-01 để tách trí nhớ của Boltz-2" | mục 5, 8, 9, 10 | dùng |

## 3. Biên tìm kiếm

Phiên này **không tìm lại** tài liệu hay CSDL. Nguồn lấy từ các file dự án đã có (đọc mức nào xem cột cuối mục 4) và từ số đo hôm nay trên file local: `b1_kinase_entries_2026-11-21.tsv` (PDB), `b3_ligand_contacts.tsv`, `c1_protein_labels_typeIV.tsv`, `mmseqs_hits_fullrule_117.tsv`, `c4_clusters_human68.tsv`, `c4_split_k5_human.tsv`. Chưa dò theo trích dẫn. Không tuyên bố mới hay đầu tiên.

Thêm 2026-11-25, theo lời Lộc: đọc **toàn văn** một bài Lộc đưa (Parikh…Verkhivker, Cell Rep Phys Sci 2026;7(8):103448, PMC13560746; tải XML từ Europe PMC). Trong toàn văn đó, bịt khe orthosteric chỉ có ở phần Thảo luận như hướng tương lai, và không có mảnh dò. Đây là kết quả đọc một bài, **không** phải tìm kiếm có biên; chưa có đợt tìm văn liệu cho "co-folding + mảnh dò + allosteric". Phần bổ sung S1 đến S16 và mã Zenodo/GitHub của bài chưa mở.

**Đợt tìm văn liệu có biên, 2026-11-25** (theo yêu cầu của Lộc, `my-paper-lookup`). Kho: Europe PMC (gồm PubMed, PMC và preprint bioRxiv/Research Square), từ 2024-01-01 đến 2026-11-25. Truy vấn: 6 truy vấn rộng (xếp theo số trích dẫn, nhiều kết quả lạc đề, chỉ dùng để dò) rồi 5 truy vấn hẹp trong tiêu đề và tóm tắt, xếp theo độ liên quan, mỗi truy vấn đọc 20 kết quả đầu: (R1) co-folding/Boltz/AlphaFold3 với allosteric/cryptic, 69 kết quả; (R2) co-folding với fragment/probe/hotspot, 133; (R3) co-folding với kinase, 120; (R4) kinase + allosteric + dự đoán binding site hoặc language model, 44; (R5) cryptic pocket + co-folding hoặc deep learning, 29. Kiểm chéo: một truy vấn OpenAlex (102 kết quả, chỉ đọc 10 đầu) và một truy vấn arXiv (0 kết quả). Chưa tìm: Semantic Scholar, ChemRxiv, trích dẫn xuôi từ các bài dưới đây, các từ khóa ngoài danh sách trên, và tiếng khác tiếng Anh. Chỉ đọc tên và tóm tắt các kết quả; toàn văn chỉ đọc cho CAFE.

## 4. Thẻ kiểm từng nguồn

| Nguồn | Đơn vị | Nhãn | Cỡ | Ghi chú | Mức đọc |
|---|---|---|---|---|---|
| RCSB PDB (vũ trụ) | entry | không có nhãn ngoài khe ATP | 10.027 entry, tối đa 2.222 UniProt (cận trên: lọc EC/PFAM chưa tách kinase thật) | đo 2026-11-25 từ file b1 | metadata |
| Kincore (bảng Human và Nonhuman, local; bảng nhãn chỉ giữ protein có trong bảng **Human**) | chuỗi | loại ligand: Type III, Type IV | người, Type IV: 471 entry, 899 dòng ligand, 378 mã ligand khác nhau (bảng cũ 104 protein có 629 entry, 1.136 dòng, 507 mã; phần Nonhuman đã bỏ) | đo từ b3 và log c1; nhãn Type IV lấy ở đây | bảng |
| KinCoRe (Riedlová–Gatlin) | phức | Type I đến IV | 10.301 phức, 453 kinase người; không trùng lặp: Type IV 89 | số của họ, chưa tải; dùng làm **đáp án kiểm bộ gán nhãn**, không làm dữ liệu | toàn văn (theo file 12) |
| LIGYSIS | chuỗi | mọi site gắn | local 29 MB, chưa mở | họ dùng để huấn luyện, lọc 30% | chưa đọc |
| Parikh…Verkhivker 2026 (bộ benchmark co-folding allosteric) | phức, chấm sai lệch pose ligand | phức "type III/IV" từ KinCoRe (217) + 136 chất ức chế kinase allosteric + PLA/ASD; **gộp Type III và IV**; số sau lọc không khớp trong bài (321 so với 503 phức); số kinase độc lập không nêu | Zenodo 18424406, 20422508 và GitHub; **không có file cấu trúc**, chỉ kết quả dự đoán và kịch bản; chưa tải, chưa kiểm giấy phép | toàn văn (F), phần bổ sung chưa đọc |
| **CAFE**: Purnomo, Sun, Head-Gordon, bioRxiv 2026-07-21 (preprint, chưa thấy bản phản biện), DOI 10.64898/2026.07.19.739466 | cặp kinase × mảnh dò, chấm bằng khoảng cách tâm khối tới ligand allosteric đã biết (≤ 5 Å) | **bịt khe ATP bằng ADP** (hoặc ligand Type I) trong đầu vào Boltz-2, thả mảnh dò; 5 kinase (AKT2, CDK2, CHEK1, CSNK2A1, MAPK14); mảnh dò là mảnh BRICS cắt từ chính ligand đã kết tinh (116 + 116) cộng 300 mảnh Enamine; 10 mẫu mỗi cặp; có dùng MSA; tỉ lệ mảnh dò ra ngoài khe ATP tăng từ 11,7% lên 85,0% (phần Giới thiệu) trong khi phần Kết quả ghi 17,6% lên 89,6% cho nhóm mảnh allosteric: hai số này chưa đối chiếu được; ipTM của Boltz-2 không phân biệt được pose orthosteric và allosteric | mã công khai (github THGLab, chưa mở); không có chấm theo residue, không có đường cơ sở chỉ-chuỗi | toàn văn (F); phần bổ sung chưa đọc |
| Riedlová…Verkhivker, Protein Sci 2026 (DOI 10.1002/pro.70714), J Chem Theory Comput 2026 (10.1021/acs.jctc.6c00427), bioRxiv 2026-01 | residue, ESM2-650M tinh chỉnh, 453 kinase | tóm tắt bản bioRxiv ghi AUPR allosteric = **0,06** (AUROC 0,70); mốc của Lộc là 0,072 | phải đối chiếu lại số 0,072 với bản nào; bản tạp chí chưa đọc toàn văn | tóm tắt (A) |
| Các bài liên quan đã thấy, chỉ đọc tóm tắt hoặc tên: Lazou 2026 Commun Biol (AF3 và cryptic pocket: có ligand thì mô hình cho ra túi cryptic); Chen và Zhang 2025 JCIM (docking mù tìm allosteric trên CDK2); AF2BIND, Nat Methods 2026 (dự đoán binding site từ biểu diễn cặp của AF2); "Benchmarking Boltz-2 for relative kinase-inhibitor interaction patterns", npj Drug Discov 2026; KinConfBench 2026 | | | | | tên/tóm tắt |
| AlloSet, AlloGNN, BioLiP | | | chưa đo | không dùng | |

## 5. Cổng cứng và độ khớp

| Cổng | Kết quả | Bằng chứng |
|---|---|---|
| (a) Nhãn đúng nghĩa | **một phần**: là "đã có phân tử ở đó trong tinh thể", lẫn phụ gia | 16 protein chỉ có ligand Type IV không giống thuốc |
| (b) Giấy phép | chưa kiểm | |
| (c) Rò rỉ với ESM-2 | không có đường nhãn vào đặc trưng: ESM-2 chỉ đọc chuỗi | thiết kế `e0_embed.py` |
| (c) Rò rỉ với Boltz-2 | **không tách**: Boltz-2 có thể đã thấy cấu trúc của nhãn; thiết kế không có tầng theo ngày (Lộc bỏ, 2026-11-25) | không có phép đo |
| (c) Nhãn test không vào đặc trưng | đạt nếu mỗi fold chỉ huấn luyện bằng nhãn phần train | `e0_train.py`, selftest qua |
| (d) Đơn vị độc lập | 58 protein, **45 cụm**, 39 cụm chỉ có một protein, cụm lớn nhất 9 protein giữ 40,5% số dương | counts |

## 6. Quyết định: dùng, chỉnh hay dựng

- **Dựng riêng (đã xong):** không nguồn nào có sẵn nhãn Type IV theo số UniProt, từng ligand. Bảng `c1_protein_labels_typeIV.tsv` là kết quả; chỉ giữ protein người; ánh xạ số residue sạch (613/614 chain khớp UniProt từ 95%, 1 chain 90 đến 95%, 0 chain bị loại; 6.779/6.787 contact ánh xạ được).
- **Chia lại (2026-11-25, theo lời Lộc):** cụm và 5 fold được làm lại chỉ trên 68 protein bằng `tools/c4_split_human.py`: giữ các hit luật full (identity ≥ 0,30, coverage ≥ 0,8 cả hai chuỗi) của lượt MMseqs2 trên 117 chuỗi khi cả hai protein đều thuộc 68 (42 hit), nối single linkage, rồi xếp 5 fold ngoài bằng đúng luật của `c4_split_k5.py`. Luật validation đã đổi theo lời Lộc (luật cũ chỉ cho 4 protein validation ở ba fold): các cụm ngoài fold test được xếp vào 5 bin cân theo số protein trước, bin validation là bin có tổng hai độ lệch tương đối (số protein, số dương) so với 20% của phần còn lại nhỏ nhất. Luật này được chọn sau khi đã thấy kích thước phần validation, không dựa vào kết quả mô hình nào. Kết quả: 53 cụm, `dataset_audit.py split` không thấy chồng lấn ở cả 5 fold. Số protein validation mỗi fold: 12, 11, 10, 11, 10 (208 đến 258 dương).
- **Làm lại lần hai (2026-11-26, theo quyết định 12):** trên 58 protein bằng `tools/c4_split_human58.py` (cùng luật, 38 hit giữa 58 protein, 45 cụm, `dataset_audit.py split` không chồng lấn). Fold test 9/7/13/14/15 protein, 524/193/193/193/192 dương; validation 10, 10, 9, 8, 8 protein (140 đến 284 dương). Nhãn 58 protein dựng bằng `tools/c1_merge_typeIV58.py` và bằng đúng phần tương ứng của bảng 68 (script tự kiểm).
- **KinCoRe:** chỉ dùng kiểm bộ gán nhãn (trước đây tái tạo 621/621 chain Type IV của nhãn cũ).
- **LIGYSIS:** chưa dùng; xem quyết định 4.
- **Chưa biết và cách đo rẻ nhất:** (i) TYK2 (túi JH2, deucravacitinib) không có trong bảng, chưa rõ vì sao: tra bảng Kincore.

## 7. Kế hoạch dựng phần còn thiếu

| Bước | Vào | Ra | Kiểm |
|---|---|---|---|
| B1 cờ giống thuốc theo residue, mọi ngày | `c1_merge_typeIV.py` | cột `pos_drug` (đã có trong bảng: 985 trong 1.295 residue dương) | 44 protein, 35 cụm, khớp mục 9 |
| B2 đáp án từng thuốc (T2; đã có `dataset_v2/c1_ligand_positions_typeIV.tsv`, 899 dòng ligand, số UniProt, 2026-11-25; ca chính AKT1 ở `15_application_story.md`) | cấu trúc phức của chính thuốc, ≤ 4 Å | tập residue theo thuốc | ABL1: ligand AY7 ở 5MO4 (tên asciminib theo `chemcomp_cache.json`, bản chép từ điển thành phần hóa học của PDB, công thức C20H18ClF2N5O3; chưa kiểm trực tiếp trên RCSB) chạm 18 residue, đều nằm trong nhãn |
| B3 đặc trưng ESM-2 650M cho 58 protein | chuỗi | `.npy` | không ghi đè đặc trưng cũ; cần server hoặc tải ~2,6 GB (ước, chưa đo) |
| B4 bảng Q của Boltz-2 cho 58 protein (lượt chạy hiện tại nhắm 68, dừng ở 58 theo quyết định 12) | lượt chạy Q trên server | tần suất chạm theo residue | đo 2026-11-26 04:05 UTC trên server: 55 trong 68 protein người đã xong (ULK1 đang chạy, ABL1 và JAK2 kế tiếp; 10 protein dài hơn 1.132 aa không chạy). Đo 2026-11-25 10:37 UTC: 48 trong 68 protein người đã xong (82 + 1 protein trong lượt cũ, kể cả loài khác); lượt cũ (117 protein) đã dừng theo lời Lộc và chạy lại chỉ cho 68 protein người, còn 20 protein (857 đến 1.711 aa); GPU server 16.380 MiB, đã đo đỉnh 14.775 MiB ở 822 aa, nên protein dài hơn có thể hết bộ nhớ (lỗi ghi vào `q_qc.tsv`, không tự chạy lại) |

Mọi tải về cần bạn đồng ý trước.

## 8. Thiết kế chia và các tầng chấm

- **Chia:** 5 fold theo cụm (30% identity, MMseqs2, luật full), mỗi protein một vai ở mỗi fold, điểm out-of-fold. `dataset_audit.py split` cho cả 5 fold: không có protein hai vai, không cụm nào nằm cả hai phía.
- **Đơn vị chấm:** cụm (chính) và protein; micro chỉ kèm theo. Không chấm theo hàng.
- **Ba tầng chấm trên cùng bảng:**
  - **T0:** mọi nhãn Type IV. Tầng này đặt cạnh mốc 0,072 và cạnh ESM-2 riêng.
  - **T1:** chỉ residue chạm ligand giống thuốc (B1). Tách phụ gia.
  - **T2:** từng thuốc đã biết trong phạm vi một protein (ABL1 với CML, EGFR, AKT1, PDPK1, SRC; AURKA chỉ khi đáp án là ligand nhỏ, vì túi TPX2 là giao diện protein, chưa kiểm). Không lấy trung bình toàn kinome.
- **Điều còn dùng chung giữa train và test** (đã đo trước cho 117 protein): họ hàng vùng kinase còn lại 109/117; chưa đo lại cho 58.
- **Fold 0 là một cụm duy nhất** (C001: p38, ERK2, CDK2, CK2…): 9 protein, tỉ lệ dương 0,155, các fold khác 0,017 đến 0,039.

## 9. Số đo (từ file counts)

| | Protein | Cụm |
|---|---|---|
| Có trong bảng, có ≥ 1 residue dương (người) | 58 | 45 |
| Có ≥ 1 ligand Type IV giống thuốc | 44 | 35 |
| Có ≥ 1 residue dương từ ligand giống thuốc (T1) | 44 | 35 |
| Mọi ligand Type IV đều không giống thuốc | 14 | 14 |

Residue dương 1.295 (giống thuốc 985). Dòng ligand Type IV 862, giống thuốc 659. (Bản 68 protein: 1.473 dương, 1.115 giống thuốc, 899 dòng, 679 giống thuốc.)

Theo fold (phần test; protein/cụm/dương/residue): fold 0 9/1/524/3.375; fold 1 7/6/193/4.946; fold 2 13/12/193/7.517; fold 3 14/13/193/7.967; fold 4 15/13/192/11.383.

Không chạy `dataset_audit.py count`: lệnh đó cần ngày trước/sau mốc, đã bỏ cùng tầng theo mốc; luật dừng cũng đã bị Lộc bỏ.

## 10. Rủi ro

1. **Nhãn là "đã có phân tử ở đó", không phải túi gắn thuốc.** 14/58 protein chỉ có ligand Type IV không giống thuốc.
2. **Boltz-2 có thể nhớ.** Thiết kế không có tầng nào tách việc này; kết quả Boltz-2 phải đọc kèm giới hạn đó.
3. **Chọn theo "có ligand":** chỉ kinase đã được kết tinh với ligand Type IV mới có dương; kinase chưa ai thử bị bỏ ra ngoài. Kết quả không nói gì về kinase đó.
4. **Ít đơn vị độc lập:** 45 cụm, 39 cụm chỉ một protein; mỗi fold test chỉ có 7 đến 15 protein và mỗi phần validation 8 đến 10 protein, nên AUPR theo fold sẽ nhảy và việc dừng sớm dựa trên ít protein.
5. **Residue chỉ chạm Type III gán 0:** đã đếm 18 protein trên bảng 104 cũ (chưa đếm lại cho 58); dạy mô hình sai ở vùng cạnh khe ATP.
6. **Một cụm lớn** (C001) giữ 40,5% số dương và chiếm trọn fold 0.
7. **Mốc 0,072 không so trực tiếp được:** khác dataset (KinCoRe, 453 kinase), khác cách chia, khác cách gộp điểm. Báo là mốc tham khảo.
8. **Ý "bịt khe ATP bằng ADP, thả mảnh dò vào Boltz-2" đã được làm trên 5 kinase (CAFE, 2026-07).** Trong biên tìm kiếm ở mục 3, đây là bài gần nhất và nó trùng cả thiết kế bịt khe lẫn chất bịt (ADP). Phần còn lại của đề tài này khác ở bốn điểm, chưa thấy trong CAFE: (a) quy mô 58 kinase người thay vì 5; (b) chấm theo từng residue bằng AUPR với nhãn Type IV từ mọi cấu trúc kinase, thay vì khoảng cách tâm khối tới ligand của vài cấu trúc; (c) có đường cơ sở chỉ-chuỗi ESM-2; (d) mảnh dò chung F1 đến F3, không cắt ra từ chính ligand allosteric (mảnh BRICS của CAFE có thể rò đáp án). Chưa nhận "mới": CAFE là preprint, mới đọc một lần, phần bổ sung và mã chưa mở, và biên tìm kiếm có giới hạn. Điều CAFE cho thấy cần tính đến: ADP ổn định hơn ATP (chọn ADP là hợp lý); mảnh nhiều nitơ và vòng thơm vẫn bị kéo vào khe ATP (chọn mảnh dò cần kiểm); với CDK2 mảnh dò ra khỏi khe ATP nhưng gần như không vào túi allosteric đã biết mà vào vùng bề mặt khác (ở bài này gọi là cryptic): với nhãn Type IV, những lần như vậy đếm là dương tính giả.
9. **Bằng chứng ngoài rằng Boltz-2 yếu ở túi allosteric** (Parikh…Verkhivker 2026, cùng nhóm với Riedlová–Gatlin nên không độc lập): đặt đúng ligand đã biết, Boltz-2 sai lệch pose nhiều nhất trong năm mô hình (khoảng 5 đến 10 Å, thành công ở ngưỡng 2 Å là 23 đến 24% trên hai bộ ASD/PLA). Đó là câu hỏi khác (biết ligand, đo pose) nên không kết luận thay cho câu hỏi đặt mảnh dò, nhưng làm tăng khả năng nhánh Boltz-2 yếu. Bộ lọc thời gian của họ là "sau 2020", không bảo đảm Boltz-2 chưa thấy các cấu trúc đó, nên số của họ có thể được trí nhớ hỗ trợ; thiết kế của dự án này cũng không tách việc đó.
10. **Bảng đã lọc chỉ giữ protein người (Lộc chọn 2026-11-25), nên nhỏ hơn bảng ban đầu 104 protein.** Bảng 104 lẫn 36 protein chỉ có ở bảng Kincore Nonhuman (tra UniProt: 35 loài khác như chuột 9, Arabidopsis 4, chuột cống 3, M. tuberculosis 3, bò 2, nấm men 2, và 12 loài mỗi loài một, cùng 1 mã A9UJZ9 không có entry) với 545 residue dương. Đã bỏ chúng; 1.473 residue dương còn lại giống hệt phần tương ứng của bảng 104. Hệ quả: 53 cụm thay vì 76 (rồi 45 cụm sau khi cắt xuống 58 protein, quyết định 12), fold 0 vẫn là một cụm (9 protein), mỗi fold test nhỏ hơn. "Người" dựa vào bảng Kincore Human, chưa kiểm từng protein một với UniProt cho 68 mã (đã kiểm 68 Homo sapiens trên bảng 104 cũ).

## 11. Quyết định để Lộc chốt (mặc định đề xuất)

1. **Tầng nào là số chính?** Mặc định: T0 làm số chính để đặt cạnh 0,072, T1 báo cạnh bên.
2. **Fold 0 (một cụm, tỉ lệ dương 0,155):** mặc định giữ và báo riêng.
3. **Điểm tổng:** mặc định macro theo cụm; macro theo protein và micro báo kèm.
4. **Có thêm LIGYSIS (lọc 30%) làm tập huấn luyện độc lập kiểu của họ?** Mặc định: chưa. Làm thì so với 0,072 sát hơn nhưng thêm một dataset và một nhãn khác nghĩa.
5. **Protein chỉ có Type III** (13 protein trên bảng 117 cũ, chưa đếm lại riêng người): mặc định không đưa vào, vì không có nhãn Type IV.
6. **Cách chạy ESM-2 650M** (upload lên server hoặc tải về): mặc định upload lên server, vì đặc trưng đã có ở đó.
7. **Dùng dữ liệu Zenodo của Parikh…Verkhivker làm tập kiểm thêm?** Mặc định: chưa. Nhãn của họ gộp Type III và IV, không có file cấu trúc, số liệu trong bài không khớp nhau; cần tải và kiểm giấy phép trước.
8. **Đợt tìm văn liệu có biên: đã làm 2026-11-25** (mục 3). Kết quả: CAFE đã làm bịt khe bằng ADP cộng mảnh dò trên 5 kinase. Mặc định: giữ đề tài nhưng viết lại câu hỏi cho khác CAFE ở quy mô, chấm theo residue, và đường cơ sở ESM-2; không viết "mới".
9. **Đối chiếu số 0,072 với bản nào của Riedlová–Gatlin** (bản bioRxiv ghi 0,06): mặc định đọc toàn văn bản Protein Sci 2026 (cc by) rồi chốt số và bảng nào.
10. **Đọc phần bổ sung và mã của CAFE** (github THGLab) để biết chính xác mảnh dò, số mẫu, cách chọn kinase: mặc định có, vì chọn F1 đến F3 phụ thuộc vào đó. Cần bạn đồng ý tải.
11. **Chỉ lấy protein người: ĐÃ CHỐT** (Lộc, 2026-11-25), 68 protein, 53 cụm. Chưa còn việc mở ở mục này.
12. **Dừng ở 58 protein: ĐÃ CHỐT** (Lộc, 2026-11-26). Lý do là tính toán: thời gian Boltz Q mỗi protein tăng vọt khi dài trên khoảng 900 aa (913 aa: 1,25 giờ; 1.038 aa: 4,4 giờ; GPU 16.380 MiB gần đầy). Bộ dữ liệu là 58 protein, độ dài ≤ 1.132 aa (đến ABL1 và JAK2/O60674 ở hàng đợi); bỏ 10 protein dài hơn: BMP2K, ABL2, TYK2, EGFR, GAK, IGF1R, MET, DAPK1, ALK, CDC42BPB (139 dương, 11.226 residue). Còn lại 58 protein, 45 cụm, 35.188 residue, 1.295 dương (3,7%). **Hậu nghiệm:** quyết định sau khi thấy thời gian chạy, trước khi có kết quả mô hình nào; ghi rõ là giới hạn tính toán, không phải tiêu chí khoa học. Hệ quả: không còn EGFR; ABL2 (cùng cụm với ABL1) mất; fold chia lại bằng `tools/c4_split_human58.py` (`c4_clusters_human58.tsv`, `c4_split_k5_human58.tsv`): fold test 9/7/13/14/15 protein, 524/193/193/193/192 dương; validation 8 đến 10 protein. Các bản 68 giữ nguyên làm lịch sử. **Chưa sửa theo:** manuscript, `claims.csv`, gói E0, `n1_type4_counts`, `methods_counts_typeIV.py`, `15_application_story.md`.

## 12. Không hứa

- Không hứa residue dương là túi gắn được thuốc; không nói gì về ái lực, tư thế gắn hay tác dụng ức chế.
- Không tìm túi mới: mọi phép đo là tìm lại túi đã biết.
- Không hứa Boltz-2 hơn ESM-2, và không hứa vượt 0,072.
- Không phát biểu lâm sàng. ABL1 và CML chỉ là ví dụ minh họa.
- Chưa kiểm: giấy phép các nguồn, mốc huấn luyện của ESM-2, TYK2 vì sao vắng, và họ hàng vùng kinase còn lại giữa train và test trên 58 protein.
