# 15. Gắn mô hình vào một bài toán thực: chọn kinase quan trọng, phổ biến, có thuốc (bản nháp 2, 2026-11-25)

Trạng thái: **ứng viên**, nháp cho Nguyễn Đức Lộc quyết. Soạn theo `my-hypothesis-generation` (mục "bài toán thực, ứng dụng, đối thủ"). Việc nêu tên bệnh và thuốc **không** làm đề tài thành lâm sàng: không có chẩn đoán, liều, điều trị hay tiên lượng; mọi cổng an toàn và đạo đức giữ nguyên. Số của dữ liệu lấy từ file do script ghi hoặc đo trong phiên này. Điều từ tài liệu chỉ đọc ở mức tóm tắt (Europe PMC), và điều từ trí nhớ của mình được ghi là "chưa kiểm".

Bản 1 chọn ABL1/CML/asciminib; bạn chọn "ca khác" rồi hỏi "kinase nào thực sự quan trọng, phổ biến, có thuốc". Bản này trả lời câu đó trước, rồi chọn ca theo ba tiêu chí của bạn cộng một tiêu chí bắt buộc của dự án: **nhãn Type IV phải có ligand thật ở kinase đó**.

## 1. Kinase nào quan trọng, phổ biến, có thuốc (và có nằm trong nhãn của dự án không)

- **Mức chung (tóm tắt Roskoski 2024, 38216005):** 80 thuốc ức chế kinase được FDA duyệt, nhắm khoảng hai chục kinase, đa số cho ung thư. Bài tóm tắt không cho số thuốc theo từng kinase, nên thứ hạng "quan trọng" bên dưới là **nhận định của mình từ kiến thức chung, chưa kiểm số liệu** (bệnh phổ biến nào, bao nhiêu thuốc).
- **Quan trọng và có thuốc là một chuyện, nhưng thuốc gắn ngoài khe ATP là chuyện khác.** Tóm tắt 33459177 nói mọi thuốc EGFR đã duyệt đều là loại cạnh tranh ATP; 32432477 nói sáu thuốc được duyệt cho kháng thuốc do đột biến tại chỗ nhắm Bcr-Abl T315I, EGFR T790M, ALK L1196M. Nghĩa là câu chuyện "thuốc allosteric thật" hiếm.

| Kinase (có trong bảng 68; **EGFR, ALK, MET, TYK2 bị bỏ khỏi dữ liệu 58 từ 2026-11-26**, xem file 14, quyết định 12) | Quan trọng và phổ biến (từ tài liệu hoặc trí nhớ) | Thuốc | Ligand ngoài khe ATP trong nhãn Type IV (đo) | Khớp nhãn |
|---|---|---|---|---|
| **EGFR** (P00533; 1.210 aa, **không còn trong dữ liệu 58**) | ung thư phổi không tế bào nhỏ; cao nhất trong danh sách (trí nhớ, chưa kiểm số) | nhiều thuốc cạnh tranh ATP; chất allosteric chống kháng thuốc (EAI-045 và họ khác) mới ở mức nghiên cứu (32943545, 35422503) | 3 mã (0WM, ANP, YY3) + chất phụ PEG (PE5 ở 8 entry, PDO ở 2); 29 residue dương từ ligand giống thuốc | **kém**: các chất allosteric kiểu JBJ, VNS, 9LL, YW5 (75 hàng) bị Kincore xếp **Type 3** nên đã bị loại khỏi nhãn theo quyết định bỏ Type 3 |
| **AKT1** (P31749) | con đường PI3K/AKT bị kích hoạt trong ung thư vú và khác; thử nghiệm pha 3 capivasertib thêm vào fulvestrant ở ung thư vú HR dương (37256976, tóm tắt); phê duyệt: chưa kiểm | chất ức chế AKT cạnh tranh ATP ở pha 3; chất ức chế AKT allosteric MK-2206 thử pha 2 ở ung thư vú (31277699) | 14 mã ligand giống thuốc, 16 entry, 33 residue dương (đều từ ligand giống thuốc), gồm borussertib (G4K), XOO, 6S1, IQO | **tốt** |
| **ABL1** (P00519) | CML, khoảng 15% ung thư bạch cầu người lớn (tóm tắt 35751859) | asciminib (túi myristoyl) được duyệt (35041175, tóm tắt) | 8 mã, 9 entry, 41 residue dương; ligand AY7 là asciminib theo bản chép từ điển hóa học PDB | tốt, **nhưng** protein dài 1.130 residue, lượt chạy Boltz Q chưa tới và có thể hết bộ nhớ GPU 16 GB |
| BTK (Q06187), ALK (Q9UM73), KIT, MET, BRAF, MAP2K1 | có thuốc ATP (BTK, ALK, KIT, MET, BRAF; MEK1/2 gắn túi sát khe ATP); trí nhớ, chưa kiểm | có | 2 đến 3 mã mỗi kinase (BTK 17 residue dương, ALK 19, KIT 11) | yếu, ít ligand; chưa xét kỹ |
| TYK2 (túi JH2) | thuốc allosteric duyệt (trí nhớ, truy vấn tìm kiếm lúc đó hết thời gian nên **chưa kiểm**) | có | **không có trong bảng**, chưa rõ vì sao | loại |

**Trả lời thẳng:** kinase quan trọng và phổ biến nhất trong danh sách là EGFR, nhưng nó **không dùng được làm ca đối chứng của hướng B** vì các chất allosteric của EGFR nằm ở túi sát khe ATP (Type 3), đã bị loại khỏi nhãn. Muốn dùng EGFR phải đưa Type 3 trở lại cho riêng câu chuyện này, đó là quyết định của bạn và đổi nghĩa nhãn. Trong các kinase còn lại, **AKT1** vừa liên quan bệnh phổ biến (ung thư vú), vừa có thuốc đang thử, vừa có nhãn Type IV tốt.

## 2. Ca chính, Lộc chốt 2026-11-25: AKT1 (ung thư vú, con đường PI3K/AKT)

Lý do chọn, theo dữ liệu của dự án (`dataset_v2/`):
- AKT1 có 480 residue, 16 entry, 14 mã ligand giống thuốc, 33 residue dương; AKT2 (P31751, 19 dương) cùng cụm H005 và cùng nằm **fold 4** (test) nên họ hàng gần nhất cũng ngoài huấn luyện.
- Cả AKT1 và AKT2 đã có kết quả Boltz Q (theo `q_qc.tsv` trên server lúc 10:37 UTC), và 480 residue vừa GPU nên không bị rào cản bộ nhớ của ABL1.
- AKT2 là một trong 5 kinase của CAFE (nên có thể so đối đầu, mục 5).
- Ligand allosteric có tên: borussertib (G4K) nằm trong nhãn của AKT1.

Rào cản của ca này (chưa giải quyết): (1) không có thuốc allosteric đã duyệt cho AKT trong những gì mình đọc, chỉ có thử nghiệm (MK-2206 pha 2); (2) ABL1 vẫn là ca duy nhất mình thấy có thuốc allosteric đã được duyệt nằm trong nhãn Type IV (asciminib), nên giữ làm ca thứ hai; (3) việc ligand nào gắn túi nào đã đo ở mục 2b, nhưng gọi tên túi là "giữa miền PH và miền kinase" là suy luận từ vị trí residue, chưa đối chiếu với bài báo cấu trúc.

### 2b. Đáp án từng ligand của AKT1 (đo 2026-11-25, `dataset_v2/c1_ligand_positions_typeIV.tsv`)

File mới này do `c1_merge_typeIV.py` ghi, mỗi dòng một bản sao ligand với các vị trí chạm theo số UniProt (899 dòng cho 68 protein, 862 dòng cho 58 protein trong `c1_ligand_positions_typeIV58.tsv`; hợp các vị trí của một protein bằng đúng nhãn của nó, đã kiểm cho cả 68; bảng nhãn không đổi byte nào so với trước; dữ liệu AKT1 và ABL1 giống hệt ở cả hai bản).

- AKT1 có 16 dòng ligand ở 16 entry, 14 mã ligand, đều giống thuốc (40 đến 49 nguyên tử nặng), mỗi ligand chạm 16 đến 22 residue.
- **15 trong 16 bản sao dùng chung một túi:** gộp theo độ chồng residue (Jaccard ≥ 0,5; đổi từ 0,3 ngày 2026-11-27 vì ở 0,3 hai túi kề nhau bị gộp làm một — xem `17_mutation_pocket_test.md` mục 5c; đã kiểm câu này đúng y nguyên ở cả hai ngưỡng) thành một nhóm duy nhất, hợp 29 residue, trong đó 10 residue ở vị trí dưới 150 (miền PH và đoạn nối) và 19 ở vị trí từ 150 (miền kinase; dải kinase của AKT1 trong `kinase_domain_ranges_2026-11-24.tsv` là 150 đến 480). **8 residue có mặt ở cả 15 bản sao:** 80, 210, 211, 264, 272, 273, 290, 292. Một ligand chạm cả miền PH lẫn miền kinase gợi ý túi nằm ở giao diện giữa hai miền (suy luận, chưa đối chiếu).
- Tên hóa học của IQO (entry 3O96) khớp họ chất ức chế AKT allosteric Akti-1/2 theo trí nhớ của mình (chưa kiểm trong bài); G4K là borussertib.
- **Ngoại lệ:** ligand A1AID (entry 9ZBK, nhóm acrylamide) chỉ chạm 4 residue (469, 473, 474, 477) ở đuôi C, không chung residue nào với nhóm trên; nó là một vị trí khác.
- Hệ quả cho phép đo: nhãn của AKT1 (33 residue) thực chất là **một túi chính (29 residue) cộng một vị trí phụ (4 residue)**; đối chứng nên báo riêng "lõi 8 residue", "túi 29 residue" và "toàn nhãn 33 residue".

## 3. Bản ghi ứng dụng (ứng viên, chưa ai xác minh)

| Trường | Nội dung |
|---|---|
| Hệ thống và bối cảnh | AKT1 người (P31749), liên quan ung thư vú HR dương; một kinase |
| Chủ sở hữu | nhà hóa dược hoặc nhóm khám phá thuốc dựa trên mảnh (vai giả định, chưa có người xác nhận) |
| Quyết định và đơn vị | chọn vị trí trên kinase đáng sàng lọc mảnh dò khi thuốc cạnh tranh ATP gặp kháng hoặc độc tính. Đơn vị là **vị trí (cụm residue kề nhau trong không gian)**; mô hình cho điểm từng residue nên cần bước gộp khai báo trước (k residue cao nhất rồi gộp theo khoảng cách); bước gộp chưa viết |
| Đối thủ | P2Rank, FPocket; ESM-2 tinh chỉnh của Riedlová et al. (type IV AUPR cỡ 0,06 đến 0,08); CAFE (chặn ADP, 5 kinase); ESM2+MLP chạy riêng trong dự án |
| Bất đối xứng chi phí | dương tính giả làm hỏng một đợt sàng lọc; âm tính giả bỏ sót một túi mà không ai biết; chưa có số liệu chi phí |
| Mức hiệu năng đổi quyết định | **chưa chốt**, phải ghi trước khi có kết quả; đề xuất: tỉ lệ residue của ligand allosteric đã biết nằm trong k residue cao nhất (k bằng số residue dương của protein, 33 cho AKT1), AUPR theo protein khi chỉ ligand đó là dương |
| Cổng chuyển giao | sàng mảnh dò hoặc ngâm tinh thể; chủ: phòng thí nghiệm có tinh thể AKT1; ngoài phạm vi |
| Phạm vi tuyên bố | một kinase (AKT1, kèm AKT2 cùng cụm); "mọi kinase" là chuyển giao chưa kiểm |
| Việc còn chặn | đối chiếu tên túi (giao diện PH và miền kinase) với bài cấu trúc; bước gộp residue; chạy P2Rank; xác minh bằng chứng bởi người |

**Biên tìm kiếm ứng dụng (tách khỏi tìm kiếm phương pháp):** Europe PMC, đọc tóm tắt, 4 đến 6 bản ghi đầu mỗi truy vấn xếp theo trích dẫn: (A, B, C) asciminib/CML, túi myristoyl, vị trí allosteric của kinase, 2019 đến 2026-11-25 (259, 89, 14 kết quả); (I) bản cập nhật Roskoski về thuốc ức chế kinase được duyệt (14); (J) chất ức chế kinase allosteric trong lâm sàng (5); (L) capivasertib (87); (M) chất ức chế AKT allosteric (475, kết quả xếp theo trích dẫn bị lẫn bài lạc đề); (N) EGFR allosteric và kháng thuốc (74); truy vấn về TYK2 hết thời gian, không có kết quả. Chưa tìm sổ đăng ký thử nghiệm, nhãn thuốc, bằng sáng chế, báo cáo thất bại. Không tuyên bố "chưa ai làm".

## 4. Đối chứng dương hồi cứu (cho AKT1, và tương tự cho ABL1)

1. **Giữ ra ngoài:** fold 4 giữ AKT1 và AKT2 trong phần test (ABL1 và ABL2 trong fold 2); mô hình huấn luyện trên các cụm khác; cách chia sẵn có, không đổi gì.
2. **Đáp án:** ba tập residue của AKT1 từ `c1_ligand_positions_typeIV.tsv` (đã có, số UniProt): lõi 8 residue chung của 15 bản sao ligand, túi 29 residue (hợp của 15 bản sao), và toàn nhãn 33 residue (thêm 4 residue của A1AID).
3. **Đo:** bách phân vị xếp hạng của các residue đó trong AKT1, AUPR theo protein khi chỉ residue của ligand đó là dương, tỉ lệ trong k hàng đầu; cho ESM2+MLP riêng, từng nhóm Boltz-2 và mức ngẫu nhiên; đặt cạnh, không kiểm định.
4. **Ca âm kèm theo:** cùng phép đo cho residue chạm ligand khác của cùng protein, để thấy mô hình ưu tiên một túi hay mọi residue chạm ligand.
5. **Nếu thất bại:** vẫn có thông tin (điểm mù allosteric nhất quán với bài [2]); không đổi phép đo sau khi thấy kết quả.

## 5. Rào cản trung thực

- **Trí nhớ Boltz-2.** Cấu trúc AKT1 và ABL1 với ligand allosteric nhiều khả năng nằm trong dữ liệu huấn luyện của Boltz-2 (mốc ghi trong dự án 2023-06-01, chưa kiểm lại từ nguồn gốc). Bạn đã bỏ tầng theo mốc ngày, nên ca này **không** cho biết Boltz-2 có tổng quát hóa hay không; chỉ cho biết đặc trưng của nó có xếp đúng túi đã biết hay không. ESM-2 chỉ đọc chuỗi nên không bị vấn đề này theo thiết kế.
- **Một protein không phải bằng chứng**, không có khoảng tin cậy; không kết luận chung về kinase.
- **Nhãn nhiễu:** "đã có phân tử ở đó"; với AKT1 cả 33 residue đều từ ligand giống thuốc nhưng chưa kiểm từng ligand.
- **ABL1:** 1.130 residue, thứ hai trong ba protein cuối của 58 (sau ULK1, trước JAK2); lượt chạy Boltz Q chưa tới (lúc 04:05 UTC 26/11); nếu hết bộ nhớ, cách thay thế là chạy riêng miền kinase (đầu vào khác, cần bạn quyết).

## 6. Hướng tiếp theo, theo thứ tự đề xuất

1. **So đối đầu với CAFE trên 5 kinase của họ** (AKT2, CDK2, CHEK1, CSNK2A1, MAPK14; cả 5 mã UniProt nằm trong 58 protein): cùng kinase, cùng chặn ADP, nhưng chấm theo residue bằng AUPR. Cần mã và phần bổ sung của CAFE (chưa mở, cần bạn đồng ý tải). CDK2 và MAPK14 cùng cụm H001, nằm hết trong fold 0.
2. **Bảng từng thuốc T2 (file 14):** AKT1 và AKT2, ABL1, PDPK1, SRC, AURKA (nếu đáp án là ligand nhỏ); mỗi protein một dòng.
3. **Phiên bản EGFR có Type 3:** EGFR (1.210 aa) đã bị bỏ khỏi dữ liệu 58 vì Boltz Q quá chậm, nên ca này còn cần chạy Boltz Q riêng cho EGFR (có thể hết bộ nhớ GPU 16 GB). Nếu bạn muốn câu chuyện về kinase phổ biến nhất, dựng một nhãn riêng gồm Type 3 chỉ cho EGFR (họ JBJ có 17 hàng JBJ, 18 hàng VNS trong bảng), tách khỏi nhãn chính. Việc này đổi nghĩa nhãn; cần bạn quyết.
4. **Gắn vào kháng thuốc:** hỏi điểm số có liên quan đến vị trí đột biến kháng thuốc của ABL1 hoặc EGFR không; chưa có dữ liệu đột biến trong dự án, cần một đợt tìm riêng.
5. **Danh sách vị trí cho kinase chưa có ligand ngoài khe ATP** (phần lớn kinome người ngoài 58 protein): chỉ có giá trị khi một phòng thí nghiệm thử; nằm ngoài phạm vi và ngoài khả năng của dự án này.

## 7. Quyết định để Lộc chốt (mặc định đề xuất)

1. **Ca chính: ĐÃ CHỐT AKT1 (kèm AKT2)**, Lộc, 2026-11-25. ABL1 giữ làm ca thứ hai; EGFR chỉ nếu bạn đồng ý dựng nhãn riêng có Type 3.
2. **Thước đo và độ sâu k:** mặc định k bằng số residue dương của protein; báo thêm bách phân vị.
3. **So đối đầu với CAFE trên 5 kinase:** mặc định có, như phân tích thăm dò, sau khi bạn cho phép tải mã và phần bổ sung.
4. **Có đưa câu chuyện này vào manuscript không**, và ở đâu: mặc định chỉ vào Discussion sau khi có số.

## 8. Không hứa

- Không hứa mô hình tìm được túi mới hay thuốc mới; không phát biểu lâm sàng; AKT1, ABL1, EGFR chỉ là ví dụ minh họa.
- Không hứa Boltz-2 hơn ESM-2, và không hứa vượt mốc tham khảo của Riedlová et al.
- Bằng chứng chưa ai xác minh; tài liệu mới đọc ở mức tóm tắt; thứ hạng "quan trọng, phổ biến" ở mục 1 là nhận định, chưa kiểm số liệu.
