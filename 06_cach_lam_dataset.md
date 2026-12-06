# Cách xử lý dataset, từ đầu đến cuối (bản đơn giản, cập nhật 2026-11-24)

Tài liệu này nói lại bằng lời đơn giản những gì đã làm và sẽ làm. Chi tiết kỹ thuật và mọi con số gốc nằm ở `05_dataset_v2_and_folding.md` (mục 10 đến 16).

## 1. Mục tiêu

Một mô hình: đưa vào **một protein kinase** (chuỗi amino acid, và đặc trưng từ Boltz-2 nếu thêm), mô hình cho biết **residue nào có thể gắn ligand ở ngoài khe ATP** (Type III hoặc Type IV), kể cả chỗ chưa có thuốc nào nhắm tới. Dùng được cho kinase mô hình chưa từng học.

Điểm hay nhầm: mô hình **không nhận thuốc làm đầu vào**, cũ hay mới đều không. Thuốc chỉ dùng để **làm đáp án** (nhãn) lúc học và lúc chấm điểm. Câu hỏi của mô hình là "kinase này, residue nào?", không phải "thuốc này gắn vào kinase này ở đâu?".

## 2. Nhãn 0/1 lấy từ đâu

- Từ **cấu trúc 3D** do các nhóm thí nghiệm xác định, lưu trong PDB: có cấu trúc kinase đang gắn một thuốc, và ta biết tọa độ từng nguyên tử.
- Residue nào có nguyên tử cách một nguyên tử của thuốc **không quá 4 Å** thì nhãn là 1, còn lại là 0.
- Ví dụ MEK1 (chain `3DV3A`): 288 residue, thuốc gắn ở túi Type III, **16 residue** nhãn 1 (G80, K97, L115, L118, V127, I141, M143, R189, D208, F209, G210, V211, S212, L215, I216, M219), 272 residue nhãn 0.
- **Thuốc nào là Type III hay IV** do Kincore (phòng Dunbrack) gán sẵn cho từng ligand trong từng cấu trúc, theo vị trí: khe ATP, túi sát khe ATP (Type III), hay xa hơn (Type IV, "Allosteric").
- Một chain có thể có **hai** ligand (một ở khe ATP, một allosteric). Nhãn được tính **riêng từng ligand**, nên ligand ở khe ATP không lẫn vào nhãn III/IV.
- **Nhãn 0 nghĩa là "chưa ai thấy thuốc gắn ở đó"**, không phải "chắc chắn không gắn được".

Một protein có nhiều cấu trúc, mỗi cấu trúc nhiều chain, mỗi chain nhiều thuốc. Cuối cùng **gộp lại thành một dòng cho mỗi protein**: residue nào từng chạm bất kỳ thuốc Type IV nào trong bất kỳ cấu trúc nào thì nhãn 1. Ví dụ SRC: ba cấu trúc, mỗi thuốc chạm 15 đến 17 residue, gộp lại 17 residue nhãn 1.

## 3. Các bước đã làm và sẽ làm

| # | Việc | Kết quả | Trạng thái |
|---|---|---|---|
| 1 | Lập danh sách mọi cấu trúc kinase trong PDB, kèm ngày phát hành (từ RCSB) | 10.027 cấu trúc | Xong |
| 2 | Chọn cấu trúc có ligand Type III hoặc IV, theo bảng Kincore (người và không phải người) | 835 cấu trúc, 1.129 chain | Xong |
| 3 | Tải 835 cấu trúc | 163 MB, đã kiểm SHA-256 từng tệp | Xong |
| 4 | Tính residue trong 4 Å của từng ligand | 1.478 ligand; tái tạo nhãn cũ: 621/621 chain Type IV, 291/293 chain Type III | Xong |
| 5 | **Lọc ligand** (ba lớp lọc, bên dưới) | đã tính, nhưng nhãn bạn chọn **bỏ bộ lọc** nên không dùng | Xong, không dùng |
| 6 | Đếm protein theo thời gian (và trên toàn tập) | mục 5 | Xong (cụm ước lượng, chưa phải MMseqs2) |
| 7 | Gộp theo protein: một dòng mỗi protein, số residue theo UniProt | 117 protein; 13.900 trong 13.912 residue chạm đã đổi sang số UniProt (`dataset_v2/c1_protein_labels.tsv`) | Xong |
| 8 | Tách train, validation, test theo thời gian (cách cũ, mục 4) | train 51, validation 13, test 39 protein; luật full 30% đo bằng MMseqs2 (`dataset_v2/c3_split_mmseqs2_full30.tsv`) | Xong, **đã thay** (2026-11-24) |
| 8b | Gom cụm toàn 117 protein và chia K fold theo cụm (cách mới, mục 4) | từ `hits.tsv` all-vs-all đã chạy ở server (cần chép về) | **Chưa** |
| 9 | Thêm đặc trưng từ Boltz-2 cho mỗi protein, rồi huấn luyện | | **Chưa** |

**Ba lớp lọc ligand ở bước 5.** Cấu trúc PDB chứa nhiều thứ không phải thuốc nhưng Kincore vẫn xếp vào "Allosteric" vì chúng không nằm ở khe ATP:
- **L1, theo cỡ:** chỉ giữ ligand có 10 đến 50 nguyên tử nặng (bỏ ion và mảnh nhỏ; 19% ligand Type IV bị loại).
- **L2, loại phụ gia:** bỏ các chất dùng để kết tinh protein, như polyethylene glycol (PEG). Chúng có đúng cỡ 10 đến 50 nguyên tử nên L1 để lọt.
- **L3, loại cả chất sinh học tự nhiên:** bỏ nucleotide, cGMP, glutathione, inositol hexakisphosphate. Chúng là ligand thật của protein nhưng không phải thuốc.

## 4. Cách train và test

> **Cập nhật 2026-11-24: bạn bỏ mốc thời gian và bỏ hẳn lát cắt theo thời gian.** Cách hiện tại: dùng toàn bộ 117 protein với nhãn gộp mọi ngày (90.570 residue, 2.597 residue dương, 2,9%); gom protein thành cụm theo độ giống chuỗi (MMseqs2, luật full: giống từ 30% và phủ ít nhất 0,8 cả hai chuỗi); chia thành K fold theo cụm (đề xuất K = 5, chưa chốt), không cụm nào ở hai fold; mỗi fold lần lượt được chấm bởi mô hình huấn luyện trên các fold còn lại (một phần cụm của phần huấn luyện làm validation để chọn ngưỡng); điểm là dự đoán out-of-fold gộp một điểm. Hệ quả: không còn phần dữ liệu "Boltz-2 chưa thấy", nên hiệu số của nhánh Boltz-2 chỉ là mô tả và có thể gồm ghi nhớ. Chưa chạy: cần chép `hits.tsv` đầy đủ từ server, gom cụm, chọn K (`09_dataset_decision.md` mục 13). **Phần còn lại của mục 4 và mục 5 dưới đây mô tả cách chia cũ theo thời gian, chỉ còn là lịch sử.**

(Cách chia cũ, theo thời gian:)

Cách làm: train trên những gì đã biết đến một ngày, rồi test trên những gì xác định được **sau** ngày đó.

- **Mốc: 2023-06-01.** Phần train: nhãn lấy từ cấu trúc phát hành trước hoặc đúng mốc. Phần test: nhãn lấy từ cấu trúc phát hành sau mốc, giấu kín. Chọn mốc này vì Boltz-2 đã thấy các cấu trúc trước ngày đó; sau ngày đó nó chưa thấy, nên đặc trưng Boltz không thể chứa sẵn đáp án.
- **Ví dụ SRC.** Trước mốc, SRC chỉ có cấu trúc gắn thuốc ở khe ATP. Sau mốc có ba cấu trúc SRC gắn thuốc ngoài khe ATP, tổng cộng 17 residue chạm thuốc. Mô hình chỉ nhận chuỗi SRC (536 residue), cho mỗi residue một xác suất, rồi so với 17 residue đáp án. Điểm của SRC là một con số; điểm cuối cùng là trung bình trên các protein test.
- **Train và validation:** protein có nhãn trước mốc, sau khi **loại** mọi protein giống một protein test (giống từ 30% và phủ ít nhất 0,8 cả hai chuỗi, đo bằng MMseqs2); 20% protein còn lại làm validation (bốc ngẫu nhiên, seed 2026), dùng để chọn ngưỡng.
- **Test gộp chung** (bạn chọn, 2026-11-24): mọi protein có residue dương sau mốc nằm trong một test, một điểm trung bình, không báo tách theo nhóm. Bảng vẫn ghi nhóm của từng protein (pocket mới, đã có thuốc loại này trước mốc, kinase hoàn toàn mới) để tra lại.

## 5. Số protein test hiện tại (cách chia cũ theo thời gian, mốc 2023-06-01; chỉ còn là lịch sử)

**Nhãn bạn chọn: bỏ bộ lọc ligand.** Residue = 1 nếu trong 4 Å của bất kỳ phân tử nào Kincore xếp Type III hoặc IV (thuốc, phụ gia, mảnh nhỏ, ion), hai lớp gộp một nhãn.

| nhóm protein test | số protein | số nhóm độc lập (ước lượng) |
|---|---|---|
| **pocket mới trên kinase quen** | **15** | **13** |
| đã có thuốc loại này trước mốc | 18 | 11 |
| kinase hoàn toàn mới | 6 | 6 |

Để so: với nhãn giống thuốc, nhóm đầu chỉ có 8 protein (8 nhóm), dưới ngưỡng 10 bạn đặt. Với nhãn bỏ bộ lọc, nhóm đầu đạt ngưỡng, nhưng **bảy protein thêm** (CDK7, DAPK1, FGFR3, GSK3B, MAP3K14, MARK3, VRK1) mỗi protein chỉ dựa trên **một** cấu trúc có một phụ gia hoặc mảnh nhỏ chạm 1 đến 10 residue. Và đổi nhãn sau khi nhãn giống thuốc không đạt ngưỡng là thay đổi post hoc, phải ghi khi báo kết quả. Số nhóm độc lập là ước lượng (cận dưới), chưa đo bằng MMseqs2.

Số đếm trên toàn bộ tập (mọi ngày phát hành), để tham khảo: Type IV 76 protein, Type III 28 protein, gộp 92 protein (giống thuốc, cụm ước lượng 52, 22, 61).

**Bảng đã gộp theo protein** (`dataset_v2/c1_protein_labels.tsv`): 117 protein, mỗi protein một dòng, gồm chuỗi UniProt, residue dương từ cấu trúc đến hết mốc, residue dương từ cấu trúc sau mốc, và nhóm của protein. 96 protein có residue dương trước mốc (2,9% residue), 39 protein có residue dương sau mốc (3,3%), 18 protein có cả hai. Đổi số về UniProt đã kiểm trên 1.121 chain: residue của cấu trúc khớp UniProt ở vị trí đã đổi (trung vị 100%); MEK1 cho đúng 16 residue của ví dụ cũ. **Giới hạn:** bảng chỉ có protein từng có ít nhất một ligand Type III/IV, nên chưa có protein kinase "âm tính" (không có ligand ngoài khe ATP). Bạn chọn **không thêm** các kinase đó (2026-11-24).

**Train, validation, test cuối cùng** (`dataset_v2/c3_split_mmseqs2_full30.tsv`): train 51 protein (668 residue dương, 1,4%), validation 13 protein (131, 1,5%), test 39 protein (840, 3,3%); không protein nào nằm ở hai phần. Luật "full" (giống từ 30% và phủ ít nhất 0,8 cả hai chuỗi) loại khỏi train 18 protein cùng loại với protein test và 14 protein giống một protein test. Hai điều cần nhớ khi đọc điểm: (1) luật full không loại protein chỉ giống nhau ở vùng kinase, nên 34 trong 39 protein test vẫn có protein train hoặc validation giống từ 30% ở vùng kinase; (2) tỷ lệ dương của train (1,4%) thấp hơn test (3,3%), nên điểm báo kèm tỷ lệ dương.

## 6. Hai câu bạn hỏi

**Sao biết một ligand không nằm ở khe ATP?** Mình không biết trực tiếp; Kincore chỉ đo khoảng cách. Ligand là Type IV nếu cách "hinge" (chỗ adenine của ATP bám vào) ít nhất 6,5 Å **và** cách chuỗi bên của Glu ở helix αC ít nhất 6,5 Å; là Type III nếu cách hinge ít nhất 6 Å và chạm ít nhất 3 residue của túi sau. Luật này chỉ đo tới hai điểm, nên một ligand ở đầu phosphate của khe ATP có thể lọt qua. Mình kiểm bằng 767 chain có cả ligand khe ATP lẫn ligand Type III/IV: Type IV giống thuốc chỉ 7% có chung residue với ligand khe ATP (trung vị 0); Type III 99% chung vài residue nhưng không bao giờ quá nửa (túi nằm sát khe ATP). Còn 362 chain không có ligand khe ATP đi kèm thì không kiểm được cách này.

**Bỏ bộ lọc, một nhãn "residue có ligand hay không" ngoài khe ATP:** đã tính (mục 5). Tăng số protein test nhưng nhãn đổi nghĩa: từ "chỗ thuốc có thể gắn" thành "chỗ một phân tử nào đó đã nằm trong tinh thể", gồm cả phụ gia kết tinh có thể nằm ở chỗ tiếp xúc giữa các phân tử. Và đổi nhãn sau khi quy tắc 10 protein không đạt là thay đổi post hoc, phải ghi khi báo kết quả.

## 7. Hai điều phải nhớ

1. **Nhãn 0 nghĩa là "chưa ai thấy thuốc gắn ở đó"**, không phải "không gắn được". Nếu mô hình chỉ đúng một chỗ chưa có thuốc, đáp án ghi 0 và chỗ đó bị tính sai. Chỉ cấu trúc xác định sau này mới xác nhận được chỗ mới.
2. **"Pocket mới" tính theo chỗ gắn, không theo tên protein.** AKT2 nằm trong nhóm (a) nhưng AKT1 (giống 82%) đã có thuốc Type IV chạm gần đúng các residue đó từ 2010; SRC là pocket mới thật; năm protein còn lại chưa so (làm tay, chưa lưu thành script).

## 8. Các quyết định bạn đã chốt

Giữ file dataset cũ, chỉ dùng nhãn cũ làm đáp án kiểm; folding là Boltz-2; không dùng state DFG/αC (bạn bỏ ngày 2026-11-24); nhãn residue 4 Å; **bỏ bộ lọc ligand (2026-11-24)**; đã cho phép tải cấu trúc; **bỏ mốc thời gian và bỏ hẳn lát cắt, chia toàn bộ theo cụm độ giống, điểm out-of-fold (2026-11-24; trước đó đánh giá theo thời gian, mốc 2023-06-01)**.

## 9. Còn lại và cần bạn chọn

- Mình đọc là **gộp Type III và IV thành một nhãn** theo câu bạn nói; sai thì sửa.
- Điểm báo là **một con số gộp trên toàn bộ dự đoán out-of-fold** (bạn chọn không tách theo nhóm hay theo loại ligand, 2026-11-24), kèm điểm theo protein.
- Nếu muốn "ngoài khe ATP" ở mức residue (bỏ residue thuộc khe ATP thay vì bỏ cả ligand): cần danh sách residue khe ATP của từng protein, chưa làm.
- Việc kỹ thuật: cụm bằng MMseqs2, độ giống domain với protein học gần nhất, M3 (chi phí Boltz-2). Mục rival giả thuyết của riêng bạn vẫn để trống.
