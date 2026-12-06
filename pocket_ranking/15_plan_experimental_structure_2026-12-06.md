# Plan 15 (2026-12-06): đầu vào là cấu trúc thực nghiệm thay cho apo do Boltz-2 dự đoán

**Đây là kế hoạch, chưa phải bộ quy tắc ghi trước.** Chưa chạy gì, chưa đọc số nào. Sau khi Lộc chốt các điểm ở mục 7, các quy tắc và con số dự đoán sẽ viết thành file riêng (dạng `16_rules_...`) trước khi chạy bất kỳ bước nào ngoài audit.

## 1. Câu hỏi

Kết quả xếp hạng pocket có còn khi cấu trúc dùng để gom pocket và để tính đặc trưng là cấu trúc thực nghiệm (crystal) của chính kinase, không phải cấu trúc Boltz-2 dự đoán từ chuỗi? Làm cho cả 43 kinase của bảng chính, không chỉ AURKA (ca AURKA dùng 5DNR:A: RCSB ghi đây là AURKA + ATP + Mg, 1,95 Å, không có ligand ở pocket thứ hai).

## 2. Phần nào của pipeline đang đến từ Boltz-2

| Thành phần | Nguồn hiện tại | Đổi được sang cấu trúc thực nghiệm? |
|---|---|---|
| ESM-2 embedding | chuỗi | không liên quan |
| Nhóm S (trunk single/pair) | bên trong Boltz-2, chạy không ligand | không: không phải cấu trúc, là biểu diễn nội bộ của Boltz-2 |
| Nhóm G (5 số mỗi residue) | apo Boltz-2 | có, trừ "confidence" (thực nghiệm không có plDDT; thay bằng B-factor chuẩn hoá hoặc bỏ, cần chốt) |
| Nhóm Q (contact của 3 probe) | Boltz-2 dựng kinase + fragment | không trực tiếp: hình học của kinase trong lần chạy này do Boltz-2 tạo ra |
| Đồ thị gom pocket (8 Å) | apo Boltz-2 | có |
| P2Rank | apo Boltz-2 (profile alphafold) | có (profile mặc định cho cấu trúc thực nghiệm) |

Hệ quả cần nói rõ: một model **hoàn toàn không dính Boltz-2** chỉ còn ESM-2 + G thực nghiệm. Nhóm S và Q đóng góp 0,0392 và 0,0365 macro AUPR còn G chỉ 0,0058 (§3.3 của bài), nên model đó dự kiến mất phần lớn mức tăng của DeepCoF-MCNN. Vì vậy kế hoạch đi theo bậc thang, mỗi bậc trả lời một câu hỏi khác nhau.

## 3. Bậc thang

- **A. Chỉ đổi cấu trúc ở bước gom pocket và P2Rank.** Điểm residue giữ nguyên (file `pred` hiện có, không chạy lại model). Hỏi: hình học Boltz-2 có làm lệch việc gom pocket không. Chi phí: CPU, không huấn luyện.
- **B. Thay nhóm G bằng G tính từ cấu trúc thực nghiệm, chạy suy luận với model đã huấn luyện.** S và Q vẫn từ Boltz-2. Hỏi: model có nhạy với việc G đến từ nguồn khác. Chi phí: dựng G + suy luận, không huấn luyện. Chú ý: đây là lệch phân phối (model học trên G của Boltz-2), nên kết quả thấp hơn chưa chắc nghĩa là model kém.
- **C. Huấn luyện lại với G thực nghiệm cho cả train và test**, cùng split `s1_split_single_2026-12-04`, 3 seed (2026–2028), cả hai model chính. Hỏi: nếu cả pipeline đi theo cấu trúc thực nghiệm (trừ S, Q) thì kết quả ra sao. Cần GPU server, khoảng cùng cỡ bước 2 của K1/K2 (12 lượt).
- **D. Bỏ Boltz-2 hoàn toàn: ESM-2 + G thực nghiệm (+MCNN).** Một lượt 3 seed. Đây là câu trả lời cho "không phải do Boltz-2 cho ra", với giá là mất S và Q. Ngoài ra có thể xem Boltz-2 có nhận cấu trúc thực nghiệm làm template cho S và Q được không (chưa kiểm phiên bản trên server; nếu làm được thì thành bậc E, nhưng S và Q khi đó vẫn là Boltz-2).

Đề xuất thứ tự: audit (mục 5) → A → B → C và D cùng lúc. Dừng sau A nếu audit cho thấy số kinase đủ điều kiện quá ít.

## 4. Chọn cấu trúc cho mỗi kinase (các quy tắc cần chốt trước khi chạy)

Nguồn: các entry PDB của 44 accession đã có (`structures/` và `structures_mut/`, 4.444 entry, 4.077 entry ≤ 3 Å theo R10).

1. **Không rò rỉ nhãn.** Chain được chọn không được có ligand nào (trừ nhóm ở điểm 2) có nguyên tử trong 4,0 Å của bất kỳ residue nào của reference pocket T1–T3 của kinase đó. Lý do: gói của giáo sư báo P2Rank cao hơn 10,4 điểm Top-3 trên holo so với apo, và cấu trúc có ligand ở đúng pocket đích làm đặc trưng G nói trước đáp án.
2. **Ligand ở khe ATP**: cần Lộc chốt (mục 7). Cấu trúc hoàn toàn không ligand rất hiếm, 5DNR của AURKA cũng có ATP. Nếu cấm hết thì số kinase đủ điều kiện sẽ nhỏ.
3. **Kiểu đột biến**: ưu tiên chain wild-type; entry ở `structures_mut/` chỉ dùng khi không còn lựa chọn khác và ghi lại.
4. **Độ phủ và chất lượng**: ≤ 3 Å (R10); trong các chain đủ điều kiện, lấy chain phủ nhiều residue của domain xúc tác nhất, hoà thì độ phân giải tốt hơn, hoà nữa thì mã PDB nhỏ hơn. Quy tắc cố định trước, không xem điểm model.
5. **Số thứ tự**: đổi sang vị trí UniProt (label_seq_id/SIFTS); bước này cần selftest assert-based.
6. **Residue không có toạ độ**: không có node trong đồ thị gom pocket, không có điểm, coi như unknown (cùng tinh thần unknown-B của nhãn). Với bậc B–D cần chốt: G của residue thiếu để trống và mask (đề xuất), hoặc điền bằng G của Boltz-2 (kết quả sẽ lai, khó nói "không do Boltz-2").
7. **Kinase không có chain đủ điều kiện**: loại khỏi bảng so sánh cặp ở mọi bậc và báo số lượng; không thay bằng cấu trúc Boltz-2.

## 5. Audit trước (CPU, không huấn luyện, không đọc điểm nào)

Với mỗi trong 44 protein: số chain đủ điều kiện theo mục 4, chain được chọn, số residue thiếu toạ độ và có nằm trong reference pocket không, chứa ligand ATP-site hay không, wild-type hay mutant. Kết quả ghi một bảng. **Quy tắc dừng ghi trước**: nếu dưới 20 trong 43 kinase của bảng chính có chain đủ điều kiện thì chỉ chạy A và B trên tập con và báo rõ, không chạy C/D (số này là đề xuất, Lộc chỉnh).

## 6. Đánh giá

- So sánh **theo cặp trên cùng tập kinase đủ điều kiện**: Boltz-2 apo và cấu trúc thực nghiệm, cùng quy tắc của bảng 4 (single linkage 8 Å là chính, density peaks 8 Å phụ lục), cùng Top-1/3/5/10, T1–T3, khoảng tin cậy cluster bootstrap, trung bình ± SD ba seed.
- Baseline cùng điều kiện: P2Rank trên cấu trúc thực nghiệm (nhiều khả năng được lợi hơn model vì P2Rank huấn luyện trên cấu trúc thực nghiệm; ghi trước), probe-only c0/c1 gom trên cấu trúc thực nghiệm, ngẫu nhiên đều.
- Báo cả kết quả trên toàn bộ 43 kinase của bảng cũ để thấy tập con có đại diện không.
- Kết quả đi vào `results_experimental_structure/` với tên có ngày; không ghi đè `results/`, `dataset_v2/`, các file `pred` hiện có; không sửa manuscript (session manuscript-qa giữ bài).

## 7. Cần Lộc quyết định trước khi viết rules

1. Dừng ở bậc nào: chỉ A và B (rẻ), thêm C, thêm D?
2. Cho phép chain có ligand ở khe ATP không?
3. Residue thiếu toạ độ: mask (đề xuất) hay điền G của Boltz-2?
4. Confidence trong G: thay bằng B-factor chuẩn hoá, hay bỏ cột (model nhận 4 số)?
5. Con số dừng ở mục 5 (đề xuất 20 trên 43).
6. Residue nằm ở hai pocket (câu hỏi của Lộc, ngày 2026-12-06): có thêm biến thể gom pocket cho phép một residue thuộc hai ứng viên (ví dụ gán thêm residue biên vào mọi ứng viên có đỉnh trong 8 Å) như một kiểm tra thăm dò không? Hiện tại reference có 88/955 residue (9,2%, 14 protein) thuộc từ hai reference pocket trở lên, còn ứng viên của single linkage và density peaks là phân hoạch (mỗi residue đúng một ứng viên).

## 8. Chưa kiểm

Số entry đủ điều kiện (mục 5); bản Boltz-2 trên server có nhận template không; P2Rank ở chế độ nào cho cấu trúc thực nghiệm trên server; có thể residue ở khe ATP và T1 làm quy tắc điểm 1 loại gần hết entry.
