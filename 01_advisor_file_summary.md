# 1. File giáo sư gợi ý: nói gì, và gắn được vào đề bài của bạn đến đâu (2026-11-21)

**Nguồn.** `C:\Users\Server_232\Downloads\Kinase_Pairformer_NextGen_Features_and_References_EN_2026.html` (68 KB, tạo 2026-11-18), tựa "Beyond Static Pairformer: Next-Generation Parameters for Kinase–Ligand Binding Prediction".

**Hai điều cần biết về nguồn:**
1. File **không ghi tên tác giả và không có lời nhắn của giáo sư**. Nó là một bản "blueprint" kỹ thuật. Câu *"recent idea of incorporating structured binding information, such as that found in BOLTZ, is a highly innovative approach"* **không nằm trong file**; đó là câu bạn trích từ nhận xét của giáo sư. Mình đọc câu đó là "đưa thông tin gắn kết có cấu trúc, như thứ Boltz sinh ra, vào mô hình". Có ba cách đọc (xem `03_new_topic.md` mục 5), cần giáo sư xác nhận.
2. Mình chỉ đọc nội dung file. Không có ghi chú ẩn hay metadata nào nói thêm (đã kiểm: chỉ có comment bố cục HTML).

## 1. File đề xuất gì

**Luận điểm.** Biểu diễn Pairformer *tĩnh* ở lớp cuối của AlphaFold 3, Boltz-2, Protenix (đơn `s_i` 384 chiều, cặp `z_ij` 128 chiều) chạm trần khi dự đoán gắn kinase–ligand, vì bốn điểm mù:

| # | Điểm mù (theo file) | Ý chính |
|---|---|---|
| 1 | Thiên lệch hình dạng | co-folding rơi về trạng thái phổ biến trong PDB (DFG-in), bỏ lỡ DFG-out và αC-out cần cho Type I½ và II |
| 2 | Dung môi ngầm | không có mạng nước trong khe ATP và túi sau |
| 3 | Topology cổ điển | không tính strain xoắn của ligand, σ-hole halogen, pKa của Cys đích |
| 4 | Đường tắt paralog | fold chung lấn át; head nhớ độ mạnh trung bình của ligand thay vì tính chọn lọc giữa kinase họ hàng |

**Giải pháp.** 14 tensor đặc trưng trong 6 trụ cột, ghép vào thân Pairformer bằng gated cross-attention; head đa nhiệm cho contact `p̂ ∈ [0,1]^K`, `pIC50/pKi − γ·ΔE_strain`, và `ΔpIC50`.

**Lộ trình ba pha** (file gọi là ablation "reviewer-proof"): Pha 1 (không công cụ ngoài): Δz, entropy distogram, R-spine và micro-switch liên tục. Pha 2 (vật lý nhanh): nước pocket và strain AIMNet2. Pha 3 (allosteric và chọn lọc): β-scaling, PocketMiner, residual theo họ con. Kèm một module PyTorch mẫu `KinaseNextGenPairformerHead` (mình chưa chạy) và 18 tài liệu.

## 2. 14 đặc trưng đối chiếu với đề bài của bạn

Đề bài của bạn (`docs/problem_statement.md`): chuỗi kinase + state do người dùng đặt, dự đoán với mỗi residue và mỗi lớp ligand (5 lớp) xác suất chạm thuốc; nhãn là nguyên tử nặng trong 4 Å; **không** ái lực; **không** có ligand lúc dự đoán.

| ID | Đặc trưng (trụ cột) | Cần ligand lúc dự đoán? | Gắn được? | Điều kiện hoặc lý do |
|---|---|---|---|---|
| F01 | Δz_ij holo − apo (1) | cần (holo) | **có điều kiện** | dùng ligand mẫu cố định, mỗi lớp một chất; **không** dùng ligand trong tinh thể của chain vì ligand quyết định pocket và nhãn (lộ đáp án) |
| F02 | β-scaling S_ij (1) | không | **có, thăm dò** | 2 đến 3 lượt apo. Bài gốc (Suzuki và Amagasa 2026) thử trên 86 mục tiêu hai trạng thái là chuyển động domain và kênh vận chuyển màng, abstract không nhắc kinase |
| F03 | entropy và bimodality distogram (1) | cặp protein–ligand cần; cặp residue–residue thì không | **có điều kiện** | dạng residue–residue dùng được cho apo |
| F04 | căng attention lớp 16 so với lớp cuối (1) | không | **có** | cần hook vào Boltz-2; độ ổn định giữa các chuỗi chưa kiểm |
| F05 | R-spine, C-spine (2) | không (từ cấu trúc) | **trùng với state** | là dạng liên tục của state; huấn luyện lấy từ tinh thể, lúc dùng lấy từ cấu trúc dự đoán thì chịu rủi ro "apo-drift" (mục 3) |
| F06 | micro-switch liên tục (2) | không | **trùng với state** | chính là hướng N2 và N3 của Q&A Q8 (số thô thay mã nhãn) |
| F07 | nước apo (3) | không | không ngay | liên quan ái lực và SAR; nhãn của bạn là chạm 4 Å |
| F08 | thế chỗ nước (3) | cần pose | không | như trên |
| F09 | ΔE_strain (4) | cần pose | không | thuộc pose và ái lực |
| F10 | ESP, Fukui (4) | cần ligand | không | covalent và ái lực |
| F11 | PocketMiner p_cryptic (5) | không | **có** | theo residue, hợp nhãn residue; đối chiếu Type III và IV |
| F12 | frustration F_ij (5) | không | **có** | nhóm Verkhivker dùng frustration để *giải thích sau* điểm mù allosteric (nhóm C của `02_literature_review.md`); dùng làm *đầu vào* là giả thuyết mới |
| F13 | residual theo họ con δh_i (6) | không | **có** | rẻ; centroid họ con chỉ tính trên chain huấn luyện; cần căn chỉnh KLIFS |
| F14 | perplexity SaProt/ESM3 (6) | không | **có** | cần token cấu trúc 3Di: tinh thể khi huấn luyện, cấu trúc dự đoán khi dùng |

**Đếm:** gắn được 8 (F01, F02, F03, F04, F11, F12, F13, F14; F01 và F03 có điều kiện), trùng với state 2 (F05, F06), ngoài phạm vi 4 (F07 đến F10: ái lực hoặc pose).

**Hai chỗ file lệch với đề bài của bạn:**
1. File xây cho **ái lực và chọn lọc** (pIC50, pKi, ΔpIC50). Đề bài của bạn không hứa ái lực (`docs/problem_statement.md` mục 6). Chỉ phần "contact head" của file là cùng loại nhiệm vụ với bạn.
2. File giả định **input là 85 residue KLIFS và biết ligand**. Đề bài của bạn: chuỗi đầy đủ, không biết ligand, state do người dùng đặt. Muốn dùng K=85 phải có phép ánh xạ KLIFS (chưa có trong dự án; việc kỹ thuật, chưa làm).

## 3. Kiểm tra tham chiếu của file (Crossref, 2026-11-21; `sources/refs_crossref.json`, `sources/refs_check_output.tsv`)

File ghi "18 tham chiếu đã xác minh". Mình tra từng DOI. Kết quả: **17 trên 18 DOI có trong Crossref và định danh đúng bài**; chi tiết lệch:

| Mục | Phát hiện |
|---|---|
| [12] AIMNet2-Score | DOI `10.26434/chemrxiv.15006459` có trong doi.org nhưng **không có** trong Crossref, OpenAlex, Europe PMC; chưa xác minh được tiêu đề và tác giả |
| [5] DockFormer | Crossref: "DockFormer: Affinity Prediction and Flexible Docking with Pair Transformer", tác giả đầu Shor, bioRxiv 2024. File ghi tiêu đề khác và "DockFormer Authors" |
| [9] SuperWater | tiêu đề Crossref khác tiêu đề trong file |
| [4] Suzuki và Amagasa | **có thật** (JCIM, 2026-09-01). Abstract mình đọc nói về 86 mục tiêu hai trạng thái (chuyển động domain, kênh vận chuyển), **không nhắc kinase hay DFG**. Câu của file "steers DFG-in ↔ DFG-out" **chưa được abstract hỗ trợ**; toàn văn chưa đọc |
| [6] KLIFS, [7] Kincore | năm online (2020, 2021) khác năm số báo trong file (2021, 2022); không sai thực chất |
| [16] SaProt | DOI là bản bioRxiv 2023; file ghi ICLR 2024 |

Crossref chỉ cho biết DOI có thật và trỏ đúng bài, **không** cho biết điều file gán cho bài đó là đúng.

**Con số trong file không có nguồn dẫn:** "hơn 80% phương sai z_ij mã hoá fold kinase", "PLM embedding ~95% colinear giữa paralog", "nước gây activity cliff 10 đến 100 lần", "strain > 5 đến 8 kcal/mol". Mình **chưa tìm nguồn** cho các con số này; chưa dùng làm lập luận.
