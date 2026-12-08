# Kế hoạch figure cho bản thảo DeepCoF-MCNN (2026-12-07)

Trạng thái: plan đã duyệt; Figure 3 (AURKA, dạng 3D) đã vẽ bản nháp ngày 2026-12-08, các hình còn lại chưa vẽ. Đã cập nhật theo 10 câu Lộc trả lời ở mục 12 (3 hình chính: sơ đồ sinh học, framework, AURKA; 8 supplementary (S1–S8); không có hình thống kê, hình mức residue và hình mức pocket); chờ Lộc duyệt bản cuối. Nguồn đọc: `manuscript/manuscript.md`, `manuscript/supplementary.md` (chỉ đọc, không sửa), các file kết quả dưới `pocket_ranking/`. Mọi đường dẫn trong file này đã được kiểm tra là tồn tại ngày 2026-12-07 (44 đường dẫn kiểm bằng script, không thiếu file nào). Mọi số lấy từ manuscript hoặc từ file kết quả và ghi nguồn bên cạnh; số nào chưa đối chiếu được thì ghi "kiểm khi vẽ".

## 0. Bảng tóm tắt

Cột "Loại": SĐ = sơ đồ (BioRender cho icon sinh học, SVG/Figma cho hình học và chữ), DL = figure dữ liệu vẽ từ code. Cột "Chỗ": M = hình chính, S = supplementary (đã chốt ở mục 12).

| Fig | Tiêu đề ngắn | Loại | Chỗ | Nguồn dữ liệu chính | Trạng thái |
|---|---|---|---|---|---|
| 1 | Kinase, túi ATP, ligand ngoài túi ATP, bài toán xếp hạng pocket | SĐ | M | không có dữ liệu; chỉ số định nghĩa của manuscript | đã duyệt: BioRender + SVG, dựng trong Figma; khổ ngang mặc định |
| 2 | Framework DeepCoF-MCNN, tách dữ liệu, cách đánh giá | SĐ | M | số định nghĩa từ §2.2–2.9 và Bảng 2, 3 | ĐÃ VẼ bản 2 ngày 2026-12-08 theo Lộc (bốn panel: A nguồn dữ liệu, nhãn và tách fold gộp một; B bốn ô đặc trưng ESM-2, S, G, Q; C mạng, bỏ hai dòng huấn luyện và mũi tên từ fold; D từ điểm đến pocket; bỏ panel đánh giá, chờ kiểm các bài của nhóm Ou): `figures_out/f02_framework_v2.{svg,pdf,png}`, script `figures_code/f02_framework_v2.py`. Bản sáu panel trước: `figures_out/f02_framework.{svg,pdf,png}`, script `figures_code/f02_framework.py` (A dữ liệu có nhãn, B tách fold, C đặc trưng đóng băng, D mạng, E từ điểm đến pocket, F đánh giá); không dùng BioRender hay ảnh RCSB, chỉ hình học; `--selftest` đối chiếu số fold với hai file split và 30 số với manuscript.md |
| — | Mức residue: đường cong, macro AUPR theo cụm, control shuffle | DL | — | `results_s1/s1_curves_single_label.json`, `results_s1/x7_residue_selected_2026-12-07.tsv` | bỏ khỏi hình chính (Lộc, 2026-12-07); spec giữ ở mục 6 |
| — | Mức pocket: Top-k, theo tầng, split trình tự và split domain | DL | — | `results_meanshift/x8_pocket_selected_2026-12-07.tsv`, `x3_s1_main_cells_counts_*`, `x4_dom_counts_*` | bỏ khỏi hình chính (Lộc, 2026-12-07); spec giữ ở mục 7 |
| 3 | AURKA: pocket tham chiếu và ứng viên của từng phương pháp (P2Rank đã công bố, probe-only c0 và c1, DeepCoF-MCNN và ESM2+Probe+MCNN ba seed) vẽ 3D trên cấu trúc | DL (hình cấu trúc 3D vẽ từ tọa độ) | M | `results/c6_all_kinases_2026-12-01.json`, `results_meanshift/x5_aurka_ms_candidates_apo_2026-12-07.tsv`, `results_s1/s1_model_compare.txt` | ĐÃ VẼ 2026-12-08, bản cuối theo Lộc (một seed của model Lộc và model so sánh; hàng trên: ô A pocket tham chiếu và chú giải; hàng dưới: B DeepCoF-MCNN seed 2026 cạnh C P2Rank): `figures_out/f03_aurka_structure3d_one.{svg,pdf,png}`, script `figures_code/f03_aurka_structure3d_one.py`; seed 2026 chọn vì là seed đầu và là seed tham chiếu của các phân tích AURKA khác, không chọn theo kết quả; bản 12 ô và bản ba seed (`..._core.*`) giữ làm lịch sử; khớp Bảng S1 (kiểm trong `--selftest`); bản 2D cũ `f03_aurka_structure.*` giữ làm lịch sử; LBS-pLM không vẽ được vì repo không có ứng viên của nó |
| — | AURKA: điểm theo vị trí và Jaccard cao nhất với pocket thứ hai | DL | — | `results/c4_aurka_scores_2026-12-01.json`, `results_meanshift/x5_aurka_ms_candidates_apo_2026-12-07.tsv` | bỏ (Lộc, 2026-12-08: "cái 4 bỏ đi cũng được"); bản nháp `figures_out/f04_aurka_profile_candidates.*` giữ trên đĩa, không dùng; số Jaccard đã có ở Bảng S1 |
| S1 | Đường cong ROC/PR của 7 bộ cửa sổ MCNN | DL | S | `results_s1/s1_curves_family.json` | đã có (`manuscript/figures/figure1_mcnn_windows.svg`) |
| S2 | Đường cong ROC/PR của 4 độ rộng khối | DL | S | `results_s1/s1_curves_family.json` | đã có (`manuscript/figures/figure2_mcnn_width.svg`) |
| S3 | 19 cấu hình khối MCNN: validation AUPR và macro AUPR theo cụm | DL | S | `results_s1/s1_family_2026-12-04.md`, Bảng S6–S8 | cần phân tích cú pháp file md; đủ dữ liệu |
| S4 | Co-folding 7 ligand vào pocket thứ hai của AURKA | DL | S | `experiments/results/aurka_cofold_report_2026-11-28.txt`, `results/d8_aurka_samples_2026-12-01.tsv` | đủ dữ liệu (ipTM trong báo cáo co-folding) |
| S5 | 16 dạng đột biến AURKA: Jaccard của top-k so với wild type và so với seed khác | DL | S | `results_experimental_structure/x2_aurka_mutants_report_2026-12-06.md` | cần kiểm file có giá trị từng dạng hay chỉ trung vị |
| S6 | ADP có chiếm túi ATP trong các lần chạy probe | DL | S | `results/d8_q_runs_2026-12-01.tsv`, `results/d8_summary_2026-12-01.txt` | đủ dữ liệu |
| S8 | ROC/PR của DeepCoF-MCNN, ESM2+Probe+MCNN, LBS-pLM, P2Rank trên 44 protein (hình ROC/PR hiện là Figure 1; tên S8 là tạm) | DL | S | `results_s1/s1_curves_single_label.json` | đã có (`manuscript/figures/figure3_curves_44.svg`); không vẽ lại |
| S7 | Độ nhạy của mean-shift theo σ và τ | DL | S (tùy chọn) | Bảng S5, `results_meanshift/x3_s1_report_2026-12-06.md` | tùy chọn; Bảng S5 đã đủ nếu không cần hình |

Không đề xuất figure riêng cho mục 3.7 (6 kinase dài, 9 pocket tham chiếu): mỗi ô là một kinase, Bảng 14 đã đủ và một hình sẽ trông như có kết quả hơn thực tế.

## 1. Quy ước chung cho mọi figure

**Journal.** `manuscript.md` không ghi journal đích. Báo cáo `manuscript/review_q1/review_report.md` liệt kê năm journal chỉ để minh họa (Bioinformatics, Briefings in Bioinformatics, PLOS Computational Biology, JCIM, Journal of Cheminformatics) và nói rõ chưa kiểm hướng dẫn tác giả hiện hành. Vì vậy kích thước dưới đây là tạm thời, chờ Lộc chọn journal rồi kiểm lại trang chính thức của journal đó trước khi nộp: thiết kế ở bề ngang 2 cột 180 mm, mỗi panel phải đọc được khi thu về 1 cột 85 mm nếu panel là đồ thị đơn; chữ nhỏ nhất 7 pt ở kích thước cuối; font Arial; xuất vector (SVG, PDF) và PNG 600 dpi cho hình raster như barcode residue; nền trắng đục, không trong suốt.

**Không có tiêu đề trong hình.** Quy tắc của lab cho hình kết quả: tiêu đề nằm ở caption, hình chỉ có panel (A), (B), trục, chú giải. Gọi nhóm model bằng tên thật của nhóm, không dùng tên code, mức ngẫu nhiên đưa vào chú giải, không để trong chú thích.

**Màu theo model, giữ nguyên ở mọi hình** (lấy từ `manuscript/checks/s1_make_figure1.py`, đang dùng cho Figure 1 hiện hành): DeepCoF-MCNN `#d55e00` (vẽ dày), ESM2+Probe+MCNN `#cc79a7`, ESM2+Pairformer+MCNN `#009e73`, ESM2+Geometry+MCNN `#e69f00`, ESM2+MCNN `#56b4e9`, ESM2+MLP `#7f7f7f`, LBS-pLM `#0072b2`, P2Rank `#6a3d9a`. Hai baseline probe-only chưa có màu: đề xuất c0 đen `#000000` (marker vuông, nét chấm) và c1 xám `#7a7a7a` (marker thoi, nét gạch chấm), để màu không phải là tín hiệu duy nhất. Chưa chạy `palette_audit.py` cho bộ màu này; sẽ chạy khi vẽ.

**Màu theo loại dữ liệu.** Năm trạng thái nhãn residue: positive vermilion `#d55e00`, negative xanh nhạt `#56b4e9`, ba loại unknown đều là họ xám có kiểu gạch khác nhau (A chấm, B trơn nhạt, C chéo), vì unknown bị che khỏi loss và mọi phép đo, không phải là một lớp thứ ba. Tầng T0–T3 là thứ tự theo khoảng cách nên dùng một họ màu xanh đậm dần, kèm nhãn chữ trên thanh; pocket không đo được khoảng cách (2 pocket) màu trắng viền xám.

**Độ bất định.** Có ba loại và mỗi loại một ký hiệu, ghi trong caption: (1) giá trị từng seed (3 seed 2026, 2027, 2028) vẽ thành 3 chấm riêng, không vẽ thanh SD khi chỉ có 3 điểm nếu có giá trị từng seed; nếu chỉ có trung bình ± SD (như `x7_residue_selected`) thì vẽ chấm trung bình và thanh SD và nói rõ n = 3; (2) khoảng 95% percentile của bootstrap theo cụm (1.000 lần lấy mẫu, seed 2026, seed trung bình trong từng lần lấy mẫu), lấy trực tiếp từ cột `ci_lo`, `ci_hi`, và caption nói rõ nó mô tả việc lấy mẫu các kinase đã thấy, không mô tả việc chọn σ và τ (đúng như §3.4 của manuscript); (3) hiệu số giữa hai phương pháp lấy từ cột `diff_lo`, `diff_hi` và vẽ riêng, không suy ra từ hai khoảng chồng nhau. Không có kiểm định, không có dấu sao ý nghĩa thống kê, đúng như manuscript.

**Dữ liệu thiếu và unknown.** Residue unknown vẽ thành khoảng trống hoặc ô xám có chú giải, không vẽ thành 0.

**Truy xuất nguồn gốc.** Mỗi figure có một script riêng trong `pocket_ranking/figures_code/` (thư mục mới), tên file mới `fNN_<tên>.py`, có `--selftest` kiểm đầu vào (đếm dòng, tổng số residue, số positive) và kiểm đầu ra; đầu ra vào `pocket_ranking/figures_out/` (thư mục mới), kèm file JSON ghi sha256 của từng file đầu vào, seed, phiên bản script. Không ghi đè `manuscript/figures/*`, không đụng `dataset_v2`, không sửa `tools/`. Việc chép hình vào `manuscript/figures/` và đổi số hình trong text thuộc session manuscript-qa.

**Công cụ vẽ.** Máy này chưa cài matplotlib (`ModuleNotFoundError`). Các script hiện có (`manuscript/checks/s1_make_figure1.py`, `s1_make_figures_family.py`) viết SVG bằng Python thuần và dựng PNG bằng Edge headless; plan giữ cách đó cho hình đường cong và dùng lại hàm vẽ trục của chúng. Cài matplotlib là một việc tải về nên cần Lộc đồng ý (mục 12).

**Đánh số.** Đánh số hình hiện hành của bản thảo: Figure 1 là ROC/PR (`manuscript/figures/figure3_curves_44.png`), S1 và S2 là đường cong cửa sổ và độ rộng. Hình mức residue (chứa ROC/PR) và hình mức pocket đã bị bỏ khỏi hình chính, nên hình ROC/PR hiện là Figure 1 sẽ không còn ở bài chính; Lộc quyết giữ nó làm hình supplementary (mục 12, câu 11; tên tạm S8). Việc đổi số trong text bản thảo làm một lần sau khi phần vẽ xong (câu 10), và plan này không sửa gì trong bản thảo.

**File hình cũ trong `manuscript/figures/` mà manuscript hiện hành không gọi tới:** `figure_five_state_44`, `figure4_published_58`, `figure5_published_19`, `figure_aurka_pockets` (dựng từ cách gom pocket cũ, nội dung ghi "ATP pocket: not found" và "1 predicted pocket", không khớp mean-shift của §2.9) và thư mục `old_unused`. Plan không dùng các file này; Figure 5 vẽ lại từ kết quả mean-shift.

## 2. Figure 1. Tổng thể khoa học: kinase, túi ATP và bài toán xếp hạng pocket (SĐ)

**Thông điệp một câu.** Túi ATP của kinase giống nhau giữa các kinase nên khó chọn lọc, vì vậy người ta tìm pocket ngoài túi ATP, và bài hỏi liệu một mô hình có đặt ít nhất một pocket đã từng chứa ligand giống thuốc vào ba ứng viên đầu của một kinase hay không.

**Kiểu hình.** Cảnh liên tục theo mẫu "hình khái niệm sinh học" trong `figure_layout_patterns.md` (vùng màu viền lượn, tiêu đề đánh số, mũi tên rỗng, nhãn ngắn, không khung panel); các lần trước người dùng sửa theo hướng ít chữ trong hình, nên mỗi nhãn một cụm ngắn, phần giải thích dồn vào caption. Hướng khổ: ngang 180 mm × khoảng 110 mm (4 vùng đọc trái sang phải) hoặc dọc nếu Lộc thích; chọn khi duyệt.

**Bố cục.**
- (A) Kinase protein và túi ATP: hai thùy, hinge, ATP trong khe; một mũi tên ghi "túi ATP giống nhau giữa các kinase, khó chọn lọc" (manuscript §1.1, tham chiếu [3]). Mũi tên nhãn chỉ vào các phần mà hình thật sự vẽ.
- (B) Các loại ligand theo vị trí: Type 1, 1.5, 2 ở túi ATP, Type 3 cạnh túi ATP, Type 4 (nhãn Kincore "Allosteric") ở xa túi ATP (§1.1, [1,2,4,5]); ghi rõ nhãn là theo vị trí và không phải theo chức năng (§2.1: gọi là "distal ligand-binding").
- (C) Bài toán: một kinase, túi ATP đặt sang một bên, các ứng viên pocket được xếp hạng 1, 2, 3, ...; một ứng viên "khớp" pocket tham chiếu (một pocket đã từng chứa ligand giống thuốc lớp Allosteric trong cấu trúc tinh thể) thì là hit; Top-3 là tỉ lệ kinase có hit trong ba ứng viên đầu (§2.9). Không đưa số kết quả vào hình.
- (D) AURKA làm ca nghiên cứu: túi ATP (56 residue) và pocket thứ hai (14 residue, vị trí 166–206) (§1.3, §2.8). Không gắn tên "Y pocket" hay "vị trí TPX2" cho pocket thứ hai: manuscript chỉ nói 4 trong 6 công bố của 36 entry nhắc tương tác AURKA–TPX2, không nói đó là cùng một vị trí.

**Icon và ảnh thật.** Icon kinase, ATP, phân tử thuốc lấy từ BioRender qua MCP đã có (`search-biorender`, `custom-figure-create-session`); mỗi lần sinh icon lưu một figure vào tài khoản BioRender của Lộc, nên cần Lộc đồng ý trước. Icon do AI sinh là bản nháp: kiểm lại khoa học (ví dụ vị trí hinge, hướng của αC) trước khi gắn nhãn, kiểm giấy phép BioRender với journal. Nếu không dùng BioRender thì để ô trống đánh dấu rõ, không vẽ tay hình sinh học. Ảnh thật từ RCSB (assembly image của một entry AURKA có ligand ở pocket thứ hai) giúp panel D thuyết phục hơn; chọn entry từ `results/b1_copies_2026-12-01_res3.tsv` (cột `pdb`, `pocket_id` = pocket 2); tải ảnh cần Lộc đồng ý.

**Số trong hình.** Chỉ số định nghĩa: 4 Å (§2.2), Jaccard 0,25 (§2.9), 56 và 14 residue (§2.8). Không số kết quả.

**Dữ liệu nguồn.** Không có; số định nghĩa lấy từ manuscript, đối chiếu `results/aurka_pockets_2026-12-01.tsv` hoặc `results/b1_pockets_2026-12-01_onlyO14965.tsv` cho 56 và 14.

**Alt text và caption.** Caption nói đây là sơ đồ minh họa, không phải cấu trúc đo.

## 3. Figure 2. Framework DeepCoF-MCNN, tách dữ liệu và đánh giá (SĐ)

**Thông điệp một câu.** Chuỗi của mỗi kinase đi qua hai bộ trích đặc trưng đóng băng (ESM-2 và Boltz-2 không ligand) vào một mạng chập đa tỉ lệ cho điểm từng residue, điểm được gom thành pocket ứng viên và xếp hạng, và mọi kinase được chấm một lần bởi mô hình chưa thấy cụm của nó.

**Kiểu hình.** Sơ đồ mô hình theo mẫu "model overview" (khung dày bo góc có nhãn tab, hộp module màu kem, nón thu phóng từ vật nhỏ ra chi tiết, ma trận tô bóng, một vài hộp màu cho sự kiện như nhãn, loss, công tắc). Dọc, 180 mm × khoảng 230 mm (một trang), các giai đoạn xếp từ trên xuống; mũi tên vẽ cuối cùng để không bị khung che. Ít chữ: kích thước viết trên mũi tên ("L × 1280"), tham số và công thức để ở caption và manuscript.

**Bố cục (6 panel; nếu quá đông thì tách thành hình 2 = A–D và hình 3 = E–F, mục 12).**
- (A) Đầu vào và nhãn: chuỗi UniProt đầy đủ; nhãn một lớp: residue dương khi có nguyên tử nặng trong 4,0 Å một ligand giống thuốc lớp Allosteric của Kincore ở ít nhất một cấu trúc dùng được (độ phân giải 3,0 Å hoặc tốt hơn); residue unknown ở lại trong chuỗi nhưng bị che khỏi loss và mọi phép đo (§2.2).
- (B) Trích đặc trưng đóng băng: ESM-2 650M cho 1.280 số mỗi residue (§2.3); Boltz-2 chạy không ligand cho nhóm S (single 384 số cộng tóm tắt pair 384 số theo §2.4) và nhóm G (5 số hình học của cấu trúc apo), và chạy với 3 mảnh probe (indole, 3-hydroxypyridine, 4-methylpiperidine) có và không có ADP cho nhóm Q (4 số mỗi residue); mọi trọng số đóng băng.
- (C) Mạng: LayerNorm của embedding cộng các số hạng Boltz-2 qua cổng và phép chiếu tuyến tính (Phương trình 8) vào khối MCNN (ba tích chập depthwise cửa sổ 4, 8, 16, trung bình, cộng dư; Phương trình 5–7), rồi lớp 1.280 đến 64 đến 1 và sigmoid cho điểm từng residue (Phương trình 2, 3). Ghi trên hình: dropout 0,3, tắt ngẫu nhiên số hạng Boltz-2 của cả protein với xác suất 0,2 khi huấn luyện; 250.307 tham số (Bảng 3). Phiên bản rút gọn của mạng cho các biến thể ablation (sáu model của Bảng 3) vẽ thành "công tắc" S, G, Q.
- (D) Từ điểm residue đến pocket: 60 residue điểm cao nhất, mean-shift trong không gian 3D (σ = 4 Å, τ = 0,3), ứng viên có ít nhất 4 residue, giữ 10 residue điểm cao nhất, điểm ứng viên là trung bình 5 điểm cao nhất; ứng viên khớp lõi ATP (Jaccard ≥ 0,25) bị loại; xếp hạng; hit nếu Jaccard với một pocket tham chiếu T1–T3 ≥ 0,25 (§2.9). Hình minh họa bằng một cấu trúc kinase chung, không phải kết quả.
- (E) Tách dữ liệu: 44 kinase, 35 cụm, 5 fold; mỗi fold dùng làm test thì một bin của bốn fold còn lại làm validation (khoảng 20%) và phần còn lại làm training, không cụm nào nằm ở hai phần. Hai cách tạo cụm: theo trình tự đầy đủ (MMseqs2, identity ≥ 0,30 và coverage ≥ 0,8 cả hai chuỗi, single linkage) là cách chính, và theo miền xúc tác kinase (Smith–Waterman, identity ≥ 0,50, ít nhất 150 cột) chỉ để kiểm. Vẽ năm thanh fold với số protein của phần test (trình tự: 8, 4, 9, 13, 10; miền: 5, 8, 10, 9, 12; Bảng 2) làm minh họa độ lệch kích thước. Ba seed 2026, 2027, 2028.
- (F) Cách đánh giá: mức residue (macro AUPR theo cụm là thước chính, micro AUPR, AUROC; residue unknown bị bỏ); mức pocket (Top-k trên 43 kinase, 114 pocket tham chiếu, chia tầng T1–T3); bootstrap 1.000 lần theo cụm cho khoảng 95%; kiểm giữ lại độc lập trên 6 kinase dài (cửa sổ 560 residue, §2.11); so sánh với hai mô hình đã công bố (LBS-pLM, P2Rank) chạy nguyên trạng và hai baseline probe-only.

**Số trong hình.** Toàn là số định nghĩa của Methods và Bảng 2, 3; kiểm từng số với text khi vẽ. Không đưa số kết quả.

**Dữ liệu nguồn.** Bảng 2 có thể tạo lại từ `s1_data/s1_split_single_2026-12-04.tsv` và `s1_split_domain_2026-12-04.tsv` (hai file đều có cột vai trò từng fold); `--selftest` của script Figure 2 tạo lại số protein mỗi fold từ hai file này và đối chiếu với Bảng 2.

## 4–5. (bỏ) Hình thống kê

Lộc trả lời "này không cần" ở câu 5 của mục 12, nên hai hình thống kê (thành phần nhãn residue và các fold; pocket tham chiếu theo tầng) không được vẽ. Số liệu tương ứng nằm ở Bảng 1, 2 và §2.9 của bản thảo. Hai mục này giữ số để các tham chiếu "mục 11", "mục 12" không đổi.

## 6. (bỏ khỏi hình chính) Mức residue: đường cong, macro AUPR theo cụm và control shuffle (DL)

Lộc quyết bỏ hình này khỏi hình chính (xem câu 5b ở mục 12); riêng hai panel ROC và PR (A, B) giữ làm hình supplementary S8 và dùng nguyên hình đã có. Spec dưới đây giữ lại để dùng nếu cần quyết định lại; số liệu vẫn nằm ở Bảng 4–7.

**Thông điệp một câu.** Thêm ba nhóm đặc trưng Boltz-2 đóng băng nâng macro AUPR theo cụm của mạng ESM2+MCNN từ 0,0874 lên 0,1455, thông tin đo được nằm ở nhóm S và Q chứ không ở G, và điểm biến động lớn giữa các seed.

**Bố cục.**
- (A) Đường cong ROC của DeepCoF-MCNN, ESM2+Probe+MCNN, LBS-pLM, P2Rank (trung bình đường cong của 3 seed cho hai model huấn luyện; một lần chạy cho hai model đã công bố; đường kẻ ngẫu nhiên nét đứt xám). Đây là hình đã có trong manuscript (Figure 1 hiện hành).
- (B) Đường cong precision–recall tương ứng. Ở recall rất thấp ESM2+Probe+MCNN cao hơn DeepCoF-MCNN (đường tím hồng vọt lên khoảng 0,5); hình giữ nguyên điều đó và caption nêu.
- (C) Macro AUPR theo cụm của sáu model của Bảng 3 và hai model đã công bố, mỗi model một chấm trung bình với khoảng 95% bootstrap theo cụm, thêm vạch ngẫu nhiên 0,0559; kèm cột phụ hiệu số so với ESM2+MCNN với khoảng của hiệu số (Bảng 4, 6).
- (D) Control shuffle trên DeepCoF-MCNN: shuffle S, G, Q và cả ba trong cùng thang với mô hình đầy đủ và ESM2+MCNN (Bảng 5) cùng biến thể S+Q không G (0,1520) và chạy nhãn hoán vị (0,0599).

**Dữ liệu nguồn.**
- A, B: `pocket_ranking/results_s1/s1_curves_single_label.json` (lưới 20 điểm FPR và 18 điểm recall; 44 protein, 18.683 residue, 984 dương). Script hiện có `manuscript/checks/s1_make_figure1.py` (có `--selftest`) đã vẽ hai panel này; plan dùng lại hàm vẽ trong file mới, không ghi đè.
- C, D: `pocket_ranking/results_s1/x7_residue_selected_2026-12-07.tsv`; các cột `split`, `arm`, `measure`, `mean`, `sd`, `ci_lo`, `ci_hi`, `dESM2MCNN*`, `dDC*`. Cột `arm` chứa cả sáu model, LBS-pLM, P2Rank, random, các biến thể shuffle (`DeepCoF-MCNN_S_shuffled`, `_G_`, `_Q_`, `_three_groups_shuffled`, `_labels_permuted`) và `ESM2+S+Q+MCNN`; `measure` có `mc` (macro AUPR theo cụm) và `au` (AUROC); các measure khác kiểm khi vẽ. Số đối chiếu: `results_s1/s1_test_scores_2026-12-04.md`, `s1_shuf_2026-12-04.md`.

**Độ bất định.** Panel A, B: không vẽ băng bất định (đường trung bình 3 seed; manuscript nêu AUROC từng seed 0,647, 0,661, 0,725 cho DeepCoF-MCNN trong caption, giữ nguyên). Panel C, D: khoảng 95% bootstrap theo cụm (35 cụm) từ file; SD qua 3 seed từ cột `sd`. Giá trị từng seed của macro AUPR theo cụm chưa có trong repo (nằm trong điểm out-of-fold trên server); với dữ liệu hiện có panel C vẽ trung bình ± SD và khoảng bootstrap; Lộc đã chọn cách này (câu 7), không xuất giá trị từng seed.

**Lưu ý trung thực.** Trong Bảng 4 ESM2+Pairformer+MCNN cao nhất ở AUROC (0,7151 so với 0,6776) và ESM2+Probe+MCNN cao hơn ở một đoạn của PR; hình không làm mờ điều đó. Manuscript đã nói model chính được chọn từ trước; hình không gắn nhãn "tốt nhất".

**Về panel mất mát huấn luyện.** Quy tắc của lab cho hình nhóm model nói có thể thêm đường mất mát theo bước cập nhật; manuscript này không báo cáo log huấn luyện và repo không có log đó, nên plan không đưa panel mất mát vào (hỏi lại ở mục 12 nếu Lộc muốn).

## 7. (bỏ khỏi hình chính) Mức pocket: Top-k, theo tầng, hai split (DL)

Lộc quyết bỏ hình này khỏi hình chính (xem câu 5b ở mục 12). Spec dưới đây giữ lại để dùng nếu cần; số liệu vẫn nằm ở Bảng 8–10 và Bảng S3.

**Thông điệp một câu.** Trên 43 kinase, Top-3 của DeepCoF-MCNN là 0,326 ± 0,047 (split trình tự) và nằm trong khoảng 95% của hai baseline probe-only; lợi thế tập trung ở tầng T1 (0,387), không thấy ở T2 và T3, và giảm ở split miền (0,264).

**Bố cục.**
- (A) Top-k hit rate (k = 1, 3, 5, 10) cho năm phương pháp (P2Rank, probe-only c0, probe-only c1, DeepCoF-MCNN, ESM2+Probe+MCNN): đường nối các giá trị trung bình, 3 chấm seed rời cho hai model huấn luyện, và khoảng 95% bootstrap tại Top-3 (Bảng 8). Trục y bắt đầu từ 0 và đến 0,6.
- (B) Top-3 theo tầng T1 (31 kinase), T2 (17), T3 (14) cho năm phương pháp, chấm kèm khoảng 95% bootstrap (Bảng 9; khoảng của DeepCoF-MCNN: 0,260–0,520, 0,000–0,191, 0,000–0,154). Số kinase của mỗi tầng ghi dưới nhãn tầng; tầng T2 và T3 có ít kinase nên chấm rời, không thanh.
- (C) Split trình tự và split miền cho hai model, dạng "dumbbell" (một hàng mỗi model, một marker mỗi split, độ chênh ghi bằng chữ); nhãn tính trong script từ cùng file kết quả, không gõ tay (Bảng 10).
- (D) Số ứng viên mỗi kinase và Top-k theo số ứng viên được đưa ra (P2Rank 9,98 ứng viên, DeepCoF-MCNN 5,36; "offer5", "offer10" trong file), để độc giả thấy Top-5 và Top-10 của hai model mean-shift gần Top-3 vì số ứng viên ít.

**Dữ liệu nguồn.**
- `pocket_ranking/results_meanshift/x8_pocket_selected_2026-12-07.tsv`: các cột `split` (seq, dom), `method` (DC, Q, P2, c0, c1), `metric` (h1, h3, h5, h10, T1_h3 … T3_h10, n_cand, offer5, offer10), `mean`, `sd_seeds`, `ci_lo`, `ci_hi`, `DC_minus_method`, `diff_lo`, `diff_hi`. Đã kiểm: dòng `seq DC h3` có trung bình 0,3256, SD 0,0465, khoảng 0,1982–0,4286 (khớp Bảng 8); `seq DC T1_h3` 0,3871 (khớp §3.4); `dom DC h3` 0,2636.
- Giá trị từng seed (số kinase hit trên 43): `results_meanshift/x3_s1_main_cells_counts_2026-12-06.tsv` (split trình tự; cột `h1 h3 h5 h10 t1_3 t2_3 t3_3 …` theo từng seed) và `results_meanshift/x4_dom_counts_2026-12-07.tsv` (split miền).
- Số kinase và pocket mỗi tầng: cột `kinases`, `ref_T1`, `ref_T2`, `ref_T3` trong cùng hai file (43 / 58 / 23 / 33).

**Độ bất định.** Ba chấm seed; khoảng 95% percentile của bootstrap theo cụm trên 43 kinase (1.000 lần, seed 2026) và hiệu số cùng lần lấy mẫu; caption nhắc rằng σ và τ chọn trên chính 43 kinase này nên khoảng không bao phủ việc chọn đó và rằng 0,013 giữa 0,326 và cận trên 0,313 của P2Rank là khoảng nửa của 0,023 (một kinase trong 43).

**Dữ liệu chưa có.** Mức ngẫu nhiên ở mức pocket không có trong manuscript hay trong repo; Lộc quyết không tính (câu 6), nên hình không có vạch ngẫu nhiên và caption không nêu mức đó.

## 8. Figure 3. Ca nghiên cứu AURKA (DL + hình cấu trúc vẽ từ tọa độ)

**Cập nhật 2026-12-08 (Lộc): bỏ hình điểm theo vị trí và Jaccard (Figure 4 của bản trước); Figure 3 dựng dạng 3D như file HTML cũ `results/c4_aurka_3d_2026-12-01.html` để dễ nhìn.** Bản 3D (`f03_aurka_structure3d.{svg,pdf,png}`): mỗi Cα là một quả cầu đổ bóng nằm trên ống Cα của cấu trúc apo Boltz-2, nhìn trực giao, sắp theo độ sâu, một camera chung cho mọi ô (camera lấy từ bản 2D rồi xoay trong mặt phẳng ảnh để trục dài của các pocket nằm ngang, túi ATP bên trái). Quả cầu tô màu pocket tham chiếu (Okabe-Ito như bản 2D; residue thuộc hai pocket có chấm trong màu pocket thứ hai), residue túi ATP không thuộc pocket tham chiếu màu xám, residue chỉ thuộc ứng viên màu xám nhạt. Ứng viên hạng 1, 2, 3 là vòng đen liền, đứt nét, chấm nối quanh quả cầu kèm đường mảnh nối về số hạng ở tâm; dòng chữ dưới ô cho hạng, pocket khớp và Jaccard. Khung 3 cột: ô A pocket tham chiếu, B P2Rank, C và D probe-only, chú giải ở hàng 2, E–G DeepCoF-MCNN, H–J ESM2+Probe+MCNN. Residue 1–115 (unknown, pLDDT thấp) không vẽ. Hạn chế đã biết: các pocket nằm gần nhau nên vòng ứng viên chồng lên quả cầu pocket; nếu Lộc thấy khó đọc thì thử camera khác hoặc phóng to từng ô. Phần bên dưới là spec gốc của bản bốn panel; chỉ ý về panel A còn dùng, B, C, D không còn trong hình chính.

(Ghi chú cũ của bản 2026-12-07 giữ lại để biết lịch sử:)

**Cập nhật sau yêu cầu của Lộc (2026-12-07): tách panel A thành một hình riêng, bỏ panel C.** Figure 3 (`f03_aurka_structure.*`, lưới 3 × 4 trên cùng một góc nhìn của cấu trúc apo Boltz-2): ô A là sáu pocket tham chiếu p2–p7 (tầng T1, riêng p6 là T2) và túi ATP nét chấm; ô B P2Rank đã công bố; C, D probe-only c0 và c1; E–G DeepCoF-MCNN ba seed; H–J ESM2+Probe+MCNN ba seed. Mỗi ô vẽ ba ứng viên đầu (bao lồi nét đen, hạng trong vòng tròn trắng, chấm là residue ứng viên) và dòng chữ dưới ô cho hạng, pocket khớp và Jaccard (ví dụ "1: p3 0.40"); nếu ba ứng viên đầu không khớp pocket nào thì ghi ứng viên khớp đầu tiên ở hạng sau ("later: 7: p6 0.30" với P2Rank). Góc nhìn được chọn bằng tìm kiếm xoay trên tọa độ để các pocket tách nhau và mọi ứng viên nằm trong khung; `--selftest` dựng lại số ứng viên và Jaccard của Bảng S1 từ file ứng viên. LBS-pLM nằm trong bảng so sánh của manuscript nhưng repo không có ứng viên hay điểm theo residue của nó, nên chưa vẽ lên cấu trúc; muốn vẽ cần xuất file từ nơi chạy LBS-pLM. Figure 4 (`f04_aurka_profile_candidates.*`) giữ hai panel cũ B và D, đặt lại thành A (điểm trung bình ba seed theo vị trí, dải nhãn, unknown gạch chéo) và B (Jaccard cao nhất với pocket thứ hai, vạch 0,25). Panel đếm residue trong top-k (cũ C) bỏ hẳn; mức ngẫu nhiên có điều kiện và Bảng 11, 12 vẫn nằm trong bảng của bản thảo. Phần mô tả bên dưới là spec gốc của bản bốn panel; các ý về panel A, B, D dùng cho hai hình mới, ý về panel C không còn áp dụng.

Bản gộp bốn panel đầu tiên (`f03_aurka.{svg,pdf,png}`, script `f03_aurka.py`) vẫn nằm trong thư mục, nay chỉ còn script đó là thư viện dùng chung của hai hình mới; hai file kết quả có tên khác nhau nên không ghi đè.

Đã vẽ bản nháp (2026-12-07): `pocket_ranking/figures_out/f03_aurka.svg`, `.pdf`, `.png` (600 dpi) và `f03_aurka_provenance.json` (sha256 các file đầu vào); script `pocket_ranking/figures_code/f03_aurka.py` có `--selftest` kiểm 403 residue, 258 chấm, 54 dương, 145 unknown, túi ATP 56 và pocket thứ hai 14 residue (3 chung), cùng Bảng 11 và Jaccard của Bảng S1. Khác so với spec bên dưới: panel B vẽ cột điểm trung bình ba seed (unknown để trống, không vẽ 0) cộng một dải nhãn; cấu trúc ở panel A không vẽ residue 1–115 (unknown, pLDDT thấp); file điểm có giá trị ở mọi vị trí, nên unknown được che bằng nhãn của bài chứ không bằng ô trống của file.

**Thông điệp một câu.** Các residue của pocket thứ hai của AURKA nhận điểm cao hơn mức ngẫu nhiên ở mọi k và mọi seed, nhưng ở mức pocket ứng viên đầu của mô hình chính chỉ được tính cho pocket thứ hai ở một seed trong ba.

**Mục đích ca này.** Ca nghiên cứu để đánh giá mô hình, không để đo cấu trúc (đúng với mục tiêu Lộc đã nêu); AURKA nằm ở fold 2 của split trình tự, 403 residue, 258 residue chấm (54 dương, 204 âm, 145 unknown).

**Bố cục.**
- (A) Xương sống C-alpha của cấu trúc apo do Boltz-2 dự đoán, tô túi ATP (56 residue) và pocket thứ hai (14 residue; 3 residue chung), nhãn mũi tên "túi ATP" và "pocket thứ hai". Chỉ gắn nhãn cấu trúc con (hinge, αC) nếu tọa độ cho thấy rõ; mặc định không gắn.
- (B) Điểm DeepCoF-MCNN theo vị trí residue 1–403 (trung bình ba seed), dải màu dưới trục đánh dấu residue dương của nhãn, residue của túi ATP, residue của pocket thứ hai; residue unknown là khoảng trống.
- (C) Số residue của pocket thứ hai trong k điểm cao nhất (k = 10, 15, 20, 30, 50) cho DeepCoF-MCNN và ESM2+Probe+MCNN, mỗi seed một chấm (Bảng 11), với hai mức kỳ vọng ngẫu nhiên 14k/258 và mức có điều kiện từ Bảng 12 (số dương trong top-k nhân 14/54); trục y bắt đầu từ 0.
- (D) Ở mức pocket: với mỗi phương pháp và seed, Jaccard cao nhất giữa một ứng viên mean-shift và pocket thứ hai, vạch ngưỡng 0,25 (Bảng S1; ví dụ DeepCoF-MCNN seed 2028 0,33; ESM2+Probe+MCNN 0,20, 0,20, 0,14; P2Rank 0,00). Chấm hit (≥ 0,25) và không hit khác nhau bằng marker rỗng và đặc, không chỉ bằng màu.

**Dữ liệu nguồn.**
- A: `pocket_ranking/results/c6_all_kinases_2026-12-01.json`, khóa `O14965` (các trường `xyz`, `plddt`, `atp`, `unk`, `refs`); đối chiếu `results/c3_aurka_inputs_2026-12-01.json` (có `atp_core`, `refs`, `pockets`, `ca_raw`). Cấu trúc thực nghiệm 4J8N (dạng T287D) ở `results_experimental_structure/x1_aurka_4J8N.cif.gz` cho một phiên bản kiểm tùy chọn của panel A.
- B: `pocket_ranking/results/c4_aurka_scores_2026-12-01.json` (khóa `scores` có sáu mục `DeepCoF-MCNN s2026/s2027/s2028`, `ESM2+Probe+MCNN s2026/s2027/s2028`). Ghi chú trong file: điểm bị làm tròn hai lần (4 rồi 3 chữ số), chỉ dùng để tính hạng phân vị và màu; vì vậy số trong panel C không được tính lại từ file này mà lấy từ Bảng 11 và Bảng 12 của manuscript, đối chiếu `results_s1/s1_model_compare.txt` (phần AURKA, ties theo vị trí nhỏ hơn).
- D: `pocket_ranking/results_meanshift/x5_aurka_ms_candidates_apo_2026-12-07.tsv` (cột `method`, `seed`, `rank`, `matched_ref`, `jaccard`, `residues`) và Bảng S1.

**Độ bất định.** Ba seed là ba chấm riêng, không gộp; không khoảng bootstrap vì chỉ một protein. Caption nêu AUROC 0,539, 0,624, 0,557 của 11 residue pocket thứ hai so với 53 residue túi ATP, gần 0,5, nên điểm không chứng tỏ xếp pocket thứ hai trên túi ATP.

**Lưu ý trung thực.** Check co-folding (Figure S4) đặt cả decoy ibuprofen vào pocket thứ hai, nên Figure 3 không được dùng làm bằng chứng cơ chế; caption nhắc điều này.

### 8b. Caption đề xuất cho Figure 3 (Lộc, 2026-12-08: mấy con số dưới ô phải được giải thích trong manuscript)

Session này không sửa `manuscript.md` (thuộc manuscript-qa); đoạn dưới để manuscript-qa chép vào caption khi đổi số hình. Mọi số trong đoạn lấy từ `x5_aurka_ms_candidates_apo_2026-12-07.tsv` và Bảng S1; không có số nào mới.

> **Figure 3. Reference pockets of Aurora kinase A (AURKA) and the candidate pockets of DeepCoF-MCNN and P2Rank on the Boltz-2 apo structure.** All panels show Aurora kinase A (AURKA, UniProt O14965, human), the case study of Section 3.5. Each sphere is the C-alpha of one residue on the C-alpha trace of the apo structure that Boltz-2 predicted for Aurora kinase A; residues 1 to 115, which have no label, are not drawn. All panels use the same view. (A) The six reference pockets, numbered 2 to 7 as in the reference-pocket table of the study (pocket 6 is tier T2, the others tier T1); a residue that belongs to two pockets carries a small inner dot in the colour of the second pocket. Grey spheres are residues of the ATP pocket that belong to no reference pocket. (B) The three highest-ranked candidate pockets of DeepCoF-MCNN, seed 2026. (C) The three highest-ranked candidate pockets of P2Rank. A candidate is a group of residues built from the residue scores by mean-shift (σ = 4 Å, τ = 0.3) after the candidate that best matches the ATP core, if one reaches a Jaccard index of 0.25 with it, was removed (Section 2.9); its rank is the number in the white circle, and rank 1, 2 and 3 are drawn with a solid, a dashed and a dotted ring around its residues. Light grey spheres are candidate residues that belong to no reference pocket. The line under panels B and C reads, for ranks 1 to 3, "rank: pocket Jaccard", where "pocket" is the reference pocket the candidate is counted for (a candidate is counted for a reference pocket when its Jaccard index with that pocket is at least 0.25, unknown residues removed from both sets), and "Jaccard" is that index; a dash means that the candidate reaches 0.25 with no reference pocket. "Later" gives the first candidate beyond rank 3 that is counted for a reference pocket, with its rank (P2Rank: rank 7, pocket 6, Jaccard 0.30). For example, "1: p3 0.40" means that the top candidate is counted for pocket 3 with a Jaccard index of 0.40. DeepCoF-MCNN seed 2026 is the first of the three seeds and the reference seed of the other AURKA analyses; it was not chosen for its result, and the other two seeds are in Table S1. The co-folding control (Figure S4) places a decoy ligand in the second pocket as well, so this figure does not show a binding mechanism. LBS-pLM is not drawn because its candidate pockets were not built in the pocket analysis.

Mốc kiểm khi chép: nếu manuscript đổi σ, τ hoặc ngưỡng 0,25 thì sửa đúng ba chỗ đó; số hạng "later" của P2Rank và Jaccard 0,40 của DeepCoF-MCNN seed 2026 lấy từ Bảng S1 (đã kiểm trong `--selftest` của script).

## 9. Các figure supplementary

**S1, S2 (đã có).** Đường cong ROC/PR của bảy bộ cửa sổ và của bốn độ rộng khối MCNN; `manuscript/figures/figure1_mcnn_windows.svg`, `figure2_mcnn_width.svg`, sinh bởi `manuscript/checks/s1_make_figures_family.py` từ `results_s1/s1_curves_family.json`. Không vẽ lại, chỉ kiểm lại lần cuối khi chọn journal.

**S3. 19 cấu hình khối MCNN.** Bảng S6–S8 dạng hình: bảy bộ cửa sổ ở độ rộng 1.280 và bốn bộ ở bốn độ rộng; hai panel (validation AUPR; macro AUPR theo cụm test), mỗi cấu hình ba chấm seed (validation AUPR từng seed có trong `results_s1/s1_family_2026-12-04.md`, cột "per seed"). Cấu hình mặc định (4, 8, 16 tại 1.280) tô đậm. Giá trị từng seed của macro AUPR test chưa có trong repo (chỉ trung bình ± SD ở Bảng S6, S8); panel test dùng trung bình ± SD.

**S4. Co-folding bảy ligand vào AURKA (Bảng 13).** Heatmap ligand × điều kiện (c0, c1) của phần chia sẻ residue trong pocket thứ hai, ba mẫu mỗi ô là ba chấm, kèm ipTM; hàng đánh dấu vai trò (dương, âm ATP, decoy). Nguồn: `experiments/results/aurka_cofold_report_2026-11-28.txt` (có cột `fracT per sample`, `fracA per sample`, `ipTM per sample`, `placed`), `results/d8_aurka_samples_2026-12-01.tsv`, `dataset_v2/c8_aurka_ligands_2026-11-28.tsv`. Caption nhắc ibuprofen được đặt vào pocket thứ hai ở cả hai điều kiện.

**S5. 16 dạng đột biến.** Phân bố Jaccard của top-k giữa từng dạng đột biến và wild type (seed 2026 là tham chiếu), kèm trung vị giữa các seed của wild type (0,500, 0,539, 0,379, 0,446, 0,482 ở k = 10, 15, 20, 30, 50) làm vạch so sánh (§3.6). Nguồn: `results_experimental_structure/x2_aurka_mutants_report_2026-12-06.md`; kiểm xem file có giá trị từng dạng không; nếu chỉ có trung vị thì hình thành bảng.

**S6. ADP trong các lần chạy probe (Bảng S2).** Histogram phần chia sẻ footprint của ADP trong lõi ATP trên 132 lần chạy (124 trên ngưỡng 0,5; trung vị 0,93). Nguồn: `results/d8_q_runs_2026-12-01.tsv` (cột `share`, `cover`, `ok`) và `results/d8_summary_2026-12-01.txt`.

**S7 (tùy chọn). Độ nhạy σ và τ.** Heatmap Top-3 và Top-10 theo σ = 3–6 Å và gán cứng hay τ = 0,3 cho hai model (Bảng S5; DeepCoF-MCNN Top-10 0,403 tại σ = 4 Å, 0,318 và 0,178 tại 5 và 6 Å). Nguồn: Bảng S5, `results_meanshift/x3_s1_report_2026-12-06.md`. Bảng S5 đã đủ nếu journal không cho nhiều hình.

## 10. Chi tiết chung về dữ liệu, cách ghi truy xuất

- Mỗi số trong hình có cột "nơi lấy" trong file JSON kèm theo hình: tên file nguồn, sha256, dòng hoặc ô.
- Các số hiển thị trong chú thích hoặc nhãn đều tính trong script từ cùng file với hình; không gõ tay, đúng bài học "text gõ tay lệch CSV" của quy tắc lab cho hình dumbbell.
- Mỗi caption có câu nói rõ đơn vị lặp lại (kinase, cụm, seed, residue), loại khoảng, và n.
- Các file kết quả pocket (`results_meanshift/*`, `results_s1/x7_*`) không có hash ghi trong manifest (theo mục Data and code availability của manuscript); file hash là `s1_data/s1_server_manifest_2026-12-04.tsv` chỉ cho file residue-level. Script ghi sha256 đã tính tại lúc vẽ, và nhắc rằng các file này chưa có hash gốc.

## 11. Dữ liệu chưa có hoặc cần xuất thêm

| Nhu cầu | Figure | Tình trạng | Cần làm |
|---|---|---|---|
| Điểm AURKA chưa làm tròn | 3C | `c4_aurka_scores` làm tròn | dùng Bảng 11, 12 của manuscript cho số đếm |
| Ảnh RCSB thật cho Figure 1D | 1D | cần tải | Lộc đồng ý (câu 8 mục 12); nêu entry, nguồn, kích thước trước khi tải |
| Icon BioRender | 1, 2 | MCP có sẵn | Lộc đồng ý (câu 8); vẫn báo trước mỗi lần sinh vì lưu một figure vào tài khoản BioRender |
| matplotlib | các DL | chưa cài trên máy này | Lộc đồng ý cài (câu 8), trong môi trường ảo riêng; script hiện có vẫn dùng SVG thuần + Edge headless |
| Figma MCP | 1, 2 | server cần cấp quyền đăng nhập (/mcp); gói Starter giới hạn số lần gọi | Lộc cấp quyền khi tới bước dựng Figma |
| Hash cho file kết quả pocket | tất cả | không có trong manifest | script ghi hash lúc vẽ |

Không figure nào cần chạy Boltz-2 hay huấn luyện lại.

## 12. Câu hỏi mở cần Lộc quyết

Số hình trong mỗi câu là số tại lúc hỏi, trước khi Lộc bỏ hai hình thống kê ở câu 5; các câu trả lời bên dưới đã chốt và các mục khác của file đã theo số mới.

1. Journal đích là gì? Khổ cột, số hình tối đa và định dạng file phụ thuộc vào đó; plan đang thiết kế tạm cho 180 mm (2 cột) và kiểm ở 85 mm.
   TRẢ LỜI (Lộc, 2026-12-07): nhắm các journal Q1 liên quan nói chung, chưa chọn một journal cụ thể. Hệ quả cho plan: giữ khổ chung 180 mm / 85 mm, Arial, chữ nhỏ nhất 7 pt, xuất vector và PNG 600 dpi; không ghi khổ riêng của từng journal vì chưa kiểm trang hướng dẫn tác giả; khi chọn journal thì kiểm lại và chỉ điều chỉnh khổ, không vẽ lại. Số hình chính cuối cùng là 5 (xem câu 5); nếu journal được chọn giới hạn thấp hơn thì sẽ hỏi lại Lộc hình nào chuyển.
2. Số hình chính so với supplementary: plan đề xuất 7 hình chính (1–7) và 7 hình supplementary (S1–S7). Nếu journal giới hạn (ví dụ 5–6 hình chính) thì Figure 4 sang supplementary và Figure 3 vẫn giữ.
   TRẢ LỜI (Lộc, 2026-12-07): giữ 7 hình chính + 7 hình supplementary; số này đã được câu 5 điều chỉnh thành 5 hình chính + 7 hình supplementary.
3. Kiểu sơ đồ cho Figure 1 và 2: BioRender cho icon và SVG cho phần hình học (đề xuất); hay Figma cho cả hai; khổ ngang hay dọc cho Figure 1; Lộc có bài của lab muốn làm mẫu phong cách không.
   TRẢ LỜI (Lộc, 2026-12-07): BioRender cho icon cộng SVG cho phần hình học, và dựng luôn trong Figma. Hệ quả cho plan: SVG sinh từ script là bản gốc trên đĩa, nhập vào Figma qua `upload_assets`, đổi font Arial sang Arimo, chụp lại để kiểm (quy trình ở `figure_layout_patterns.md`). Máy chủ Figma MCP của session hiện cần được cấp quyền đăng nhập trước (/mcp), và gói Starter có giới hạn số lần gọi, nên gộp các bước vào ít lần gọi. Việc sinh icon BioRender mỗi lần lưu một figure vào tài khoản của Lộc; mỗi lần sinh vẫn báo trước. Hướng khổ và bài mẫu của lab chưa được trả lời: mặc định Figure 1 khổ ngang 180 × 110 mm, Figure 2 khổ dọc, không có bài mẫu, cho tới khi Lộc nói khác.
4. Figure 2: một hình sáu panel hay tách "framework" (A–D) và "tách dữ liệu và đánh giá" (E–F) thành hai hình.
   TRẢ LỜI (Lộc, 2026-12-07): một hình sáu panel (A–F), khổ dọc một trang.
5. Hình thống kê: hai hình (Figure 3 và 4, đề xuất) hay một.
   TRẢ LỜI (Lộc, 2026-12-07): "này không cần", hiểu là không làm hình thống kê (bỏ cả Figure 3 và Figure 4); số liệu thành phần nhãn, fold và pocket tham chiếu vẫn nằm ở Bảng 1, 2 của bản thảo. Hệ quả: số hình chính còn 5 (sơ đồ sinh học, framework, mức residue, mức pocket, AURKA), các hình sau đánh số lại, và các mục 0, 4–5, 11, 13 đã được cập nhật. Cách hiểu "không làm hình thống kê" là suy luận của mình từ một câu trả lời ngắn; nếu Lộc chỉ muốn bỏ một trong hai hình thì nói lại.
5b. (bổ sung) Lộc nói "hình 3, 4 bỏ đi cũng được"; sau khi hỏi lại, Lộc chỉ hai hình đề xuất là hình mức residue (ROC/PR, macro AUPR, control shuffle) và hình mức pocket Top-k. TRẢ LỜI: bỏ cả hai khỏi hình chính. Hệ quả: hình chính còn 3 (sơ đồ sinh học, framework, AURKA), supplementary giữ S1–S7; mục 0, 1, 6, 7, 8, 11, 13 đã cập nhật.
6. Có tính mức ngẫu nhiên ở mức pocket (CPU, từ danh sách ứng viên trên server) để vẽ vạch tham chiếu ở Figure 6 không.
   TRẢ LỜI (Lộc, 2026-12-07): không tính, bỏ qua; hình Top-k không có vạch ngẫu nhiên ở mức pocket (không còn dòng này trong mục 11 cần làm).
7. Figure 5C, 5D: chấp nhận trung bình ± SD cộng khoảng bootstrap như hiện có, hay xuất giá trị từng seed từ server để vẽ ba chấm.
   TRẢ LỜI (Lộc, 2026-12-07): trung bình ± SD cộng khoảng bootstrap, dùng `results_s1/x7_residue_selected_2026-12-07.tsv`; không xuất giá trị từng seed (không còn dòng này trong mục 11).
8. Đồng ý cho tải ảnh RCSB, dùng BioRender sinh icon, và cài matplotlib không.
   TRẢ LỜI (Lộc, 2026-12-07): đồng ý cả ba: tải ảnh RCSB, sinh icon BioRender, cài matplotlib. Đây là sự đồng ý ở mức kế hoạch cho lúc vẽ; trước khi tải ảnh RCSB mình sẽ nêu tên entry, nguồn và kích thước, và trước mỗi lần sinh icon BioRender mình sẽ báo vì nó lưu một figure vào tài khoản của Lộc. Cài matplotlib sẽ làm trong một môi trường ảo riêng, không đụng môi trường dự án.
9. Có thêm panel mất mát huấn luyện (quy tắc lab cho hình nhóm model) không; hiện plan bỏ vì manuscript không báo cáo log huấn luyện.
   TRẢ LỜI (Lộc, 2026-12-07): không thêm panel mất mát.
10. Việc đổi số hình trong text (ROC/PR hiện là Figure 1 sẽ thành Figure 5) giao cho session manuscript-qa sau khi Lộc duyệt.
   TRẢ LỜI (Lộc, 2026-12-07): chờ phần vẽ xong rồi đổi một lần. Session này không đổi gì trong text; khi giao cho manuscript-qa sẽ gửi danh sách số cũ sang số mới: hai sơ đồ mới là Figure 1 và 2, AURKA là Figure 3, và hình ROC/PR hiện là Figure 1 xử lý theo câu 11.
11. (mới, sau câu 5) Hình ROC/PR đang là Figure 1 của bản thảo và §3.3 tả nó: giữ làm hình supplementary hay bỏ khỏi bài.
   TRẢ LỜI (Lộc, 2026-12-07): giữ làm hình supplementary. Hình đã có (`manuscript/figures/figure3_curves_44.svg`, script `manuscript/checks/s1_make_figure1.py`) được dùng nguyên, đặt tạm tên S8; số thứ tự cuối trong nhóm S theo thứ tự trích dẫn trong text, do session manuscript-qa xếp khi đổi số một lần (câu 10).

## 13. Thứ tự làm sau khi duyệt

1. Figure 3 (AURKA 3D; đã vẽ bản nháp 2026-12-08, chờ Lộc xem).
2. Figure 2 rồi Figure 1 (sơ đồ; cần cấp quyền Figma, báo trước mỗi lần sinh icon BioRender, chọn entry RCSB và nêu trước khi tải), vì sơ đồ tốn lặp duyệt.
3. S3–S7 (S8 đã có hình, chỉ kiểm lại khi chọn journal).

Mỗi figure khi vẽ xong phải: chạy `--selftest`, render ra PNG, mở xem ở kích thước cuối, chạy `image_metadata.py` và `palette_audit.py` của skill, rồi mới báo Lộc.

## 13b. Figure 2 v3 theo kiểu hình workflow của lab Ou (2026-12-08)

- Kiểm tra 5 bài MCNN của nhóm Ou mở được trên PMC (CFTR_TL, CaBind_MCNN, DeepEpiIL13, MCNN_MC, NA_mCNN): hình workflow của cả 5 bài kết thúc ở Classification / Prediction result; không bài nào vẽ panel evaluation (chỉ số, đường ROC nằm ở các hình sau). Phần "đánh giá" chỉ hiện dưới dạng chia dữ liệu (Training / Testing / Independent, 5-fold CV + independent test set) nằm ngay trong panel Data collection. Vì vậy panel F (evaluation) vẫn bỏ.
- Mẫu bố cục rút ra: dọc, 4 khối xếp chồng, tên khối nằm trong tab ở góc trái; Data collection có icon cơ sở dữ liệu/thư mục, số lượng và chia tập; Feature extraction: chuỗi → token → encoder (hộp nét đứt) → ma trận embedding ghi kích thước (L × 1024); Multi-window scanning: khối 3D, cửa sổ màu trong suốt, hình phễu xuống từng đầu ra; Classification: dải concat → fully connected → hai ô positive/negative.
- File mới: figures_code/f02_framework_v3.py (có --selftest) → figures_out/f02_framework_v3.{svg,pdf,png}, 180 × 233 mm, PNG 4250 × 5513 ở 600 dpi. v2 và bản sáu panel cũ giữ nguyên.
- Hình ảnh tham khảo của lab tải về thư mục tạm (scratchpad\ou_figs), không nằm trong repo, chỉ để xem; không chép nét vẽ nào.
- Chỉnh v3 lần 2 (2026-12-08): Data collection bỏ mô tả dài, mũi tên dài và đậm hơn, thêm mũi tên từ "44 kinases" xuống ô nhãn; nhãn ghi Positive / Negative / Unknown kèm một cụm ngắn; bỏ hai dòng cluster/check split (đưa vào caption). Feature extraction: một chuỗi, hai mũi tên sang ESM-2 và Boltz-2; hộp Boltz-2 dùng hình 3D thật (Cα của mô hình apo AURKA, gradient màu N→C); ma trận và dải điểm là gradient liền thay cho ô rời; bỏ đoạn thừa của đường dẫn tới S/G/Q. Ranking pockets còn 3 bước một dòng, hình nằm gọn trong khung (clip).
- Chỉnh v3 lần 3 (2026-12-08): ma trận đổi sang một gradient sáng→đậm kèm vạch hàng (dễ đọc hơn); hộp Boltz-2 to hơn (290 × 224, hình 3D lớn hơn); bốn ma trận ESM-2, S, G, Q xếp thành bốn hàng, gom bằng một ngoặc vào ô "Combine" nằm trong khung Feature extraction, từ đó một mũi tên duy nhất đi xuống khối Multi-window scanning (thay cho bốn đường chụm dưới khung).
- Chỉnh v3 lần 4 (2026-12-08): bỏ chữ "Combine"; bốn đường gom thành bốn đường cong mịn hội tụ về một chấm rồi một mũi tên đi xuống; chip "frozen" nằm trên viền hộp, không đè tiêu đề; ESM-2 vẽ bằng chồng ba lớp thay cho các ô Encoder; ma trận vẽ dọc (L hàng cao, đặc trưng là chiều ngang), bốn hàng cùng chiều cao.
- Chỉnh v3 lần 5 (2026-12-08): ma trận vẽ ngang theo mẫu của lab (cột = residue, có chữ M E S N Y T trên ma trận ESM-2; hàng = số đặc trưng; ô tô nhạt, đổi mềm); phần gom trở lại một ngoặc vuông chung cho bốn hàng rồi một đường xuống khối Multi-window scanning.
- Chỉnh v3 lần 6 (2026-12-08): icon ESM-2 đổi sang mạng nhiều lớp nhỏ (nút nối từng lớp); khối Multi-window scanning vẽ theo kiểu neighbor scanning của lab: ma trận ngang (L × 1,280), ba cửa sổ 4, 8, 16 cột đánh dấu trên ma trận, phễu xuống các cột cửa sổ, rồi trung bình, residual, đầu chấm điểm.
- Chỉnh v3 lần 7 (2026-12-08): icon ESM-2 đổi sang khối ô ma trận (ba cột ô, dấu + giữa hai cột cuối, vài ô tô đậm) theo mẫu transformer của lab, thay cho mạng nhiều lớp.
- Chỉnh v3 lần 8 (2026-12-08): bỏ dấu + trong icon ESM-2 (không có nghĩa được định nghĩa trong manuscript).
- Chỉnh v3 lần 9 (2026-12-08): ma trận S vẽ thành một ma trận hai phần liền nhau (single representation 384 trên, pair summary 384 dưới, vạch chia đậm), nhãn L × (384 + 384); cả hai phần cùng L cột vì manuscript cho mỗi residue 384 số của s và 384 số tóm tắt z.
- Chỉnh v3 lần 10 (2026-12-08): icon ESM-2, ba cột ô cách đều nhau (20 px), hết cột thứ ba tách xa.
- Chỉnh v3 lần 11 (2026-12-08): ma trận S bỏ vạch chia, vẽ liền một khối 6 hàng; hai phần 384 + 384 chỉ nêu ở nhãn và caption.

## 13c. Figure 1 nháp 1 (2026-12-08)

- Khổ ngang 180 × 103 mm, bốn vùng (tab tiêu đề như Figure 2): ATP pocket (kinase + phóng to ligand ở túi ATP), Ligand types (các vòng theo vị trí, hình học), Pocket ranking (pocket tham chiếu, ứng viên xếp hạng 1 đến 3, hit khi Jaccard ≥ 0.25, Top-3), Case study (AURKA, túi ATP 56 residue và pocket thứ hai 14 residue, phóng to ligand ở pocket thứ hai).
- Protein vẽ từ tọa độ thật của PDB 5DPV chain A (tải từ files.rcsb.org, lưu `figures_data/5DPV.pdb`): ligand SKE ở túi ATP, ligand 5DN ở pocket thứ hai (khoảng cách tâm ligand tới Cα gần nhất 4,7 Å và 6,1 Å). Ảnh JPEG của RCSB (454 × 454) đã tải nhưng không dùng vì độ phân giải thấp cho khổ in; nó chỉ để đối chiếu vị trí ligand.
- Vùng 3: vị trí ứng viên chỉ minh họa (không phải kết quả mô hình). Vùng 2 chỉ hình học. Không có số kết quả.
- BioRender: tìm "protein kinase" chỉ ra template cả hình, không có icon lẻ; không sinh icon (Lộc chọn dùng ảnh thật + SVG). Figma: chưa đăng nhập (cần /mcp), chưa dựng.
- File: figures_code/f01_concept.py (có --selftest) → figures_out/f01_concept.{svg,pdf,png} + provenance.

- Figure 1 nháp 2 (2026-12-08): một khung, một kinase lớn (5DPV, vẽ từ toạ độ), mô tả ATP pocket / second pocket / candidates ở bên phải, phóng to ligand 5DN. Script `figures_code/f01_concept_one.py`, kết quả `figures_out/f01_concept_one.{svg,pdf,png}`. Vị trí vòng 1, 2, 3 chỉ để minh hoạ.
- Thử sinh icon BioRender (2026-12-08, một lần, đã lưu một figure vào tài khoản của Lộc: https://app.biorender.com/illustrations/ec2ba9104530f4468b0d0443): ra hình hai thuỳ dạng hoạt hình (ATP và một phân tử nhỏ), không giống cấu trúc kinase thật, nên chưa dùng trong Figure 1.
- Figure 1 nháp 3 (2026-12-08, theo yêu cầu của Lộc): bỏ khung và tiêu đề, nền xanh nhạt #eef3f8, thêm ảnh thật RCSB 5DPV bên trái (`figures_data/5dpv_assembly-1.jpeg`, 454 × 454 px, phóng lên khi xuất nên chỉ là ảnh minh hoạ), ATP pocket đổi sang xanh dương #0072B2, bỏ chữ về Type 1/1.5/2/3/4. Ý "loại ligand đặt theo vị trí, không theo chức năng" chuyển xuống caption.

- Supplementary S3 đến S7 (2026-12-08): đã vẽ cả năm, script `figures_code/f05_*.py`, kết quả `figures_out/s3_mcnn_settings`, `s4_cofold_aurka`, `s5_aurka_mutants`, `s6_adp_atp_core`, `s7_meanshift_sensitivity` (svg, pdf, png 600 dpi, provenance json). Mọi số được phân tích từ file nguồn và đối chiếu với manuscript hoặc supplementary trong `--selftest`. Caption nháp ở `figures_plan/figure_captions_2026-12-08.md`. S5 chỉ có điều kiện C0, seed 2026 (báo cáo x2 chỉ cho trung vị ở các điều kiện còn lại).
