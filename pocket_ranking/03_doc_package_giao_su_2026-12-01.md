# 03. Đọc package Drive của giáo sư — ghi chép và các điểm phải trao đổi

Nguồn: Google Drive folder `OuLab_Kinase_NonATP_Redesign_2026` (public, không cần đăng nhập), đọc ngày 2026-12-01. Đọc trong browser, **không tải file nào về máy, không chạy script nào**. Mọi con số dưới đây là **do package tự báo**, chưa ai kiểm chứng; đừng chép vào manuscript.

Đã đọc toàn văn: `00_README_Student_Handoff_EN.md`, `02_Phase3_Benchmark_and_AURKA_CaseStudy_Report_EN.md` (27 KB), `03_v2_AllDistance_3DShell_Upgrade_Report_EN.md` (19 KB), `05_v3_Structured_Peptide_and_Modality_Router_Report_EN.md` (phần 1–4), `01_Phase2_Statistical_Inventory_Report_EN.md` (phần 1–4). Chưa đọc: `04_NonATP_Pocket_Taxonomy_and_Properties_EN.md`, các bảng CSV, các script `.py`, bundle `.zip`.

---

## A. Package là cái gì

Một pipeline hoàn chỉnh do nhóm giáo sư (OuLab) gen sẵn, tên dự án mới: *"Beyond the Known ATP Cleft: 3D PDB Statistical Inventory, Prioritization, and Multi-Category Classification of Non-ATP Druggable Regions on Human Kinases"*. File handoff ghi "Prepared for: Master's Student Duc-Loc Nguyen (Lộc)", và mục 1 của nó tên là *"Why This Redesign Replaces DeepCoF-MCNN v1"*.

Nó có ba đời, mỗi đời đổi định nghĩa bài toán:

| Đời | Mask ATP | Positive | Model đề xuất |
|---|---|---|---|
| Phase 2–3 | `M_ATP_core`, khoảng 48 residue, `min_hinge ≥ 6,0 Å` | 77 kinase có pocket non-ATP (CAT_1 ∪ CAT_2) | B3/B4 SE-MCNN khoảng 108K tham số |
| v2 | `M_ATP_strict`, **đúng 21 vị trí KLIFS** của khe Mg-ATP | mở lên **130 kinase, 293 pocket**, chia ba tầng khoảng cách | B5/B6 ATP-Anchored 3D-Shell SE-MCNN, khoảng 196–205K tham số |
| v3 | như v2 | như v2, thêm 4 modality | B7 Peptido3DShell + router 4 modality + thiết kế cyclic peptide AURKA vs AURKB |

Dữ liệu: 555 kinase domain người, 343 có cấu trúc PDB ≤ 3,5 Å (Phase2 ghi 7.901 entry / 12.013 chain), residue không resolve bị mask `UNKNOWN (-1)` (181.521 residue), residue khe ATP mask `M_ATP_core (-2)` (14.302 residue), còn 96.960 residue bề mặt non-ATP.

Nhãn 5 lớp: CAT_1 Type 3 proximal (22 kinase, 25 region), CAT_2 distal small molecule và fragment (89 kinase, 204 region), CAT_3 peptide/PPI (114 kinase, 217 region), CAT_4 cofactor/lipid nội sinh (38 kinase, 34 region), CAT_5 phụ gia/ion **loại hẳn** (17.837 instance). Positive chính Task A = CAT_1 ∪ CAT_2: 93 kinase, 220 region, 1.603 residue tiếp xúc.

Split: alignment toàn cục **chỉ trên catalytic domain** `[cat_start..cat_end]`, 38 cluster ở 30% identity và 63 cluster ở 40% (max_cross_fold_id = 0,3987), cộng LOKGO (leave-one-kinase-group-out) và temporal split sau 2024. Các file split đã đóng băng thành CSV.

---

## B. Kết quả thật của package

### B1. Bảng chính v2 (all-distance, CV 5 fold theo catalytic domain 30%)

| Method | Top-1 | Top-3 | Top-3 95% CI | AUROC | MCC |
|---|---:|---:|---|---:|---:|
| P2Rank v2.5.1 | 0,4083 | 0,7000 | [0,600–0,750] | 0,6478 | 0,149 |
| Cryptic-GNM + opposing-cavity | 0,3250 | 0,5750 | [0,484–0,711] | 0,6110 | 0,091 |
| Direct Probe-Only (+ADP, không NN) | 0,2333 | 0,5083 | [0,422–0,574] | 0,5564 | 0,081 |
| LBS-pLM (ESM-2, 1D) | 0,6278 | 0,8139 | [0,663–0,916] | 0,6702 | 0,235 |
| 1D-Seq Conv1d SE-MCNN + 3D scalar | 0,6083 | 0,8056 | [0,680–0,908] | 0,6573 | 0,217 |
| **B5 ATP-Anchored 3D-Shell SE-MCNN** | 0,5917 | 0,8139 | [0,684–0,888] | 0,6540 | 0,223 |
| **B6 3D-Shell + probe (+ADP)** | 0,5861 | **0,8306** | [0,727–0,934] | 0,6742 | 0,212 |

Họ quảng cáo: Top-3 từ 70,0% (P2Rank) lên 83,1% (B6).

### B2. Nhưng bảng phân tầng theo khoảng cách nói khác (cùng file, mục 3)

| Method | Proximal < 12,5 Å (70 kinase) Top-3 | Mid 12,5–22 Å (78) Top-3 | **Distal ≥ 22 Å (39) Top-1 / Top-3** | Distal AUROC |
|---|---:|---:|---:|---:|
| P2Rank | 0,8000 | 0,4744 | 0,1538 / **0,3333** | 0,5737 |
| Cryptic-GNM | 0,4286 | 0,4872 | 0,1026 / **0,4615** | 0,5443 |
| Direct Probe-Only (+ADP) | 0,2857 | 0,4872 | 0,2051 / **0,4872** | 0,5606 |
| LBS-pLM | 0,9571 | 0,6538 | **0,0000** / 0,1026 | 0,5036 |
| 1D-Seq SE-MCNN | 0,9571 | 0,6538 | **0,0000** / 0,1282 | 0,4830 |
| B5 3D-Shell | 0,9571 | 0,6154 | **0,0000** / **0,0769** | 0,5272 |
| B6 3D-Shell + probe | 0,9429 | 0,6026 | **0,0000** / 0,2051 | 0,5433 |

Đọc bảng này theo đúng câu hỏi mà chính giáo sư viết trong email ("place at least one structurally supported **distal** pocket among the top three"): **ở tầng distal, bốn model học máy đều có Top-1 = 0,0, và Top-3 chỉ 7,7% đến 20,5%; model đề xuất B5 là thấp nhất trong tất cả các phương pháp. Hai phương pháp không có mạng neural lại cao nhất: probe-only 48,7% và GNM flexibility 46,2%, rồi P2Rank 33,3%.** AUROC tầng distal của mọi phương pháp nằm trong 0,48–0,57, tức quanh mức ngẫu nhiên.

Nguyên nhân của con số 83%: v2 nới mask từ khoảng 48 residue xuống đúng 21 vị trí KLIFS và gộp **proximal** vào positive, nên 118 trong 293 pocket (40%) nằm cách khe ATP dưới 12,5 Å. Pocket proximal thì Top-3 đạt 94–96% — dễ hiểu, vì chúng nằm ngay sát khe ATP vừa bị mask, model chỉ cần chỉ vào vùng cạnh ATP. Phần "cải thiện" từ 58% lên 83% do đó đến từ **đổi định nghĩa positive**, không phải từ phương pháp tốt hơn.

### B3. Bảng Phase 3 (mask `M_ATP_core` rộng hơn, gần với bài hiện tại hơn)

Top-3: GNM flexibility 0,6486 là cao nhất, B6 hybrid 0,6081, P2Rank 0,5811, B3 0,5721, seq-only control 0,5631, LBS-pLM retrained 0,5541, probe-only c0 0,5541, probe-only c1 (+ADP) 0,4865. AUROC: P2Rank 0,5895 cao nhất; LBS-pLM 0,4943 và seq-only 0,4912 **dưới 0,5**. Mọi khoảng tin cậy 95% chồng nhau rất nhiều (ví dụ [0,522–0,735] so với [0,467–0,714]).

Tức ở định nghĩa mask rộng, **không model học máy nào vượt được một baseline hình học/động lực cổ điển**, và kết luận duy nhất chắc chắn là: một khi mask khe ATP, model chỉ-chuỗi rơi về mức ngẫu nhiên.

### B4. AURKA

Cấu trúc đầu vào `5DNR:A` (apo đơn phân, không AurkinA, không TPX2) — thiết kế chống rò rỉ tốt. Y-pocket mặt lưng (`AurA_R1`, CAT_2 ∩ CAT_3, Jaccard 0,929 với giao TPX2 ∩ AurkinA) xếp hạng: P2Rank #2, probe-only (+ADP) #4, B3 #2, **B4 hybrid #1**. Đã có hình `fig_aurka_3d_ranked_pockets.png/.pdf`.

Apo so với holo (77 kinase có cả hai): P2Rank Top-3 trên apo 33,8%, trên holo 44,2%, tức **holo thổi phồng 10,4 điểm**. Kèm lời nhắc trong file: *"Mandatory Rule for Lộc's Thesis: Never evaluate pocket discovery on holo structures co-crystallized with the target non-ATP ligand."* Đây là điểm đúng và quan trọng.

---

## C. Bảy điểm phải trao đổi

1. **Kết luận của package không khớp với headline của nó.** Ở tầng distal, model đề xuất kém hơn cả probe-only và P2Rank, Top-1 = 0. Nếu lấy package làm bài, phần Results phải nói thẳng điều đó, nếu không thì chính giáo sư sẽ bị một reviewer bắt đúng lỗi mà ông đang bắt mình sửa.

2. **"Probe" trong package KHÔNG phải Boltz-2.** Chú thích trong Phase 3 ghi rõ: trên máy CPU không có CUDA, B2 và B4 dùng *"analytical 3-fragment (indole, 3-hydroxypyridine, 4-methylpiperidine) Connolly-shell Boltzmann grid probe ± Mg-ADP"*, và muốn dùng Boltz-2 thật thì phải chạy notebook Colab GPU. Ba fragment đúng bằng ba fragment nhóm Q của bài hiện tại, nhưng cách sinh thì khác hoàn toàn. Vậy **toàn bộ package chưa chạy Boltz-2 một lần nào**, trong khi nhóm Q của mình là Boltz-2 thật, 348 lần chạy, đã xong. Đây là chỗ đóng góp của mình vẫn còn nguyên giá trị.

3. **Panel decoy Tier-3 tự mâu thuẫn.** Báo cáo viết "all 5 true Y-pocket binders score 7,89–8,19 (100% separation, AUROC = 1,000)", nhưng chính bảng bên dưới cho Compound_13 (một binder thật, 6VPM) = **4,095**, thấp hơn 9 trong 20 decoy, trong đó Decoy_16 = 4,463 và Decoy_20 = 4,412. Ngoài ra bốn binder có **cùng y hệt** một bộ số (`geometric_placement_score` 0,96, strain 2,03, điểm 8,206), gợi ý giá trị được gán theo nhóm chứ không tính riêng từng ligand, và tên cột cũng ghi `estimated` với `proxy`. Chưa kiểm được điều này vì chưa đọc script, nhưng không dùng kết quả này để bác bỏ ibuprofen của bài hiện tại cho đến khi làm rõ.

4. **Số liệu không nhất quán giữa các file.** README ghi 9.439 file `.cif.gz` của 343 kinase, Phase 2 ghi 7.901 entry / 12.013 chain. README ghi 77 kinase có pocket drug-like, bảng Inv-1 ghi 79, bảng Inv-2 ghi 93 cho CAT_1 ∪ CAT_2, v2 ghi 130. Phải chốt một con số trước khi viết bất cứ câu nào.

5. **Không so trực tiếp được với số của bài hiện tại.** Định nghĩa positive, mask ATP, đơn vị đánh giá (pocket/patch thay vì residue) và cohort đều khác. Dòng "REFERENCE: Previous Draft v1" trong bảng Inv-2 ghi "CONTAMINATED v1: 24,0% (310/1295) buffer/ion positives; 14/58 kinases had 0 drug-like ligands" — chú ý: **con số 310/1.295 và 14/58 chính là số mà bài của mình tự báo** ở §2.1 và §4.1. Tức phần "audit v1" của họ dựa trên chính phần mình đã khai báo minh bạch, không phải phát hiện mới.

6. **v3 đi xa ngoài phạm vi email.** ProteinMPNN/SolubleMPNN, router 4 modality, thiết kế de novo cyclic peptide chọn lọc AURKA so với AURKB — email không nhắc gì đến những thứ này. v3 lại chạy trên `Intel(R) Arc(TM) 140V GPU` với `PyTorch 2.15.0+xpu`; máy của Lộc là RTX 4060 Ti 16 GB với torch 2.5.1 CUDA 12.1, nên **không reproduce được** phần v3 tại chỗ.

7. **Email và README nói hai chuyện khác nhau.** Email: "Keep DeepCoF-MCNN as the prespecified model in the current analysis". README: "replaces DeepCoF-MCNN v1", đổi cả tiêu đề dự án. Phải hỏi giáo sư muốn cái nào trước khi làm tiếp, vì nó quyết định đây là revise hay một bài mới.

---

## D. Những thứ trong package nên lấy, bất kể quyết định cuối

Đây là phần có giá trị thật và không phụ thuộc vào con số của họ:

- **Mask ATP làm prior và loại khe ATP khỏi danh sách ứng viên** — giải quyết đúng vấn đề của bài hiện tại.
- **Nhãn ba trạng thái với `UNKNOWN (-1)` cho residue không resolve**, loại khỏi mẫu số âm và khỏi loss. Giống R4/R6 đã khai báo ở `02_rules_label_2026-12-01.md`, nhưng họ làm trên cấu trúc thực nghiệm, cách này đúng hơn cách tính trên cấu trúc apo của Boltz.
- **Taxonomy 5 lớp** tách Type 3 proximal, distal drug-like, fragment, peptide/PPI, cofactor/lipid, và loại hẳn phụ gia/ion.
- **Clustering trên catalytic domain** thay vì chuỗi đầy đủ, cộng LOKGO và temporal split.
- **Endpoint Top-k hit rate per-kinase** với cluster bootstrap CI.
- **Baseline probe-only không mạng neural** và **baseline flexibility (GNM/B-factor)** — baseline thứ hai này email không nhắc nhưng lại là baseline mạnh nhất ở nhiều chỗ, nên bắt buộc phải có.
- **Audit apo so với holo** và quy tắc không đánh giá trên cấu trúc holo.
- **Phân tầng theo khoảng cách tới khe ATP** — đây là bài học lớn nhất của cả package: không phân tầng thì một con số Top-3 gộp sẽ che mất chuyện tầng distal gần như không giải được.
- **AURKA dùng `5DNR:A` apo** làm đầu vào ca nghiên cứu, thay vì cấu trúc có ligand.

## E. Đề xuất của tôi

Lấy **khung** (mục D) và **tự chạy lại trên dữ liệu của mình**, giữ nhóm Q Boltz-2 thật làm phần đóng góp riêng, báo cáo kết quả **phân tầng theo khoảng cách** và đặt probe-only cùng flexibility làm baseline bắt buộc. Không chép bất kỳ con số nào của package vào manuscript khi chưa chạy lại được. Trước khi làm, gửi giáo sư một thư ngắn hỏi ba điều: (i) giữ DeepCoF-MCNN hay thay bằng redesign; (ii) mask `M_ATP_core` hay `M_ATP_strict`, vì nó đổi hẳn kết luận; (iii) ai chịu trách nhiệm về số của package, vì có chỗ tự mâu thuẫn và chưa reproduce được.

---

## F. Quyết định của Lộc (2026-12-01)

**Lấy khung, tự chạy lại.** Nghĩa là:

- Lấy toàn bộ mục D làm quyết định thiết kế của hướng mới. Không lấy một con số nào của package.
- Mọi số trong manuscript phải do pipeline trong `pocket_ranking/tools/` chạy ra trên dữ liệu của mình, trên máy của mình (RTX 4060 Ti, torch 2.5.1 CUDA 12.1).
- Nhóm Q Boltz-2 thật (348 lần chạy, xong 2026-11-27) giữ nguyên là phần đóng góp riêng; probe analytical của package không thay thế nó, nếu có dùng thì là baseline thứ hai và phải ghi rõ là hai cách sinh khác nhau.
- Mọi bảng Top-k báo phân tầng theo khoảng cách tới khe ATP, kèm tầng distal riêng.
- Baseline bắt buộc: probe-only không mạng neural, flexibility (GNM/B-factor), P2Rank.
- Bảy điểm ở mục C **không đưa vào manuscript**. Đó là ghi chú nội bộ để biết chỗ nào của package không dùng được, không phải phần bình luận về tài liệu của giáo sư.
- Thư hỏi giáo sư: **chưa gửi**. Hai câu hỏi (i) và (ii) vẫn mở, ghi ở phần "Còn mở" của `README.md`. Câu (ii) phải có câu trả lời trước khi khoá quy tắc distal ở giai đoạn B; đến lúc đó nếu chưa có thì chạy cả hai mask và báo cả hai.
