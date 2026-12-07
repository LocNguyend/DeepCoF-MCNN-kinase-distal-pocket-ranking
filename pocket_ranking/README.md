# pocket_ranking — hướng đi từ 2026-12-01: xếp hạng pocket thay vì xếp hạng residue

Folder này giữ **code mới và tài liệu mới** của hướng đi sau khuyến nghị của giáo sư Yu-Yen (2026-12-01). Đây là **bản revise của cùng một paper** (`../manuscript/manuscript.md`), không phải paper mới: không viết "so với nghiên cứu trước / bản trước của chúng tôi" ở bất kỳ đâu, kết quả cũ nào còn giữ thì vẫn là kết quả của chính bài này.

## Câu hỏi chính (thay cho câu hỏi residue-level cũ)

Cho biết trước vị trí pocket ATP của một kinase người được giữ ngoài quá trình phát triển model, phương pháp có tìm được thêm các distal pocket đáng nghiên cứu cho small-molecule binding, và đặt được ít nhất một pocket có bằng chứng cấu trúc vào **Top-3** ứng viên hay không.

- Đơn vị endpoint: **pocket 3D**, không phải residue. Đơn vị báo cáo: **per-kinase**, không phải pooled residue.
- **Primary**: Top-3 pocket hit rate. **Supporting**: Top-1, Top-5, Top-10, và số reference pocket khác nhau thu hồi được ở mỗi cutoff (độ phủ).
- ATP pocket là **mốc tham chiếu**, bị loại khỏi danh sách ứng viên, nhưng vẫn vẽ trong hình AURKA.
- Thước đo mức residue (AUPR, AUROC) vẫn giữ, nhưng là supporting.

## Hai deliverable mà giáo sư yêu cầu cho bản nháp tới

1. **Một bảng chính**: pocket hit rate của P2Rank, xếp hạng trực tiếp theo tần số tiếp xúc probe của Boltz-2, và ESM-2+Probe+MCNN (cộng DeepCoF-MCNN vì nó là model prespecified) — tất cả qua **cùng một quy tắc khớp pocket**.
2. **Một hình cấu trúc AURKA** thể hiện các pocket đã xếp hạng, ghi rõ pocket 2 xếp thứ mấy trong toàn bộ pocket dự đoán, tính cả ATP pocket.

Hoãn cho đến khi có hai thứ trên: retrain các model đã công bố, mở rộng phân tích mutant và decoy, test set mới.

## File trong folder

| File | Nội dung |
|---|---|
| `00_recommend_giao_su_2026-12-01.md` | Khuyến nghị của giáo sư, đối chiếu từng mục với manuscript và experiment hiện có; bảng đối chiếu theo section; quyết định của Lộc |
| `01_revision_plan.md` | Kế hoạch revise theo giai đoạn A→F, cái gì phải chốt trước khi chạy, cái gì bị hoãn, cái gì có thể phải bỏ |
| `02_rules_label_2026-12-01.md` | Quy tắc nhãn (R1–R10), viết trước khi chạy giai đoạn A; phụ lục A7–A9: chỗ hở ligand không nhãn, `unknown-C`, lọc chất lượng cấu trúc |
| `03_doc_package_giao_su_2026-12-01.md` | Đọc package experimental giáo sư gửi trên Drive: nó có gì, số nào không khớp, lấy phần nào, quyết định cuối |
| `06_rules_split_2026-12-01.md` | Quy tắc giai đoạn D: kiểm split ở mức kinase domain; phụ lục D ghi kết quả và chỗ quy tắc tự mâu thuẫn ở ngưỡng 0,30 |
| `07_rules_split_clean_2026-12-01.md` | Quy tắc và kết quả split sạch ở mức domain (S1–S4, phụ lục G–H) |
| `04_rules_pocket_2026-12-01.md` | Quy tắc pocket (P1–P6): gom reference pocket, ATP pocket, phân tầng khoảng cách, quy tắc khớp, endpoint; phụ lục A sửa P2/P3 sau phép thử AURKA |
| `tools/` | **Code mới** của hướng này |
| `results/` | **Kết quả mới** của hướng này |

Đường dẫn trong các file tính từ gốc `boltz_direction/`.

## Quy ước làm việc

- Code mới vào `pocket_ranking/tools/`, kết quả mới vào `pocket_ranking/results/`. Code cũ ở `../tools/` **dùng lại và chỉ đọc**, không sửa — nếu phải đổi hành vi thì viết script mới trong folder này và gọi lại phần cũ.
- Mọi quy tắc của endpoint mới (cách gom pocket, công thức điểm pocket, ngưỡng khớp, định nghĩa distal, cách loại residue `unknown`) phải **viết ra có ngày trước khi xem bất kỳ con số nào** — xem mục 0 của `01_revision_plan.md`. Bài hiện tại giữ được tính chất prespecified ở §2.8; endpoint mới không được làm mất nó.
- Nhãn ba trạng thái: positive / negative / **unknown**. Residue `unknown` bị loại khỏi mọi thước đo, không tính là âm. `unknown` có ba nguồn: A (có phân tử không drug-like ngồi đó), B (chưa bao giờ resolve), C (có phân tử drug-like ngoài khe ATP nhưng không có nhãn lớp Kincore — quy tắc R9, phụ lục A8 của `02_rules_label`).

## Quyết định đã chốt (2026-12-01)

- §1.4 **bỏ hai câu hỏi residue-level đầu**; chỉ giữ câu hỏi pocket làm câu hỏi chính và AURKA làm case study. §3.1–§3.2 chuyển xuống supplementary.
- Curate nhãn làm **hai bước**: filter drug-like đã có trước (để ra bảng chính sớm), đọc tay publication sau.
- "Update skill" = `../README.md` của project và file README này.
- **Package experimental của giáo sư trên Drive: lấy khung, tự chạy lại.** Lấy các quyết định thiết kế ở mục D của `03_doc_package_giao_su_2026-12-01.md` (mask ATP, nhãn ba trạng thái, taxonomy 5 lớp, cluster theo catalytic domain, endpoint Top-k per-kinase, baseline probe-only và flexibility, audit apo/holo, phân tầng theo khoảng cách tới khe ATP, AURKA dùng `5DNR:A` apo). **Không chép bất kỳ con số nào của package vào manuscript**: mọi số trong bài phải do pipeline của mình chạy ra. Nhóm Q là Boltz-2 thật, 348 lần chạy — package chưa chạy Boltz-2 lần nào, nên phần này giữ nguyên là đóng góp riêng.
- Mọi kết quả Top-k **phải báo phân tầng theo khoảng cách tới khe ATP**, không chỉ một con số gộp. Đây là bài học lớn nhất rút từ package.

- **Giữ DeepCoF-MCNN làm model prespecified** (chốt 2026-12-01). Hai tài liệu của giáo sư nói trái nhau (email giữ, README của package đòi redesign), nhưng giáo sư chỉ khuyến nghị còn nhóm tự chạy lại từ đầu, và DeepCoF-MCNN là model đã khai báo trước của chính bài này nên vẫn phải chấm điểm.
- **Bỏ chữ "allosteric" khỏi mọi tuyên bố của chính bài** (chốt 2026-12-01, đã sửa trong `manuscript_tagged.md` rồi sinh lại `manuscript.md`): tiêu đề bài và tiêu đề §4.1 giờ dùng *distal ligand-contacting* / *distal ligand-binding*, và §2.1 có thêm một câu nói rõ nhãn là nhãn **theo vị trí, không phải theo chức năng**, nên chữ *allosteric* chỉ còn dùng khi gọi tên lớp của Kincore hoặc khi có thí nghiệm đã chứng minh vai trò điều hoà. Bước 2 của giai đoạn A (đọc tay publication) vẫn là việc sau, và khi xong nó chỉ **thu hẹp** chứ không mở rộng cách gọi tên.

Còn mở: nguồn của test set mới.

Đã tự giải quyết, không cần chờ giáo sư nữa:

- **Mask `M_ATP_core` hay `M_ATP_strict`** — không áp dụng cho hướng này. Khe ATP ở đây lấy từ nucleotide **quan sát được trong chính cấu trúc của protein đó** (mục A2 của `04_rules_pocket`), không từ mặt nạ dựng sẵn, và phân tầng giữ y nguyên qua ba ngưỡng đồng thuận 25/50/75%. Nếu giáo sư vẫn muốn mặt nạ KLIFS thì báo thêm như một phép kiểm độ bền.
- **Split theo họ kinase** — tập curate có 44 protein trong **35 cụm**, chỉ 3 cụm có hơn một protein, cụm lớn nhất 8. Hold out cả một họ thì hoặc bỏ 8/44 hoặc bỏ 1/44, không thành split cân. Giáo sư viết "if the set allows"; tập này không cho phép theo nghĩa chặt, và đây là con số phải báo cho giáo sư trước khi chạy bảng chính.

## Trạng thái

**2026-12-01 — giai đoạn A bước 1 và giai đoạn B đã chạy xong.** Chưa chạm tới điểm của bất kỳ model nào.

Giai đoạn A (nhãn ba trạng thái, `tools/a1_curate_label.py`, quy tắc `02_rules_label`): **44 / 58 protein** vào tập curate, **984 positive · 221 unknown-A · 6.555 unknown-B · 214 unknown-C · 17.699 negative**, 27,2% residue bị loại khỏi thước đo (sau khi áp R10 — lọc chất lượng cấu trúc, độ phân giải ≤ 3,0 Å, 4.077/4.444 entry đạt; bảng chất lượng do `tools/a4_quality.py` dựng). R10 chỉ làm mất **một** residue dương (PRKAA2 vị trí 24) và **không** làm đổi tập curate: vẫn 44 protein, 35 cụm, 256 pocket, mẫu số endpoint 114 pocket / 43 kinase. Để hạ unknown-B từ 11.244 xuống 5.946 đã tải thêm 3.609 entry PDB của 44 accession vào `dataset_v2/structures_mut/` (xem phụ lục A của `02_rules_label`); `dataset_v2/structures/` và mọi số đã công bố không bị chạm. Chỗ hở của A5 (ligand đạt filter drug-like nhưng không có nhãn lớp Kincore) **đã đóng**: `tools/a3_newlig_site.py` tính tiếp xúc thật cho 332 bản sao, và R9 chuyển 214 residue từ `negative` sang `unknown-C` (phụ lục A7–A8 của `02_rules_label`). Tầng T0 — ligand ngồi trong khe ATP — cố ý để `negative`, vì nhãn của bài là nhãn theo vị trí. 214 residue này **không chạm** bất kỳ reference pocket nào trong 256 pocket của giai đoạn B, nên mẫu số endpoint 114 pocket / 43 kinase không đổi.

Giai đoạn B (reference pocket, `tools/b1_reference_pockets.py`, quy tắc `04_rules_pocket`): **119 reference distal pocket**, cả 44 protein đều có ATP pocket xác định và ≥1 reference pocket, 21 protein có ≥2. Phân tầng T0 3 · T1 58 · T2 23 · T3 33. **Mẫu số của endpoint chính: 114 pocket trên 43 kinase.** Pipeline tái dựng đúng hai con số đã công bố ở §2.8 cho AURKA (ATP pocket 56 residue, pocket đích 14 residue vùng 166–206) và đúng từng bản sao Allosteric của `c1`, 0 bản lệch.

Giai đoạn C (predicted pocket + bảng chính, `tools/c1_pocket_ranking.py`, quy tắc `05_rules_predicted_pocket`): đã chạy **trên server GPU**. Kết quả ở `results/c1_main_table_2026-12-01.md`; bảng pocket chi tiết để lại trên server (`pocket_ranking_out/c1_pockets_2026-12-01.tsv`). Mẫu số 43 kinase. **P2Rank Top-3 = 0,209 [0,081–0,314], Top-10 = 0,372**; ba phương pháp có điểm theo residue chỉ sinh 0,9–1,8 pocket ứng viên mỗi kinase nên Top-3 của chúng gần như bằng Top-1 (0,07–0,16), và ở tầng T3 (xa khe ATP) cả hai model MCNN đều 0,000. Phép kiểm ngưỡng liên kết 8 Å đạt: 93,3% reference pocket liên thông bên trong.

Thước đo mức residue trên nhãn mới (`tools/a5_residue_metrics.py`, `results/a5_metrics_2026-12-01.md`, chạy trên server vì file điểm out-of-fold chỉ có ở đó): mẫu số mới là 44 protein, 18.683 residue, 984 dương (5,27%). **AUROC của DeepCoF-MCNN tụt từ 0,7650 xuống 0,7010**, và tỉ số micro AUPR trên mức ngẫu nhiên tụt từ 2,42× xuống 1,97× — cả bảy model cùng chiều. Phần bị loại chủ yếu là vùng chưa resolve, tức **âm dễ**, nên một phần điểm đã công bố đến từ việc model nhận ra vùng vô định hình chứ không phải nhận ra site gắn ligand. Bảng đối chiếu trong file đó tái dựng đúng từng số của `e1_scores_typeIV58_2026-11-30_m4_seed2026.md`, kể cả dòng ngẫu nhiên.

Giai đoạn B và C **đã chạy lại kiểm, không đổi**: `b1` trên nhãn mới cho ra `b1_pockets_2026-12-01_res3.tsv` **giống bản cũ từng ô một** (256 pocket, 0 ô khác); `c1` chạy lại trên server với input mới (`c0_inputs_2026-12-01_res3.tsv`, hash khớp từng byte với bản local) cho ra bảng chính **không khác một con số nào** — cả `c1_main_table` lẫn `c1_summary` chỉ khác dòng tiêu đề, và trong 1.863 dòng của `c1_pockets` chỉ **một ô** đổi (Jaccard của một pocket P2Rank với `P04629_p2` từ 0,333 lên 0,375, vì `unknown-C` bị bỏ khỏi cả hai tập). Có đo thêm: nếu áp cả R10 cho bản sao của giai đoạn B thì 0/119 reference pocket biến mất, chỉ 2 pocket nhỏ lại (PRKAA2 `p2`, PRKAA1 `p2`). Xem phụ lục B của `04_rules_pocket`.

Giai đoạn D (kiểm split ở mức kinase domain, `tools/d1_domain_split_audit.py`, quy tắc `06_rules_split`): cluster theo domain ở **50% identity cho đúng 35 cụm**, trùng số cụm của split đang dùng — ủng hộ split hiện tại. Nhưng còn **2 cặp rò rỉ** trong tập curate: ABL1↔SRC (0,510) và KIT↔FGFR2 (0,528), nằm khác fold. Ngưỡng 0,30 mà quy tắc D2 chọn trước hoá ra vô nghĩa với kinase (44 protein gộp thành 2 cụm) — đã ghi nguyên văn chỗ sai đó thay vì sửa lén.

Phép kiểm rò rỉ (`tools/d2_leak_sensitivity.py`, `results/d2_leak_2026-12-01.md`): bỏ 4 kinase rò rỉ ra thì **mọi con số tốt lên**, và chính 4 kinase đó đạt 0,000 ở mọi cutoff. Nhóm có họ hàng ≥0,40 kém hơn nhóm sạch, nhưng **P2Rank — vốn không học từ nhãn của bài — cũng chênh y như vậy**, nên đó là chuyện nhóm kinase khó chứ không phải rò rỉ. Kết luận: rò rỉ phải ghi vào giới hạn nhưng không giải thích con số nào của bảng chính.

Split sạch ở mức domain (`tools/d3`–`d5`, quy tắc và kết quả ở `07_rules_split_clean`, phụ lục G–H): đã huấn luyện lại 6 arm trên GPU. 5/6 arm `gpuref-` (split cũ) tái dựng file công bố giống từng dòng. Trên split sạch, **Top-3 trung bình 3 seed của DeepCoF-MCNN giảm 0,085 → 0,039, ESM2+Probe+MCNN 0,101 → 0,062**; T3 của DeepCoF-MCNN thành 0,071 thay vì 0,000. Không quy được cho riêng rò rỉ vì hai split khác nhau nhiều (tập train trùng 0,48). Cả hai split phải vào bài.

Thử cách đo khác (`tools/d6`, `08_rules_measure_sensitivity`, **thăm dò sau khi đã thấy kết quả**, bảng chính không đổi): 3 cách gom × 3 cách chấm. Chỉ cách bóc dần quanh đỉnh (K3) tạo được danh sách 7–8 ứng viên; probe-only c1 có Top-3 cao hơn DeepCoF-MCNN ở 9/9 bảng (split công bố); mức tụt trên split sạch **không** nhất quán giữa các cách đo. Chi tiết ở phụ lục K.

Giai đoạn F **mới làm một phần** (2026-12-01): phân tích pocket đã vào manuscript (§2.9, §3.9, Table 15-17, `manuscript/supplementary.md`). Abstract, §1.4, §2.1-2.2, Table 1, Discussion và Conclusion chưa sửa. Các phép kiểm độ bền đã khai báo **đã chạy đủ** (`tools/d7`, phụ lục E–F của `05_rules_predicted_pocket`; Table 17, Table S10–S15). **Thứ tự giữa các phương pháp đổi theo ngưỡng Jaccard** (0,1: DeepCoF-MCNN trên probe-only c1; 0,5: probe-only c1 trên P2Rank). K3 giờ là Table 18. **Đã thêm tiếp**: hai bộ nhãn ở §2.1-2.2 và Table 1; §3.10 với Table 19-20 (AUPR/AUROC nhãn năm trạng thái); giới hạn mới ở §4.6. **Còn lại**: tiêu đề, Abstract, §1.4, chuyển §3.1-3.2 xuống supplementary, Discussion/Conclusion theo trọng tâm pocket, hình AURKA. Lưu ý: giải thích "AUROC tụt vì mất âm dễ" ở đoạn trên **chưa được kiểm**; bài ghi nó là khả năng chưa kiểm.

**2026-12-01, cập nhật mới nhất: bài đã chuyển trọng tâm sang xếp hạng pocket** (tiêu đề, Abstract, §1.4, Results 3.1 = pocket, so sánh residue 6 model xuống phần bổ sung, Discussion 4.1, Conclusion). **Số bảng và hình đã đổi**, bảng đối chiếu ở cuối `manuscript/review_notes.md`; mọi số bảng viết ở các đoạn phía trên là số cũ. Hình AURKA theo pocket đã vào bài (Figure 3, Table S21, `tools/c11`). Kiểm ADP đã xong và vào bài (`09_rules_adp_check`, Table S22): ADP chiếm khe ATP ở 124/132 lần chạy probe, nhưng chặn không sạch. Còn lại: ROC/PR cho Table 8-9, quyết định về §3.8, xác minh claim.

Việc kế tiếp: quyết định có chạy lại giai đoạn C với một cách gom pocket khác hay không (xem phần đọc bảng ở cuối `results/c1_main_table_2026-12-01.md`), rồi giai đoạn D, E, F.

**2026-12-02, cập nhật mới nhất: bài đã dùng số sau P6 và có thêm ba phép kiểm.** Phần "số cũ" nói ở các đoạn phía trên là trước P6. Mọi bảng pocket của bài (Table 4-7, S1-S15) dựng lại từ các file `_p6`; thêm Table S23 (6 Å, `tools/d10_link6.py`, `results/d10_counts_link6_2026-12-02.tsv`), S24 (density peaks, `results/e2_density_peaks_2026-12-01.md`) và S25 (unknown A/C, hai hướng: chỉ positive; positive cùng unknown; `tools/d9_unknown_ac.py`, `results/d9_main_tables_2026-12-02.md`). Cách gom chính vẫn là single-linkage 8 Å; density peaks chỉ là dòng độ bền. Chi tiết và danh sách câu đã sửa ở cuối `manuscript/review_notes.md`.

**2026-12-02 (sau đó), density peaks trên split theo domain.** Quy tắc viết trước ở `10_rules_density_peaks_domain_2026-12-02.md`; `tools/d11_density_domain.py` (self-test dựng lại 6 dòng density peaks của split theo trình tự và 6 dòng single linkage của split theo domain); đếm theo từng lần chạy ở `results/d11_counts_density_domain_2026-12-02.tsv`. Top-3 theo domain: 0,217 (ESM2+Probe+MCNN) và 0,163 (DeepCoF-MCNN), so với 0,062 và 0,039 của single linkage cùng split và 0,248 và 0,233 của density peaks trên split theo trình tự. Bài: Table S24 thêm 4 dòng, câu mới C577-C579, Abstract C530 và Conclusion C574 sửa. Hình ROC/PR của nhãn năm trạng thái (Table 9): `tools/curves_five_state_2026-12-02.py`, `results/curves_five_state_2026-12-02.json`, Figure 1 của bài.

**2026-12-02 (sau đó), tập test độc lập từ sáu protein dài (EGFR, ALK, IGF1R, GAK, BMP2K, CDC42BPB), cắt cửa sổ 560 residue.** Quy tắc viết trước: `11_rules_independent_test_long_2026-12-02.md`. Bước 1 (nhãn năm trạng thái và pocket tham chiếu, CPU) xong: `tools/long6_make.py` sinh `a1/a2/a3/b1_long6.py` (chỉ đổi tập protein), tự kiểm `tools/long6_check58.py` dựng lại từng byte các file của 58 protein; kết quả ở `results_long6/six/`. Mẫu số endpoint: 8 pocket trên 5 kinase; IGF1R bị loại theo P2. Chưa có đặc trưng Boltz-2 hay điểm model nào của tập này.

**2026-12-04, tập test độc lập: tải entry Kincore còn thiếu và dựng lại.** Anh Lộc cho phép tải. `tools/d12_fetch_kincore_six.py` tải 102 entry (14,0 MB, 0 lỗi) vào `dataset_v2/structures_mut/` và thêm dòng vào manifest; `tools/d12_a4_new.py` thêm chất lượng của chúng vào bản sao a4 trong `results_long6/six/`. Dựng lại nhãn và pocket (bản cũ ở `results_long6/six_before_d12/`); tự kiểm 58 protein vẫn khớp từng byte. Mẫu số endpoint nay là 9 pocket trên 6 kinase (IGF1R vào lại vì pocket ATP xác định được; CDC42BPB p2 đổi T3 → T2); unknown-B 1.326 → 1.264. Chi tiết ở mục 9a-2 của `11_rules_independent_test_long_2026-12-02.md`.

**2026-12-04, tập test độc lập sáu protein dài: đã chấm.** Boltz-2 apo và fragment cho sáu chuỗi cắt và `O14965_WT`; trainer `tools/e0_train_typeIV_h6.py` (sinh bởi `tools/long6_make_trainer.py`, thêm `--extra-all-folds`, điểm là trung bình năm model fold) chạy ba seed cho mỗi model; P2Rank 2.5.1 trên apo đã đánh số theo UniProt; chấm bằng `tools/long6_eval.py` (`tools/long6_mini_root.py` dựng thư mục gốc nhỏ, `tools/long6_features.py` dựng đặc trưng). Kết quả, đối chiếu P-a/P-b/P-c và control M4 ở mục 9b của `11_rules_independent_test_long_2026-12-02.md`; số liệu thô ở `results_long6/long6_eval/` (`long6_report.md`, `long6_counts.tsv`, `long6_controls_M4_2026-12-04.txt`). Tóm tắt: density peaks, Top-3 DeepCoF-MCNN 0,389 ± 0,192 và ESM2+Probe+MCNN 0,278 ± 0,096 trên 9 pocket của 6 kinase, P2Rank 0,000; T3 bằng 0 ở cả hai model; không có kết luận về thứ tự hai model. Arm ESM2+Probe+MCNN seed 2026 lệch tối đa 0,058 ở control M4, chưa rõ nguyên nhân.

**2026-12-05, độ nhạy của bảng pocket với cách đọc nhãn unknown (K1: A, C dương, B âm; K2: mọi unknown dương), chỉ bước 1 (điểm đã có, CPU).** Quy tắc ghi trước và đối chiếu: `14_rules_label_scenarios_2026-12-05.md`; script `tools/k12_label_scenarios.py`, `tools/k12_per_kinase.py`; kết quả `results_label_scenarios/` (`k12_report_2026-12-05.md`, `k12_per_kinase_2026-12-05.md`). Reference 114 → 197 trên cùng 43 kinase (49 reference mới thuộc riêng ACVR1); K1 = K2; Top-3 đổi ít (≤ 0,05), thứ tự phương pháp và kết luận về mô hình không đổi. Chưa huấn luyện lại (bước 2).

2026-12-05, bước 2 của `14_rules_label_scenarios_2026-12-05.md` (S10–S13): huấn luyện lại ESM2+Probe+MCNN và DeepCoF-MCNN (3 seed) trên nhãn K1/K2 (`tools/k12_train.py`, nhãn ở `s1_data/k12_labels_*`), chấm xếp hạng pocket (`results_label_scenarios/k12_trained_report_2026-12-05.md`, `k12_trained_per_kinase_2026-12-05.md`). K1-trained xấp xỉ S1 (trong ±0,05 Top-3), K2-trained sập (density peaks Top-3 của DeepCoF-MCNN 0,039 so với 0,302). T1–T4 đúng.

2026-12-06, bậc A của `15_plan_experimental_structure_2026-12-06.md`, thu hẹp còn AURKA theo yêu cầu của Lộc: gom pocket và P2Rank trên cấu trúc thực nghiệm 4J8N (apo thật của PDB) thay cho apo Boltz-2, điểm model giữ nguyên. Quy tắc và đối chiếu: `16_rules_experimental_structure_2026-12-06.md` (X1–X12); script `tools/x1_experimental_structure.py`; kết quả `results_experimental_structure/x1_aurka_report_2026-12-06.md`.

2026-12-06, `17_decision_density_peaks_main_2026-12-06.md`: Lộc quyết định nâng density peaks 8 Å thành cách gom chính (quyết định sau khi đã thấy kết quả; bài chưa được sửa).
- 2026-12-06: `18_rules_aurka_mutants_experimental_structure_2026-12-06.md` + `tools/x2_aurka_mutants_experimental.py` + `results_experimental_structure/x2_aurka_mutants_report_2026-12-06.md`: 16 dạng đột biến AURKA với G tính từ 4J8N (A: giữ pLDDT từng dạng, B: hằng; đối chứng C0 trùng điểm đã công bố 0,00e+00); 15/15 ô đạt cả A và B. Cải chính: 4J8N chain A là dạng T287D (xem 16, 18 Y3.5).
- 2026-12-06: `19_rules_meanshift_overlap_pockets_2026-12-06.md` + `tools/x3_meanshift_pockets.py` + `results_meanshift/x3_report_2026-12-06.md`: mean-shift 3D (σ 3–6 Å, gán cứng và gán mềm τ 0,3, residue có thể thuộc hai pocket) so với density peaks; tiêu chí Z6 viết trước không thoả (Top-3 không tốt hơn), density peaks vẫn là cách chính.
- 2026-12-06: `20_decision_only_single_label_2026-12-06.md`: chỉ dùng nhãn duy nhất; đã xoá 134 file điểm nhãn cũ ("pub") trong `experiments/pred` trên server, giữ 3 file `ext_*`.
- 2026-12-06: `21_rules_two_grouping_measures_2026-12-06.md` + `results_meanshift/x3_s1_report_2026-12-06.md`: density peaks và mean-shift (σ4 τ0,3) là hai thang gom pocket báo cáo song song, chỉ nhãn S1 và split seq (Lộc: hai cách chia chỉ so ở §3.1); Top-3 gần nhau, mean-shift cao hơn ở Top-10 cùng nhiều ứng viên hơn.
- 2026-12-07: `22_rules_meanshift_domain_2026-12-07.md` + `tools/x4_meanshift_domain.py` + `results_meanshift/x4_dom_counts_2026-12-07.tsv`: mean-shift (σ4 τ0,3) chạy thêm trên split domain (Lộc gỡ W1 của file 21); ở split domain cũng vậy, Top-3 hai thang bằng nhau, mean-shift cao hơn ở Top-10 cùng nhiều ứng viên hơn.
- 2026-12-07: `23_decision_meanshift_main_2026-12-07.md`: Lộc chọn mean-shift làm cách gom chính của kết quả xếp hạng pocket, density peaks xuống Supplementary Table S25 (quyết định hậu nghiệm; sáu kinase dài và AURKA vẫn density peaks).
- 2026-12-07: `24_rules_meanshift_long6_aurka_2026-12-07.md` + `tools/x5_meanshift_long6_aurka.py` + `results_meanshift/x5_*`: sáu kinase dài và AURKA (cấu trúc Boltz-2, 4J8N, ứng viên bản hoang dại) chạy lại bằng mean-shift cạnh density peaks và single linkage; với mean-shift ứng viên hạng 1 của DeepCoF-MCNN seed 2028 và của c0 khớp pocket thứ hai của AURKA.
- 2026-12-07: `25_decision_one_grouping_2026-12-07.md`: bản thảo chỉ báo cáo mean-shift; single linkage, density peaks, peeling và các bảng phụ của chúng bỏ khỏi bản thảo (file kết quả giữ nguyên).
