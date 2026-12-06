# 21. Khuyến nghị của giáo sư (Yu-Yen) — bản đối chiếu với manuscript và experiment

Nguồn: email/tin nhắn của Yu-Yen gửi Lộc, nhận ngày 2026-12-01, gồm hai phần: thư dài về bản nháp hiện tại, và hai tin bổ sung chốt lại câu hỏi trung tâm. File này chỉ để **đối chiếu** — không phải kế hoạch thi hành. Kế hoạch nằm ở mục E, các điểm cần Lộc quyết nằm ở mục F.

Quy ước: đây là **bản revise của cùng một paper**, không phải paper mới. Mọi chỗ sửa không được viết theo kiểu "so với nghiên cứu trước / paper trước của chúng tôi"; phần kết quả cũ nào còn giữ thì giữ nguyên tư cách kết quả của chính bài này (supporting results), phần nào bỏ thì bỏ hẳn chứ không để lại dưới dạng đối chiếu lịch sử.

---

## A. Câu hỏi trung tâm mới

Giáo sư viết câu hỏi ba lần, mỗi lần một chút khác. Ghi cả ba để không mất ý, và chốt bản cuối.

1. Bản trong thư: *"For a human kinase that was held out from model development, can we rank a known distal ligand-binding pocket among the first three candidates an experimental team would investigate?"*
2. Bản tin nhắn 1: *"For an unseen human kinase (after masking the known ATP-binding region), if an experimental lab can only test up to three candidate pockets, can our method rank a structure-supported distal ligand-binding pocket into the Top-1 to Top-10?"*
3. Bản tin nhắn 2 (**bản chốt**): *"Given the location of the ATP-binding pocket in a human kinase held out from model development, can our method identify additional distal pockets worth investigating for small-molecule binding and place at least one structurally supported pocket among the top three candidates?"*

Khác biệt quan trọng giữa (1) và (3): bản chốt **cho biết trước vị trí ATP pocket** và coi nó là mốc tham chiếu (mask / loại khỏi danh sách ứng viên), chứ không bắt phương pháp tự tìm ra ATP pocket. Mục đích thực tế mà giáo sư nêu: đưa cho nhóm thực nghiệm một **danh sách ngắn pocket bổ sung đáng test**.

Hệ quả cho bài: đơn vị của endpoint đổi từ **residue** sang **pocket 3D**, và đơn vị báo cáo đổi từ **pooled residue** sang **per-kinase**.

---

## B. Chín yêu cầu, đối chiếu từng cái

### B1. Đổi khung toàn bài sang câu hỏi pocket-ranking

- **Yêu cầu**: toàn bài quay quanh câu hỏi ở mục A3.
- **Hiện trạng**: `manuscript.md` §1.4 "Aims and study design" đang nêu **ba câu hỏi** đều ở mức residue (ESM-2 rank residue tốt đến đâu; thêm Boltz-2 feature thì đổi gì; AURKA pocket 2 có điểm cao không). Tiêu đề bài hiện tại: *"ranking allosteric ligand-contacting residues ..."* — chính tiêu đề cũng ở mức residue.
- **Thiếu**: một câu hỏi chính duy nhất ở mức pocket; tiêu đề mới; Abstract viết lại quanh Top-3 hit rate.
- **Phải quyết**: ba câu hỏi cũ thành cái gì — hạ xuống thành câu hỏi phụ trong §1.4, hay bỏ hẳn hai câu đầu. → F1.

### B2. Gom residue score thành pocket 3D có xếp hạng

- **Yêu cầu**: gom điểm residue thành các pocket ba chiều riêng biệt, rồi đánh giá rank của chúng.
- **Hiện trạng**: **chưa có**. §2.8 ghi thẳng: *"The residues are not merged into sites ... so this evaluation does not report which site the model ranks first."* Đây đúng là lỗ hổng giáo sư chỉ ra.
- **Tài sản đã có**: `tools/b10_pocket_by_mutant.py` gom ligand copy thành pocket bằng single-linkage trên Jaccard của residue (đã chạy cho 5 UniProt: O14965, P00519, P00533, P29597, Q02750) — nhưng đó là gom **từ ligand thực nghiệm**, dùng cho pocket tham chiếu, không phải từ score dự đoán. Cấu trúc apo do Boltz-2 dự đoán cho cả 58 protein đã có (group G, dùng cho P2Rank ở §2.7) → có toạ độ để clustering không gian.
- **Thiếu**: thuật toán gom **predicted pocket** từ score (clustering theo khoảng cách không gian trên cấu trúc apo, không theo số thứ tự residue — §2.8 đã nêu lý do: pocket 2 của AURKA có khoảng hở 16 residue trên chuỗi); quy tắc tính **điểm của một pocket** từ điểm các residue trong nó (mean, max, hay top-n mean — phải chốt trước khi xem kết quả); quy tắc **khớp** predicted pocket với reference pocket (ví dụ Jaccard residue ≥ ngưỡng, hoặc khoảng cách tâm ≤ ngưỡng).

### B3. Quy tắc "distal" và mốc ATP pocket

- **Yêu cầu**: lấy ATP pocket đã biết làm mốc, định nghĩa một quy tắc nhất quán để xác định ứng viên distal.
- **Hiện trạng**: có tiền lệ nhưng rời rạc. Kincore định nghĩa Allosteric bằng hình học (>6.5 Å từ hinge và từ Glu+4 của C-helix) — §1.1. `tools/b7_atp_overlap.py` đã đo residue của ligand Type3/Allosteric có nằm trong 4.0 Å của ligand ATP-site hay không. §2.8 định nghĩa ATP pocket của AURKA = pocket giữ nhiều bản sao nucleotide nhất.
- **Thiếu**: một quy tắc **áp cho cả 58 protein**: ATP pocket lấy ở đâu (từ nucleotide trong structure thực nghiệm như AURKA, hay từ hinge/Glu+4 theo Kincore khi protein không có structure nào chứa nucleotide), và distal = cách ATP pocket bao nhiêu (ngưỡng Å, hay "không chia residue nào", hay Jaccard = 0).

### B4. Endpoint mới

- **Yêu cầu**: **primary = per-kinase Top-3 pocket hit rate**; supporting = Top-1, Top-5, Top-10; thêm, với kinase có nhiều distal pocket đã ghi nhận, **số pocket tham chiếu khác nhau thu hồi được ở mỗi cutoff** (độ phủ). Metric mức residue tụt xuống thành supporting.
- **Hiện trạng**: §2.6 khai báo 5 thước đo đều ở mức residue (macro AUPR theo protein, macro AUPR theo cluster, micro AUPR, micro AUPR bỏ fold 0, AUROC) và 4 so sánh C1–C4. §3.1–§3.3, Figure 4, Figure 5, `experiments/results/e1_scores_typeIV58_*.md` đều là residue-level.
- **Thiếu**: toàn bộ lớp đo pocket-level + bảng chính mới.
- **Giữ**: §2.6 và §3.1–§3.2 giữ được nhưng phải đổi vị trí thành supporting, và câu "Four comparisons ... are declared in the Methods and reported first" phải sửa vì thứ tự báo cáo đổi.

### B5. Baseline probe trực tiếp là bắt buộc

- **Yêu cầu**: ba phương pháp — P2Rank, **xếp hạng trực tiếp theo tần số tiếp xúc probe của Boltz-2**, và ESM-2+Probe+MCNN — dùng **cùng một quy tắc khớp pocket**. Mục đích: xem ESM-2 + MCNN có giúp gì trong cùng budget 3 ứng viên.
- **Hiện trạng**: group Q (probe contact frequency) hiện chỉ là **feature đầu vào** (§2.4), chưa bao giờ được dùng trực tiếp làm score. P2Rank có `tools/ext_p2rank_to_pred.py` nhưng chỉ lấy cột probability theo residue — **xếp hạng pocket gốc của P2Rank bị bỏ đi**, trong khi P2Rank vốn xuất pocket có rank sẵn (có thể lấy lại).
- **Thiếu**: script xếp hạng pocket trực tiếp từ Q; đường dẫn lấy pocket rank gốc của P2Rank; chọn model học máy nào vào bảng chính (giáo sư nói ESM-2+Probe+MCNN, tức **không phải** DeepCoF-MCNN đầy đủ — xem B7).

### B6. Curate lại nhãn tham chiếu

- **Yêu cầu**: lớp Allosteric của Kincore là định nghĩa hình học, không phải chức năng; dataset hiện còn tiếp xúc với phân tử không qua filter drug-like. Phải curate ở **mức ligand và mức structure**, tách "distal ligand binding" khỏi "allosteric regulation đã chứng minh thực nghiệm", và vùng chưa resolve / chưa từng test thì đánh **unknown** (không tính là âm).
- **Hiện trạng**: §2.1 ghi rõ *"No ligand is excluded, so ions and crystallisation additives are kept"*; Table 1: 445 entry / 862 ligand row / 58 protein / 1,295 positive, trong đó drug-like chỉ 403 entry / 659 row / **44** protein / 985 positive — **14 protein có positive hoàn toàn từ ion, additive hoặc phân tử ngoài khoảng 10–50 heavy atom**. §3.8 + `tools/m7_score_druglike.py` đã có phần đo trên nhãn drug-like, nhưng là **phân tích phụ**, không phải nhãn chính.
- **Thiếu**: nhãn chính đổi sang bản đã curate; **nhãn ba trạng thái** (positive / negative / unknown) — hiện tại code toàn bộ là nhị phân, nên mọi thước đo phải biết loại residue unknown ra; tách cột "có bằng chứng điều hoà allosteric thực nghiệm" (cần đọc publication của entry, giống việc đã làm cho pocket 2 của AURKA ở §1.3: 36 entry → 6 publication, 4 trong đó về TPX2).
- **Phải quyết**: curate đến mức nào — chỉ dùng filter drug-like đã có (nhanh, mất 14 protein), hay đọc tay publication của từng ligand (chậm, đúng ý giáo sư hơn). → F2.

### B7. Diễn giải lại phần so sánh model

- **Yêu cầu**: nói thẳng rằng sequence-only model gần khớp tham số có AUROC **0.7622** so với **0.7631** của DeepCoF-MCNN, tức ngang nhau; shuffle control cho thấy probe contact là yếu tố đóng góp rõ nhất; so sánh hiện tại **chưa loại được** khả năng dung lượng model và receptive field giải thích một phần khoảng cách. Giữ DeepCoF-MCNN là model prespecified cho phân tích hiện tại; dùng **test set mới** để xem model đơn giản chỉ dùng probe feature có xếp hạng pocket tốt hơn không.
- **Hiện trạng**: Abstract đã nói khá thật (*"An ESM2+MCNN of the same size with no Boltz-2 input reached 0.0971 ± 0.0100 ... and the same AUROC as the main model, so part of the difference between the models is the number of parameters"* và *"The model with the probe group alone was above the main model in all five measures"*). Số liệu nằm ở `experiments/results/m4_controls_summary_2026-11-30.md`, `aurka_m5_null_2026-11-30.txt`. §4.2 là nơi diễn giải.
- **Thiếu**: hai con số AUROC 0.7622 / 0.7631 **đặt cạnh nhau ngay trong Abstract và §4.2** (hiện Abstract chỉ nói "the same AUROC" chứ không đưa số); một câu nói rõ capacity + receptive field vẫn là cách giải thích chưa loại trừ; và **test set mới** để so DeepCoF-MCNN với ESM2+Probe+MCNN ở mức pocket.
- **Phải quyết**: test set mới lấy từ đâu — 10 protein dài (1,161–1,711 residue) đã bị loại vì GPU 16 GB (§2.1), hay kinase không thuộc người, hay entry mới theo mốc thời gian. → F3.

### B8. Mô tả lại subset 19 protein

- **Yêu cầu**: nói rõ nó được lọc bằng **các danh sách LBS-pLM có sẵn**, và ghi thẳng rằng **chồng lấp với tập huấn luyện P2Rank vẫn chưa kiểm chứng**.
- **Hiện trạng**: §2.7 đã gần đúng — đã ghi "22 of the 58 proteins are in the training or validation list of the filtered LIGYSIS data set and 39 are in the training list of the unfiltered one", "only the accession is compared, so a relative of a listed protein is not removed", và "P2Rank was trained by its authors on other data, its overlap with the 58 proteins was not analysed". Kết quả: `ext_lbsplm_clean_subset_2026-11-29.md`, Figure 5.
- **Thiếu**: đổi cách **gọi tên** subset trong Results/Abstract/caption Figure 5 (hiện gọi là subset "sạch" / "to remove this overlap") thành "lọc theo danh sách LBS-pLM có sẵn", và nhắc lại câu P2Rank chưa kiểm chứng **ngay tại chỗ báo kết quả**, không chỉ ở Methods.

### B9. Ca AURKA — đổi hình và siết diễn giải

- **Yêu cầu**: (a) hình mới cho thấy **pocket 2 xếp thứ mấy trong toàn bộ pocket được dự đoán, tính cả ATP pocket**; (b) các lần đặt ligand bằng Boltz-2 phải gọi là **kiểm tra tính toán hậu kiểm**, vì Boltz-2 cũng cấp probe feature cho model; (c) **xác nhận ADP có thực sự chiếm chỗ** trước khi quy kết gì cho việc chặn ATP site; (d) **giữ** kết quả ibuprofen.
- **Hiện trạng**: (a) **chưa có** — §3.5 chỉ báo "10 điểm cao nhất giữ 5, 4, 2 residue của pocket 2"; (b) §2.8 **đã** ghi *"it is a test of geometric plausibility and not independent evidence, because Boltz-2 is also the source of groups S, G and Q"* → chỉ cần đồng bộ cách gọi sang Results + Abstract + §4.5; (c) **chưa làm** — §3.7 nói "all 5 when ADP was added" nhưng chưa kiểm ADP được đặt đúng vào ATP pocket; (d) ibuprofen đã có trong Abstract và §3.7, giữ nguyên.
- **Tài sản đã có**: `tools/c8_aurka_ligands.py`, `tools/cofold_ligands.py`, `experiments/results/aurka_cofold_report_2026-11-28.txt` (14 input, 2 điều kiện, 3 sample) — đã có sẵn file dự đoán nên kiểm ADP occupancy chỉ là tính lại contact của ADP, **không cần chạy lại Boltz-2**.

---

## C. Ưu tiên mà giáo sư đặt ra

Bản nháp tới chỉ cần **hai thứ**: một **bảng chính** so sánh pocket hit rate, và một **hình cấu trúc AURKA** thể hiện các pocket đã xếp hạng. Giáo sư nói rõ **hoãn** việc retrain các model đã công bố và **hoãn** mở rộng phân tích mutant/decoy cho đến khi có hai kết quả đó.

Đối chiếu: §3.6 (16 mutant form, Jaccard) và phần decoy trong §3.7 **không bị bỏ**, chỉ là không mở rộng thêm.

---

## D. Bảng đối chiếu nhanh theo section

| Section hiện tại | Xử lý |
|---|---|
| Tiêu đề bài | Viết lại ở mức pocket (B1) |
| Abstract | Viết lại quanh Top-3 hit rate; thêm 0.7622 / 0.7631 (B1, B7) |
| §1.1–§1.3 | Giữ gần như nguyên |
| §1.4 Aims | Thay bằng một câu hỏi chính; ba câu cũ → quyết ở F1 |
| §2.1 Data sources | Thêm bước curate ligand/structure + trạng thái unknown (B6) |
| §2.2 Dataset + split | Thêm similarity ở mức kinase domain; hold out theo họ kinase nếu đủ lớn |
| §2.6 Metrics | Thêm lớp pocket-level làm primary; residue-level thành supporting (B4) |
| §2.7 Published models | Đổi cách gọi subset 19 protein; thêm pocket rank gốc của P2Rank (B5, B8) |
| §2.8 Pockets AURKA | Mở rộng từ "AURKA only" thành quy tắc pocket cho cả 58; bỏ câu "does not report which site the model ranks first" (B2, B3) |
| §3.1–§3.2 | Giữ, chuyển xuống supporting |
| §3.3 Published models | Giữ, sửa cách gọi subset |
| §3.5 Scores pocket 2 | Thay bằng rank của pocket 2 trong toàn bộ pocket dự đoán (B9a) |
| §3.6 Mutant | Giữ, không mở rộng |
| §3.7 Co-folding | Giữ + thêm kiểm ADP occupancy + đổi cách gọi thành hậu kiểm (B9b,c,d) |
| §3.8 Drug-like | Có thể bị hấp thụ vào nhãn chính sau khi curate (B6) → quyết ở F2 |
| §4.2 | Viết lại phần capacity / receptive field (B7) |
| §4.6 Limitations | Thêm: nhãn unknown, chưa kiểm chồng lấp P2Rank, test set mới |
| Figure 1–3 | Giữ |
| Figure 4–5 | Giữ, caption sửa |
| **Bảng chính mới** | Pocket hit rate: Top-1/3/5/10 × 3 phương pháp (B4, B5) |
| **Hình mới** | AURKA, pocket đã xếp hạng (B9a) |

---

## E. Thứ tự thi hành đề xuất

1. **Curate nhãn tham chiếu** (B6) — mọi thứ phía sau phụ thuộc vào nó. Ra: bảng ligand/structure với trạng thái positive / negative / unknown + cột "distal ligand binding" vs "allosteric regulation đã chứng minh".
2. **Quy tắc ATP pocket + distal** (B3) cho cả 58 protein. Ra: với mỗi protein, toạ độ ATP pocket và tập reference distal pocket.
3. **Gom pocket tham chiếu** (B2, phần reference) — mở `b10` từ 5 protein lên toàn bộ tập đã curate.
4. **Gom predicted pocket + quy tắc khớp** (B2, phần predicted) — clustering không gian trên cấu trúc apo Boltz-2, chốt công thức điểm pocket và ngưỡng khớp **trước** khi xem kết quả.
5. **Chạy ba phương pháp qua cùng quy tắc** (B5) → **bảng chính**.
6. **Hình AURKA pocket đã xếp hạng** (B9a) + **kiểm ADP occupancy** (B9c) — không cần chạy lại Boltz-2.
7. **Split ở mức kinase domain / theo họ** — chỉ làm được sau khi biết tập curate còn bao nhiêu protein.
8. **Viết lại manuscript**: Abstract, §1.4, §2.6, §2.8, §3.5, §4.2, §4.6 + hai deliverable mới.
9. **Hoãn**: retrain model đã công bố, mở rộng mutant/decoy, test set mới (B7) — test set mới chỉ cần khi muốn trả lời câu "probe-only có tốt hơn không", giáo sư đặt sau hai deliverable chính.

---

## F. Quyết định của Lộc (2026-12-01)

- **F1. Chốt: bỏ hai câu hỏi đầu ở §1.4.** Chỉ giữ câu hỏi pocket mới làm câu hỏi chính và câu AURKA làm case study. §3.1–§3.2 (so sánh 6 model, cấu hình khối MCNN) chuyển xuống supplementary.
- **F2. Chốt: làm hai bước.** Bước 1 dùng filter drug-like đã có để ra bảng chính sớm; bước 2 đọc tay publication để tách "distal ligand binding" khỏi "allosteric regulation đã chứng minh". Bảng chính phải ghi rõ nó đang ở mức curate nào.
- **F5. Chốt: "update skill" = `README.md` của project**, cộng với `pocket_ranking/README.md` của folder hướng mới.

Còn mở:

- **F3.** Test set mới ở B7 lấy từ đâu: 10 protein dài đã loại vì GPU, kinase không thuộc người, hay entry mới theo mốc thời gian? (Giáo sư đặt việc này **sau** hai deliverable chính, nên chưa cần quyết ngay.)
- **F4.** Nếu sau curate số protein còn quá ít để hold out theo họ kinase thì giữ split theo sequence cluster như cũ, hay đổi khác? (Chỉ trả lời được sau giai đoạn A.)
