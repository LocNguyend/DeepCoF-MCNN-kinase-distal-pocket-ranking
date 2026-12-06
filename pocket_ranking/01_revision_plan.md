# Kế hoạch revise vòng Q3 — chuyển endpoint sang pocket ranking

Bản nháp làm việc, chưa phải văn bản gửi đi. Người chịu trách nhiệm: Lộc. Model dùng cho lượt đọc này: Claude Opus 5 (`claude-opus-5`). Intake: `manuscript/review_q3/intake.json`, validator trả `READY_FOR_LOCAL_REVIEW` (REVIEW-SELF-Q3-001), xử lý local-only, không gửi nội dung manuscript ra ngoài.

Đối chiếu chi tiết từng yêu cầu của giáo sư: `pocket_ranking/00_recommend_giao_su_2026-12-01.md`. File này chỉ nói **làm theo thứ tự nào, ra cái gì, và cái gì phải chốt trước khi xem kết quả**. Đường dẫn trong file tính từ gốc `boltz_direction/`.

Đây là revise của cùng một bài. Không viết "so với nghiên cứu trước / bản trước của chúng tôi" ở bất kỳ đâu; kết quả cũ còn giữ thì vẫn là kết quả của chính bài này.

---

## 0. Điều phải chốt TRƯỚC khi chạy bất cứ thứ gì

Bài hiện tại có một điểm mạnh mà reviewer nào cũng sẽ nhìn: mọi quy tắc cho AURKA đều được khai báo trước khi xem điểm (§2.8 nói rõ điều đó ba lần). Endpoint mới phải giữ đúng tính chất đó, nếu không thì toàn bộ bảng chính mất giá trị. Phải viết vào script và vào Methods **trước** khi đọc bất kỳ con số nào:

1. Quy tắc gom predicted pocket: dùng khoảng cách không gian trên cấu trúc apo Boltz-2, ngưỡng liên kết bao nhiêu Å, kích thước pocket nhỏ nhất bao nhiêu residue.
2. Công thức điểm của một pocket từ điểm residue: chọn **một** (ví dụ mean của n residue cao nhất trong pocket), không thử nhiều rồi chọn cái đẹp.
3. Quy tắc khớp predicted pocket với reference pocket: Jaccard residue ≥ ngưỡng, hoặc khoảng cách tâm ≤ ngưỡng — chọn một, và áp y nguyên cho cả ba phương pháp.
4. Quy tắc "distal": ATP pocket lấy ở đâu, và ứng viên cách ATP pocket thế nào thì tính là distal; ATP pocket bị loại khỏi danh sách ứng viên, nhưng vẫn xuất hiện trong hình AURKA theo yêu cầu của giáo sư.
5. Endpoint: Top-3 hit rate per-kinase là chính; Top-1/5/10 phụ; độ phủ (số reference pocket khác nhau thu hồi được) báo ở mỗi cutoff.
6. Residue trạng thái **unknown** bị loại khỏi mọi thước đo, không tính là âm.

Ghi sáu mục này thành một file khai báo có ngày, trước khi chạy. Đó là thứ phân biệt "endpoint mới" với "endpoint chọn sau khi thấy kết quả".

---

## 1. Giai đoạn A — nhãn tham chiếu (chặn mọi thứ phía sau)

**Việc**: curate ở mức ligand và mức structure; tách distal ligand binding khỏi allosteric regulation đã chứng minh thực nghiệm; đánh unknown cho vùng chưa resolve hoặc chưa từng test.
**Chốt 2026-12-01 — làm hai bước**: bước 1 dùng filter drug-like đã có (`m7`, `b3`) để ra bảng chính sớm; bước 2 đọc tay publication của từng ligand để tách "distal binding" khỏi "allosteric regulation đã chứng minh". Bảng chính và Methods phải ghi rõ đang ở mức curate nào, và bước 2 làm thay đổi gì khi xong.
**Chỗ trong bài**: §2.1, §2.2, Table 1.
**Dùng lại**: `tools/b3_chem.py`, `tools/b3_filter_recount.py`, `tools/m7_score_druglike.py` (filter drug-like đã có và đã chạy), `tools/b7_atp_overlap.py` (đo chồng lấp với ATP site).
**Phải thêm**: cột trạng thái ba mức trong `c1_protein_labels_typeIV58.tsv` (hoặc file mới song song), và cột bằng chứng điều hoà.
**Ra**: Table 1 mới (entry / ligand row / protein / positive / unknown), và con số protein còn lại — quyết định được giai đoạn D có làm nổi hold-out theo họ kinase hay không.
**Rủi ro**: nếu curate nghiêm, 58 protein tụt xuống quanh 44 (theo Table 1 hiện tại) hoặc thấp hơn; với per-kinase endpoint thì mẫu số chính là số kinase, nên mất protein là mất trực tiếp độ tin cậy của bảng chính. ~~Phải báo con số này cho giáo sư trước khi đi tiếp.~~ — **đã chốt 2026-12-01: không báo.** Giáo sư chỉ khuyến nghị và gửi package; nhóm tự chạy lại toàn bộ từ đầu bằng pipeline của mình, nên con số 44 protein là kết quả nội bộ, không phải thứ phải xin ý kiến trước khi đi tiếp.

## 2. Giai đoạn B — pocket tham chiếu và quy tắc distal

**Việc**: với mỗi protein, xác định ATP pocket và tập reference distal pocket.
**Dùng lại**: `tools/b10_pocket_by_mutant.py` (đã gom ligand copy thành pocket cho 5 UniProt bằng single-linkage Jaccard ≥ 0.5 — mở rộng sang toàn tập), quy tắc "ATP pocket = pocket giữ nhiều nucleotide nhất" ở §2.8 (đã viết, chỉ cần tổng quát hoá), `tools/b7_atp_overlap.py` cho trường hợp protein không có structure nào chứa nucleotide.
**Ra**: một bảng `protein → pocket_id → residue set → loại (ATP / distal reference / unknown)`.
**Lưu ý**: kiểm độ ổn định của ngưỡng Jaccard như §2.8 đã làm cho AURKA (so 0.3 với 0.5) — làm cho toàn tập, báo cùng kết quả, không chọn ngưỡng theo kết quả.

## 3. Giai đoạn C — predicted pocket và bảng chính

**Việc**: gom điểm residue thành predicted pocket, xếp hạng, khớp với reference, tính hit rate.
**Ba phương pháp vào bảng chính**: (1) P2Rank — lấy lại **pocket rank gốc** của nó thay vì chỉ cột probability theo residue như `tools/ext_p2rank_to_pred.py` đang làm; (2) **xếp hạng trực tiếp theo tần số tiếp xúc probe của Boltz-2** (group Q, hiện chỉ dùng làm feature ở §2.4 — đây là baseline giáo sư nói là bắt buộc); (3) ESM-2 + Probe + MCNN.
**Dùng lại**: cấu trúc apo Boltz-2 của cả 58 protein (group G) đã có sẵn, nên không cần chạy lại Boltz-2 cho phần này; điểm out-of-fold của các model đã có trong `experiments/results/e1_scores_typeIV58_*.md`.
**Ra**: **bảng chính** — hàng là phương pháp, cột là Top-1 / Top-3 / Top-5 / Top-10 hit rate + độ phủ pocket, mẫu số là số kinase.
**Ghi chú về DeepCoF-MCNN**: giáo sư yêu cầu giữ nó là model prespecified của phân tích hiện tại, nên nó vẫn phải có trong bảng; nhưng câu hỏi "probe-only có tốt hơn không" thì ông muốn trả lời trên **test set mới**, không phải trên tập này. Tức bảng chính báo cả bốn dòng (ba phương pháp của giáo sư + DeepCoF-MCNN) và **không** tuyên bố thắng thua giữa hai model của ta.

## 4. Giai đoạn D — split

**Việc**: kiểm tương đồng ở mức **kinase domain** (hiện §2.2 cluster theo chuỗi đầy đủ); nếu tập sau curate đủ lớn thì hold out cả họ kinase.
**Dùng lại**: `tools/b5_clusters.py`, `tools/c3_remove_similar.py`, `tools/c4_split_*.py`; đã có `e1_scores_typeIV58_2026-11-28_family_seed*.md` — tức **đã từng có split theo family**, cần xem lại file này trước khi làm mới.
**Phụ thuộc**: số protein ra từ giai đoạn A.

## 5. Giai đoạn E — AURKA

**Việc**: (a) hình mới: pocket 2 xếp thứ mấy trong **toàn bộ** predicted pocket, có cả ATP pocket; (b) kiểm **ADP occupancy** trong các lần co-fold; (c) đổi cách gọi các lần đặt ligand thành kiểm tra tính toán hậu kiểm ở **Results, Abstract và §4.5** (§2.8 đã nói đúng rồi, chỉ chưa đồng bộ); (d) giữ ibuprofen.
**Dùng lại**: `experiments/results/aurka_cofold_report_2026-11-28.txt`, `tools/c8_aurka_ligands.py`, `tools/cofold_ligands.py` — file dự đoán đã có nên (b) chỉ là tính lại contact của ADP, **không chạy lại Boltz-2**.
**Ra**: **hình chính thứ hai** — cấu trúc AURKA với các pocket đã xếp hạng, ghi rõ rank của pocket 2.
**Thay thế**: §3.5 hiện báo "10 điểm cao nhất giữ 5, 4, 2 residue của pocket 2" → đổi sang rank. Phần precision/recall theo k (Eq. 10, 11) hạ xuống supporting, không bỏ.

## 6. Giai đoạn F — viết lại

Theo bảng đối chiếu mục D của `21_recommend_giao_su_2026-12-01.md`. Hai điểm dễ bị bỏ sót:

- Abstract phải có **0.7622 so với 0.7631** bằng số (hiện chỉ viết "the same AUROC"), kèm một câu rằng dung lượng model và receptive field vẫn là cách giải thích chưa loại trừ.
- Subset 19 protein phải được gọi là "lọc theo các danh sách LBS-pLM có sẵn", và câu "chồng lấp với tập huấn luyện P2Rank chưa kiểm chứng" phải xuất hiện **ngay chỗ báo kết quả** (§3.3, caption Figure 5), không chỉ ở §2.7.

**Claims matrix**: `manuscript/claims.csv` có 362 claim (165 Methods, 96 Results, 50 Introduction, 32 Discussion, 13 Abstract, 6 Conclusion), tất cả đang `unverified`, và claim_text được lưu dạng hash nên không thể lọc theo nội dung. Hệ quả: khi đổi endpoint thì phần Methods và Results của matrix phải dựng lại chứ không sửa lẻ — đừng cố vá từng dòng.

---

## 7. Cái gì bị hoãn (theo đúng lời giáo sư)

- Retrain các model đã công bố (LBS-pLM, P2Rank).
- Mở rộng phân tích mutant (§3.6) và decoy (§3.7) — **giữ nguyên**, không mở rộng.
- Test set mới cho câu hỏi "probe-only có tốt hơn không" — làm sau hai deliverable chính.

## 8. Cái gì có thể phải bỏ hẳn — cần Lộc đồng ý trước

Không tự bỏ gì. Bốn chỗ là ứng viên:

1. ~~Hai trong ba câu hỏi ở §1.4~~ — **đã chốt 2026-12-01: bỏ**. §1.4 chỉ còn câu hỏi pocket làm câu hỏi chính và câu AURKA làm case study; §3.1–§3.2 chuyển xuống supplementary (không xoá số liệu, không viết theo kiểu đối chiếu với bản trước).
2. §3.8 (so sánh trên phần drug-like của nhãn) — nếu nhãn chính sau curate đã là drug-like thì mục này trùng và nên gộp vào §2.1/§3.1 chứ không đứng riêng.
3. Bốn so sánh khai báo C1–C4 ở §2.6 — endpoint chính đổi thì bộ so sánh khai báo cũng phải khai báo lại; C1–C4 giữ được nhưng không còn là "reported first".
4. 14 protein có positive hoàn toàn từ ion / additive — curate xong là mất; nếu mất thì Table 1, mọi macro score và số cluster đều đổi theo.

## 9. Giới hạn của lượt đọc này

Mới đọc Abstract, §1.1–§1.4, §2.1, §2.2, §2.6–§2.9 và phần đầu Table 1 của `manuscript.md`, cộng với tiêu đề các section còn lại; §3 và §4 chưa đọc toàn văn, chỉ đối chiếu qua tiêu đề và Abstract. Chưa đọc `review_notes.md` (81 KB) và `manuscript/review_q2/review_report.md` (27 KB) — hai file đó có thể đã ghi sẵn một phần các điểm trên từ vòng Q2, nên đọc trước khi bắt tay vào giai đoạn A để không làm trùng. Chưa chạy lại thước đo nào, chưa kiểm con số nào trong manuscript.
