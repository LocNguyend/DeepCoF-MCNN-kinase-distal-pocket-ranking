# 12. Motivation — draft section for the manuscript

Nháp để tác giả quyết định nhận hay bỏ. Viết theo văn phong của `manuscript/manuscript.md`: câu ngắn, một ý một câu, có tag claim và evidence. Claim id mới bắt đầu từ C116 vì id lớn nhất hiện tại trong `claims.csv` là C115.

**Vì sao có file này.** Introduction hiện tại nêu đủ các báo cáo trước, nhưng `REVIEW NOTES` ghi rõ một quyết định biên tập: *"Left out on purpose: any claim of novelty; … any statement of why Boltz-2 features should help."* Nên bài hiện **không có đoạn nói vì sao công trình này tồn tại**. Đoạn dưới lấp chỗ đó. Nó **mâu thuẫn một phần** với quyết định trên, và chỗ mâu thuẫn được liệt kê ở mục cuối file.

---

## Đoạn đề xuất (đặt cuối phần 1 Introduction, trước câu "We ask two questions")

Two studies measure how well a fine-tuned protein language model and a structure-based method rank the residues of allosteric ligands on kinases, and both report a low score for the distal class [2,3]. [claim:C116] [evidence:E008,E009]

Both methods answer the same kind of question about a given protein: whether a residue looks like part of a ligand site. [claim:C117] [evidence:E008,E009]

A co-folding model admits a second kind of question: given the protein with its ATP site occupied, where a small molecule is placed. [claim:C118] [evidence:E011]

The authors of CAFE report that chemically simpler fragments default to canonical orthosteric sites, and they introduce a protocol, illustrated with Boltz-2 and with ADP as the blocker for the kinase family, that diverts fragments to non-canonical sites [5]. [claim:C119] [evidence:E011]

Contact frequencies from such blocked fragment runs were not located, within the search boundary recorded in the Methods, as a residue-level predictor of Type III and allosteric contacts on kinases. [claim:C120] [evidence:E011]

Group Q of this study is those contact frequencies. [claim:C121] [evidence:E005]

Whether Q ranks these residues better than, as well as, or worse than a model that reads only the sequence is not known before the measurement, and all three outcomes are reported. [claim:C122] [evidence:E005]

This study makes no claim that Q carries information the other inputs lack; the memorisation limit stated above applies to Q as it does to S and G. [claim:C123] [evidence:E006,E005]

---

## Đoạn này nói gì, bằng tiếng Việt

Hai bài trước đã đo và thấy điểm thấp trên lớp allosteric xa. Cả hai phương pháp của họ cùng trả lời **một kiểu câu hỏi**: nhìn vào protein, residue này trông có giống một phần site gắn không.

Mô hình co-folding cho phép hỏi **kiểu câu hỏi thứ hai**: chặn khe ATP lại rồi xem phân tử nhỏ được đặt vào đâu. CAFE đã nêu giao thức đó. Cái chưa thấy ai làm là **dùng tần suất chạm của các lần chạy có chặn đó như một bộ dự đoán ở mức residue cho lớp Type III và allosteric trên kinase** — và đó đúng là nhóm đặc trưng Q của bài này.

Đoạn này **không** nói Q sẽ giúp. Nó chỉ nói Q là một câu hỏi khác kiểu, chưa ai đo theo cách này, và cả ba kết quả đều sẽ được báo.

---

## Ba điều tôi nói sai ở các trao đổi trước, đính chính ở đây

1. **"Chưa ai hỏi câu hỏi đặt chỗ" — sai.** CAFE đã hỏi, với đúng Boltz-2 và đúng ADP làm chất chặn cho kinase. Introduction của bạn đã trích nó là tài liệu [5] từ trước. Phần chưa có không phải ý tưởng, mà là **phép đo**: chưa ai chấm nó như một bộ dự đoán residue cho lớp Type III/allosteric trên kinase.

2. **"Riedlová và Gatlin là phát hiện mới" — sai.** Hai bài đó đã nằm trong Introduction với số đầy đủ hơn tôi tìm được: AUROC 0,968 / 0,975 / 0,941 cho type I, I.5, II; **0,910 type III và 0,676 type IV**; AUPR 0,629–0,749; **0,363 type III và 0,077 type IV**; tỉ lệ dương 5,40% và 3,22%. `REVIEW NOTES` còn ghi cả chỗ hai bài tự mâu thuẫn về cách lấy trung bình.

3. **"Họ kết luận điểm mù là bản chất vật lý" — nói quá.** Introduction của bạn đã ghi chính xác hơn: tài liệu [2] **tự nói đó là tương quan, không phải nhân quả** (claim C032). Nên không có tuyên bố nào để "bác bỏ"; chỉ có một tương quan chưa được giải thích.

---

## Chỗ mâu thuẫn với quyết định biên tập hiện tại — của bạn quyết

| | Vấn đề | Lựa chọn |
|---|---|---|
| 1 | Câu **C120** ("were not located, within the search boundary") chạm vào luật *"any claim of novelty"* đang để ở `REVIEW NOTES` | giữ nguyên · đổi thành câu mô tả thuần · bỏ hẳn |
| 2 | Cả đoạn này là một dạng *"statement of why Boltz-2 features should help"*, thứ đang bị để ra ngoài có chủ ý | nhận cả đoạn · chỉ nhận C116–C119 (thuần mô tả tài liệu) · bỏ hẳn |
| 3 | Nếu nhận, phải thêm 8 dòng vào `claims.csv` kèm `claim_text_sha256`, và chạy lại bộ kiểm trong `manuscript/checks/` | — |

Nếu bỏ cả ba thì bài vẫn đứng được: nó là một bài "chúng tôi đo X" không có phần động cơ, và đó là một lựa chọn hợp lệ.
