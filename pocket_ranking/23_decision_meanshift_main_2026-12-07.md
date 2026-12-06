# Quyết định 23 (2026-12-07): mean-shift là cách gom chính của kết quả xếp hạng pocket; density peaks xuống phụ lục

Viết sau khi đã thấy kết quả của file 19, 21 và 22 (nên đây là quyết định hậu nghiệm, không phải quy tắc viết trước).
Lộc, 2026-12-07: "giữ 1 thang đo mean-shift làm thang đo chính thôi -> giống nhau bỏ đi", sau khi được báo rằng (a) Top-1/Top-3 của hai thang gần nhau ở cả hai split, (b) mean-shift cao hơn ở Top-10 nhưng đưa ra nhiều ứng viên hơn mỗi kinase (5,0–5,7 so với 3,8–4,4), (c) tiêu chí Z6 của file 19 không đạt, và (d) chọn thang cao hơn trên cùng 43 kinase đã thấy là chọn sau khi xem kết quả. Lời khuyên giữ hai thang không được nhận; quyết định thuộc về Lộc.

## Hiệu lực
- Bài: Bảng 11–14 và §3.4, abstract, Discussion 4.5, Conclusion chỉ còn mean-shift (σ = 4 Å, τ = 0,3). Density peaks 8 Å nằm ở Supplementary Table S25 (Top-1/3/5/10, ứng viên/kinase, Top-3 theo tầng, hai split, hai model và baseline); Supplementary Table S20 (độ phủ) và S24 (lưới σ) vẫn có cột density peaks.
- Bài ghi thẳng: mean-shift được chọn sau khi đã thấy kết quả của single linkage và density peaks, trên 43 kinase và 114 reference pocket đã thấy; Top-10 cao hơn đi cùng nhiều ứng viên hơn nên chưa chứng tỏ gom tốt hơn; lưới σ chỉ chạy ở split seq.
- Không đổi quy tắc 17 (density peaks chính, 2026-12-06) mà thêm quyết định này đè lên nó cho phần xếp hạng pocket của 43 kinase.

## Chưa làm (cố ý)
- Phân tích sáu kinase dài (Bảng 18) và AURKA (nhiều bảng §3.5) vẫn dùng density peaks và single linkage; không chạy lại bằng mean-shift. Bài ghi "mean-shift không chạy trên bộ này".
- Độ nhạy của mean-shift với số residue khởi đầu và ngưỡng Jaccard chưa đo.
