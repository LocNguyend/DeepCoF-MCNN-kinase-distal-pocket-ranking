# Quyết định 25 (2026-12-07): bản thảo chỉ còn một cách gom, mean-shift, và các file của cách gom khác bị xoá

Lộc, 2026-12-07: "chỉ giữ meanshift coi như là lần đầu", "Xóa file cũ".
- Bản thảo (manuscript.md, supplementary.md) chỉ báo cáo mean-shift (σ 4 Å, τ 0,3); các bảng của cách gom khác bỏ, bảng phụ đánh số lại S1–S5, Bảng 15–18 thành 14–17, tài liệu [34] bỏ.
- Đã xoá khỏi repo (git giữ lịch sử): quy tắc 10 (density peaks split domain), quyết định 17 (density peaks chính), quyết định 23 (mean-shift chính); `results_s1/` d6_tables.md, d7_counts.tsv, d10_counts.tsv, d11_counts.tsv; `results/` d6*, d7*, d10_counts_link6, d11_counts_density_domain, e1_link6_unknown, e2_density_peaks; `results_long6_s1/` long6_counts.tsv, long6_report.md; tools d10_link6, e1_link6_unknown, e2_density_peaks, d6_measure_sensitivity, s1_density_single_label, s1_checks_single_label.
- Còn lại vì còn cần cho mean-shift: tools d7_declared_checks.py và d11_density_domain.py (x3–x5 tải hàm của chúng), quy tắc 19, 21, 22, 24 và `results_meanshift/` (một số file có thêm cột/dòng của cách gom khác dùng để tự kiểm), các file trên server `pocket_ranking_out/` (không động tới), `results_label_scenarios/` (nghiên cứu nhãn khác).
- Giữ một câu giới hạn trong bản thảo: σ và τ đặt trên chính các kinase được báo cáo, không có tập giữ lại.
