# Quyết định 20 (2026-12-06): chỉ dùng nhãn duy nhất; xoá điểm của nhãn cũ trên server

Lộc, 2026-12-06: nhãn cũ (nhãn nhị phân 58 protein, mọi phối tử Allosteric kể cả ion và chất phụ gia) là cách dựng nhãn sai; từ nay chỉ dùng nhãn duy nhất (dương/âm, 44 protein, residue unknown bị che; file 12). Điểm của model huấn luyện bằng nhãn cũ (gọi là "pub", thư mục `experiments/pred`) không dùng nữa. Hai cách chia fold huấn luyện (theo cụm chuỗi và theo cụm miền) vẫn giữ.

## Đã làm
- Xoá trên server `C:/jupyter/Luck/ATPbinding-botlz/boltz_e0/experiments/pred/`: 134 file `.tsv` (khoảng 105 MB): `caseSGQ-*`, `clean-*`, `cpuref-*`, `cpurun-*`, `gpuref-*`, `long6-*` (cả `_extra`, `_extra_folds`), `ESM2-MCNN+...` và `ESM2-MLP...` mọi biến thể (G, Q, S, SGQ, cửa sổ, filter, xáo trộn), `BL-AA`, `Main-noSGQ`, `Main-noSGQ-LabelPerm`. Giữ lại 3 file baseline ngoài không phụ thuộc nhãn: `ext_LBS-pLM.tsv`, `ext_P2Rank.tsv`, `ext_P2Rank_score.tsv`. Xoá bằng API của JupyterLab; thư mục hiện còn đúng 3 file. Không biết Recycle Bin của server có giữ bản không; các file zip cũ trên server chưa được mở để xem.
- Chưa kiểm `BL-AA.tsv` và `Main-noSGQ*.tsv` có dùng nhãn cũ hay không; Lộc yêu cầu xoá cả 134 file.
- `experiments/pred_single/` (nhãn duy nhất, S1) không đụng tới. Các script S1 (`s1_*`, `x1`, `x2`, `x3`) chỉ đọc `pred_single` và `ext_*`.

## Hệ quả
- Các script cũ còn bộ điểm pub (`d7`, `e2`, `k12`, `x1` phần "pub", `case_score.py`) sẽ không chạy lại được cho pub; selftest nào đối chiếu dòng pub sẽ hỏng. Số pub đã công bố chỉ còn trong các file kết quả `.md`/`.tsv` đã lưu.
- Bài (session manuscript-qa) phải gỡ mọi dòng, câu và số của pub; đã gửi danh sách cho session này.
- Các file kết quả cũ trong `results/`, `results_long6/`, `results_label_scenarios/` còn dòng pub là bản lưu, không phải số dùng trong bài.
