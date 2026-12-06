# C2 — pocket hạng 1 của mỗi phương pháp nằm ở đâu (2026-12-01)

Chạy trên server GPU bằng `pocket_ranking/tools/c2_diag_pockets.py` (chỉ đọc; dùng lại `read_apo` và `read_reference` của `c1_pocket_ranking.py`). Log gốc: `pocket_ranking_in/diag.log` trên server. Đây là phép chẩn đoán cho kết quả T3 = 0,000 của giai đoạn C, **không phải** một endpoint mới.

Mốc so sánh: plDDT trung bình cả chuỗi của 44 cấu trúc apo Boltz-2 là **0,707**. Reference distal pocket nằm ở vùng trật tự hơn mức trung bình (**plDDT 0,815**) và cách tâm residue nền khe ATP **21,5 Å** (trung vị 20,1).

| Phương pháp | n kinase | residue/pocket | plDDT pocket hạng 1 | d tới nền ATP (Å) | pocket có plDDT < 0,5 |
|---|---:|---:|---:|---:|---:|
| P2Rank (hạng gốc) | 43 | 9,8 | 0,653 | 18,9 | 14/43 |
| Probe-only c0 (max) | 29 | 9,0 | 0,664 | 34,6 | 8/29 |
| Probe-only c1 (max) | 38 | 9,4 | 0,751 | 17,0 | 4/38 |
| ESM2+Probe+MCNN s2026 | 43 | 10,0 | 0,768 | 11,2 | 0/43 |
| ESM2+Probe+MCNN s2027 | 42 | 10,0 | 0,772 | 10,3 | 1/42 |
| ESM2+Probe+MCNN s2028 | 42 | 10,0 | 0,762 | 10,1 | 1/42 |
| DeepCoF-MCNN s2026 | 41 | 10,0 | 0,764 | 10,3 | 1/41 |
| DeepCoF-MCNN s2027 | 43 | 10,0 | 0,767 | 9,8 | 1/43 |
| DeepCoF-MCNN s2028 | 42 | 10,0 | 0,754 | 10,2 | 1/42 |
| DeepCoF-MCNN hạt giống 40 | 41 | 10,0 | 0,762 | 11,3 | 1/41 |
| ESM2+Probe+MCNN hạt giống 40 | 43 | 10,0 | 0,769 | 11,8 | 0/43 |
| DeepCoF-MCNN hạt giống 100 | 41 | 10,0 | 0,766 | 10,1 | 1/41 |
| ESM2+Probe+MCNN hạt giống 100 | 43 | 10,0 | 0,768 | 11,2 | 0/43 |

## Kết luận

**Giả thuyết "model chấm điểm cao cho vùng vô định hình" là sai.** Pocket hạng 1 của cả hai model MCNN có plDDT 0,754–0,772, cao hơn mức trung bình cả chuỗi (0,707) và gần bằng mức của reference pocket (0,815); chỉ 0–1 trong hơn 40 kinase rơi vào vùng plDDT dưới 0,5.

**Nguyên nhân thật là khoảng cách.** Pocket hạng 1 của hai model nằm cách tâm nền khe ATP **khoảng 10 Å**, tức ở vành ngoài khe ATP, trong khi reference distal pocket trung bình cách **21,5 Å**. Model học được "sát khe ATP nhưng không ở trong khe" — đúng với cách Kincore định nghĩa lớp Allosteric (cách hinge và Glu+4 của helix C từ 6,5 Å), nhưng đó là một tiêu chí **vành**, không phải tiêu chí **xa**. Vì vậy chúng trượt sạch tầng T3 và chỉ chạm được vài pocket T1.

Hai phương pháp không học thì ngược lại: probe-only `c0` đặt pocket hạng 1 ở tận **34,6 Å** (rải rác, plDDT thấp 0,664, 8/29 dưới 0,5) và `c1` ở 17,0 Å; P2Rank ở 18,9 Å nhưng 14/43 pocket nằm ở vùng plDDT dưới 0,5, tức nó hay chọn vùng cấu trúc kém tin cậy.

## Điều này đổi gì cho quyết định chạy lại giai đoạn C

Nếu đổi cách gom pocket để tách khối duy nhất thành nhiều pocket, các pocket đó vẫn sẽ nằm quanh vành khe ATP ở khoảng 10 Å. Dự đoán: Top-k ở tầng **T1 sẽ tăng**, tầng **T3 vẫn 0**. Nghĩa là cách gom pocket không phải nguyên nhân gốc của T3 = 0,000; nguyên nhân là **phân bố không gian của chính điểm residue**. Chạy lại là để bảng chính đọc được (có đủ ứng viên cho Top-3), không phải để cứu T3.
