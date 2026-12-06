# 20. Kế hoạch chạy M4 và M5 (2026-11-30)

Hai điểm lớn của phần review Q2 (`manuscript/review_q2/review_report.md`) mà bạn chọn chạy trước. **M4** là đối chứng mà chính bản thảo đã khai báo (claim C092 và C394) rồi lại xếp vào "next measurements"; **M5** là mốc ngẫu nhiên thứ hai của ca AURKA, không cần chạy model.

Mọi quy tắc dưới đây được viết **trước** khi chạy. Không chọn gì ở đây, không hứa kết quả nào.

## 1. M4 (i): đối chứng xáo trộn (shuffle)

Bản thảo nói: không có đối chứng nào thay một nhóm Boltz-2 bằng nhiễu hoặc xáo trộn nó giữa các protein, nên chênh lệch giữa hai model có thể đến từ **thêm đầu vào và thêm tham số** chứ không từ **thông tin** trong nhóm. Đối chứng này tách hai thứ đó.

Quy tắc, cố định trong `tools/m4_shuffle_features.py`:
- Phép xáo là một **derangement** (không protein nào giữ file của chính nó) trên các protein **có** nhóm đó, rút bằng `numpy.RandomState(2026)` theo kiểu loại bỏ (rejection).
- Protein không có file của nhóm thì vẫn không có, nên cờ `have = 0` của trainer giống hệt lần chạy thật (3 protein thiếu G, như lần chạy thật).
- Hàng `i` của protein nhận (dài N) lấy hàng `i mod M` của protein cho (dài M), nên **mọi số ghi ra đều là một số Boltz-2 thật** của protein cho; phân bố biên của nhóm giữ nguyên.
- Không đổi gì khác: embedding ESM-2, nhãn, fold, seed, dropout, `p_off` giữ nguyên.

Bốn nhánh, model luôn là DeepCoF-MCNN (groups SGQ): xáo **S**, xáo **G**, xáo **Q**, xáo **cả ba**. Mỗi nhánh 3 seed (2026/2027/2028), 5 fold, như Bảng 4.

## 2. M4 (ii): đối chứng cùng cỡ

ESM2+MCNN **không có đầu vào Boltz-2 nào**, nở ra bằng cách thêm hai cửa sổ: windows 4, 8, 16, 32, 64 ở bề rộng 1.280 → **249.729 tham số**, cạnh **250.307** của DeepCoF-MCNN (đã kiểm bằng `MCNN` của trainer, lệch 0,2%). Cỡ này cũng lớn hơn ESM2+Pairformer+MCNN (236.227) mà C394 nêu, nên một nhánh phủ cả hai cách phát biểu. 3 seed.

Tổng cộng **15 lượt huấn luyện** (5 nhánh × 3 seed). Theo mục 2.9 của bản thảo, 5 fold một seed mất 5,6 đến 162,7 giây và đặc trưng đã có sẵn, nên ước **dưới 1 giờ** cho cả 15.

## 3. M5: mốc ngẫu nhiên có điều kiện của AURKA

Bảng 10 so số residue túi 2 trong k điểm cao nhất với `k × 14/403`. Nhưng model được huấn luyện để xếp cao **61 residue dương** của AURKA, và cả 14 residue túi 2 đều nằm trong 61 đó (đã kiểm: `TARGET ⊆ pos`, 403 residue, 61 dương). Nên một model chỉ học được nhãn thôi cũng đã đưa residue túi 2 lên cao.

`tools/m5_null_aurka.py` thêm cho từng seed, từng k: **số residue có nhãn trong k điểm cao nhất**, rồi ba mốc:

| mốc | công thức | ý nghĩa |
|---|---|---|
| uncond | k × 14/403 | mốc đang có trong Bảng 10 |
| cond | k × 14/61 | k điểm cao nhất đều là residue có nhãn (dạng mạnh nhất của "chỉ học nhãn"): 2,30 ở k = 10 và 11,48 ở k = 50 |
| cond(obs) | m × 14/61 | m = số residue có nhãn thật sự trong k điểm cao nhất |

Không chạy model: đọc đúng các file điểm đã lưu mà `tools/case_score.py` đọc. Vài giây.

## 4. Lệnh chạy trên server

Giải nén `server_package_e0/boltz_e0_m4_m5_2026-11-30.zip` vào `C:/jupyter/Luck/ATPbinding-botlz/boltz_e0` (chỉ thêm 3 file trong `tools/`, không ghi đè file nào), rồi từ `boltz_e0`:

```
python -I -X utf8 tools/m4_shuffle_features.py --selftest
python -I -X utf8 tools/m5_null_aurka.py --selftest
python -I -X utf8 tools/m4_run.py --dry
python -I -X utf8 tools/m5_null_aurka.py
python -I -X utf8 tools/m4_run.py
```

`m4_run.py` làm cả bốn bước một lượt và chạy lại được: viết thư mục đặc trưng đã xáo (một lần), huấn luyện nhánh nào chưa có file dự đoán, chấm từng seed bằng `e1_score_typeIV58.py`, rồi lấy trung bình ± SD trên 3 seed bằng `e2_summary.py seeds`. Nó tự khẳng định số tham số của từng nhánh (249.729 hoặc 250.307) và dừng ở lỗi đầu tiên.

## 5. File cần chép về

| File trên server | Về đâu |
|---|---|
| `case_aurka/m5_null_report.txt` | `experiments/results/aurka_m5_null_2026-11-30.txt` |
| `experiments/results/e1_scores_typeIV58_<ngày>_m4_seed2026.md` (và 2027, 2028) | `experiments/results/` |
| bản tóm tắt `e2_...` mà `m4_run.py` in ra ở cuối | `experiments/results/m4_controls_summary_<ngày>.md` |

## 6. Sau đó sửa gì trong bản thảo

**Đã chạy xong và đã sửa (2026-11-30).** Kết quả ở `experiments/results/m4_controls_summary_2026-11-30.md` và `aurka_m5_null_2026-11-30.txt`; bản thảo sửa bằng `manuscript/checks/apply_m1_m4_m5.py`, ghi chú 75 trong `manuscript/review_notes.md`. Danh sách dưới đây là kế hoạch ban đầu, giữ nguyên để đối chiếu.

- Bảng mới cạnh Bảng 4: 5 nhánh đối chứng + 2 model tham chiếu, 5 thước đo, trung bình ± SD trên 3 seed.
- Bảng 10 thêm cột "số residue có nhãn trong k điểm cao nhất" và hai mốc; mục 3.5, 4.5 và Abstract viết theo cách đọc **yếu hơn** trong hai cách.
- Mục 2.5 đoạn cuối, 4.2, 4.6: bỏ hai đối chứng này khỏi danh sách "next measurements".
- Mục Methods mới cho quy tắc xáo trộn và nhánh cùng cỡ (quy tắc ở mục 1 và 2 trên đây).

## 7. Không hứa

Đối chứng xáo trộn có thể cho kết quả **cao hơn** DeepCoF-MCNN thật (nếu nhóm chỉ hoạt động như nhiễu chính quy hóa); nhánh cùng cỡ có thể **vượt** DeepCoF-MCNN. Cả hai khả năng đều phải báo đúng như đo được. Phép xáo giữ phân bố biên nhưng không giữ tương quan dọc chuỗi của protein nhận, nên nó phá cả "thông tin về protein này" lẫn "cấu trúc trơn dọc chuỗi" — đó là giới hạn của đối chứng này, phải viết vào Methods.
