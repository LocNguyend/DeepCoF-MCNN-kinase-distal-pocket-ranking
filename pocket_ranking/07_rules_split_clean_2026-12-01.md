# Quy tắc split sạch ở mức kinase domain — viết trước khi dựng, 2026-12-01

Phụ lục D của `06_rules_split_2026-12-01.md` tìm ra **2 cặp rò rỉ** trong tập curate ở ngưỡng domain 0,50 (ABL1↔SRC, KIT↔FGFR2) và **5 cặp** trên cả 58 protein. Phép kiểm `d2_leak_sensitivity.py` cho thấy rò rỉ **không** thổi phồng kết quả, nhưng đó là lập luận gián tiếp. Vì huấn luyện lại rất rẻ — `experiments/E0_provenance.txt` ghi **1 đến 3 giây mỗi fold**, do đặc trưng ESM-2 và Boltz-2 đã tính xong và không phụ thuộc split — nên dựng split sạch và huấn luyện lại là bằng chứng trực tiếp, gần như miễn phí. Tác giả chốt làm, 2026-12-01.

## S1. Đổi đúng MỘT thứ

Chỉ đổi **nguồn cụm**. Mọi thứ khác của `tools/c4_split_human58.py` giữ nguyên: single linkage, cách xếp fold tham lam (cụm sắp theo số positive giảm dần rồi số protein rồi id; mỗi cụm vào fold đang ít positive nhất, hoà thì ít protein nhất; không có số ngẫu nhiên), cách chọn phần validation, và cùng 58 protein.

**Nhãn dùng để huấn luyện cũng giữ nguyên** là nhãn đã công bố (1.295 positive trên 58 protein, `c1_protein_labels_typeIV.tsv`). Không đổi nhãn cùng lúc với đổi split, vì đổi hai thứ một lúc thì không biết thay đổi đến từ đâu. Nhãn năm trạng thái của giai đoạn A chỉ dùng khi **chấm điểm**, như hiện nay.

- **Cụm cũ** (của bài): MMseqs2 all-vs-all trên **chuỗi đầy đủ**, identity ≥ 0,30, coverage ≥ 0,8 cả hai chiều → 45 cụm trên 58 protein.
- **Cụm mới** (split sạch): cặp **domain xúc tác** trong `results/d1_pairs_2026-12-01.tsv`, identity ≥ **0,50** và ≥ **150 cột** căn được → 47 cụm trên 58 protein. Ngưỡng 0,50 lấy từ phụ lục D, nơi đã chỉ ra 0,30 nằm dưới sàn tương đồng của họ kinase nên vô nghĩa, còn 0,50 cho đúng số cụm bằng cách cluster hiện tại.

## S2. Điều kiện nghiệm thu, viết trước

Split mới chỉ được dùng khi qua cả bốn:

1. **0 cặp rò rỉ** ở ngưỡng 0,50: không cặp nào cùng cụm domain mà khác `outer_fold`. Đây là lý do tồn tại của nó.
2. Mỗi protein đúng một vai trò trong mỗi outer fold; không cụm nào bị tách giữa train, validation và test.
3. Năm fold không lệch quá đáng: mỗi fold có ≥ 5 protein và ≥ 5% tổng số positive. Nếu hỏng điều này thì báo lại chứ không nới ngưỡng.
4. **Phép tự kiểm hồi quy**: chạy đúng mã dựng split mới nhưng đưa vào **cụm cũ**, kết quả phải tái dựng **từng ô** của `dataset_v2/c4_split_k5_human58.tsv`. Không qua phép này thì mã dựng sai, mọi so sánh về sau vô nghĩa.

## S3. Báo cáo

Báo **cả hai** split cạnh nhau, không thay lén số cũ bằng số mới. Split đã công bố là bản ghi prespecified của bài; split sạch là phép kiểm độ bền trả lời câu "kết quả có đứng vững khi không còn họ hàng ở fold khác không". Nếu hai bên cho kết luận khác nhau thì **cả hai phải vào bài**, và phần Discussion nói rõ cái nào là prespecified.

## S4. Việc KHÔNG làm

- Không ghi vào `dataset_v2/`. File split mới nằm trong `pocket_ranking/results/`.
- Không đổi kiến trúc, siêu tham số hay seed của model. Chỉ đổi split.
- Không đổi nhãn huấn luyện (xem S1).


---

# Phụ lục S (2026-12-01): split sạch đã dựng

`tools/d3_clean_split.py`, kết quả ở `results/d3_split_k5_clean_2026-12-01.tsv` và `d3_split_summary_2026-12-01.txt`.

**47 cụm trên 58 protein** (cụm cũ: 45), 41 cụm đơn lẻ, lớn nhất 5. Hai chỗ rò rỉ đã đóng: ABL1 và SRC giờ cùng cụm `H003` nên cùng fold 4; CSF1R, KIT, FGFR2, FGFR3 cùng cụm `H002` nên cùng fold 2.

Bốn điều kiện nghiệm thu của S2 đều **đạt**:

| | Kết quả |
|---|---|
| S2.1 cặp rò rỉ ở 0,50 khác fold | **0** |
| S2.2 mỗi protein một vai trò, không cụm nào bị tách | đạt |
| S2.3 mỗi fold ≥ 5 protein và ≥ 5% positive | đạt — 10/10/12/13/13 protein, **259 positive mỗi fold**, chia đều tuyệt đối |
| S2.4 tự kiểm hồi quy với cụm cũ | đạt — dựng lại **từng ô** của `dataset_v2/c4_split_k5_human58.tsv` |

S2.4 là điều kiện quan trọng nhất: cùng mã đó, khi đưa vào cụm cũ, tái dựng chính xác bảng split đã công bố, nên khác biệt về sau chỉ có thể đến từ việc đổi cụm.

## Huấn luyện lại

`tools/d4_retrain_clean.py` chạy trên server: import `tools/e0_train_typeIV_h.py` (bản đã sinh ra các file dự đoán đã công bố, **byte-identical** với `tools/e0_train_typeIV.py` ở máy local) rồi **thay** hàm `load_tables()` để nó trả về split sạch. Không sửa một dòng nào của trainer. Siêu tham số đọc từ chính `experiments/logs/<arm>.json` của lần chạy đã công bố — nhờ đó mới phát hiện `p_off` thật là **0,2** chứ không phải 0,3 như tên file gợi ý (chữ `p0.3` trong tên là **dropout**, không phải p_off).

Sáu arm của bảng chính: `ESM2-MCNN+SGQ-p0.3` và `ESM2-MCNN+Q-p0.3`, mỗi cái ba hạt giống. **Không** huấn luyện lại `ESM2-MCNN-p0.3` vì log của nó thiếu khoá `groups` và `p_off`, tức nó do một bản trainer trước sinh ra, huấn luyện lại bằng bản `_h` sẽ không còn là so sánh ngang bằng.

**Phải chạy trên CPU**: biến môi trường `CUDA_VISIBLE_DEVICES=-1` đang bật trên server (GPU rảnh, 201/16.380 MiB, nhưng ai đó đã tắt nó đi) và không tự ý bật lại. Hệ quả: các file đã công bố chạy trên GPU, bản split sạch chạy trên CPU — hai thứ khác nhau cùng lúc. Nên chạy **thêm một bản đối chứng `cpuref-`**: cùng CPU, cùng mã, nhưng **split cũ**. So sánh chính thức là `clean-` với `cpuref-`, chỉ khác đúng một thứ là split.

---

# Phụ lục G (2026-12-01): đổi từ CPU sang GPU

Viết trước khi chạy trên GPU. Trong phiên viết phụ lục này chưa xem điểm nào của các file `clean-*`.

Đoạn "Phải chạy trên CPU" ở trên được giữ nguyên làm bản ghi, nhưng không còn áp dụng. Tác giả cho phép ngày 2026-12-01 đặt `CUDA_VISIBLE_DEVICES=0` **chỉ trong lệnh của mình**, không đổi biến môi trường của server.

Hệ quả:

- So sánh chính thức là `clean-` (GPU, split sạch) với file đã công bố (GPU, split cũ). Không cần bản đối chứng `cpuref-`, vì bản đó chỉ để bù cho việc khác thiết bị.
- File `clean-*` nào do lần chạy CPU dở dang sinh ra thì không dùng cho bảng nào, và được đổi tên giữ lại trước khi chạy GPU, không để lẫn với bản GPU.
- S1–S4 giữ nguyên.

## G2. Phép tái dựng `gpuref-`, tiêu chí viết trước khi chạy

**Một chỗ sai trong những gì đã viết ở trên.** Phụ lục S ghi `e0_train_typeIV_h.py` là "bản đã sinh ra các file dự đoán đã công bố". Ngày giờ trên server không cho phép khẳng định như vậy: sáu file `pred/` đã công bố được ghi ngày 27–28/11 (muộn nhất 28/11 05:57 UTC), còn `_h` sửa lần cuối 28/11 11:57 UTC; log của các file đó cũng không cùng một cấu trúc khoá (có log không có `windows`, có log có `depth` thay cho `filters`). Tức chúng do các bản trainer trước `_h` sinh ra.

Vì vậy chạy thêm `d4_retrain_clean.py --published` trên GPU (tiền tố `gpuref-`): cùng mã, cùng thiết bị, **split cũ**. Cách đọc, chốt trước:

1. So từng arm `gpuref-` với file đã công bố cùng tên: số dòng khác và chênh lệch tuyệt đối lớn nhất của cột `score`.
2. Nếu cả sáu giống hệt: so sánh `clean-` với file đã công bố chỉ khác đúng một thứ là split.
3. Nếu không giống hệt: chạy giai đoạn C trên cả `gpuref-`. Nếu bảng chính của `gpuref-` trùng bảng đã công bố ở mọi ô thì so sánh ở mục 2 vẫn dùng được và chênh lệch điểm được ghi lại; nếu không trùng thì so sánh chính thức là `clean-` với `gpuref-`, và báo cả ba bảng.

---

# Phụ lục H (2026-12-01): kết quả huấn luyện lại

Chạy trên GPU theo phụ lục G. Lần chạy CPU dở dang đã dừng sau 2 arm, file đổi tên thành `cpurun-clean-*` (log: `pocket_ranking_out/d4_cpurun.log`), không dùng cho bảng nào. Log lần GPU: `pocket_ranking_out/d4_gpu.log`.

## H1. Phép tái dựng `gpuref-` (G2)

- 5/6 arm giống file đã công bố ở **cả 35.188 dòng**.
- `ESM2-MCNN+Q-p0.3` (seed 2026) **không** giống: mọi dòng khác, chênh tuyệt đối lớn nhất 0,255. File công bố của arm này ghi ngày 27/11, do một bản trainer trước sinh ra. Chưa truy nguyên nhân cụ thể.
- Giai đoạn C trên `gpuref-` (`d5_pocket_on_split.py`, self-test dựng lại bảng `_res3` đã công bố **giống từng byte**): khác bảng đã công bố **đúng 2 dòng**, đều của arm đó. (a) Hạng gốc ATP pocket của ESM2+Probe+MCNN s2026: `0/43` → `1/43`. (b) Độ bền "ESM2+Probe+MCNN [hạt giống 40]": Top-3/5/10 từ 0,163 → 0,186. Bảng hit rate chính, ba tầng và bảng độ phủ trùng ở mọi ô.
- **Chỗ G2 viết không đủ rõ**: "bảng chính" có thể hiểu là riêng bảng hit rate đầu file (trùng) hoặc cả file `c1_main_table` (lệch 2 dòng). Chọn cách hiểu **chặt hơn**: so sánh chính thức là `clean-` với `gpuref-` và báo cả ba. Ở bảng hit rate, tầng và độ phủ, cột `gpuref-` trùng cột đã công bố nên dưới đây gộp làm một cột.

## H2. Giai đoạn C, mẫu số 43 kinase, 114 reference pocket

| Phương pháp | Top-1 công bố = gpuref | Top-1 split sạch | Top-3 công bố = gpuref | Top-3 split sạch | Pocket thu hồi ở Top-3, công bố → sạch |
|---|---|---|---|---|---|
| P2Rank | 0,070 | 0,070 | 0,209 | 0,209 | 10 → 10 |
| Probe-only c0 | 0,116 | 0,116 | 0,116 | 0,116 | 5 → 5 |
| Probe-only c1 | 0,140 | 0,140 | 0,163 | 0,163 | 7 → 7 |
| ESM2+Probe+MCNN s2026 | 0,070 | 0,000 | 0,093 | 0,023 | 4 → 1 |
| ESM2+Probe+MCNN s2027 | 0,070 | 0,047 | 0,140 | 0,070 | 6 → 3 |
| ESM2+Probe+MCNN s2028 | 0,070 | 0,070 | 0,070 | 0,093 | 3 → 4 |
| DeepCoF-MCNN s2026 | 0,070 | 0,023 | 0,093 | 0,047 | 4 → 2 |
| DeepCoF-MCNN s2027 | 0,070 | 0,023 | 0,093 | 0,023 | 4 → 2 |
| DeepCoF-MCNN s2028 | 0,070 | 0,023 | 0,070 | 0,047 | 3 → 2 |

Trung bình 3 seed, Top-3: DeepCoF-MCNN **0,085 → 0,039**; ESM2+Probe+MCNN **0,101 → 0,062**. Ba phương pháp không học từ nhãn không đổi (đúng như phải thế). Số ứng viên mỗi kinase của hai model vẫn là 1,1–1,2. Bảng đầy đủ: `results/c1_main_table_2026-12-01_res3_clean.md`.

Tầng **T3**: DeepCoF-MCNN ở split công bố là 0,000 mọi seed, mọi cutoff; ở split sạch Top-3 là **0,071 cả ba seed** (1/14 kinase). ESM2+Probe+MCNN vẫn 0,000 ở cả hai split. Tức câu "cả hai model MCNN đều 0,000 ở T3" chỉ đúng cho split công bố. Tầng T2: DeepCoF-MCNN ở split sạch là 0,000 mọi seed (công bố: 0,059–0,118 ở Top-3).

## H3. Thước đo mức residue, trung bình 3 seed (`results/a5_metrics_2026-12-01_clean.md`)

| Nhãn | Model | Split | macro AUPR theo cụm | macro AUPR theo protein | micro AUPR | AUROC |
|---|---|---|---|---|---|---|
| mới (44 protein) | DeepCoF-MCNN | công bố | 0,1265 | 0,1477 | 0,1077 | 0,7026 |
| mới | DeepCoF-MCNN | sạch | 0,1138 | 0,1404 | 0,1391 | 0,7264 |
| mới | ESM2+Probe+MCNN | công bố | 0,1479 | 0,1661 | 0,1165 | 0,7110 |
| mới | ESM2+Probe+MCNN | sạch | 0,1297 | 0,1552 | 0,1140 | 0,7050 |
| đã công bố (58 protein) | DeepCoF-MCNN | công bố | 0,1176 | 0,1334 | 0,0941 | 0,7631 |
| đã công bố | DeepCoF-MCNN | sạch | 0,1069 | 0,1273 | 0,1205 | 0,7756 |
| đã công bố | ESM2+Probe+MCNN | công bố | 0,1323 | 0,1444 | 0,0991 | 0,7791 |
| đã công bố | ESM2+Probe+MCNN | sạch | 0,1168 | 0,1355 | 0,0907 | 0,7396 |

Mức residue **không cùng một chiều**: macro AUPR giảm ở cả hai model, còn micro AUPR và AUROC của DeepCoF-MCNN lại tăng. "công bố" ở bảng này là file đã công bố; arm `gpuref-` lệch duy nhất có số riêng trong file `a5`. Các cột AUPR theo fold **không so được** giữa hai split vì cùng số fold nhưng khác tập protein.

## H4. Đọc được gì, không đọc được gì

- Điểm pocket của hai model **thấp hơn** trên split sạch (trung bình 3 seed). Không có phép kiểm thống kê nào được khai báo cho chênh lệch này, và số đếm rất nhỏ (1–6 pocket trên 114), khoảng bootstrap chồng nhau.
- **Không quy được cho riêng rò rỉ.** Split sạch không chỉ gỡ các cặp rò rỉ: thuật toán xếp fold tham lam xáo lại gần hết, và với cùng một protein test, tập train của hai split chỉ trùng nhau **0,48** (Jaccard, trung bình 58 protein). Cũng không loại trừ được rò rỉ.
- Xem hậu kiểm (không khai báo trước): trong các kinase có hit Top-3 ở split công bố, **không có** kinase nào thuộc leak50, nên rò rỉ trực tiếp ở ngưỡng 0,50 không phải nguồn của các hit đó. Kinase mất hit gồm cả kinase trong leak40 (ví dụ Q6PHR2: mất ở cả ba seed của DeepCoF-MCNN và hai trong ba seed của ESM2+Probe+MCNN) lẫn ngoài leak40 (O14757, P49137, Q9HCP0). Split sạch không gỡ quan hệ 0,40–0,50. Phép kiểm này không nói gì về ảnh hưởng gián tiếp của cặp rò rỉ lên model của fold.
- Kết luận của `d2` được giữ làm bản ghi, nhưng **không được** dùng để nói "kết quả đứng vững trên split sạch".
- Trên split sạch, cả sáu lần chạy MCNN có Top-3 (0,023–0,093) thấp hơn cả hai baseline probe-only (0,116 và 0,163) về ước lượng điểm. Ở split công bố, ESM2+Probe+MCNN s2027 (0,140) còn cao hơn c0. Không tuyên bố thắng thua vì không có phép so sánh khai báo.
- Theo S3: cả hai split vào bài; split công bố là bản **prespecified**, split sạch là phép kiểm độ bền.
