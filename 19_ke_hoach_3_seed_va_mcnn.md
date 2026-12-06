# 19. Ba seed cho cả sáu model, rồi đổi cấu hình MCNN của model chính (+SGQ)

Ngày viết: 2026-11-28, trước khi chạy lưới. Yêu cầu của Lộc: "chép về và làm trên 3 seed khác nhau đi. sau đó chạy lại model chính của tôi sgq nhưng mcnn cũng cần phải thay đổi chính, ví dụ window size, depth".
Không có kết quả nào trong tài liệu này; mọi ô kết quả là "chưa đo".

## 1. Hiểu yêu cầu (phần mình chọn, Lộc sửa được)

- **Ba seed = 2026, 2027, 2028.** Seed 2026 đã chạy ngày 2026-11-27 (file `experiments/results/e1_scores_typeIV58_2026-11-27_all_models.md`, đã chép về máy), nên chỉ chạy thêm 2027 và 2028. Nếu Lộc muốn ba seed *mới* (thêm 2029), chạy thêm sáu model nữa, khoảng 6 phút.
- **Seed đổi cái gì:** khởi tạo trọng số, thứ tự protein trong mỗi epoch, và việc tắt ngẫu nhiên nhóm Boltz theo protein (p_off 0,2). **Không đổi:** cách chia 5 fold theo cụm (bảng c4), dữ liệu, nhãn, công thức huấn luyện.
- **Chỉ một mô hình dùng để so sánh các thông số MCNN: DeepCoF-MCNN** (Lộc, 2026-11-28). Năm mô hình còn lại (ESM2+MLP, ESM2+MCNN, +Q, +S, +G) không được đổi thông số nào; chúng chỉ chạy 3 seed ở cấu hình mặc định.
- **Ba trục đổi trong MCNN, depth cố định 1** (sửa 2026-11-28: Lộc nói "depth" của Lộc là số filter, rồi nói "depth chỉ cần 1 thôi"):
  - *window*: kích thước các cửa sổ tích chập depthwise chạy song song (lưới 1: bốn bộ ba (2,4,8), (4,8,16), (8,16,32), (16,32,64)).
  - *số cửa sổ song song* n = 2, 3, 4, 5 (lưới 2): cỡ cửa sổ nhân đôi từ 4, tức n = 2 là (4,8), n = 3 là (4,8,16), n = 4 là (4,8,16,32), n = 5 là (4,8,16,32,64).
  - *filters* = bề rộng khối = số filter depthwise = số kênh: 64, 128, 256 (có thêm phép chiếu Linear 1280→F ngay sau LayerNorm; các số hạng S, G, Q được nâng lên đúng bề rộng F) hoặc 1280 (không chiếu, mô hình hiện tại). Đầu dự đoán vẫn F→64→1.
  - *depth* = số khối MCNN xếp chồng: **cố định 1, và đã gỡ hẳn khỏi mã** (Lộc, 2026-11-28). Trainer, script chạy và script tóm tắt không còn tham số `--depth` hay cột depth; MCNN có đúng một khối. Các arm depth 2 và 3 đã chạy trước khi Lộc chốt (26 file dự đoán, 54 file log) **đã bị xóa khỏi server**, khi mình chưa đọc điểm validation hay test nào của chúng. Sau khi gỡ, trainer cho đúng điểm cũ (chênh lệch tối đa 0,0 ở mặc định seed 2026 và ở một cấu hình filters 64 seed 2027), selftest ok, và `select`, `both` chạy lại cho cùng các số (bảng ghép giống từng byte). Các file log json cũ vẫn có khóa `"depth": 1` ở các arm chạy giữa chừng; script không còn đọc khóa đó.
  - Giữ nguyên: dropout 0,3 (Lộc đã quyết cho mọi model), p_off 0,2, công thức huấn luyện, tích chập depthwise (mỗi kênh một filter; ở F < 1280 filter vẫn là depthwise chứ không phải tích chập đầy đủ kênh-vào kênh-ra).
- **Chưa thử** (nêu để Lộc biết): dilation, bề rộng lớp ẩn của đầu (64), tích chập đầy đủ kênh thay depthwise khi F nhỏ, cách gộp các nhánh (hiện lấy trung bình), chuẩn hóa giữa các khối, cổ chai 32 của S, d_G, thay MCNN bằng kiến trúc khác.

## 2. Lưới (cố định trước khi chạy)

Họ cấu hình gồm hai lưới, mọi cấu hình đều chạy DeepCoF-MCNN ở seed 2026, 2027, 2028:

| lưới | các trục | số cấu hình |
|---|---|---|
| 1 (chạy trước) | window ∈ {(2,4,8), **(4,8,16) mặc định**, (8,16,32), (16,32,64)}, filters 1280 | 4 |
| 2 (thêm 2026-11-28) | số cửa sổ n ∈ {2,3,4,5} × filters ∈ {64,128,256,1280} | 16, trong đó 1 trùng lưới 1 (n = 3, filters 1280 = mặc định) |

Họ gồm **19 cấu hình** × 3 seed = 57 lần chạy DeepCoF-MCNN; 3 lần (mặc định) đã có từ bước seed. Số tham số (công thức trong selftest, đã kiểm bằng cách dựng mô hình): 251.587 ở mặc định; (16,32,64) filters 1280 là 211.907 + 1280 × 112 + 3 × 1280 = 359.107; n = 5, filters 64 là 127.043. Số dương trong train mỗi fold khoảng 1.000, nên cấu hình lớn có nguy cơ khớp quá; dừng sớm và dropout là biện pháp duy nhất giữ nguyên.

**Sửa kế hoạch giữa chừng (phải nêu khi báo cáo):** lưới 2 được thêm vào sau khi lưới 1 đã bắt đầu chạy, theo yêu cầu của Lộc. Lúc thêm, mình chưa đọc điểm validation của bất kỳ arm nào của lưới 1 (và không có điểm test của chúng); luật chọn ở mục 3 không đổi, chỉ áp dụng cho cả họ. Sau đó Lộc chốt depth chỉ cần 1: họ thu từ 57 xuống 19 cấu hình (cũng trước khi mình đọc điểm validation nào), và hai lưới đang chạy được dừng rồi chạy lại chỉ với depth 1.

## 3. Luật chọn (cố định trước khi chạy; chỉ dùng validation)

1. Với mỗi cấu hình và mỗi seed: trung bình trên 5 fold của AUPR validation tốt nhất (số `best_validation_aupr` trong `experiments/logs/<arm>.json`).
2. Với mỗi cấu hình: trung bình và độ lệch chuẩn (n − 1) trên 3 seed.
3. Chọn cấu hình có trung bình cao nhất **trong cả họ 19 cấu hình** **nếu** nó hơn trung bình của mặc định (windows 4,8,16, filters 1280, depth 1) nhiều hơn độ lệch chuẩn của mặc định trên 3 seed; nếu không, giữ mặc định. Bảng chọn ghi thêm có bao nhiêu cấu hình vượt mặc định quá một độ lệch chuẩn: với 19 cấu hình nhiễu, một số cấu hình có thể vượt chỉ do ngẫu nhiên ("lời nguyền người thắng"), nên một cấu hình thắng sát ngưỡng không chứng minh được gì. (Ngưỡng này là mặc định mình đề xuất theo quy tắc "hơn độ lệch giữa các seed"; Lộc chưa chọn ngưỡng nào.)
4. **Chấm cả validation và test, bên cạnh nhau (Lộc yêu cầu 2026-11-28, thay cho "chỉ chấm test cho cấu hình được chọn và mặc định")**: bảng `e3_valid_and_test_<ngày>.md` ghi cho từng cấu hình trong họ 19 và cho sáu mô hình: AUPR validation, AUPR micro, AUPR macro theo cụm và AUROC test, trung bình ± SD trên 3 seed. **Luật chọn không đổi: chỉ validation quyết định**; cột test chỉ để xem, và cấu hình được đánh dấu theo luật. Nếu sau khi xem test mà đổi lựa chọn, kết quả đó không còn là kết quả test sạch và phải được ghi như vậy. AUPR validation (micro trên các protein validation của từng fold, ở epoch dừng sớm giữ lại, trung bình 5 fold) khác protein và khác tỉ lệ dương so với test, nên hai mức không so với nhau được, chỉ so thứ tự trong cùng một cột.
5. Script: `tools/e2_summary.py select` (selftest có hai nhánh của luật).

## 4. Hạn chế đã biết (phải nêu khi báo cáo)

- **Validation của fold này là test của fold khác.** Protein nằm trong phần validation của fold f lại thuộc phần test của một fold khác. Chọn cấu hình bằng trung bình validation của cả 5 fold nghĩa là nhãn của protein test fold g đã (gián tiếp, qua một lựa chọn 1 trong 12) ảnh hưởng đến cấu hình dùng để chấm fold g. Ảnh hưởng bậc hai và nhỏ, nhưng không bằng 0. Cách sạch hơn là chọn riêng từng fold bằng validation của chính fold đó (nhiễu hơn vì mỗi fold chỉ ~10 protein validation); chưa làm.
- AUPR validation tốt nhất đã bị chọn thiên (epoch tốt nhất), như nhau cho mọi cấu hình.
- 3 seed chỉ cho độ lệch chuẩn thô. 45 cụm, 58 protein, 1.295 vị trí dương: chênh lệch nhỏ giữa các cấu hình có thể chỉ là nhiễu.
- Không hứa cấu hình nào tốt hơn; có thể mặc định được giữ.

## 5. Thứ tự và công cụ

| bước | lệnh (từ thư mục `boltz_e0` trên server, GPU) | ra |
|---|---|---|
| T0 | `python -I -X utf8 tools\e0_train_typeIV_h.py --selftest` | đã chạy: ok, chạy lại sau khi gỡ depth (số tham số theo công thức với cửa sổ và filters khác nhau, vùng nhìn thấy, độ đệm không rò, có và không có phép chiếu) |
| T0b | một lần chạy +SGQ mặc định bằng trainer mới so với kết quả cũ | đã chạy: chênh lệch tối đa 0,0 trên 35.188 vị trí (trainer mới không đổi kết quả mặc định) |
| T1 | `python -I -X utf8 tools\e2_run_all.py seeds` | 12 arm (6 model × seed 2027, 2028) |
| T2 | `e1_score_typeIV58.py` mỗi seed, rồi `e2_summary.py seeds` | bảng trung bình ± SD trên 3 seed |
| T3 | `python -I -X utf8 tools\e2_run_all.py grid`, rồi `... grid2` | họ 19 cấu hình: lưới 1 không còn arm nào phải chạy; lưới 2: 42 arm (6 đã có khi chạy lại, 3 trùng mặc định bị bỏ qua) |
| T3b | selftest trainer đã thêm filters (số tham số F = 128, 64, 256, 1280 khớp công thức; đệm không rò khi có phép chiếu) và hồi quy: mặc định vẫn cho đúng điểm cũ | chạy trước lưới 2 |
| T4 | `e2_summary.py select` (luật chọn từ validation) | `e3_mcnn_selection_<ngày>.md` |
| T5 | `python -I -X utf8 tools\e2_run_all.py score` (chấm test 19 cấu hình × 3 seed), rồi `e2_summary.py both` | `e3_valid_and_test_<ngày>.md`: validation và test cạnh nhau cho 19 cấu hình và 6 mô hình |

Trainer mới trên server là `tools/e0_train_typeIV_h.py` (bản trên máy: `tools/e0_train_typeIV.py`, 23.321 B ở dạng LF, FNV ce4a2106, khớp từng byte). Trainer cũ `e0_train_typeIV_g.py` giữ nguyên.

## 5b. Kết quả (2026-11-28; mô tả, một họ 19 cấu hình, 3 seed, không kiểm định)

File: `experiments/results/e3_mcnn_selection_2026-11-28.md` (bảng chọn theo validation), `e3_valid_and_test_2026-11-28.md` (validation và test cạnh nhau, 19 cấu hình và 6 mô hình), `e1_scores_typeIV58_2026-11-28_family_seed2026.md`, `..._seed2027.md`, `..._seed2028.md` (điểm test từng cấu hình, từng seed), `e2_seed_summary_2026-11-28.md` (6 mô hình, 3 seed). Cả 19 × 3 = 57 arm của họ chạy xong, không lỗi. Số tham số trong log của mặc định là 250.307 (d_G = 5, đúng bằng số cột của đặc trưng G); selftest đếm 251.587 vì dùng d_G = 6.

**Chọn theo luật (chỉ validation): giữ mặc định (cửa sổ 4,8,16, filters 1280).** Mặc định có AUPR validation 0,1466 ± 0,0153. Cao nhất là cửa sổ (4,8), filters 1280: 0,1477 (hơn +0,0011, nhỏ hơn SD 0,0153). **0 trên 19 cấu hình vượt mặc định quá một SD.**

Những gì bảng cho thấy (mô tả, không phải kết luận):
- **Filters nhỏ hơn 1280 (64, 128, 256) có validation thấp hơn ở mọi cửa sổ**: 0,1095 đến 0,1202, so với 0,1407 đến 0,1477 khi không chiếu. Chênh khoảng 0,03, lớn hơn SD giữa các seed (0,001 đến 0,015). Trên test thì không thấy chênh lệch tương tự: micro AUPR của 12 cấu hình filters nhỏ là 0,0854 đến 0,1060, tức quanh mặc định (0,0941; 10 trên 12 cấu hình cao hơn một chút, 2 thấp hơn), trong khoảng SD giữa các seed (0,005 đến 0,025). Test macro AUPR theo cụm của chúng (0,0988 đến 0,1079) thì thấp hơn mặc định (0,1176) ở cả 12.
- **Giữa các cỡ cửa sổ ở filters 1280, validation chỉ khác nhau 0,1407 đến 0,1477**, nằm trong nhiễu.
- **Validation và test không xếp hạng giống nhau ở filters 1280.** Test micro AUPR: mặc định 0,0941 ± 0,0073, thấp nhất trong 7 cấu hình filters 1280 (6 cấu hình còn lại: 0,1023 đến 0,1361; cao nhất là (4,8,16,32): 0,1361 ± 0,0066). Test macro AUPR theo cụm thì gần nhau (0,1148 đến 0,1228; mặc định 0,1176). Vì luật chọn chỉ dùng validation, cấu hình mặc định vẫn là cấu hình được chọn; không đổi theo test.
- **Sáu mô hình (mặc định):** validation xếp +SGQ (0,1466) > +S (0,1256) > +Q (0,1006) > +G (0,0964) > ESM2+MLP (0,0857) > ESM2+MCNN (0,0825); test micro AUPR xếp +S (0,1021) > +Q (0,0991) > +SGQ (0,0941) > +G (0,0804) > ESM2+MCNN (0,0698) ≈ ESM2+MLP (0,0697). Hai tập xếp +SGQ khác nhau (đầu bảng ở validation, thứ ba ở test).

Hạn chế đã nêu ở mục 4 vẫn nguyên: validation của fold này là test của fold khác; hai mức validation và test không so trực tiếp; 19 cấu hình nhiễu; 3 seed; không kiểm định; mọi lựa chọn dựa trên test sẽ không còn là kết quả test sạch.

## 6. Không hứa

Không hứa điểm tăng, không hứa cấu hình mới thắng mặc định, không có kiểm định; số chỉ mô tả.
