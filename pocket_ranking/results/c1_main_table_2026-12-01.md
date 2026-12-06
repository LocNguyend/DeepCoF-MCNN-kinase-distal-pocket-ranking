# Bang chinh giai doan C — pocket hit rate per-kinase (2026-12-01)

Ban sao nguyen van cua `pocket_ranking_out/c1_main_table_2026-12-01.md` tren server GPU
(`C:/jupyter/Luck/ATPbinding-botlz/boltz_e0`), sinh boi `pocket_ranking/tools/c1_pocket_ranking.py`
(sha256 cua goi da day len: ed03b1753e315cb5bb1a7a83cfc99a7abd011d9d2b4e80eb7045c4a140baa0bf).
Bang pocket chi tiet nam tren server: `pocket_ranking_out/c1_pockets_2026-12-01.tsv` (136.038 byte).

## Kiem tra truoc bang (phia nhan, khong dung diem model)

    44 protein co reference pocket; cau truc apo doc duoc: 44
    residue co toa do trung binh 583; chieu dai UniProt trung binh 583

    Phep kiem Q2.4 — reference pocket co lien thong ben trong o cac nguong:
       4.0 A: 72/119 = 60.5%
       5.0 A: 92/119 = 77.3%
       6.0 A: 102/119 = 85.7%
       8.0 A: 111/119 = 93.3%     <- nguong da khai bao truoc, dat muc 90%
      10.0 A: 114/119 = 95.8%

    Fragment co san cho moi protein (Q1): c0 3/3, c1 3/3; khong protein nao thieu.

Mau so: kinase co >=1 reference distal pocket khong thuoc T0 va co ATP pocket xac dinh = **43 kinase**.
Reference pocket dung: T1 58, T2 23, T3 33. Khoang trong ngoac la cluster bootstrap 1000 lan, seed 2026.
ATP pocket bi bo khoi danh sach ung vien theo Q4; hang goc cua no bao o bang cuoi.

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank (hang goc) | 0.070 [0.000–0.143] | 0.209 [0.081–0.314] | 0.233 [0.108–0.343] | 0.372 [0.216–0.512] | 11.0 |
| Probe-only c0 (max) | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.9 |
| Probe-only c1 (max) | 0.140 [0.026–0.246] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 1.8 |
| ESM2+Probe+MCNN [s2026] | 0.070 [0.000–0.171] | 0.093 [0.020–0.206] | 0.093 [0.020–0.206] | 0.093 [0.020–0.206] | 1.3 |
| ESM2+Probe+MCNN [s2027] | 0.070 [0.000–0.171] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 1.3 |
| ESM2+Probe+MCNN [s2028] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.2 |
| DeepCoF-MCNN [s2026] | 0.070 [0.000–0.171] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 1.2 |
| DeepCoF-MCNN [s2027] | 0.070 [0.000–0.171] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 1.3 |
| DeepCoF-MCNN [s2028] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.2 |

## Tang T1 (ke khe ATP) — 58 reference pocket tren 31 kinase

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.129 | 0.161 | 0.258 |
| Probe-only c0 (max) | 0.032 | 0.032 | 0.032 | 0.032 |
| Probe-only c1 (max) | 0.097 | 0.097 | 0.097 | 0.097 |
| ESM2+Probe+MCNN [s2026] | 0.065 | 0.065 | 0.065 | 0.065 |
| ESM2+Probe+MCNN [s2027] | 0.065 | 0.097 | 0.097 | 0.097 |
| ESM2+Probe+MCNN [s2028] | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2026] | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2027] | 0.065 | 0.097 | 0.097 | 0.097 |
| DeepCoF-MCNN [s2028] | 0.065 | 0.065 | 0.065 | 0.065 |

## Tang T2 (5-10 A) — 23 reference pocket tren 17 kinase

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.059 | 0.118 | 0.118 | 0.235 |
| Probe-only c0 (max) | 0.118 | 0.118 | 0.118 | 0.118 |
| Probe-only c1 (max) | 0.118 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2026] | 0.059 | 0.118 | 0.118 | 0.118 |
| ESM2+Probe+MCNN [s2027] | 0.059 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2028] | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2026] | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2027] | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2028] | 0.059 | 0.059 | 0.059 | 0.059 |

## Tang T3 (>=10 A) — 33 reference pocket tren 14 kinase

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.143 | 0.214 | 0.214 | 0.286 |
| Probe-only c0 (max) | 0.143 | 0.143 | 0.143 | 0.143 |
| Probe-only c1 (max) | 0.071 | 0.071 | 0.071 | 0.071 |
| ESM2+Probe+MCNN [s2026] | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2028] | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2026] | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2027] | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2028] | 0.000 | 0.000 | 0.000 | 0.000 |

## Do phu reference pocket (so pocket thu hoi duoc / tong 114)

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 3/114 | 10/114 | 11/114 | 17/114 |
| Probe-only c0 (max) | 5/114 | 5/114 | 5/114 | 5/114 |
| Probe-only c1 (max) | 6/114 | 7/114 | 7/114 | 7/114 |
| ESM2+Probe+MCNN [s2026] | 3/114 | 4/114 | 4/114 | 4/114 |
| ESM2+Probe+MCNN [s2027] | 3/114 | 6/114 | 6/114 | 6/114 |
| ESM2+Probe+MCNN [s2028] | 3/114 | 3/114 | 3/114 | 3/114 |
| DeepCoF-MCNN [s2026] | 3/114 | 4/114 | 4/114 | 4/114 |
| DeepCoF-MCNN [s2027] | 3/114 | 4/114 | 4/114 | 4/114 |
| DeepCoF-MCNN [s2028] | 3/114 | 3/114 | 3/114 | 3/114 |

## Hang goc cua ATP pocket (Q4)

| Phuong phap | Tim thay o bao nhieu kinase | Hang trung vi | Hang 1 |
|---|---:|---:|---:|
| P2Rank (hang goc) | 31/43 | 1.0 | 22 |
| Probe-only c0 (max) | 37/43 | 1.0 | 37 |
| Probe-only c1 (max) | 8/43 | 1.0 | 7 |
| ESM2+Probe+MCNN [s2026] | 0/43 | nan | 0 |
| ESM2+Probe+MCNN [s2027] | 1/43 | 1.0 | 1 |
| ESM2+Probe+MCNN [s2028] | 1/43 | 1.0 | 1 |
| DeepCoF-MCNN [s2026] | 2/43 | 1.0 | 2 |
| DeepCoF-MCNN [s2027] | 0/43 | nan | 0 |
| DeepCoF-MCNN [s2028] | 1/43 | 1.0 | 1 |

## Do ben (cung mau so, cung quy tac)

| Bien the | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| DeepCoF-MCNN [hat giong 40] | 0.070 [0.000–0.171] | 0.093 [0.020–0.200] | 0.093 [0.020–0.200] | 0.093 [0.020–0.200] |
| ESM2+Probe+MCNN [hat giong 40] | 0.070 [0.000–0.171] | 0.163 [0.071–0.289] | 0.163 [0.071–0.289] | 0.163 [0.071–0.289] |
| DeepCoF-MCNN [hat giong 100] | 0.070 [0.000–0.171] | 0.070 [0.000–0.171] | 0.070 [0.000–0.171] | 0.070 [0.000–0.171] |
| ESM2+Probe+MCNN [hat giong 100] | 0.070 [0.000–0.171] | 0.070 [0.000–0.171] | 0.070 [0.000–0.171] | 0.070 [0.000–0.171] |
| DeepCoF-MCNN [Jaccard 0.1] | 0.186 [0.087–0.316] | 0.256 [0.140–0.412] | 0.256 [0.140–0.412] | 0.256 [0.140–0.412] |
| DeepCoF-MCNN [Jaccard 0.5] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] |

Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).
Khong dung con so nao cua package giao su.

---

## Doc bang nay the nao (ghi them o may local, 2026-12-01)

**Diem chan nhat khong phai thu hang ma la cot "Ung vien/kinase".** Ba phuong phap co diem theo residue
chi sinh **1,2 den 1,8 pocket ung vien moi kinase** (probe-only c0 con 0,9), trong khi P2Rank sinh **11**.
Vi vay Top-3, Top-5 va Top-10 cua ba phuong phap do gan nhu bang Top-1: chung khong thuc su dua ra mot
**danh sach xep hang**, ma dua ra mot vung duy nhat. Quy tac Q2 da khai bao truoc (60 hat giong, lien ket
8 A, thanh phan lien thong >= 4 residue) khi ap len diem residue cua cac model cho ra mot khoi duy nhat,
vi diem cua chung tron ve khong gian va tap trung vao mot vung.

Hai he qua phai noi ro trong bai:

1. Cau hoi chinh cua giao su ("dat it nhat mot pocket co bang chung cau truc vao Top-3") **chi tra loi
   duoc cho P2Rank** o dang day du: Top-3 = 0,209 [0,081–0,314], Top-10 = 0,372 [0,216–0,512]. Voi ba
   phuong phap con lai, Top-3 gan nhu vo nghia vi mau so ung vien chua den 2.
2. O tang **T3 (xa khe ATP >= 10 A)**, ca ESM2+Probe+MCNN lan DeepCoF-MCNN deu **0,000 o moi cutoff**,
   con P2Rank dat 0,143 den 0,286. Day la ket qua phai bao nguyen van, khong lam nhe.

Phep kiem ATP pocket (Q4) noi them mot dieu: probe-only `c0` tim duoc khe ATP o **37/43** kinase, con hai
model MCNN chi **0–2/43**. Tuc tin hieu probe tho cua Boltz-2 chi dung khe ATP, con dau ra cua model da
hoc thi khong con nam o khe ATP — dung voi muc tieu huan luyen (nhan Type IV loai khe ATP), nhung cung
cho thay vung chung tap trung o mot cho khac va khong trung reference pocket.

Nguong Jaccard doi ket qua manh (0,1 -> Top-3 = 0,256; 0,5 -> 0,000), nen con so tuyet doi phu thuoc quy
tac khop; thu tu giua cac phuong phap thi khong doi.

---

## Chạy lại kiểm trên nhãn mới (2026-12-01)

Toàn bộ bảng trên được chạy lại sau R9 (`unknown-C`) và R10 (lọc chất lượng cấu trúc), để biết hai quy tắc đó có làm đổi bảng chính không.

Đường đi: `b1_reference_pockets.py` chạy lại trên nhãn mới cho ra `b1_pockets_2026-12-01_res3.tsv` giống bản cũ **từng ô một**; `b3_pack_inputs.py` (đã sửa để gộp cả `unknown-C` vào dòng `unk`) đóng gói thành `c0_inputs_2026-12-01_res3.tsv`; file này được dựng lại trên server từ dòng `ref`/`atp` cũ (giống hệt) cộng 44 dòng `unk` mới, và **đối chiếu hash khớp từng byte** với bản local (12.809 byte, hash32 `b3fd10ce`). Rồi chạy `c1_pocket_ranking.py` với input mới.

**Kết quả so từng dòng:**

| File | Số dòng khác |
|---|---|
| `c1_main_table` | **1** — chỉ dòng tiêu đề, vì hậu tố ngày khác |
| `c1_summary` | **1** — cũng chỉ dòng tiêu đề |
| `c1_pockets` (1.863 dòng) | **1** ô |

Ô duy nhất đổi: một predicted pocket của **P2Rank** khớp với `P04629_p2` (NTRK1), Jaccard **0,333 → 0,375**. Lý do: P4 bỏ residue `unknown` khỏi **cả hai** tập trước khi tính Jaccard, mà `unknown` giờ có thêm `unknown-C`, nên mẫu số nhỏ đi. Giá trị vẫn trên ngưỡng 0,25 nên pocket đó vẫn được tính là khớp, và **không một con số nào trong bảng chính đổi** — kể cả khoảng bootstrap, vì bootstrap có seed cố định.

Kết luận: **R9 và R10 không làm đổi bảng chính của giai đoạn C.** Bảng ở trên đứng nguyên.

---

**Đính chính (2026-12-01, sau khi chạy đủ các phép kiểm đã khai báo):** câu "thứ tự giữa các phương pháp thì không đổi" ở phần đọc bảng phía trên là **sai**; lúc viết chỉ một phương pháp được chạy ở ngưỡng 0,1 và 0,5. Xem phụ lục F của `05_rules_predicted_pocket_2026-12-01.md`. Câu cũ giữ nguyên làm bản ghi.
