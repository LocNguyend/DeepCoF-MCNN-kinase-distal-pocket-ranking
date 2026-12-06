# Quy tắc: tập test độc lập từ các protein dài (viết 2026-12-02, TRƯỚC khi dựng đặc trưng và trước khi chạy bất kỳ model nào)

Chưa có điểm, đặc trưng Boltz-2 hay kết quả nào của tập này khi viết file. Các số dưới đây là số của bảng Kincore, của UniProt và của phép tính cửa sổ.

## 1. Mục đích

Giáo sư muốn một test set mới để xem model chỉ dùng probe có xếp hạng pocket tốt hơn DeepCoF-MCNN hay không (`00_recommend_giao_su_2026-12-01.md`, B7 và F3). Anh Lộc chọn nguồn: các protein của bảng Kincore đã bị loại vì chuỗi dài (1.161–1.711 residue) ở bài chính. Chúng chưa vào fold nào và chưa từng có mặt khi huấn luyện.

## 2. Các protein

- T1. Sáu protein: EGFR (P00533), ALK (Q9UM73), IGF1R (P08069), GAK (O14976), BMP2K (Q9NSY1), CDC42BPB (Q9Y5S2). Tiêu chí: không liên kết với bất kỳ protein nào trong 58 protein của bài (identity ≥ 0,30 và coverage ≥ 0,8 trên cả hai chuỗi, file `dataset_v2/mmseqs_hits_fullrule_117.tsv`) và có ít nhất một positive giống thuốc.
- T2. Bốn protein còn lại của mười protein không vào tập chính: ABL2 và TYK2-12 liên kết với ABL1 (0,54) và JAK2-2 (0,38) nên không độc lập; MET và DAPK1 không có ligand giống thuốc nên không dựng được pocket tham chiếu. Bài ghi bốn protein này là không dùng, kèm lý do.
- T3. Giữa sáu protein không có hai protein liên kết với nhau (đã kiểm: không có liên kết nào giữa các protein dài). Mỗi protein tính là một cụm.

## 3. Cắt miền (do chuỗi dài, Boltz-2 không chạy nổi trên GPU 16 GB)

- C1. Cửa sổ 560 residue liên tục của chuỗi UniProt. Tâm cửa sổ là trung điểm của đoạn nhỏ nhất chứa miền "Protein kinase" của UniProt (đọc 2026-12-02 từ rest.uniprot.org) và mọi residue positive của bảng Kincore; đầu cửa sổ làm tròn, kẹp trong [1, độ dài − 559].
- C2. Cửa sổ tính từ các số trên, không từ điểm số nào:

| Protein | Độ dài | Miền Protein kinase | Đoạn chứa miền và positive | Cửa sổ |
|---|---:|---|---|---|
| EGFR | 1.210 | 712–979 | 712–1015 | 584–1143 |
| ALK | 1.620 | 1116–1392 | 1096–1392 | 964–1523 |
| IGF1R | 1.367 | 999–1274 | 999–1274 | 808–1367 |
| GAK | 1.311 | 40–314 | 40–314 | 1–560 |
| BMP2K | 1.161 | 51–316 | 51–334 | 1–560 |
| CDC42BPB | 1.711 | 76–342 (kèm miền AGC-kinase C-terminal 343–413) | 76–413 | 1–560 |

- C3. Toàn bộ đầu vào của model là chuỗi đã cắt: embedding ESM-2 650M của chuỗi cắt (560 < 1.022 nên không dùng cửa sổ trượt), apo và probe Boltz-2 của chuỗi cắt, đặc trưng G và Q như bài. Chỉ các residue trong cửa sổ được chấm và được tính trong nhãn; residue ngoài cửa sổ không có điểm và không vào mẫu số.
- C4. Vị trí trong file kết quả viết theo số UniProt (vị trí trong cửa sổ + đầu cửa sổ − 1). Cấu trúc apo của chuỗi cắt được đánh số lại theo UniProt khi đọc.
- C5. Đây là khác biệt so với 58 protein (chuỗi đầy đủ) và phải được nêu trong bài. Phần đầu và cuối của chuỗi cắt không có ngữ cảnh của chuỗi đầy đủ, nên điểm ở hai đầu cửa sổ chịu một sai khác không đo được ở đây.

## 4. Nhãn và pocket tham chiếu

- L1. Nhãn năm trạng thái theo đúng R1–R10 của `02_rules_label_2026-12-01.md` và pocket tham chiếu theo P1–P3 và A2 của `04_rules_pocket_2026-12-01.md` (cùng ngưỡng 4,0 Å, Jaccard 0,5, đồng thuận khe ATP 25%, tầng T0–T3, cùng bộ lọc cấu trúc và cùng hậu tố `res3` như bảng pocket chính; bộ lọc cụ thể đọc lại từ `b1_reference_pockets.py` khi dựng, không viết lại ở đây). Dựng bằng bản sao của các script A1 và B1 chỉ khác tập protein; hai bản sao có self-test dựng lại các số của 58 protein khi cho tập 58.
- L2. Nhãn dựng cho cả chuỗi đầy đủ rồi mới cắt theo cửa sổ. Một pocket tham chiếu chỉ tính khi toàn bộ residue của nó nằm trong cửa sổ; pocket bị cắt giữa chừng ghi ra, không dùng.
- L3. Mẫu số của endpoint chính: các pocket tham chiếu distal không thuộc T0 của sáu protein, như A4. Số pocket và số kinase ghi trước khi chạy model, trong file kết quả của L1.

## 5. Model và cách chấm

- M1. Model: DeepCoF-MCNN và ESM2+Probe+MCNN, hai model của bảng chính, đúng cấu hình và ba seed 2026, 2027, 2028. Baseline: P2Rank trên apo của Boltz-2 (cách của bảng chính), probe-only fragments alone (c0) và với ADP (c1).
- M2. Không có checkpoint được lưu (huấn luyện chạy lại từ đầu mỗi lần, quyết định theo seed). Điểm của protein mới là trung bình điểm của năm model theo fold, mỗi model là model của một fold huấn luyện trên các cụm khác (như cách AURKA mutant được chấm ở `e0_train_typeIV_h.py`, nhưng trên cả năm fold). Trung bình tính theo seed; ba seed báo riêng.
- M3. Bản sao trainer có thêm tùy chọn chấm theo cả năm fold nằm cạnh bản cũ, không sửa bản cũ. Self-test của bản sao: với một protein trong 58 và `--extra-parent` bằng chính nó, điểm bằng điểm của bài.
- M4. Control chuỗi: chạy lại toàn bộ chuỗi (embedding, apo, fragments) cho một protein trong 58 có độ dài ≤ 560 và so với điểm đã lưu, như control 2 của ca AURKA.

## 6. Endpoint

- E1. Top-1, Top-3, Top-5, Top-10 hit rate theo pocket, Jaccard ≥ 0,25, trên các kinase của L3, đúng như bảng chính.
- E2. Cách gom ứng viên khai báo trước: single linkage 8 Å (quy tắc chính của bài) và density peaks 8 Å (phụ lục H), cả hai chạy và cả hai báo. Cách gom chính của tập này là density peaks, vì ở bảng chính quy tắc cũ cho khoảng một ứng viên mỗi kinase và giới hạn việc đánh giá; single linkage báo cạnh đó.
- E3. Báo từng kinase và từng seed; mean ± SD qua ba seed; số kinase là sáu (hoặc ít hơn nếu L2 hoặc L3 loại bớt), nên không có khoảng bootstrap theo cụm và không có kiểm định. Không tuyên bố thắng thua giữa hai model (Q5 giữ nguyên).
- E4. Tầng T1, T2, T3 báo riêng nếu tầng nào có ít nhất một pocket; tầng không có pocket ghi "không có".

## 7. Dự đoán ghi trước

- P-a. Với single linkage 8 Å cả hai model cho khoảng một ứng viên mỗi kinase (như bảng chính 1,1–1,2) và với density peaks khoảng 3 đến 6.
- P-b. Top-3 của hai model không khác P2Rank một cách có thể kết luận với sáu kinase; không có kết luận về thứ tự hai model (E3).
- P-c. Điểm ở hai đầu cửa sổ không có xu hướng cao hơn phần còn lại; không kiểm bằng gì ngoài bảng mô tả vị trí của top-10 residue.

Nếu một dự đoán sai, ghi nguyên văn vào mục 9 và báo trong bài.

## 8. Thứ tự việc làm

1. Dựng nhãn và pocket tham chiếu cho sáu protein (CPU, L1 và L2). Đây là bước đầu tiên và không cần GPU.
2. Dựng đặc trưng cho sáu chuỗi cắt (ESM-2, Boltz-2 apo, G, Q) trên server; chỉ chạy GPU sau khi bước 1 xong và có OK của anh Lộc.
3. Chấm theo M2, tính theo E1–E4, chạy control M4.
4. Đưa vào bài như một tập test độc lập riêng (bảng riêng, không trộn với 43 kinase), kèm mô tả cắt miền ở Methods và mục hạn chế.

## 9. Kết quả

### 9a. Bước 1: nhãn và pocket tham chiếu (2026-12-02, CPU, trước khi có bất kỳ đặc trưng hay điểm nào)

Dựng bằng `tools/a1_long6.py`, `a2_long6.py`, `a3_long6.py`, `b1_long6.py`, sinh từ A1, A2, A3, B1 bởi `tools/long6_make.py` (chỉ đổi tập protein, qua `tools/long6_common.py`; file gốc không bị sửa). Kết quả ghi ở `results_long6/six/`. Thứ tự: b1 (nhãn tạm chỉ để xác định pocket ATP) → a3 → a1 (bản `pdbfull_res3`) → b1 bản `_res3`. Tự kiểm `tools/long6_check58.py` ở chế độ 58 dựng lại **từng byte** `b1_pockets_2026-12-01_res3.tsv`, `b1_copies_2026-12-01_res3.tsv`, `a1_label_states_2026-12-01_pdbfull_res3.tsv`, và 27 dòng của a3 cho 16 entry đầu (a3 chỉ kiểm bằng `--limit 150`, không chạy hết bản 58).

Nhãn năm trạng thái trong cửa sổ (tổng sáu protein 3.360 residue): 83 positive, 26 unknown-A, 1.326 unknown-B, 1 unknown-C, 1.924 negative.

| Protein | Cửa sổ | Positive | unknown-A | unknown-B | unknown-C | Negative |
|---|---|---:|---:|---:|---:|---:|
| GAK | 1–560 | 12 | 0 | 255 | 0 | 293 |
| EGFR | 584–1143 | 29 | 19 | 127 | 1 | 384 |
| IGF1R | 808–1367 | 14 | 0 | 268 | 0 | 278 |
| BMP2K | 1–560 | 7 | 0 | 254 | 0 | 299 |
| ALK | 964–1523 | 19 | 7 | 258 | 0 | 276 |
| CDC42BPB | 1–560 | 2 | 0 | 164 | 0 | 394 |

unknown-B của GAK, BMP2K, IGF1R, ALK, CDC42BPB là chặn trên: với năm protein này chỉ có 1 đến 3 entry trong thư mục (các entry Kincore), vì entry PDB của chúng chưa được tải thêm như EGFR (291 entry), nên phần lớn residue chưa resolve có thể thực ra đã resolve ở các entry PDB chưa tải. Đây là giới hạn đã nêu ở R4 (shortcut của A1).

Pocket tham chiếu distal (`ref_distal`, 9 pocket gốc) và mẫu số của endpoint chính theo A4 (distal không thuộc T0, đo được):

| Kinase | Pocket | Tầng | Số residue | Số bản sao | Ghi chú |
|---|---|---|---:|---:|---|
| GAK | p2 | T1 | 12 | 1 | |
| EGFR | p5 | T2 | 4 | 1 | |
| EGFR | p6 | T1 | 8 | 1 | |
| EGFR | p7 | T3 | 7 | 1 | |
| BMP2K | p2 | T3 | 7 | 1 | |
| ALK | p4 | T3 | 9 | 1 | |
| ALK | p5 | T1 | 10 | 1 | |
| CDC42BPB | p2 | T3 | 2 | 2 | |
| IGF1R | p2 | không đo được | 14 | 4 | **IGF1R bị loại khỏi bảng Top-k** |

- **Mẫu số của endpoint chính: 8 pocket trên 5 kinase** (T1 ba pocket, T2 một, T3 bốn; riêng T2 và T3 là 5 pocket trên 4 kinase). Mọi pocket nằm trọn trong cửa sổ (L2 không loại pocket nào).
- **IGF1R bị loại theo P2:** Kincore chỉ có một entry của IGF1R, mang ligand Allosteric, không có nucleotide hay ligand lớp ATP, nên không xác định được pocket ATP và không tính được tầng. Đây là hậu quả của quy tắc P2 đã khai báo trước, không phải lựa chọn mới. IGF1R vẫn được chấm ở mức residue (14 positive), nhưng không vào bảng pocket.
- Sáu trong tám pocket chỉ có một bản sao ligand (một entry). CDC42BPB p2 chỉ có 2 residue, nên khớp Jaccard ≥ 0,25 với một ứng viên có ít nhất 4 residue là khó; kết quả của kinase này cần đọc kèm điều đó.
- Điều này làm giảm hơn nữa sức của tập test: với 8 pocket trên 5 kinase, không có kết luận về thứ tự hai model (E3).

### 9a-2. Dựng lại sau khi tải entry Kincore còn thiếu (2026-12-04, CPU; thay 9a cho mọi bước sau)

Anh Lộc cho phép tải ngày 2026-12-04. `tools/d12_fetch_kincore_six.py` lấy mọi pdb id của sáu accession trong `Human_..._All.tab` của Kincore chưa có ở `structures/` hay `structures_mut/` (bỏ ba mã AlphaFold "AF-…"): 102 entry (ALK 61, IGF1R 26, GAK 6, CDC42BPB 5, BMP2K 4; EGFR không thiếu entry PDB nào), tải từ files.rcsb.org, 102 ok, 14,0 MB, ghi vào `dataset_v2/structures_mut/` và thêm 102 dòng cuối `structures_mut_manifest.tsv` (dòng cũ giữ nguyên; bản trước ở `results_long6/structures_mut_manifest_before_d12.tsv`). Số 108 nêu trước đó đếm cả các mã AlphaFold và cách đếm khác, số đúng là 102. `tools/d12_a4_new.py` thêm chất lượng (R10) của 102 entry vào bản sao a4 trong `results_long6/six/` (101 đạt ≤ 3 Å); file a4 đã công bố không bị sửa. Chạy lại đúng thứ tự của 9a với cùng nhãn tạm; kết quả cũ giữ ở `results_long6/six_before_d12/`. Sau khi tải, `tools/long6_check58.py` vẫn dựng lại từng byte các file của 58 protein (`results_long6/check58_after_d12.log`).

Nhãn trong cửa sổ: 83 positive, 26 unknown-A, 1.264 unknown-B, 1 unknown-C, 1.986 negative. Positive và unknown-A không đổi (entry mới không mang ligand Type3 hay Allosteric, b1 đã assert điều này). unknown-B giảm 62 residue, tất cả chuyển sang negative.

| Protein | Số entry phủ (trước → sau) | Positive | unknown-A | unknown-B (trước → sau) | unknown-C | Negative (trước → sau) |
|---|---|---:|---:|---|---:|---|
| GAK | 1 → 7 | 12 | 0 | 255 → 247 | 0 | 293 → 301 |
| EGFR | 291 → 291 | 29 | 19 | 127 → 127 | 1 | 384 → 384 |
| IGF1R | 1 → 26 | 14 | 0 | 268 → 246 | 0 | 278 → 300 |
| BMP2K | 1 → 5 | 7 | 0 | 254 → 254 | 0 | 299 → 299 |
| ALK | 3 → 62 | 19 | 7 | 258 → 238 | 0 | 276 → 296 |
| CDC42BPB | 1 → 5 | 2 | 0 | 164 → 152 | 0 | 394 → 406 |

unknown-B vẫn là chặn trên cho năm protein ngoài EGFR: chỉ entry có trong bảng Kincore được tải, không phải mọi entry PDB của accession như EGFR.

Pocket ATP nay xác định được ở cả sáu protein và lớn hơn (GAK 14 → 23 residue, BMP2K 14 → 24, ALK 19 → 38, CDC42BPB 13 → 20, IGF1R mới 47 residue từ 64 bản sao), nên tầng của hai pocket đổi. Mẫu số của endpoint chính theo A4:

| Kinase | Pocket | Tầng (trước → sau) | Số residue | Số bản sao |
|---|---|---|---:|---:|
| GAK | p2 | T1 | 12 | 1 |
| EGFR | p5 | T2 | 4 | 1 |
| EGFR | p6 | T1 | 8 | 1 |
| EGFR | p7 | T3 | 7 | 1 |
| BMP2K | p2 | T3 | 7 | 1 |
| ALK | p4 | T3 | 9 | 1 |
| ALK | p5 | T1 | 10 | 1 |
| CDC42BPB | p2 | T3 → **T2** | 2 | 2 |
| IGF1R | p3 (trước là p2) | không đo được → **T1** | 14 | 4 |

- **Mẫu số: 9 pocket trên 6 kinase** (T1 bốn, T2 hai, T3 ba; riêng T2 và T3 là 5 pocket trên 4 kinase). Mọi pocket vẫn nằm trọn trong cửa sổ (IGF1R p3: residue 1090–1273, cửa sổ 808–1367).
- IGF1R vào lại bảng Top-k theo đúng P2: pocket ATP nay xác định từ bản sao ligand lớp ATP của các entry mới. Đây là cùng quy tắc, chỉ thêm dữ liệu.
- Bảy trong chín pocket chỉ có một bản sao ligand. Với 9 pocket trên 6 kinase, vẫn không có kết luận về thứ tự hai model (E3).
- Ngoài mẫu số: ALK p2 (unknown_pocket) đổi T2 → T3, ALK có thêm p6 (`atp_site_other`, T1); không pocket nào trong hai loại này vào endpoint.

### 9b. Kết quả chấm model (2026-12-04, server, sau khi mục 9a-2 và mọi dự đoán ở mục 7 đã ghi)

Đã chạy đúng các bước của mục 8: ESM-2, Boltz-2 apo và fragment cho sáu chuỗi cắt và `O14965_WT` (seed 2026, msa rỗng, một mẫu), trainer `e0_train_typeIV_h6.py` ba seed cho mỗi model với `--extra-all-folds` (điểm là trung bình sigmoid của năm model fold; arm `long6-<arm>` nên file đã công bố không bị ghi), P2Rank 2.5.1 (profile alphafold, `-visualizations 0`) trên apo đã đánh số lại theo UniProt, rồi `long6_eval.py` qua `d7.run_all` (V0, split "seq") và `e2.make_pockets_dp`. Mẫu số do `long6_eval.py` kiểm bằng assert: 6 kinase, 9 pocket (T1 4, T2 2, T3 3), đúng như 9a-2. Toàn văn: `results_long6/long6_eval/long6_report.md`, `long6_counts.tsv`, `long6_controls_M4_2026-12-04.txt`.

**Cách gom chính của tập này, density peaks 8 Å** (mean ± SD ba seed; mẫu số 9 pocket, Top-k tính theo pocket):

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên/kinase |
|---|---|---|---|---|---|
| P2Rank (hạng gốc) | 0,000 | 0,000 | 0,167 | 0,167 | 9,0 |
| Probe-only c0 | 0,167 | 0,167 | 0,167 | 0,167 | 1,3 |
| Probe-only c1 | 0,000 | 0,000 | 0,000 | 0,000 | 2,3 |
| ESM2+Probe+MCNN | 0,278 ± 0,096 | 0,278 ± 0,096 | 0,278 ± 0,096 | 0,278 ± 0,096 | 4,6 ± 0,3 |
| DeepCoF-MCNN | 0,222 ± 0,096 | 0,389 ± 0,192 | 0,444 ± 0,255 | 0,444 ± 0,255 | 4,6 ± 1,1 |

**Single linkage 8 Å** (quy tắc chính của bài): ESM2+Probe+MCNN 0,056 ± 0,096 và DeepCoF-MCNN 0,111 ± 0,096 ở mọi k (tức 0 hoặc 1 trên 9 pocket mỗi seed), 1,0 ứng viên mỗi kinase; P2Rank 0,000 ở Top-3 và 0,167 ở Top-5; c0 và c1 0,000.

- Theo tầng (density peaks): T1 (4 pocket) cả hai model Top-3 0,250, DeepCoF-MCNN lên 0,500 ± 0,250 ở Top-5; T2 (2 pocket) Top-3 0,333 ± 0,289 (ESM2+Probe+MCNN) và 0,667 ± 0,577 (DeepCoF-MCNN); **T3 (3 pocket) bằng 0 ở cả hai model, cả hai cách gom, mọi k**.
- Theo kinase (Top-3, density peaks): GAK trúng ở cả sáu lượt chạy; CDC42BPB trúng ở hai trong ba seed của mỗi model (ESM2+Probe+MCNN s2026 và s2027, DeepCoF-MCNN s2026 và s2028); EGFR trúng ở DeepCoF-MCNN s2026 và s2028 (p5 hạng 3 và 2, p6 hạng 4); ALK, IGF1R, BMP2K không trúng ở lượt nào (ALK p5 chỉ DeepCoF-MCNN s2026, hạng 4, ngoài Top-3). P2Rank chỉ khớp IGF1R p3 ở hạng 5.
- Số pocket khớp mỗi lượt rất nhỏ (từ 1 đến 4 trong 9), nên chênh lệch giữa hai model (một hay hai pocket) nằm trong dao động giữa các seed; không có kết luận về thứ tự hai model (E3). Phần lớn các lượt trúng đến từ hai pocket: GAK p2 và CDC42BPB p2, mà CDC42BPB p2 chỉ có 2 residue.

**Đối chiếu với dự đoán ở mục 7:**

- **P-a đúng.** Single linkage: 1,000 ± 0,000 ứng viên mỗi kinase ở cả hai model. Density peaks: 4,556 ± 0,347 (ESM2+Probe+MCNN) và 4,611 ± 1,110 (DeepCoF-MCNN), trong khoảng 3 đến 6.
- **P-b không bị bác, nhưng cần đọc kỹ.** Không chạy kiểm định, không khoảng bootstrap. Về số, cả hai model cao hơn P2Rank ở Top-3 (0,278 và 0,389 so với 0,000 trên 9 pocket), nhưng mức này là 2 đến 4 pocket, và P2Rank khớp IGF1R p3 ở hạng 5, pocket mà không lượt nào của hai model khớp. Bài chỉ được viết là "không có kết luận", không được viết là model hơn P2Rank.
- **P-c đúng.** Không residue nào trong top-10 của sáu lượt chạy (0/60 mỗi lượt) nằm trong 25 vị trí đầu hoặc cuối cửa sổ; tỉ lệ kỳ vọng nếu điểm không phụ thuộc vị trí là 0,089. Dự đoán đúng, nhưng 0/60 còn cho thấy điểm tránh hai đầu cửa sổ hơn mức ngẫu nhiên; ghi như quan sát, không giải thích.

**Control M4 (`O14965_WT` chạy lại qua toàn chuỗi).** Đặc trưng ESM-2, G, Q, S, zeta khớp tuyệt đối (chênh lệch lớn nhất 0). Điểm fold 2 chạy lại so với điểm out-of-fold đã lưu: năm trong sáu arm khớp tuyệt đối; **arm ESM2+Probe+MCNN seed 2026 (`ESM2-MCNN+Q-p0.3`) lệch tối đa 0,058** (Jaccard Top-10 1,000, Top-20 0,905, Top-50 0,923). Chưa tìm ra nguyên nhân (nghi file đã công bố của arm này được chạy ở phiên bản khác hoặc không tất định của GPU). Hệ quả: điểm của arm Q seed 2026 trên sáu protein mới có thể khác nhẹ so với một lần chạy lại; không đổi kết luận nào ở trên, vì Top-10 residue của control giữ nguyên.

**Giới hạn phải nói trong bài:** chín pocket trên sáu kinase, bảy trong chín chỉ một bản sao ligand; cửa sổ 560 cắt cấu trúc đầy đủ (C5); unknown-B là cận trên cho năm protein (chỉ tải entry được Kincore liệt kê); điểm là trung bình năm model fold chứ không phải out-of-fold như bảng chính, nên không so thẳng số với bảng chính.

**Việc làm khác quy tắc.** Lệnh chạy dùng ba file batch trên server (`long6_run.bat`, `long6_run2.bat`, `long6_run3.bat`; lần chạy `run2` thất bại ở P2Rank vì sai `JAVA_HOME` và `long6_eval.py` dừng vì thiếu file P2Rank, `run3` chạy lại P2Rank và chấm; không có số liệu nào của lần dừng được dùng). Không sửa file đã công bố.
