# Đề xuất làm gọn các bảng supplementary (nháp, 2026-12-08)

Nguồn: `manuscript/supplementary.md` (chỉ đọc, không sửa). Mọi số trong các bảng dưới đây chép nguyên từ file đó; không số nào mới. Phiên manuscript-qa quyết định có áp dụng không và sửa file.

## Điều học được từ bảng của giáo sư Ou (thư mục Drive `OuLab_Kinase_NonATP_Redesign_2026`)

1. Một bảng trả lời một câu hỏi; tiêu đề một dòng.
2. Tên cột ngắn, một cột một đại lượng một đơn vị.
3. Các bảng kết quả dùng chung một khuôn cột (method, split, Top-1/3/5/10, AUROC...), thêm một cột nói chế độ chia.
4. Ngay dưới bảng có một câu kết luận cho người đọc.
5. Bảng dài chỉ in mẫu, phần đầy đủ để file CSV riêng.
6. Chứng cứ chia theo tầng, mỗi tầng bảng riêng.

## Quy tắc áp dụng cho bảng của mình

- Tiêu đề tối đa khoảng 15 từ; quy tắc chi tiết (cách tính, ngưỡng) xuống một dòng "Note" nhỏ.
- Dưới mỗi bảng một câu "Bảng này cho thấy" với số đọc từ chính bảng.
- Không mã hoá nhiều giá trị trong một ô (như `0001 / 0111`).
- Không để cột có giá trị không đổi (như cột "Grouping = Mean-shift").
- Bảng rộng quá 7 cột: chuyển dạng dài hoặc tách đôi.
- Giữ số thứ tự S1 đến S6 và dùng hậu tố A/B khi tách (như "Table 2A" của manuscript) để khỏi đánh lại số tham chiếu.

## Bảng từng cái

### S1 (7 cột xuống 5)

Bỏ cột "Grouping" (luôn là Mean-shift). Cột cuối "Reference pocket matched by a candidate" chuyển xuống CSV hoặc ghi chú, vì chỉ trả lời câu hỏi phụ. Kiểm trước khi bỏ: văn bản có trích cột này không.

**Table S1. The second pocket of AURKA among the candidates of each method.**

| Method | Seed | Candidates | Highest Jaccard index with the second pocket | Rank of that candidate |
|---|---|---:|---:|---:|
| P2Rank | – | 9 | 0.00 | – |
| Probe-only, fragments alone (c0) | – | 2 | 0.33 | 1 |
| Probe-only, with ADP (c1) | – | 2 | 0.26 | 1 |
| ESM2+Probe+MCNN | 2026 | 3 | 0.20 | 1 |
| ESM2+Probe+MCNN | 2027 | 4 | 0.20 | 2 |
| ESM2+Probe+MCNN | 2028 | 3 | 0.14 | 2 |
| DeepCoF-MCNN | 2026 | 4 | 0.26 | 1 |
| DeepCoF-MCNN | 2027 | 5 | 0.14 | 1 |
| DeepCoF-MCNN | 2028 | 4 | 0.33 | 1 |

Note: mean-shift; unknown residues removed from both sets; a candidate is matched to one reference pocket only; the rank is that of the candidate with the highest Jaccard index.
Câu dưới bảng: the candidate that best matches the second pocket is rank 1 in all three seeds of DeepCoF-MCNN and in one or two of three for ESM2+Probe+MCNN (rank 1, 2, 2).

### S2 (11 cột xuống hai bảng 6 và 7 cột)

Ba tập (132 run, 129 run, 21 mẫu co-folding) và hai câu hỏi khác nhau đang nằm chung một bảng.

**Table S2A. Share of the ADP footprint that lies in the ATP core.**

| Set | Runs or samples | Share ≥ 0.3 | Share ≥ 0.5 | Share ≥ 0.7 | Median share |
|---|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 126 | 124 | 108 | 0.93 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 125 | 123 | 107 | 0.93 |
| Co-folding of AURKA, seven ligands, condition c1 | 21 | 19 | 19 | 18 | 0.93 |

**Table S2B. Contact of the fragments and of the ligands with the ADP.**

| Set | Proteins with ≥ 2 of 3 fragments | Median coverage of the core | Fragment within 4 Å of ADP | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 41 of 44 | 0.74 | 150 of 396 samples | 89 of 132 | -0.11 |
| Probe runs, 43 kinases | 41 of 43 | 0.74 | 146 of 387 samples | 89 of 129 | -0.13 |
| Co-folding of AURKA | – | 0.79 | 1 of 21 samples (ligand) | – | – |

Note: footprint of the ADP = residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis.
Câu dưới S2A: in 124 of 132 probe runs at least half of the ADP footprint lies in the ATP core (median share 0.93).
Hình S6 (histogram) đã vẽ đúng phần S2A.

### S3 (giữ nguyên, 4 cột)

Chỉ rút tiêu đề: "Reference pockets matched among the three and the ten highest-ranked candidates (of 114)." Câu dưới bảng: DeepCoF-MCNN 16.7 at Top-3 and 21.7 at Top-10, P2Rank 10.0 and 17.0.

### S4 (một ô mã hoá bốn chữ số xuống dạng dài 6 cột)

**Table S4. Hits on AURKA with the Boltz-2 structure and with the experimental structure 4J8N.**

| Method | Structure | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---:|---:|---:|---:|
| P2Rank | Boltz-2 | 0 | 0 | 0 | 1 |
| P2Rank | 4J8N | 0 | 1 | 1 | 1 |
| Probe-only, fragments alone (c0) | Boltz-2 | 1 | 1 | 1 | 1 |
| Probe-only, fragments alone (c0) | 4J8N | 1 | 1 | 1 | 1 |
| Probe-only, with ADP (c1) | Boltz-2 | 1 | 1 | 1 | 1 |
| Probe-only, with ADP (c1) | 4J8N | 1 | 1 | 1 | 1 |
| ESM2+Probe+MCNN | Boltz-2 | 2 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |
| ESM2+Probe+MCNN | 4J8N | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |
| DeepCoF-MCNN | Boltz-2 | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |
| DeepCoF-MCNN | 4J8N | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |

Note: one kinase; mean-shift; 4J8N is the T287D form; 1 = hit, 0 = no hit for the methods without seeds; for the two models the number of the three training seeds that hit.
Câu dưới bảng: DeepCoF-MCNN hits at every k on both structures in all three seeds, and P2Rank hits at Top-3 only on 4J8N.

### S5 (8 cột xuống 5 cột, 8 dòng; chuyển vị)

**Table S5. Hit rate of the two models at four widths σ of mean-shift.**

| Setting | DeepCoF-MCNN Top-3 | DeepCoF-MCNN Top-10 | ESM2+Probe+MCNN Top-3 | ESM2+Probe+MCNN Top-10 |
|---|---:|---:|---:|---:|
| σ = 3 Å, hard | 0.256 | 0.341 | 0.178 | 0.287 |
| σ = 3 Å, τ = 0.3 | 0.271 | 0.380 | 0.186 | 0.302 |
| σ = 4 Å, hard | 0.310 | 0.395 | 0.209 | 0.318 |
| σ = 4 Å, τ = 0.3 | 0.326 | 0.403 | 0.202 | 0.326 |
| σ = 5 Å, hard | 0.287 | 0.310 | 0.186 | 0.209 |
| σ = 5 Å, τ = 0.3 | 0.279 | 0.318 | 0.194 | 0.217 |
| σ = 6 Å, hard | 0.186 | 0.202 | 0.163 | 0.163 |
| σ = 6 Å, τ = 0.3 | 0.163 | 0.178 | 0.171 | 0.171 |

Note: 43 kinases, 114 reference pockets; mean over three training seeds; sequence-cluster split; hard = hard assignment.
Câu dưới bảng: DeepCoF-MCNN has its highest Top-3 and Top-10 at σ = 4 Å with τ = 0.3 (0.326 and 0.403) and falls to 0.163 (Top-3) at σ = 6 Å. Hình S7 vẽ đúng bảng này.
Không viết câu chung cho cả hai mô hình: ESM2+Probe+MCNN có Top-3 cao nhất ở σ = 4 Å hard (0.209), Top-10 cao nhất ở σ = 4 Å τ = 0.3 (0.326).

### S6, S7, S8 (ba bảng 7 + 7 + 9 cột xuống một bảng 19 dòng, 5 cột)

Hình S3 đã vẽ 19 cấu hình này. Một bảng 19 dòng thay cho ba bảng; ba thước đo test còn lại của S6 và S7 (macro AUPR over proteins, micro AUPR, AUROC) cùng cột Parameters của 8 dòng ở độ rộng nhỏ không có trong S8, nên chuyển xuống CSV (nếu Table 4 hay đoạn nào của Mục 3.4 trích chúng thì giữ S6 và S7 như cũ và chỉ bỏ S8).

**Table S6. The 19 settings of the multi-scale block of DeepCoF-MCNN.**

| Windows | Block width | Validation AUPR | Macro AUPR over clusters |
|---|---:|---|---|
| 4, 8 | 1,280 | 0.1224 ± 0.0024 | 0.1355 ± 0.0017 |
| 2, 4, 8 | 1,280 | 0.1180 ± 0.0022 | 0.1384 ± 0.0103 |
| 4, 8, 16 (default) | 1,280 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 |
| 8, 16, 32 | 1,280 | 0.1164 ± 0.0019 | 0.1350 ± 0.0052 |
| 16, 32, 64 | 1,280 | 0.1162 ± 0.0016 | 0.1400 ± 0.0082 |
| 4, 8, 16, 32 | 1,280 | 0.1153 ± 0.0024 | 0.1401 ± 0.0047 |
| 4, 8, 16, 32, 64 | 1,280 | 0.1176 ± 0.0030 | 0.1360 ± 0.0084 |
| 4, 8 | 64 | 0.0875 ± 0.0021 | 0.1002 ± 0.0052 |
| 4, 8 | 128 | 0.0850 ± 0.0058 | 0.1067 ± 0.0048 |
| 4, 8 | 256 | 0.0917 ± 0.0014 | 0.1108 ± 0.0106 |
| 4, 8, 16 | 64 | 0.0828 ± 0.0032 | 0.1061 ± 0.0022 |
| 4, 8, 16 | 128 | 0.0832 ± 0.0053 | 0.1031 ± 0.0028 |
| 4, 8, 16 | 256 | 0.0862 ± 0.0027 | 0.1116 ± 0.0065 |
| 4, 8, 16, 32 | 64 | 0.0815 ± 0.0039 | 0.1070 ± 0.0041 |
| 4, 8, 16, 32 | 128 | 0.0812 ± 0.0019 | 0.1056 ± 0.0015 |
| 4, 8, 16, 32 | 256 | 0.0902 ± 0.0012 | 0.1100 ± 0.0125 |
| 4, 8, 16, 32, 64 | 64 | 0.0867 ± 0.0049 | 0.1044 ± 0.0075 |
| 4, 8, 16, 32, 64 | 128 | 0.0826 ± 0.0020 | 0.1105 ± 0.0062 |
| 4, 8, 16, 32, 64 | 256 | 0.0905 ± 0.0083 | 0.1049 ± 0.0079 |

Note: mean ± standard deviation over three training seeds; the width of 1,280 is the width of the ESM-2 embedding; the other test measures and the parameter counts are in the CSV.
Câu dưới bảng: the width of 1,280 has the highest validation AUPR and macro AUPR over clusters in each of the four sets of windows run at every width (0.1153 to 0.1224 against 0.0812 to 0.0917 for validation AUPR).

## Đoạn văn dưới bảng (S6 đến S8)

Các đoạn văn hiện tại dài (đoạn S6 có hơn 150 từ, nhiều dải số của hình S1 và S2). Đề xuất: giữ hai câu nói điều bảng cho thấy, đưa dải recall/precision vào chú thích hình S1 và S2 hoặc bỏ.

## Việc phải kiểm trước khi áp dụng

- Văn bản chính và Mục 3.4 có trích cột đã bỏ không (Reference pocket matched ở S1; ba thước đo test ở S6 và S7; Parameters ở S6 và S7).
- Bảng 4 trích "four test measures of Table 4": giữ nguyên nếu S6/S7 còn.
- Hình S3 (macro AUPR theo seed) và Hình S7 đã vẽ phần S6 và S5; có thể ghi "see Figure S3" trong chú thích.
- Việc đánh lại số hình đang chờ manuscript-qa; đề xuất này không đổi số bảng ngoài việc bỏ S7 và S8.

## Kết quả kiểm trích dẫn của manuscript-qa (2026-12-08, chưa sửa gì trong manuscript)

Làm được: S5 chuyển vị (văn bản chỉ trích "Table S5" cho độ nhạy σ/τ); S4 dạng dài (dựng lại được cả ba chỗ trích); S1 bỏ cột Grouping; S2 tách A/B (phải sửa câu ở §3.2 trích "89 trong 132 cặp, trung vị 0,11" thành S2A hoặc S2B).
Không làm: S1 phải giữ cột "Reference pocket matched" (Mục 4 và chú thích Figure 3 dùng "pocket 3", "7: p6 0.30" từ cột đó). S6, S7, S8 giữ nguyên: Mục 3.4 trích macro AUPR theo cụm, AUROC, "four test measures of Table 4", cột Parameters, và các dải số của S8 ("twelve settings ... 0.0812 to 0.0917"). Bảng gộp 19 dòng chỉ làm được nếu giữ validation AUPR, macro AUPR theo cụm, AUROC, Parameters và sửa câu "Supplementary Tables S6 to S8".
Cách áp dụng: bảng sinh bởi `manuscript/checks/s1_make_tables.py` rồi bị đánh lại số; cần Lộc đồng ý trước khi sửa.
