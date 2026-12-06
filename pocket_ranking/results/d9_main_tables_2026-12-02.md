# D9 — phụ lục I: bảng chính của bốn lần chạy (2026-12-02)

Trích phần bảng chính (Top-k và ứng viên/kinase, bỏ khoảng bootstrap) từ `pocket_ranking_out/d9_U1`, `d9_U2`, `d9_U1_clean`, `d9_U2_clean`
trên server GPU; mỗi thư mục có `c1_main_table_2026-12-01_res3.md` (5.734 byte; hash32 lần lượt `2875d04d`, `c1223173`, `eebd535f`, `dd0a209f`).
`d9_summary.txt` trên server: 1.030 byte, hash32 `f6a5f7a0`. Sinh bởi `pocket_ranking/tools/d9_unknown_ac.py` (4.478 byte, hash32 `8f3638d8`).
U1 và U2 định nghĩa ở phụ lục I của `05_rules_predicted_pocket_2026-12-01.md`.

## d9_U1

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank (hang goc) | 0.070 | 0.209 | 0.256 | 0.372 | 10.0 |
| Probe-only c0 (max) | 0.116 | 0.116 | 0.116 | 0.116 | 0.7 |
| Probe-only c1 (max) | 0.140 | 0.163 | 0.163 | 0.163 | 1.5 |
| ESM2+Probe+MCNN [s2026] | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 |
| ESM2+Probe+MCNN [s2027] | 0.070 | 0.140 | 0.140 | 0.140 | 1.3 |
| ESM2+Probe+MCNN [s2028] | 0.070 | 0.070 | 0.070 | 0.070 | 1.2 |
| DeepCoF-MCNN [s2026] | 0.047 | 0.070 | 0.070 | 0.070 | 1.2 |
| DeepCoF-MCNN [s2027] | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 |
| DeepCoF-MCNN [s2028] | 0.070 | 0.070 | 0.070 | 0.070 | 1.2 |

## d9_U2

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank (hang goc) | 0.070 | 0.209 | 0.256 | 0.372 | 10.0 |
| Probe-only c0 (max) | 0.116 | 0.116 | 0.116 | 0.116 | 0.7 |
| Probe-only c1 (max) | 0.140 | 0.163 | 0.163 | 0.163 | 1.5 |
| ESM2+Probe+MCNN [s2026] | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 |
| ESM2+Probe+MCNN [s2027] | 0.070 | 0.140 | 0.140 | 0.140 | 1.3 |
| ESM2+Probe+MCNN [s2028] | 0.070 | 0.070 | 0.070 | 0.070 | 1.2 |
| DeepCoF-MCNN [s2026] | 0.047 | 0.070 | 0.070 | 0.070 | 1.2 |
| DeepCoF-MCNN [s2027] | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 |
| DeepCoF-MCNN [s2028] | 0.070 | 0.070 | 0.070 | 0.070 | 1.1 |

## d9_U1_clean

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank (hang goc) | 0.070 | 0.209 | 0.256 | 0.372 | 10.0 |
| Probe-only c0 (max) | 0.116 | 0.116 | 0.116 | 0.116 | 0.7 |
| Probe-only c1 (max) | 0.140 | 0.163 | 0.163 | 0.163 | 1.5 |
| ESM2+Probe+MCNN [s2026] | 0.000 | 0.023 | 0.023 | 0.023 | 1.1 |
| ESM2+Probe+MCNN [s2027] | 0.047 | 0.070 | 0.070 | 0.070 | 1.2 |
| ESM2+Probe+MCNN [s2028] | 0.047 | 0.070 | 0.070 | 0.070 | 1.1 |
| DeepCoF-MCNN [s2026] | 0.023 | 0.047 | 0.047 | 0.047 | 1.2 |
| DeepCoF-MCNN [s2027] | 0.023 | 0.023 | 0.023 | 0.023 | 1.2 |
| DeepCoF-MCNN [s2028] | 0.023 | 0.047 | 0.047 | 0.047 | 1.2 |

## d9_U2_clean

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank (hang goc) | 0.070 | 0.209 | 0.256 | 0.372 | 10.0 |
| Probe-only c0 (max) | 0.116 | 0.116 | 0.116 | 0.116 | 0.7 |
| Probe-only c1 (max) | 0.140 | 0.163 | 0.163 | 0.163 | 1.5 |
| ESM2+Probe+MCNN [s2026] | 0.000 | 0.023 | 0.023 | 0.023 | 1.1 |
| ESM2+Probe+MCNN [s2027] | 0.047 | 0.070 | 0.070 | 0.070 | 1.2 |
| ESM2+Probe+MCNN [s2028] | 0.047 | 0.070 | 0.070 | 0.070 | 1.1 |
| DeepCoF-MCNN [s2026] | 0.023 | 0.047 | 0.047 | 0.047 | 1.1 |
| DeepCoF-MCNN [s2027] | 0.023 | 0.023 | 0.023 | 0.023 | 1.2 |
| DeepCoF-MCNN [s2028] | 0.023 | 0.047 | 0.047 | 0.047 | 1.2 |

## Pocket du doan co chua residue A hoac C (d9_summary.txt tren server, lan chay U1 va U2 giong nhau)

- P2Rank (hang goc): 431 pockets, 32 with A or C residues
- Probe-only c0 (max): 31 pockets, 4 with A or C residues
- Probe-only c1 (max): 64 pockets, 8 with A or C residues
- ESM2+Probe+MCNN [s2026]: 54 pockets, 3 with A or C residues
- DeepCoF-MCNN [s2026]: 52 pockets, 4 with A or C residues

## Residue unknown trong reference pocket (dem tai cho tu `results/c0_inputs_2026-12-01_res3.tsv`, 2026-12-02)

119 reference pocket co tong 1.049 residue, trong do 7 residue la unknown, nam o 4 pocket.
