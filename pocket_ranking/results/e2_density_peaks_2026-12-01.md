# E2 — phu luc H: gom pocket bang density peaks (2026-12-01_res3, chay 2026-12-02)

Ban sao cua `pocket_ranking_out/e2_density_peaks_2026-12-01_res3.md` tren server GPU
(`C:/jupyter/Luck/ATPbinding-botlz/boltz_e0`), sinh boi `pocket_ranking/tools/e2_density_peaks.py`
(8.226 byte, sha256 `785b4e3248be79b06a21fa933d0210426d8e7041f1552d39ed836ef670cd80a8`,
khop tung byte hai ben; selftest qua).

Nguong 8 A, hat giong 60, MINPOCK 4, tran 10, trung binh 5, Jaccard 0,25, bootstrap 1000 seed 2026
— khong doi. Doi dung mot thu: buoc gan residue vao cum. Code da thi hanh P6 (sua G4).
**Cach gom chinh cua bai van la Q2 (single-linkage 8 A); day la mot dong do ben.**

| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase | Cuc dai/kinase |
|---|---|---|---|---|---|---:|---:|
| Probe-only c0 (max) | Q2 single-linkage | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.7 | - |
| Probe-only c0 (max) | H density peaks | 0.209 [0.077–0.338] | 0.233 [0.077–0.386] | 0.233 [0.077–0.386] | 0.233 [0.077–0.386] | 1.6 | 4.9 |
| Probe-only c1 (max) | Q2 single-linkage | 0.140 [0.026–0.246] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 1.5 | - |
| Probe-only c1 (max) | H density peaks | 0.186 [0.081–0.294] | 0.256 [0.132–0.372] | 0.256 [0.132–0.372] | 0.256 [0.132–0.372] | 2.5 | 4.9 |
| ESM2+Probe+MCNN [s2026] | Q2 single-linkage | 0.070 [0.000–0.171] | 0.093 [0.020–0.206] | 0.093 [0.020–0.206] | 0.093 [0.020–0.206] | 1.3 | - |
| ESM2+Probe+MCNN [s2026] | H density peaks | 0.093 [0.020–0.216] | 0.186 [0.083–0.302] | 0.279 [0.132–0.400] | 0.302 [0.154–0.429] | 4.6 | 8.7 |
| ESM2+Probe+MCNN [s2027] | Q2 single-linkage | 0.070 [0.000–0.171] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 1.3 | - |
| ESM2+Probe+MCNN [s2027] | H density peaks | 0.116 [0.035–0.257] | 0.233 [0.119–0.353] | 0.279 [0.162–0.412] | 0.279 [0.162–0.412] | 4.7 | 7.8 |
| ESM2+Probe+MCNN [s2028] | Q2 single-linkage | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.2 | - |
| ESM2+Probe+MCNN [s2028] | H density peaks | 0.093 [0.023–0.171] | 0.326 [0.171–0.441] | 0.349 [0.176–0.480] | 0.349 [0.176–0.480] | 4.5 | 7.7 |
| DeepCoF-MCNN [s2026] | Q2 single-linkage | 0.070 [0.000–0.171] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 1.2 | - |
| DeepCoF-MCNN [s2026] | H density peaks | 0.093 [0.020–0.205] | 0.186 [0.086–0.314] | 0.233 [0.119–0.382] | 0.233 [0.119–0.382] | 4.7 | 9.6 |
| DeepCoF-MCNN [s2027] | Q2 single-linkage | 0.070 [0.000–0.171] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 1.3 | - |
| DeepCoF-MCNN [s2027] | H density peaks | 0.116 [0.029–0.222] | 0.256 [0.140–0.381] | 0.279 [0.163–0.417] | 0.279 [0.163–0.417] | 4.9 | 9.2 |
| DeepCoF-MCNN [s2028] | Q2 single-linkage | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.1 | - |
| DeepCoF-MCNN [s2028] | H density peaks | 0.093 [0.023–0.186] | 0.256 [0.140–0.382] | 0.302 [0.163–0.429] | 0.326 [0.189–0.458] | 5.0 | 9.7 |

## Tang T1

| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|---|
| Probe-only c0 (max) | Q2 single-linkage | 0.032 | 0.032 | 0.032 | 0.032 |
| Probe-only c0 (max) | H density peaks | 0.161 | 0.194 | 0.194 | 0.194 |
| Probe-only c1 (max) | Q2 single-linkage | 0.097 | 0.097 | 0.097 | 0.097 |
| Probe-only c1 (max) | H density peaks | 0.161 | 0.226 | 0.258 | 0.258 |
| ESM2+Probe+MCNN [s2026] | Q2 single-linkage | 0.065 | 0.065 | 0.065 | 0.065 |
| ESM2+Probe+MCNN [s2026] | H density peaks | 0.097 | 0.194 | 0.323 | 0.323 |
| ESM2+Probe+MCNN [s2027] | Q2 single-linkage | 0.065 | 0.097 | 0.097 | 0.097 |
| ESM2+Probe+MCNN [s2027] | H density peaks | 0.097 | 0.226 | 0.258 | 0.258 |
| ESM2+Probe+MCNN [s2028] | Q2 single-linkage | 0.065 | 0.065 | 0.065 | 0.065 |
| ESM2+Probe+MCNN [s2028] | H density peaks | 0.097 | 0.323 | 0.323 | 0.323 |
| DeepCoF-MCNN [s2026] | Q2 single-linkage | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2026] | H density peaks | 0.097 | 0.194 | 0.258 | 0.258 |
| DeepCoF-MCNN [s2027] | Q2 single-linkage | 0.065 | 0.097 | 0.097 | 0.097 |
| DeepCoF-MCNN [s2027] | H density peaks | 0.129 | 0.323 | 0.355 | 0.355 |
| DeepCoF-MCNN [s2028] | Q2 single-linkage | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2028] | H density peaks | 0.097 | 0.323 | 0.355 | 0.387 |

## Tang T2

| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|---|
| Probe-only c0 (max) | Q2 single-linkage | 0.118 | 0.118 | 0.118 | 0.118 |
| Probe-only c0 (max) | H density peaks | 0.118 | 0.118 | 0.118 | 0.118 |
| Probe-only c1 (max) | Q2 single-linkage | 0.118 | 0.176 | 0.176 | 0.176 |
| Probe-only c1 (max) | H density peaks | 0.118 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2026] | Q2 single-linkage | 0.059 | 0.118 | 0.118 | 0.118 |
| ESM2+Probe+MCNN [s2026] | H density peaks | 0.059 | 0.118 | 0.118 | 0.176 |
| ESM2+Probe+MCNN [s2027] | Q2 single-linkage | 0.059 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2027] | H density peaks | 0.118 | 0.118 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2028] | Q2 single-linkage | 0.059 | 0.059 | 0.059 | 0.059 |
| ESM2+Probe+MCNN [s2028] | H density peaks | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2026] | Q2 single-linkage | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2026] | H density peaks | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2027] | Q2 single-linkage | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2027] | H density peaks | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2028] | Q2 single-linkage | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2028] | H density peaks | 0.059 | 0.059 | 0.059 | 0.059 |

## Tang T3

| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|---|
| Probe-only c0 (max) | Q2 single-linkage | 0.143 | 0.143 | 0.143 | 0.143 |
| Probe-only c0 (max) | H density peaks | 0.143 | 0.143 | 0.143 | 0.143 |
| Probe-only c1 (max) | Q2 single-linkage | 0.071 | 0.071 | 0.071 | 0.071 |
| Probe-only c1 (max) | H density peaks | 0.071 | 0.071 | 0.071 | 0.071 |
| ESM2+Probe+MCNN [s2026] | Q2 single-linkage | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2026] | H density peaks | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | Q2 single-linkage | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | H density peaks | 0.000 | 0.071 | 0.071 | 0.071 |
| ESM2+Probe+MCNN [s2028] | Q2 single-linkage | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2028] | H density peaks | 0.000 | 0.143 | 0.214 | 0.214 |
| DeepCoF-MCNN [s2026] | Q2 single-linkage | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2026] | H density peaks | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2027] | Q2 single-linkage | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2027] | H density peaks | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2028] | Q2 single-linkage | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2028] | H density peaks | 0.000 | 0.000 | 0.071 | 0.071 |

## Do phu reference pocket (so pocket thu hoi duoc / tong)

| Phuong phap | Cach gom | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|---|
| Probe-only c0 (max) | Q2 single-linkage | 5/114 | 5/114 | 5/114 | 5/114 |
| Probe-only c0 (max) | H density peaks | 9/114 | 10/114 | 10/114 | 10/114 |
| Probe-only c1 (max) | Q2 single-linkage | 6/114 | 7/114 | 7/114 | 7/114 |
| Probe-only c1 (max) | H density peaks | 8/114 | 11/114 | 12/114 | 12/114 |
| ESM2+Probe+MCNN [s2026] | Q2 single-linkage | 3/114 | 4/114 | 4/114 | 4/114 |
| ESM2+Probe+MCNN [s2026] | H density peaks | 4/114 | 9/114 | 13/114 | 14/114 |
| ESM2+Probe+MCNN [s2027] | Q2 single-linkage | 3/114 | 6/114 | 6/114 | 6/114 |
| ESM2+Probe+MCNN [s2027] | H density peaks | 5/114 | 11/114 | 13/114 | 13/114 |
| ESM2+Probe+MCNN [s2028] | Q2 single-linkage | 3/114 | 3/114 | 3/114 | 3/114 |
| ESM2+Probe+MCNN [s2028] | H density peaks | 4/114 | 14/114 | 15/114 | 15/114 |
| DeepCoF-MCNN [s2026] | Q2 single-linkage | 3/114 | 4/114 | 4/114 | 4/114 |
| DeepCoF-MCNN [s2026] | H density peaks | 4/114 | 8/114 | 10/114 | 10/114 |
| DeepCoF-MCNN [s2027] | Q2 single-linkage | 3/114 | 4/114 | 4/114 | 4/114 |
| DeepCoF-MCNN [s2027] | H density peaks | 5/114 | 11/114 | 12/114 | 12/114 |
| DeepCoF-MCNN [s2028] | Q2 single-linkage | 3/114 | 3/114 | 3/114 | 3/114 |
| DeepCoF-MCNN [s2028] | H density peaks | 4/114 | 11/114 | 15/114 | 16/114 |

Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).
Cach gom chinh cua bai khong doi (phu luc H4).
