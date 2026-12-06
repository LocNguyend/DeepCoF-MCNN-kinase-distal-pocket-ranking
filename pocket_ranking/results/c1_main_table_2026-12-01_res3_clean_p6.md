# Bang chinh giai doan C — pocket hit rate per-kinase (2026-12-01_res3)

Mau so: kinase co >=1 reference distal pocket khong thuoc T0 va co ATP pocket xac dinh = **43 kinase**. Reference pocket dung: T1 58, T2 23, T3 33. Khoang trong ngoac la cluster bootstrap 1000 lan, seed 2026.

ATP pocket bi bo khoi danh sach ung vien theo Q4; hang goc cua no bao o bang cuoi.

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank (hang goc) | 0.070 [0.000–0.143] | 0.209 [0.081–0.314] | 0.256 [0.128–0.368] | 0.372 [0.216–0.512] | 10.0 |
| Probe-only c0 (max) | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.7 |
| Probe-only c1 (max) | 0.140 [0.026–0.246] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 1.5 |
| ESM2+Probe+MCNN [s2026] | 0.000 [0.000–0.000] | 0.023 [0.000–0.083] | 0.023 [0.000–0.083] | 0.023 [0.000–0.083] | 1.1 |
| ESM2+Probe+MCNN [s2027] | 0.047 [0.000–0.135] | 0.070 [0.000–0.167] | 0.070 [0.000–0.167] | 0.070 [0.000–0.167] | 1.2 |
| ESM2+Probe+MCNN [s2028] | 0.070 [0.000–0.171] | 0.093 [0.020–0.200] | 0.093 [0.020–0.200] | 0.093 [0.020–0.200] | 1.1 |
| DeepCoF-MCNN [s2026] | 0.023 [0.000–0.055] | 0.047 [0.000–0.109] | 0.047 [0.000–0.109] | 0.047 [0.000–0.109] | 1.1 |
| DeepCoF-MCNN [s2027] | 0.023 [0.000–0.055] | 0.023 [0.000–0.055] | 0.023 [0.000–0.055] | 0.023 [0.000–0.055] | 1.2 |
| DeepCoF-MCNN [s2028] | 0.023 [0.000–0.086] | 0.047 [0.000–0.105] | 0.047 [0.000–0.105] | 0.047 [0.000–0.105] | 1.2 |

## Tang T1 (ke khe ATP) — 58 reference pocket tren 31 kinase

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.129 | 0.194 | 0.258 |
| Probe-only c0 (max) | 0.032 | 0.032 | 0.032 | 0.032 |
| Probe-only c1 (max) | 0.097 | 0.097 | 0.097 | 0.097 |
| ESM2+Probe+MCNN [s2026] | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | 0.065 | 0.065 | 0.065 | 0.065 |
| ESM2+Probe+MCNN [s2028] | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2026] | 0.032 | 0.032 | 0.032 | 0.032 |
| DeepCoF-MCNN [s2027] | 0.000 | 0.032 | 0.032 | 0.032 |
| DeepCoF-MCNN [s2028] | 0.032 | 0.032 | 0.032 | 0.032 |

## Tang T2 (5-10 A) — 23 reference pocket tren 17 kinase

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.059 | 0.118 | 0.118 | 0.235 |
| Probe-only c0 (max) | 0.118 | 0.118 | 0.118 | 0.118 |
| Probe-only c1 (max) | 0.118 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2026] | 0.000 | 0.059 | 0.059 | 0.059 |
| ESM2+Probe+MCNN [s2027] | 0.000 | 0.059 | 0.059 | 0.059 |
| ESM2+Probe+MCNN [s2028] | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2026] | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2027] | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2028] | 0.000 | 0.000 | 0.000 | 0.000 |

## Tang T3 (>=10 A) — 33 reference pocket tren 14 kinase

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.143 | 0.214 | 0.214 | 0.286 |
| Probe-only c0 (max) | 0.143 | 0.143 | 0.143 | 0.143 |
| Probe-only c1 (max) | 0.071 | 0.071 | 0.071 | 0.071 |
| ESM2+Probe+MCNN [s2026] | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2028] | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2026] | 0.000 | 0.071 | 0.071 | 0.071 |
| DeepCoF-MCNN [s2027] | 0.071 | 0.071 | 0.071 | 0.071 |
| DeepCoF-MCNN [s2028] | 0.000 | 0.071 | 0.071 | 0.071 |

## Do phu reference pocket (so pocket thu hoi duoc / tong)

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 3/114 | 10/114 | 12/114 | 17/114 |
| Probe-only c0 (max) | 5/114 | 5/114 | 5/114 | 5/114 |
| Probe-only c1 (max) | 6/114 | 7/114 | 7/114 | 7/114 |
| ESM2+Probe+MCNN [s2026] | 0/114 | 1/114 | 1/114 | 1/114 |
| ESM2+Probe+MCNN [s2027] | 2/114 | 3/114 | 3/114 | 3/114 |
| ESM2+Probe+MCNN [s2028] | 3/114 | 4/114 | 4/114 | 4/114 |
| DeepCoF-MCNN [s2026] | 1/114 | 2/114 | 2/114 | 2/114 |
| DeepCoF-MCNN [s2027] | 1/114 | 2/114 | 2/114 | 2/114 |
| DeepCoF-MCNN [s2028] | 1/114 | 2/114 | 2/114 | 2/114 |

## Hang goc cua ATP pocket (Q4)

| Phuong phap | Tim thay o bao nhieu kinase | Hang trung vi | Hang 1 |
|---|---:|---:|---:|
| P2Rank (hang goc) | 31/43 | 1.0 | 22 |
| Probe-only c0 (max) | 37/43 | 1.0 | 37 |
| Probe-only c1 (max) | 8/43 | 1.0 | 7 |
| ESM2+Probe+MCNN [s2026] | 1/43 | 1.0 | 1 |
| ESM2+Probe+MCNN [s2027] | 0/43 | nan | 0 |
| ESM2+Probe+MCNN [s2028] | 0/43 | nan | 0 |
| DeepCoF-MCNN [s2026] | 1/43 | 1.0 | 1 |
| DeepCoF-MCNN [s2027] | 0/43 | nan | 0 |
| DeepCoF-MCNN [s2028] | 0/43 | nan | 0 |

## Do ben (cung mau so, cung quy tac)

| Bien the | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| DeepCoF-MCNN [hat giong 40] | 0.023 [0.000–0.055] | 0.047 [0.000–0.102] | 0.047 [0.000–0.102] | 0.047 [0.000–0.102] |
| ESM2+Probe+MCNN [hat giong 40] | 0.000 [0.000–0.000] | 0.047 [0.000–0.136] | 0.047 [0.000–0.136] | 0.047 [0.000–0.136] |
| DeepCoF-MCNN [hat giong 100] | 0.023 [0.000–0.055] | 0.023 [0.000–0.055] | 0.023 [0.000–0.055] | 0.023 [0.000–0.055] |
| ESM2+Probe+MCNN [hat giong 100] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] |
| DeepCoF-MCNN [Jaccard 0.1] | 0.163 [0.054–0.262] | 0.186 [0.054–0.308] | 0.186 [0.054–0.308] | 0.186 [0.054–0.308] |
| DeepCoF-MCNN [Jaccard 0.5] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] | 0.000 [0.000–0.000] |

Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).
Khong dung con so nao cua package giao su.
