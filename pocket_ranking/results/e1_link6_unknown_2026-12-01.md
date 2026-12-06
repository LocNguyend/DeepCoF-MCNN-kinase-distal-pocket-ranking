# E1 — phu luc G: pocket toan-unknown va nguong lien ket 6 A (2026-12-01_res3, chay 2026-12-02)

Ban sao cua `pocket_ranking_out/e1_link6_unknown_2026-12-01_res3.md` tren server GPU
(`C:/jupyter/Luck/ATPbinding-botlz/boltz_e0`, 11.245 byte), sinh boi
`pocket_ranking/tools/e1_link6_unknown.py` (11.753 byte, sha256
`781cc2921ce98999960cce1e9d2a850cb9c27404f6a7b8b85cdf7b5e3e802bfe`, khop tung byte hai ben).
Pham vi da chot truoc khi chay o phu luc G cua `05_rules_predicted_pocket_2026-12-01.md`.

Chi doc; nguong chinh cua bai van la 8 A (Q2.2). Jaccard 0,25, hat giong 60, tran 10,
bootstrap 1000 lan seed 2026 — khong doi.

## G1 — predicted pocket toan-unknown (bang da co, 8 A)

Nguon: `c1_pockets_2026-12-01_res3.tsv`, 1861 dong, 15 phuong phap.

| Phuong phap | pocket | toan-unknown | trong Top-3 | trong Top-10 | f_unk pocket hang 1 |
|---|---:|---:|---:|---:|---:|
| P2Rank (hang goc) | 473 | 44 | 9 | 27 | 0.269 |
| Probe-only c0 (max) | 40 | 9 | 9 | 9 | 0.305 |
| Probe-only c1 (max) | 77 | 14 | 12 | 14 | 0.112 |
| ESM2+Probe+MCNN [s2026] | 54 | 0 | 0 | 0 | 0.009 |
| ESM2+Probe+MCNN [s2027] | 55 | 0 | 0 | 0 | 0.019 |
| ESM2+Probe+MCNN [s2028] | 53 | 2 | 2 | 2 | 0.031 |
| DeepCoF-MCNN [s2026] | 52 | 0 | 0 | 0 | 0.024 |
| DeepCoF-MCNN [s2027] | 56 | 1 | 1 | 1 | 0.033 |
| DeepCoF-MCNN [s2028] | 50 | 1 | 1 | 1 | 0.026 |
| DeepCoF-MCNN [hat giong 40] | 57 | 0 | 0 | 0 | 0.034 |
| ESM2+Probe+MCNN [hat giong 40] | 59 | 0 | 0 | 0 | 0.012 |
| DeepCoF-MCNN [hat giong 100] | 45 | 0 | 0 | 0 | 0.024 |
| ESM2+Probe+MCNN [hat giong 100] | 52 | 0 | 0 | 0 | 0.023 |
| DeepCoF-MCNN [Jaccard 0.1] | 39 | 0 | 0 | 0 | 0.031 |
| DeepCoF-MCNN [Jaccard 0.5] | 54 | 0 | 0 | 0 | 0.028 |

### Top-k truoc va sau khi thi hanh P6 (loai pocket toan-unknown)

| Phuong phap | Top-1 truoc | Top-3 truoc | Top-5 truoc | Top-10 truoc | Top-1 sau | Top-3 sau | Top-5 sau | Top-10 sau | Ung vien truoc | Ung vien sau |
|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank (hang goc) | 0.070 | 0.209 | 0.233 | 0.372 | 0.070 | 0.209 | 0.256 | 0.372 | 11.0 | 10.0 |
| Probe-only c0 (max) | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.9 | 0.7 |
| Probe-only c1 (max) | 0.140 | 0.163 | 0.163 | 0.163 | 0.140 | 0.163 | 0.163 | 0.163 | 1.8 | 1.5 |
| ESM2+Probe+MCNN [s2026] | 0.070 | 0.093 | 0.093 | 0.093 | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 | 1.3 |
| ESM2+Probe+MCNN [s2027] | 0.070 | 0.140 | 0.140 | 0.140 | 0.070 | 0.140 | 0.140 | 0.140 | 1.3 | 1.3 |
| ESM2+Probe+MCNN [s2028] | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 1.2 | 1.2 |
| DeepCoF-MCNN [s2026] | 0.070 | 0.093 | 0.093 | 0.093 | 0.070 | 0.093 | 0.093 | 0.093 | 1.2 | 1.2 |
| DeepCoF-MCNN [s2027] | 0.070 | 0.093 | 0.093 | 0.093 | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 | 1.3 |
| DeepCoF-MCNN [s2028] | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 1.2 | 1.1 |
| DeepCoF-MCNN [hat giong 40] | 0.070 | 0.093 | 0.093 | 0.093 | 0.070 | 0.093 | 0.093 | 0.093 | 1.3 | 1.3 |
| ESM2+Probe+MCNN [hat giong 40] | 0.070 | 0.163 | 0.163 | 0.163 | 0.070 | 0.163 | 0.163 | 0.163 | 1.4 | 1.4 |
| DeepCoF-MCNN [hat giong 100] | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 1.0 | 1.0 |
| ESM2+Probe+MCNN [hat giong 100] | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 0.070 | 1.2 | 1.2 |
| DeepCoF-MCNN [Jaccard 0.1] | 0.186 | 0.256 | 0.256 | 0.256 | 0.186 | 0.256 | 0.256 | 0.256 | 0.9 | 0.9 |
| DeepCoF-MCNN [Jaccard 0.5] | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.3 | 1.3 |

Cot "truoc" tai dung dung tung chu so bang chinh `c1_main_table_2026-12-01_res3.md` (ke ca
ung vien/kinase), nen cach dem o day la cung mot phep dem voi `run_method`.

Tang T1/T2/T3 sau khi thi hanh P6:

| Phuong phap | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---|---|---|---|---|
| P2Rank (hang goc) | 0.129 | 0.118 | 0.214 | 0.258 | 0.235 | 0.286 |
| Probe-only c0 (max) | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only c1 (max) | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN [s2026] | 0.065 | 0.118 | 0.000 | 0.065 | 0.118 | 0.000 |
| ESM2+Probe+MCNN [s2027] | 0.097 | 0.176 | 0.000 | 0.097 | 0.176 | 0.000 |
| ESM2+Probe+MCNN [s2028] | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| DeepCoF-MCNN [s2026] | 0.065 | 0.118 | 0.000 | 0.065 | 0.118 | 0.000 |
| DeepCoF-MCNN [s2027] | 0.097 | 0.059 | 0.000 | 0.097 | 0.059 | 0.000 |
| DeepCoF-MCNN [s2028] | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| DeepCoF-MCNN [hat giong 40] | 0.065 | 0.118 | 0.000 | 0.065 | 0.118 | 0.000 |
| ESM2+Probe+MCNN [hat giong 40] | 0.161 | 0.118 | 0.000 | 0.161 | 0.118 | 0.000 |
| DeepCoF-MCNN [hat giong 100] | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN [hat giong 100] | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| DeepCoF-MCNN [Jaccard 0.1] | 0.226 | 0.176 | 0.071 | 0.226 | 0.176 | 0.071 |
| DeepCoF-MCNN [Jaccard 0.5] | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

## G2 — nguong lien ket 8 A (moc) so voi 6 A (do ben)

P2Rank khong qua buoc gom nen khong co o day. Khoang trong ngoac la cluster bootstrap.

| Phuong phap | Link | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---:|---|---|---|---|---:|
| Probe-only c0 (max) | 8 A | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.9 |
| Probe-only c0 (max) | 6 A | 0.163 [0.028–0.288] | 0.163 [0.028–0.288] | 0.163 [0.028–0.288] | 0.163 [0.028–0.288] | 1.2 |
| Probe-only c1 (max) | 8 A | 0.140 [0.026–0.246] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 1.8 |
| Probe-only c1 (max) | 6 A | 0.140 [0.026–0.246] | 0.186 [0.057–0.294] | 0.186 [0.057–0.294] | 0.186 [0.057–0.294] | 2.1 |
| ESM2+Probe+MCNN [s2026] | 8 A | 0.070 [0.000–0.171] | 0.093 [0.020–0.206] | 0.093 [0.020–0.206] | 0.093 [0.020–0.206] | 1.3 |
| ESM2+Probe+MCNN [s2026] | 6 A | 0.070 [0.000–0.171] | 0.116 [0.028–0.222] | 0.116 [0.028–0.222] | 0.116 [0.028–0.222] | 1.7 |
| ESM2+Probe+MCNN [s2027] | 8 A | 0.070 [0.000–0.171] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 1.3 |
| ESM2+Probe+MCNN [s2027] | 6 A | 0.070 [0.000–0.171] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 0.140 [0.048–0.286] | 2.0 |
| ESM2+Probe+MCNN [s2028] | 8 A | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.2 |
| ESM2+Probe+MCNN [s2028] | 6 A | 0.070 [0.000–0.143] | 0.116 [0.026–0.200] | 0.116 [0.026–0.200] | 0.116 [0.026–0.200] | 2.0 |
| DeepCoF-MCNN [s2026] | 8 A | 0.070 [0.000–0.171] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 1.2 |
| DeepCoF-MCNN [s2026] | 6 A | 0.070 [0.000–0.171] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 0.093 [0.020–0.209] | 1.7 |
| DeepCoF-MCNN [s2027] | 8 A | 0.070 [0.000–0.171] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 1.3 |
| DeepCoF-MCNN [s2027] | 6 A | 0.070 [0.000–0.171] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 0.093 [0.020–0.205] | 1.9 |
| DeepCoF-MCNN [s2028] | 8 A | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.2 |
| DeepCoF-MCNN [s2028] | 6 A | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 0.070 [0.000–0.143] | 1.7 |

### Tang T1

| Phuong phap | Link | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---:|---|---|---|---|
| Probe-only c0 (max) | 8 A | 0.032 | 0.032 | 0.032 | 0.032 |
| Probe-only c0 (max) | 6 A | 0.097 | 0.097 | 0.097 | 0.097 |
| Probe-only c1 (max) | 8 A | 0.097 | 0.097 | 0.097 | 0.097 |
| Probe-only c1 (max) | 6 A | 0.097 | 0.129 | 0.129 | 0.129 |
| ESM2+Probe+MCNN [s2026] | 8 A | 0.065 | 0.065 | 0.065 | 0.065 |
| ESM2+Probe+MCNN [s2026] | 6 A | 0.065 | 0.129 | 0.129 | 0.129 |
| ESM2+Probe+MCNN [s2027] | 8 A | 0.065 | 0.097 | 0.097 | 0.097 |
| ESM2+Probe+MCNN [s2027] | 6 A | 0.065 | 0.097 | 0.097 | 0.097 |
| ESM2+Probe+MCNN [s2028] | 8 A | 0.065 | 0.065 | 0.065 | 0.065 |
| ESM2+Probe+MCNN [s2028] | 6 A | 0.065 | 0.129 | 0.129 | 0.129 |
| DeepCoF-MCNN [s2026] | 8 A | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2026] | 6 A | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2027] | 8 A | 0.065 | 0.097 | 0.097 | 0.097 |
| DeepCoF-MCNN [s2027] | 6 A | 0.065 | 0.097 | 0.097 | 0.097 |
| DeepCoF-MCNN [s2028] | 8 A | 0.065 | 0.065 | 0.065 | 0.065 |
| DeepCoF-MCNN [s2028] | 6 A | 0.065 | 0.065 | 0.065 | 0.065 |

### Tang T2

| Phuong phap | Link | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---:|---|---|---|---|
| Probe-only c0 (max) | 8 A | 0.118 | 0.118 | 0.118 | 0.118 |
| Probe-only c0 (max) | 6 A | 0.118 | 0.118 | 0.118 | 0.118 |
| Probe-only c1 (max) | 8 A | 0.118 | 0.176 | 0.176 | 0.176 |
| Probe-only c1 (max) | 6 A | 0.118 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2026] | 8 A | 0.059 | 0.118 | 0.118 | 0.118 |
| ESM2+Probe+MCNN [s2026] | 6 A | 0.059 | 0.059 | 0.059 | 0.059 |
| ESM2+Probe+MCNN [s2027] | 8 A | 0.059 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2027] | 6 A | 0.059 | 0.176 | 0.176 | 0.176 |
| ESM2+Probe+MCNN [s2028] | 8 A | 0.059 | 0.059 | 0.059 | 0.059 |
| ESM2+Probe+MCNN [s2028] | 6 A | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2026] | 8 A | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2026] | 6 A | 0.059 | 0.118 | 0.118 | 0.118 |
| DeepCoF-MCNN [s2027] | 8 A | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2027] | 6 A | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2028] | 8 A | 0.059 | 0.059 | 0.059 | 0.059 |
| DeepCoF-MCNN [s2028] | 6 A | 0.059 | 0.059 | 0.059 | 0.059 |

### Tang T3

| Phuong phap | Link | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---:|---|---|---|---|
| Probe-only c0 (max) | 8 A | 0.143 | 0.143 | 0.143 | 0.143 |
| Probe-only c0 (max) | 6 A | 0.143 | 0.143 | 0.143 | 0.143 |
| Probe-only c1 (max) | 8 A | 0.071 | 0.071 | 0.071 | 0.071 |
| Probe-only c1 (max) | 6 A | 0.071 | 0.071 | 0.071 | 0.071 |
| ESM2+Probe+MCNN [s2026] | 8 A | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2026] | 6 A | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | 8 A | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2027] | 6 A | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2028] | 8 A | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN [s2028] | 6 A | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2026] | 8 A | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2026] | 6 A | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2027] | 8 A | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2027] | 6 A | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2028] | 8 A | 0.000 | 0.000 | 0.000 | 0.000 |
| DeepCoF-MCNN [s2028] | 6 A | 0.000 | 0.000 | 0.000 | 0.000 |

### G1 ap lai o 6 A

| Phuong phap | pocket | toan-unknown | trong Top-3 | Top-3 truoc | Top-3 sau | Ung vien sau |
|---|---:|---:|---:|---|---|---:|
| Probe-only c0 (max) | 51 | 12 | 12 | 0.163 | 0.163 | 0.9 |
| Probe-only c1 (max) | 89 | 19 | 14 | 0.186 | 0.186 | 1.7 |
| ESM2+Probe+MCNN [s2026] | 71 | 2 | 1 | 0.116 | 0.116 | 1.6 |
| ESM2+Probe+MCNN [s2027] | 84 | 2 | 1 | 0.140 | 0.140 | 2.0 |
| ESM2+Probe+MCNN [s2028] | 85 | 2 | 1 | 0.116 | 0.116 | 2.0 |
| DeepCoF-MCNN [s2026] | 73 | 1 | 1 | 0.093 | 0.093 | 1.7 |
| DeepCoF-MCNN [s2027] | 82 | 0 | 0 | 0.093 | 0.093 | 1.9 |
| DeepCoF-MCNN [s2028] | 71 | 1 | 1 | 0.070 | 0.070 | 1.6 |

Khong tuyen bo thang thua giua DeepCoF-MCNN va ESM2+Probe+MCNN tren tap nay (Q5).
Nguong chinh cua bai van la 8 A; 6 A chi la mot dong do ben (phu luc G2).
