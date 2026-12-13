# F1 - kiem ro ri cua split va cua tap external (2026-12-09)

Quy tac: Phu luc K cua `28_rules_fixed_split_70_15_15_2026-12-09.md`. Smith-Waterman cua `b5_clusters.sw` (xap xi MMseqs2), MMseqs2 la file da co cua du an.

## (a) Chuoi day du, MMseqs2 (identity >= 0,30, coverage >= 0,8 hai chieu), file da co: 126 dong, 24 cap cung vai tro, **0 cap khac vai tro**

## (b) Cap khac vai tro theo Smith-Waterman: so cap / tong cap kiem

| nhom | domain >= 0,30 | domain >= 0,40 | domain >= 0,50 | chuoi day du identity >= 0,30 va coverage >= 0,8 | chuoi day du identity >= 0,30 (khong coverage, >= 150 cot) |
|---|---|---|---|---|---|
| test - train/validation | 83/259 | 7/259 | 0/259 | 1/259 | 74/259 |
| validation - train | 60/186 | 10/186 | 0/186 | 0/186 | 54/186 |
| external - train/validation/test | 56/264 | 12/264 | 0/264 | 0/264 | 53/264 |

Cap domain >= 0,50 tren >= 150 cot khac vai tro (tieu chi tao split): khong co

## Lang gieng gan nhat cua tung protein o vai tro khac (domain: identity / so cot; chuoi day du: identity / so cot)

| protein | vai tro | lang gieng domain gan nhat (vai tro) | domain | lang gieng chuoi gan nhat (vai tro) | chuoi day du |
|---|---|---|---|---|---|
| CHEK1 (O14757) | test | PRKAA2 (train) | 0.372 / 258 | PRKAA2 (train) | 0.370 / 262 |
| AURKA (O14965) | test | AKT1 (train) | 0.380 / 245 | PRKG1 (train) | 0.366 / 273 |
| FES (P07332) | test | KIT (validation) | 0.442 / 163 | KIT (validation) | 0.442 / 163 |
| ACVR1 (Q04771) | test | BMPR2 (train) | 0.394 / 292 | BMPR2 (train) | 0.394 / 292 |
| DDR1 (Q08345) | test | NTRK1 (train) | 0.490 / 253 | NTRK1 (train) | 0.488 / 258 |
| STK4 (Q13043) | test | MAP4K1 (train) | 0.467 / 259 | MAP4K1 (train) | 0.443 / 309 |
| CSNK1G1 (Q9HCP0) | test | PRKACA (validation) | 0.342 / 155 | PRKACA (validation) | 0.342 / 155 |
| PDPK1 (O15530) | validation | AKT2 (train) | 0.403 / 263 | AKT2 (train) | 0.370 / 332 |
| KIT (P10721) | validation | NTRK1 (train) | 0.420 / 157 | NTRK1 (train) | 0.420 / 157 |
| PRKACA (P17612) | validation | PRKG1 (train) | 0.466 / 296 | PRKG1 (train) | 0.460 / 322 |
| FGFR2 (P21802) | validation | ABL1 (train) | 0.412 / 274 | ABL1 (train) | 0.413 / 286 |
| BTK (Q06187) | validation | ABL1 (train) | 0.490 / 245 | ABL1 (train) | 0.414 / 456 |
| IRAK4 (Q9NWZ3) | validation | SRC (train) | 0.382 / 199 | SRC (train) | 0.382 / 199 |
| GAK (O14976) | external | PRKG1 (train) | 0.319 / 207 | PRKG1 (train) | 0.317 / 208 |
| EGFR (P00533) | external | ABL1 (train) | 0.413 / 254 | KIT (validation) | 0.393 / 168 |
| IGF1R (P08069) | external | ABL1 (train) | 0.453 / 265 | NTRK1 (train) | 0.430 / 302 |
| BMP2K (Q9NSY1) | external | MAP4K1 (train) | 0.338 / 154 | MAP4K1 (train) | 0.333 / 159 |
| ALK (Q9UM73) | external | FES (test) | 0.449 / 263 | FES (test) | 0.439 / 271 |
| CDC42BPB (Q9Y5S2) | external | AKT1 (train) | 0.409 / 318 | AKT2 (train) | 0.404 / 327 |

Lang gieng gan nhat chi tinh cap co >= 150 cot can duoc. Cap domain nghia la doan domain xuc tac (kin_start..kin_end).
