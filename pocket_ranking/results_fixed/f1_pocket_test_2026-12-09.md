# F1: xep hang pocket tren 7 kinase test cua split co dinh 70/15/15 (2026-12-09)

Ban sao tom tat cua `pocket_ranking_out/f1/f1_pocket_test_report.md` tren server (day du, kem `f1_pocket_test.tsv` theo kinase). Quy tac: `28_rules_fixed_split_70_15_15_2026-12-09.md`. Mean-shift sigma 4 A, tau 0,3. Test: CHEK1 (O14757), AURKA (O14965), FES (P07332), DDR1 (Q08345), STK4 (Q13043), CSNK1G1 (Q9HCP0), ACVR1 (Q04771); pocket tham chieu T1 13, T2 4, T3 2. 5 seed (2026-2030) tren cung mot split. Script: `tools/f1_train_fixed_split.py`, `tools/f1_pocket_fixed_split.py`. Kiem truoc khi doc: selftest cua hai script dat tren server; `check` dung lai ba dong x3 'MS s4 t0.3' (P2Rank, ESM2+Probe+MCNN s2026, DeepCoF-MCNN s2026) tren 43 kinase.

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase |
|---|---|---|---|---|---:|
| P2Rank | 0/7 | 1/7 | 2/7 | 3/7 | 10.7 |
| Probe-only c0 | 2/7 | 2/7 | 2/7 | 2/7 | 2.6 |
| Probe-only c1 | 2/7 | 2/7 | 2/7 | 2/7 | 2.9 |
| DeepCoF-MCNN (5 seed: trung binh, tung seed) | 2.2 (3,1,3,2,2) | 2.4 (3,2,3,2,2) | 2.4 (3,2,3,2,2) | 2.6 (3,3,3,2,2) | 5.7 |
| ESM2+Probe+MCNN | 1.6 (2,2,1,2,1) | 2.8 (3,3,2,3,3) | 2.8 (3,3,2,3,3) | 3.2 (3,3,2,4,4) | 6.0 |

Top-3 Wilson 95% (k lam tron): P2Rank 1/7 0,03-0,51; c0 va c1 2/7 0,08-0,64; DeepCoF-MCNN 2.4/7 (0,08-0,64 tai k = 2); ESM2+Probe+MCNN 2.8/7 (0,16-0,75 tai k = 3). Hieu Top-3 (bootstrap theo kinase, 10.000 lan, seed long trong resample): DeepCoF-MCNN - P2Rank +0,200 (-0,286 den +0,629); - c0 va - c1 +0,057 (0,000 den +0,171); - ESM2+Probe+MCNN -0,057 (-0,343 den +0,171). Tang (Top-3, so kinase trung / so kinase co tang): T1 DeepCoF-MCNN 2.4/5, ESM2+Probe+MCNN 2.0/5, P2Rank 0/5, c0 va c1 2/5; T2 0.0/4, 0.8/4, 1/4, 0/4; T3 0/2 o moi phuong phap.

Theo kinase, so seed co it nhat mot pocket tham chieu trong Top-3 (DeepCoF-MCNN / ESM2+Probe+MCNN): CHEK1 5/5 / 5/5; AURKA 5/5 / 5/5; ACVR1 2/5 / 0/5; DDR1 0/5 / 4/5; FES, STK4, CSNK1G1 0/5 / 0/5. P2Rank chi trung CSNK1G1; c0 va c1 trung CHEK1 va AURKA.

## AURKA

Tieu chi S3 (phu luc A cua file 28, >= 3/5 seed co pocket 2 trong Top-3 cua DeepCoF-MCNN): **0/5, KHONG DAT.** Pocket 2 la `O14965_Hr3` trong bang tham chieu H (14 residue, 166-206). DeepCoF-MCNN khong co ung vien nao khop Hr3 o seed nao (Jaccard >= 0,25), nhung o ca 5 seed ung vien hang 1 khop `Hr2` (Jaccard 0,40-0,50) va hang 2-3 thuong khop `Hr6`, tuc model dat reference pocket khac cua AURKA vao hang 1; day la ket qua rieng le, khong phai khoi phuc pocket 2. ESM2+Probe+MCNN: Hr3 o hang 1 o 3 seed (2027, 2028, 2029; Jaccard 0,33-0,41), 3/5. Probe-only c0 khop pocket 2 o hang 1; probe-only c1 va P2Rank khong khop.

Residue (258 residue duoc giu, 14 residue pocket 2, muc ngau nhien 0,54 / 1,09 / 1,63 o k = 10 / 20 / 30): DeepCoF-MCNN 3-4 / 5-6 / 6-7 trong 5 seed; ESM2+Probe+MCNN 3-7 / 5-7 / 7-8.
