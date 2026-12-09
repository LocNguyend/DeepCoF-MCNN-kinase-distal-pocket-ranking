# F1: xep hang pocket tren sau kinase dai (external held-out proteins) va gop 13 kinase (2026-12-09)

Ban tom tat cua `long6_eval_s1/pocket_ranking_out/f1/f1_pocket_external_report.md` tren server (kem `f1_pocket_external.tsv` theo kinase). Quy tac: `28_rules_fixed_split_70_15_15_2026-12-09.md`, Phu luc E (viet truoc khi co diem). Script: `tools/f1_train_fixed_split.py --extra-dir long6_case` (chay lai 11 lan co cham them cua so 560), `tools/f1_g4_check.py`, `tools/f1_pocket_external.py`. Kiem truoc khi doc: selftest dat o ba script; G4 dat (diem test cua lan chay lai trung lan dau, lech lon nhat 0, 11 file); `check` dung lai dong mean-shift cua x5_long6_counts.tsv cho P2Rank, probe-only c0, c1 (6 kinase, 9 pocket). Mean-shift sigma 4 A, tau 0,3; 5 seed.

## External, 6 kinase (EGFR, ALK, IGF1R, GAK, BMP2K, CDC42BPB), 9 pocket (T1 4, T2 2, T3 3)

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Ung vien/kinase | Wilson Top-3 |
|---|---|---|---|---|---|---|
| P2Rank | 0/6 | 0/6 | 1/6 | 1/6 | 9.0 | 0.00-0.39 |
| Probe-only c0 | 1/6 | 1/6 | 1/6 | 1/6 | 1.2 | 0.03-0.56 |
| Probe-only c1 | 0/6 | 1/6 | 1/6 | 1/6 | 2.3 | 0.03-0.56 |
| DeepCoF-MCNN | 1.0 (1,1,1,1,1) | 1.4 (1,1,2,1,2) | 1.8 (1,2,2,2,2) | 2.2 (2,2,2,3,2) | 5.8 | 0.03-0.56 |
| ESM2+Probe+MCNN | 1.0 (1,1,1,1,1) | 1.2 (2,1,1,1,1) | 1.2 (2,1,1,1,1) | 1.2 (2,1,1,1,1) | 5.5 | 0.03-0.56 |

Hieu Top-3 so voi DeepCoF-MCNN (bootstrap theo kinase, 10.000 lan): DeepCoF-MCNN - P2Rank +0.233 (+0.033 den +0.567); - c0 va - c1 +0.067 (0.000 den +0.133); - ESM2+Probe+MCNN +0.033 (0.000 den +0.100). Tang (Top-3): T1 DeepCoF-MCNN 1.2/4, P2Rank 0/4; T2 0.2/2, 0/2; T3 0/3 o moi phuong phap.
Theo kinase (so seed co it nhat mot pocket tham chieu trong Top-3, DeepCoF-MCNN / ESM2+Probe+MCNN): GAK 5/5 / 5/5; EGFR 1/5 / 0/5; CDC42BPB 1/5 / 1/5; IGF1R, BMP2K, ALK 0/5 o ca hai. P2Rank 0/6 kinase; c0 va c1 chi trung GAK.

## Gop 13 kinase (7 test + 6 external; phep gop dat truoc o Phu luc E3)

| Phuong phap | Top-1 | Top-3 | Top-5 | Top-10 | Wilson Top-3 |
|---|---|---|---|---|---|
| P2Rank | 0/13 | 1/13 | 3/13 | 4/13 | 0.01-0.33 |
| Probe-only c0 | 3/13 | 3/13 | 3/13 | 3/13 | 0.08-0.50 |
| Probe-only c1 | 2/13 | 3/13 | 3/13 | 3/13 | 0.08-0.50 |
| DeepCoF-MCNN | 3.2/13 | 3.8/13 | 4.2/13 | 4.8/13 | 0.13-0.58 |
| ESM2+Probe+MCNN | 2.6/13 | 4.0/13 | 4.0/13 | 4.4/13 | 0.13-0.58 |

Hieu Top-3 gop 13 kinase: DeepCoF-MCNN - P2Rank +0.215 (-0.077 den +0.492); - c0 va - c1 +0.062 (0.000 den +0.138); - ESM2+Probe+MCNN -0.015 (-0.169 den +0.108).
