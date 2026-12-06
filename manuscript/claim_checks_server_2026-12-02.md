# Kiem lai tren server (JupyterLab, chi doc; mot lenh chay lai) – 2026-12-02

Cac muc duoi day khong tinh lai duoc o may local; doc truc tiep tren server `C:/jupyter/Luck/ATPbinding-botlz/boltz_e0` va tren RCSB.

| Claim | Cach kiem | Ket qua |
|---|---|---|
| C158 | 36 ma PDB cua pocket 2 (b1_copies res3, ligand >= 15 nguyen tu) lay `rcsb_primary_citation` tu data.rcsb.org | 6 bai bao khac nhau (Janecek 2016: 7 entry; Computationally-guided optimisation: 2; Three druggable hot-spots: 11; Shape-diverse fragment set: 5; Selective Aurora A-TPX2 inhibitors: 10; T-pocket affimer, 9GUC: 1). 4 bai co TPX2 trong tieu de = 7+2+11+10 = 30 entry. Khop: ok |
| C224 | SMILES trong `case_aurka/cofold/work/in/*_c0.yaml`, dem nguyen tu nang | 5DN 21, A5W 20, A6H 16, IBP 15, JRW 23, T4O 33, VX6 33. Khop: ok (VX6 la tozasertib: SMILES khop VX-680, chua doi chieu ten voi nguon) |
| C255 | `case_aurka/boltz_run.log`, `boltz_run2.log`, `boltz_run3.log` | Lan 1: apo that bai sau 4.1 s voi FileNotFoundError tai duong dan `C:/jupyter/.../case_aurka/experiments/apo/work/<ten 48 ky tu>/out/boltz_results_.../predictions/...`; fragments loi AssertionError (khong co *_model_*.cif). Lan 2 (`C:/c8/...`): fragments ok, apo lai FileNotFoundError. Lan 3: apo ok (105.9 s). Do dai duong dan tinh tu ten file: lan 1 khoang 312, lan 2 khoang 264 ky tu (> 260). Cau trong bai da bo sung lan that bai thu hai |
| C488 | chay lai `c2_diag_pockets.py` tren `c1_pockets_2026-12-01_res3.tsv` (sau P6), log `pocket_ranking_in/diag_2026-12-02_res3.log` | khoang cach tam 11.2, 10.3, 10.1 (ESM2+Probe+MCNN s2026-2028) va 10.3, 9.8, 10.2 (DeepCoF-MCNN s2026-2028) = 9.8 den 11.2 A; pocket tham chieu 21.5 A. Khop: ok |
| C489 | cac dong rank 1-3 cua P00519, P12931, P10721, P21802 trong `c1_pockets_2026-12-01_res3.tsv` | P2Rank va cac seed cua hai model khong khop pocket nao; Probe-only c1 khop mot (P00519_p2, Jaccard 0.417; Probe-only c0 cung khop P00519_p2, 0.375, bai khong neu c0). 9/43 = 0.209 -> 9/39 = 0.231; 4/43 = 0.093 -> 4/39 = 0.103. Khop: ok |
| C552 | `b1_pockets_2026-12-01_res3.tsv`, dong O14965_p2 | d_min = 3.61 A, tang T1, khong chung residue voi loi ATP (n_shared_core 0). Cau da doi thanh 'comes as close as 3.6 A to it' (truoc la 'within 3.6 A', sai 0.01 A) |
