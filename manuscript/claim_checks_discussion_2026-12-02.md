# Kiem lai cac so suy ra o Abstract, Discussion va Conclusion – 2026-12-02

Moi so duoc tinh lai tu cac bang cua ban thao da doi chieu voi file nguon (S16-S20, Table 3, 8-11, 15) hoac tu bao cao pocket va AURKA; khong co so nao duoc lay nguyen tu cau can kiem.

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| C374 ESM2+MLP: 0.0861 so voi 0.0434 la 2.0 lan; AUROC 0.7014 ± 0.0512 so voi 0.5006 | (2.0, (0.7014, 0.0512)) | (2.0, (0.7014, 0.0512)) | ok |
| C374 so trong cau: moi so co trong cau | True | True | ok |
| C375 ESM2+MCNN so voi ESM2+MLP: 5 do chenh nho nhat 0.0001, lon nhat 0.0148 | (0.0001, 0.0148) | (0.0001, 0.0148) | ok |
| C375 moi do chenh nho hon SD lon hon cua hai model | True | True | ok |
| C378 nhom Q them 6,400 tham so vao 124,289 (5.1%), nhom S them 111,938 (90%) | (6400, 111938, '5.1', '90') | (6400, 111938, '5.1', '90') | ok |
| C378 nhom Q tang macro cum 0.0450 (0.0873 -> 0.1323); nhom S tang 0.0142 | (0.045, 0.0873, 0.1323, 0.0142) | (0.045, 0.0873, 0.1323, 0.0142) | ok |
| C378 so trong cau: moi so co trong cau | True | True | ok |
| C379 xao tron Q mat 0.0236 trong 0.0303 cua model chinh tren ESM2+MCNN; ba nhom mat 0.0255; xao S hoac G khong mat gi (macro cum) | (0.0236, 0.0303, 0.0255, True, True) | (0.0236, 0.0303, 0.0255, True, True) | ok |
| C381 bay bo cua so: validation AUPR cach nhau 0.0070 (< SD mac dinh 0.0153) | 0.007 | 0.007 | ok |
| C381 so trong cau: moi so co trong cau | True | True | ok |
| C384 58 protein: macro cum LBS-pLM 0.0785, P2Rank 0.0759, DeepCoF 0.1176; AUROC cua P2Rank 0.5920 thap nhat trong cac model (Table 10) | (0.0785, 0.0759, 0.1176, 0.592, True) | (0.0785, 0.0759, 0.1176, 0.592, True) | ok |
| C384 P2Rank co AUROC thap hon moi model cua S16 va 0.5920 | True | True | ok |
| C411 rong 1,280: macro cum test cao nhat trong bon rong; micro 0.0941 xep thu ba trong bon (0.0854 den 0.1022) | ('1,280 (default)', 3, 0.0854, 0.1022) | ('1,280 (default)', 3, 0.0854, 0.1022) | ok |
| C411 ba rong con lai: macro cum 0.1013 den 0.1049 | (0.1013, 0.1049) | (0.1013, 0.1049) | ok |
| C436 model 249,729 tham so: macro cum dat (0.0971 - 0.0873) / (0.1176 - 0.0873) ~ 1/3; AUROC dat (0.7622 - 0.7162) / (0.7631 - 0.7162) ~ 0.98 | (0.32, 0.98, 249729) | (0.32, 0.98, 249729) | ok |
| C521 AUROC cua DeepCoF-MCNN: 0.7026 voi nhan nam trang thai (Table 8) so voi 0.7631 voi nhan nhi phan; 6,555 trong 6,990 residue unknown (221 + 6,555 + 214) | (0.7026, 0.7631, 6990) | (0.7026, 0.7631, 6990) | ok |
| C449 (Table 12): DeepCoF-MCNN tren ESM2+MCNN tang 0.0307 (nhan day du) va 0.0306 (drug-like) o macro cum | (0.0307, 0.0306) | (0.0307, 0.0306) | ok |
| C534 Top-3 cua P2Rank 0.209 (khoang 0.081-0.314) chong len khoang cua c0 (0.000-0.215) va c1 (0.029-0.269) | (True, True) | (True, True) | ok |
| C537 reference pocket cach nen khe ATP 21.5 A trong c2 (xem bao cao pocket) | True | True | ok |
| C536 so ung vien: 6 A (1.6 den 1.9) va density peaks (4.5 den 5.0) - xem bao cao claim_checks_2026-12-02.md | True | True | ok |
| C395/C372 58 protein, 35,188 residue, 1,295 positive (Table 1B); 5 fold; 3 seed; 6 model | (True, True) | (True, True) | ok |
| C396 nhom Q tang macro cum 0.0450 va ca 5 do deu tang so voi ESM2+MCNN | (True, 0.045) | (True, 0.045) | ok |
| C396 nhom it tham so nhat them vao la nhom Q (6,400) so voi G (7,680) va S (111,938) | (6400, 7680, 111938) | (6400, 7680, 111938) | ok |
| C527 Abstract: 58 kinase, 5 fold, 43 kinase, 114 pocket (xem bao cao pocket); C528 Top-3 0.209, 0.163, 0.116, 0.101 ± 0.036, 0.085 ± 0.013 (xem claim_checks_2026-12-02.md, C528) | True | True | ok |
| C377 moi nhom them vao deu tren ESM2+MCNN o ca 5 do; chenh lon hon SD lon hon o 5/5 voi S, Q va ba nhom, 3/5 voi G | (True, {'S': 5, 'G': 3, 'Q': 5, 'SGQ': 5}) | (True, {'S': 5, 'G': 3, 'Q': 5, 'SGQ': 5}) | ok |
| C380 ba nhom khong cao nhat o do nao; cao nhat la ESM2+Probe+MCNN o hai macro va micro bo fold 0, ESM2+Pairformer+MCNN o micro va AUROC | {0: 'ESM2+Probe+MCNN', 1: 'ESM2+Probe+MCNN', 2: 'ESM2+Pairformer+MCNN', 3: 'ESM2+Probe+MCNN', 4: 'ESM2+Pairformer+MCNN'} | {0: 'ESM2+Probe+MCNN', 1: 'ESM2+Probe+MCNN', 2: 'ESM2+Pairformer+MCNN', 3: 'ESM2+Probe+MCNN', 4: 'ESM2+Pairformer+MCNN'} | ok |
| C383 58 protein: hai model cong bo tren muc ngau nhien va duoi DeepCoF-MCNN o ca 5 do | True | True | ok |
| C383 19 protein: hai model cong bo tren muc ngau nhien cua 19 protein (0.0603, 0.0703, 0.0482, 0.4991; file ext_lbsplm_clean_subset) va duoi DeepCoF-MCNN o ca 4 do | ([0.0603, 0.0703, 0.0482, 0.4991], True) | ([0.0603, 0.0703, 0.0482, 0.4991], True) | ok |
| C398 hai model cong bo duoi model chinh o moi do tren 58 protein va 19 protein | (True, True) | (True, True) | ok |
| C438 ESM2+Probe+MCNN tren model chinh o 5/5 do cua S16 va 4/4 do cua Table 11 | (True, True) | (True, True) | ok |
| C437 xao tron S va G tang micro AUPR va AUROC so voi model duoc kiem soat | True | True | ok |
| C435 chi nhom Q song sot sau kiem soat (xao Q ha 0.0236 macro cum, S va G khong) va la nhom re nhat | (True, True, True) | (True, True, True) | ok |
| C391 phan test cua nam fold co tu 7 den 15 protein | (7, 15) | (7, 15) | ok |
| C267 C385 22 trong 58 protein thuoc danh sach train hoac validation cua LIGYSIS loc, 39 thuoc danh sach train cua ban khong loc, AURKA khong thuoc danh sach nao | (True, True, True) | (True, True, True) | ok |
| C282 19 protein o 16 cum, 10,841 residue, 516 positive; chi so sanh ma truy cap | (True, True) | (True, True) | ok |
| C387 C399 DeepCoF-MCNN: voi ca 5 gia tri k va ca ba seed, so residue cua pocket thu hai tren so mong doi 14k/403; nho nhat 2 (k = 10), lon nhat 9 (k = 50) | (True, 2, 9) | (True, 2, 9) | ok |
| C399 ESM2+Probe+MCNN cung tren muc ngau nhien o ca 5 k va ca ba seed | True | True | ok |

Tong: 37 dong, 0 khac.
