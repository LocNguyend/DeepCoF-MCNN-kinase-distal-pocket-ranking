# Kiem lai phan pocket (§2.9, §3.1) – 2026-12-02

Tinh lai tu file ket qua: so dem cua `d7_counts_2026-12-01_p6.tsv`, `d6_tables_2026-12-01_p6.md`, `b1_copies_2026-12-01_res3.tsv` (nhom pocket va tang tinh lai doc lap), `a4_quality`, `d8_q_runs`, hai file chia fold. Khong co cau truc apo va diem tho o may nay nen khong dung lai tung ung vien; nhung so tu c2, d6 cho K3 va khoang bootstrap chi duoc chep doi chieu.

| Muc | Tinh lai | Trong bai / mong doi | Ket qua |
|---|---|---|---|
| sha256 cua 37 file nguon E070-E078 trong manifest | 0 | 0 | ok |
| C462 so ban sao ligand 5,302 va so pocket 256 | (5302, 256) | (5302, 256) | ok |
| C459 nhom ban sao bang single linkage Jaccard 0.5 (tinh lai) trung voi pocket_id cua b1 | (True, 256) | (True, 256) | ok |
| C459 residue cua pocket = hop vi tri cua cac ban sao (tinh lai) | True | True | ok |
| C462 loai pocket: ref_distal 119, unknown 72, atp 44, atp_site_other 16, proximal 5 | (119, 72, 44, 16, 5) | (119, 72, 44, 16, 5) | ok |
| C459 pocket co >=1 ban sao drug-like Allosteric (tinh lai) = ref_distal cua b1 hop voi pocket ATP | True | True | ok |
| C459 so pocket tham chieu tinh lai tru pocket ATP | 119 | 119 | ok |
| C461 tang tinh lai tu f_ov va d_min: T0 3, T1 58, T2 23, T3 33, khong do duoc 2 | (3, 58, 23, 33, 2) | (3, 58, 23, 33, 2) | ok |
| C461 tang cua b1 trung voi tang tinh lai o moi pocket | True | True | ok |
| C462 c0_inputs co 119 pocket tham chieu, dung tang T0..T3 | (119, 58, 23, 33) | (119, 58, 23, 33) | ok |
| C462 so kinase co pocket tham chieu T1-T3 (mau so) | 43 | 43 | ok |
| C462 114 pocket tham chieu tren 43 kinase | 114 | 114 | ok |
| Table 5 tieu de: T1 31 kinase, T2 17, T3 14 | (31, 17, 14) | (31, 17, 14) | ok |
| C502 so protein trong 44 co >=2 pocket tham chieu | (44, 21) | (44, 21) | ok |
| C460 pocket ATP = pocket co nhieu ban sao nucleotide nhat (khong co thi nhieu ban sao lop ATP nhat); 44 protein, moi protein mot pocket ATP | [] | [] | ok |
| C460 loi ATP tinh lai = residue ma >= 25% ban sao nucleotide cua pocket do cham toi (trung voi c0_inputs, 44 pocket) | ([], 44) | ([], 44) | ok |
| C458 loc do phan giai (<= 3.0 A) ap len ban sao ligand: pocket tham chieu bi bo, pocket mat ban sao ('nho lai' theo file 04, phu luc B), pocket mat it nhat mot residue | (0, 2, 1) | (0, 2, 1) | ok |
| C458 cau trong bai 'would shrink two of them' dung voi so ban sao (P54646_p2 14->10, Q13131_p2 4->3) nhung chi P54646_p2 mat residue (13->12) |  | | thong tin |
| Table 4 P2Rank: Top-1/3/5/10 va khoang bootstrap = c1_main_table | ['0.070 [0.000–0.143]', '0.209 [0.081–0.314]', '0.256 [0.128–0.368]', '0.372 [0.216–0.512]'] | ['0.070 [0.000–0.143]', '0.209 [0.081–0.314]', '0.256 [0.128–0.368]', '0.372 [0.216–0.512]'] | ok |
| Table 4 Probe-only, fragments alone (c0): Top-1/3/5/10 va khoang bootstrap = c1_main_table | ['0.116 [0.000–0.215]', '0.116 [0.000–0.215]', '0.116 [0.000–0.215]', '0.116 [0.000–0.215]'] | ['0.116 [0.000–0.215]', '0.116 [0.000–0.215]', '0.116 [0.000–0.215]', '0.116 [0.000–0.215]'] | ok |
| Table 4 Probe-only, with ADP (c1): Top-1/3/5/10 va khoang bootstrap = c1_main_table | ['0.140 [0.026–0.246]', '0.163 [0.029–0.269]', '0.163 [0.029–0.269]', '0.163 [0.029–0.269]'] | ['0.140 [0.026–0.246]', '0.163 [0.029–0.269]', '0.163 [0.029–0.269]', '0.163 [0.029–0.269]'] | ok |
| Table 5: moi o = dem tang cua d7 (V0) / 31, 17, 14; ± = do lech chuan mau cua 3 seed | [] | [] | ok |
| Table 6: moi o = h3 / 43 cua d7 o bien the V0 den V5 (retrained = split 'ref') | [] | [] | ok |
| C504 voi 40 va 100 hat giong, trung binh cua ca hai model thap hon probe-only c1 (0.163) tren split cum chuoi | True | True | ok |
| C505 probe mean: c1 tu 0.163 len 0.209 bang P2Rank; c0 giu 0.116 | ('0.163', '0.209', '0.209', '0.116', '0.116') | ('0.163', '0.209', '0.209', '0.116', '0.116') | ok |
| C505 so trong cau: moi so co trong cau | True | True | ok |
| C506 thu tu o 0.1: P2Rank > DeepCoF > c1 > ESM2+Probe+MCNN > c0 | ['P2', 'DC', 'c1', 'Q', 'c0'] | ['P2', 'DC', 'c1', 'Q', 'c0'] | ok |
| C506 gia tri o 0.5: c1 0.093, P2Rank 0.070, c0 va ESM2+Probe+MCNN 0.023, DeepCoF 0.000 | {'P2': 0.07, 'DC': 0.0, 'c1': 0.093, 'Q': 0.023, 'c0': 0.023} | {'P2': 0.07, 'DC': 0.0, 'c1': 0.093, 'Q': 0.023, 'c0': 0.023} | ok |
| C506 so trong cau: moi so co trong cau | True | True | ok |
| C507 DeepCoF-MCNN tren split domain thap hon doi chung (cum chuoi huan luyen lai) o 40, 100 va 0.1; ca hai 0.000 o 0.5 | (True, True) | (True, True) | ok |
| C507 ESM2+Probe+MCNN: thap hon doi chung o 40 va 100; 0.240 so voi 0.233 o 0.1; bang nhau o 0.5 | (True, '0.240', '0.233', True) | (True, '0.240', '0.233', True) | ok |
| C508 T3 tren split cum chuoi: chi mot lan khop cua model trong cac phep kiem khai bao (V0-V4): DeepCoF-MCNN seed 2026, Jaccard 0.1 | [('V3', 'DC', '2026', '1', '1')] | [('V3', 'DC', '2026', '1', '1')] | ok |
| C509 so pocket tham chieu khop o Top-3 (V0): P2Rank 10, c0 5, c1 7; ESM2+Probe+MCNN 3-6, DeepCoF-MCNN 3-4 (split cum chuoi) | ([10], [5], [7], (3, 6), (3, 4)) | ([10], [5], [7], (3, 6), (3, 4)) | ok |
| C510 ATP candidate bi bo: P2Rank 31 (hang 1: 22), c0 37 (37), c1 8 (7); moi lan chay cua hai model <= 2 | ([31], [22], [37], [37], [8], [7], 2) | ([31], [22], [37], [37], [8], [7], 2) | ok |
| C475 V0: so lan chay co hit rate, tang hoac pocket khop khac nhau giua cum chuoi va huan luyen lai | [] | [] | ok |
| C475 V0: hang goc cua ATP pocket khac o mot lan chay (ESM2+Probe+MCNN seed 2026: 0 -> 1 kinase) | [('Q', '2026', '0', '1')] | [('Q', '2026', '0', '1')] | ok |
| C475 Top-3 cua lan chay do tu 0.163 len 0.186 voi 40 hat giong va voi Jaccard 0.1 | [('V1', '0.163', '0.186'), ('V3', '0.163', '0.186')] | [('V1', '0.163', '0.186'), ('V3', '0.163', '0.186')] | ok |
| C475 cac lan chay con lai: hit rate khac nhau giua hai ban o V0-V4 chi o ESM2+Probe+MCNN seed 2026 voi V1, V3 | [('V1', 'Q', '2026'), ('V3', 'Q', '2026')] | [('V1', 'Q', '2026'), ('V3', 'Q', '2026')] | ok |
| C487 T3 tren split cum chuoi: khong khop o moi k (14 kinase); split domain: DeepCoF-MCNN 1/14 o Top-3 ca ba seed, ESM2+Probe+MCNN 0; P2Rank 3/14 = 0.214 | ([[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]], [1, 1, 1], [0, 0, 0], [3], '0.214') | ([[0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]], [1, 1, 1], [0, 0, 0], [3], '0.214') | ok |
| C489 bon kinase cua hai cap ABL1-SRC va KIT-FGFR2 deu thuoc 43 kinase cua phan tich pocket | True | True | ok |
| C489 bo bon kinase thi Top-3: P2Rank 9/43 = 0.209 -> 9/39 = 0.231; moi model seed 2026 4/43 = 0.093 -> 4/39 = 0.103 | ('0.209', '0.231', '0.093', '0.103', [9], [4, 4]) | ('0.209', '0.231', '0.093', '0.103', [9], [4, 4]) | ok |
| C489 'khong kinase nao trong bon kinase khop o Top-3' va 'c1 khop mot' khong tinh lai duoc (khong co ket qua theo tung kinase tren may nay); phep chia chi dung neu dung vay |  | | thong tin |
| C488 khoang cach tu tam pocket hang 1 toi tam nen khe ATP: 6 lan chay cua hai model, nho nhat va lon nhat | (6, 9.8, 11.2) | (6, 9.8, 11.2) | ok |
| C488 reference pocket cach nen khe ATP 21.5 A (cau trong c2) | True | True | ok |
| C488 c2 duoc chay truoc khi sua P6; khong co cau truc apo o may nay de tinh lai |  | | thong tin |
| C472 44 protein, nguong 0.30 luat loose: 2 cum domain, 35 cum chuoi, nen khong chia duoc 5 fold | ['2', '35'] | ['2', '35'] | ok |
| C473 o 0.50: 5 cap khac fold trong 58 protein, 2 cap trong 44 protein | ('5', '2') | ('5', '2') | ok |
| C473 hai cap trong 44 protein: ABL1-SRC (0.510) va KIT-FGFR2 (0.528) | [('ABL1', 'SRC', '0.510'), ('KIT', 'FGFR2', '0.528')] | [('ABL1', 'SRC', '0.510'), ('KIT', 'FGFR2', '0.528')] | ok |
| C474 47 cum tren 58 protein; moi fold 259 positive; khong cap khac fold o 0.50 | (True, 5, True) | (True, 5, True) | ok |
| C476 Jaccard trung binh giua tap train cua hai split, cung protein test (58 protein) | (58, '0.48') | (58, '0.48') | ok |
| C496-C500 d6 co 9 to hop | 9 | 9 | ok |
| C497 tu doi chung toi split domain, Top-3 giam / tang / khong doi: DeepCoF-MCNN 5/3/1, ESM2+Probe+MCNN 4/3/2 | {'DC': (5, 3, 1), 'Q': (4, 3, 2)} | {'DC': (5, 3, 1), 'Q': (4, 3, 2)} | ok |
| C498 T3 Top-3 tren split cum chuoi cao hon diem ngau nhien: DeepCoF-MCNN 1 trong 9, ESM2+Probe+MCNN 0 | (1, 0) | (1, 0) | ok |
| C499 peeling, khop tam 8 A: diem ngau nhien Top-10 = 0.390 | 0.39 | 0.39 | ok |
| Table 7: moi o = d6 (K3, M1) va file do lech chuan cua d6 (chep so; so dem cua K3 khong co o may nay) | [] | [] | ok |
| C493 doi chung: ESM2+Probe+MCNN Top-3 0.256, Top-10 0.326; DeepCoF-MCNN giong diem da luu | ('0.256', '0.326', True) | ('0.256', '0.326', True) | ok |
| C556 so lan chay: 132 (44 protein x 3 fragment), tat ca co bang | (132, 132, 44) | (132, 132, 44) | ok |
| C556 share >= 0.5: 124/132; >= 0.3: 126; >= 0.7: 108 | (124, 126, 108) | (124, 126, 108) | ok |
| C556 trung vi share 0.93; trung vi do phu cua loi 0.74 | ('0.93', '0.74') | ('0.93', '0.74') | ok |
| C556 so protein co >= 2 trong 3 fragment dat share 0.5 | 41 | 41 | ok |
| C556 123 trong 129 lan chay cua 43 kinase | (129, 123) | (129, 123) | ok |
| C557 tam lan chay duoi 0.5 nam o bon protein: O60674, Q8NB16, Q9UK32, Q9HCP0 | (8, ['O60674', 'Q8NB16', 'Q9HCP0', 'Q9UK32']) | (8, ['O60674', 'Q8NB16', 'Q9HCP0', 'Q9UK32']) | ok |
| C558 fragment trong 4.0 A cua ADP: 150/396 mau; >=1 mau o 74/132 lan chay | (150, 396, 74) | (150, 396, 74) | ok |
| C558 tiep xuc cua fragment voi loi ATP thap hon khi co ADP: file d8_summary (do chinh xac day du) ghi 89/132 cap; bang chay chi co 3 chu so thap phan nen 88 cap < 0 va 12 cap = 0 la phu hop (89 nam trong 88..100), trung vi chenh 0.11 | (True, True, '0.11') | (True, True, '0.11') | ok |
| C466 ca ba fragment co mat voi moi protein o ca hai dieu kien (d8 chi nhan lan chay khi ca hai bang c0 va c1 doc duoc) | True | True | ok |
| C480 diem ngau nhien: trung binh 20 lan boc, seed 2026 (dau file d6); 43 kinase, 114 pocket | True | True | ok |
| C477-C480 d6 khai bao truoc khong co phep kiem thong ke (dau file d6) | True | True | ok |
| C463 C464 hang so: 60 hat giong (40 va 100 khi kiem), lien ket 8 A, >=4 residue, giu 10, diem = trung binh 5 diem cao nhat, Jaccard 0.25 | (('60', '40', '100'), '8.0', ('4', '10', '5'), ('0.25', '0.1', '0.5')) | (('60', '40', '100'), '8.0', ('4', '10', '5'), ('0.25', '0.1', '0.5')) | ok |
| C469 bootstrap 1000 lan, seed 2026, theo cum | ('1000', '2026') | ('1000', '2026') | ok |
| C465 P2Rank cat con 10 residue theo diem residue (CAP) va giu hang goc | True | True | ok |
| C466 probe-only: diem residue = max cua cac fragment (mac dinh), tach c0 va c1 | True | True | ok |
| C467 loai pocket chi gom residue unknown va chon pocket khop tot nhat voi loi ATP, moi pocket khop mot lan | True | True | ok |

Tong: 72 dong, 0 khac.
