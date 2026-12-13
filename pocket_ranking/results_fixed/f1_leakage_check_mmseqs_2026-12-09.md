# F1 - kiem ro ri bang MMseqs2 that tren server (2026-12-09)

Quy tac: Phu luc K4 cua `28_rules_fixed_split_70_15_15_2026-12-09.md`. Cong cu: `mmseqs.exe` o `C:\jupyter\Luck\ligcys\tools\mmseqs\mmseqs\bin\` tren server (CD-HIT khong co tren server; cac thu muc `CDHIT*` tim thay la du lieu cua du an khac). 50 protein (31 train, 6 validation, 7 test, 6 external), tat ca voi tat ca.

Lenh (hai lan, `-s 7.5 -e 1e-3 --max-seqs 1000`, format `query,target,fident,alnlen,qcov,tcov,evalue,bits`):
- chuoi day du: `easy-search full.fasta full.fasta ... --min-seq-id 0.3 -c 0.8 --cov-mode 0`
- domain xuc tac (kin_start..kin_end): `easy-search dom.fasta dom.fasta ... --min-seq-id 0.3 -c 0.0 --min-aln-len 150`
Moi cap lay hit co identity cao nhat theo hai chieu.

| nhom | so cap kiem | chuoi day du (id >= 0,30, cov >= 0,8) | domain >= 0,30 | domain >= 0,40 | domain >= 0,50 |
|---|---:|---:|---:|---:|---:|
| test - train | 217 | 0 | 49 | 4 | 0 |
| test - validation | 42 | 0 | 17 | 1 | 0 |
| validation - train | 186 | 0 | 51 | 7 | 0 |
| external - train | 186 | 0 | 23 | 6 | 0 |
| external - validation | 36 | 0 | 12 | 2 | 0 |
| external - test | 42 | 0 | 8 | 1 | 0 |

Cap domain cao nhat giua hai vai tro khac nhau (>= 0,45): ABL1(train)-BTK(validation) 0,489 tren 245 cot; NTRK1(train)-DDR1(test) 0,458 tren 290; STK4(test)-MAP4K1(train) 0,463 tren 258; Q13976(train)-P17612(validation) 0,464 tren 295; P31749(train)-P17612(validation) 0,460 tren 291. Ma UniProt: P00519 ABL1, Q06187 BTK, P04629 NTRK1, Q08345 DDR1, Q13043 STK4, Q92918 MAP4K1, Q13976 PRKG1, P17612 PRKACA, P31749 AKT1.

Ket luan: 0 cap khac vai tro theo quy tac chuoi day du cua du an (MMseqs2 that, cung ket qua voi file `mmseqs_hits_fullrule_117.tsv` cu) va 0 cap o domain >= 0,50 tren >= 150 cot, cho ca ba nhom test/validation/train va sau kinase external. So voi Smith-Waterman (`f1_leakage_check_2026-12-09.md`): MMseqs2 tim it cap hon o nguong thap (do nhay khac nhau) va khong xac nhan cap AURKA-MAPKAPK2 la ro ri (khong co hit theo quy tac chuoi day du). Identity cua MMseqs2 tinh tren doan can duoc nen khac vai phan tram so voi Smith-Waterman (DDR1-NTRK1 0,458/290 so voi 0,490/253).
