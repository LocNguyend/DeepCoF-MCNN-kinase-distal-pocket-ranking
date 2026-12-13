# F1 - kiem ro ri bang CD-HIT 4.8.1 tren server (2026-12-09)

CD-HIT khong co san tren server. Da tu build tu ma nguon (github weizhongli/cdhit, `--depth 1`) bang MinGW trong env conda rieng `cdhit_build` (m2w64-toolchain, conda-forge), `zlib=no`, link tinh. Ma nguon duoc sua mot cho: doi ten ham `strrev` thanh `cdhit_strrev` vi trung ten voi ham cua `string.h` cua MinGW. Ket qua nam o `C:\jupyter\Luck\ATPbinding-botlz\boltz_e0\tools_ext\cdhit\bin\` (`cd-hit.exe`, `cd-hit-2d.exe`, `cd-hit-est.exe`, `cd-hit-est-2d.exe`). Chua kiem cd-hit-est tren DNA, chi kiem `cd-hit` tren protein.

Chay tren 50 protein (31 train, 6 validation, 7 test, 6 external), nguong thap nhat cua CD-HIT cho protein la 0,4 (`-n 2`):

| dau vao | lenh | so cum | cum co protein o nhieu vai tro |
|---|---|---:|---:|
| chuoi day du | `-c 0.4 -n 2 -aS 0.8 -aL 0.0` | 43 | **1**: PRKACA (validation) - PRKG1 (train), 41,9% |
| domain xuc tac | `-c 0.4 -n 2` | 33 | **5** (xem duoi) |
| domain xuc tac | `-c 0.5 -n 2` | 43 | **0** |

Cum domain 0,4 co nhieu vai tro: PRKACA(V)-PRKG1(T); NTRK1(T)-DDR1(S); ABL1(T)-IGF1R(E)-FGFR2(V); FES(S)-BTK(V)-ALK(E); STK4(S)-MAP4K1(T). Tat ca nam duoi 0,5, tuc la khong vi pham nguong tao split (0,50), nhung PRKACA-PRKG1 la cap validation-train o chuoi day du 41,9% ma MMseqs2 (cov >= 0,8 hai chieu) khong bat vi PRKG1 dai 671 aa con PRKACA 351 aa.

Doc: ket qua nhat quan voi MMseqs2 va Smith-Waterman o nguong 0,50 (0 cap). CD-HIT bat them cap PRKACA-PRKG1 o chuoi day du vi quy tac coverage khac (xem cau tra loi trong cuoc tro chuyen). Khong doi split.
