# Kiem lai Methods §2.3-2.8 (phan doi chieu duoc bang file va ma local) – 2026-12-02

Moi dong la mot phep so lai tu cac file local (cong thuc so tham so viet lai, thong ke vi tri positive tinh lai tu `c1_protein_labels_typeIV58.tsv`, `e3_mcnn_selection`, `frag_independence`, `server_counts`, ma `tools/e0_train_typeIV.py`, `aurka_case_counts`, `c5_*`, `c7_*`, `c8_*`). Muc ngau nhien dung numpy rieng (khong co scikit-learn o may nay), nen chi doi chieu voi sai so 0.002.

| Muc | Tinh lai | Trong bai | Ket qua |
|---|---|---|---|
| C062 ESM2+MLP: 81,984 + 128 + 4,160 + 65 = 86,337 | (81984, 128, 4160, 65, 86337) | (81984, 128, 4160, 65, 86337) | ok |
| C128 ESM2+MCNN: LN 2,560; ba tich chap 6,400, 11,520, 21,760 (cong 39,680); dau 82,049; tong 124,289 | (2560, [6400, 11520, 21760], 39680, 82049, 124289) | (2560, [6400, 11520, 21760], 39680, 82049, 124289) | ok |
| C128 ti le 124,289 / 86,337 ~ 1.4 | 1.4 | 1.4 | ok |
| Table 3 so tham so tinh lai bang cong thuc (d_G = 5) | {'ESM2+MLP': 86337, 'ESM2+MCNN': 124289, 'ESM2+Pairformer+MCNN': 236227, 'ESM2+Geometry+MCNN': 131969, 'ESM2+Probe+MCNN': 130689, 'DeepCoF-MCNN': 250307} | {'ESM2+MLP': 86337, 'ESM2+MCNN': 124289, 'ESM2+Pairformer+MCNN': 236227, 'ESM2+Geometry+MCNN': 131969, 'ESM2+Probe+MCNN': 130689, 'DeepCoF-MCNN': 250307} | ok |
| Table 3 cot Parameters trong bai | {'ESM2+MLP': 86337, 'ESM2+MCNN': 124289, 'ESM2+Pairformer+MCNN': 236227, 'ESM2+Geometry+MCNN': 131969, 'ESM2+Probe+MCNN': 130689, 'DeepCoF-MCNN': 250307} | {'ESM2+MLP': 86337, 'ESM2+MCNN': 124289, 'ESM2+Pairformer+MCNN': 236227, 'ESM2+Geometry+MCNN': 131969, 'ESM2+Probe+MCNN': 130689, 'DeepCoF-MCNN': 250307} | ok |
| so tham so ghi trong log huan luyen (server_counts) khop Table 3 | [86337, 124289, 130689, 131969, 236227, 250307] | [86337, 124289, 130689, 131969, 236227, 250307] | ok |
| C316/C419 model kich thuoc: ESM2+MCNN voi cua so 4, 8, 16, 32, 64 | 249729 | 249729 | ok |
| C419 khac 250,307 la 578 | 578 | 578 | ok |
| C216 W1 la 64 x 1,280 o model co MCNN: lin(1280,64) = 81,984 | 81984 | 81984 | ok |
| C226 so cau hinh trong e3 | 19 | 19 | ok |
| C226 so tham so cua 19 cau hinh tinh lai bang cong thuc | [] | [] | ok |
| C226 trung binh va SD (n-1) cua 19 cau hinh tinh lai tu ba gia tri theo seed (sai lech < 2e-4 vi lam tron 4 chu so) | True | True | ok |
| C226 sai lech lon nhat giua tinh lai va file | 0.00007 | | thong tin |
| C191 mac dinh: tb 0.1466, SD 0.0153; cao nhat 0.1477 (cua so 4, 8; 1280); hon 0.0011 | ('0.1466', '0.0153', (4, 8), 1280, '0.1477', '0.0011') | ('0.1466', '0.0153', (4, 8), 1280, '0.1477', '0.0011') | ok |
| C191 0 trong 19 cau hinh vuot mac dinh hon SD cua mac dinh | 0 | 0 | ok |
| 1,295 positive | 1295 | 1295 | ok |
| C129 trong 4 residue: co positive khac (that; ky vong khi giu vi tri cua tung positive va dat cac positive con lai ngau nhien) % | (92.6, 57.5) | (92.6, 57.5) | ok |
| C129 trong 4 residue: ky vong khi ca n vi tri deu ngau nhien (cach hieu khac cua 'placed at random') | 57.4 | | thong tin |
| C129 trong 8 residue: co positive khac (that; ky vong khi giu vi tri cua tung positive va dat cac positive con lai ngau nhien) % | (95.8, 69.4) | (95.8, 69.4) | ok |
| C129 trong 8 residue: ky vong khi ca n vi tri deu ngau nhien (cach hieu khac cua 'placed at random') | 69.2 | | thong tin |
| C129 trong 16 residue: co positive khac (that; ky vong khi giu vi tri cua tung positive va dat cac positive con lai ngau nhien) % | (97.8, 80.1) | (97.8, 80.1) | ok |
| C129 trong 16 residue: ky vong khi ca n vi tri deu ngau nhien (cach hieu khac cua 'placed at random') | 79.8 | | thong tin |
| C129 so chuoi positive lien tiep, ty le chuoi 1 residue, trung vi, dai nhat | (699, 60.5, 1, 15) | (699, 60.5, 1, 15) | ok |
| C129 nhom positive cach nhau < 5: so nhom, trung vi, phan vi 90, rong nhat | (328, 3.0, 11.0, 65) | (328, 3.0, 11.0, 65) | ok |
| C144 cac so tuong tu Tanimoto lon nhat va so cau truc con (indole, 3-hydroxypyridine, 4-methylpiperidine) | (('0.462', '45'), ('0.364', '1'), ('0.240', '17')) | (('0.462', '45'), ('0.364', '1'), ('0.240', '17')) | ok |
| C143 benzamide: Tanimoto 1.000, UNU, PRKACA, 6SNX | True | True | ok |
| C145 43 ma khong co cau truc; 626 da kiem tra; tong 669 | True | True | ok |
| C140 SMILES va so nguyen tu nang: indole 9, 3-hydroxypyridine 7, 4-methylpiperidine 7 | (True, True, True) | (True, True, True) | ok |
| C202 apo: 3.7 gio, 92 s (298 residue) -> 817 s (1,132 residue) | (3.7, 92, 817) | (3.7, 92, 817) | ok |
| C204 probe: 348 dau vao, 46.7 gio; hai protein dai nhat 5.8 va 6.0 gio | (348, 46.7, 5.8, 6.0) | (348, 46.7, 5.8, 6.0) | ok |
| C203 G: 55 file; 3 protein khong co anchor; 6 chi co aspartate | (55, 'P49759, Q13873, Q8NB16', 6) | (55, 'P49759, Q13873, Q8NB16', 6) | ok |
| C187/C188 phien ban: Boltz-2 2.2.1, torch 2.5.1+cu121, numpy 1.26.4, python 3.11.7; recycling 3, sampling 200 | (True, True) | (True, True) | ok |
| C074 s (1, 298, 384), z (1, 298, 298, 128) tren CDK2 298 residue | True | True | ok |
| C113 972 residue dung 16,018 / 16,380 MiB voi 10 mau; 1,911 residue chua xong sau 37 phut | True | True | ok |
| C111 58 protein: tong N*N*128*2 byte = 5.8 GiB | 5.8 | 5.8 | ok |
| C066 AdamW lr 1e-3, weight decay 1e-2; toi da 100 epoch; patience 10 | True | True | ok |
| C064/C065 pos_weight = am / duong cua phan huan luyen; BCE tren residue that | True | True | ok |
| C127 dropout 0.3 sau GELU cua dau va cua moi tich chap; C086 p_off 0.2 | (True, True, True, True) | (True, True, True, True) | ok |
| C064 batch 8 protein (cua ma, dong dau) | True | True | ok |
| C068 seed 2026 mac dinh; tuy chon --seed (2027, 2028) ghi vao ten arm | (True, True) | (True, True) | ok |
| C126 cua so cua tich chap k=16 nhin 7 truoc va 8 sau: pad ((k-1)//2, k//2) | (7, 8) | (7, 8) | ok |
| 35,188 residue, 1,295 positive, 58 protein, 45 cum | (35188, 1295, 58, 45) | (35188, 1295, 58, 45) | ok |
| C192 muc ngau nhien tinh lai (numpy default_rng(2026), 200 lan; luong so ngau nhien khac voi script goc) | [0.0435, 0.0604, 0.0371, 0.0246, 0.4996] | | thong tin |
| C192 muc ngau nhien nam trong 0.002 so voi C273 o ca 5 do | True | True | ok |
| C162 AURKA 403 residue, fold 2, cum 1 protein | (403, 2, 1) | (403, 2, 1) | ok |
| C164/C166 200 cau truc dung duoc; 284 ban sao; 9 nhom | (200, 284, 9) | (200, 284, 9) | ok |
| C169 pocket 1: 235 ban sao, 102 nucleotide, 56 residue; pocket 2: 36 ban sao, 32 ma, 36 entry, 1 nucleotide, 14 residue | (235, 102, 56, 36, 32, 36, 1, 14) | (235, 102, 56, 36, 32, 36, 1, 14) | ok |
| C213 61 positive: 39 chi ngoai ATP, 10 chi ATP, 6 ca hai, 6 khong cham | [('nonatp', '39'), ('atp', '10'), ('both', '6'), ('unassigned', '6')] | [('nonatp', '39'), ('atp', '10'), ('both', '6'), ('unassigned', '6')] | ok |
| C220 119 khong dot bien; 65 co dot bien (18 dang, 21 thay the); 16 truong khong cho thay the; 2 khong chuyen duoc | True | True | ok |
| C218 hai pocket chia se 3 residue; 7 pocket con lai moi pocket <= 4 ban sao | ([169, 178, 182], True) | ([169, 178, 182], True) | ok |
| C170 nguong 0.3 va 0.5: pocket 1, 2 giong (ban sao, ma, residue, khoang); pocket 3, 4 khac | (True, True) | (True, True) | ok |
| C180 pocket 2 ho: 183 -> 199 (nhay 16 trong chuoi; 15 vi tri o giua) | (16, 15) | (16, 15) | ok |
| C224 so nguyen tu nang: 5DN 21, T4O 33, JRW 23, A6H 16, A5W 20 | ['21', '33', '23', '16', '20'] | ['21', '33', '23', '16', '20'] | ok |
| C224 VX6 33 nguyen tu va IBP 15 nguyen tu | khong co trong file c8 (cot atoms trong cho VX6, khong co IBP); chua doi chieu | | thong tin |

Tong: 54 dong, 0 khac.

Cac muc chua kiem: sach phien ban/ket qua cua Boltz-2 (C106-C109), tai lieu goc (CAFE, Boltz-2, ESM-2), mo ta ma o dang van xuoi ngoai nhung dong da liet ke, cac so thoi gian (chi doc file tong), Kincore/CCD, AURKA tren RCSB (202 entry, 200 dung duoc: chi doc tu file dem).
