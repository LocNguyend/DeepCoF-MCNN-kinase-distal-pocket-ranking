# X1 — AURKA, cấu trúc thực nghiệm 4J8N thay cho apo Boltz-2 (2026-12-06)

Trích từ `pocket_ranking_out/x1_aurka/x1_report.md` trên server (sha256 `c53e3ea7782a30e5360a166b1f2beb00db2e8f41097b7415d6e12eaf6188b7c6`, 24.519 byte); các con số giống từng chữ số với file đó (đổi dấu thập phân sang dấu phẩy, đổi tên cột và tên cấu trúc sang tiếng Việt cho dễ đọc), lược bớt các bảng tầng và bảng độ phủ vì AURKA chỉ có reference ở T1 và T2. File đầy đủ, `x1_counts.tsv` (sha `b75b004d…9787f756`) và `x1_per_kinase.tsv` (sha `209ffe4a…5171ab8e`) nằm trên server.
Quy tắc: `16_rules_experimental_structure_2026-12-06.md` (X1–X11). Script: `tools/x1_experimental_structure.py` (local sha `9d7ab6ad…ba3aed2c`; bản server bỏ các hàm chọn chain, sha `4f066b34…d675ec`).

Cấu trúc: PDB 4J8N ("Aurora A Kinase Apo", 3,135 Å, 4 chain, không có nhóm non-polymer nào ngoài nước), chain A, 266 vị trí UniProt có toạ độ, 2.185 nguyên tử nặng. Cả bốn chain đều hợp lệ (không ligand, không chain đối tác khác entity trong 4,0 Å của 54 residue của R(u)).
Toạ độ trên server được dựng lại độc lập từ file 4J8N tải về và khớp từng byte với file local (sha `b2776dea…dfd7a9e`); đầu vào P2Rank khớp từng byte (`44db25b2…d9d02a`). P2Rank 2.5.1, profile `default`, chạy ngày 2026-12-06.
**Tự kiểm X9 đạt**: với apo Boltz-2 và đủ 43 kinase, 30 dòng H của `k12_counts.tsv` (Top-1/3/5/10, số kinase, số ứng viên) dựng lại đúng.

Reference pocket của AURKA (T1–T3, reference H): 6 pocket, 5 ở T1 và 1 ở T2, 54 residue. Cột "Ref" của bảng từng kinase dưới đây ghi **số residue** (54), không phải số pocket.

## Top-k gộp trên AURKA (một kinase, nên mỗi giá trị chỉ có thể là 0 hoặc 1; model là trung bình qua ba seed)

### single linkage 8 Å (quy tắc chính)

| Phương pháp | Cấu trúc | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên |
|---|---|---|---|---|---|---:|
| P2Rank (hạng gốc) | apo Boltz-2 | 0,000 | 0,000 | 0,000 | 1,000 | 9,0 |
| P2Rank (hạng gốc) | thực nghiệm 4J8N | 0,000 | 1,000 | 1,000 | 1,000 | 5,0 |
| Probe-only c0 | apo Boltz-2 | 0,000 | 0,000 | 0,000 | 0,000 | 1,0 |
| Probe-only c0 | thực nghiệm 4J8N | 0,000 | 0,000 | 0,000 | 0,000 | 1,0 |
| Probe-only c1 | apo Boltz-2 | 1,000 | 1,000 | 1,000 | 1,000 | 1,0 |
| Probe-only c1 | thực nghiệm 4J8N | 1,000 | 1,000 | 1,000 | 1,000 | 1,0 |
| ESM2+Probe+MCNN (pub) | apo Boltz-2 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,3 |
| ESM2+Probe+MCNN (pub) | thực nghiệm 4J8N | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,3 |
| DeepCoF-MCNN (pub) | apo Boltz-2 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,0 |
| DeepCoF-MCNN (pub) | thực nghiệm 4J8N | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,0 |
| ESM2+Probe+MCNN (S1) | apo Boltz-2 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 1,0 |
| ESM2+Probe+MCNN (S1) | thực nghiệm 4J8N | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 1,0 |
| DeepCoF-MCNN (S1) | apo Boltz-2 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 1,0 |
| DeepCoF-MCNN (S1) | thực nghiệm 4J8N | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 1,0 |

### density peaks 8 Å (phụ lục)

| Phương pháp | Cấu trúc | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên |
|---|---|---|---|---|---|---:|
| P2Rank (hạng gốc) | apo Boltz-2 | 0,000 | 0,000 | 0,000 | 1,000 | 9,0 |
| P2Rank (hạng gốc) | thực nghiệm 4J8N | 0,000 | 1,000 | 1,000 | 1,000 | 5,0 |
| Probe-only c0 | apo Boltz-2 | 1,000 | 1,000 | 1,000 | 1,000 | 1,0 |
| Probe-only c0 | thực nghiệm 4J8N | 1,000 | 1,000 | 1,000 | 1,000 | 2,0 |
| Probe-only c1 | apo Boltz-2 | 1,000 | 1,000 | 1,000 | 1,000 | 1,0 |
| Probe-only c1 | thực nghiệm 4J8N | 1,000 | 1,000 | 1,000 | 1,000 | 2,0 |
| ESM2+Probe+MCNN (pub) | apo Boltz-2 | 0,667 ± 0,577 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 3,7 |
| ESM2+Probe+MCNN (pub) | thực nghiệm 4J8N | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 3,3 |
| DeepCoF-MCNN (pub) | apo Boltz-2 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 4,7 |
| DeepCoF-MCNN (pub) | thực nghiệm 4J8N | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 4,0 |
| ESM2+Probe+MCNN (S1) | apo Boltz-2 | 0,333 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 0,667 ± 0,577 | 2,7 |
| ESM2+Probe+MCNN (S1) | thực nghiệm 4J8N | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 3,0 |
| DeepCoF-MCNN (S1) | apo Boltz-2 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 2,7 |
| DeepCoF-MCNN (S1) | thực nghiệm 4J8N | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 1,000 ± 0,000 | 3,3 |

## Từng kinase (bốn chữ số = số lần trúng ở Top-1, Top-3, Top-5, Top-10; dạng "apo → thực nghiệm"; model đếm qua ba seed, baseline 0/1)

| Cách gom | P2Rank | c0 | c1 | Probe (pub) | DeepCoF (pub) | Probe (S1) | DeepCoF (S1) |
|---|---|---|---|---|---|---|---|
| single linkage | 0001 → 0111 | 0000 → 0000 | 1111 → 1111 | 3333 → 3333 | 3333 → 3333 | 2222 → 2222 | 2222 → 2222 |
| density peaks | 0001 → 0111 | 1111 → 1111 | 1111 → 1111 | 2333 → 3333 | 3333 → 3333 | 1222 → 3333 | 3333 → 3333 |

## Reference pocket của AURKA

| Id | Tầng | Residue |
|---|---|---|
| O14965_Hr1 | T1 | 128,133,152,157,159,195,197,209 |
| O14965_Hr2 | T1 | 143-144,162,164,174,177-178,181,274,276-277 |
| O14965_Hr3 | T1 | 166,169-170,175,178-179,182-183,199-203,206 |
| O14965_Hr4 | T2 | 183-184,187-188,246-247,250,252,280 |
| O14965_Hr5 | T1 | 286-290,293,301-303,334,338 |
| O14965_Hr6 | T1 | 289-290,293,296,300-303,306 |

## Pocket ứng viên (seed 2026; hạng sau khi bỏ pocket ATP; Jaccard sau khi bỏ residue unknown)

### P2Rank (hạng gốc), single linkage — apo Boltz-2
| Hạng | Hạng gốc | Residue (n) | Điểm | Khớp reference | Jaccard |
|---|---|---|---|---|---|
| 1 | 1 | 147,162,258,260,261,263,273,275,277,290 (10) | 27,29 | - | - |
| 2 | 2 | 3,27,29,50,51,97,98,102,124,127 (10) | 4,59 | - | - |
| 3 | 3 | 177,180,181,184,253,280,306 (7) | 3,96 | - | - |
| 4 | 4 | 219,223,260,290,291,294,321,325,327,330 (10) | 3,78 | - | - |
| 5 | 5 | 245,248,249,308,309,312,373,374,394 (9) | 2,44 | - | - |
| 6 | 6 | 70,190,191,192,239,242,389,390,392,402 (10) | 1,96 | - | - |
| 7 | 7 | 38,41,43,187,189,246,250,396,400 (9) | 1,53 | O14965_Hr4 | 0,300 |
| 8 | 8 | 62,65,66,189,190,193,195,211,403 (9) | 1,24 | - | - |
| 9 | 9 | 15,17,18,21,84,133,134,153 (8) | 0,98 | - | - |
| ATP | | - (19) | - | atp_core | - |

### P2Rank (hạng gốc), single linkage — thực nghiệm 4J8N
| Hạng | Hạng gốc | Residue (n) | Điểm | Khớp reference | Jaccard |
|---|---|---|---|---|---|
| 1 | 2 | 219,222,260,292,294,295,321,326,327,330 (10) | 3,27 | - | - |
| 2 | 3 | 166,169,175,178,179,182,199,201,206,208 (10) | 2,30 | O14965_Hr3 | 0,600 |
| 3 | 4 | 245,248,308,309,312,373,374 (7) | 2,19 | - | - |
| 4 | 5 | 232,235,236,239,264,268,388,389 (8) | 1,74 | - | - |
| 5 | 6 | 191,211,212,214,265,266,269,271 (8) | 1,10 | - | - |
| ATP | 1 | - (19) | - | atp_core | 0,381 |

### DeepCoF-MCNN (S1) [s2026], single linkage — apo Boltz-2 và thực nghiệm 4J8N (hai danh sách giống hệt)
| Hạng | Hạng gốc | Residue (n) | Điểm | Khớp reference | Jaccard |
|---|---|---|---|---|---|
| 1 | 1 | 144,162,174,177,178,181,199,201,206,274 (10) | 0,916305 | O14965_Hr2 | 0,500 |
| ATP | | - (19) | - | atp_core | - |

### Probe-only c0 / c1, single linkage — thực nghiệm 4J8N
| Phương pháp | Hạng | Residue (n) | Điểm | Khớp reference | Jaccard |
|---|---|---|---|---|---|
| c0 | 1 | 139,147,160,174,175,178,181,199,206,211 (10) | 1,000000 | - | - |
| c1 | 1 | 144,162,169,174,177,178,179,181,199,206 (10) | 1,000000 | O14965_Hr2 | 0,400 |

### DeepCoF-MCNN (S1) [s2026], density peaks — apo Boltz-2
| Hạng | Hạng gốc | Residue (n) | Điểm | Khớp reference | Jaccard |
|---|---|---|---|---|---|
| 1 | 1 | 144,169,174,177,178,179,181,261,274,277 (10) | 0,892483 | O14965_Hr2 | 0,500 |
| 2 | 2 | 162,164,165,189,197,199,201,204,205,206 (10) | 0,859962 | - | - |
| 3 | 3 | 328,330,340,346 (4) | 0,576124 | - | - |
| ATP | | - (19) | - | atp_core | - |

### DeepCoF-MCNN (S1) [s2026], density peaks — thực nghiệm 4J8N
| Hạng | Hạng gốc | Residue (n) | Điểm | Khớp reference | Jaccard |
|---|---|---|---|---|---|
| 1 | 1 | 144,162,169,174,177,178,179,181,274,277 (10) | 0,892483 | O14965_Hr2 | 0,615 |
| 2 | 2 | 157,164,165,189,197,199,201,204,205,206 (10) | 0,828935 | - | - |
| 3 | 3 | 292,293,294,301,328,334,338,340 (8) | 0,605288 | O14965_Hr5 | 0,286 |
| ATP | | - (19) | - | atp_core | - |
