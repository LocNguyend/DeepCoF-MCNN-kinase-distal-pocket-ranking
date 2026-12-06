# Tập test độc lập, sáu protein dài, cửa sổ 560, model nhãn đơn (13_rules_long6_single_label_2026-12-04.md)

Mẫu số: 6 kinase, 9 reference pocket (T1 4, T2 2, T3 3) như mục 9a-2. Mean ± SD trên ba seed cho hai model; baseline một giá trị. Không kiểm định, không khoảng bootstrap (E3).

## Cách gom: density peaks 8 Å (cách gom chính của tập này)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên/kinase |
|---|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.167 | 0.167 | 9.000 |
| Probe-only c0 (max) | 0.167 | 0.167 | 0.167 | 0.167 | 1.333 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 | 2.333 |
| ESM2+Probe+MCNN | 0.111 ± 0.096 | 0.167 ± 0.000 | 0.167 ± 0.000 | 0.167 ± 0.000 | 4.278 ± 0.096 |
| DeepCoF-MCNN | 0.167 ± 0.167 | 0.167 ± 0.167 | 0.167 ± 0.167 | 0.167 ± 0.167 | 4.667 ± 0.289 |

### Tầng T1 (4 pocket)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.250 | 0.250 |
| Probe-only c0 (max) | 0.250 | 0.250 | 0.250 | 0.250 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | 0.167 ± 0.144 | 0.250 ± 0.000 | 0.250 ± 0.000 | 0.250 ± 0.000 |
| DeepCoF-MCNN | 0.167 ± 0.144 | 0.167 ± 0.144 | 0.167 ± 0.144 | 0.167 ± 0.144 |

### Tầng T2 (2 pocket)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c0 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | 0.167 ± 0.289 | 0.167 ± 0.289 | 0.167 ± 0.289 | 0.167 ± 0.289 |

### Tầng T3 (3 pocket)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c0 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |

### Từng kinase (1 = có ít nhất một reference pocket khớp trong Top-3, 0 = không)

| Phương pháp | Seed | EGFR | ALK | IGF1R | GAK | BMP2K | CDC42BPB |
|---|---|---|---|---|---|---|---|
| P2Rank (hang goc) | - | 0 | 0 | 0 | 0 | 0 | 0 |
| Probe-only c0 (max) | - | 0 | 0 | 0 | 1 | 0 | 0 |
| Probe-only c1 (max) | - | 0 | 0 | 0 | 0 | 0 | 0 |
| ESM2+Probe+MCNN | 2026 | 0 | 0 | 0 | 1 | 0 | 0 |
| ESM2+Probe+MCNN | 2027 | 0 | 0 | 0 | 1 | 0 | 0 |
| ESM2+Probe+MCNN | 2028 | 0 | 0 | 0 | 1 | 0 | 0 |
| DeepCoF-MCNN | 2026 | 0 | 0 | 0 | 1 | 0 | 1 |
| DeepCoF-MCNN | 2027 | 0 | 0 | 0 | 0 | 0 | 0 |
| DeepCoF-MCNN | 2028 | 0 | 0 | 0 | 1 | 0 | 0 |

### Hạng của ứng viên khớp từng reference pocket (— là không khớp)

| Phương pháp | Seed | O14976_p2 | P00533_p5 | P00533_p6 | P00533_p7 | P08069_p3 | Q9NSY1_p2 | Q9UM73_p4 | Q9UM73_p5 | Q9Y5S2_p2 |
|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank (hang goc) | - | — | — | — | — | 5 | — | — | — | — |
| Probe-only c0 (max) | - | 1 | — | — | — | — | — | — | — | — |
| Probe-only c1 (max) | - | — | — | — | — | — | — | — | — | — |
| ESM2+Probe+MCNN | 2026 | 2 | — | — | — | — | — | — | — | — |
| ESM2+Probe+MCNN | 2027 | 1 | — | — | — | — | — | — | — | — |
| ESM2+Probe+MCNN | 2028 | 1 | — | — | — | — | — | — | — | — |
| DeepCoF-MCNN | 2026 | 1 | — | — | — | — | — | — | — | 1 |
| DeepCoF-MCNN | 2027 | — | — | — | — | — | — | — | — | — |
| DeepCoF-MCNN | 2028 | 1 | — | — | — | — | — | — | — | — |

## Cách gom: single linkage 8 Å (quy tắc chính của bài)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 | Ứng viên/kinase |
|---|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.167 | 0.167 | 9.000 |
| Probe-only c0 (max) | 0.000 | 0.000 | 0.000 | 0.000 | 0.500 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 | 1.333 |
| ESM2+Probe+MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 1.000 ± 0.000 |
| DeepCoF-MCNN | 0.056 ± 0.096 | 0.056 ± 0.096 | 0.056 ± 0.096 | 0.056 ± 0.096 | 0.944 ± 0.096 |

### Tầng T1 (4 pocket)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.250 | 0.250 |
| Probe-only c0 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | 0.083 ± 0.144 | 0.083 ± 0.144 | 0.083 ± 0.144 | 0.083 ± 0.144 |

### Tầng T2 (2 pocket)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c0 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |

### Tầng T3 (3 pocket)

| Phương pháp | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|
| P2Rank (hang goc) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c0 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| Probe-only c1 (max) | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 |

### Từng kinase (1 = có ít nhất một reference pocket khớp trong Top-3, 0 = không)

| Phương pháp | Seed | EGFR | ALK | IGF1R | GAK | BMP2K | CDC42BPB |
|---|---|---|---|---|---|---|---|
| P2Rank (hang goc) | - | 0 | 0 | 0 | 0 | 0 | 0 |
| Probe-only c0 (max) | - | 0 | 0 | 0 | 0 | 0 | 0 |
| Probe-only c1 (max) | - | 0 | 0 | 0 | 0 | 0 | 0 |
| ESM2+Probe+MCNN | 2026 | 0 | 0 | 0 | 0 | 0 | 0 |
| ESM2+Probe+MCNN | 2027 | 0 | 0 | 0 | 0 | 0 | 0 |
| ESM2+Probe+MCNN | 2028 | 0 | 0 | 0 | 0 | 0 | 0 |
| DeepCoF-MCNN | 2026 | 0 | 0 | 0 | 1 | 0 | 0 |
| DeepCoF-MCNN | 2027 | 0 | 0 | 0 | 0 | 0 | 0 |
| DeepCoF-MCNN | 2028 | 0 | 0 | 0 | 0 | 0 | 0 |

### Hạng của ứng viên khớp từng reference pocket (— là không khớp)

| Phương pháp | Seed | O14976_p2 | P00533_p5 | P00533_p6 | P00533_p7 | P08069_p3 | Q9NSY1_p2 | Q9UM73_p4 | Q9UM73_p5 | Q9Y5S2_p2 |
|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank (hang goc) | - | — | — | — | — | 5 | — | — | — | — |
| Probe-only c0 (max) | - | — | — | — | — | — | — | — | — | — |
| Probe-only c1 (max) | - | — | — | — | — | — | — | — | — | — |
| ESM2+Probe+MCNN | 2026 | — | — | — | — | — | — | — | — | — |
| ESM2+Probe+MCNN | 2027 | — | — | — | — | — | — | — | — | — |
| ESM2+Probe+MCNN | 2028 | — | — | — | — | — | — | — | — | — |
| DeepCoF-MCNN | 2026 | 1 | — | — | — | — | — | — | — | — |
| DeepCoF-MCNN | 2027 | — | — | — | — | — | — | — | — | — |
| DeepCoF-MCNN | 2028 | — | — | — | — | — | — | — | — | — |

## P-c: residue top-10 gần hai đầu cửa sổ

Residue trong 25 vị trí đầu hoặc cuối cửa sổ; nếu điểm không phụ thuộc vị trí thì tỉ lệ kỳ vọng là 0.089.

| Model, seed | Top-10 gần đầu cửa sổ | Tỉ lệ |
|---|---|---|
| ESM2+Probe+MCNN s2026 | 0/60 | 0.000 |
| ESM2+Probe+MCNN s2027 | 0/60 | 0.000 |
| ESM2+Probe+MCNN s2028 | 0/60 | 0.000 |
| DeepCoF-MCNN s2026 | 0/60 | 0.000 |
| DeepCoF-MCNN s2027 | 0/60 | 0.000 |
| DeepCoF-MCNN s2028 | 0/60 | 0.000 |
