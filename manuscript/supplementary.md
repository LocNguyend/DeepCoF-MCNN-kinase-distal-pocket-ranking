# Supplementary material

## Supplementary Table S1. The second pocket of AURKA by method

Supplementary Table S1 gives, for each method and seed on the sequence-cluster split, the candidates for AURKA, the highest Jaccard index of a candidate with the second pocket (unknown residues removed from both), and the reference pocket that a candidate was matched to, with mean-shift. The candidates of the methods are those of the run of mean-shift on AURKA, and the residues of the second pocket are those of the Methods.

**Table S1. The second pocket of AURKA among the candidate pockets of each method with mean-shift (a candidate is matched to one reference pocket only; the rank is that of the candidate with the highest Jaccard index with the second pocket)**

| Grouping | Method | Seed | Candidates | Highest Jaccard index of a candidate with the second pocket | Rank of that candidate | Reference pocket matched by a candidate |
|---|---|---|---:|---:|---:|---|
| Mean-shift | P2Rank | – | 9 | 0.00 | – | pocket 6 (candidate 7, 0.30) |
| Mean-shift | Probe-only, fragments alone (c0) | – | 2 | 0.33 | 1 | pocket 2 (candidate 1, 0.33) |
| Mean-shift | Probe-only, with ADP (c1) | – | 2 | 0.26 | 1 | pocket 3 (candidate 1, 0.40) |
| Mean-shift | ESM2+Probe+MCNN | 2026 | 3 | 0.20 | 1 | pocket 3 (candidate 1, 0.50); pocket 5 (candidate 2, 0.27) |
| Mean-shift | ESM2+Probe+MCNN | 2027 | 4 | 0.20 | 2 | pocket 3 (candidate 1, 0.50); pocket 5 (candidate 3, 0.50) |
| Mean-shift | ESM2+Probe+MCNN | 2028 | 3 | 0.14 | 2 | pocket 3 (candidate 2, 0.40) |
| Mean-shift | DeepCoF-MCNN | 2026 | 4 | 0.26 | 1 | pocket 3 (candidate 1, 0.40) |
| Mean-shift | DeepCoF-MCNN | 2027 | 5 | 0.14 | 1 | pocket 3 (candidate 1, 0.50); pocket 5 (candidate 3, 0.39) |
| Mean-shift | DeepCoF-MCNN | 2028 | 4 | 0.33 | 1 | pocket 2 (candidate 1, 0.33); pocket 7 (candidate 2, 0.39) |

## Supplementary Table S2. The ADP of the condition with ADP

**Table S2. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**

| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 124 | 126 | 108 | 41 of 44 | 0.93 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 123 | 125 | 107 | 41 of 43 | 0.93 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | – | 0.93 | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |

## Supplementary Tables S3 to S5. Coverage, AURKA on an experimental structure and mean-shift in detail

Table S3 gives the coverage of the reference pockets with mean-shift, Table S4 the check of AURKA on an experimental structure and Table S5 the sensitivity of mean-shift. Table S4 is over one kinase and the other two over 43 kinases and 114 reference pockets. Tables S3 and S5 use the same matching as Table 12. No test is run.

**Table S3. Reference pockets matched among the three and the ten highest-ranked candidates (of 114), with candidates built by mean-shift on the sequence-cluster split (one run, or mean over three training seeds)**

| Method | Split | Top-3 | Top-10 |
|---|---|---|---|
| P2Rank | not used | 10.0 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 11.0 | 11.0 |
| Probe-only, with ADP (c1) | not used | 12.0 | 12.0 |
| DeepCoF-MCNN | sequence clusters | 16.7 | 21.7 |
| ESM2+Probe+MCNN | sequence clusters | 10.0 | 16.0 |

**Table S4. Hits on AURKA, one kinase, with the structure predicted by Boltz-2 and with the experimental structure 4J8N (the T287D form), with candidates built by mean-shift: for each method four digits, the hits at Top-1, Top-3, Top-5 and Top-10, as 0 or 1 for P2Rank and the probe-only baselines and as the number of the three seeds that hit for the two models; the left value of each cell is on the structure of Boltz-2 and the right value on 4J8N**

| Method | Hits (Top-1, Top-3, Top-5, Top-10): Boltz-2 structure / 4J8N |
|---|---|
| P2Rank | 0001 / 0111 |
| Probe-only, fragments alone (c0) | 1111 / 1111 |
| Probe-only, with ADP (c1) | 1111 / 1111 |
| ESM2+Probe+MCNN | 2333 / 3333 |
| DeepCoF-MCNN | 3333 / 3333 |

**Table S5. Top-3 and Top-10 hit rates of DeepCoF-MCNN and ESM2+Probe+MCNN with candidates built by mean-shift at widths σ of 3 to 6 Å, with hard assignment or with τ = 0.3 (mean over three training seeds, sequence-cluster split)**

|  | σ = 3 Å, hard | σ = 3 Å, τ = 0.3 | σ = 4 Å, hard | σ = 4 Å, τ = 0.3 | σ = 5 Å, hard | σ = 5 Å, τ = 0.3 | σ = 6 Å, hard | σ = 6 Å, τ = 0.3 |
|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN Top-3 | 0.256 | 0.271 | 0.310 | 0.326 | 0.287 | 0.279 | 0.186 | 0.163 |
| DeepCoF-MCNN Top-10 | 0.341 | 0.380 | 0.395 | 0.403 | 0.310 | 0.318 | 0.202 | 0.178 |
| ESM2+Probe+MCNN Top-3 | 0.178 | 0.186 | 0.209 | 0.202 | 0.186 | 0.194 | 0.163 | 0.171 |
| ESM2+Probe+MCNN Top-10 | 0.287 | 0.302 | 0.318 | 0.326 | 0.209 | 0.217 | 0.163 | 0.171 |
