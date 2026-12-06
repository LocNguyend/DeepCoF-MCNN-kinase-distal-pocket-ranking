# Supplementary material

## Supplementary Tables S1 to S9. Other ways of building and matching candidate pockets

These nine combinations are an exploratory check whose rules are in the Methods (pocket-level ranking); they were written in a dated file before the run. All are over 43 kinases and 114 reference pockets. Rows of DeepCoF-MCNN and ESM2+Probe+MCNN are means over three training seeds, and the row of random residue scores is the mean of 20 draws. The removal of the ATP candidate is the same in all nine. The random scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, which keeps its own pockets. No test is run.

**Table S1. Candidates by single linkage at 8 Å (the construction declared first); match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.143 | 0.143 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.062 | 0.070 | 0.070 | 0.070 | 0.000 | 0.000 | 3.0 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.054 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| Random residue scores | not used | 2.5 | 0.000 | 0.002 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the construction declared first); match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.186 | 0.186 | 0.186 | 0.186 | 0.143 | 0.143 | 8.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.233 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.124 | 0.147 | 0.147 | 0.147 | 0.048 | 0.048 | 6.3 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.186 | 0.194 | 0.194 | 0.194 | 0.000 | 0.000 | 9.0 |
| Random residue scores | not used | 2.5 | 0.065 | 0.124 | 0.141 | 0.144 | 0.054 | 0.071 | 6.5 |

**Table S3. Candidates by single linkage at 8 Å (the construction declared first); match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.093 | 0.093 | 0.093 | 0.093 | 0.071 | 0.071 | 4.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.093 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.016 | 0.023 | 0.023 | 0.023 | 0.024 | 0.024 | 1.0 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| Random residue scores | not used | 2.5 | 0.007 | 0.016 | 0.020 | 0.020 | 0.011 | 0.014 | 0.8 |

**Table S4. Candidates by single linkage at 5 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.143 | 0.143 | 7.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.163 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.070 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.3 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.116 | 0.155 | 0.163 | 0.163 | 0.024 | 0.024 | 8.0 |
| Random residue scores | not used | 3.2 | 0.014 | 0.035 | 0.045 | 0.048 | 0.046 | 0.064 | 2.1 |

**Table S5. Candidates by single linkage at 5 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.256 | 0.279 | 0.279 | 0.279 | 0.286 | 0.286 | 12.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.209 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.140 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.7 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.163 | 0.287 | 0.287 | 0.287 | 0.071 | 0.071 | 14.3 |
| Random residue scores | not used | 3.2 | 0.076 | 0.187 | 0.224 | 0.227 | 0.121 | 0.171 | 12.4 |

**Table S6. Candidates by single linkage at 5 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.116 | 0.140 | 0.140 | 0.140 | 0.071 | 0.071 | 6.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.016 | 0.047 | 0.047 | 0.047 | 0.048 | 0.048 | 2.0 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.031 | 0.062 | 0.062 | 0.062 | 0.024 | 0.024 | 2.7 |
| Random residue scores | not used | 3.2 | 0.012 | 0.036 | 0.045 | 0.045 | 0.025 | 0.032 | 2.0 |

**Table S7. Candidates by peeling at 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.124 | 0.202 | 0.279 | 0.318 | 0.071 | 0.119 | 17.3 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.163 | 0.295 | 0.364 | 0.388 | 0.048 | 0.095 | 24.7 |
| Random residue scores | not used | 6.5 | 0.014 | 0.041 | 0.066 | 0.090 | 0.046 | 0.125 | 4.5 |

**Table S8. Candidates by peeling at 8 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.163 | 0.302 | 0.372 | 0.395 | 0.286 | 0.357 | 23.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.442 | 0.465 | 0.488 | 0.071 | 0.143 | 30.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.140 | 0.318 | 0.450 | 0.581 | 0.048 | 0.238 | 39.7 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.202 | 0.465 | 0.620 | 0.674 | 0.095 | 0.333 | 50.3 |
| Random residue scores | not used | 6.5 | 0.066 | 0.198 | 0.309 | 0.390 | 0.139 | 0.311 | 24.6 |

**Table S9. Candidates by peeling at 8 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.116 | 0.163 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.093 | 0.209 | 0.279 | 0.302 | 0.071 | 0.071 | 13.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.047 | 0.085 | 0.147 | 0.194 | 0.024 | 0.119 | 9.3 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.039 | 0.140 | 0.248 | 0.318 | 0.048 | 0.048 | 15.3 |
| Random residue scores | not used | 6.5 | 0.012 | 0.030 | 0.059 | 0.086 | 0.025 | 0.086 | 4.0 |

## Supplementary Tables S10 to S14. Checks declared with the pocket rules

Each check changes one setting of the rules with single linkage at 8 Å, the construction declared first (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of DeepCoF-MCNN and ESM2+Probe+MCNN are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and to the match. No random baseline was declared for these checks, and no test is run.

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.8 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.4 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.4 | 0.085 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.062 ± 0.036 | 0.093 ± 0.070 | 0.093 ± 0.070 | 0.093 ± 0.070 | – |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.5 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.2 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | – |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 9.8 | 0.093 | 0.326 | 0.465 | 0.698 | 0.189–0.457 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.140 | 0.140 | 0.140 | 0.140 | 0.028–0.245 |
| Probe-only, with ADP (c1) | not used | 1 | 1.1 | 0.209 | 0.233 | 0.233 | 0.233 | 0.083–0.365 |
| DeepCoF-MCNN | sequence clusters | 3 | 0.9 | 0.240 ± 0.059 | 0.256 ± 0.047 | 0.256 ± 0.047 | 0.256 ± 0.047 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 0.8 | 0.186 ± 0.062 | 0.194 ± 0.067 | 0.194 ± 0.067 | 0.194 ± 0.067 | – |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.5 | 0.000 | 0.070 | 0.093 | 0.140 | 0.000–0.143 |
| Probe-only, fragments alone (c0) | not used | 1 | 1.5 | 0.000 | 0.023 | 0.023 | 0.023 | 0.000–0.086 |
| Probe-only, with ADP (c1) | not used | 1 | 1.7 | 0.070 | 0.093 | 0.093 | 0.093 | 0.000–0.173 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.2 | 0.008 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.016 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |

**Table S14. Hit rates with mean contact frequency in the probe-only baseline**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.5 | 0.163 | 0.209 | 0.209 | 0.209 | 0.086–0.326 |

## Supplementary Table S15. Coverage and the removed ATP candidate with single linkage at 8 Å

**Table S15. Distinct reference pockets matched among the k highest-ranked candidates (of 114), and the kinases (of 43) in which a candidate matching the ATP core was removed (means over three training seeds for DeepCoF-MCNN and ESM2+Probe+MCNN)**

| Method | Split | Matched at Top-1 | Matched at Top-3 | Matched at Top-5 | Matched at Top-10 | ATP candidate removed (kinases of 43) | ATP candidate removed at rank 1 |
|---|---|---|---|---|---|---|---|
| P2Rank | not used | 3.0 | 10.0 | 12.0 | 17.0 | 31.0 | 22.0 |
| Probe-only, fragments alone (c0) | not used | 5.0 | 5.0 | 5.0 | 5.0 | 37.0 | 37.0 |
| Probe-only, with ADP (c1) | not used | 6.0 | 7.0 | 7.0 | 7.0 | 8.0 | 7.0 |
| DeepCoF-MCNN | sequence clusters | 2.3 ± 0.6 | 3.3 ± 0.6 | 3.3 ± 0.6 | 3.3 ± 0.6 | 0.7 ± 1.2 | 0.7 ± 1.2 |
| ESM2+Probe+MCNN | sequence clusters | 2.7 ± 1.5 | 3.0 ± 2.0 | 3.0 ± 2.0 | 3.0 ± 2.0 | 4.0 ± 1.0 | 4.0 ± 1.0 |

## Supplementary Table S16. The second pocket of AURKA by method

Supplementary Table S16 gives, for each method and seed on the sequence-cluster split, the candidates for AURKA, the highest Jaccard index of a candidate with the second pocket (unknown residues removed from both), and the reference pocket that a candidate was matched to, with mean-shift and with single linkage at 8 Å. The candidates of the methods are those of the pocket tables of the server (c1_pockets) for single linkage and those of the run of mean-shift on AURKA for mean-shift, and the residues of the second pocket are those of the Methods.

**Table S16. The second pocket of AURKA among the candidate pockets of each method with mean-shift and with single linkage at 8 Å (a candidate is matched to one reference pocket only; the rank is that of the candidate with the highest Jaccard index with the second pocket)**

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
| Single linkage | P2Rank | – | 9 | 0.00 | – | pocket 6 (candidate 7, 0.30) |
| Single linkage | Probe-only, fragments alone (c0) | – | 1 | 0.20 | 1 | none |
| Single linkage | Probe-only, with ADP (c1) | – | 1 | 0.26 | 1 | pocket 3 (0.40) |
| Single linkage | ESM2+Probe+MCNN | 2026 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| Single linkage | ESM2+Probe+MCNN | 2027 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| Single linkage | ESM2+Probe+MCNN | 2028 | 1 | 0.09 | 1 | none |
| Single linkage | DeepCoF-MCNN | 2026 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| Single linkage | DeepCoF-MCNN | 2027 | 1 | 0.20 | 1 | none |
| Single linkage | DeepCoF-MCNN | 2028 | 1 | 0.26 | 1 | pocket 3 (0.33) |

## Supplementary Table S17. The ADP of the condition with ADP

**Table S17. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**

| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 124 | 126 | 108 | 41 of 44 | 0.93 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 123 | 125 | 107 | 41 of 43 | 0.93 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | – | 0.93 | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |

## Supplementary Tables S18 to S23. Other constructions of candidates, mean-shift in detail and AURKA on an experimental structure

Tables S18 and S20 are checks that change one setting of the rules with single linkage at 8 Å, and their rules were written in a dated file before the run (Methods, pocket-level ranking); Table S19 gives the coverage with mean-shift and with density peaks, Table S21 the table of single linkage, Table S22 the check of AURKA on an experimental structure and Table S23 the sensitivity of mean-shift, and Table S25 the values of density peaks. All are over 43 kinases and 114 reference pockets. Tables S18 to S23 use the same matching as Table 11; in Table S20 the first column is single linkage at 8 Å, and the other two columns keep the unknown residues of the classes A and C in the candidates and in the match, with the reference pockets as they are (first) or reduced to their verified residues (second). No test is run.

**Table S18. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.028–0.288 |
| Probe-only, with ADP (c1) | not used | 1 | 1.6 | 0.140 | 0.186 | 0.186 | 0.186 | 0.057–0.294 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.6 | 0.078 ± 0.027 | 0.116 ± 0.047 | 0.116 ± 0.047 | 0.116 ± 0.047 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.6 | 0.070 ± 0.047 | 0.116 ± 0.081 | 0.116 ± 0.081 | 0.116 ± 0.081 | – |

**Table S19. Reference pockets matched among the three and the ten highest-ranked candidates (of 114), with candidates built by density peaks and by mean-shift on the sequence-cluster split (one run, or mean over three training seeds)**

| Method | Split | Density peaks, Top-3 | Density peaks, Top-10 | Mean-shift, Top-3 | Mean-shift, Top-10 |
|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 17.0 | 10.0 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 10.0 | 10.0 | 11.0 | 11.0 |
| Probe-only, with ADP (c1) | not used | 11.0 | 12.0 | 12.0 | 12.0 |
| DeepCoF-MCNN | sequence clusters | 14.3 | 19.3 | 16.7 | 21.7 |
| ESM2+Probe+MCNN | sequence clusters | 10.3 | 13.7 | 10.0 | 16.0 |

**Table S20. Top-3 hit rate with single linkage at 8 Å when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**

| Method | Split | Single linkage at 8 Å | Unknown residues of classes A and C kept, reference pockets as they are | Unknown residues of classes A and C kept, reference pockets reduced to verified residues |
|---|---|---|---|---|
| P2Rank | not used | 0.209 | 0.209 | 0.209 |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 |
| DeepCoF-MCNN | sequence clusters | 0.078 ± 0.013 | 0.070 ± 0.023 | 0.070 ± 0.023 |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 |

**Table S21. Top-k pocket hit rate on 43 kinases with candidates built by single linkage at 8 Å, the construction declared first (one run with its 95% cluster-bootstrap interval of Top-3, or mean ± standard deviation over three training seeds)**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.085 ± 0.013 | 0.093 ± 0.023 | 0.093 ± 0.023 | 0.093 ± 0.023 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.140 ± 0.000 | 0.155 ± 0.013 | 0.155 ± 0.013 | 0.155 ± 0.013 | – |

**Table S22. Hits on AURKA, one kinase, with the structure predicted by Boltz-2 and with the experimental structure 4J8N (the T287D form), with candidates built by mean-shift, by density peaks and by single linkage: for each method four digits, the hits at Top-1, Top-3, Top-5 and Top-10, as 0 or 1 for P2Rank and the probe-only baselines and as the number of the three seeds that hit for the two models; the left value of each cell is on the structure of Boltz-2 and the right value on 4J8N**

| Method | Mean-shift | Density peaks | Single linkage |
|---|---|---|---|
| P2Rank | 0001 / 0111 | 0001 / 0111 | 0001 / 0111 |
| Probe-only, fragments alone (c0) | 1111 / 1111 | 1111 / 1111 | 0000 / 0000 |
| Probe-only, with ADP (c1) | 1111 / 1111 | 1111 / 1111 | 1111 / 1111 |
| ESM2+Probe+MCNN | 2333 / 3333 | 1222 / 3333 | 2222 / 2222 |
| DeepCoF-MCNN | 3333 / 3333 | 3333 / 3333 | 2222 / 2222 |

**Table S23. Top-3 and Top-10 hit rates of DeepCoF-MCNN and ESM2+Probe+MCNN with candidates built by mean-shift at widths σ of 3 to 6 Å, with hard assignment or with τ = 0.3, beside density peaks (mean over three training seeds, sequence-cluster split)**

|  | Density peaks | σ = 3 Å, hard | σ = 3 Å, τ = 0.3 | σ = 4 Å, hard | σ = 4 Å, τ = 0.3 | σ = 5 Å, hard | σ = 5 Å, τ = 0.3 | σ = 6 Å, hard | σ = 6 Å, τ = 0.3 |
|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN Top-3 | 0.302 | 0.256 | 0.271 | 0.310 | 0.326 | 0.287 | 0.279 | 0.186 | 0.163 |
| DeepCoF-MCNN Top-10 | 0.380 | 0.341 | 0.380 | 0.395 | 0.403 | 0.310 | 0.318 | 0.202 | 0.178 |
| ESM2+Probe+MCNN Top-3 | 0.225 | 0.178 | 0.186 | 0.209 | 0.202 | 0.186 | 0.194 | 0.163 | 0.171 |
| ESM2+Probe+MCNN Top-10 | 0.287 | 0.287 | 0.302 | 0.318 | 0.326 | 0.209 | 0.217 | 0.163 | 0.171 |

## Supplementary Tables S24 and S25. Single linkage at 8 Å, the construction declared first, and the checks declared with it, and density peaks at 8 Å

Supplementary Table S24 gives the Top-3 hit rate of the methods on the 43 kinases with candidates built by single linkage at 8 Å, the construction declared first, and under the checks that the rules declared with it, each check changing one setting. The checks were declared and run for single linkage only, and they were not run with density peaks or with mean-shift.

**Table S24. Top-3 pocket hit rate with candidates built by single linkage at 8 Å (first column) and under the checks declared with it, 43 kinases, each other column changing one setting of it (one run, or mean ± standard deviation over three training seeds; –, not applicable)**

| Method | Split | Single linkage at 8 Å | 40 starting residues | 100 starting residues | Jaccard 0.1 | Jaccard 0.5 | Mean contact frequency |
|---|---|---|---|---|---|---|---|
| P2Rank | not used | 0.209 | – | – | 0.326 | 0.070 | – |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 | 0.140 | 0.023 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 | 0.233 | 0.093 | 0.209 |
| DeepCoF-MCNN | sequence clusters | 0.078 ± 0.013 | 0.147 ± 0.013 | 0.054 ± 0.013 | 0.256 ± 0.047 | 0.023 ± 0.023 | – |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.047 | 0.093 ± 0.070 | 0.062 ± 0.036 | 0.194 ± 0.067 | 0.023 ± 0.023 | – |

Supplementary Table S25 gives the values of density peaks at 8 Å, the construction that was the main one before mean-shift was chosen, on both splits and with the number of candidates per kinase.

**Table S25. Top-k pocket hit rate and Top-3 by stratum with candidates built by density peaks at 8 Å, 43 kinases (one run, or mean ± standard deviation over three training seeds; the domain-cluster folds only for the two models trained on them)**

| Method | Folds | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 |
|---|---|---:|---|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.129 | 0.118 | 0.214 |
| Probe-only, fragments alone (c0) | not used | 1.6 | 0.209 | 0.233 | 0.233 | 0.233 | 0.194 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 2.5 | 0.186 | 0.256 | 0.256 | 0.256 | 0.226 | 0.176 | 0.071 |
| DeepCoF-MCNN | sequence clusters | 4.4 | 0.178 ± 0.013 | 0.302 ± 0.000 | 0.380 ± 0.036 | 0.380 ± 0.036 | 0.323 ± 0.056 | 0.098 ± 0.034 | 0.095 ± 0.109 |
| DeepCoF-MCNN | domain clusters | 4.0 | 0.101 ± 0.013 | 0.264 ± 0.036 | 0.310 ± 0.036 | 0.310 ± 0.036 | 0.269 ± 0.049 | 0.078 ± 0.034 | 0.119 ± 0.041 |
| ESM2+Probe+MCNN | sequence clusters | 3.8 | 0.109 ± 0.036 | 0.225 ± 0.054 | 0.271 ± 0.048 | 0.287 ± 0.059 | 0.226 ± 0.032 | 0.118 ± 0.059 | 0.048 ± 0.082 |
| ESM2+Probe+MCNN | domain clusters | 4.3 | 0.163 ± 0.000 | 0.256 ± 0.023 | 0.287 ± 0.036 | 0.287 ± 0.036 | 0.280 ± 0.019 | 0.098 ± 0.068 | 0.071 ± 0.000 |

With single linkage the two models offered 1.1 to 1.2 candidates per kinase and the probe-only baselines 0.7 and 1.5, and the Top-3 hit rate on the sequence-cluster split was 0.078 ± 0.013 for DeepCoF-MCNN and 0.070 ± 0.047 for ESM2+Probe+MCNN, below the 0.163 and 0.116 of the probe-only baselines with and without ADP and the 0.209 of P2Rank, and on the domain-cluster split 0.093 ± 0.023 and 0.155 ± 0.013 (Supplementary Table S21). With 40 starting residues the Top-3 hit rate of DeepCoF-MCNN rose to 0.147 ± 0.013 and that of ESM2+Probe+MCNN to 0.093 ± 0.070 on the sequence-cluster split, and with 100 starting residues the two values were 0.054 ± 0.013 and 0.062 ± 0.036, so the number of starting residues moved the hit rate of DeepCoF-MCNN by up to 0.093. With the mean contact frequency, the Top-3 hit rate of the probe-only baseline with ADP rose from 0.163 to 0.209, the value of P2Rank, and that of the baseline with the fragments alone stayed at 0.116. The Jaccard threshold changed both the values and the order of the methods: on the sequence-cluster split the Top-3 hit rate at 0.1 was 0.326 for P2Rank, 0.256 ± 0.047 for DeepCoF-MCNN, 0.233 for the probe-only baseline with ADP, 0.194 ± 0.067 for ESM2+Probe+MCNN and 0.140 for the baseline with the fragments alone, and at 0.5 it was 0.093 for the baseline with ADP, 0.070 for P2Rank, 0.023 for the baseline with the fragments alone and 0.023 ± 0.023 for each model. With single linkage the three highest-ranked candidates matched 10 of the 114 reference pockets for P2Rank, 5 and 7 for the probe-only baselines with the fragments alone and with ADP, and 3.3 ± 0.6 for DeepCoF-MCNN and 3.0 ± 2.0 for ESM2+Probe+MCNN on the sequence-cluster split (Supplementary Table S15).

Linkage at 5 Å raised the number of candidates per kinase of DeepCoF-MCNN and ESM2+Probe+MCNN only to 1.8 and 1.9, against 4.7 to 7.2 with peeling (Supplementary Table S4). Single linkage at 6 Å instead of 8 Å gave DeepCoF-MCNN and ESM2+Probe+MCNN 1.6 candidates per kinase, Top-3 hit rates on the sequence-cluster split of 0.116 ± 0.047 for DeepCoF-MCNN and 0.116 ± 0.081 for ESM2+Probe+MCNN (Supplementary Table S18).

With single linkage, keeping the unknown residues of the classes A and C in the candidates and in the match left the Top-3 hit rate of P2Rank, of the two probe-only baselines and of ESM2+Probe+MCNN unchanged and lowered that of DeepCoF-MCNN from 0.078 to 0.070 (Supplementary Table S20). Reducing the reference pockets to their verified residues changed no value.
