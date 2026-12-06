# Supplementary material

## Supplementary Tables S1 to S9. Other ways of building and matching candidate pockets

These nine combinations are an exploratory check that was added after the results of the main text had been seen; the rules are in the Methods (pocket-level ranking). All are over 43 kinases and 114 reference pockets. Rows of the two models are means over three training seeds, and the row of random residue scores is the mean of 20 draws. The removal of the ATP candidate is the same in all nine. The random scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, which keeps its own pockets. No test is run.

**Table S1. Candidates by single linkage at 8 Å (the rule of the Methods); match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.143 | 0.143 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.070 | 0.101 | 0.101 | 0.101 | 0.000 | 0.000 | 4.3 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.070 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.2 | 0.070 | 0.101 | 0.101 | 0.101 | 0.000 | 0.000 | 4.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.070 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.071 | 0.071 | 2.0 |
| Random residue scores | not used | 2.5 | 0.000 | 0.002 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.186 | 0.186 | 0.186 | 0.186 | 0.143 | 0.143 | 8.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.233 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.093 | 0.124 | 0.124 | 0.124 | 0.000 | 0.000 | 5.3 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.085 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.2 | 0.101 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 5.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.085 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.0 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.132 | 0.171 | 0.171 | 0.171 | 0.000 | 0.000 | 7.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.132 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.3 |
| Random residue scores | not used | 2.5 | 0.065 | 0.124 | 0.141 | 0.144 | 0.054 | 0.071 | 6.5 |

**Table S3. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.093 | 0.093 | 0.093 | 0.093 | 0.071 | 0.071 | 4.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.093 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.024 | 0.024 | 1.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.2 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.024 | 0.024 | 1.7 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.023 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.008 | 0.023 | 0.023 | 0.023 | 0.071 | 0.071 | 1.3 |
| Random residue scores | not used | 2.5 | 0.007 | 0.016 | 0.020 | 0.020 | 0.011 | 0.014 | 0.8 |

**Table S4. Candidates by single linkage at 5 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.143 | 0.143 | 7.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.163 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.1 | 0.070 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 5.7 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.070 | 0.116 | 0.116 | 0.116 | 0.000 | 0.000 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.1 | 0.070 | 0.140 | 0.147 | 0.147 | 0.000 | 0.000 | 6.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.070 | 0.116 | 0.116 | 0.116 | 0.000 | 0.000 | 5.0 |
| ESM2+Probe+MCNN | domain clusters | 2.0 | 0.047 | 0.070 | 0.070 | 0.070 | 0.000 | 0.000 | 3.0 |
| DeepCoF-MCNN | domain clusters | 1.9 | 0.039 | 0.101 | 0.116 | 0.116 | 0.119 | 0.119 | 5.3 |
| Random residue scores | not used | 3.2 | 0.014 | 0.035 | 0.045 | 0.048 | 0.046 | 0.064 | 2.1 |

**Table S5. Candidates by single linkage at 5 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.256 | 0.279 | 0.279 | 0.279 | 0.286 | 0.286 | 12.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.209 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.1 | 0.132 | 0.217 | 0.225 | 0.225 | 0.000 | 0.000 | 11.3 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.132 | 0.256 | 0.256 | 0.256 | 0.048 | 0.048 | 12.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.1 | 0.132 | 0.217 | 0.233 | 0.233 | 0.000 | 0.000 | 11.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.132 | 0.256 | 0.256 | 0.256 | 0.048 | 0.048 | 12.0 |
| ESM2+Probe+MCNN | domain clusters | 2.0 | 0.163 | 0.225 | 0.225 | 0.225 | 0.024 | 0.048 | 12.3 |
| DeepCoF-MCNN | domain clusters | 1.9 | 0.171 | 0.279 | 0.295 | 0.295 | 0.119 | 0.119 | 13.3 |
| Random residue scores | not used | 3.2 | 0.076 | 0.187 | 0.224 | 0.227 | 0.121 | 0.171 | 12.4 |

**Table S6. Candidates by single linkage at 5 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.116 | 0.140 | 0.140 | 0.140 | 0.071 | 0.071 | 6.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.1 | 0.054 | 0.093 | 0.093 | 0.093 | 0.000 | 0.000 | 4.0 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.047 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.1 | 0.054 | 0.085 | 0.093 | 0.093 | 0.000 | 0.000 | 4.0 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.047 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | domain clusters | 2.0 | 0.047 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| DeepCoF-MCNN | domain clusters | 1.9 | 0.031 | 0.078 | 0.085 | 0.085 | 0.119 | 0.119 | 4.0 |
| Random residue scores | not used | 3.2 | 0.012 | 0.036 | 0.045 | 0.045 | 0.025 | 0.032 | 2.0 |

**Table S7. Candidates by peeling at 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.109 | 0.248 | 0.333 | 0.349 | 0.000 | 0.071 | 17.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.124 | 0.217 | 0.279 | 0.326 | 0.024 | 0.048 | 17.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.4 | 0.116 | 0.256 | 0.302 | 0.326 | 0.000 | 0.071 | 17.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.124 | 0.217 | 0.279 | 0.326 | 0.024 | 0.048 | 17.0 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.147 | 0.271 | 0.295 | 0.349 | 0.095 | 0.095 | 19.7 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.070 | 0.209 | 0.271 | 0.333 | 0.071 | 0.167 | 18.3 |
| Random residue scores | not used | 6.5 | 0.014 | 0.041 | 0.066 | 0.090 | 0.046 | 0.125 | 4.5 |

**Table S8. Candidates by peeling at 8 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.163 | 0.302 | 0.372 | 0.395 | 0.286 | 0.357 | 23.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.442 | 0.465 | 0.488 | 0.071 | 0.143 | 30.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.163 | 0.442 | 0.550 | 0.612 | 0.000 | 0.190 | 40.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.186 | 0.372 | 0.527 | 0.651 | 0.024 | 0.167 | 40.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.4 | 0.178 | 0.457 | 0.550 | 0.620 | 0.000 | 0.167 | 40.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.186 | 0.372 | 0.527 | 0.651 | 0.024 | 0.167 | 40.7 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.225 | 0.411 | 0.504 | 0.605 | 0.119 | 0.167 | 44.0 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.124 | 0.403 | 0.488 | 0.620 | 0.190 | 0.333 | 42.7 |
| Random residue scores | not used | 6.5 | 0.066 | 0.198 | 0.309 | 0.390 | 0.139 | 0.311 | 24.6 |

**Table S9. Candidates by peeling at 8 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.116 | 0.163 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.093 | 0.209 | 0.279 | 0.302 | 0.071 | 0.071 | 13.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.078 | 0.171 | 0.233 | 0.248 | 0.000 | 0.071 | 11.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.047 | 0.093 | 0.124 | 0.163 | 0.000 | 0.024 | 7.3 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.4 | 0.093 | 0.178 | 0.217 | 0.240 | 0.000 | 0.071 | 11.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.047 | 0.093 | 0.124 | 0.163 | 0.000 | 0.024 | 7.3 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.070 | 0.132 | 0.163 | 0.217 | 0.048 | 0.048 | 11.0 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.023 | 0.070 | 0.132 | 0.140 | 0.095 | 0.143 | 6.3 |
| Random residue scores | not used | 6.5 | 0.012 | 0.030 | 0.059 | 0.086 | 0.025 | 0.086 | 4.0 |

## Supplementary Tables S10 to S14. Checks declared with the pocket rules

Each check changes one setting of the rules of Table 4 (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of the two models are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and to the match. No random baseline was declared for these checks. No test is run.

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.8 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.4 | 0.140 | 0.163 | 0.029–0.269 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.070 | 0.147 | – | 0.147 | 0.147 | 0.108 | 0.176 | 0.000 | 0.108 | 0.176 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.4 | 0.070 | 0.093 | – | 0.093 | 0.093 | 0.086 | 0.078 | 0.000 | 0.086 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.070 | 0.155 | – | 0.155 | 0.155 | 0.118 | 0.176 | 0.000 | 0.118 | 0.176 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.4 | 0.070 | 0.093 | – | 0.093 | 0.093 | 0.086 | 0.078 | 0.000 | 0.086 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.3 | 0.047 | 0.085 | – | 0.085 | 0.085 | 0.065 | 0.098 | 0.000 | 0.065 | 0.098 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.4 | 0.023 | 0.039 | – | 0.039 | 0.039 | 0.043 | 0.000 | 0.048 | 0.043 | 0.000 | 0.048 |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.5 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.2 | 0.140 | 0.163 | 0.029–0.269 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.1 | 0.078 | 0.078 | – | 0.078 | 0.078 | 0.065 | 0.078 | 0.000 | 0.065 | 0.078 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.0 | 0.070 | 0.070 | – | 0.070 | 0.070 | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.1 | 0.078 | 0.078 | – | 0.078 | 0.078 | 0.065 | 0.078 | 0.000 | 0.065 | 0.078 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.0 | 0.070 | 0.070 | – | 0.070 | 0.070 | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.039 | 0.047 | – | 0.047 | 0.047 | 0.043 | 0.039 | 0.000 | 0.043 | 0.039 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.016 | 0.016 | – | 0.016 | 0.016 | 0.022 | 0.000 | 0.000 | 0.022 | 0.000 | 0.000 |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 9.8 | 0.093 | 0.326 | 0.189–0.457 | 0.465 | 0.698 | 0.323 | 0.118 | 0.286 | 0.710 | 0.353 | 0.429 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.140 | 0.140 | 0.028–0.245 | 0.140 | 0.140 | 0.032 | 0.118 | 0.214 | 0.032 | 0.118 | 0.214 |
| Probe-only, with ADP (c1) | not used | 1.1 | 0.209 | 0.233 | 0.083–0.365 | 0.233 | 0.233 | 0.194 | 0.176 | 0.071 | 0.194 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 0.9 | 0.202 | 0.225 | – | 0.225 | 0.225 | 0.226 | 0.157 | 0.000 | 0.226 | 0.157 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.0 | 0.217 | 0.240 | – | 0.240 | 0.240 | 0.247 | 0.137 | 0.024 | 0.247 | 0.137 | 0.024 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 0.9 | 0.209 | 0.233 | – | 0.233 | 0.233 | 0.237 | 0.157 | 0.000 | 0.237 | 0.157 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.0 | 0.217 | 0.240 | – | 0.240 | 0.240 | 0.247 | 0.137 | 0.024 | 0.247 | 0.137 | 0.024 |
| ESM2+Probe+MCNN | domain clusters | 0.8 | 0.202 | 0.240 | – | 0.240 | 0.240 | 0.183 | 0.176 | 0.119 | 0.183 | 0.176 | 0.119 |
| DeepCoF-MCNN | domain clusters | 0.9 | 0.155 | 0.186 | – | 0.186 | 0.186 | 0.161 | 0.078 | 0.167 | 0.161 | 0.078 | 0.167 |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 10.5 | 0.000 | 0.070 | 0.000–0.143 | 0.093 | 0.140 | 0.000 | 0.059 | 0.143 | 0.065 | 0.059 | 0.214 |
| Probe-only, fragments alone (c0) | not used | 1.5 | 0.000 | 0.023 | 0.000–0.086 | 0.023 | 0.023 | 0.000 | 0.059 | 0.000 | 0.000 | 0.059 | 0.000 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.070 | 0.093 | 0.000–0.173 | 0.093 | 0.093 | 0.032 | 0.118 | 0.071 | 0.032 | 0.118 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.008 | 0.023 | – | 0.023 | 0.023 | 0.011 | 0.039 | 0.000 | 0.011 | 0.039 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.008 | 0.023 | – | 0.023 | 0.023 | 0.011 | 0.039 | 0.000 | 0.011 | 0.039 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.000 | 0.023 | – | 0.023 | 0.023 | 0.000 | 0.059 | 0.000 | 0.000 | 0.059 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

**Table S14. Hit rates with mean contact frequency in the probe-only baseline**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.163 | 0.209 | 0.086–0.326 | 0.209 | 0.209 | 0.161 | 0.176 | 0.071 | 0.161 | 0.176 | 0.071 |

## Supplementary Table S15. Coverage and the removed ATP candidate under the rules of Table 4

**Table S15. Distinct reference pockets matched among the k highest-ranked candidates (of 114), and the kinases (of 43) in which a candidate matching the ATP core was removed (means over three training seeds for the two models)**

| Method | Split | Top-1 | Top-3 | Top-5 | Top-10 | ATP candidate removed | Of which at original rank 1 |
|---|---|---:|---:|---:|---:|---:|---:|
| P2Rank | not used | 3 | 10 | 12 | 17 | 31 | 22 |
| Probe-only, fragments alone (c0) | not used | 5 | 5 | 5 | 5 | 37 | 37 |
| Probe-only, with ADP (c1) | not used | 6 | 7 | 7 | 7 | 8 | 7 |
| ESM2+Probe+MCNN | sequence clusters | 3.0 | 4.3 | 4.3 | 4.3 | 0.7 | 0.7 |
| DeepCoF-MCNN | sequence clusters | 3.0 | 3.7 | 3.7 | 3.7 | 1.0 | 1.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 3.0 | 4.3 | 4.3 | 4.3 | 1.0 | 1.0 |
| DeepCoF-MCNN | sequence clusters, retrained | 3.0 | 3.7 | 3.7 | 3.7 | 1.0 | 1.0 |
| ESM2+Probe+MCNN | domain clusters | 1.7 | 2.7 | 2.7 | 2.7 | 0.3 | 0.3 |
| DeepCoF-MCNN | domain clusters | 1.0 | 2.0 | 2.0 | 2.0 | 0.3 | 0.3 |

## Supplementary results 1. Comparison of the six models on the 58 proteins with the binary label

Supplementary Table S16 gives the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC of the six models on the 58 proteins. The random level of these five measures is 0.0434, 0.0604, 0.0372, 0.0246 and 0.5006. The scores are test scores: every protein is scored once, out of fold, by the model of the fold whose test part holds it, and the validation proteins of a fold are used only to stop the training. ESM2+MLP was above the random level in all five measures, with a macro AUPR over clusters of 0.0861 ± 0.0033 against 0.0434.

**Table S16. Comparison of the six models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| ESM2+MLP | 3 seeds | 0.0861 ± 0.0033 | 0.1036 ± 0.0039 | 0.0697 ± 0.0026 | 0.0484 ± 0.0039 | 0.7014 ± 0.0512 |
| ESM2+MCNN | 3 seeds | 0.0873 ± 0.0034 | 0.1049 ± 0.0033 | 0.0698 ± 0.0018 | 0.0487 ± 0.0008 | 0.7162 ± 0.0056 |
| ESM2+Pairformer+MCNN | 3 seeds | 0.1015 ± 0.0047 | 0.1175 ± 0.0044 | 0.1021 ± 0.0034 | 0.0627 ± 0.0053 | 0.7798 ± 0.0069 |
| ESM2+Geometry+MCNN | 3 seeds | 0.0924 ± 0.0032 | 0.1078 ± 0.0024 | 0.0804 ± 0.0133 | 0.0533 ± 0.0010 | 0.7599 ± 0.0221 |
| ESM2+Probe+MCNN | 3 seeds | 0.1323 ± 0.0075 | 0.1444 ± 0.0045 | 0.0991 ± 0.0095 | 0.0704 ± 0.0026 | 0.7791 ± 0.0100 |
| DeepCoF-MCNN | 3 seeds | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |

In Supplementary Table S16 each row is one model of Table 3, and each cell is the mean ± standard deviation of the score over the three training seeds. The macro AUPR over clusters is the mean over the 45 clusters of the mean AUPR of the proteins of a cluster, and the macro AUPR over proteins is the mean over the 58 proteins of the AUPR of a protein, so in both a cluster or a protein has the same weight whatever its length. The micro AUPR and the AUROC pool the 35,188 residues of the 58 proteins, so a residue has the same weight, and the long proteins and the proteins with many positive residues count more. The macro and the micro scores differ although the label has one class, because the proteins differ in length and in the share of positive residues, which is 0.155 in fold 0 and 0.017 in fold 4 (Table 2). The micro AUPR without fold 0 leaves out the 9 proteins of fold 0, which hold 524 of the 1,295 positive residues (40.5%).

![Figure S1](figures/figure1_models.png)

**Figure S1. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the six models on the 58 proteins (mean of the curves of the three training seeds; grey dashed line, random level)**

Supplementary Figure S1 shows the ROC curve (A) and the precision–recall curve (B) of the pooled out-of-fold scores of the six models, which are the curves behind the AUROC and the micro AUPR of Supplementary Table S16. At a recall of 0.005 the precision was 0.2760 for ESM2+Probe+MCNN, 0.0937 for DeepCoF-MCNN and 0.0674 for ESM2+MLP, and at a false-positive rate of 0.2 the true-positive rate was 0.6533 for ESM2+Pairformer+MCNN, 0.5704 for DeepCoF-MCNN and 0.4293 for ESM2+MLP. A recall of 0.005 rests on about 6 of the 1,295 positive residues, so the precision is also given at a recall of 0.10, which rests on about 130: there it was 0.1237 for ESM2+Probe+MCNN, 0.1098 for DeepCoF-MCNN and 0.0804 for ESM2+MLP.

In comparison C1, DeepCoF-MCNN was above ESM2+MCNN by 0.0303, 0.0285, 0.0243, 0.0152 and 0.0469 in the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC, and the difference was larger than the larger standard deviation of the two models in all five measures. In comparison C2, ESM2+Pairformer+MCNN was above ESM2+MCNN by 0.0142, 0.0126, 0.0323, 0.0140 and 0.0636 in the same five measures, and the difference was larger than the larger standard deviation of the two models in all five measures. In comparison C3, ESM2+Geometry+MCNN was above ESM2+MCNN by 0.0051, 0.0029, 0.0106, 0.0046 and 0.0437 in the same five measures, and the difference was larger than the larger standard deviation of the two models in three of the five measures. In comparison C4, ESM2+Probe+MCNN was above ESM2+MCNN by 0.0450, 0.0395, 0.0293, 0.0217 and 0.0629 in the same five measures, and the difference was larger than the larger standard deviation of the two models in all five measures. ESM2+Probe+MCNN was also above DeepCoF-MCNN, the main model, in all five measures, by 0.0147, 0.0110, 0.0050, 0.0065 and 0.0160; the main model was named in the design of the study before any model was trained and is not chosen again here.

Supplementary Table S17 gives the five measures of the two controls of the Methods, with DeepCoF-MCNN and ESM2+MCNN of Supplementary Table S16 repeated so that each control can be read against the model it controls.

**Table S17. Controls for the Boltz-2 groups of DeepCoF-MCNN on the 58 proteins: each group shuffled across proteins, the three shuffled together, and an ESM2+MCNN of the same size with no Boltz-2 input (mean ± standard deviation over three training seeds)**

| Model | Parameters | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 250,307 | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |
| DeepCoF-MCNN, group S shuffled | 250,307 | 0.1175 ± 0.0048 | 0.1318 ± 0.0038 | 0.1093 ± 0.0015 | 0.0605 ± 0.0016 | 0.7880 ± 0.0090 |
| DeepCoF-MCNN, group G shuffled | 250,307 | 0.1192 ± 0.0061 | 0.1414 ± 0.0074 | 0.1151 ± 0.0077 | 0.0721 ± 0.0012 | 0.7722 ± 0.0086 |
| DeepCoF-MCNN, group Q shuffled | 250,307 | 0.0940 ± 0.0036 | 0.1131 ± 0.0047 | 0.0841 ± 0.0088 | 0.0570 ± 0.0017 | 0.7480 ± 0.0099 |
| DeepCoF-MCNN, three groups shuffled | 250,307 | 0.0921 ± 0.0068 | 0.1104 ± 0.0046 | 0.0828 ± 0.0174 | 0.0501 ± 0.0048 | 0.7314 ± 0.0406 |
| ESM2+MCNN | 124,289 | 0.0873 ± 0.0034 | 0.1049 ± 0.0033 | 0.0698 ± 0.0018 | 0.0487 ± 0.0008 | 0.7162 ± 0.0056 |
| ESM2+MCNN, windows 4, 8, 16, 32 and 64 | 249,729 | 0.0971 ± 0.0100 | 0.1130 ± 0.0087 | 0.0845 ± 0.0095 | 0.0511 ± 0.0018 | 0.7622 ± 0.0254 |

In Supplementary Table S17 every row has the same folds, the same three seeds and the same recipe as Supplementary Table S16, the first row is the main model itself, the four rows below it are that model with the named group or groups replaced by the features of another protein, and the last row is a model with no Boltz-2 input at all. Shuffling group Q lowered the macro AUPR over clusters of DeepCoF-MCNN from 0.1176 ± 0.0053 to 0.0940 ± 0.0036 and shuffling the three groups together lowered it to 0.0921 ± 0.0068, while shuffling group S left it at 0.1175 ± 0.0048 and shuffling group G at 0.1192 ± 0.0061. The two shuffles that cost nothing in that measure raised the two pooled measures instead: the micro AUPR was 0.1093 ± 0.0015 with group S shuffled and 0.1151 ± 0.0077 with group G shuffled, against 0.0941 ± 0.0073 of the model that is controlled, and the AUROC was 0.7880 ± 0.0090 with group S shuffled against 0.7631 ± 0.0116. The ESM2+MCNN of 249,729 parameters with no Boltz-2 input was above the ESM2+MCNN of 124,289 parameters in all five measures and reached 0.0971 ± 0.0100 in the macro AUPR over clusters and 0.7622 ± 0.0254 in the AUROC. Of the 0.0303 by which DeepCoF-MCNN is above ESM2+MCNN in the macro AUPR over clusters, 0.0098 is reached by that model without any Boltz-2 input, and the difference between it and DeepCoF-MCNN is 0.0009 in the AUROC, which is smaller than its own standard deviation of 0.0254, and 0.0096 in the micro AUPR, which is about the size of its own standard deviation of 0.0095.

## Supplementary results 2. Comparison of the settings of the multi-scale block

Supplementary Table S18 gives the seven sets of windows of the multi-scale convolutional block of DeepCoF-MCNN that were run at the block width of 1,280, with the number of parameters, the validation AUPR that was used for the choice of the setting and the test scores next to it.

**Table S18. Comparison of seven sets of windows of the multi-scale convolutional block of DeepCoF-MCNN, at the block width of 1,280, evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**

| Windows | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |
|---|---:|---:|---:|---:|---:|
| 4, 8 | 228,547 | 0.1477 ± 0.0072 | 0.1161 ± 0.0262 | 0.1157 ± 0.0036 | 0.7781 ± 0.0042 |
| 2, 4, 8 | 232,387 | 0.1444 ± 0.0100 | 0.1269 ± 0.0137 | 0.1218 ± 0.0069 | 0.7862 ± 0.0057 |
| 4, 8, 16 (default) | 250,307 | 0.1466 ± 0.0153 | 0.0941 ± 0.0073 | 0.1176 ± 0.0053 | 0.7631 ± 0.0116 |
| 8, 16, 32 | 286,147 | 0.1462 ± 0.0095 | 0.1252 ± 0.0073 | 0.1148 ± 0.0043 | 0.7822 ± 0.0061 |
| 16, 32, 64 | 357,827 | 0.1407 ± 0.0083 | 0.1144 ± 0.0247 | 0.1186 ± 0.0035 | 0.7780 ± 0.0214 |
| 4, 8, 16, 32 | 292,547 | 0.1407 ± 0.0085 | 0.1361 ± 0.0066 | 0.1228 ± 0.0055 | 0.7817 ± 0.0103 |
| 4, 8, 16, 32, 64 | 375,747 | 0.1450 ± 0.0097 | 0.1023 ± 0.0130 | 0.1172 ± 0.0045 | 0.7749 ± 0.0208 |

In Supplementary Table S18 each row is one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues; the block width is held at 1,280, the width of the ESM-2 embedding. The validation AUPR of a row is the average precision of the validation proteins of a fold, averaged over the five folds and over the three seeds, and the three test columns are the scores of the 58 proteins out of fold; the test columns were not used for the choice of the setting. The number of parameters grows with the number and the size of the windows, from 228,547 to 375,747. The validation AUPR of the seven sets ranged from 0.1407 to 0.1477, the highest belonging to the windows 4 and 8 (0.1477 ± 0.0072) and the default, the windows 4, 8 and 16, reaching 0.1466 ± 0.0153; the seven values differ by less than the standard deviation of the default over the three seeds, and by the rule of the Methods the default was kept. The test micro AUPR of the seven sets ranged from 0.0941 to 0.1361, and the default had the lowest of the seven values (0.0941 ± 0.0073).

![Figure S2](figures/figure2_mcnn_windows.png)

**Figure S2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the seven sets of windows of Supplementary Table S18 on the 58 proteins (mean of the curves of the three training seeds; the seven sets differ in colour and in line style; grey dashed line, random level)**

Supplementary Figure S2 shows the curves behind the test AUROC and the test micro AUPR of Supplementary Table S18: at a recall of 0.005 the precision of the seven sets ranged from 0.0867 to 0.3352, at a recall of 0.10 from 0.1098 to 0.2287, the lowest of the seven belonging to the default set, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.5704 to 0.6402.

Supplementary Table S19 gives the four block widths that were run at the default set of windows, 4, 8 and 16, with the same columns as Supplementary Table S18.

**Table S19. Comparison of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, at the default set of windows (4, 8 and 16), evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**

| Block width | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |
|---:|---:|---:|---:|---:|---:|
| 64 | 120,707 | 0.1168 ± 0.0028 | 0.1022 ± 0.0172 | 0.1017 ± 0.0049 | 0.7623 ± 0.0212 |
| 128 | 213,827 | 0.1113 ± 0.0011 | 0.0854 ± 0.0102 | 0.1013 ± 0.0047 | 0.7504 ± 0.0604 |
| 256 | 400,067 | 0.1095 ± 0.0063 | 0.0952 ± 0.0053 | 0.1049 ± 0.0033 | 0.7739 ± 0.0208 |
| 1,280 (default) | 250,307 | 0.1466 ± 0.0153 | 0.0941 ± 0.0073 | 0.1176 ± 0.0053 | 0.7631 ± 0.0116 |

In Supplementary Table S19 each row is one block width, which is the number of numbers that the block keeps for each residue, so a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block. The number of parameters is not ordered by the width (120,707 at the width 64, 213,827 at 128, 400,067 at 256 and 250,307 at 1,280), because a width below 1,280 adds a linear map from the 1,280 numbers of the embedding to the width of the block, which the width of 1,280 does not need. The width of 1,280 had the highest validation AUPR of the four (0.1466 ± 0.0153 against 0.1095 to 0.1168), while the test micro AUPR of the four widths ranged from 0.0854 to 0.1022 and the width of 1,280 reached 0.0941 ± 0.0073.

![Figure S3](figures/figure3_mcnn_width.png)

**Figure S3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the four block widths of Supplementary Table S19 on the 58 proteins (mean of the curves of the three training seeds; grey dashed line, random level)**

Supplementary Figure S3 shows the curves behind the test AUROC and the test micro AUPR of Supplementary Table S19: at a recall of 0.005 the precision of the four widths ranged from 0.0937 to 0.1947, at a recall of 0.10 from 0.0925 to 0.1476, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.5362 to 0.5704.

Supplementary Table S20 repeats the four widths for each of the four sets of windows that were run at every width, with the validation AUPR alone, which is the measure that the choice of the setting used.

**Table S20. Validation AUPR of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, for each of the four sets of windows run at every width (mean ± standard deviation over three training seeds)**

| Windows | Width 64 | Width 128 | Width 256 | Width 1,280 |
|---|---:|---:|---:|---:|
| 4, 8 | 0.1168 ± 0.0046 | 0.1202 ± 0.0025 | 0.1129 ± 0.0060 | 0.1477 ± 0.0072 |
| 4, 8, 16 (default) | 0.1168 ± 0.0028 | 0.1113 ± 0.0011 | 0.1095 ± 0.0063 | 0.1466 ± 0.0153 |
| 4, 8, 16, 32 | 0.1174 ± 0.0074 | 0.1165 ± 0.0019 | 0.1164 ± 0.0060 | 0.1407 ± 0.0085 |
| 4, 8, 16, 32, 64 | 0.1170 ± 0.0071 | 0.1109 ± 0.0037 | 0.1125 ± 0.0079 | 0.1450 ± 0.0097 |

In Supplementary Table S20 each row is one set of windows and each column one block width, and a cell is the validation AUPR of that setting; the four values of the column of the width 1,280 are the four rows of Supplementary Table S18 that carry these sets of windows. In each of the four sets of windows the width of 1,280 had the highest validation AUPR, and the four values at that width (0.1407 to 0.1477) were above the twelve values at the widths 64, 128 and 256 (0.1095 to 0.1202). The test scores of the twelve settings with a width below 1,280 are in the result file of this comparison and are not repeated here, because the choice of the setting used the validation AUPR alone.

## Supplementary Table S21. The second pocket of AURKA by method

**Table S21. The second pocket of AURKA among the candidate pockets of each method under the rules of Table 4 (a candidate is matched to one reference pocket only; –, none)**

| Method | Split | Seed | Candidates | Rank of the candidate counted for the second pocket | Highest Jaccard index with the second pocket | Rank of that candidate | Reference pocket it is matched to |
|---|---|---|---:|---:|---:|---:|---|
| P2Rank | not used | – | 9 | – | 0.00 | – | – |
| Probe-only, fragments alone (c0) | not used | – | 1 | – | 0.20 | 1 | – |
| Probe-only, with ADP (c1) | not used | – | 1 | – | 0.26 | 1 | pocket 3 |
| ESM2+Probe+MCNN | sequence clusters | 2026 | 1 | 1 | 0.33 | 1 | second pocket |
| ESM2+Probe+MCNN | sequence clusters | 2027 | 1 | 1 | 0.41 | 1 | second pocket |
| ESM2+Probe+MCNN | sequence clusters | 2028 | 2 | – | 0.26 | 1 | pocket 3 |
| DeepCoF-MCNN | sequence clusters | 2026 | 1 | – | 0.26 | 1 | pocket 3 |
| DeepCoF-MCNN | sequence clusters | 2027 | 1 | – | 0.20 | 1 | pocket 3 |
| DeepCoF-MCNN | sequence clusters | 2028 | 1 | – | 0.09 | 1 | pocket 3 |
| ESM2+Probe+MCNN | domain clusters | 2026 | 1 | – | 0.20 | 1 | – |
| ESM2+Probe+MCNN | domain clusters | 2027 | 1 | 1 | 0.26 | 1 | second pocket |
| ESM2+Probe+MCNN | domain clusters | 2028 | 1 | – | 0.21 | 1 | pocket 3 |
| DeepCoF-MCNN | domain clusters | 2026 | 1 | – | 0.04 | 1 | – |
| DeepCoF-MCNN | domain clusters | 2027 | 1 | – | 0.00 | – | – |
| DeepCoF-MCNN | domain clusters | 2028 | 1 | – | 0.04 | 1 | pocket 3 |

## Supplementary Table S22. The ADP of the condition with ADP

**Table S22. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**

| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 124 | 126 | 108 | 41 of 44 | 0.93 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 123 | 125 | 107 | 41 of 43 | 0.93 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | – | 0.93 | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |

## Supplementary Tables S23 to S25. Checks of the construction of candidates run after the main results

These three checks were run after the results of Table 4 had been seen; each changes one setting of the rules of Table 4 and its rules were written in a dated file before the run (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets. Table S23 and Table S24 use the same matching as Table 4; in Table S25 'positive only' is the rule of Table 4, 'positive and unknown' keeps the unknown residues of the classes A and C in the candidates and in the match with the reference pockets as they are, and 'reference verified only' keeps them in the candidates but reduces the reference pockets to their verified residues; in both, the unknown residues of the class that no usable structure resolves are left out of both sets. No test is run.

**Table S23. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.081–0.314 | 0.256 | 0.372 | 0.129 | 0.118 | 0.214 | 0.258 | 0.235 | 0.286 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.028–0.288 | 0.163 | 0.163 | 0.097 | 0.118 | 0.143 | 0.097 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.6 | 0.140 | 0.186 | 0.057–0.294 | 0.186 | 0.186 | 0.129 | 0.176 | 0.071 | 0.129 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.070 | 0.124 | – | 0.124 | 0.124 | 0.118 | 0.098 | 0.000 | 0.118 | 0.098 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.7 | 0.070 | 0.085 | – | 0.085 | 0.085 | 0.075 | 0.078 | 0.000 | 0.075 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.8 | 0.070 | 0.140 | – | 0.140 | 0.140 | 0.129 | 0.118 | 0.000 | 0.129 | 0.118 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.7 | 0.070 | 0.085 | – | 0.085 | 0.085 | 0.075 | 0.078 | 0.000 | 0.075 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.7 | 0.039 | 0.062 | – | 0.062 | 0.062 | 0.054 | 0.078 | 0.000 | 0.054 | 0.078 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.7 | 0.039 | 0.070 | – | 0.070 | 0.070 | 0.054 | 0.039 | 0.071 | 0.054 | 0.039 | 0.071 |

**Table S24. Candidates by density peaks at 8 Å beside single linkage at 8 Å, sequence-cluster and domain-cluster splits (probe-only baselines: one run; models: mean ± standard deviation over three training seeds; P2Rank keeps its own pockets)**

| Method | Candidates built by | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T3 Top-10 |
|---|---|---|---:|---|---|---|---|---|---|---|---|
| P2Rank | own pockets, not rebuilt | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.129 | 0.118 | 0.214 | 0.286 |
| Probe-only, fragments alone (c0) | single linkage at 8 Å (Table 4) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.143 |
| Probe-only, fragments alone (c0) | density peaks at 8 Å | not used | 1.6 | 0.209 | 0.233 | 0.233 | 0.233 | 0.194 | 0.118 | 0.143 | 0.143 |
| Probe-only, with ADP (c1) | single linkage at 8 Å (Table 4) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.071 |
| Probe-only, with ADP (c1) | density peaks at 8 Å | not used | 2.5 | 0.186 | 0.256 | 0.256 | 0.256 | 0.226 | 0.176 | 0.071 | 0.071 |
| ESM2+Probe+MCNN | single linkage at 8 Å (Table 4) | sequence clusters | 1.2 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.075 ± 0.019 | 0.118 ± 0.059 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| ESM2+Probe+MCNN | density peaks at 8 Å | sequence clusters | 4.6 | 0.101 ± 0.013 | 0.248 ± 0.071 | 0.302 ± 0.040 | 0.310 ± 0.036 | 0.247 ± 0.067 | 0.118 ± 0.000 | 0.071 ± 0.071 | 0.095 ± 0.109 |
| DeepCoF-MCNN | single linkage at 8 Å (Table 4) | sequence clusters | 1.2 | 0.070 ± 0.000 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.075 ± 0.019 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | density peaks at 8 Å | sequence clusters | 4.9 | 0.101 ± 0.013 | 0.233 ± 0.040 | 0.271 ± 0.036 | 0.279 ± 0.047 | 0.280 ± 0.074 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.024 ± 0.041 |
| ESM2+Probe+MCNN | single linkage at 8 Å (Table 4) | domain clusters | 1.1 | 0.039 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.043 ± 0.037 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| ESM2+Probe+MCNN | density peaks at 8 Å | domain clusters | 4.8 | 0.101 ± 0.013 | 0.217 ± 0.027 | 0.240 ± 0.027 | 0.248 ± 0.036 | 0.194 ± 0.056 | 0.137 ± 0.034 | 0.071 ± 0.000 | 0.119 ± 0.041 |
| DeepCoF-MCNN | single linkage at 8 Å (Table 4) | domain clusters | 1.2 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.032 ± 0.000 | 0.000 ± 0.000 | 0.071 ± 0.000 | 0.071 ± 0.000 |
| DeepCoF-MCNN | density peaks at 8 Å | domain clusters | 4.8 | 0.031 ± 0.013 | 0.163 ± 0.047 | 0.194 ± 0.048 | 0.217 ± 0.036 | 0.151 ± 0.099 | 0.039 ± 0.034 | 0.119 ± 0.041 | 0.167 ± 0.041 |

**Table S25. Hit rates when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**

| Method | Split | Top-1, positive only | Top-3, positive only | Top-10, positive only | Top-1, positive and unknown | Top-3, positive and unknown | Top-10, positive and unknown | Top-1, reference verified only | Top-3, reference verified only | Top-10, reference verified only |
|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 0.070 | 0.209 | 0.372 | 0.070 | 0.209 | 0.372 | 0.070 | 0.209 | 0.372 |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.140 | 0.163 | 0.163 | 0.140 | 0.163 | 0.163 | 0.140 | 0.163 | 0.163 |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 |
| DeepCoF-MCNN | sequence clusters | 0.070 ± 0.000 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.062 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | 0.062 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 |
| ESM2+Probe+MCNN | domain clusters | 0.039 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.031 ± 0.027 | 0.054 ± 0.027 | 0.054 ± 0.027 | 0.031 ± 0.027 | 0.054 ± 0.027 | 0.054 ± 0.027 |
| DeepCoF-MCNN | domain clusters | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 |
