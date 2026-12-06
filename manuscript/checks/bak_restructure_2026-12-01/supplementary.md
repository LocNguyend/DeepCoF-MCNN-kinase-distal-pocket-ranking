# Supplementary material

## Supplementary Tables S1 to S9. Other ways of building and matching candidate pockets

These nine combinations are an exploratory check that was added after the results of the main text had been seen; the rules are in the Methods (pocket-level ranking). All are over 43 kinases and 114 reference pockets. Rows of the two models are means over three training seeds, and the row of random residue scores is the mean of 20 draws. The removal of the ATP candidate is the same in all nine. The random scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, which keeps its own pockets. No test is run.

**Table S1. Candidates by single linkage at 8 Å (the rule of the Methods); match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.070 | 0.209 | 0.233 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.116 | 0.116 | 0.143 | 0.143 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.8 | 0.140 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.070 | 0.101 | 0.101 | 0.101 | 0.000 | 0.000 | 4.3 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.070 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.070 | 0.101 | 0.101 | 0.101 | 0.000 | 0.000 | 4.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.070 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.071 | 0.071 | 2.0 |
| Random residue scores | not used | 2.8 | 0.000 | 0.001 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.116 | 0.326 | 0.372 | 0.535 | 0.214 | 0.357 | 29.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.186 | 0.186 | 0.186 | 0.186 | 0.143 | 0.143 | 8.0 |
| Probe-only, with ADP (c1) | not used | 1.8 | 0.233 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.093 | 0.124 | 0.124 | 0.124 | 0.000 | 0.000 | 5.3 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.085 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.101 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 5.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.085 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.0 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.132 | 0.171 | 0.171 | 0.171 | 0.000 | 0.000 | 7.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.132 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.3 |
| Random residue scores | not used | 2.8 | 0.065 | 0.121 | 0.141 | 0.144 | 0.054 | 0.071 | 6.5 |

**Table S3. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.070 | 0.116 | 0.140 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.093 | 0.093 | 0.093 | 0.093 | 0.071 | 0.071 | 4.0 |
| Probe-only, with ADP (c1) | not used | 1.8 | 0.093 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.024 | 0.024 | 1.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.024 | 0.024 | 1.7 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.023 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.008 | 0.023 | 0.023 | 0.023 | 0.071 | 0.071 | 1.3 |
| Random residue scores | not used | 2.8 | 0.007 | 0.016 | 0.020 | 0.020 | 0.011 | 0.014 | 0.8 |

**Table S4. Candidates by single linkage at 5 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.070 | 0.209 | 0.233 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 1.2 | 0.163 | 0.163 | 0.163 | 0.163 | 0.143 | 0.143 | 7.0 |
| Probe-only, with ADP (c1) | not used | 2.2 | 0.163 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.2 | 0.070 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 5.7 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.070 | 0.116 | 0.116 | 0.116 | 0.000 | 0.000 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.2 | 0.070 | 0.140 | 0.147 | 0.147 | 0.000 | 0.000 | 6.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.070 | 0.116 | 0.116 | 0.116 | 0.000 | 0.000 | 5.0 |
| ESM2+Probe+MCNN | domain clusters | 2.1 | 0.047 | 0.070 | 0.070 | 0.070 | 0.000 | 0.000 | 3.0 |
| DeepCoF-MCNN | domain clusters | 2.0 | 0.039 | 0.101 | 0.116 | 0.116 | 0.119 | 0.119 | 5.3 |
| Random residue scores | not used | 3.5 | 0.014 | 0.035 | 0.045 | 0.048 | 0.046 | 0.064 | 2.1 |

**Table S5. Candidates by single linkage at 5 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.116 | 0.326 | 0.372 | 0.535 | 0.214 | 0.357 | 29.0 |
| Probe-only, fragments alone (c0) | not used | 1.2 | 0.256 | 0.279 | 0.279 | 0.279 | 0.286 | 0.286 | 12.0 |
| Probe-only, with ADP (c1) | not used | 2.2 | 0.209 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.2 | 0.132 | 0.217 | 0.225 | 0.225 | 0.000 | 0.000 | 11.3 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.132 | 0.248 | 0.256 | 0.256 | 0.048 | 0.048 | 12.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.2 | 0.132 | 0.217 | 0.233 | 0.233 | 0.000 | 0.000 | 11.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.132 | 0.248 | 0.256 | 0.256 | 0.048 | 0.048 | 12.0 |
| ESM2+Probe+MCNN | domain clusters | 2.1 | 0.163 | 0.225 | 0.225 | 0.225 | 0.024 | 0.048 | 12.3 |
| DeepCoF-MCNN | domain clusters | 2.0 | 0.163 | 0.279 | 0.295 | 0.295 | 0.119 | 0.119 | 13.3 |
| Random residue scores | not used | 3.5 | 0.072 | 0.183 | 0.224 | 0.227 | 0.121 | 0.171 | 12.4 |

**Table S6. Candidates by single linkage at 5 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.070 | 0.116 | 0.140 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 1.2 | 0.116 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| Probe-only, with ADP (c1) | not used | 2.2 | 0.116 | 0.140 | 0.140 | 0.140 | 0.071 | 0.071 | 6.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.2 | 0.054 | 0.093 | 0.093 | 0.093 | 0.000 | 0.000 | 4.0 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.047 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.2 | 0.054 | 0.085 | 0.093 | 0.093 | 0.000 | 0.000 | 4.0 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.047 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | domain clusters | 2.1 | 0.047 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| DeepCoF-MCNN | domain clusters | 2.0 | 0.031 | 0.078 | 0.085 | 0.085 | 0.119 | 0.119 | 4.0 |
| Random residue scores | not used | 3.5 | 0.012 | 0.035 | 0.045 | 0.045 | 0.025 | 0.032 | 2.0 |

**Table S7. Candidates by peeling at 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.070 | 0.209 | 0.233 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 7.0 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | not used | 7.9 | 0.186 | 0.326 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.4 | 0.109 | 0.240 | 0.333 | 0.349 | 0.000 | 0.071 | 17.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.124 | 0.209 | 0.279 | 0.326 | 0.024 | 0.048 | 17.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.6 | 0.116 | 0.256 | 0.302 | 0.326 | 0.000 | 0.071 | 17.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.124 | 0.209 | 0.279 | 0.326 | 0.024 | 0.048 | 17.0 |
| ESM2+Probe+MCNN | domain clusters | 7.5 | 0.140 | 0.271 | 0.295 | 0.349 | 0.095 | 0.095 | 19.7 |
| DeepCoF-MCNN | domain clusters | 7.6 | 0.070 | 0.202 | 0.271 | 0.333 | 0.071 | 0.167 | 18.3 |
| Random residue scores | not used | 7.1 | 0.014 | 0.040 | 0.064 | 0.090 | 0.046 | 0.125 | 4.5 |

**Table S8. Candidates by peeling at 8 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.116 | 0.326 | 0.372 | 0.535 | 0.214 | 0.357 | 29.0 |
| Probe-only, fragments alone (c0) | not used | 7.0 | 0.163 | 0.302 | 0.372 | 0.395 | 0.286 | 0.357 | 23.0 |
| Probe-only, with ADP (c1) | not used | 7.9 | 0.186 | 0.395 | 0.465 | 0.488 | 0.071 | 0.143 | 30.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.4 | 0.163 | 0.434 | 0.550 | 0.612 | 0.000 | 0.190 | 40.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.186 | 0.364 | 0.519 | 0.651 | 0.024 | 0.167 | 40.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.6 | 0.178 | 0.450 | 0.550 | 0.620 | 0.000 | 0.167 | 40.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.186 | 0.364 | 0.519 | 0.651 | 0.024 | 0.167 | 40.7 |
| ESM2+Probe+MCNN | domain clusters | 7.5 | 0.217 | 0.411 | 0.504 | 0.605 | 0.119 | 0.167 | 44.0 |
| DeepCoF-MCNN | domain clusters | 7.6 | 0.124 | 0.380 | 0.488 | 0.620 | 0.167 | 0.333 | 42.7 |
| Random residue scores | not used | 7.1 | 0.064 | 0.183 | 0.291 | 0.390 | 0.136 | 0.311 | 24.8 |

**Table S9. Candidates by peeling at 8 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 11.0 | 0.070 | 0.116 | 0.140 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 7.0 | 0.116 | 0.163 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| Probe-only, with ADP (c1) | not used | 7.9 | 0.093 | 0.209 | 0.256 | 0.302 | 0.071 | 0.071 | 13.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.4 | 0.078 | 0.163 | 0.233 | 0.248 | 0.000 | 0.071 | 11.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.047 | 0.085 | 0.124 | 0.163 | 0.000 | 0.024 | 7.3 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.6 | 0.093 | 0.171 | 0.217 | 0.240 | 0.000 | 0.071 | 11.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.047 | 0.085 | 0.124 | 0.163 | 0.000 | 0.024 | 7.3 |
| ESM2+Probe+MCNN | domain clusters | 7.5 | 0.070 | 0.132 | 0.163 | 0.217 | 0.048 | 0.048 | 11.0 |
| DeepCoF-MCNN | domain clusters | 7.6 | 0.023 | 0.062 | 0.132 | 0.140 | 0.071 | 0.143 | 6.3 |
| Random residue scores | not used | 7.1 | 0.010 | 0.027 | 0.057 | 0.086 | 0.021 | 0.086 | 4.0 |

## Supplementary Tables S10 to S14. Checks declared with the pocket rules

Each check changes one setting of the rules of Table 15 (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of the two models are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and to the match. No random baseline was declared for these checks. No test is run.

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1.2 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.8 | 0.140 | 0.163 | 0.029–0.269 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.4 | 0.070 | 0.147 | – | 0.147 | 0.147 | 0.108 | 0.176 | 0.000 | 0.108 | 0.176 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.4 | 0.070 | 0.093 | – | 0.093 | 0.093 | 0.086 | 0.078 | 0.000 | 0.086 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.4 | 0.070 | 0.155 | – | 0.155 | 0.155 | 0.118 | 0.176 | 0.000 | 0.118 | 0.176 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.4 | 0.070 | 0.093 | – | 0.093 | 0.093 | 0.086 | 0.078 | 0.000 | 0.086 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.4 | 0.047 | 0.085 | – | 0.085 | 0.085 | 0.065 | 0.098 | 0.000 | 0.065 | 0.098 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.4 | 0.023 | 0.039 | – | 0.039 | 0.039 | 0.043 | 0.000 | 0.048 | 0.043 | 0.000 | 0.048 |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.4 | 0.140 | 0.163 | 0.029–0.269 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.1 | 0.078 | 0.078 | – | 0.078 | 0.078 | 0.065 | 0.078 | 0.000 | 0.065 | 0.078 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.0 | 0.070 | 0.070 | – | 0.070 | 0.070 | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.1 | 0.078 | 0.078 | – | 0.078 | 0.078 | 0.065 | 0.078 | 0.000 | 0.065 | 0.078 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.0 | 0.070 | 0.070 | – | 0.070 | 0.070 | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.2 | 0.039 | 0.047 | – | 0.047 | 0.047 | 0.043 | 0.039 | 0.000 | 0.043 | 0.039 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.016 | 0.016 | – | 0.016 | 0.016 | 0.022 | 0.000 | 0.000 | 0.022 | 0.000 | 0.000 |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 10.9 | 0.093 | 0.326 | 0.189–0.457 | 0.442 | 0.651 | 0.323 | 0.118 | 0.286 | 0.645 | 0.353 | 0.429 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.140 | 0.140 | 0.028–0.245 | 0.140 | 0.140 | 0.032 | 0.118 | 0.214 | 0.032 | 0.118 | 0.214 |
| Probe-only, with ADP (c1) | not used | 1.4 | 0.209 | 0.233 | 0.083–0.365 | 0.233 | 0.233 | 0.194 | 0.176 | 0.071 | 0.194 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 0.9 | 0.202 | 0.225 | – | 0.225 | 0.225 | 0.226 | 0.157 | 0.000 | 0.226 | 0.157 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.0 | 0.217 | 0.240 | – | 0.240 | 0.240 | 0.247 | 0.137 | 0.024 | 0.247 | 0.137 | 0.024 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 0.9 | 0.209 | 0.233 | – | 0.233 | 0.233 | 0.237 | 0.157 | 0.000 | 0.237 | 0.157 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.0 | 0.217 | 0.240 | – | 0.240 | 0.240 | 0.247 | 0.137 | 0.024 | 0.247 | 0.137 | 0.024 |
| ESM2+Probe+MCNN | domain clusters | 0.9 | 0.202 | 0.240 | – | 0.240 | 0.240 | 0.183 | 0.176 | 0.119 | 0.183 | 0.176 | 0.119 |
| DeepCoF-MCNN | domain clusters | 0.9 | 0.155 | 0.186 | – | 0.186 | 0.186 | 0.161 | 0.078 | 0.167 | 0.161 | 0.078 | 0.167 |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 11.5 | 0.000 | 0.070 | 0.000–0.143 | 0.093 | 0.140 | 0.000 | 0.059 | 0.143 | 0.065 | 0.059 | 0.214 |
| Probe-only, fragments alone (c0) | not used | 1.7 | 0.000 | 0.023 | 0.000–0.086 | 0.023 | 0.023 | 0.000 | 0.059 | 0.000 | 0.000 | 0.059 | 0.000 |
| Probe-only, with ADP (c1) | not used | 2.0 | 0.070 | 0.093 | 0.000–0.173 | 0.093 | 0.093 | 0.032 | 0.118 | 0.071 | 0.032 | 0.118 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.008 | 0.023 | – | 0.023 | 0.023 | 0.011 | 0.039 | 0.000 | 0.011 | 0.039 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.008 | 0.023 | – | 0.023 | 0.023 | 0.011 | 0.039 | 0.000 | 0.011 | 0.039 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.2 | 0.000 | 0.023 | – | 0.023 | 0.023 | 0.000 | 0.059 | 0.000 | 0.000 | 0.059 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

**Table S14. Hit rates with mean contact frequency in the probe-only baseline**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.8 | 0.163 | 0.209 | 0.086–0.326 | 0.209 | 0.209 | 0.161 | 0.176 | 0.071 | 0.161 | 0.176 | 0.071 |

## Supplementary Table S15. Coverage and the removed ATP candidate under the rules of Table 15

**Table S15. Distinct reference pockets matched among the k highest-ranked candidates (of 114), and the kinases (of 43) in which a candidate matching the ATP core was removed (means over three training seeds for the two models)**

| Method | Split | Top-1 | Top-3 | Top-5 | Top-10 | ATP candidate removed | Of which at original rank 1 |
|---|---|---:|---:|---:|---:|---:|---:|
| P2Rank | not used | 3 | 10 | 11 | 17 | 31 | 22 |
| Probe-only, fragments alone (c0) | not used | 5 | 5 | 5 | 5 | 37 | 37 |
| Probe-only, with ADP (c1) | not used | 6 | 7 | 7 | 7 | 8 | 7 |
| ESM2+Probe+MCNN | sequence clusters | 3.0 | 4.3 | 4.3 | 4.3 | 0.7 | 0.7 |
| DeepCoF-MCNN | sequence clusters | 3.0 | 3.7 | 3.7 | 3.7 | 1.0 | 1.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 3.0 | 4.3 | 4.3 | 4.3 | 1.0 | 1.0 |
| DeepCoF-MCNN | sequence clusters, retrained | 3.0 | 3.7 | 3.7 | 3.7 | 1.0 | 1.0 |
| ESM2+Probe+MCNN | domain clusters | 1.7 | 2.7 | 2.7 | 2.7 | 0.3 | 0.3 |
| DeepCoF-MCNN | domain clusters | 1.0 | 2.0 | 2.0 | 2.0 | 0.3 | 0.3 |
