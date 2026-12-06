# Supplementary material

## Supplementary Tables S1 to S9. Other ways of building and matching candidate pockets

These nine combinations are an exploratory check whose rules are in the Methods (pocket-level ranking); they were written in a dated file before the run. All are over 43 kinases and 114 reference pockets. Rows of the two models are means over three training seeds, and the row of random residue scores is the mean of 20 draws. The removal of the ATP candidate is the same in all nine. The random scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, which keeps its own pockets. No test is run.

**Table S1. Candidates by single linkage at 8 Å (the rule of the Methods); match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.143 | 0.143 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.062 | 0.070 | 0.070 | 0.070 | 0.000 | 0.000 | 3.0 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.054 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | domain clusters | 1.2 | 0.140 | 0.155 | 0.155 | 0.155 | 0.048 | 0.048 | 6.7 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.085 | 0.093 | 0.093 | 0.093 | 0.024 | 0.024 | 4.0 |
| Random residue scores | not used | 2.5 | 0.000 | 0.002 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.186 | 0.186 | 0.186 | 0.186 | 0.143 | 0.143 | 8.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.233 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.124 | 0.147 | 0.147 | 0.147 | 0.048 | 0.048 | 6.3 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.186 | 0.194 | 0.194 | 0.194 | 0.000 | 0.000 | 9.0 |
| ESM2+Probe+MCNN | domain clusters | 1.2 | 0.124 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 7.0 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.124 | 0.140 | 0.140 | 0.140 | 0.024 | 0.024 | 6.0 |
| Random residue scores | not used | 2.5 | 0.065 | 0.124 | 0.141 | 0.144 | 0.054 | 0.071 | 6.5 |

**Table S3. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.093 | 0.093 | 0.093 | 0.093 | 0.071 | 0.071 | 4.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.093 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.016 | 0.023 | 0.023 | 0.023 | 0.024 | 0.024 | 1.0 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| ESM2+Probe+MCNN | domain clusters | 1.2 | 0.054 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 3.3 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.031 | 0.031 | 0.031 | 0.031 | 0.000 | 0.000 | 1.3 |
| Random residue scores | not used | 2.5 | 0.007 | 0.016 | 0.020 | 0.020 | 0.011 | 0.014 | 0.8 |

**Table S4. Candidates by single linkage at 5 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.143 | 0.143 | 7.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.163 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.070 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.3 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.116 | 0.155 | 0.163 | 0.163 | 0.024 | 0.024 | 8.0 |
| ESM2+Probe+MCNN | domain clusters | 2.1 | 0.163 | 0.240 | 0.240 | 0.240 | 0.071 | 0.071 | 11.0 |
| DeepCoF-MCNN | domain clusters | 1.8 | 0.093 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| Random residue scores | not used | 3.2 | 0.014 | 0.035 | 0.045 | 0.048 | 0.046 | 0.064 | 2.1 |

**Table S5. Candidates by single linkage at 5 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.256 | 0.279 | 0.279 | 0.279 | 0.286 | 0.286 | 12.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.209 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.140 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.7 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.163 | 0.287 | 0.287 | 0.287 | 0.071 | 0.071 | 14.3 |
| ESM2+Probe+MCNN | domain clusters | 2.1 | 0.163 | 0.295 | 0.295 | 0.295 | 0.048 | 0.048 | 15.7 |
| DeepCoF-MCNN | domain clusters | 1.8 | 0.116 | 0.217 | 0.217 | 0.217 | 0.095 | 0.095 | 10.3 |
| Random residue scores | not used | 3.2 | 0.076 | 0.187 | 0.224 | 0.227 | 0.121 | 0.171 | 12.4 |

**Table S6. Candidates by single linkage at 5 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.116 | 0.140 | 0.140 | 0.140 | 0.071 | 0.071 | 6.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.016 | 0.047 | 0.047 | 0.047 | 0.048 | 0.048 | 2.0 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.031 | 0.062 | 0.062 | 0.062 | 0.024 | 0.024 | 2.7 |
| ESM2+Probe+MCNN | domain clusters | 2.1 | 0.070 | 0.147 | 0.147 | 0.147 | 0.000 | 0.000 | 7.0 |
| DeepCoF-MCNN | domain clusters | 1.8 | 0.062 | 0.093 | 0.093 | 0.093 | 0.048 | 0.048 | 4.0 |
| Random residue scores | not used | 3.2 | 0.012 | 0.036 | 0.045 | 0.045 | 0.025 | 0.032 | 2.0 |

**Table S7. Candidates by peeling at 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.124 | 0.202 | 0.279 | 0.318 | 0.071 | 0.119 | 17.3 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.163 | 0.295 | 0.364 | 0.388 | 0.048 | 0.095 | 24.7 |
| ESM2+Probe+MCNN | domain clusters | 7.3 | 0.178 | 0.287 | 0.333 | 0.372 | 0.095 | 0.167 | 22.3 |
| DeepCoF-MCNN | domain clusters | 6.9 | 0.140 | 0.256 | 0.318 | 0.349 | 0.071 | 0.214 | 22.0 |
| Random residue scores | not used | 6.5 | 0.014 | 0.041 | 0.066 | 0.090 | 0.046 | 0.125 | 4.5 |

**Table S8. Candidates by peeling at 8 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.163 | 0.302 | 0.372 | 0.395 | 0.286 | 0.357 | 23.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.442 | 0.465 | 0.488 | 0.071 | 0.143 | 30.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.140 | 0.318 | 0.450 | 0.581 | 0.048 | 0.238 | 39.7 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.202 | 0.465 | 0.620 | 0.674 | 0.095 | 0.333 | 50.3 |
| ESM2+Probe+MCNN | domain clusters | 7.3 | 0.194 | 0.357 | 0.481 | 0.574 | 0.095 | 0.310 | 41.7 |
| DeepCoF-MCNN | domain clusters | 6.9 | 0.147 | 0.395 | 0.535 | 0.605 | 0.167 | 0.357 | 42.3 |
| Random residue scores | not used | 6.5 | 0.066 | 0.198 | 0.309 | 0.390 | 0.139 | 0.311 | 24.6 |

**Table S9. Candidates by peeling at 8 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.116 | 0.163 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.093 | 0.209 | 0.279 | 0.302 | 0.071 | 0.071 | 13.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.047 | 0.085 | 0.147 | 0.194 | 0.024 | 0.119 | 9.3 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.039 | 0.140 | 0.248 | 0.318 | 0.048 | 0.048 | 15.3 |
| ESM2+Probe+MCNN | domain clusters | 7.3 | 0.132 | 0.217 | 0.240 | 0.271 | 0.071 | 0.143 | 13.7 |
| DeepCoF-MCNN | domain clusters | 6.9 | 0.070 | 0.155 | 0.217 | 0.240 | 0.048 | 0.143 | 11.7 |
| Random residue scores | not used | 6.5 | 0.012 | 0.030 | 0.059 | 0.086 | 0.025 | 0.086 | 4.0 |

## Supplementary Tables S10 to S14. Checks declared with the pocket rules

Each check changes one setting of the rules of Table 4 (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of the two models are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and to the match. No random baseline was declared for these checks, and no test is run.

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.8 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.4 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.062 ± 0.036 | 0.093 ± 0.070 | 0.093 ± 0.070 | 0.093 ± 0.070 | – |
| DeepCoF-MCNN | sequence clusters | 3 | 1.4 | 0.085 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.3 | 0.147 ± 0.013 | 0.186 ± 0.023 | 0.186 ± 0.023 | 0.186 ± 0.023 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.2 | 0.093 ± 0.023 | 0.101 ± 0.013 | 0.101 ± 0.013 | 0.101 ± 0.013 | – |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.5 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.2 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | – |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.140 ± 0.000 | 0.140 ± 0.000 | 0.140 ± 0.000 | 0.140 ± 0.000 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 | – |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 9.8 | 0.093 | 0.326 | 0.465 | 0.698 | 0.189–0.457 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.140 | 0.140 | 0.140 | 0.140 | 0.028–0.245 |
| Probe-only, with ADP (c1) | not used | 1 | 1.1 | 0.209 | 0.233 | 0.233 | 0.233 | 0.083–0.365 |
| ESM2+Probe+MCNN | sequence clusters | 3 | 0.8 | 0.186 ± 0.062 | 0.194 ± 0.067 | 0.194 ± 0.067 | 0.194 ± 0.067 | – |
| DeepCoF-MCNN | sequence clusters | 3 | 0.9 | 0.240 ± 0.059 | 0.256 ± 0.047 | 0.256 ± 0.047 | 0.256 ± 0.047 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 0.9 | 0.240 ± 0.013 | 0.248 ± 0.013 | 0.248 ± 0.013 | 0.248 ± 0.013 | – |
| DeepCoF-MCNN | domain clusters | 3 | 0.7 | 0.194 ± 0.027 | 0.194 ± 0.027 | 0.194 ± 0.027 | 0.194 ± 0.027 | – |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.5 | 0.000 | 0.070 | 0.093 | 0.140 | 0.000–0.143 |
| Probe-only, fragments alone (c0) | not used | 1 | 1.5 | 0.000 | 0.023 | 0.023 | 0.023 | 0.000–0.086 |
| Probe-only, with ADP (c1) | not used | 1 | 1.7 | 0.070 | 0.093 | 0.093 | 0.093 | 0.000–0.173 |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.016 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |
| DeepCoF-MCNN | sequence clusters | 3 | 1.2 | 0.008 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.008 ± 0.013 | 0.008 ± 0.013 | 0.008 ± 0.013 | 0.008 ± 0.013 | – |

**Table S14. Hit rates with mean contact frequency in the probe-only baseline**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.5 | 0.163 | 0.209 | 0.209 | 0.209 | 0.086–0.326 |

## Supplementary Table S15. Coverage and the removed ATP candidate under the rules of Table 4

**Table S15. Distinct reference pockets matched among the k highest-ranked candidates (of 114), and the kinases (of 43) in which a candidate matching the ATP core was removed (means over three training seeds for the two models)**

| Method | Split | Matched at Top-1 | Matched at Top-3 | Matched at Top-5 | Matched at Top-10 | ATP candidate removed (kinases of 43) | ATP candidate removed at rank 1 |
|---|---|---|---|---|---|---|---|
| P2Rank | not used | 3.0 | 10.0 | 12.0 | 17.0 | 31.0 | 22.0 |
| Probe-only, fragments alone (c0) | not used | 5.0 | 5.0 | 5.0 | 5.0 | 37.0 | 37.0 |
| Probe-only, with ADP (c1) | not used | 6.0 | 7.0 | 7.0 | 7.0 | 8.0 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.7 ± 1.5 | 3.0 ± 2.0 | 3.0 ± 2.0 | 3.0 ± 2.0 | 4.0 ± 1.0 | 4.0 ± 1.0 |
| DeepCoF-MCNN | sequence clusters | 2.3 ± 0.6 | 3.3 ± 0.6 | 3.3 ± 0.6 | 3.3 ± 0.6 | 0.7 ± 1.2 | 0.7 ± 1.2 |
| ESM2+Probe+MCNN | domain clusters | 6.0 ± 0.0 | 6.7 ± 0.6 | 6.7 ± 0.6 | 6.7 ± 0.6 | 0.3 ± 0.6 | 0.3 ± 0.6 |
| DeepCoF-MCNN | domain clusters | 3.7 ± 0.6 | 4.0 ± 1.0 | 4.0 ± 1.0 | 4.0 ± 1.0 | 1.0 ± 0.0 | 1.0 ± 0.0 |

## Supplementary Table S16. Settings of the multi-scale block

Supplementary Table S16 gives the 19 settings of DeepCoF-MCNN that the rule of the Methods compared on the validation AUPR, with the test scores of each beside it. The choice between the settings uses the validation AUPR alone; the test columns are given so that the reader can see them, and they are not used for the choice. Each cell is the mean ± standard deviation over the three training seeds.

**Table S16. Nineteen settings of the multi-scale block of DeepCoF-MCNN (windows and block width), evaluated by validation AUPR and by test AUPR and AUROC on the single label (mean ± standard deviation over three training seeds)**

| Windows | Filters | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---|---|---|---|---|---|
| 2,4,8 | 1280 | 232,387 | 0.1180 ± 0.0022 | 0.1384 ± 0.0103 | 0.1678 ± 0.0106 | 0.1259 ± 0.0248 | 0.1084 ± 0.0135 | 0.6577 ± 0.0876 |
| 4,8,16 (default) | 1280 | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |
| 8,16,32 | 1280 | 286,147 | 0.1164 ± 0.0019 | 0.1350 ± 0.0052 | 0.1644 ± 0.0064 | 0.1157 ± 0.0336 | 0.0902 ± 0.0062 | 0.6264 ± 0.0955 |
| 16,32,64 | 1280 | 357,827 | 0.1162 ± 0.0016 | 0.1400 ± 0.0082 | 0.1672 ± 0.0079 | 0.1254 ± 0.0234 | 0.0919 ± 0.0162 | 0.6427 ± 0.0563 |
| 4,8 | 64 | 119,619 | 0.0875 ± 0.0021 | 0.1002 ± 0.0052 | 0.1203 ± 0.0049 | 0.0957 ± 0.0136 | 0.0560 ± 0.0030 | 0.6882 ± 0.0202 |
| 4,8 | 128 | 211,651 | 0.0850 ± 0.0058 | 0.1067 ± 0.0048 | 0.1273 ± 0.0041 | 0.0872 ± 0.0180 | 0.0600 ± 0.0016 | 0.6262 ± 0.1264 |
| 4,8 | 256 | 395,715 | 0.0917 ± 0.0014 | 0.1108 ± 0.0106 | 0.1341 ± 0.0085 | 0.0729 ± 0.0016 | 0.0619 ± 0.0071 | 0.4953 ± 0.0226 |
| 4,8 (highest validation AUPR, passes the rule) | 1280 | 228,547 | 0.1224 ± 0.0024 | 0.1355 ± 0.0017 | 0.1656 ± 0.0026 | 0.1289 ± 0.0149 | 0.0947 ± 0.0039 | 0.6546 ± 0.0450 |
| 4,8,16 | 64 | 120,707 | 0.0828 ± 0.0032 | 0.1061 ± 0.0022 | 0.1266 ± 0.0066 | 0.0841 ± 0.0104 | 0.0549 ± 0.0013 | 0.6359 ± 0.0750 |
| 4,8,16 | 128 | 213,827 | 0.0832 ± 0.0053 | 0.1031 ± 0.0028 | 0.1255 ± 0.0038 | 0.0854 ± 0.0174 | 0.0631 ± 0.0047 | 0.6237 ± 0.0923 |
| 4,8,16 | 256 | 400,067 | 0.0862 ± 0.0027 | 0.1116 ± 0.0065 | 0.1359 ± 0.0058 | 0.0747 ± 0.0118 | 0.0594 ± 0.0042 | 0.5299 ± 0.0558 |
| 4,8,16,32 | 64 | 122,819 | 0.0815 ± 0.0039 | 0.1070 ± 0.0041 | 0.1268 ± 0.0047 | 0.0936 ± 0.0049 | 0.0607 ± 0.0023 | 0.6836 ± 0.0106 |
| 4,8,16,32 | 128 | 218,051 | 0.0812 ± 0.0019 | 0.1056 ± 0.0015 | 0.1266 ± 0.0013 | 0.0864 ± 0.0171 | 0.0599 ± 0.0039 | 0.6205 ± 0.1180 |
| 4,8,16,32 | 256 | 408,515 | 0.0902 ± 0.0012 | 0.1100 ± 0.0125 | 0.1327 ± 0.0120 | 0.0696 ± 0.0116 | 0.0597 ± 0.0058 | 0.5063 ± 0.0850 |
| 4,8,16,32 | 1280 | 292,547 | 0.1153 ± 0.0024 | 0.1401 ± 0.0047 | 0.1680 ± 0.0054 | 0.1271 ± 0.0289 | 0.1037 ± 0.0034 | 0.6516 ± 0.0859 |
| 4,8,16,32,64 | 64 | 126,979 | 0.0867 ± 0.0049 | 0.1044 ± 0.0075 | 0.1265 ± 0.0055 | 0.0933 ± 0.0062 | 0.0570 ± 0.0045 | 0.6773 ± 0.0097 |
| 4,8,16,32,64 | 128 | 226,371 | 0.0826 ± 0.0020 | 0.1105 ± 0.0062 | 0.1308 ± 0.0025 | 0.0967 ± 0.0059 | 0.0615 ± 0.0071 | 0.6958 ± 0.0126 |
| 4,8,16,32,64 | 256 | 425,155 | 0.0905 ± 0.0083 | 0.1049 ± 0.0079 | 0.1295 ± 0.0075 | 0.0839 ± 0.0248 | 0.0570 ± 0.0012 | 0.5638 ± 0.1108 |
| 4,8,16,32,64 | 1280 | 375,747 | 0.1176 ± 0.0030 | 0.1360 ± 0.0084 | 0.1651 ± 0.0063 | 0.1284 ± 0.0147 | 0.0974 ± 0.0079 | 0.6926 ± 0.0208 |

## Supplementary Table S17. The second pocket of AURKA by method

Supplementary Table S17 gives, for each method and seed on the sequence-cluster split, the candidates for AURKA, the highest Jaccard index of a candidate with the second pocket (unknown residues removed from both), and the reference pocket that a candidate was matched to under the rules of Table 4. The candidates of the methods are those of the pocket tables of the server (c1_pockets), and the residues of the second pocket are those of the Methods.

**Table S17. The second pocket of AURKA among the candidate pockets of each method under the rules of Table 4 (a candidate is matched to one reference pocket only; the rank is that of the candidate with the highest Jaccard index with the second pocket)**

| Method | Seed | Candidates | Highest Jaccard index of a candidate with the second pocket | Rank of that candidate | Reference pocket matched by a candidate |
|---|---|---:|---:|---:|---|
| P2Rank | – | 9 | 0.00 | – | pocket 6 (candidate 7, 0.30) |
| Probe-only, fragments alone (c0) | – | 1 | 0.20 | 1 | none |
| Probe-only, with ADP (c1) | – | 1 | 0.26 | 1 | pocket 3 (0.40) |
| ESM2+Probe+MCNN | 2026 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| ESM2+Probe+MCNN | 2027 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| ESM2+Probe+MCNN | 2028 | 1 | 0.09 | 1 | none |
| DeepCoF-MCNN | 2026 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| DeepCoF-MCNN | 2027 | 1 | 0.20 | 1 | none |
| DeepCoF-MCNN | 2028 | 1 | 0.26 | 1 | pocket 3 (0.33) |

## Supplementary Table S18. The ADP of the condition with ADP

**Table S18. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**

| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 124 | 126 | 108 | 41 of 44 | 0.93 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 123 | 125 | 107 | 41 of 43 | 0.93 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | – | 0.93 | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |

## Supplementary Tables S19 to S21. Checks of the construction of candidates

These three checks each change one setting of the rules of Table 4, and their rules were written in a dated file before the run (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets. Table S19 and Table S20 use the same matching as Table 4; in Table S21 'positive only' is the rule of Table 4, and the other two columns keep the unknown residues of the classes A and C in the candidates and in the match, with the reference pockets as they are (first) or reduced to their verified residues (second). No test is run.

**Table S19. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.028–0.288 |
| Probe-only, with ADP (c1) | not used | 1 | 1.6 | 0.140 | 0.186 | 0.186 | 0.186 | 0.057–0.294 |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.6 | 0.070 ± 0.047 | 0.116 ± 0.081 | 0.116 ± 0.081 | 0.116 ± 0.081 | – |
| DeepCoF-MCNN | sequence clusters | 3 | 1.6 | 0.078 ± 0.027 | 0.116 ± 0.047 | 0.116 ± 0.047 | 0.116 ± 0.047 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.7 | 0.140 ± 0.000 | 0.217 ± 0.036 | 0.217 ± 0.036 | 0.217 ± 0.036 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.5 | 0.085 ± 0.013 | 0.124 ± 0.048 | 0.124 ± 0.048 | 0.124 ± 0.048 | – |

**Table S20. Candidates by density peaks at 8 Å beside single linkage at 8 Å, sequence-cluster and domain-cluster splits (mean ± standard deviation over three training seeds)**

| Method | Split | Candidates per kinase, linkage | Candidates per kinase, density peaks | Top-3, linkage | Top-1, density peaks | Top-3, density peaks | Top-5, density peaks | Top-10, density peaks | T3 Top-3, density peaks |
|---|---|---:|---:|---|---|---|---|---|---|
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 3.8 | 0.070 ± 0.047 | 0.109 ± 0.036 | 0.225 ± 0.054 | 0.271 ± 0.048 | 0.287 ± 0.059 | 0.048 ± 0.082 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 4.4 | 0.078 ± 0.013 | 0.178 ± 0.013 | 0.302 ± 0.000 | 0.380 ± 0.036 | 0.380 ± 0.036 | 0.095 ± 0.109 |
| ESM2+Probe+MCNN | domain clusters | 1.2 | 4.3 | 0.155 ± 0.013 | 0.163 ± 0.000 | 0.256 ± 0.023 | 0.287 ± 0.036 | 0.287 ± 0.036 | 0.071 ± 0.000 |
| DeepCoF-MCNN | domain clusters | 1.1 | 4.0 | 0.093 ± 0.023 | 0.101 ± 0.013 | 0.264 ± 0.036 | 0.310 ± 0.036 | 0.310 ± 0.036 | 0.119 ± 0.041 |

**Table S21. Top-3 hit rate when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**

| Method | Split | Rules of Table 4 | Unknown residues of classes A and C kept, reference pockets as they are | Unknown residues of classes A and C kept, reference pockets reduced to verified residues |
|---|---|---|---|---|
| P2Rank | not used | 0.209 | 0.209 | 0.209 |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 |
| DeepCoF-MCNN | sequence clusters | 0.078 ± 0.013 | 0.070 ± 0.023 | 0.070 ± 0.023 |
| ESM2+Probe+MCNN | domain clusters | 0.155 ± 0.013 | 0.155 ± 0.013 | 0.155 ± 0.013 |
| DeepCoF-MCNN | domain clusters | 0.093 ± 0.023 | 0.085 ± 0.013 | 0.078 ± 0.013 |
