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
| ESM2+Probe+MCNN | domain clusters | 1.2 | 0.140 | 0.155 | 0.155 | 0.155 | 0.048 | 0.048 | 6.7 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.085 | 0.093 | 0.093 | 0.093 | 0.024 | 0.024 | 4.0 |
| Random residue scores | not used | 2.5 | 0.000 | 0.002 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the construction declared first); match by centres within 8 Å**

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

**Table S3. Candidates by single linkage at 8 Å (the construction declared first); match by centres within 4 Å**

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

Each check changes one setting of the rules with single linkage at 8 Å, the construction declared first (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of DeepCoF-MCNN and ESM2+Probe+MCNN are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and to the match. No random baseline was declared for these checks, and no test is run.

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.8 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.4 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.4 | 0.085 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.062 ± 0.036 | 0.093 ± 0.070 | 0.093 ± 0.070 | 0.093 ± 0.070 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.2 | 0.093 ± 0.023 | 0.101 ± 0.013 | 0.101 ± 0.013 | 0.101 ± 0.013 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.3 | 0.147 ± 0.013 | 0.186 ± 0.023 | 0.186 ± 0.023 | 0.186 ± 0.023 | – |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.5 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.2 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.140 ± 0.000 | 0.140 ± 0.000 | 0.140 ± 0.000 | 0.140 ± 0.000 | – |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 9.8 | 0.093 | 0.326 | 0.465 | 0.698 | 0.189–0.457 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.140 | 0.140 | 0.140 | 0.140 | 0.028–0.245 |
| Probe-only, with ADP (c1) | not used | 1 | 1.1 | 0.209 | 0.233 | 0.233 | 0.233 | 0.083–0.365 |
| DeepCoF-MCNN | sequence clusters | 3 | 0.9 | 0.240 ± 0.059 | 0.256 ± 0.047 | 0.256 ± 0.047 | 0.256 ± 0.047 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 0.8 | 0.186 ± 0.062 | 0.194 ± 0.067 | 0.194 ± 0.067 | 0.194 ± 0.067 | – |
| DeepCoF-MCNN | domain clusters | 3 | 0.7 | 0.194 ± 0.027 | 0.194 ± 0.027 | 0.194 ± 0.027 | 0.194 ± 0.027 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 0.9 | 0.240 ± 0.013 | 0.248 ± 0.013 | 0.248 ± 0.013 | 0.248 ± 0.013 | – |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.5 | 0.000 | 0.070 | 0.093 | 0.140 | 0.000–0.143 |
| Probe-only, fragments alone (c0) | not used | 1 | 1.5 | 0.000 | 0.023 | 0.023 | 0.023 | 0.000–0.086 |
| Probe-only, with ADP (c1) | not used | 1 | 1.7 | 0.070 | 0.093 | 0.093 | 0.093 | 0.000–0.173 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.2 | 0.008 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.016 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.008 ± 0.013 | 0.008 ± 0.013 | 0.008 ± 0.013 | 0.008 ± 0.013 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | – |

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
| DeepCoF-MCNN | domain clusters | 3.7 ± 0.6 | 4.0 ± 1.0 | 4.0 ± 1.0 | 4.0 ± 1.0 | 1.0 ± 0.0 | 1.0 ± 0.0 |
| ESM2+Probe+MCNN | domain clusters | 6.0 ± 0.0 | 6.7 ± 0.6 | 6.7 ± 0.6 | 6.7 ± 0.6 | 0.3 ± 0.6 | 0.3 ± 0.6 |

## Supplementary Tables S16A to S16C. Settings of the multi-scale block

Supplementary Tables S16A to S16C give the 19 settings of DeepCoF-MCNN that the rule of the Methods compared on the validation AUPR, with the test scores beside the validation AUPR in the first two tables. The choice between the settings uses the validation AUPR alone; the test columns are given so that the reader can see them, and they are not used for the choice. Each cell is the mean ± standard deviation over the three training seeds. The test scores of the nine settings at a width below 1,280 with the windows 4,8; 4,8,16,32 or 4,8,16,32,64, which are in Supplementary Table S16C only, are in the result file of this comparison.

**Table S16A. Seven sets of windows of the multi-scale block of DeepCoF-MCNN at the block width of 1,280, evaluated by validation AUPR and by test AUPR and AUROC on the single label (mean ± standard deviation over three training seeds)**

| Windows | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---|---|---|---|---|---|
| 4, 8 | 228,547 | 0.1224 ± 0.0024 | 0.1355 ± 0.0017 | 0.1656 ± 0.0026 | 0.1289 ± 0.0149 | 0.0947 ± 0.0039 | 0.6546 ± 0.0450 |
| 2, 4, 8 | 232,387 | 0.1180 ± 0.0022 | 0.1384 ± 0.0103 | 0.1678 ± 0.0106 | 0.1259 ± 0.0248 | 0.1084 ± 0.0135 | 0.6577 ± 0.0876 |
| 4, 8, 16 (default) | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |
| 8, 16, 32 | 286,147 | 0.1164 ± 0.0019 | 0.1350 ± 0.0052 | 0.1644 ± 0.0064 | 0.1157 ± 0.0336 | 0.0902 ± 0.0062 | 0.6264 ± 0.0955 |
| 16, 32, 64 | 357,827 | 0.1162 ± 0.0016 | 0.1400 ± 0.0082 | 0.1672 ± 0.0079 | 0.1254 ± 0.0234 | 0.0919 ± 0.0162 | 0.6427 ± 0.0563 |
| 4, 8, 16, 32 | 292,547 | 0.1153 ± 0.0024 | 0.1401 ± 0.0047 | 0.1680 ± 0.0054 | 0.1271 ± 0.0289 | 0.1037 ± 0.0034 | 0.6516 ± 0.0859 |
| 4, 8, 16, 32, 64 | 375,747 | 0.1176 ± 0.0030 | 0.1360 ± 0.0084 | 0.1651 ± 0.0063 | 0.1284 ± 0.0147 | 0.0974 ± 0.0079 | 0.6926 ± 0.0208 |

In Supplementary Table S16A each row is one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues, and the block width is held at 1,280, the width of the ESM-2 embedding. The validation AUPR of the seven rows ranged from 0.1153 to 0.1224, the highest being the windows 4, 8 and the default having 0.1161 ± 0.0043, a gain of 0.0062 against the standard deviation of 0.0043 of the default. In the test columns the windows 4, 8 were below the default in the five measures, and the highest macro AUPR over clusters of the seven rows was that of the default, 0.1455 ± 0.0083.

![Figure S2](figures/figureS2_mcnn_windows.png)

**Figure S2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the seven sets of windows of Supplementary Table S16A on the 44 proteins (mean of the curves of three training seeds; the seven sets differ in colour and in line style; grey dashed line, random level)**

Supplementary Figure S2 shows the curves behind the AUROC and the micro AUPR of Supplementary Table S16A: at a recall of 0.005 the precision of the seven sets ranged from 0.4338 to 0.7778, the lowest being that of the default, at a recall of 0.10 from 0.2021 to 0.2439, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.4062 to 0.4641.

**Table S16B. Four block widths of the multi-scale block of DeepCoF-MCNN at the default set of windows (4, 8 and 16), evaluated by validation AUPR and by test AUPR and AUROC on the single label (mean ± standard deviation over three training seeds)**

| Block width | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---:|---:|---|---|---|---|---|---|
| 64 | 120,707 | 0.0828 ± 0.0032 | 0.1061 ± 0.0022 | 0.1266 ± 0.0066 | 0.0841 ± 0.0104 | 0.0549 ± 0.0013 | 0.6359 ± 0.0750 |
| 128 | 213,827 | 0.0832 ± 0.0053 | 0.1031 ± 0.0028 | 0.1255 ± 0.0038 | 0.0854 ± 0.0174 | 0.0631 ± 0.0047 | 0.6237 ± 0.0923 |
| 256 | 400,067 | 0.0862 ± 0.0027 | 0.1116 ± 0.0065 | 0.1359 ± 0.0058 | 0.0747 ± 0.0118 | 0.0594 ± 0.0042 | 0.5299 ± 0.0558 |
| 1,280 (default) | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |

In Supplementary Table S16B each row is one block width, the number of numbers that the block keeps for each residue, so that a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block. The width of 1,280 had the highest validation AUPR (0.1161 ± 0.0043 against 0.0828 to 0.0862) and the highest macro AUPR over clusters (0.1455 ± 0.0083 against 0.1031 to 0.1116), and the AUROC of the width 256 was 0.5299 ± 0.0558 against 0.6776 ± 0.0415 at the width 1,280.

![Figure S3](figures/figureS3_mcnn_width.png)

**Figure S3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the four block widths of Supplementary Table S16B on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level)**

Supplementary Figure S3 shows the curves behind the AUROC and the micro AUPR of Supplementary Table S16B: at a recall of 0.005 the precision of the four widths ranged from 0.1350 to 0.4338, at a recall of 0.10 from 0.1049 to 0.2374, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.2822 to 0.4461, the highest value of each being that of the width 1,280.

**Table S16C. Validation AUPR of four block widths for each of the four sets of windows that were run at every width (mean ± standard deviation over three training seeds)**

| Windows | Width 64 | Width 128 | Width 256 | Width 1,280 |
|---|---:|---:|---:|---:|
| 4, 8 | 0.0875 ± 0.0021 | 0.0850 ± 0.0058 | 0.0917 ± 0.0014 | 0.1224 ± 0.0024 |
| 4, 8, 16 (default) | 0.0828 ± 0.0032 | 0.0832 ± 0.0053 | 0.0862 ± 0.0027 | 0.1161 ± 0.0043 |
| 4, 8, 16, 32 | 0.0815 ± 0.0039 | 0.0812 ± 0.0019 | 0.0902 ± 0.0012 | 0.1153 ± 0.0024 |
| 4, 8, 16, 32, 64 | 0.0867 ± 0.0049 | 0.0826 ± 0.0020 | 0.0905 ± 0.0083 | 0.1176 ± 0.0030 |

In Supplementary Table S16C each row is one set of windows and each column one block width, and the column of the width 1,280 holds the validation AUPR of four rows of Supplementary Table S16A. In each of the four sets of windows the width of 1,280 had the highest validation AUPR, and the four values at that width (0.1153 to 0.1224) were above the twelve values at the widths 64, 128 and 256 (0.0812 to 0.0917).

## Supplementary Table S17. The second pocket of AURKA by method

Supplementary Table S17 gives, for each method and seed on the sequence-cluster split, the candidates for AURKA, the highest Jaccard index of a candidate with the second pocket (unknown residues removed from both), and the reference pocket that a candidate was matched to with single linkage at 8 Å. The candidates of the methods are those of the pocket tables of the server (c1_pockets), and the residues of the second pocket are those of the Methods.

**Table S17. The second pocket of AURKA among the candidate pockets of each method with single linkage at 8 Å (a candidate is matched to one reference pocket only; the rank is that of the candidate with the highest Jaccard index with the second pocket)**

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

## Supplementary Tables S19 to S24. Other constructions of candidates, the two scales in detail and AURKA on an experimental structure

Tables S19 and S21 are checks that change one setting of the rules with single linkage at 8 Å, and their rules were written in a dated file before the run (Methods, pocket-level ranking); Table S20 gives the coverage of the two scales, Table S22 the table of single linkage, Table S23 the check of AURKA on an experimental structure and Table S24 the sensitivity of mean-shift. All are over 43 kinases and 114 reference pockets. Tables S19 to S24 use the same matching as Table 4; in Table S21 the first column is single linkage at 8 Å, and the other two columns keep the unknown residues of the classes A and C in the candidates and in the match, with the reference pockets as they are (first) or reduced to their verified residues (second). No test is run.

**Table S19. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.028–0.288 |
| Probe-only, with ADP (c1) | not used | 1 | 1.6 | 0.140 | 0.186 | 0.186 | 0.186 | 0.057–0.294 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.6 | 0.078 ± 0.027 | 0.116 ± 0.047 | 0.116 ± 0.047 | 0.116 ± 0.047 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.6 | 0.070 ± 0.047 | 0.116 ± 0.081 | 0.116 ± 0.081 | 0.116 ± 0.081 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.5 | 0.085 ± 0.013 | 0.124 ± 0.048 | 0.124 ± 0.048 | 0.124 ± 0.048 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.7 | 0.140 ± 0.000 | 0.217 ± 0.036 | 0.217 ± 0.036 | 0.217 ± 0.036 | – |

**Table S20. Reference pockets matched among the three and the ten highest-ranked candidates (of 114), with candidates built by density peaks and by mean-shift on the sequence-cluster split (one run, or mean over three training seeds)**

| Method | Split | Density peaks, Top-3 | Density peaks, Top-10 | Mean-shift, Top-3 | Mean-shift, Top-10 |
|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 17.0 | 10.0 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 10.0 | 10.0 | 11.0 | 11.0 |
| Probe-only, with ADP (c1) | not used | 11.0 | 12.0 | 12.0 | 12.0 |
| DeepCoF-MCNN | sequence clusters | 14.3 | 19.3 | 16.7 | 21.7 |
| ESM2+Probe+MCNN | sequence clusters | 10.3 | 13.7 | 10.0 | 16.0 |

**Table S21. Top-3 hit rate with single linkage at 8 Å when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**

| Method | Split | Single linkage at 8 Å | Unknown residues of classes A and C kept, reference pockets as they are | Unknown residues of classes A and C kept, reference pockets reduced to verified residues |
|---|---|---|---|---|
| P2Rank | not used | 0.209 | 0.209 | 0.209 |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 |
| DeepCoF-MCNN | sequence clusters | 0.078 ± 0.013 | 0.070 ± 0.023 | 0.070 ± 0.023 |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 |
| DeepCoF-MCNN | domain clusters | 0.093 ± 0.023 | 0.085 ± 0.013 | 0.078 ± 0.013 |
| ESM2+Probe+MCNN | domain clusters | 0.155 ± 0.013 | 0.155 ± 0.013 | 0.155 ± 0.013 |

**Table S22. Top-k pocket hit rate on 43 kinases with candidates built by single linkage at 8 Å, the construction declared first (one run with its 95% cluster-bootstrap interval of Top-3, or mean ± standard deviation over three training seeds)**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.085 ± 0.013 | 0.093 ± 0.023 | 0.093 ± 0.023 | 0.093 ± 0.023 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.140 ± 0.000 | 0.155 ± 0.013 | 0.155 ± 0.013 | 0.155 ± 0.013 | – |

**Table S23. Hits on AURKA, one kinase, with the structure predicted by Boltz-2 and with the experimental structure 4J8N (the T287D form): for each method four digits, the hits at Top-1, Top-3, Top-5 and Top-10, as 0 or 1 for P2Rank and the probe-only baselines and as the number of the three seeds that hit for the two models; the left value of each cell is on the structure of Boltz-2 and the right value on 4J8N**

| Method | Density peaks | Single linkage |
|---|---|---|
| P2Rank | 0001 / 0111 | 0001 / 0111 |
| Probe-only, fragments alone (c0) | 1111 / 1111 | 0000 / 0000 |
| Probe-only, with ADP (c1) | 1111 / 1111 | 1111 / 1111 |
| ESM2+Probe+MCNN | 1222 / 3333 | 2222 / 2222 |
| DeepCoF-MCNN | 3333 / 3333 | 2222 / 2222 |

**Table S24. Top-3 and Top-10 hit rates of DeepCoF-MCNN and ESM2+Probe+MCNN with candidates built by mean-shift at widths σ of 3 to 6 Å, with hard assignment or with τ = 0.3, beside density peaks (mean over three training seeds, sequence-cluster split)**

|  | Density peaks | σ = 3 Å, hard | σ = 3 Å, τ = 0.3 | σ = 4 Å, hard | σ = 4 Å, τ = 0.3 | σ = 5 Å, hard | σ = 5 Å, τ = 0.3 | σ = 6 Å, hard | σ = 6 Å, τ = 0.3 |
|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN Top-3 | 0.302 | 0.256 | 0.271 | 0.310 | 0.326 | 0.287 | 0.279 | 0.186 | 0.163 |
| DeepCoF-MCNN Top-10 | 0.380 | 0.341 | 0.380 | 0.395 | 0.403 | 0.310 | 0.318 | 0.202 | 0.178 |
| ESM2+Probe+MCNN Top-3 | 0.225 | 0.178 | 0.186 | 0.209 | 0.202 | 0.186 | 0.194 | 0.163 | 0.171 |
| ESM2+Probe+MCNN Top-10 | 0.287 | 0.287 | 0.302 | 0.318 | 0.326 | 0.209 | 0.217 | 0.163 | 0.171 |
