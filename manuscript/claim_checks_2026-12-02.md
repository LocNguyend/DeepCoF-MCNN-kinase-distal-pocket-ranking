# Claim checks of 2026-12-02 (recomputed from raw count files; verification status in claims.csv unchanged)

Script: `checks/claim_checks_2026-12-02.py`. Result: 29 checks pass, 0 fail.

| Claim | What was recomputed | Result |
|---|---|---|
| Table 4 | every cell of Table 4 against the integer counts of d7 (V0) | PASS |
| C482 | P2Rank candidates, Top-1/3/5/10 from counts 429, 3, 9, 11, 16 of 43 | PASS |
| C483 | range of candidates per kinase of the methods that score residues | PASS |
| C528 | abstract Top-3 values (counts of d7) | PASS |
| C529 | no match in T3 for either model on the sequence split, about one candidate per kinase, order differs between thresholds | PASS |
| C530 | domain split Top-3 below the sequence split for both models (V0) | PASS |
| d6/d7 | d6 (K1, M1) reproduces the d7 counts of V0 in all nine rows | PASS |
| C491 | candidate ranges with peeling and with linkage at 5 Å | PASS |
| C492 | peeling Top-3 on the sequence split | PASS |
| C494 | peeling Top-3 on the domain split | PASS |
| C496 | probe-only c1 higher than DeepCoF-MCNN in eight and level in one, same for ESM2+Probe+MCNN | PASS |
| C535 | probe-only c1 above DeepCoF-MCNN in eight and level in one | PASS |
| C535 | at Jaccard 0.1 DeepCoF-MCNN is above probe-only c1 | PASS |
| C536 | candidates with 6 Å and with density peaks | PASS |
| C567 | 6 Å: candidates, Top-3 (mean ± sd) at 6 Å and at 8 Å, both splits | PASS |
| C567 | 6 Å: no T3 match for either model on the sequence split | PASS |
| C568 | density peaks: candidates, Top-3 of the two models and of the baselines | PASS |
| C569 | density peaks: per-seed Top-3 of ESM2+Probe+MCNN, T3 | PASS |
| C569 | T3 Top-3 under density peaks: DeepCoF-MCNN 0,0,0; ESM2+Probe+MCNN with 0, 1 and 2 kinases | PASS |
| C573 | discussion repeats the density peaks values | PASS |
| C574 | conclusion repeats them | PASS |
| C530 | abstract density peaks values (sequence split; domain split 0.217 and 0.163 checked in claim_checks_suppl2) | PASS |
| C571 | unknown A/C kept: Top-3 means 0.085 to 0.078 and 0.062 to 0.054, others unchanged | PASS |
| C572 | reference verified only gives the same Top-1/3/5/10 as positive and unknown in every row | PASS |
| C572 | 7 of 1,049 residues of the 119 reference pockets are unknown (recount from c0_inputs) | PASS |
| C572 | 3 or 4 candidates among 52 to 54 in seed 2026 (d9_summary of the server: 3 of 54, 4 of 52) | PASS |
| C563 | P6 correction described | PASS |
| C564 | density peaks rule as in appendix H2: nearest higher-scoring seed within 8 Å, otherwise a new candidate | PASS |
| C566 | A, C kept, B left out of both sides; reference as it is and reduced | PASS |
