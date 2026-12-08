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

## Supplementary Tables S2A and S2B. The ADP of the condition with ADP

**Table S2A. Share of the ADP footprint that lies in the ATP core.**

Note: footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis.

| Set | Runs or samples | Share ≥ 0.3 | Share ≥ 0.5 | Share ≥ 0.7 | Median share |
|---|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 126 | 124 | 108 | 0.93 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 125 | 123 | 107 | 0.93 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | 0.93 |

**Table S2B. Coverage of the ATP core and contact of the fragments and ligands with the ADP.**

Note: footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis.

| Set | Proteins with ≥ 2 of 3 fragments | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 41 of 44 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 41 of 43 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | – | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |

## Supplementary Tables S3 to S5. Coverage, AURKA on an experimental structure and mean-shift in detail

Table S3 gives the coverage of the reference pockets with mean-shift, Table S4 the check of AURKA on an experimental structure and Table S5 the sensitivity of mean-shift. Table S4 is over one kinase and the other two over 43 kinases and 114 reference pockets. Tables S3 and S5 use the same matching as Table 8. No test is run.

**Table S3. Reference pockets matched among the three and the ten highest-ranked candidates (of 114), with candidates built by mean-shift on the sequence-cluster split (one run, or mean over three training seeds)**

| Method | Split | Top-3 | Top-10 |
|---|---|---|---|
| P2Rank | not used | 10.0 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 11.0 | 11.0 |
| Probe-only, with ADP (c1) | not used | 12.0 | 12.0 |
| DeepCoF-MCNN | sequence clusters | 16.7 | 21.7 |
| ESM2+Probe+MCNN | sequence clusters | 10.0 | 16.0 |

**Table S4. Hits on AURKA with the Boltz-2 structure and with the experimental structure 4J8N.**

Note: one kinase; 4J8N is the T287D form; candidates are built by mean-shift; a hit is 0 or 1 for P2Rank and the probe-only baselines, and the number of the three training seeds that hit for the two models.

| Method | Structure | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---|---|---|---|
| P2Rank | Boltz-2 | 0 | 0 | 0 | 1 |
| P2Rank | 4J8N | 0 | 1 | 1 | 1 |
| Probe-only, fragments alone (c0) | Boltz-2 | 1 | 1 | 1 | 1 |
| Probe-only, fragments alone (c0) | 4J8N | 1 | 1 | 1 | 1 |
| Probe-only, with ADP (c1) | Boltz-2 | 1 | 1 | 1 | 1 |
| Probe-only, with ADP (c1) | 4J8N | 1 | 1 | 1 | 1 |
| ESM2+Probe+MCNN | Boltz-2 | 2 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |
| ESM2+Probe+MCNN | 4J8N | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |
| DeepCoF-MCNN | Boltz-2 | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |
| DeepCoF-MCNN | 4J8N | 3 of 3 | 3 of 3 | 3 of 3 | 3 of 3 |

**Table S5. Top-3 and Top-10 hit rates of DeepCoF-MCNN and ESM2+Probe+MCNN with candidates built by mean-shift at widths σ of 3 to 6 Å, with hard assignment or with τ = 0.3 (mean over three training seeds, sequence-cluster split)**

| Setting | DeepCoF-MCNN Top-3 | DeepCoF-MCNN Top-10 | ESM2+Probe+MCNN Top-3 | ESM2+Probe+MCNN Top-10 |
|---|---|---|---|---|
| σ = 3 Å, hard | 0.256 | 0.341 | 0.178 | 0.287 |
| σ = 3 Å, τ = 0.3 | 0.271 | 0.380 | 0.186 | 0.302 |
| σ = 4 Å, hard | 0.310 | 0.395 | 0.209 | 0.318 |
| σ = 4 Å, τ = 0.3 | 0.326 | 0.403 | 0.202 | 0.326 |
| σ = 5 Å, hard | 0.287 | 0.310 | 0.186 | 0.209 |
| σ = 5 Å, τ = 0.3 | 0.279 | 0.318 | 0.194 | 0.217 |
| σ = 6 Å, hard | 0.186 | 0.202 | 0.163 | 0.163 |
| σ = 6 Å, τ = 0.3 | 0.163 | 0.178 | 0.171 | 0.171 |

## Supplementary Tables S6 to S8. Windows and block widths of the multi-scale block

Supplementary Tables S6 to S8 and Figures S4 to S6 give the 19 settings of the multi-scale block of DeepCoF-MCNN that the rule of Section 3.4 compares: seven sets of windows at the block width of 1,280 and four sets of windows at four widths.

The windows are compared in Table S6 and Figure S4, the block widths in Table S7 and Figure S5, and the twelve settings at the smaller widths together with the four sets of windows that were run at every width in Table S8. Table S6 gives the seven sets of windows at the block width of 1,280, each row being one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues, and the width of 1,280 being the width of the ESM-2 embedding.

**Table S6. Seven sets of windows of the multi-scale block of DeepCoF-MCNN at the block width of 1,280, evaluated by validation AUPR and the four test measures of Table 4 (mean ± standard deviation over three training seeds)**

| Windows | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |
|---|---:|---|---|---|---|---|
| 4, 8 | 228,547 | 0.1224 ± 0.0024 | 0.1355 ± 0.0017 | 0.1656 ± 0.0026 | 0.1289 ± 0.0149 | 0.6546 ± 0.0450 |
| 2, 4, 8 | 232,387 | 0.1180 ± 0.0022 | 0.1384 ± 0.0103 | 0.1678 ± 0.0106 | 0.1259 ± 0.0248 | 0.6577 ± 0.0876 |
| 4, 8, 16 (default) | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 |
| 8, 16, 32 | 286,147 | 0.1164 ± 0.0019 | 0.1350 ± 0.0052 | 0.1644 ± 0.0064 | 0.1157 ± 0.0336 | 0.6264 ± 0.0955 |
| 16, 32, 64 | 357,827 | 0.1162 ± 0.0016 | 0.1400 ± 0.0082 | 0.1672 ± 0.0079 | 0.1254 ± 0.0234 | 0.6427 ± 0.0563 |
| 4, 8, 16, 32 | 292,547 | 0.1153 ± 0.0024 | 0.1401 ± 0.0047 | 0.1680 ± 0.0054 | 0.1271 ± 0.0289 | 0.6516 ± 0.0859 |
| 4, 8, 16, 32, 64 | 375,747 | 0.1176 ± 0.0030 | 0.1360 ± 0.0084 | 0.1651 ± 0.0063 | 0.1284 ± 0.0147 | 0.6926 ± 0.0208 |

The validation AUPR of the seven rows ranged from 0.1153 to 0.1224, the highest being the windows 4, 8 and the default having 0.1161 ± 0.0043, a gain of 0.0062 against the standard deviation of 0.0043 of the default. In the test columns the windows 4, 8 were below the default in the four measures, the macro AUPR over clusters of the seven rows ranged from 0.1350 to 0.1455, and the highest was that of the default, 0.1455 ± 0.0083. Figure S4 shows the curves behind the AUROC and the micro AUPR of Table S6: at a recall of 0.005 the precision of the seven sets ranged from 0.4338 to 0.7778, the lowest being that of the default, at a recall of 0.10 from 0.2021 to 0.2439, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.4062 to 0.4641.

Table S7 gives the four block widths at the default windows 4, 8 and 16, a width being the number of numbers that the block keeps for each residue, so that a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block. A smaller width first maps the 1,280 numbers of the embedding to that width with a linear layer, which adds 1,281 parameters for each unit of width and is absent at the width of 1,280, so the width of 256 has more parameters (400,067) than the width of 1,280 (250,307).

**Table S7. Four block widths of the multi-scale block of DeepCoF-MCNN at the default set of windows (4, 8 and 16), evaluated by validation AUPR and the four test measures of Table 4 (mean ± standard deviation over three training seeds)**

| Block width | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |
|---:|---:|---|---|---|---|---|
| 64 | 120,707 | 0.0828 ± 0.0032 | 0.1061 ± 0.0022 | 0.1266 ± 0.0066 | 0.0841 ± 0.0104 | 0.6359 ± 0.0750 |
| 128 | 213,827 | 0.0832 ± 0.0053 | 0.1031 ± 0.0028 | 0.1255 ± 0.0038 | 0.0854 ± 0.0174 | 0.6237 ± 0.0923 |
| 256 | 400,067 | 0.0862 ± 0.0027 | 0.1116 ± 0.0065 | 0.1359 ± 0.0058 | 0.0747 ± 0.0118 | 0.5299 ± 0.0558 |
| 1,280 (default) | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 |

The width of 1,280 had the highest validation AUPR (0.1161 ± 0.0043 against 0.0828 to 0.0862) and the highest macro AUPR over clusters (0.1455 ± 0.0083 against 0.1031 to 0.1116), and the AUROC of the width 256 was 0.5299 ± 0.0558 against 0.6776 ± 0.0415 at the width 1,280. Figure S5 shows the curves behind the AUROC and the micro AUPR of Table S7: at a recall of 0.005 the precision of the four widths ranged from 0.1350 to 0.4338, at a recall of 0.10 from 0.1049 to 0.2374, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.2822 to 0.4461, the highest value of each being that of the width 1,280. Table S8 gives the validation AUPR and the macro AUPR over clusters of the four sets of windows that were run at every width, each row being one set of windows and each column one block width; the columns of the width 1,280 hold the values of four rows of Table S6.

**Table S8. Validation AUPR and macro AUPR over clusters of four block widths for each of the four sets of windows that were run at every width (mean ± standard deviation over three training seeds)**

| Windows | Validation AUPR, width 64 | Validation AUPR, width 128 | Validation AUPR, width 256 | Validation AUPR, width 1,280 | Macro AUPR over clusters, width 64 | Macro AUPR over clusters, width 128 | Macro AUPR over clusters, width 256 | Macro AUPR over clusters, width 1,280 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4, 8 | 0.0875 ± 0.0021 | 0.0850 ± 0.0058 | 0.0917 ± 0.0014 | 0.1224 ± 0.0024 | 0.1002 ± 0.0052 | 0.1067 ± 0.0048 | 0.1108 ± 0.0106 | 0.1355 ± 0.0017 |
| 4, 8, 16 (default) | 0.0828 ± 0.0032 | 0.0832 ± 0.0053 | 0.0862 ± 0.0027 | 0.1161 ± 0.0043 | 0.1061 ± 0.0022 | 0.1031 ± 0.0028 | 0.1116 ± 0.0065 | 0.1455 ± 0.0083 |
| 4, 8, 16, 32 | 0.0815 ± 0.0039 | 0.0812 ± 0.0019 | 0.0902 ± 0.0012 | 0.1153 ± 0.0024 | 0.1070 ± 0.0041 | 0.1056 ± 0.0015 | 0.1100 ± 0.0125 | 0.1401 ± 0.0047 |
| 4, 8, 16, 32, 64 | 0.0867 ± 0.0049 | 0.0826 ± 0.0020 | 0.0905 ± 0.0083 | 0.1176 ± 0.0030 | 0.1044 ± 0.0075 | 0.1105 ± 0.0062 | 0.1049 ± 0.0079 | 0.1360 ± 0.0084 |

In each of the four sets of windows the width of 1,280 had the highest validation AUPR and the highest macro AUPR over clusters, and the four validation AUPRs at that width (0.1153 to 0.1224) were above the twelve values at the widths 64, 128 and 256 (0.0812 to 0.0917), as were the macro AUPRs over clusters (0.1355 to 0.1455 against 0.1002 to 0.1116).

## Supplementary Figures S1 to S11. Drawings and curves of the analyses of the main text

Figures S1 to S11 belong to the analyses of the main text: the sensitivity of the pocket candidates to the width of mean-shift (S1), the curves of ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN (S2) and of the Boltz-2 groups added to ESM2+MCNN one at a time (S3), the curves of the seven sets of windows (S4) and of the four block widths (S5), the 19 settings of the multi-scale block (S6), the curves of the controls of the Boltz-2 groups (S7), the curves of DeepCoF-MCNN, ESM2+Probe+MCNN and two published models (S8), the ADP in the ATP core (S9), the mutant forms of Aurora kinase A (S10) and the co-folding of seven ligands with Aurora kinase A (S11).

![Figure S1](figures/figure_s1_meanshift_sensitivity.png)

**Figure S1. Sensitivity of the pocket candidates to the width σ of mean-shift.** Top-3 (A) and Top-10 (B) hit rate of DeepCoF-MCNN and ESM2+Probe+MCNN on 43 kinases and 114 reference pockets (mean over three training seeds, sequence-cluster split), with hard assignment or with τ = 0.3 at σ = 3, 4, 5 and 6 Å (Table S5). The frame marks the setting of the analysis. Colour is the hue of the model, darker for higher, on the same scale in both panels.

![Figure S2](figures/figure_curves_models_ladder.png)

**Figure S2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN of Table 4 on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one model differs between its highest and lowest seed by 0.022 to 0.078)**

![Figure S3](figures/figure_curves_models_groups.png)

**Figure S3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of ESM2+MCNN, of the three models in which one Boltz-2 group is added to it (group S: ESM2+Pairformer+MCNN, group G: ESM2+Geometry+MCNN, group Q: ESM2+Probe+MCNN) and of DeepCoF-MCNN, which has the three groups, of Table 4 on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one model differs between its highest and lowest seed by 0.032 to 0.099)**

![Figure S4](figures/figure1_mcnn_windows.png)

**Figure S4. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the seven sets of windows of Table S6 on the 44 proteins (mean of the curves of three training seeds; the seven sets differ in colour and in line style; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one set differs between its highest and lowest seed by 0.041 to 0.183 across the seven sets)**

![Figure S5](figures/figure2_mcnn_width.png)

**Figure S5. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the four block widths of Table S7 on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one width differs between its highest and lowest seed by 0.078 to 0.184)**

![Figure S6](figures/figure_s4_mcnn_settings.png)

**Figure S6. The 19 settings of the multi-scale block of DeepCoF-MCNN.** (A) Validation AUPR (mean of the five folds) of each of the three training seeds (dots) and their mean (bar). (B) Macro AUPR over clusters on the test folds, mean ± standard deviation over the three seeds (n − 1; the single-seed test values were not stored). The upper group is the seven sets of windows at 1,280 filters (Table S6) and the lower group is four sets of windows at the widths of 64, 128 and 256 filters (Tables S7 and S8; the width of 1,280 of these four sets is in the upper group). The dashed line is the default setting (windows 4, 8 and 16, 1,280 filters); the setting with the highest validation AUPR was the windows 4 and 8 at 1,280 filters.

![Figure S7](figures/figure_curves_models_controls.png)

**Figure S7. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the controls of Table 5 on the 44 proteins: DeepCoF-MCNN, DeepCoF-MCNN with the group S, G, Q or the three groups shuffled across proteins (dashed, in the colour of the group of Figure S3; dotted, the three groups) and ESM2+MCNN (mean of the curves of three training seeds; grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds of one model differs between its highest and lowest seed by 0.046 to 0.218)**

![Figure S8](figures/figure3_curves_44.png)

**Figure S8. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of DeepCoF-MCNN and ESM2+Probe+MCNN (mean of the curves of three training seeds) and of two published models (one run each) on the 44 proteins (grey dashed line, random level; the curves of the single seeds are not drawn, and the AUROC of the three seeds was 0.647, 0.661 and 0.725 for DeepCoF-MCNN and 0.501, 0.600 and 0.598 for ESM2+Probe+MCNN)**

![Figure S9](figures/figure_s6_adp_atp_core.png)

**Figure S9. Share of the footprint of the ADP that lies in the ATP core in the probe runs of the condition with ADP.** One run is one protein and one probe fragment (44 proteins, 3 fragments, 132 runs); the footprint of the ADP is the residues that touch it in at least two of three samples. Dashed lines are the thresholds 0.3, 0.5 and 0.7 with the number of runs at or above them, and the solid line is the median (Table S2A).

![Figure S10](figures/figure_s7_aurka_mutants.png)

**Figure S10. Jaccard index between the highest scores of the 16 mutant forms of AURKA and of the wild type.** Seed 2026; condition with the group G of each form from its Boltz-2 apo structure. One dot is one form, for the k = 10, 20 and 50 highest scores; the solid line is the median of the 16 forms and the dashed line the median Jaccard index between wild types of different seeds (Section 3.6). The right column is the number of residues of the second pocket among the 20 highest scores (7 for the wild type). The form in bold is the only form with a substituted residue in the second pocket; the name of its seven substitutions is K124A, Q154N, A203S, R251K, T287A, T288A and E336D. The Jaccard index of the wild type with itself is 1 by definition and is not drawn.

![Figure S11](figures/figure_s8_cofold_aurka.png)

**Figure S11. Co-folding of seven ligands with AURKA by Boltz-2.** Each row is one ligand: five ligands of the second pocket (positive), the ATP-cleft ligand VX6 and the decoy ibuprofen (IBP). The three cells of a ligand and a condition are the three samples of one Boltz-2 seed (2026): the ligand alone (c0) and the ligand with ADP (c1). (A) Share of the contact residues (heavy atoms within 4.0 Å) that lies in the second pocket (pocket 2). (B) Share that lies in the reference pockets 3 to 7, without the two residues that pocket 2 shares with them. (C) ipTM. (D) Whether the rule written before the run places the ligand in the second pocket (a share in A of at least 0.5 in at least two of the three samples). The ATP-cleft ligand is not placed in the second pocket in either condition, and the decoy is placed in both. No sample has a share in the pockets 3 to 7 above 0.17. The second pocket is pocket 2 of AURKA, the second pocket by size (14 residues, 36 ligand copies), which lies in stratum T1 next to the ATP site; it is one pocket and not the set of the pockets of strata T1 to T3. Table 13 gives the shares of panels A and B and the share in the ATP pocket alone.
