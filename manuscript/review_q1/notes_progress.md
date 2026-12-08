# Running notes — SELF-REVIEW-Q1-2026-12-07 (working draft)

## Chunk manuscript.md L1-40 (banner, title, abstract, Intro 1.1-1.4, Methods 2.1-2.2)
- Abstract (L9): residue macro AUPR 0.1455 +/- 0.0083 vs random 0.0559, ESM2+MCNN 0.0869 +/- 0.0045, LBS-pLM 0.0708, P2Rank 0.0781; shuffled-Boltz control 0.0866. Pocket Top-3 0.326 +/- 0.047 vs P2Rank 0.209, ADP probe 0.279. States 0.326 lies INSIDE 95% CI of both probe-only baselines and above P2Rank CI (0.081-0.314) -- note: "above that of P2Rank (0.081 to 0.314)" but 0.326 > 0.314 only marginally; check Table.
- Abstract explicitly concedes mean-shift settings tuned on reported kinases -> "not independent estimates". Good faith; still judge Conclusion.
- Abstract claims "the gain comes from information about the protein" from shuffle control (0.0866 ~= ESM2-only 0.0869) -- i.e. shuffled Boltz adds nothing; wording "real residue-level information" is mechanistic-ish; also "three seeds" variance "scores differ much between seeds" (vague quantity).
- Intro 1.1-1.2 heavily descriptive, long single paragraphs; literature claims numeric (AUROC 0.968 etc.) attributed to [4,5] -- cannot verify sources (no network).
- L19 notes Boltz-2 trained on PDB; L27 states memorisation cannot be separated -> leakage acknowledged (do not rest major comment on it).
- Methods 2.1: 44 proteins, drug-like 10-50 heavy atoms, length cut <=1132 made after seeing run times (declared); six longer kinases = independent test.
- 2.2: 984 pos / 17,699 neg / 6,990 unknown; 18,683 scored, 5.27% positive. Text reconciles 984 vs 985 in Table 1 (P54646 res 24, 4CFE 3.023 A).

## Chunk L40-99 (Table 1, 2.2 splits, Table 2, 2.3 ESM2+MLP)
- Table 1A "Positive residues 985" vs Table 1B 984 — reconciled in text (L37). Not a defect, but the table itself carries no footnote; minor.
- Fold imbalance severe: fold 0 = single cluster of 8 proteins holding 451/984 (45.8%) positives, positive rate 0.167; fold 1 test = 4 proteins, 31 positives (text admits early stopping/scores of that fold rest on few proteins). Macro-AUPR over clusters mitigates partly; still unit-of-inference question (protein vs cluster vs residue).
- MMseqs2 clustering at 30% id / 0.8 coverage both ways, single linkage (legitimate per instructions). Clusters/folds fixed on 58 kinases, kept.
- Fold packing deterministic (greedy by positives) — no randomness, so no split variance reported anywhere: only 3 training seeds. Only one split realisation -> uncertainty excludes split variance.
- Domain-cluster split: prespecified 30% id threshold failed (2 clusters), 50% used instead = post hoc change, documented. Leak removed: ABL1/SRC, KIT/FGFR2. Domain split scored at POCKET level only, so residue-level numbers (headline AUPR) are never checked against the stricter split. Potential major comment.
- 2.3: ESM2+MLP 86,337 params; sequence windows 1,022/stride 511 mean-pooled. Loss weighted BCE w+.

## Chunk L99-148 (2.3 end, 2.4 Boltz features, 2.5 architectures+Table 3, 2.6 metrics/declared comparisons, 2.7 published models, 2.8 AURKA start)
- Training: AdamW 1e-3, <=100 epochs, early stop on validation AUPR (patience 10), 3 seeds (2026-2028). Permuted-label pipeline control (1 seed only).
- 2.4: features frozen, no ligand of labelled structures given; probe fragments fixed in advance; benzamide replaced because identical to a labelled ligand (UNU/PRKACA/6SNX) — good provenance. Admits: "no other set of fragments was tried, and the effect of the choice of fragments on group Q was not measured" — sensitivity gap, fairly disclosed.
- Group G missing for 3 proteins (P49759, Q13873, Q8NB16) -> missing-feature flag zeroes Boltz terms. Missingness handled by flag, not imputation; effect on macro scores not quantified.
- Boltz-2 run with EMPTY MSA; defaults recycling 3, 200 sampling steps "were not set". Single structure sample for S/G, 3 samples for Q -> probe frequencies from 3 samples only (coarse, values in {0,1/3,2/3,1}); no sampling-variance estimate. Potential major: Q features have Monte Carlo noise with n=3 and seed 2026 only.
- 2.5: six models; DeepCoF-MCNN 250,307 params. Feature-dropout p=0.2 on Boltz terms, dropout 0.3. MCNN windows justified by positive-clustering statistic (92.0% within 4 residues vs 55.1% expected) — explicitly says this does not show the block helps.
- "tested in 19 settings that change the set of windows and the width" (Section 3.1) -> 19 architecture settings = multiplicity/selection concern; need to see whether main model selected after seeing results.
- 2.6: NO intervals and NO tests at residue level; 3 seeds SD only. Four comparisons vs ESM2+MCNN; three declared pre-run, Probe exploratory. Honest about non-independence of the four metrics and about micro pooling across folds with different scales. Macro AUPR over clusters = primary.
- 2.7: LBS-pLM scores NOT out of fold for these proteins: 30/44 in training lists -> they add a 14-protein non-overlap subset (292 positives). P2Rank run on Boltz-2 PREDICTED apo structures, profile alphafold; overlap not analysed. Comparison fairness: both baselines run as-is, not trained on this label -> the manuscript says so; must check whether Results/abstract wording respects it (abstract says "beyond two published predictors" — arguably overclaims since baselines untrained on this label).
- 2.8: AURKA reference pockets from 200 usable of 202 RCSB entries; ligand copies >=15 heavy atoms; Jaccard >=0.5 single linkage into 9 pockets (reference-pocket definition, distinct from candidate grouping = mean-shift; check 2.9).

## Chunk L148-187 (2.8 end, 2.9 pocket rules, 2.10, 2.11 long6, 3.1 + Table 4)
- 2.9: candidate grouping = mean-shift only (sigma 4 A, tau 0.3) — no leftover of single-linkage/density-peaks/peeling for CANDIDATE grouping. Reference pockets still use Jaccard 0.5 single linkage of observed ligand copies (that is the reference definition, not candidate grouping).
- 2.9 admits sigma/tau set on the same 43 kinases / 114 reference pockets, no held-out set; sensitivity grid in S5. Also "minimum of 4 residues was chosen by hand and no other value was tried"; candidate score = mean of 5 highest residue scores (ad hoc, unexamined); 60 top residues as seeds (ad hoc).
- Matching Jaccard >=0.25 (lenient); ATP candidate removed before ranking -> Top-3 is after removing the easiest candidate; coverage and removed ATP rank reported.
- Uncertainty: 95% CI by 1,000 bootstrap resamples of sequence CLUSTERS for single-run methods; for own models only mean+/-SD over 3 seeds, NO bootstrap CI -> asymmetric uncertainty reporting between own model and baselines. Major: comparison of a point estimate +/- seed SD against bootstrap CIs is not like-for-like; no interval combining both sources.
- 2.11 long6: Boltz-2 cannot run full length so sequences CUT to 560-residue windows centred on kinase domain + positives -> window chosen using positive-residue positions (label information used to place the window; declared but is label-dependent preprocessing). Scores are ENSEMBLE of 5 fold models (not out-of-fold) -> explicitly said not comparable with Table 11. 9 reference pockets, 7 of them from a single ligand copy; CDC42BPB pocket has 2 residues and cannot match a >=4-residue candidate -> the test is near-uninformative by construction (ceiling <= 5/6 or so). Major comment material.
- 3.1 Table 4: DeepCoF-MCNN macro-over-clusters 0.1455+/-0.0083 vs ESM2+MCNN 0.0874+/-0.0043, ESM2+MLP 0.0869+/-0.0045. Note ABSTRACT attributes 0.0869 to "ESM-2 with a small network alone" — that is ESM2+MLP, but the DECLARED comparator is ESM2+MCNN (0.0874). Ambiguous labelling in abstract; numbers both present in Table 4.
- AUROC: ESM2+Pairformer+MCNN (0.7151) > DeepCoF-MCNN (0.6776); ESM2+Probe+MCNN AUROC 0.5663 (near chance) yet high macro AUPR 0.1488 -> inconsistent ranking across metrics; the abstract reports only AUPR. Selective-metric emphasis to weigh (manuscript does state PR is primary and pre-declared, which mitigates).
- Permuted-label control: 0.0599 macro-cluster ~ random 0.0559. Good.

## Chunk L187-241 (3.1 ablation of block: Tables 5-7, Figures 1-2; start 3.2)
- MAJOR: prespecified selection rule (validation AUPR gain > SD of default) was PASSED by windows 4,8 at width 1,280, i.e. the rule selected a setting OTHER than the default. The authors kept the default after comparing TEST scores (L234: "The test scores of the selected setting are lower than those of the default in the four measures ... so they do not argue for changing the main model"). The prespecified rule was therefore overridden using held-out test performance; the headline 0.1455 is also the maximum macro-AUPR-over-clusters of all 19 settings (Tables 5-7 range 0.1002-0.1455). Headline residue-level number is best-of-19 with test-aware retention -> optimistic; no optimism correction, no nested selection.
- Positive: all 19 settings reported, and the manuscript states the rule's outcome openly rather than hiding it.
- Width dominates (1,280 vs 64/128/256), windows do little; AUROC unstable across settings (0.5299-0.6926) with SDs up to 0.0955 — seed instability large relative to reported differences.
- L234 end: no model has the MCNN block removed while Boltz groups are on, so the block's contribution with Boltz features is unmeasured; ESM2+MLP vs ESM2+MCNN confounded by the 64-unit projection (stated).

## Chunk L241-295 (Table 8 shuffle controls, 3.3 Tables 9-10 + Figure 3, 3.4 start + Table 11)
- Table 8: SGQ shuffled 0.0866+/-0.0065 = ESM2+MCNN 0.0874+/-0.0043 (abstract's 0.0866 traced to Table 8, correct). Q shuffle -0.0273, S shuffle -0.0173, G shuffle ~0 (0.1451) -> group G contributes nothing measurable at residue level, yet G is kept in the main model and is the source of the structure used for pocket geometry. Worth a comment: G's role should be stated as structural scaffolding, not information.
- Table 9: DeepCoF 0.1455 vs LBS-pLM 0.0708, P2Rank 0.0781 (abstract numbers match Table 9). AUROC 0.6776+/-0.0415 vs LBS-pLM 0.6403 — overlapping within one SD; abstract omits AUROC comparison with published models. Mild selective emphasis; Methods declared PR primary.
- Baselines are single runs; own models 3 seeds. Neither baseline trained on this label (stated). Abstract phrase "beyond ... two published predictors" risks reading as beating trained competitors; narrow to "beyond two published predictors applied without retraining".
- Table 10 (14 non-overlap proteins): DeepCoF 0.2051+/-0.0154 vs 0.0833/0.0917. Caveats stated (small, AURKA included, no interval). Note AURKA is both the showcase case study and a member of this favourable subset — circularity to flag as minor/major-lite.
- Table 11: Top-3 DeepCoF 0.326+/-0.047; P2Rank 0.209; probe c0 0.233; probe c1 0.279; ESM2+Probe+MCNN 0.202+/-0.059. NOTE: probe-only baselines have IDENTICAL Top-3/5/10 (0.233 and 0.279) => they generate few candidates (saturation); Top-10 comparison therefore favours the model mechanically. Table 11 shows NO confidence intervals although Methods promise 1,000-resample cluster bootstrap for single-run methods; the abstract quotes a P2Rank CI (0.081-0.314) not present in Table 11 -> check later tables / supplementary (possible text-vs-table gap).

## Chunk L295-339 (3.4 text, Tables 12-13, ADP check, 3.5 Tables 14-15 start)
- L297 gives the 95% CIs in TEXT only (P2Rank 0.081-0.314; probe c0 0.086-0.357; probe c1 0.135-0.400) — Table 11 has no CI column. Text/table reporting asymmetry; abstract's claim "above that of P2Rank (0.081 to 0.314)" rests on 0.326 vs upper end 0.314, a margin of 0.012 for a point estimate whose own seed range is 0.279-0.372. Point estimate lies BELOW the P2Rank upper limit in 1 of 3 seeds (0.279) -> abstract's "above" is fragile. MAJOR claim-evidence issue (magnitude/uncertainty).
- L297: seed Top-3 of DeepCoF 0.279/0.372/0.326 (range 0.093) and of ESM2+Probe+MCNN 0.256/0.209/0.140 (range 0.116), "of the size of the difference of 0.124 between the means" — authors state the comparison is not resolvable. Conclusion/abstract must not claim an ordering.
- Candidate counts: P2Rank 10.0 candidates/kinase vs mean-shift 5.02 -> Top-k not matched on candidate budget; probe-only baselines saturate (Top-3 = Top-10). Fair-benchmark comment: report hit rate at equal candidate budget or report coverage vs number of candidates.
- Mean-shift sensitivity: Top-10 of DeepCoF 0.403 (sigma 4) -> 0.318 (5) -> 0.178 (6). Strong dependence on a parameter tuned on the evaluated set. MAJOR.
- Table 12 strata: T1 0.387, T2 0.098, T3 0.095 vs probe c0 T3 0.286 and P2Rank T3 0.214 — the model is WORSE than baselines in the farthest stratum, i.e. exactly the "distal" regime the title emphasises. Title/abstract scope issue: "distal ligand-binding pockets" while the gain sits in T1, the near-ATP stratum.
- Table 13: domain-cluster split lowers DeepCoF Top-3 to 0.264+/-0.048 but RAISES ESM2+Probe+MCNN to 0.240+/-0.027; on domain clusters the two models are indistinguishable. Text says split did not move both in one direction (accurate). But the headline 0.326 comes from the split with the known ABL1/SRC and KIT/FGFR2 leak; the leak-free estimate is 0.264. Abstract reports only 0.326 -> selective reporting of the less conservative split. MAJOR.
- ADP check: ADP occupied ATP core in 124/132 runs but did not block (fragment within 4 A of ADP in 150/396 samples); interpretation stated carefully.
- Table 14 AURKA: DeepCoF AP 0.341/0.358/0.355 vs random 0.054; ESM2+Probe+MCNN 0.223/0.371/0.132 (one seed above main model). Counts 4/4/6 of 14 in top-10.

## Chunk L339-388 (Table 15, AURKA pocket-level text, 3.6 mutants + Table 16, 3.7 start)
- Table 15: under the stricter null (positives-only) the second-pocket enrichment survives at k=10,20 but not at k=50 (8 vs 7.52, 7 vs 7.00, 7 vs 7.26). AURKA signal is therefore largely "the model ranks labelled positives high", with modest preference for the second pocket specifically.
- ROC of second-pocket vs ATP-pocket residues 0.539/0.624/0.557 -> no preference. Authors state this. Any abstract/conclusion wording about "locating distal pockets" in AURKA must respect it.
- AURKA at pocket level: DeepCoF matched second pocket at Top-1 in only 1 of 3 seeds; the probe-only baseline with fragments alone matched it too. Authors say it does not show the model favours it. Good.
- 4J8N check: no method lost a hit; P2Rank IMPROVED (Top-10 -> Top-3) and ESM2+Probe+MCNN improved (2/3 -> 3/3) while DeepCoF was already at ceiling -> the predicted-structure choice, if anything, disadvantages baselines elsewhere. Should be noted as a benchmark-fairness question: all residue-scoring methods and P2Rank use the Boltz-2 predicted apo structure, so P2Rank is handicapped (its own alphafold profile, predicted structure) while the model's features come from the same structure generator. MAJOR-lite (fairness/confounding).
- 3.6 mutants: declared condition met 15/15; authors note a model ignoring substitutions would also pass -> the control is not informative about sensitivity. Only 1 of 16 forms substitutes a residue in the second pocket.
- Table 16 co-folding: ibuprofen DECOY placed in second pocket in both conditions with ipTM in range of true ligands; 2 of 5 true ligands not placed without ADP. So the co-folding check fails to discriminate. Authors say so explicitly. Must check Discussion/Conclusion does not use the check as support.

## Chunk L388-486 (3.7 long6 text, Discussion 4.1-4.7, Conclusion, availability, AI disclosure, References 1-35)
- Discussion is unusually self-critical and matches the tables; 4.5 and 4.7 already state most limits. The gap is between Discussion/Results (careful) and Abstract/Conclusion (assertive): "add real residue-level information", "beyond two published predictors", "away from the ATP pocket".
- 4.2 L404: "The main model was named in the design of the study ... and it is kept: in Table 4 it has the highest value in four of the five columns" -> retention justified by test scores again (see M on selection).
- 35 references; items [4,5,7,8,9,10,13] dated 2026. NOT VERIFIED (no network, no DOI resolution permitted).
- Data availability: public GitHub repo named (first commit 30f267b) — contents NOT VERIFIED. AI-use disclosure present and specific.

## Supplementary + check-file comparison
- Supplementary defines Tables S1-S5; all five are cited in manuscript.md. Cross-reference audit: Tables 1-17 all defined and cited; Figures 1-3 defined and cited; all "Section x.y" references resolve. No wrong cross-reference found.
- S5: sigma=4 A, tau=0.3 is the ARGMAX of the 8-cell grid for DeepCoF Top-3 (0.326 vs 0.271/0.279/0.163) and Top-10 -> the reported setting is the best cell on the same data it is evaluated on.
- S1/S3/S4 numbers agree with the narrative in 3.5 (checked row by row).
- I compared every table row in manuscript/checks/s1_tables_2026-12-04.md (19 blocks) with the tables of manuscript.md and supplementary.md with a script: all rows matched verbatim, 0 mismatches.
- Numbers in abstract and Conclusion that appear in NO table: 0.0559 (random level) and 0.314 (upper end of the P2Rank 95% interval).
- claims.csv: 444 rows, text stored as sha256; I recovered claim ids by hashing manuscript sentences (Abstract C600-C606, Conclusion C870-C879, Results C724-C823, Discussion C825-C869).
- review_notes.md final entry states the abstract number 0.0869 +/- 0.0045 was added as "(ESM2+MCNN)"; Table 4 assigns 0.0869 +/- 0.0045 to ESM2+MLP and 0.0874 +/- 0.0043 to ESM2+MCNN -> misattribution in the abstract.
- review_notes.md 2026-12-07 and pocket_ranking/25_decision_one_grouping_2026-12-07.md record that other pocket-grouping procedures were run and that only mean-shift is now reported, and that the manuscript deliberately does not say mean-shift was fixed before the data. The manuscript gives no sentence telling the reader that a choice among grouping procedures was made -> prespecification disclosure gap (major).
- No read was refused; no gaps in coverage of manuscript.md (lines 1-486 all read).

## Outputs
- review_report.md written (about 6,000 words), lint READY_FOR_HUMAN_REVIEW, 0 errors, 0 warnings, 22 structured comments (M1-M12, m1-m10).
- claim_matrix.csv written, 24 rows, validator VALID_WITH_ALIGNMENT_GAPS, 0 errors, 0 warnings; 7 supported, 16 partly_supported, 1 unsupported.
- No file outside manuscript/review_q1/ was created or modified.
