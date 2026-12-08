# Self-review of an unpublished manuscript — working draft; human verification required

- Review id: SELF-REVIEW-Q1-2026-12-07
- Reviewer model id: claude-opus-5 (Claude Opus 5), run locally through Claude Code at the author's request
- Capacity: author-requested reader. Not an assigned reviewer, not an editor, no decision of any kind
- Intake: `manuscript/review_q1/intake.json`, status READY_FOR_LOCAL_REVIEW, authorization basis `author_request`
- Target standard applied: Q1 computational biology / bioinformatics, illustrative venue set (Bioinformatics (OUP), Briefings in Bioinformatics, PLOS Computational Biology, Journal of Chemical Information and Modeling, Journal of Cheminformatics). The current author instructions of these journals were **not** checked live
- Status label: **working draft; human verification required**

## Materials actually read

- `manuscript/manuscript.md`, lines 1–486, read in consecutive chunks (1–40, 40–99, 99–148, 148–187, 187–241, 241–295, 295–339, 339–388, 388–422, 422–462, 462–486). No read was refused and no chunk was skipped
- `manuscript/supplementary.md`, lines 1–63 (Tables S1–S5)
- `manuscript/claims.csv`, 444 rows (claim text stored as SHA-256; identifiers recovered by hashing manuscript sentences and matching them)
- `manuscript/review_notes.md`, headings plus the last 25 entries (the author's editorial log)
- `manuscript/checks/s1_tables_2026-12-04.md`, all 19 table blocks
- `pocket_ranking/25_decision_one_grouping_2026-12-07.md`, `pocket_ranking/20_decision_only_single_label_2026-12-06.md`, and the directory listings of `pocket_ranking/results_s1`, `results_meanshift`, `results_long6_s1`
- Skill references: `ethical_review_practice.md`, `common_issues.md`, `statistical_reproducibility.md`

## What I did not do

- No experiment, fold, bootstrap, training run or re-scoring was executed for this review
- No DOI was resolved, no journal page opened, no current author instruction, word limit or data policy checked. Venue statements below are informed guesses about an illustrative set, not policy checks
- Reference existence and content, and the contents of the public repository named in Data availability, are **not verified**
- The result files under `pocket_ranking/results_*` were not opened beyond their names, so table numbers were not traced to score files
- Two mechanical text comparisons were run, and they are comparisons, not analyses: (a) every table row of `manuscript/checks/s1_tables_2026-12-04.md` compared with the table rows of `manuscript.md` and `supplementary.md` (all matched verbatim); (b) a search for numerals of the form `0.dddd` in the abstract and Conclusion inside the table text of both files

# Comments to authors

## Evidence-bounded summary

The manuscript asks whether frozen Boltz-2 and ESM-2 features can (i) rank the residues that contact drug-like ligands of the Kincore class Allosteric on human kinases and (ii) place such a pocket among a kinase's three best candidates once the ATP candidate is removed. It supplies a label (44 kinases, 18,683 scored residues, 984 positive, 5.27%), a deterministic five-fold sequence-cluster split, a domain-cluster split as a leakage check, six models on a shared network, two released comparators (LBS-pLM, P2Rank), two probe-only baselines, a pocket evaluation on 43 kinases with 114 reference pockets, a six-kinase held-out set and a prespecified AURKA case study.

The residue-level result is the strongest part: macro AUPR over clusters 0.1455 ± 0.0083 against 0.0874 ± 0.0043 for the same network without Boltz-2 features, 0.0708 for LBS-pLM and 0.0781 for P2Rank (Tables 4, 9), with a cross-protein feature shuffle returning the model to the no-Boltz level (0.0866 ± 0.0065, Table 8) and permuted labels returning the random level (0.0599 against 0.0559).

The pocket-level result does not reach that standard, and the manuscript largely says so. Top-3 = 0.326 ± 0.047 lies inside the 95% intervals of both probe-only baselines, exceeds the P2Rank upper end by 0.012, ranges across seeds from 0.279 to 0.372, falls to 0.264 ± 0.048 on the leakage-controlled split, is confined to the stratum nearest the ATP site (T1 0.387) while being below two baselines in the farthest stratum (T3 0.095 against 0.214 and 0.286), and uses mean-shift settings that are the best cell of the Table S5 grid, set on the evaluated kinases. The AURKA study is partly negative by its own measures: second-pocket-versus-ATP ROC 0.539–0.624, the stricter null not met at k = 50, and a decoy (ibuprofen) placed in the target pocket.

My reading: the residue-level contribution could reach a Q1 venue once the statistical presentation is repaired and two selection steps are disclosed; the pocket-level and AURKA parts are supporting and inconclusive material. The Discussion already holds most caveats — the abstract and Conclusion do not inherit them, and the architecture retention and the choice of grouping procedure are invisible to a reader of the paper alone.

## Strengths, tied to locations

1. **Negative and null controls that comparable papers often omit.** Cross-protein feature shuffling per group and combined (Section 2.5, Table 8), label permutation (Section 2.3, 3.1), a random level over 200 draws for every metric (Section 3.1), and byte-level reproduction of features and scores (Sections 3.5, 3.7).
2. **Leakage is hunted rather than assumed away.** MMseqs2 clustering with two-sided coverage (Section 2.2), a domain-cluster split built to test the first split with the two leaking pairs named (Section 2.2 below Table 2, Section 4.7), removal of a probe fragment found identical to a labelled ligand at Tanimoto 1.000 (Section 2.4), and the statement that LBS-pLM is not out of fold for 30 of 44 proteins with a 14-protein non-overlap subset (Section 2.7, Table 10).
3. **Prespecification is dated and declared comparisons are separated from exploratory ones** (Section 2.6; AURKA and pocket-matching rules, Sections 2.8–2.9).
4. **Failures are reported, not dropped.** The co-folding check is reported as having failed its discriminative purpose because a decoy entered the pocket (Table 16, Section 4.6); the mutant-form condition is called a low bar (Section 3.6); the contradicting stratum results are in Table 12 and repeated in the Conclusion.
5. **Numerical self-consistency.** All table rows of `manuscript/checks/s1_tables_2026-12-04.md` matched the tables of `manuscript.md` and `supplementary.md` verbatim, and cross-references resolve throughout (Tables 1–17, Figures 1–3, Tables S1–S5, every `Section x.y`).

## Major comments

### Major comment M1
- Location: Section 3.1, lines 188 and 234 (Tables 5–7); abstract line 9; Section 4.2 line 404.
- Observation: The multi-scale block was explored in 19 settings (57 runs of five folds). A rule fixed in advance — a setting replaces the default when its mean validation AUPR exceeds the default's by more than the default's seed SD — was passed by the windows (4, 8) at width 1,280, and the text states that the rule "therefore selects that setting". The default is nevertheless kept because "the test scores of the selected setting are lower than those of the default in the four measures". The retained configuration also holds the maximum macro AUPR over clusters of all 19 settings (0.1455 against a range of 0.1002–0.1455 across Tables 5–7).
- Evidence or criterion: A prespecified rule overridden by held-out performance is no longer prespecified, and the retained estimate then carries best-of-19 optimism (`statistical_reproducibility.md`, prediction models: tuning separated from evaluation, optimism correction).
- Why it matters: The headline residue-level number carries the paper's main claim and is quoted with no allowance for this selection; a machine-learning reviewer will read line 234 as selection on the test set.
- Requested action: Either make the rule binding and adopt (4, 8) at width 1,280, or keep the default and state in Section 3.1 and the abstract that it was retained after the rule-selected setting's test scores were seen, quoting the headline as the highest of 19 configurations with the validation gap (0.0062) beside it. No new computation is needed.

### Major comment M2
- Location: Abstract line 9; Section 3.4 lines 285, 297; Table S5; Conclusion line 432.
- Observation: The pocket headline (Top-3 = 0.326 ± 0.047) uses σ = 4 Å and τ = 0.3, which Table S5 shows to be the best cell of the eight-cell grid for both Top-3 (0.326 against 0.271, 0.279, 0.163 at σ = 3, 5, 6 Å) and Top-10, set on the same 43 kinases and 114 pockets that are reported. The abstract asserts that 0.326 is "above that of P2Rank (0.081 to 0.314)".
- Evidence or criterion: The margin over that interval is 0.012, about half of one kinase of 43 (1/43 = 0.023); the three seeds gave 0.279, 0.372 and 0.326, so one seed lies below the quoted upper end. A point estimate tuned to a grid maximum on the evaluation set is not comparable with the bootstrap interval of an untuned method.
- Why it matters: The abstract converts a tuned, seed-unstable point estimate into a statement of superiority; this is the sentence most likely to be quoted and challenged.
- Requested action: State instead that the value lies inside the intervals of the probe-only baselines and at the upper edge of the P2Rank interval, with a seed range of 0.279–0.372, under settings chosen on the evaluated kinases. An independent estimate would require fixing σ and τ on a disjoint kinase set before scoring.

### Major comment M3
- Location: Section 2.6; Section 2.9 (1,000-resample cluster bootstrap for single-run methods); Tables 4, 8–13, 17.
- Observation: Two uncertainty objects are used and neither appears in a table. The study's models are reported as mean ± SD over three seeds; untrained methods as point estimates with cluster-bootstrap intervals given in running text only (line 297). No table has an interval column, and the random level (0.0559) appears in no table.
- Evidence or criterion: The unit of inference is a kinase or a sequence cluster, and the dominant uncertainty is the small number of those units (43 kinases, 35 clusters, 14 in T3, 6 held out), not the training seed; three seeds cannot form an interval, as the manuscript says.
- Why it matters: Methods cannot be compared when each one's uncertainty is reported in a different currency, and several differences discussed in the text (0.326 against 0.279; 0.1455 against 0.1239) are smaller than plausible kinase-sampling uncertainty.
- Requested action: Apply one procedure to every method — a kinase or cluster bootstrap with the seed spread nested inside — and add the interval as a column of Tables 4, 9, 11, 12, 13 and 17 beside the seed SD; add the random level as a table row. This re-presents existing scores.

### Major comment M4
- Location: Title line 5; abstract line 9; Section 2.9 (strata); Table 12; Conclusion lines 432, 436.
- Observation: The paper is framed around distal pockets, but of 119 reference pockets 3 have at least half their residues inside the ATP core and 58 share residues with that core or lie under 5 Å from it. The advantage is in T1 (0.387 against 0.129 for P2Rank); in T2 and T3 it is 0.098 and 0.095 against 0.118 and 0.214 for P2Rank and 0.118 and 0.286 for the fragments-alone baseline. The Conclusion still states that the features add information about binding "away from the ATP pocket".
- Evidence or criterion: Population and scope alignment (`common_issues.md`): the quantity estimated is performance on Kincore-Allosteric sites, most of which adjoin the ATP pocket, and the gain is confined to those.
- Why it matters: The title and abstract promise the hard case while the data deliver the easy one, a mismatch visible from Table 12 alone.
- Requested action: Scope the title and abstract to the strata, report the T1/T2/T3 triple in the abstract, and quantify at the point where the label is defined what share of it lies in T0 and T1.

### Major comment M5
- Location: Section 2.2; Table 13; Section 4.7 line 424; abstract line 9; Conclusion line 432.
- Observation: The headline pocket number comes from the split that the manuscript itself reports as containing two domain-level leaks (ABL1/SRC 0.510, KIT/FGFR2 0.528). On the leakage-controlled domain-cluster split Top-3 falls to 0.264 ± 0.048 while the comparison model rises to 0.240 ± 0.027, so the two become indistinguishable. Only 0.326 reaches the abstract and Conclusion, and residue-level measures were never computed on the domain-cluster folds.
- Evidence or criterion: Benchmark fairness and leakage control; where two splits exist and one is stricter, reporting only the looser one in the abstract is selective reporting even when both appear in a table.
- Why it matters: The main residue-level claim rests entirely on the split the authors identify as leaking, and the stricter split erases the pocket-level ordering of the two trained models.
- Requested action: Quote both splits wherever the pocket headline appears, and compute the four residue-level measures on the domain-cluster folds for at least DeepCoF-MCNN and ESM2+MCNN; those runs exist for the pocket analysis, so this is a scoring pass. If the residue-level predictions of those folds were not kept, say so in Section 4.7.

### Major comment M6
- Location: Section 2.9 line 159 ("Mean-shift is the grouping of the results of this section"; "with its rules written in a dated file before the run"); Section 3.4 line 285.
- Observation: Mean-shift is presented as the grouping procedure, with emphasis on dated rules, and no sentence tells the reader that a choice among grouping procedures was made or on what basis. The project's editorial log (`manuscript/review_notes.md`, 2026-12-07) and `pocket_ranking/25_decision_one_grouping_2026-12-07.md` record that other grouping procedures were run, that the manuscript was rewritten to report one, that the sentence describing when the choice was made was removed, and that it would be untrue to write that this grouping was fixed before the data.
- Evidence or criterion: Analysis flexibility and prespecification transparency (`common_issues.md`, multiplicity and analysis flexibility). The retained σ/τ caveat covers the parameters of the chosen procedure, not the choice of procedure.
- Why it matters: The dating language leads a reader to take the pipeline as prespecified end to end, and the honest σ/τ sentence reinforces that by implying the parameters were the only unprespecified element. This is the one item I would expect an editor to treat as a reporting-integrity question rather than a presentational one.
- Requested action: Add one or two sentences to Section 2.9 stating that more than one grouping procedure was run, how many, and that the reported one was chosen after their results had been seen; reporting the alternatives' hit rates in a supplementary table would be stronger. Restrict the dating language to what was in fact fixed in advance.

### Major comment M7
- Location: Section 2.9 (60 seed residues, minimum of 4 residues, score = mean of 5 highest); Section 3.4 line 297 and Table 11; Section 2.7; Table S4.
- Observation: Top-k is compared across methods with very different candidate budgets: P2Rank 10.0 per kinase, mean-shift 5.02, and the probe-only baselines so few that Top-3, Top-5 and Top-10 coincide (0.233 and 0.279 throughout Table 11; 1.2 and 2.3 candidates in Table 17). P2Rank is also run on the Boltz-2 predicted apo structure — the same generator that supplies the model's features — and the AURKA check (Table S4) shows P2Rank improving from a Top-10 to a Top-3 hit on experimental coordinates while the model is at ceiling.
- Evidence or criterion: A rank-truncated metric is comparable only between comparable candidate budgets, and a structure-based comparator should not be handicapped by its input in the direction that favours the proposed method.
- Why it matters: The most favourable comparisons (Top-5, Top-10 against probe-only) are partly a candidate-count artefact, and the P2Rank comparison is confounded with structure quality.
- Requested action: Report candidate counts in Tables 11–13 as Table 17 already does, add a budget-matched comparison or a coverage-versus-candidates curve from the stored candidate lists, and state in Sections 3.3–3.4 that P2Rank received predicted coordinates and that the AURKA check suggests this understates it.

### Major comment M8
- Location: Section 2.11; Section 3.7 and Table 17; abstract line 9; Conclusion line 432.
- Observation: The six-kinase set is called an independent test and quoted in the abstract, yet it rests on 6 kinases and 9 pockets, 7 of them from a single ligand copy, one (CDC42BPB, 2 residues) unmatched by construction, on 560-residue windows centred so as to contain every positive residue of the Kincore table, and on the mean of the five fold models rather than out-of-fold scores.
- Evidence or criterion: Effective sample size and denominator tracing. One kinase is 0.167, so the whole reported range across methods (0.000–0.222) spans at most two kinases; centring the window with positive-residue positions makes the input construction label-dependent.
- Why it matters: An independent test in the abstract reads as external validation, while Section 3.7 itself concludes that it supports no ordering of methods.
- Requested action: Call it a feasibility check on unlinked long kinases in the abstract and Conclusion, quote the 6-kinase and 9-pocket denominators and the one-kinase granularity with its numbers, and add a sentence in Section 2.11 on the consequence of label-informed window placement. Removing it from the abstract would also be defensible.

### Major comment M9
- Location: Table 8 (G shuffled 0.1451 ± 0.0088 against 0.1455 ± 0.0083); Section 4.2 line 404; Table 3; Section 2.9.
- Observation: Group G is indistinguishable from noise at the residue level: shuffling it across proteins costs nothing, and adding it to ESM2+MCNN moves the macro AUPR over clusters by 0.0058, within the seed spread. It remains one of the three groups of the main model and part of the paper's framing.
- Evidence or criterion: A component whose ablation and whose information-destroying control both return the same score is not shown to contribute.
- Why it matters: The abstract and Conclusion credit frozen Boltz-2 features in general, while the controls locate the information in S and Q.
- Requested action: State in the abstract or Conclusion that the measurable information comes from groups S and Q, and that G is retained for the predicted coordinates it supplies to the pocket analysis; or report an S+Q variant, which costs three runs of five folds at the reported 1–10 s per fold.

### Major comment M10
- Location: Section 2.4 (group Q: three samples per fragment per condition, one Boltz-2 seed, three hand-chosen fragments, fragment-set sensitivity not measured); Table 8.
- Observation: The feature group carrying the largest measured part of the residue-level gain (0.0273 of 0.0581) is a Monte Carlo estimate from three Boltz-2 samples, so each frequency takes one of four values, computed once with a single co-folding seed. No bound exists on how much of the result a different co-folding seed or fragment triple would change.
- Evidence or criterion: Reproducibility review (`statistical_reproducibility.md`, seeds and nondeterminism); a conclusion resting on an input feature needs that feature's uncertainty bounded.
- Why it matters: A reader cannot tell whether the gain attributed to group Q is stable, and the probe-only baselines consist of nothing else.
- Requested action: Recompute group Q with one further Boltz-2 seed on a subset — the full probe campaign is reported as 46.7 GPU-hours, so a subset is affordable — and report the change in the macro AUPR over clusters and in Top-3. Failing that, state in Section 4.7 that the sampling noise of the most informative feature group is unbounded, and give the four-value quantisation in Section 2.4.

### Major comment M11
- Location: Abstract line 9; Conclusion lines 430, 436; Sections 2.7, 3.3, 4.4.
- Observation: The abstract and the final Conclusion paragraph say the features add information "beyond two published predictors", while Section 4.4 and the first Conclusion paragraph say, correctly, only that the label is not already covered by those tools. Neither comparator was trained on this label, each has one run, LBS-pLM is not out of fold for 30 of 44 proteins, and on the one metric where a comparator is competitive (AUROC 0.6403 against 0.6776 ± 0.0415) the abstract is silent.
- Evidence or criterion: Claim–evidence alignment, scope and selective reporting: an untrained off-task comparator supports a coverage statement, not a superiority statement.
- Why it matters: The paper's two formulations disagree and the stronger one is in the abstract.
- Requested action: Rewrite the abstract and the final Conclusion sentence to say that the two published predictors, applied as released without retraining for this label, rank its residues above random and below the proposed model, and that a like-for-like comparison needs them retrained on these folds; add the AUROC comparison or drop the AUROC from the comparison.

### Major comment M12
- Location: Data and code availability line 444; Section 2.10; `pocket_ranking/25_decision_one_grouping_2026-12-07.md`; `pocket_ranking/20_decision_only_single_label_2026-12-06.md`.
- Observation: The availability statement names a public repository and a first commit; its contents are **not verified** here. Two project decision files record that results and scores of discarded configurations and of alternative grouping procedures were deleted from the working tree, and that 134 stored score files of an earlier label were deleted from the compute server. Package versions are listed, but no environment or lock file and no checksum manifest.
- Evidence or criterion: Provenance and versioned inputs and outputs (`statistical_reproducibility.md`); code availability alone does not establish that the code produced the reported numbers.
- Why it matters: The paper's credibility rests on rules having been dated before runs, which is auditable only if the dated rule files, the discarded runs and the per-seed scores are in the release.
- Requested action: State which artefacts the release contains (dated rule files, fold definitions, per-model and per-seed out-of-fold scores, candidate lists per kinase, bootstrap seeds), add an environment or lock file and a checksum manifest, and say where material no longer in the working tree can be found, or which runs are unrecoverable.

## Minor comments

### Minor comment m1
- Location: Abstract line 9 ("0.0869 ± 0.0045 for ESM-2 with a small network alone"); Table 4 lines 179–180; `manuscript/review_notes.md`, final entry.
- Observation: Table 4 assigns 0.0869 ± 0.0045 to ESM2+MLP, which scores each residue alone, and 0.0874 ± 0.0043 to ESM2+MCNN, the declared comparator for the Boltz-2 comparisons; the editorial log records this number as having been added to the abstract as the ESM2+MCNN value. The phrase is therefore attached to the wrong model, and the declared comparator is absent from the abstract.
- Evidence or criterion: Consistency between abstract, Table 4 and the recorded editorial intent.
- Why it matters: The baseline for the paper's main gain is misidentified in its most quoted sentence.
- Requested action: Name the model and use its Table 4 value, for example "0.0874 ± 0.0043 for the same network without Boltz-2 features (ESM2+MCNN)".

### Minor comment m2
- Location: Conclusion line 430, first sentence.
- Observation: The sentence starts from 0.0869 ± 0.0045, the model without the neighbour-reading block, then says that adding the three Boltz-2 groups "to the network over neighbouring residues raises it to 0.1455", chaining two changes through one baseline; Sections 3.1 and 4.1 keep them apart and state the block alone is not shown to help.
- Evidence or criterion: 0.1455 − 0.0869 is not the effect of adding the Boltz-2 groups.
- Why it matters: The Conclusion credits the feature groups with a difference that includes an unresolved architecture change.
- Requested action: Use ESM2+MCNN (0.0874 ± 0.0043) as the baseline there and keep the sequence-only number in a separate clause.

### Minor comment m3
- Location: Tables 4, 8–13, 17; Section 3.1 (random level 0.0559); Section 3.4 line 297 (95% intervals).
- Observation: A search for numerals of the form `0.dddd` found two numbers used in the abstract and Conclusion that appear in no table: the random level 0.0559 and the upper end 0.314 of the P2Rank interval.
- Evidence or criterion: Quantities carrying a headline comparison belong in a table.
- Why it matters: A reader checking the abstract against the tables cannot find either number.
- Requested action: Add a random-level row to Table 4 and an interval column to Table 11.

### Minor comment m4
- Location: Table 1A (985 positive residues), Table 1B (984), explanation at line 37.
- Observation: The two parts of Table 1 differ by one positive residue, and the reason (residue 24 of P54646; entry 4CFE at 3.023 Å) is given only in running text.
- Evidence or criterion: Tables should be readable standalone; denominator tracing.
- Why it matters: The gap reads as an inconsistency before the paragraph is reached.
- Requested action: Put the reason in a footnote to Table 1.

### Minor comment m5
- Location: Section 2.2 (sequence clusters) and Sections 2.8–2.9 (ligand copies grouped into reference pockets).
- Observation: The same linkage term is used for two unrelated objects, proteins grouped by sequence similarity and observed ligand copies grouped by contact-residue overlap.
- Evidence or criterion: Terminological clarity in methods.
- Why it matters: A reader may conclude that candidate pockets are built by linkage rather than by mean-shift.
- Requested action: Rename the second use, for example "overlap grouping of ligand copies", and state once that candidate pockets come only from mean-shift while reference pockets come from overlap grouping.

### Minor comment m6
- Location: Abstract line 9 ("the scores differ much between seeds").
- Observation: The only statement about stability in the abstract carries no magnitude, although the quantities exist (Top-3 0.279–0.372; AUROC 0.6776 ± 0.0415).
- Evidence or criterion: Uncertainty should be reported with numbers.
- Why it matters: The claim cannot be weighed as written.
- Requested action: Give the seed range of the headline quantity.

### Minor comment m7
- Location: Section 3.1 line 186; Table 4; Section 4.2 line 404.
- Observation: ESM2+Probe+MCNN has the second highest macro AUPR over proteins (0.1488 ± 0.0102) and the lowest AUROC of the six models (0.5663 ± 0.0565), and the main model is below ESM2+Pairformer+MCNN in AUROC; the disagreement between pooled and per-protein measures is noted only in the Discussion.
- Evidence or criterion: With several non-independent metrics giving different orderings, the primary metric must be named where the results are read.
- Why it matters: A reader who prefers AUROC reaches a different ordering than the text reports.
- Requested action: Name the macro AUPR over clusters as primary in Section 3.1 and say there that the ordering depends on the measure.

### Minor comment m8
- Location: Figures 1–3 and captions.
- Observation: Each curve is the mean of three seeds at fixed grid points with no indication of seed spread, although the spread between settings and seeds is large.
- Evidence or criterion: Figures should display the variability the text relies on.
- Why it matters: The figures look more decisive than the tables.
- Requested action: Add a band or the individual seed curves, or state the spread at the grid points in the caption.

### Minor comment m9
- Location: Whole manuscript, Section 1 in particular.
- Observation: About 25,100 words with 17 main tables, 3 figures and 5 supplementary tables, and an Introduction that recites numeric results of [4,5] at length.
- Evidence or criterion: Typical research-article limits at the illustrative venues are well below this, although no current instruction was checked.
- Why it matters: Length alone can trigger a desk return or a demand to split the paper.
- Requested action: Compress the prior-results recitation in Sections 1.1–1.2, move Tables 5–7 to the supplement, and consider moving the AURKA case study to a companion section, since the pocket conclusion does not depend on it.

### Minor comment m10
- Location: References 1–35, lines 452–486.
- Observation: Existence, authorship, year and content of every reference are **not verified** here, and seven are dated 2026.
- Evidence or criterion: Citation accuracy was out of reach in this review (no network use).
- Why it matters: Several Introduction claims carry precise numbers attributed to [4,5,7,8,9,10,13].
- Requested action: Re-check each numeric attribution in Sections 1.1–1.2 against its source and confirm the publication status of the preprints ([8], [10]) at submission.

## Text-versus-table and cross-reference findings

- Cross-references are clean: Tables 1–17 each defined once and cited, Figures 1–3 defined and cited, Supplementary Tables S1–S5 each cited, every `Section x.y` reference resolving. No wrong cross-reference found.
- All 19 table blocks of `manuscript/checks/s1_tables_2026-12-04.md` appear verbatim in `manuscript.md` or `supplementary.md`.
- Attribution mismatch (m1): the abstract's "0.0869 ± 0.0045 for ESM-2 with a small network alone" is the Table 4 value of ESM2+MLP, while the editorial log records the number as ESM2+MCNN (0.0874 ± 0.0043).
- Baseline conflation (m2): Conclusion line 430 chains the sequence-only baseline with a statement about the neighbour-reading network.
- No table home (m3): 0.0559 and 0.314.
- Table 1A (985) against Table 1B (984), reconciled only in the body (m4).
- Values I spot-compared against Tables 11–17 and S1–S5 (Top-k by stratum, seed-level Top-3, coverage 16.7/10.0, σ grid 0.403/0.318/0.178, AURKA candidate Jaccard indices, the 4J8N hit strings, ADP occupancy 124/132) all matched the tables.

## Leftovers of removed items

I searched `manuscript.md` and `supplementary.md` for the items the author removed on purpose. Findings:

- Pocket grouping by density peaks or peeling: no occurrence anywhere.
- The labels C1 to C4 for the four residue-level comparisons: no occurrence (the only matches for "c1" are the probe condition with ADP and two SMILES strings, which are different objects).
- The "size control" model: no occurrence.
- The "micro AUPR without fold 0" measure: no occurrence; Section 2.6 and the Results consistently describe four measures.
- The "Difference from the default" column: no occurrence in any table.
- Linkage-based grouping: the only two occurrences are the sequence-cluster construction in Section 2.2 and the overlap grouping of observed ligand copies into reference pockets in Sections 2.8/2.9. Both are legitimate; see m5 on naming them differently.

One related item is not a leftover but an absence: Section 2.9 contains no sentence telling the reader that a choice among candidate-grouping procedures was made. That is M6.

## Statistics and reproducibility audit

| Item | Reported | Missing or limited |
|---|---|---|
| Unit of inference | Residue (pooled), protein and cluster (macro), kinase (pocket); stated in Section 2.6 | No interval at the unit of inference in any table; pockets nested within kinases not modelled |
| Uncertainty, own models | Mean ± SD over three training seeds | Three seeds give no interval (stated); no kinase/cluster bootstrap for trained models |
| Uncertainty, comparators | 1,000-resample cluster bootstrap intervals, in text only | Not in tables, not computed for trained models, so comparisons mix currencies (M3) |
| Hypothesis tests | None run, by design, stated repeatedly | No formal statement about any difference is therefore available |
| Multiplicity | 19 settings, 4 residue-level comparisons (3 declared), 4 non-independent metrics, 8-cell σ/τ grid, 4 strata, 2 splits, 3 seeds — all enumerated | No optimism adjustment for the best-of-19 retention (M1) or the best-cell σ/τ (M2) |
| Prespecification | Dated rule files for label, AURKA, reference pockets, matching and the long-kinase test; declared comparisons named | Architecture rule overridden on test scores (M1); choice of grouping procedure undisclosed (M6); 50% domain threshold replaced a prespecified 30% (disclosed) |
| Leakage control | Two-sided-coverage clustering, cluster-disjoint folds, domain-cluster split, fragment-ligand similarity check, LBS-pLM overlap subset | Headline from the leaking split; residue level never computed on the strict split (M5); P2Rank overlap not analysed (stated) |
| Held-out evaluation | Six unlinked long kinases, 9 pockets | 7 single-copy pockets, one unmatched by construction, label-informed windows, ensemble not out-of-fold scores (M8) |
| Negative controls | Feature shuffle per group and combined; label permutation; random level over 200 draws | Permutation run with one seed; shuffle confounds protein identity with positional correspondence (stated) |
| Seed and sampling variance | Three training seeds throughout | One Boltz-2 seed for all features; three co-folding samples per probe condition; no bound on feature noise (M10) |
| Missing features | Flag plus zeroed terms for 3 proteins lacking group G; feature-dropout 0.2 | Effect of the flagged proteins on the macro measures not quantified |
| Calibration | No threshold chosen; stated | No calibration or decision-utility analysis, defensible for a ranking task |
| Software and environment | Versions for torch, transformers, numpy, scikit-learn, Boltz-2, P2Rank, MMseqs2; GPU model; run times | No environment or lock file, no checksum manifest (M12) |
| Data and code availability | Public repository with first commit; public data sources; dated rule files claimed | Repository contents **not verified**; discarded runs deleted from the working tree (M12) |
| AI-use disclosure | Present and specific (text, table scripts, consistency checks; author responsible) | Nothing missing that I can see |
| Ethics | Public data only, no human or animal subjects | Nothing missing |

## Q1 readiness by venue

Illustrative only; no current author instruction was checked.

**Bioinformatics (OUP).** Reasonable fit as a method plus benchmark, but the paper is far longer than the formats allow and the tool is not presented as usable software. Likely objections: a partly negative pocket result against the journal's preference for a method that works; the best-of-19 retention and the undisclosed grouping choice. Most helpful single change: cut to the residue-level contribution with its controls, move the pocket and AURKA material to the supplement, and release a runnable scoring tool.

**Briefings in Bioinformatics.** The best fit of the five as written, since the journal publishes assessment work whose honest answer is partly negative. Likely objections: uncertainty reporting (M3), the headline resting on the leaking split (M5), the title/stratum mismatch (M4). Most helpful single change: a uniform kinase-level bootstrap in every table.

**PLOS Computational Biology.** Fit depends on a biological question being answered; here the biology is one kinase with an inconclusive pocket outcome, and the methodological idea is close to the work cited as [10]. Likely objections: thin biological insight, novelty against [10] not quantified, the decoy in Table 16 undercutting any mechanistic reading. Most helpful single change: state the novelty claim against [10] in measurable terms and reframe the AURKA section as a control study.

**Journal of Chemical Information and Modeling.** Good topical fit (allosteric site prediction, fragment probes, co-folding), and the fragment-provenance check would be valued. Likely objections: no experimental or energetic validation, an ADP blocker shown not to block, one hand-chosen fragment triple with unmeasured sensitivity, small-n pocket evaluation. Most helpful single change: a fragment-set and co-folding-seed sensitivity analysis for group Q (M10).

**Journal of Cheminformatics.** Plausible if positioned as an open, reproducible pipeline with released labels and scores; the dated-rule discipline is a selling point. Likely objections: incomplete reproducibility artefacts (no lock file, deleted runs) and the comparator handicap on predicted structures (M7). Most helpful single change: complete and document the release (labels, folds, per-seed scores, candidate lists, rule files, environment, checksums).

Across all five, the manuscript is not yet at Q1 submission readiness, chiefly because of M1, M2, M5, M6 and the abstract and Conclusion overreach in M4 and M11; most of that distance can be closed by rewriting and re-presentation rather than by new experiments.

## Ranked to-do list

**Fatal for Q1 if left as they are**

1. M6 — disclose that a choice among candidate-grouping procedures was made and when, and soften the dating language to cover only what was fixed in advance.
2. M1 — resolve the overridden architecture-selection rule, one way or the other, and label the headline residue-level number as the retained best of 19 settings.
3. M5 — stop quoting only the looser split in the abstract and Conclusion; report the domain-cluster result alongside it.
4. M2 — remove the superiority wording for the tuned pocket result.

**Fixable by narrowing or rewriting (no new computation)**

5. M4 — scope the title, abstract and Conclusion to the strata the data support.
6. M11 — align the abstract and final Conclusion sentence with the careful statement already at line 430.
7. M8 — reframe the six-kinase set as a feasibility check and quote its denominators.
8. M3 (presentation half) — add the existing intervals and the random level to the tables.
9. M7 (disclosure half) — report candidate counts in every pocket table and state the predicted-structure handicap of P2Rank.
10. M12 — complete and specify the availability statement, including what is not recoverable.
11. m1, m2, m3, m4, m5, m6, m7, m8, m9, m10 — the minor items above, of which m1 and m2 are factual attribution fixes and should be done first.

**Needs new analysis**

12. M3 (analysis half) — one uncertainty procedure (kinase/cluster bootstrap with seeds nested) applied to every method and every headline table.
13. M5 (analysis half) — the four residue-level measures on the domain-cluster folds.
14. M7 (analysis half) — a budget-matched pocket comparison, or a coverage-versus-candidates curve, from stored candidate lists.
15. M10 — group Q recomputed with a second Boltz-2 seed on a subset, and a second fragment triple if affordable.
16. M9 — an S+Q variant without group G, three seeds, five folds.
17. Larger and optional: retraining the two published comparators on this label and these folds (Section 4.7 already names this), and fixing σ, τ and the candidate rules on a disjoint kinase set before scoring, the only route to an independent pocket-level estimate.

## Review limits and specialist needs

- No experiment, fold, bootstrap or model was run; every number above was read from the manuscript, the supplement or `manuscript/checks/s1_tables_2026-12-04.md`. No reference, journal instruction or policy was checked.
- The result files under `pocket_ranking/results_*` were not opened, so the tables were not traced to score files; a reader with access should trace at least Tables 4, 8 and 11.
- Specialist input needed: (a) a statistician for the uncertainty design in M3 at these sample sizes; (b) a structural biologist for whether the Kincore Allosteric class, with 3 of 119 reference pockets half inside the ATP core, operationalises "distal" acceptably; (c) a reader familiar with reference [10] to judge the novelty claim.
- One reader question stays open and underlies none of the comments above: Boltz-2 was trained on Protein Data Bank structures of the same kind as the labels, so a reader will ask what part of the gain is memorisation. The manuscript states this and reports scores side by side without testing a difference, which is defensible; a reader may still ask for a cutoff-based split.

# Confidential comments to editor

None: no conflicts, competence limits are listed above, AI assistance is disclosed (the author is the requester).

---

AI-assisted working draft; the accountable human must verify every statement.
