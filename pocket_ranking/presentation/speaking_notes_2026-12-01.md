# Speaking notes: ranking distal ligand-binding pockets of protein kinases

Progress report, 1 December 2026. Deck: 15 slides, plus a live demo of the 3D page.

*Suggested total time: about 24 minutes. Read each block aloud as written, or use it as a guide. The shaded line under a block lists the numbers to have ready.*

## Part 1 · Report

### Slide 1 · Cover

*Suggested time: 0.5 min*

Thank you for the time today. I will report on our work on ranking distal ligand-binding pockets of protein kinases.

The talk has two parts. In the first part I give the problem, the abstract, the introduction and the framework of our model. In the second part I explain why we changed the direction after your recommendation: a new central question, and five concrete changes in how we evaluate the model. At the end I show the first figure for Aurora kinase A and a small interactive 3D page.

> The bars on the cover are decoration only: grey marks a known ATP pocket, teal marks a distal pocket.

### Slide 2 · Problem: where to look beyond the ATP pocket

*Suggested time: 1 min*

I will start with the problem in one line: we know where ATP-site ligands bind, but we do not know where to look beyond that site.

The ATP pockets of kinases look alike across the family. That makes ATP-site inhibitors hard to make selective, and they meet drug resistance. A pocket away from the ATP site could be targeted instead.

Tools exist. There are structure-based pocket finders such as P2Rank, and protein language models fine-tuned on ligand-binding residues. Both are reported to rank ATP-competitive sites well. The gap is on the right. For residues of distal, type IV ligands, a fine-tuned ESM-2 reaches an AUPR of only 0.077, against 0.629 to 0.749 for types I, I.5 and II.

The dark strip says what an experimental team needs. For a kinase whose ATP pocket is known, it wants a short ranked list of additional pockets worth testing, and it can test about three. The rest of the talk is about how to build and evaluate that list.

> AUPR 0.077 for type IV, against 0.629 to 0.749 for types I, I.5 and II.

### Slide 3 · Abstract

*Suggested time: 1.5 min*

This is the abstract of our current draft, shortened, with one sentence about the problem added at the start.

The task is at the residue level. We rank the residues of human kinases that touch a ligand far from the ATP pocket, which Kincore calls the class Allosteric. The data are 58 kinases with 35,188 residues, of which 1,295 are positive. Our main model, DeepCoF-MCNN, combines frozen ESM-2 embeddings, a multi-scale convolutional network and three groups of frozen Boltz-2 features.

On the table, the macro AUPR over clusters is 0.1176 for DeepCoF-MCNN. It is 0.0873 for ESM2+MCNN, 0.0785 for LBS-pLM, 0.0759 for P2Rank and 0.0434 for random scores. LBS-pLM and P2Rank were run once, the other models over three seeds.

In Aurora kinase A, the ten highest scores of the three seeds held 5, 4 and 2 of the 14 residues of its second pocket.

One caution that comes back later: an ESM2+MCNN of the same size, with no Boltz-2 input, reached the same AUROC. So part of the difference between the models is the number of parameters.

> 58 kinases, 35,188 residues, 1,295 positive. Macro AUPR: 0.1176, 0.0873, 0.0785, 0.0759, random 0.0434.

### Slide 4 · Introduction

*Suggested time: 1.5 min*

Three points and one case.

First, why distal pockets. ATP pockets look alike, so selective ATP-site inhibitors are hard to make. Pockets away from the ATP site are proposed as a way around poor selectivity and drug resistance.

Second, what is hard. A fine-tuned ESM-2 ranks the residues of ATP-competitive ligands well, with an AUROC of 0.968 for type I. For distal type IV ligands it drops to an AUROC of 0.676 and an AUPR of 0.077.

Third, our approach. We keep ESM-2 and Boltz-2 frozen and train only a small head. Frozen co-folding features have ranked pockets well on other proteins. For example, zPocket reports an AUPR of 0.745 against 0.477 for P2Rank.

Our case is Aurora kinase A, a cancer drug target. Besides its ATP pocket, its structures show a second pocket of 14 residues, residues 166 to 206. In our first grouping, which counts ligands of at least 15 heavy atoms, this pocket has 36 entries, and 30 of them come from studies of the AURKA and TPX2 interaction. The grouping we use for the pocket evaluation has no such size limit and finds 41 entries: 36 with ligands of at least 15 heavy atoms, and 5 with ligands of 11 to 14.

> Pocket 2 comes back many times: 14 residues, positions 166 to 206.

### Slide 5 · Framework: DeepCoF-MCNN

*Suggested time: 2 min*

This is the model as we built it. I read it from left to right.

The input is the sequence of one human kinase. Two frozen encoders read it once. ESM-2, with 650 million parameters, gives 1,280 numbers per residue. Boltz-2, run without any ligand, gives three groups of features per residue. Group S holds summaries of the Pairformer single and pair representations. Group G holds five numbers of geometry from the predicted apo structure. Group Q holds contact frequencies of three probe fragments, alone and with ADP added, four numbers per residue. Nothing in these two encoders is trained.

The trained part has 250,307 parameters. First, the ESM-2 embedding and the three groups are added per residue, with S through two gates and G and Q through one linear map each. Then a multi-scale convolution block with windows of 4, 8 and 16 residues reads the neighbours. Last, a small head with a sigmoid gives one score per residue.

The label is a residue within 4 Å of a Kincore Allosteric ligand: 1,295 positive residues out of 35,188, in 58 kinases. We evaluate with five folds split by sequence cluster and three seeds, always on out-of-fold scores. Aurora kinase A is then examined in more detail.

> ESM-2 650M, 1,280 numbers. Trained part 250,307 parameters. Windows 4, 8, 16. Five folds, three seeds.

## Part 2 · Why we change

### Slide 6 · The new central question

*Suggested time: 1 min*

Part 2 starts here. After your recommendation, the central question is this: given the location of the ATP pocket in a human kinase held out from model development, can our method identify additional distal pockets worth investigating for small-molecule binding, and place at least one structurally supported pocket among the top three candidates?

Three words carry it. Known: the ATP pocket is given, so the method does not have to find it. It is the starting point, and the candidate that matches it is removed from the list. Pocket: the unit of prediction and of evaluation is a 3D pocket, not a residue. Top 3: a lab can test about three candidates, so success is counted per kinase, as at least one supported pocket among the first three.

### Slide 7 · Evaluation: before and after

*Suggested time: 1 min*

This table is the map for the next five slides. The model itself, the one on the framework slide, does not change. What changes is how we ask the question and how we evaluate. There are five columns: input, unit, candidates, reference and metric.

The top row is what we did before, in grey. The bottom row is what we do now. Solid teal cells are changed steps. The one outlined cell, the input, is kept, because the model scores stay.

The line at the bottom shows the same change for Aurora kinase A. Before, we asked how many of the top ten residues fall in pocket 2. Now we ask where pocket 2 ranks among all predicted pockets, with the ATP pocket included. I will now go through the columns one by one.

### Slide 8 · Input: baselines next to the same scores

*Suggested time: 1.5 min*

Input. Before, the only thing we evaluated was our own model: frozen features into the MCNN head, which scores every residue. Now the model scores are unchanged, and two baselines sit next to them.

The first is P2Rank, run as it is, with its own pocket ranking. The second is a probe-only ranking. It takes the contact frequency of the Boltz-2 probe fragments directly as the score of a residue, with no network, once without a blocker and once with ADP placed in the ATP pocket. ESM2+Probe+MCNN and DeepCoF-MCNN are the two trained models. One pocket rule covers all four methods.

The reason is in the old comparison. A same-size sequence-only model has an AUROC of 0.7622 and DeepCoF-MCNN has 0.7631, so they are equal. Shuffling the probe group lowers the macro AUPR from 0.1176 to 0.0940, so the probe contacts are the clearest contributor. But the same-size sequence model reaches 0.0971, so model capacity and receptive field may explain part of the gap. The probe-only baseline has no network, so it shows what ESM-2 and the MCNN really add.

We do not declare a winner between the two MCNN models on this set. A new test set will show whether probe features alone are enough.

> AUROC 0.7622 against 0.7631. Macro AUPR 0.1176, shuffled probe 0.0940, same-size model 0.0971.

### Slide 9 · Unit: from a residue to a pocket

*Suggested time: 1.5 min*

Unit. Before, every residue had its own score and was judged on its own. That does not tell us which site the model ranks first.

Now the unit is a pocket. For the residue-score methods, we take the 60 highest-scoring residues of a kinase. Two of them are linked when their heavy atoms lie within 8 Å on the Boltz-2 apo structure of that kinase. Every connected group of at least four residues is a pocket, with at most ten residues. P2Rank keeps its own pockets.

Why pockets? A lab tests a site, not a residue. And the grouping must follow 3D distance, not sequence position: pocket 2 of AURKA has a gap of 16 residues along the chain, so a grouping by position would split it. The small drawing on the slide is a schematic, not data.

> 60 seed residues, 8 Å link, at least 4 and at most 10 residues per pocket.

### Slide 10 · Candidates: a ranked list without the ATP pocket

*Suggested time: 1.5 min*

Candidates. Before, every residue was a candidate. For Aurora kinase A we simply counted how many of the top ten scores fell in pocket 2: 5, 4 and 2 of 14 over three seeds.

Now the candidates are pockets, ranked by the mean of their five highest residue scores. The known ATP pocket is removed from the list, and we report the rank it had before removal.

The reason is practical. The lab already knows the ATP site, so the list should hold additional pockets. For Aurora kinase A the question becomes the rank of pocket 2 among all predicted pockets, ATP pocket included. The original rank of the ATP pocket also tells us whether a method finds the ATP site at all. In our first run the probe-only ranking finds it in 37 of 43 kinases, and the two MCNN models in 0 to 2 of 43.

> Pocket score: mean of the 5 best residues. ATP pocket found in 37 of 43 (probe-only), 0 to 2 of 43 (MCNN).

### Slide 11 · Reference: curated labels with three states

*Suggested time: 1.5 min*

Reference. Before, a residue was positive if it lay within 4 Å of a ligand that Kincore calls Allosteric, and negative otherwise. No ligand was excluded, so ions and crystallisation additives counted.

Now the label has three states: positive, negative and unknown. Only drug-like ligands define positives. A residue that was never resolved, or that is held only by a molecule that is not drug-like, is unknown. It is left out of every measure and never counted as negative. Ligand copies that share residues are grouped into reference pockets.

The reason is that the Kincore class is defined by geometry, not by function, and 14 of the 58 kinases had positives only from non-drug-like molecules. After the drug-like filter, 44 kinases remain, with 119 reference distal pockets. That filter gave 985 positive residues. When we also require a resolution of 3.0 angstroms or better, there are 984. This is curation step 1. Step 2, reading each publication to separate distal binding from proven allosteric regulation, is still to do.

> 14 of 58 kinases. After the filter: 44 kinases, 119 reference distal pockets, and 984 positives (985 before the resolution filter).

### Slide 12 · Metric: Top-3 pocket hit rate per kinase

*Suggested time: 1.5 min*

Metric. Before, we reported AUPR and AUROC over residues, averaged over proteins and clusters or pooled over all residues.

Now the primary metric is the Top-3 pocket hit rate per kinase. A kinase is a hit when one of its reference pockets matches one of the three highest-ranked candidate pockets. A match means a Jaccard index of at least 0.25 between the two residue sets, after unknown residues are removed. The hit rate is the share of kinases that are hits. Top-1, Top-5 and Top-10 are supporting, and so is coverage, the number of different reference pockets recovered at each cutoff.

This answers the question a lab asks: is a supported pocket among the first three to test? Each kinase counts once, and we always show the result split by the distance of the reference pocket to the ATP site, so that one pooled number never stands alone. The residue metrics stay as supporting results.

> Match: Jaccard at least 0.25. Cutoffs 1, 3, 5, 10. Three distance strata.

### Slide 13 · From residue scores to ranked pockets

*Suggested time: 1 min*

This schematic puts the five changes into one picture. It is a drawing, not data.

Step 1: every method gives a score to every residue. The grey bars are the known ATP pocket. Step 2: the highest-scoring residues that lie within 8 Å of each other on the Boltz-2 apo structure join into pockets, here A, B and C, next to the ATP pocket. Step 3: the pockets are ranked, the known ATP pocket is removed, and the top three are matched to the reference pockets. P2Rank keeps its own pockets and its own ranking.

### Slide 14 · What stays, what changes, what is next

*Suggested time: 1 min*

A short summary. What stays: DeepCoF-MCNN as the prespecified main model, the residue metrics as supporting results, the AURKA mutant and co-folding checks without extension, and the rule that every definition is written before any score is seen.

What changes: the question, the unit, the labels and the baselines.

What is next, as you asked: a main table with the Top-1, 3, 5 and 10 hit rate for all methods under one matching rule, an AURKA structure figure, a check that ADP really occupies the ATP site in the co-folding runs, curation step 2, and later a new test set. The AURKA figure is ready, so I show it next.

> The AURKA figure in the Next column is now done: it is the next slide.

## Part 3 · AURKA

### Slide 15 · AURKA: where the ranked pockets fall

*Suggested time: 1.5 min*

This is the Aurora kinase A figure. It shows the Boltz-2 apo structure as a trace, with the known ATP pocket in white, pocket 2 as the thick orange ring with 14 residues, and pocket 3, another reference pocket, as the thin pale orange ring. Both are in tier T1, next to the ATP site: pocket 2 shares no residue with the ATP core but comes within 3.6 angstroms of it, and 4 of the 11 residues of pocket 3 belong to the ATP core. Predicted pockets are blue, and a predicted pocket that is counted for a reference pocket is green. The numbers are ranks among all predicted pockets.

On the left, DeepCoF-MCNN with seed 2026. It returns one pocket, and the ATP pocket is not found as a pocket. The pocket shares 5 of the 14 residues of pocket 2, a Jaccard of 0.26, so on overlap alone it reaches pocket 2. But it matches pocket 3 better, with a Jaccard of 0.40, so under our one-to-one rule it is counted for pocket 3.

In the middle, ESM2+Probe+MCNN with seed 2026. Also one pocket, with 6 of the 14 residues, a Jaccard of 0.33, counted for pocket 2.

On the right, P2Rank returns nine pockets. None shares a residue with pocket 2, and its pocket at the ATP site has a Jaccard of 0.21 with the ATP residues, below the 0.25 rule. Its pocket 7 is green because it is counted for pocket 6, which is not drawn.

Across the three seeds, the overlap with pocket 2 reaches 0.25 in one seed of DeepCoF-MCNN and in all three seeds of ESM2+Probe+MCNN. Under our one-to-one rule, however, pocket 2 is counted in none of the three seeds of DeepCoF-MCNN and in two of the three seeds of ESM2+Probe+MCNN. In the other runs the candidate matches pocket 3 better. Two cautions. In five of these six runs the model returns only one candidate for this kinase, so rank 1 is the only rank. And this is one kinase, so it is not an estimate for kinases in general.

> Jaccard with pocket 2 over seeds 2026, 2027, 2028: DeepCoF-MCNN 0.26, 0.20, 0.09. ESM2+Probe+MCNN 0.33, 0.41, 0.26. P2Rank 0.00.

### Live demo · the interactive 3D page

*Suggested time: 2 min. File: c7_kinases_3d_2026-12-01.html*

Now I will show an interactive 3D page that we built from our own pipeline, in the spirit of the concept animation you shared. It is a single file that opens in a browser without a network connection. It covers all 43 kinases of our endpoint, so no case is hand-picked. I can choose a kinase and one of nine methods: DeepCoF-MCNN and ESM2+Probe+MCNN with three seeds each, the probe-only ranking without and with ADP, and P2Rank.

The structure is the Boltz-2 apo structure. The helices and strands are estimated from the C-alpha positions, for display only. The story has four steps. Step one shows the known ATP site. Step two colours every residue by the rank percentile of its score. Step three groups the top residues into ranked candidate pockets, and the candidate that matches the ATP site is taken out. Step four adds the answer key, the known distal pockets, and says whether a candidate is counted for them.

One button opens the results on all 43 kinases. P2Rank is a Top-3 hit in 9 of 43 kinases, and DeepCoF-MCNN in 3 or 4 of 43 over three seeds. For known distal pockets at least 10 angstroms from the ATP site, DeepCoF-MCNN is a Top-3 hit in 0 of 14 kinases and P2Rank in 3 of 14.

> Open the file before the talk and press Motion if nothing moves. Keys: 1 to 4 change the step, left and right change the kinase, G opens the results on all kinases, Esc leaves.

### Live demo · what the reference pockets are

*Suggested time: 2 min. Show step 4 on AURKA.*

On the page there are two kinds of known sites. The known ATP site is what we are given. It is the starting point of the question. The answer key holds the known distal pockets, which the slides call the reference distal pockets. We use them to judge the candidates of a method. They are not an input to the method.

Where do they come from? For each kinase we take the experimental structures in the PDB that Kincore annotates. In each one we find the residues within 4 angstroms of a bound ligand and map them to the UniProt numbering. Ligand copies whose residue sets overlap with a Jaccard index of at least 0.5 are grouped into one pocket, and the pocket is the union of their residues. A pocket becomes a reference distal pocket when at least one of its copies is a drug-like molecule that Kincore calls Allosteric. A pocket that is mostly the ATP site, with half or more of its residues in the ATP core, is left out of the evaluation.

Each reference pocket also has a distance tier. T1 means next to the ATP site: it shares some residues with the ATP core, but less than half, or it comes within 5 angstroms. T2 is 5 to 10 angstroms away, and T3 is at least 10 angstroms away. In total there are 114 reference pockets on 43 kinases: 58 in T1, 23 in T2 and 33 in T3. 23 of the 43 kinases have only one.

How is a candidate judged? We compare two sets of residues, after removing the residues with an unknown label. A candidate matches a reference pocket when the Jaccard index is at least 0.25. Each candidate counts for one reference pocket only, and each reference pocket is counted once. The best overlap is assigned first.

On the screen, for Aurora kinase A, each orange button under Answer key is one known distal pocket. There are six, pocket 2 to pocket 7; pocket 1 is the ATP site. The tick shows that the selected method recovers that pocket. The large orange rings mark the selected pocket, and the small rings mark the others. White balls are the known ATP site. Green balls are counted guesses. When a method has guesses that are not counted, they are blue, or dark blue below rank 10. A ball inside a large ring is a residue that is also in the selected pocket. The box at the bottom left explains only the marks that are on the screen at that moment. Pocket 2 is our case study. It has 14 residues, and ligands that pass our drug-like filter were seen there in 41 PDB entries. It shares no residue with the ATP core, but it comes within 3.6 angstroms of it, so it is in tier T1. Here distal means outside the ATP site, not far from it.

With DeepCoF-MCNN, seed 2026, there is one candidate of 10 residues. It shares 5 residues with pocket 2, a Jaccard of 0.26, and 6 residues with pocket 3, a Jaccard of 0.40. It can count only once, so it is counted for pocket 3. Pocket 3 is also in tier T1, and 4 of its 11 residues belong to the ATP core.

Two limits. First, Kincore defines the class Allosteric by position, not by a proven effect on function, so we call these pockets distal ligand-binding pockets. Second, the answer key holds only what has been seen in a structure. A candidate that matches no reference pocket is counted as a miss, but that does not prove that no ligand can bind there.

> If asked whether the model saw these pockets: the MCNN scores are out-of-fold, so the labels of the kinase on screen were not used to train the network that scores it. Our split still leaves two homologous pairs in different folds, ABL1 with SRC and KIT with FGFR2. P2Rank was not trained on our labels, and the probe-only ranking has no training. Why do the numbers start at 2: pocket 1 is the ATP site. Why 114 here and 119 on slide 11: of the 119 reference distal pockets, 3 are mostly the ATP site and 2 have a distance that could not be measured.
