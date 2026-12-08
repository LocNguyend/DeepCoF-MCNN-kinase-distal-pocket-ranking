# DRAFT — NOT FOR SUBMISSION

This scaffold is intentionally incomplete. Remove this banner only after every local
validator passes and accountable human authors approve the final document.

# DeepCoF-MCNN: frozen Boltz-2 and ESM-2 features for distal ligand-binding residues and candidate pocket ranking in human protein kinases

## Abstract

Methods that predict where ligands bind kinases work best at the ATP pocket and less well away from it, so with the ATP pocket set aside we asked whether frozen features of Boltz-2 and ESM-2 locate where drug-like ligands bind human kinases away from it, and whether they rank a distal pocket among the three best candidates of a kinase. [claim:C600] [evidence:E008,E009,E010,E082,E084]
DeepCoF-MCNN was trained on one residue label for 44 kinases (18,683 scored residues, 984 positive) in five sequence-cluster folds with three training seeds, and pockets were scored on 43 kinases with 114 reference pockets. [claim:C601] [evidence:E082,E084]
At the residue level its macro AUPR over clusters was 0.1455 ± 0.0083, the highest of 19 settings of its multi-scale block, against 0.0559 for random scores, 0.0874 ± 0.0043 for the same network without Boltz-2 features (ESM2+MCNN; difference 0.058, 95% interval 0.036 to 0.083), and 0.0708 for LBS-pLM and 0.0781 for P2Rank, both applied as released and not trained for this label. [claim:C602] [evidence:E083,E092]
Shuffling the Boltz-2 features across proteins returned it to 0.0866, the measurable information lay in the groups S and Q and not in G, and the scores differ much between seeds (AUROC 0.6776 ± 0.0415 against 0.6403 for LBS-pLM). [claim:C603] [evidence:E083]
For the pocket ranking the Top-3 hit rate was 0.326 ± 0.047 on the sequence-cluster split (seeds 0.279 to 0.372) and 0.264 ± 0.048 on the domain-cluster split, against 0.209 for P2Rank and 0.279 for Boltz-2 probe contact frequencies with ADP; 0.326 lies inside the 95% intervals of the two probe-only baselines and 0.013 above that of P2Rank (0.081 to 0.313). [claim:C604] [evidence:E084,E089,E091]
The advantage was concentrated in the pockets next to the ATP site (stratum T1, 0.387), about half of the reference pockets, and was not seen in the two farther strata (0.098 and 0.095) or in a held-out check on six longer kinases with nine reference pockets (0.167, one kinase of six, as for fragment contacts alone). [claim:C605] [evidence:E084,E087,E091]
The mean-shift settings were set on the kinases that are reported, so the hit rates are not independent estimates. [claim:C606] [evidence:E089,E091]
We conclude that frozen Boltz-2 features add residue-level information on this label beyond ESM-2 alone, and that two published predictors applied without retraining rank its residues above random and below the main model, but the pocket-level evidence does not yet support a reliable ranker of distal kinase pockets. [claim:C607] [evidence:E083,E084,E087]

## 1 Introduction

### 1.1 Kinase ligand classes and prediction of their contact residues

Kincore assigns each protein kinase chain in the Protein Data Bank a conformational state and an inhibitor type, which is Type 1, 1.5, 2, 3 or allosteric [1]. [claim:C011] [evidence:E007]
In this study the Kincore label Allosteric is used, and a residue is positive when a heavy atom lies within 4 Å of a heavy atom of such a ligand in at least one structure. [claim:C012] [evidence:E007,E022]
Kincore gives the label Type 3 to a ligand that lies in the back pocket without displacing ATP, with a distance of more than 6 Å from the hinge and at least three contacts in the back pocket, and the label Allosteric to any small molecule in the asymmetric unit whose minimum distances from the hinge and from the Glu(+4) residue of the C-helix are both more than 6.5 Å [1]. [claim:C029] [evidence:E007]
The names of the types are older than these two studies: type I inhibitors bind the active conformation of the kinase, type I.5 and type II inactive conformations, type III inhibitors bind next to the ATP pocket, and type IV inhibitors bind neither the ATP pocket nor the site of the peptide substrate, the last two being the allosteric types [2]. [claim:C401] [evidence:E046]
The reason given for looking outside the ATP pocket is that the ATP pockets of kinases are similar in sequence and in structure, which makes a selective inhibitor of that pocket hard to obtain, so allosteric pockets have been proposed as a way around poor selectivity and drug resistance [3]. [claim:C402] [evidence:E047]
Two studies rename these two labels: the Kincore label Type 3 becomes type III, a proximal allosteric type next to the ATP site, and the Kincore label Allosteric becomes type IV, a distal allosteric type [4,5]. [claim:C014] [evidence:E008,E009]
Both studies take 453 human kinases from Kincore and apply the protein language model ESM-2 (650 million parameters) fine-tuned on ligand-binding residues of the LIGYSIS data set; they report that it ranks residues of ATP-competitive ligands well and residues of allosteric ligands worse, and the first study reports the same contrast for the structure-based method P2Rank [4,5]. [claim:C013] [evidence:E008,E009]
LIGYSIS is a resource of protein–ligand binding sites of proteins of every family [6]. [claim:C403] [evidence:E049]
The two studies come from the same group, sharing five of the first six authors [4,5]. [claim:C036] [evidence:E008,E009]
Both studies relate the difference to local energy-landscape frustration, with orthosteric pockets in minimally frustrated regions and allosteric pockets in neutrally frustrated zones, and state that neutral frustration erodes the signals that language models use [4,5]. [claim:C015] [evidence:E008,E009]

### 1.2 Co-folding models and their frozen features

Co-folding models show a gap of the same direction: a study of AlphaFold3, Protenix, Boltz-2, Chai-1 and DynamicBind on stratified sets of orthosteric and allosteric complexes reports a consistent and substantial performance gap for the allosteric complexes across the architectures [7]. [claim:C016] [evidence:E010]
The authors of CAFE report that co-folding models still show memorisation in which chemically simpler fragments default to canonical orthosteric sites, and they introduce a protocol, illustrated with Boltz-2, that adds a competitive orthosteric blocker (ADP for the kinase family) to divert fragments to non-canonical sites [8]. [claim:C017] [evidence:E011]
An evaluation of four cofolding methods on 2,600 protein–ligand systems released after their training cutoff concludes that these methods largely memorise ligand poses from their training data [9]. [claim:C018] [evidence:E012]
Features of a co-folding model can be used without training it again. [claim:C019] [evidence:E013]
The zPocket study trains pocket-prediction heads on frozen features of co-folding models and reports, on its PocketWatch test set of unseen pockets, an overall per-target area under the precision–recall curve (AUPR) above those of the strongest baselines retrained on the same split and of P2Rank [10]. [claim:C020] [evidence:E013]
Boltz-2 is a co-folding model whose weights, inference code and training code are released under a permissive open licence [11], and ESM-2 is a family of protein language models, scaled up to 15 billion parameters, whose learned representations contain an atomic-resolution picture of protein structure [12]. [claim:C021] [evidence:E006,E014]
AF2BIND trains a logistic regression on the pair representation of AlphaFold2 to predict the residues of a target protein that contact a small-molecule ligand, with the target structure and 20 bait amino acids, which stand in for the ligand, as input [13,14]. [claim:C037] [evidence:E017,E065]
A pocket that is not open in a single structure is the subject of other methods: PocketMiner is a graph neural network that predicts from one structure where a pocket is likely to open in a molecular dynamics simulation [15]. [claim:C404] [evidence:E050]
That is a different question from the one asked here, because a positive residue of this study touched a molecule in a deposited structure, so its pocket was observed and is not predicted to open. [claim:C405] [evidence:E050,E022]
The models of references 4 and 5 were trained on LIGYSIS and tested on the Kincore kinases, whereas ours are trained and tested on the kinase residues of the Kincore class Allosteric, from 44 human proteins, on clusters that do not overlap. [claim:C033] [evidence:E008,E009,E005,E023]

### 1.3 Aurora kinase A

Aurora kinase A (AURKA) is a serine/threonine protein kinase that regulates centrosome maturation, entry into mitosis, formation of the bipolar spindle and cytokinesis [16,17]. [claim:C152] [evidence:E031,E032]
Aurora A also has functions outside mitosis: it takes part in the elongation of neurites during interphase and in the resorption of the cilium. [claim:C311] [evidence:E031]
Many substrates of AURKA are known, and some of them are regulators of mitosis, tumour suppressors or oncogenes. [claim:C312] [evidence:E032]
Amplification and overexpression of AURKA are common in many types of solid tumour [16], and AURKA inhibitors have been tested in preclinical studies and in clinical trials, alone and with chemotherapy or other targeted therapies [17]. [claim:C153] [evidence:E031,E032]
These alterations of AURKA in tumours are associated with aneuploidy, supernumerary centrosomes, defective mitotic spindles and resistance to apoptosis. [claim:C313] [evidence:E031]
Of the 33 tumour types of the TCGA database, most express AURKA more strongly in tumour tissue than in normal tissue, the exceptions reported being pancreatic adenocarcinoma, pheochromocytoma and paraganglioma, skin cutaneous melanoma and thymoma [17]. [claim:C360] [evidence:E032]
High expression of AURKA may be a prognostic marker in eleven tumour types of that database, among them liver hepatocellular carcinoma, lung adenocarcinoma, clear-cell renal cell carcinoma and uveal melanoma [17]. [claim:C361] [evidence:E032]
The proteins that interact with AURKA are enriched in classic oncogenic pathways, which is one of the reasons to consider AURKA a target of cancer therapy. [claim:C314] [evidence:E032]
Alisertib (MLN8237), a selective inhibitor of AURKA with a half-maximal inhibitory concentration of 1 nM, has finished a phase III clinical assessment, and it induces the proteasomal degradation of N-Myc in childhood neuroblastoma [17]. [claim:C362] [evidence:E032]
AURKA also has a function that does not need its kinase activity: the degradation of the MYCN protein is regulated in part by a kinase-independent function of AURKA, and a class of inhibitors that disrupts the native conformation of AURKA drives the degradation of MYCN across MYCN-driven cancers [18]. [claim:C154] [evidence:E033]
AURKA is also activated allosterically on the mitotic spindle by binding to the protein TPX2, and the small molecule AurkinA binds a hydrophobic pocket, the Y pocket, that normally holds a Tyr-Ser-Tyr motif of TPX2, blocks the AURKA–TPX2 interaction and inhibits the catalytic activity without affecting ATP binding to the active site [19]. [claim:C155] [evidence:E034]
The crystal structures of phosphorylated Aurora A with and without a 43-residue domain of TPX2 show that TPX2 causes no global change of conformation but pulls the activation segment of the kinase, which swings the phosphothreonine into a buried position and locks the active conformation [20]. [claim:C406] [evidence:E051]
AURKA is one of the 44 kinases of this study (UniProt O14965, 403 residues, 54 positive, 204 negative and 145 unknown residues, so that 258 residues are scored); its cluster holds no other protein and it lies in the test part of fold 2. [claim:C608] [evidence:E082,E035]
Grouping the ligand copies of the 200 usable structures of AURKA by the residues they touch gives an ATP pocket of 56 residues and a second pocket of 14 residues, 166 to 206, with 36 ligand copies of at least 15 heavy atoms (the grouping of the pocket analysis, which has no size limit, puts 41 copies in it). [claim:C157] [evidence:E035]
The 36 entries of the second pocket cite 6 primary publications in their headers, and the titles of 4 of these publications name the interaction between AURKA and TPX2 (30 of the 36 entries). [claim:C158] [evidence:E035]
All 14 residues of the second pocket are positive and scored, and so are the 56 residues of the ATP pocket. [claim:C609] [evidence:E082,E085]
The residues of the second pocket are therefore scored by a rule that was written before the scores were made and that fixes the values of k in advance. [claim:C160] [evidence:E035]

### 1.4 Aims and study design

Methods that predict where a ligand binds a protein kinase work best at the ATP pocket and less well away from it: predictors of ligand-binding residues rank the residues of ATP-competitive ligands well and those of allosteric ligands worse [4,5]. [claim:C610] [evidence:E008,E009]
Co-folding models show the same direction, with a performance gap for allosteric complexes [7], and chemically simpler fragments default to canonical orthosteric sites unless a competitive orthosteric blocker such as ADP is added [8]. [claim:C611] [evidence:E010,E011]
The ATP pocket is therefore the problem that a search for ligand-binding sites away from it has to solve: a score or a co-folded pose that finds the ATP pocket again is not evidence for a pocket away from it, and about half of the 119 reference pockets of this study share residues with the ATP pocket or lie less than 5 Å from it (Section 2.2). [claim:C612] [evidence:E082,E089]
For this reason the ATP pocket is set aside at three steps of the study: a residue that touches only a ligand of the ATP pocket or a Type 3 ligand is negative in the label, the candidate that best matches the ATP pocket is removed before pockets are ranked, and in the probe runs of Boltz-2 ADP is added to occupy the ATP pocket, which is then checked (Sections 2.2, 2.4 and 2.9). [claim:C613] [evidence:E082,E089]

We ask two questions about ligand-binding sites away from the ATP pocket on human protein kinases. [claim:C023] [evidence:E070,E071]
First, with the ATP pocket set aside, does a method place at least one pocket that has held a drug-like ligand of the Kincore class Allosteric among its three highest-ranked candidates for kinases of sequence clusters held out of the training of the models of this study, and how do DeepCoF-MCNN, the probe contact frequencies of Boltz-2 used without a neural network, and P2Rank compare? [claim:C206] [evidence:E071,E072]
Second, for AURKA, a kinase of the 44 that lies in the test part of fold 2 and whose structures hold ligands in a second pocket besides the ATP pocket, does DeepCoF-MCNN give high scores to the residues of the second pocket, and do ligands that Boltz-2 places on AURKA contact these residues? [claim:C208] [evidence:E005,E028,E035]
The main model, DeepCoF-MCNN, is a network over neighbouring residues that receives the ESM-2 embedding and three groups of frozen Boltz-2 features: S, summaries of the single and pair representations computed without a ligand, G, geometry of the predicted apo structure, and Q, contact frequencies of probe ligand fragments. [claim:C207] [evidence:E005,E070]
To answer them we use the crystal structures that Kincore lists with an Allosteric ligand on a human kinase and keep the ligands that are drug-like. [claim:C614] [evidence:E082,E070]
The single label has 984 positive and 17,699 negative residues of 44 kinases in 35 sequence clusters, and 6,990 further residues of these kinases are unknown and masked in training and in every measure. [claim:C615] [evidence:E082]
The clusters are assigned to five folds, every protein is scored once by a model trained on other clusters, and three training seeds are run. [claim:C616] [evidence:E082]
The three declared comparisons of residue-level scores (DeepCoF-MCNN, ESM2+Pairformer+MCNN and ESM2+Geometry+MCNN, each against ESM2+MCNN; Section 2.6) were written before the models of this study were trained on this label and were run unchanged, and the rules for reference pockets and for matching were written before the scores were read; the grouping of residues into candidate pockets is mean-shift (Section 2.9). [claim:C617] [evidence:E082,E071,E089,E091]
The rule for the second question concerns AURKA only and is declared in the Methods. [claim:C618] [evidence:E035]
Six kinases that are too long to be run as whole sequences and are not linked to any of the 44 form a separate held-out check of the pocket ranking (Section 2.11). [claim:C619] [evidence:E087,E088]
At the residue level we also place two published predictors of ligand-binding residues, the fine-tuned ESM-2 of the two studies above (LBS-pLM) and P2Rank, next to DeepCoF-MCNN as an exploratory comparison. [claim:C620] [evidence:E044]
Boltz-2 was trained on structures from the Protein Data Bank, and our labels come from the same kind of complex, so a change that its features cause cannot be separated from memorisation; we therefore report the scores of the models side by side and test no difference between them. [claim:C026] [evidence:E006,E005]

Figure 1 shows the ATP pocket and a second pocket of Aurora kinase A and how candidate pockets are ranked in this study.

![Figure 1](figures/figure1_concept.png)

**Figure 1. The ATP pocket, a second pocket and the ranking problem on Aurora kinase A.** Left, the structure of human Aurora kinase A (UniProt O14965) in complex with two ligands, entry 5DPV of the Protein Data Bank, as pictured by the RCSB. Middle, the C-alpha trace of chain A of the same entry, drawn from its coordinates in the same view, with the N-lobe on top. Blue spheres are the C-alpha atoms of the 56 residues of the ATP pocket and green spheres those of the 14 residues of one reference pocket away from it (pocket 2 of Table S1); the ligand of the ATP site and the ligand of this second pocket are drawn as balls and sticks with the colours of their elements. The second pocket lies far from the ATP pocket and was observed with a drug-like ligand of the Kincore class Allosteric; Kincore names the ligand classes by the position of the ligand and not by its function. The red circle enlarges that ligand, and the nearby residues of the pocket are shown around it. The three rings with the numbers 1, 2 and 3 show how candidate pockets are ranked in this work (rank 1, 2 and 3 are drawn with a solid, a dashed and a dotted ring, as in Figure 3); their places on the structure only illustrate the symbols and are not model output. A candidate is a hit when its residues share a Jaccard index of at least 0.25 with a reference pocket, and a kinase has a Top-3 hit when one of its three highest-ranked candidates is a hit (Section 2.9). The structure of the left panel is a picture of 454 × 454 pixels and is enlarged here; it carries no number of the study.

## 2 Materials and Methods

Figure 2 follows the study from the labelled set to the ranking of pockets, and Sections 2.1 to 2.9 describe each step.

![Figure 2](figures/figure2_framework.png)

**Figure 2. The labelled set, the frozen features and DeepCoF-MCNN, and the ranking of pockets.** The figure follows the steps from top to bottom. Data collection: the entries of kinase chains that Kincore lists with a Type 3 or Allosteric ligand (835 entries) were reduced to the 403 entries that hold a drug-like ligand of the class Allosteric of one of 44 human kinases, which fall into 35 sequence clusters (MMseqs2 identity of at least 0.30 and coverage of at least 0.8 on both sequences, single linkage). Each residue of the UniProt sequence of a kinase receives one label: positive when it lies within 4.0 Å of such a ligand in at least one usable structure (resolution 3.0 Å or better), negative when it is resolved in a usable structure and touches no such ligand, and unknown (hatched) otherwise; the 18,683 scored residues are the positive and the negative ones. The 44 proteins are divided into five folds without a cluster in two parts, and the bars give for each fold the number of proteins in the test, the validation and the training part (Table 2A). Feature extraction: ESM-2 (650 million parameters) and Boltz-2, both frozen, each read the sequence once. ESM-2 gives 1,280 numbers per residue. Boltz-2 is run without a ligand and gives group S (the single representation, 384 numbers, and a summary of the pair representation, 384 numbers, per residue), group G (5 numbers per residue read from the predicted apo structure, drawn as its C-alpha trace) and group Q (4 numbers per residue, contact frequencies of probe fragments); L is the number of residues of the kinase. Multi-window scanning: the four per-residue matrices are combined into h, 1,280 numbers per residue, by adding vectors of 1,280 numbers and not by joining them end to end (Equation 8, Section 2.5); in the block at the middle of the panel the arrows run from the right to the left: ESM-2 goes through a layer normalisation, G and Q each go through one linear map to 1,280 numbers, and S goes through a map to 1,280 numbers and a gate (the layers are given in Section 2.5); a protein without Boltz-2 features has the Boltz-2 terms set to zero. Three depthwise convolutions with windows of 4, 8 and 16 residues, each followed by a GELU, scan h, their outputs are averaged (m) and added to h (residual), which gives z (Equations 5 to 7), and the score head (Equations 2 and 3), drawn as a sigmoid curve, gives one score per residue. Ranking pockets: the 60 highest-scoring residues are grouped into candidate pockets by mean-shift (σ = 4 Å, τ = 0.3), a candidate of at least 4 residues keeps its 10 highest-scoring residues and is scored by the mean of its 5 highest residue scores, the candidate that best matches the ATP core (Jaccard index of at least 0.25) is removed, and the others are ranked. The cells of the matrices, the residue letters, the example label strip and the sketches of the three ranking steps are schematic and carry no data; the structure icon is the Boltz-2 apo model of Aurora kinase A.

### 2.1 Data sources and ligand selection

Kincore assigns each ligand in each kinase chain of the Protein Data Bank to a ligand type [1]; we used its tables of human and non-human kinase chains, kept the chains that carry a ligand labelled Allosteric, and kept the proteins whose UniProt accession is listed in the table of human kinases. [claim:C038] [evidence:E007,E021,E019]
A ligand that Kincore labels Type 3, which binds next to the ATP site, is not used, so a residue that touches only a Type 3 ligand is negative. [claim:C116] [evidence:E019,E022]
The 835 entries of the chains that carry a Type 3 or Allosteric ligand in the two tables were downloaded as mmCIF files from the file server of the Protein Data Bank [21], each file was checked for a valid compressed stream and recorded with its SHA-256, and 403 of these entries hold a drug-like ligand of the class Allosteric of one of the 44 proteins. [claim:C039] [evidence:E004,E019,E023]
For each chain the ligand and its type are read from the Ligand and Ligand type columns of the Kincore table, and the atoms of the ligand are the HETATM atoms with the listed component code and residue number in the same chain. [claim:C040] [evidence:E019]
Of the 862 ligand rows with a contact residue, 659 are drug-like, which here means a ligand of 10 to 50 heavy atoms that is neither an ion nor a crystallisation additive (judged by a fixed list of component codes and by the chemical name), and the proteins that have at least one drug-like positive residue, 44 in all, are the proteins of this study. [claim:C621] [evidence:E070,E082]
Kincore labels as Allosteric any small molecule outside the ATP site, so a positive residue means that a drug-like molecule sat there in at least one crystal structure, and a negative residue means that none was seen in a structure in which the residue is resolved. [claim:C622] [evidence:E019,E070]
The label is therefore positional and not functional, so throughout this work the label and the residues it marks are called distal ligand-binding, and the word allosteric is used only for the Kincore class name and for sites whose regulatory role a cited experiment has shown [1]. [claim:C623] [evidence:E019]
The rules of the label were written in a dated file before the label was built and before any model was trained on it. [claim:C624] [evidence:E070,E082]
The study uses the human proteins of at most 1,132 residues, because the run time of the Boltz-2 probe runs on a 16 GB GPU rose steeply with the length of the protein, and the longer proteins of the Kincore table (1,161 to 1,711 residues) are not part of the 44, and six of them form the held-out check of Section 2.11. [claim:C625] [evidence:E026,E023]
The cut was made after the lengths and the run times were seen and before any result of a model, and by length and not by label. [claim:C217] [evidence:E026,E023]

### 2.2 Dataset construction and sequence-cluster cross-validation, with a domain-cluster split as a test

A residue of the protein chain is in contact with a ligand when any heavy atom of the residue lies within 4.0 Å of any heavy atom of the ligand, taking the first model of the file, removing hydrogens, keeping for atoms with alternative locations the location of highest occupancy, and numbering residues as the file does. [claim:C626] [evidence:E019,E070]
Each contact residue is mapped to its position in the UniProt sequence of the protein by the alignment that the depositors give in the file, or by a local alignment of the Smith–Waterman kind with the BLOSUM62 substitution matrix and a linear gap penalty of 6 when the identity of the structure with UniProt at the mapped positions is below 0.9 [22,23]. [claim:C627] [evidence:E019,E070]
Every protein has a UniProt sequence, which is the sequence that is scored. [claim:C628] [evidence:E019]
A residue is positive when it lies within 4.0 Å of a drug-like ligand that Kincore labels Allosteric in at least one usable structure, and a structure is usable when its resolution is 3.0 Å or better. [claim:C629] [evidence:E070,E082]
Resolved residues are read from all entries of the accessions of these proteins, and 4,077 of 4,444 entries pass the resolution filter. [claim:C630] [evidence:E070]
A residue is negative when it is resolved in a usable structure and touches no drug-like ligand of the class Allosteric, so a residue that touches only a Type 3 ligand or a ligand of the ATP pocket is negative. [claim:C631] [evidence:E070,E082]
A residue is unknown in three cases: only a ligand of the class Allosteric that is not drug-like lies there, no usable structure resolves it, or, for a residue that would otherwise be negative, a drug-like molecule without a Kincore ligand label contacts it from a site that does not essentially lie in the ATP pocket. [claim:C632] [evidence:E070,E082]
Unknown residues are neither positive nor negative: they stay in the input chain, so that the ESM-2 embedding, the Boltz-2 features and the windows of the convolutions read the whole sequence, but they are left out of the loss, of the weight of the positive class, of the validation AUPR that stops the training and of every measure. [claim:C633] [evidence:E082]
On the 44 proteins (25,673 residues in 35 sequence clusters) 984 residues are positive, 17,699 negative and 6,990 unknown (221, 6,555 and 214 of the three kinds in the order given above), so that 18,683 residues are scored and 5.27% of them are positive. [claim:C634] [evidence:E082]
The 984 positive residues are one fewer than the 985 of the drug-like ligands in Table 1, because residue 24 of P54646 touches a drug-like ligand only in entry 4CFE, whose resolution of 3.023 Å does not pass the filter. [claim:C635] [evidence:E070]
Table 1 gives the entries, ligand rows, proteins and positive residues of the drug-like ligands (part A) and the residue states of the 44 proteins (part B). Of the 119 reference pockets that this label supplies (Section 2.9), 3 have at least half of their residues in the core of the ATP pocket and 58 share residues with it or lie less than 5 Å from it, so about half of the pockets of the label adjoin the ATP pocket. [claim:C636] [evidence:E082]

**Table 1. Composition of the labelled data: (A) the drug-like ligands; (B) the residue states of the single label; part A has one positive residue more than part B because residue 24 of P54646 touches a drug-like ligand only in entry 4CFE, whose resolution of 3.023 Å does not pass the filter**

| A. Ligands | Entries | Ligand rows | Proteins | Positive residues |
|---|---:|---:|---:|---:|
| Drug-like ligands of the class Allosteric | 403 | 659 | 44 | 985 |

| B. Quantity | Residues |
|---|---:|
| Proteins | 44 |
| Sequence clusters | 35 |
| Residues of these proteins | 25,673 |
| Positive | 984 |
| Negative | 17,699 |
| Unknown: only a ligand that is not drug-like | 221 |
| Unknown: not resolved in a usable structure | 6,555 |
| Unknown: drug-like molecule without a Kincore ligand label | 214 |
| Scored (positive and negative) | 18,683 |
| Positive share of the scored residues | 5.27% |

The 44 proteins are all human according to the organism recorded in UniProt [24], 4 of them are longer than 1,022 residues, and the sequence of each is its UniProt sequence. [claim:C637] [evidence:E082]
The 18,683 scored residues are the units that are scored. [claim:C638] [evidence:E082]
Two splits of the 44 proteins into five folds are used, and they answer different questions. [claim:C639] [evidence:E082]
The sequence-cluster split is the main one: it is built on full-length sequences, it was fixed first, and every result that is not marked as domain-cluster comes from it. [claim:C640] [evidence:E082]
The domain-cluster split is used only to test the main split: it tests whether the pocket results hold when proteins that share a catalytic domain are kept in the same fold. [claim:C641] [evidence:E072,E082]
The rule of the main split compares whole proteins, but two kinases can differ much in their tails and regulatory regions and still share a catalytic domain, so a model trained on one of them could meet, among its training proteins, a kinase whose domain resembles that of a test protein. [claim:C642] [evidence:E072]
The domain-cluster split was therefore built as a test of this one, and it is described after the sequence-cluster split, below Table 2. [claim:C643] [evidence:E072,E082]
The 117 sequences of the proteins that Kincore lists with a Type 3 or Allosteric ligand, human and non-human, were searched against each other with MMseqs2 [25] (easy-search, sensitivity 7.5, E-value 1e-3, at most 1,000 target sequences, program version 8cc5ce367b56), and two proteins were linked when a hit between them had a sequence identity of at least 0.30 and a coverage of at least 0.8 on both sequences. [claim:C644] [evidence:E003,E002]
Linked proteins were joined by single linkage, and the 44 proteins fall into 35 clusters, of which 32 hold one protein; the largest holds 8 proteins and 451 (45.8%) of the 984 positives. [claim:C645] [evidence:E082]
The clusters and their assignment to five folds were made once, on the 58 human kinases that the Boltz-2 runs cover, a set that holds the 44 proteins, and they are kept; a link through a protein that is not among the 44 does not join two clusters here. [claim:C646] [evidence:E082,E002]
The clusters were packed into folds without random numbers: clusters were taken in order of decreasing positives and proteins, and each went to the fold with the fewest positives so far, then the fewest proteins. [claim:C647] [evidence:E002,E082]
The cluster of 8 proteins stays whole and forms fold 0 alone, and the other four folds hold 4, 8, 12 and 10 clusters in their test parts (Table 2A). [claim:C648] [evidence:E082]
For each fold used as the test part, the clusters of the other four folds were packed into five bins that balance the number of proteins, the bin whose numbers of proteins and of positives deviate least from 20% of those of the four folds (the sum of the two relative deviations) is the validation part, and the rest is the training part, with the bin chosen again on the 44 proteins. [claim:C649] [evidence:E002,E082]
The validation part of a fold holds 6 to 8 proteins and 93 to 143 positives, and the test part of fold 1 holds 4 proteins and 31 positives, so the early stopping and the scores of that fold rest on a small number of proteins. [claim:C650] [evidence:E082]
In every fold no cluster lies in two parts. [claim:C651] [evidence:E082]

**Table 2. Composition of the five folds by clusters, proteins, scored residues and positive residues (positive rate is the positive residues divided by the scored residues): (A) sequence-cluster split; (B) domain-cluster split**

A. Sequence clusters

| Fold | Clusters | Proteins | Scored residues | Positive residues | Positive rate | Validation proteins | Training proteins |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 8 | 2,696 | 451 | 0.167 | 7 | 29 |
| 1 | 4 | 4 | 1,485 | 31 | 0.021 | 8 | 32 |
| 2 | 8 | 9 | 3,580 | 151 | 0.042 | 7 | 28 |
| 3 | 12 | 13 | 5,960 | 182 | 0.031 | 6 | 25 |
| 4 | 10 | 10 | 4,962 | 169 | 0.034 | 7 | 27 |
| All | 35 | 44 | 18,683 | 984 | 0.053 | | |

B. Domain clusters

| Fold | Clusters | Proteins | Scored residues | Positive residues | Positive rate | Validation proteins | Training proteins |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 5 | 1,744 | 180 | 0.103 | 8 | 31 |
| 1 | 7 | 8 | 2,880 | 232 | 0.081 | 7 | 29 |
| 2 | 9 | 10 | 4,997 | 99 | 0.020 | 7 | 27 |
| 3 | 7 | 9 | 3,984 | 227 | 0.057 | 7 | 28 |
| 4 | 11 | 12 | 5,078 | 246 | 0.048 | 6 | 26 |
| All | 35 | 44 | 18,683 | 984 | 0.053 | | |

The proteins, residues and positive residues of a row are those of its test part, and the validation and training proteins are those used when that fold is the test part. [claim:C652] [evidence:E082]
The domain-cluster split uses the kinase catalytic domain of each protein (UniProt annotation) instead of the full sequence; two proteins are compared by local alignment (Smith–Waterman, BLOSUM62, linear gap penalty of 6), and a pair counts when at least 150 columns are aligned. [claim:C653] [evidence:E072]
A threshold of 30% identity had been written down first, but on catalytic domains it joins the 44 proteins into 2 clusters, from which five folds cannot be formed, so 50% is used. [claim:C654] [evidence:E072]
At 50% identity the 44 proteins fall into 35 clusters, which were packed into five folds by the same rule (Table 2B), and two pairs of proteins that the sequence-cluster split puts in different folds share a catalytic domain at this threshold: ABL1 with SRC (identity 0.510) and KIT with FGFR2 (0.528), which is the leak that the domain-cluster split removes. [claim:C655] [evidence:E072,E082]
DeepCoF-MCNN and ESM2+Probe+MCNN were also trained on the domain-cluster folds, with three seeds each, the same label, settings and seeds, and ESM2+MCNN was trained on these folds in the same way, so that the residue scores of the domain-cluster split can be compared with a model that has no Boltz-2 input; the pocket results and the four residue measures of these runs are given in Section 3.4, and the other tables come from the sequence-cluster split. [claim:C656] [evidence:E082,E072,E092]

### 2.3 Protein language model embeddings and the sequence-only baseline

The protein language model ESM-2 with 650 million parameters (esm2_t33_650M_UR50D) [12] read each sequence once, and its output after the last layer and the final layer normalisation, 1,280 numbers per residue, was stored in 16-bit floating point; the model sees the sequence only, with no label, structure or ligand. [claim:C059] [evidence:E014,E016]
A sequence longer than 1,022 residues was read in windows of 1,022 residues with a stride of 511 residues, and the embedding of a residue is the mean over the windows that cover it. [claim:C060] [evidence:E019]
The sequence-only model, called ESM2+MLP, is a multilayer perceptron that scores each residue alone, so the score of a residue depends neither on the other residues nor on the proteins in the same batch. [claim:C061] [evidence:E019]
Its steps are a linear layer from 1,280 to 64 numbers (81,984 parameters), a layer normalisation of the 64 numbers (128 parameters), a linear layer from 64 to 64 numbers (4,160 parameters) followed by a GELU activation, and a linear layer from 64 to one number (65 parameters), 86,337 parameters in all (Equations 1 to 3). [claim:C062] [evidence:E019,E016]

<p align="center"><i>e</i><sub><i>i</i></sub> = LayerNorm(<i>W</i><sub>0</sub> <i>x</i><sub><i>i</i></sub> + <i>b</i><sub>0</sub>) &emsp;&emsp; (1)</p>

<p align="center"><i>ℓ</i><sub><i>i</i></sub> = <i>w</i><sub>2</sub><sup>T</sup> GELU(<i>W</i><sub>1</sub> <i>h</i><sub><i>i</i></sub> + <i>b</i><sub>1</sub>) + <i>b</i><sub>2</sub> &emsp;&emsp; (2)</p>

<p align="center"><i>p</i><sub><i>i</i></sub> = 1 / (1 + exp(−<i>ℓ</i><sub><i>i</i></sub>)) &emsp;&emsp; (3)</p>

In Equations 1 to 3, <i>x</i><sub><i>i</i></sub> is the embedding of residue <i>i</i> (1,280 numbers), <i>W</i><sub>0</sub> (64 × 1,280), <i>W</i><sub>1</sub> (64 × 64), <i>w</i><sub>2</sub> (64 numbers) and the biases <i>b</i><sub>0</sub>, <i>b</i><sub>1</sub> and <i>b</i><sub>2</sub> are learned, the layer normalisation has a learned scale and shift, <i>h</i><sub><i>i</i></sub> equals <i>e</i><sub><i>i</i></sub> for ESM2+MLP, and <i>p</i><sub><i>i</i></sub> is the score of residue <i>i</i>. [claim:C063] [evidence:E019]
The last layer followed by the sigmoid is a logistic regression trained together with the other layers. [claim:C214] [evidence:E019]
The loss is the binary cross-entropy of Equation 4, averaged over the <i>n</i> scored residues of a batch of eight proteins, which are padded to the length of the longest protein of the batch, the padded positions and the unknown residues not being scored. [claim:C064] [evidence:E019]

<p align="center"><i>L</i> = −(1 / <i>n</i>) Σ<sub><i>i</i></sub> [ <i>w</i><sub>+</sub> <i>y</i><sub><i>i</i></sub> ln <i>p</i><sub><i>i</i></sub> + (1 − <i>y</i><sub><i>i</i></sub>) ln(1 − <i>p</i><sub><i>i</i></sub>) ] &emsp;&emsp; (4)</p>

In Equation 4, <i>y</i><sub><i>i</i></sub> is 1 for a positive residue and 0 otherwise, and <i>w</i><sub>+</sub> is the number of negative residues divided by the number of positive residues among the scored residues of the training part of the fold. [claim:C065] [evidence:E019]
The weights were trained with AdamW [26] (learning rate 1e-3, weight decay 1e-2) for at most 100 epochs, the order of the training proteins was shuffled in every epoch, and training stopped when the AUPR on the scored residues of the validation proteins had not improved for 10 epochs. [claim:C066] [evidence:E019]
The weights of the epoch with the best validation AUPR scored the test proteins of the fold, so every protein is scored once, by a model that saw neither its cluster in training nor its cluster in validation. [claim:C067] [evidence:E019]
A training seed was set at the start of each fold, and every model was trained with three seeds (2026, 2027 and 2028), so the spread between training runs is measured by the standard deviation of a score over the three seeds. [claim:C068] [evidence:E019,E016,E029]
As a control of the pipeline, the main model was also trained once (seed 2026) with the labels of the training and validation proteins permuted among the scored residues of each protein, and scored against the true labels of the test proteins, which no training step reads. [claim:C657] [evidence:E083,E086]

### 2.4 Frozen Boltz-2 features

Boltz-2 [11] is an open co-folding model: from the sequence of a protein, and optionally of ligands, it predicts the three-dimensional structure of the complex and, for a ligand, a binding affinity. [claim:C106] [evidence:E006]
Inside it, a trunk called the Pairformer reads the sequence and updates a single representation <i>s</i>, one vector for each residue, and a pair representation <i>z</i>, one vector for each pair of residues, over several passes, and structure samples are drawn from them; we read <i>s</i> and <i>z</i> at the end of the Pairformer. [claim:C107] [evidence:E005,E020]
We use Boltz-2 only as a frozen feature extractor: none of its weights is trained, its affinity output is not used, and no ligand of the labelled structures is given to it. [claim:C108] [evidence:E005]
ESM-2 and Boltz-2 are not joined inside either model: each reads the sequence once, and the two sets of numbers meet only for each residue, in the network that is trained, which receives the ESM-2 embedding and the Boltz-2 numbers of the same residue. [claim:C109] [evidence:E005]
The work has three stages: the features of every protein are computed once and stored, one file per protein; the network is trained on the stored features of the training proteins of a fold; and the trained network scores the test proteins of that fold. [claim:C110] [evidence:E005,E019]
The pair representation of a protein holds <i>N</i> × <i>N</i> × 128 numbers, so it is summarised as soon as it is computed and the large file is deleted, and the structure files of the probe fragments are deleted after their contact frequencies are taken; the pair representations of the 58 proteins would need about 5.8 GiB in 16-bit floating point. [claim:C111] [evidence:E005,E023]
The features of a protein are stored in one file for each group, named by its UniProt accession, and a feature that is missing is recorded as a flag and not filled. [claim:C112] [evidence:E005,E037]
A protein that does not fit in the 16 GB of GPU memory receives the flag of missing Boltz-2 features; in a pilot, a protein of 972 residues used 16,018 of 16,380 MiB with ten samples, and one of 1,911 residues had not finished its apo run after 37 minutes. [claim:C113] [evidence:E020]
Boltz-2 is run without a ligand on each full UniProt sequence, and three groups of per-residue features are taken from it. [claim:C072] [evidence:E005,E006]
Group S holds the single representation <i>s</i> of Boltz-2 (384 numbers per residue) and a summary of its pair representation <i>z</i> (128 numbers per pair of residues): for residue <i>i</i> the mean of <i>z</i> over row <i>i</i>, the mean over column <i>i</i> and the diagonal entry, 384 numbers in all. [claim:C073] [evidence:E005,E020]
Both sizes were read from a run on one kinase of 298 residues, in which the number of tokens equals the number of residues. [claim:C074] [evidence:E020]
Groups S and G come from the same run without a ligand: S reads the numbers inside Boltz-2 and G reads the structure that it predicts. [claim:C114] [evidence:E005]
Group G holds five numbers for each residue, taken from the apo structure that Boltz-2 predicts: the confidence that Boltz-2 gives to the residue, the number of residues whose C-beta lies within 10 Å of its own C-beta (C-alpha for glycine) divided by 40, its relative solvent accessibility (Shrake–Rupley, probe radius 1.4 Å [27]), the distance of its C-beta to the centre of the anchors of the ATP pocket divided by 50, and its position in the chain divided by the length of the chain. [claim:C075] [evidence:E037,E005]
The anchors are the glycine-rich loop, the lysine of the VAIK motif and the aspartate of the DFG motif, three elements of the conserved subdomains of the kinase catalytic domain [28], found from the sequence and not from any ligand. [claim:C215] [evidence:E037,E005]
Group Q holds contact frequencies of probe ligand fragments: Boltz-2 builds the kinase together with one fragment in two conditions, with the fragment alone and with ADP added as a second ligand, which Boltz-2 places without any constraint, and for each condition three structure samples are drawn. [claim:C076] [evidence:E005]
For each residue, condition and fragment the frequency is the share of the three samples in which a heavy atom of the residue lies within 4.0 Å of a heavy atom of the fragment, and the frequencies are summarised over three fragments by their mean and their maximum, which gives four numbers per residue, two conditions times two summaries. The frequency of one fragment in one condition can take only the values 0, 1/3, 2/3 and 1, the three samples come from one Boltz-2 seed, and no second seed and no second set of fragments was run, so the sampling noise of group Q is not measured here (Section 4.7). [claim:C077] [evidence:E005]
The fragments are the same for every protein and are not cut from any ligand of the labelled structures, the samples are not selected by the confidence of Boltz-2, and no pocket or contact constraint built from labelled residues is used. [claim:C078] [evidence:E005]
Adding ADP as a blocker of the ATP pocket, to divert a fragment to other sites, follows CAFE [8], and no constraint forces the ADP into the ATP pocket. [claim:C079] [evidence:E011]
Afterwards, with a rule written before the numbers were read, it was checked whether the ADP sat in the ATP pocket: the footprint of the ADP in a probe run is the set of residues that touch it in at least two of the three samples, in a co-folding sample it is the residues within 4.0 Å of it, and the ADP counts as occupying the pocket when at least half of its footprint lies in the core of the ATP pocket of the pocket analysis. [claim:C555] [evidence:E077]
A protein for which Boltz-2 gives no features receives a flag that sets the Boltz-2 terms of the network to zero. [claim:C080] [evidence:E005]
The three probe fragments are indole (c1ccc2[nH]ccc2c1, 9 heavy atoms), 3-hydroxypyridine (Oc1cccnc1, 7 heavy atoms) and 4-methylpiperidine (CC1CCNCC1, 7 heavy atoms), fixed before any protein was run. [claim:C140] [evidence:E005,E030]
They differ in the contacts they can make: indole is aromatic and hydrophobic with one hydrogen-bond donor, 3-hydroxypyridine is small and polar with a hydrogen-bond donor and an acceptor, and 4-methylpiperidine is a saturated amine that carries a positive charge. [claim:C141] [evidence:E005,E030]
They were chosen from general chemical knowledge, not from a fragment library by a diversity rule, not from a ligand of any labelled structure and not from the result of any protein. [claim:C142] [evidence:E005,E030]
The second fragment was benzamide at first and was replaced by 3-hydroxypyridine, because the check below showed that benzamide is itself a ligand of a labelled structure (code UNU, PRKACA, entry 6SNX, Tanimoto similarity 1.000). [claim:C143] [evidence:E030]
The check compared each fragment with the 626 distinct ligand codes of the Type 3 and Allosteric ligands of the 117 proteins that Kincore lists, which include the ligands of the present label, that have a structure, with Morgan fingerprints of radius 2 and 2,048 bits [29]: the largest Tanimoto similarity was 0.462 for indole, 0.364 for 3-hydroxypyridine and 0.240 for 4-methylpiperidine, and the fragment is contained as a substructure in 45, 1 and 17 of the 626 ligands. [claim:C144] [evidence:E030]
43 of the 669 ligand codes have no structure in the folder used and were not checked, no threshold of similarity was set, no other set of fragments was tried, and the effect of the choice of fragments on group Q was not measured. [claim:C145] [evidence:E030]
Boltz-2 version 2.2.1 was run in its own environment (Python 3.11.7, torch 2.5.1 with CUDA 12.1, numpy 1.26.4) on one GPU with 16 GB, with the weights read from a local copy and the optimised kernels switched off. [claim:C187] [evidence:E037,E020]
Every input holds the full UniProt sequence of one protein as a single chain with an empty multiple sequence alignment, so that Boltz-2 reads the sequence only, and the numbers of recycling and of sampling steps are the defaults of the program, 3 and 200, and were not set. [claim:C188] [evidence:E041,E037]
For groups S and G one structure sample was drawn with seed 2026 and the representations of the Pairformer were written, and for group Q three samples were drawn with seed 2026 for each of the three fragments in each of the two conditions. [claim:C189] [evidence:E037]
The apo runs gave group S for all 58 proteins and took 3.7 hours in total, from 92 s for 298 residues to 817 s for 1,132 residues. [claim:C202] [evidence:E041]
Group G has no value for three proteins (P49759, Q13873 and Q8NB16), because no anchor of the ATP pocket was found in their sequences; the three carry the missing-feature flag. [claim:C203] [evidence:E041]
The probe runs gave group Q for all 58 proteins (348 inputs) and took 46.7 hours in total; the calls for the two longest proteins took 5.8 and 6.0 hours, the second at the limit of six hours, and its input with the fragment 4-methylpiperidine and ADP was repeated. [claim:C204] [evidence:E041]

### 2.5 Network architectures, combination of ESM-2 and Boltz-2 features, and model variants

In the second network, ESM2+MCNN, a residue also uses its neighbours along the chain, and there is no projection to 64 numbers. [claim:C123] [evidence:E028]
The 1,280 numbers of the embedding go through a layer normalisation and a multi-scale convolutional block (MCNN), and the layers of Equation 2 then map the 1,280 numbers of each residue to a score. [claim:C212] [evidence:E028]
The block applies three depthwise one-dimensional convolutions to the 1,280-number vectors of the residues, with windows of 4, 8 and 16 consecutive residues, one filter per channel and a GELU activation (Equation 5); their three outputs are averaged (Equation 6) and added to the input of the block (Equation 7). [claim:C124] [evidence:E028,E027]

<p align="center"><i>u</i><sub><i>i</i></sub><sup>(<i>k</i>)</sup> = GELU( Σ<sub><i>j</i> = −⌊(<i>k</i>−1)/2⌋</sub><sup>⌊<i>k</i>/2⌋</sup> <i>K</i><sub><i>j</i></sub><sup>(<i>k</i>)</sup> ⊙ <i>h</i><sub><i>i</i>+<i>j</i></sub> + <i>c</i><sup>(<i>k</i>)</sup> ), &emsp; <i>k</i> ∈ {4, 8, 16} &emsp;&emsp; (5)</p>

<p align="center"><i>m</i><sub><i>i</i></sub> = ( <i>u</i><sub><i>i</i></sub><sup>(4)</sup> + <i>u</i><sub><i>i</i></sub><sup>(8)</sup> + <i>u</i><sub><i>i</i></sub><sup>(16)</sup> ) / 3 &emsp;&emsp; (6)</p>

<p align="center"><i>z</i><sub><i>i</i></sub> = <i>h</i><sub><i>i</i></sub> + <i>m</i><sub><i>i</i></sub> &emsp;&emsp; (7)</p>

In Equations 5 to 7, <i>h</i><sub><i>i</i></sub> is the vector of 1,280 numbers of residue <i>i</i> before the block, which is <i>a</i><sub><i>i</i></sub> = LayerNorm(<i>x</i><sub><i>i</i></sub>) for ESM2+MCNN (the embedding after a layer normalisation with a learned scale and shift, without the projection of Equation 1) and the vector of Equation 8 for the models with Boltz-2 groups. [claim:C125] [evidence:E028]
The positions before the first and after the last residue of a protein hold zeros, <i>K</i><sub><i>j</i></sub><sup>(<i>k</i>)</sup> (1,280 numbers, one per channel) and <i>c</i><sup>(<i>k</i>)</sup> (1,280 numbers) are the filter taps and the bias of the convolution of window <i>k</i>, ⊙ is the product channel by channel, and <i>z</i><sub><i>i</i></sub>, also of 1,280 numbers, takes the place of <i>h</i><sub><i>i</i></sub> in Equation 2, whose matrix <i>W</i><sub>1</sub> is then 64 × 1,280 for the models with MCNN. [claim:C216] [evidence:E028]
A convolution never reads the positions of another protein, because the padding holds zeros, so the score of a residue does not depend on the other proteins of the batch; it depends on the residues of its own protein from 7 positions before it to 8 positions after it. [claim:C126] [evidence:E028]
Dropout with probability 0.3 is applied in every model, after the GELU of Equation 2 and after the GELU of each convolution of Equation 5, while the network is trained and not when it scores, and it adds no parameter. [claim:C127] [evidence:E028]
ESM2+MCNN has 124,289 parameters, of which 2,560 belong to the layer normalisation of the embedding, 39,680 to the block (depthwise convolutions of 6,400, 11,520 and 21,760 parameters) and 82,049 to Equation 2 (a linear layer from 1,280 to 64 numbers of 81,984 parameters and a linear layer from 64 to one number of 65), about 1.4 times the 86,337 parameters of ESM2+MLP. [claim:C128] [evidence:E027,E028]
The block and its windows were set before the single label was built; on the 984 positives of this label, 92.0% have another positive within 4 residues on either side, against 55.1% expected when each positive keeps its place and the other positives of its protein are placed at random among its scored residues (mean of 200 draws, seed 2026), and 97.9% within 16 residues, against 83.4%, and 60.5% of the 552 runs of consecutive positives hold one residue. [claim:C658] [evidence:E082]
This count does not show that reading the neighbours improves the score; it is the reason for trying the block. [claim:C130] [evidence:E027]
The multi-scale block of the main model is tested in 19 settings that change the set of windows and the width of the block, one at a time, and their design and results are given in Section 3.1. [claim:C659] [evidence:E083,E038]
ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN and ESM2+Probe+MCNN add one Boltz-2 group to ESM2+MCNN, and DeepCoF-MCNN adds all three; ESM2+MCNN is the same network without any Boltz-2 term, so these four models differ from it only in the groups that are switched on. [claim:C081] [evidence:E005,E028]
The groups enter through Equation 8, whose terms of a switched-off group are zero, and the vector <i>h</i><sub><i>i</i></sub> then goes through Equations 5 to 7, 2 and 3. [claim:C082] [evidence:E005]
Each model gives every scored residue of a protein one score <i>p</i><sub><i>i</i></sub> between 0 and 1 (Equation 3), a higher score marking a residue that the model takes to be more likely positive; Section 2.6 describes how these scores are measured, and Section 2.9 how the highest of them are grouped into candidate pockets. [claim:C911] [evidence:E005]

<p align="center"><i>h</i><sub><i>i</i></sub> = <i>a</i><sub><i>i</i></sub> + <i>g</i><sub>1,<i>i</i></sub> <i>U</i><sub>1</sub> <i>s̃</i><sub><i>i</i></sub> + <i>g</i><sub>2,<i>i</i></sub> <i>U</i><sub>2</sub> <i>z̃</i><sub><i>i</i></sub> + <i>W</i><sub>G</sub> <i>γ</i><sub><i>i</i></sub> + <i>W</i><sub>Q</sub> <i>q</i><sub><i>i</i></sub> &emsp;&emsp; (8)</p>

In Equation 8, <i>a</i><sub><i>i</i></sub> = LayerNorm(<i>x</i><sub><i>i</i></sub>) has 1,280 numbers, <i>s̃</i><sub><i>i</i></sub> = LayerNorm(<i>V</i><sub>1</sub> <i>s</i><sub><i>i</i></sub>) and <i>z̃</i><sub><i>i</i></sub> = LayerNorm(<i>V</i><sub>2</sub> <i>ζ</i><sub><i>i</i></sub>) are 32 numbers each, where <i>s</i><sub><i>i</i></sub> is the single representation and <i>ζ</i><sub><i>i</i></sub> the summary of the pair representation of group S, <i>U</i><sub>1</sub> and <i>U</i><sub>2</sub> (1,280 × 32) lift them to 1,280 numbers, and the two gates (<i>g</i><sub>1,<i>i</i></sub>, <i>g</i><sub>2,<i>i</i></sub>) are the sigmoid of a linear map of the concatenation of <i>a</i><sub><i>i</i></sub>, <i>s̃</i><sub><i>i</i></sub> and <i>z̃</i><sub><i>i</i></sub>. [claim:C083] [evidence:E005]
S enters through two gated terms, one for <i>s</i> and one for the summary of <i>z</i>, because Boltz-2 gives these two kinds of output, one for residues and one for pairs of residues. [claim:C115] [evidence:E005]
The geometry vector <i>γ</i><sub><i>i</i></sub> of group G (five numbers) and the four numbers <i>q</i><sub><i>i</i></sub> of group Q each pass through one linear map to 1,280 numbers, <i>W</i><sub>G</sub> and <i>W</i><sub>Q</sub>, without a gate, and all maps are learned together with the layers of ESM2+MCNN. [claim:C084] [evidence:E005,E038]
During training the Boltz-2 terms of a whole protein are set to zero with probability 0.2, so that the network does not depend on them for every protein. [claim:C086] [evidence:E005,E019]
Table 3 lists the six models; the main model, which has the network over neighbouring residues and all three Boltz-2 groups, is called DeepCoF-MCNN (DeepCoF stands for deep learning combined with a co-folding model, here Boltz-2), and each other model is named by its inputs in the order in which they enter: the ESM-2 embedding, the Boltz-2 group (Pairformer for group S, Geometry for G and Probe for Q) and the network over neighbouring residues (MCNN). Only DeepCoF-MCNN is the main model; the other five are the steps of the ladder that leads to it and the ablations of its groups, and ESM2+Probe+MCNN was carried into the pocket ranking of Section 2.9 as a comparison, after the residue-level controls had shown that group Q matters (shuffling it cost the largest part of the gain of the main model in the macro AUPR over clusters, Section 3.2), so its pocket scores are exploratory. [claim:C091] [evidence:E005,E028]

**Table 3. Configuration of the six models compared in this study**

| Model | Input from ESM-2 | Network over neighbouring residues | Boltz-2 groups | Treatment of the groups | Parameters |
|---|---|---|---|---|---:|
| ESM2+MLP | frozen embedding, 1,280 numbers | none, each residue alone | none | not applicable | 86,337 |
| ESM2+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | none | not applicable | 124,289 |
| ESM2+Pairformer+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | S | the numbers of the group, two gated terms | 236,227 |
| ESM2+Geometry+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | G | the numbers of the group, one linear map | 131,969 |
| ESM2+Probe+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | Q | the numbers of the group, one linear map | 130,689 |
| DeepCoF-MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | S, G and Q | the numbers of the groups, two gated terms (S) and one linear map each (G and Q) | 250,307 |

A control separates the information in a Boltz-2 group from the inputs that the group adds to the network. [claim:C092] [evidence:E005,E066]
In the shuffle control every protein receives the stored feature file of another protein, by a permutation without a fixed point among the proteins that have the group, drawn with the random stream started at 2026; row <i>i</i> of a protein of <i>N</i> residues takes row <i>i</i> modulo <i>M</i> of its donor of <i>M</i> residues, so every number is a stored Boltz-2 number and the distribution of the group is kept while its correspondence with the protein is destroyed. [claim:C416] [evidence:E066,E005]
The control is run on DeepCoF-MCNN four times, with group S shuffled, with group G shuffled, with group Q shuffled and with the three shuffled together. [claim:C418] [evidence:E066]
A shuffle destroys the information of a group about the protein and at the same time the correspondence of the group with the positions along the chain of that protein, so it does not separate these two. [claim:C420] [evidence:E066,E005]
The Boltz-2 groups are added to the network with MCNN only, so the models with a group and without MCNN were not trained and the effect of a group is not measured in the network that scores each residue alone. [claim:C131] [evidence:E028]

### 2.6 Evaluation metrics and declared comparisons

Every model gives a score to each of the 18,683 scored residues, out of fold, and no threshold is chosen, so all measures are threshold-free. [claim:C093] [evidence:E019,E023]
The measures are made from the counts at a threshold <i>t</i> on the scores, which takes every score value in turn and is never chosen: the residues with a score of at least <i>t</i> are the positive predictions, TP(<i>t</i>) and FP(<i>t</i>) are the numbers of positive and negative residues among them, FN(<i>t</i>) and TN(<i>t</i>) are the numbers of positive and negative residues below <i>t</i>, and the precision and the recall at <i>t</i> are given by Equation 9. [claim:C918] [evidence:E019]
Let <i>t</i><sub>1</sub> > … > <i>t</i><sub><i>m</i></sub> be the distinct scores in decreasing order, Precision<sub><i>n</i></sub> and Recall<sub><i>n</i></sub> the values of Equation 9 at <i>t</i><sub><i>n</i></sub> and Recall<sub>0</sub> = 0; the average precision (AP) is then the sum of Equation 10, in which each gain of the recall is weighted by the precision at the threshold that gives it. [claim:C919] [evidence:E019,E062]
Unknown residues are left out of every measure, of the random level and of the figures. [claim:C660] [evidence:E082]
Macro AUPR over proteins is the mean over the 44 proteins of the average precision of the residues of one protein, and macro AUPR over clusters is the mean over the 35 clusters of the mean over the proteins of a cluster. [claim:C094] [evidence:E019,E023]
With AP<sub><i>p</i></sub> the average precision (Equation 10) of the scored residues of protein <i>p</i> alone, the macro AUPR over proteins is the mean of AP<sub><i>p</i></sub> over the <i>N</i><sub>p</sub> = 44 proteins (Equation 11), and the macro AUPR over clusters is the mean over the <i>N</i><sub>c</sub> = 35 clusters of the mean of AP<sub><i>p</i></sub> over the proteins of a cluster <i>c</i>, |<i>c</i>| being their number (Equation 12). [claim:C920] [evidence:E019,E023]
Micro AUPR is the average precision of all residues pooled, and AUROC is the area under the receiver-operating-characteristic curve of all residues pooled, with tied scores given their average rank. [claim:C095] [evidence:E019]
The micro AUPR is Equation 10 applied once to all the scored residues of the 44 proteins pooled. [claim:C921] [evidence:E019]
The true-positive rate and the false-positive rate at <i>t</i> are given by Equation 13, the true-positive rate being the recall, and the AUROC is the probability that a positive residue has a higher score than a negative residue, an equal score counting one half (Equation 14), in which <i>N</i><sub>+</sub> and <i>N</i><sub>−</sub> are the numbers of positive and negative residues of the set scored, <i>s</i><sub><i>i</i></sub> is the score of residue <i>i</i>, and [ ] is 1 when the statement in it is true and 0 otherwise. [claim:C922] [evidence:E019]
Equation 14 is the area under the curve of the true-positive rate against the false-positive rate, and it gives the same number as the rank sum of the positive residues with tied scores given their average rank. [claim:C923] [evidence:E019]
Average precision is the step-form area under the precision–recall curve, as in scikit-learn [30], with tied scores treated as one threshold. [claim:C096] [evidence:E019,E062]
The precision–recall curve and the average precision are read before the AUROC because 5.3% of the scored residues are positive: on such a label the visual reading of a ROC plot can be too favourable, while a precision–recall plot shows the share of true positives among the positive predictions [31]. [claim:C407] [evidence:E063,E023]
The unit of a pooled measure is one residue and not one protein, so every residue of every protein counts once and a model can be right about one residue of a protein and wrong about another. [claim:C097] [evidence:E019]
A pooled score is dominated by the proteins with many residues, which is why the macro scores come first. [claim:C098] [evidence:E019]
Of the two macro measures, the macro AUPR over clusters is the primary measure of the residue level, since every cluster counts once whatever its number of residues. [claim:C912] [evidence:E019,E023]
Two of the four measures are computed on pooled residues, the micro AUPR and the AUROC, and two are averages over proteins or clusters, so a model that is above another in all four measures is not above it in four independent measures. [claim:C412] [evidence:E019,E023]
The micro scores pool the scores of five models, one per fold, whose scales may differ. [claim:C099] [evidence:E019,E016]
The random level of a measure is its mean over 200 draws, in each of which every scored residue of the 44 proteins receives a score drawn uniformly at random, with seed 2026. [claim:C192] [evidence:E019,E029]
The values of the random level are given with the results in Section 3.1. [claim:C913] [evidence:E083]
The figures show the ROC curve and the precision–recall curve of the pooled out-of-fold scores, written at fixed false-positive rates and fixed recall levels, and the curve of a model with three seeds is the mean of its three curves at the same points. [claim:C315] [evidence:E045]
These measures score the residues; the ranking of the candidate pockets built from the highest residue scores is scored with the Top-k hit rate of Section 2.9. [claim:C914] [evidence:E071]
At the residue level no test is run: models are compared by placing their scores side by side, and the spread between training runs is shown as the standard deviation over three seeds, which are too few to give an interval. [claim:C100] [evidence:E005,E029]
The macro AUPR over clusters of a model is also given with a 95% interval from a bootstrap over the 35 sequence clusters (1,000 resamples, seed 2026; for each resample the three seeds are scored and averaged), and so is its difference from ESM2+MCNN, in Section 3.1. [claim:C915] [evidence:E083,E092]
Four comparisons of residue-level scores are made, each of a model against ESM2+MCNN, the same network with no Boltz-2 group, so that each model differs from it by its Boltz-2 groups only. Three were declared before the runs, when the ranking of residues by the models was one of the questions of this study, in this order: DeepCoF-MCNN against ESM2+MCNN (the three groups S, G and Q added), ESM2+Pairformer+MCNN against ESM2+MCNN (group S added) and ESM2+Geometry+MCNN against ESM2+MCNN (group G added). The fourth, ESM2+Probe+MCNN against ESM2+MCNN (group Q added), was added after the residue-level controls had shown that group Q matters (Section 3.2), so it is exploratory and is reported beside the declared ones. [claim:C101] [evidence:E005,E028]
The ranking by ESM2+MLP is set next to the random level of each measure, and no comparison is declared for it. [claim:C102] [evidence:E005,E035]
The question about AURKA is answered by the rule for AURKA, which was written before the scores of AURKA were read. [claim:C209] [evidence:E005,E035]
Every other comparison is exploratory, and no adjustment for the number of comparisons is made because no test is run. [claim:C210] [evidence:E005,E035]
The comparison of ESM2+MCNN with ESM2+MLP changes the network only, and the comparison of DeepCoF-MCNN with ESM2+MLP changes the network and adds the Boltz-2 groups, so the difference of the second is not assigned to either change; both are exploratory. [claim:C132] [evidence:E028]

<p align="center">Precision(<i>t</i>) = TP(<i>t</i>) / (TP(<i>t</i>) + FP(<i>t</i>)), &emsp; Recall(<i>t</i>) = TP(<i>t</i>) / (TP(<i>t</i>) + FN(<i>t</i>)) &emsp;&emsp; (9)</p>

<p align="center">AP = Σ<sub><i>n</i> = 1</sub><sup><i>m</i></sup> ( Recall<sub><i>n</i></sub> − Recall<sub><i>n</i>−1</sub> ) Precision<sub><i>n</i></sub> &emsp;&emsp; (10)</p>

<p align="center">AUPR<sub>proteins</sub> = (1 / <i>N</i><sub>p</sub>) Σ<sub><i>p</i> = 1</sub><sup><i>N</i><sub>p</sub></sup> AP<sub><i>p</i></sub> &emsp;&emsp; (11)</p>

<p align="center">AUPR<sub>clusters</sub> = (1 / <i>N</i><sub>c</sub>) Σ<sub><i>c</i> = 1</sub><sup><i>N</i><sub>c</sub></sup> ( (1 / |<i>c</i>|) Σ<sub><i>p</i> ∈ <i>c</i></sub> AP<sub><i>p</i></sub> ) &emsp;&emsp; (12)</p>

<p align="center">TPR(<i>t</i>) = TP(<i>t</i>) / (TP(<i>t</i>) + FN(<i>t</i>)), &emsp; FPR(<i>t</i>) = FP(<i>t</i>) / (FP(<i>t</i>) + TN(<i>t</i>)) &emsp;&emsp; (13)</p>

<p align="center">AUROC = (1 / (<i>N</i><sub>+</sub> <i>N</i><sub>−</sub>)) Σ<sub><i>i</i> ∈ pos</sub> Σ<sub><i>j</i> ∈ neg</sub> ( [ <i>s</i><sub><i>i</i></sub> &gt; <i>s</i><sub><i>j</i></sub> ] + ½ [ <i>s</i><sub><i>i</i></sub> = <i>s</i><sub><i>j</i></sub> ] ) &emsp;&emsp; (14)</p>

### 2.7 Published models used for comparison

Two published predictors of ligand-binding residues were scored on the same 44 proteins and with the same measures as the six models, and they were run as they are, so no model of this subsection is trained, tuned or chosen here. [claim:C264] [evidence:E044]
LBS-pLM is the ESM-2 model with 650 million parameters that the two studies of the Introduction fine-tuned on ligand-binding residues of the LIGYSIS data set, and we ran the code and the released weights of its repository with the full UniProt sequence of each protein as input. [claim:C265] [evidence:E008,E009,E044]
A sequence longer than 1,022 residues was read in windows of 1,022 residues with a stride of 511 residues and the score of a residue is the mean over the windows that cover it, because the repository does not say what to do with a longer chain and four of the 44 proteins are longer. [claim:C266] [evidence:E044]
The repository lists the training and validation proteins of its data sets but does not say which file trained the released weights: of the 44 proteins, 10 are in the training list and 5 in the validation list of the filtered LIGYSIS data set and 30 are in the training list of the unfiltered one, 30 in the union, and AURKA is in none of the lists, so the scores of LBS-pLM are not out of fold for these proteins. [claim:C661] [evidence:E044,E083]
To remove this overlap from the comparison, the measures are also computed on the proteins of the 44 whose UniProt accession is in none of the three lists (the training and validation lists of the filtered data set and the training list of the unfiltered one), which are 14 proteins in 12 clusters, with 5,521 scored residues and 292 positive residues; only the accession is compared, so a relative of a listed protein is not removed. [claim:C662] [evidence:E044,E083]
P2Rank is a machine-learning tool that predicts ligand-binding sites from a protein structure; version 2.5.1 with the profile alphafold was run on the apo structures that Boltz-2 predicted for the 44 proteins (the structures of group G, with the confidence of Boltz-2 in the B-factor column), and the score of a residue is the probability column of its residue table. [claim:C268] [evidence:E043,E044]
The profile alphafold is the model that P2Rank offers for a predicted structure, which its web server added for the structures of the AlphaFold model database when no experimental structure is available [33,14]. [claim:C408] [evidence:E064,E065]
P2Rank was trained by its authors on other data, its overlap with the 44 proteins was not analysed, and it reads a predicted structure and not an experimental one. [claim:C269] [evidence:E044]
Neither model was trained for the label of this study, so the comparison shows how a general predictor of ligand-binding residues ranks the residues of this label and not how well it could rank them when trained for it. [claim:C270] [evidence:E044,E005]

### 2.8 Aurora kinase A: pockets, scoring rule, mutant forms and co-folding check

AURKA (UniProt O14965, 403 residues) is studied in detail: it is one of the 44 proteins, its cluster holds no other protein, and it lies in the test part of fold 2, so the model that scores it is trained and validated on other clusters. [claim:C663] [evidence:E025,E035]
Its pockets are defined from the ligands of the 200 usable structures among the 202 entries that the RCSB lists for it, and not only those with an Allosteric ligand, so that the nucleotides of the ATP pocket are included. [claim:C664] [evidence:E035,E036,E019]
A ligand copy is a group of at least 15 heavy atoms that is not part of a polymer chain, and its contact residues are the residues of its chain with a heavy atom within 4.0 Å of it, numbered in the UniProt sequence. [claim:C665] [evidence:E019,E035]
The 284 copies with at least one contact residue were linked in pairs when the Jaccard index of their contact residues is at least 0.5 (Equation 15) and were grouped by the connected pairs (overlap grouping of ligand copies, not the sequence grouping of Section 2.2) into 9 groups, called pockets and numbered by decreasing size. [claim:C666] [evidence:E035,E036]

<p align="center"><i>J</i>(<i>A</i>, <i>B</i>) = |<i>A</i> ∩ <i>B</i>| / |<i>A</i> ∪ <i>B</i>| &emsp;&emsp; (15)</p>

In Equation 15, <i>A</i> and <i>B</i> are the sets of contact residues of two ligand copies. [claim:C667] [evidence:E035]
The ATP pocket is the pocket that holds the most copies of a nucleotide, and the target pocket is the second pocket by size; both rules were fixed before any score of AURKA was read and use no score of any model. [claim:C668] [evidence:E035]
The ATP pocket is pocket 1, with 235 copies, 102 of them nucleotides, and 56 residues, and the target pocket is pocket 2, with 36 copies of 32 ligand codes in 36 entries, 1 of them a nucleotide, and 14 residues. [claim:C669] [evidence:E035,E036]
The two pockets share 3 residues, and each of the other 7 pockets holds 4 copies or fewer. [claim:C670] [evidence:E035,E036]
The label of AURKA is not changed: the models are trained and scored on the single label, and the split of its 54 positive residues by pocket is used only to define the target. [claim:C671] [evidence:E035,E036]
The model is DeepCoF-MCNN with the weights that it has when AURKA is in the test part (fold 2), in each of the three training seeds, and the mutant forms are scored by the same weights and are never used in training. [claim:C672] [evidence:E028,E025,E039]
The 145 unknown residues of AURKA are not ranked and not counted, so the ranking holds the 258 scored residues, among which are all 14 residues of the target pocket and all 56 of the ATP pocket. [claim:C673] [evidence:E085,E082]
For <i>k</i> = 10, 15, 20, 30 and 50, <i>T</i><sub><i>k</i></sub> is the set of the <i>k</i> scored residues with the highest scores, and the precision and the recall of <i>T</i><sub><i>k</i></sub> for the residues <i>R</i> of the target pocket are given by Equations 16 and 17. [claim:C674] [evidence:E035]

<p align="center"><i>P</i><sub><i>k</i></sub> = |<i>T</i><sub><i>k</i></sub> ∩ <i>R</i>| / <i>k</i> &emsp;&emsp; (16)</p>

<p align="center"><i>C</i><sub><i>k</i></sub> = |<i>T</i><sub><i>k</i></sub> ∩ <i>R</i>| / |<i>R</i>| &emsp;&emsp; (17)</p>

In Equations 16 and 17, <i>R</i> is the set of the 14 residues of the target pocket; scores given at random give an expected recall of <i>k</i> / 258 and an expected precision of 14 / 258, and the whole scale of <i>k</i> is reported. [claim:C675] [evidence:E035,E036]
The average precision of the 258 scored residues, with the residues of <i>R</i> as positive, is also given, with 14 / 258 as its random level. [claim:C676] [evidence:E035,E036]
The expectation <i>k</i> × 14 / 258 treats the 258 scored residues as exchangeable, but the 14 residues of <i>R</i> are among the 54 residues of AURKA that the label marks positive and that the model is trained to rank high, so the number of the <i>k</i> highest scores that are positive residues of the label is reported too, with that count multiplied by 14 / 54, which is what the comparison expects once the ranking of the labelled residues is taken as given. [claim:C677] [evidence:E067,E035]
A third measure is the area under the ROC curve of the 11 residues of the second pocket only against the 53 of the ATP pocket only, the 3 shared residues being left out, which is 0.5 when the scores show no preference. [claim:C678] [evidence:E067,E035]
The mutant forms of AURKA are the distinct sets of substitutions that the headers of the 200 usable structures list for their polymer chains, in the numbering of UniProt and kept only when the amino acid replaced is the one of UniProt at that position. [claim:C679] [evidence:E039]
Of the 200 structures, 119 carry no substitution, 65 make 18 distinct mutant forms with 21 distinct substitutions, and 16 have no usable field; 2 substitutions cannot be placed on the UniProt sequence and are not used. [claim:C680] [evidence:E039]
The 16 forms that do not replace Asp274 of the DFG motif were scored, with features made as for the other proteins, and the wild type was run again through the whole chain as a control of the noise of the chain itself. [claim:C681] [evidence:E039,E042,E005]
For each seed and each <i>k</i>, <i>M</i> is the set of the Jaccard indices (Equation 15) between <i>T</i><sub><i>k</i></sub> of each mutant form and <i>T</i><sub><i>k</i></sub> of the wild type of the same seed, and <i>D</i> is the set of the Jaccard indices between <i>T</i><sub><i>k</i></sub> of the wild type of each of the two other seeds and <i>T</i><sub><i>k</i></sub> of the wild type of this seed. [claim:C682] [evidence:E039,E035]
The evaluation passes this part at <i>k</i> when the median of <i>M</i> is at least the median of <i>D</i>, so that a substitution moves the highest scores no more than the training seed does, and no threshold is set; seed 2026 is the declared reference and the other two seeds are shown in the same way. [claim:C683] [evidence:E039,E035]
The 16 forms were scored a second time with the group G of every form computed from the coordinates of the experimental structure 4J8N of AURKA (Section 2.9), either with the Boltz-2 confidence of each form kept in G (condition A) or with a constant in its place, the mean of the wild type (condition B); the residues without coordinates in 4J8N keep the Boltz-2 values of G, and the ESM-2 embeddings, the groups S and Q, the weights and the three seeds are those of the first run. [claim:C684] [evidence:E090]
With the Boltz-2 values of G the new run must give the scores of the 16 forms and of the wild type run again that are already reported in Section 3.6, in the three seeds, and the condition above is applied to conditions A and B in the same way. [claim:C685] [evidence:E090]
A separate check asks whether Boltz-2, run as a co-folding model, places a ligand into the second pocket of AURKA; it is a test of geometric plausibility and not independent evidence, because Boltz-2 is also the source of groups S, G and Q of DeepCoF-MCNN. [claim:C686] [evidence:E040]
Seven ligands were chosen before the run: five occupy the second pocket in crystal structures of four compound campaigns (codes 5DN, T4O, JRW, A6H and A5W), and two are negatives, tozasertib (code VX6), a ligand of the ATP pocket of AURKA, and ibuprofen (code IBP), a decoy that is not known to bind AURKA and was not checked. [claim:C687] [evidence:E040]
Each ligand was given to Boltz-2 with the sequence of AURKA, alone and with ADP as a second ligand, three samples each, and it is placed in the second pocket when at least 0.5 of its contact residues (a heavy atom within 4.0 Å of the ligand) lie in the 14 residues of the second pocket in at least two of the three samples of the first condition, the samples never being chosen by their confidence. [claim:C688] [evidence:E040,E005]
The rule was fixed before the run, no test is run, and if a negative ligand also enters the second pocket the check does not separate the two kinds of ligand. [claim:C689] [evidence:E040]
The 36 structures of the target pocket are used by no model and are not independent of the label, which is made from structures of the same kind, so they show that ligands are found at the 14 residues and do not test the label. [claim:C690] [evidence:E035,E036]

### 2.9 Pocket-level ranking of distal ligand-binding sites

The main question is answered by ranking three-dimensional pockets instead of residues: for each kinase, whether at least one of the three highest-ranked candidate pockets, with the ATP pocket set aside, matches a pocket in which a drug-like ligand of the Kincore class Allosteric was observed. [claim:C691] [evidence:E071]
The rules for reference pockets and for matching were written in dated files before the reference pockets were built, and the definitions of the ATP pocket and of the distance strata were corrected once after a check on the labels of AURKA, before any model score was used; these rules were run on the scores of the models trained on the single label. [claim:C692] [evidence:E070,E071,E082,E089,E091]
This section describes in turn the reference pockets, which are built from the ligand copies of the structures, the candidate pockets of each method, which are built from its residue scores or, for P2Rank, taken from its own pockets, and the scoring of the ranking of the candidates against the reference pockets. [claim:C916] [evidence:E071]
The ligand copies of a protein were grouped into pockets as in Section 2.8 (threshold 0.5, without the limit of 15 heavy atoms), a pocket is a reference pocket when it holds at least one drug-like copy of the class Allosteric, and unknown residues are left out of every overlap between pockets. [claim:C693] [evidence:E070]
The ATP pocket is the pocket with the most nucleotide copies (without a nucleotide, the most copies of the ligand types of the ATP site), and its core is the set of residues that at least 25% of those copies contact. [claim:C694] [evidence:E070]
A reference pocket is placed in one of four strata by the share f of its residues in the ATP core and by the smallest distance d between heavy atoms of the pocket and of the core: T0 when f is at least 0.5; otherwise T1 when f is above 0 or d is below 5 Å; and, with f equal to 0, T2 for d from 5 Å to below 10 Å and T3 for d of 10 Å or more. [claim:C695] [evidence:E070]
This gave 256 pockets, of which 119 are reference pockets (3 in T0, 58 in T1, 23 in T2, 33 in T3 and 2 whose distance could not be measured), and the pocket measures are computed over the 43 kinases that have an ATP pocket and a reference pocket in T1 to T3, with 114 reference pockets. [claim:C696] [evidence:E070]
Of the 44 proteins, 21 have two or more reference pockets, and 20 of the 43 kinases of the pocket measures have two or more of the 114 reference pockets of T1 to T3; beside the hit rates, the number of distinct reference pockets matched among the k highest-ranked candidates (coverage) and the original rank of the removed ATP candidate are reported. [claim:C697] [evidence:E070,E074]
Reference pockets come from the overlap grouping of ligand copies and candidate pockets come only from mean-shift, so that no candidate is built by the grouping of the reference pockets. [claim:C698] [evidence:E071,E089,E091]
For a method that scores residues, the 60 highest-scoring residues of a protein are the starting residues of the candidate pockets. [claim:C699] [evidence:E071,E089,E091]
In mean-shift, the position of a residue is the mean of the coordinates of its heavy atoms on the same structure, and the score function at a point x is the sum over the starting residues of the score of the residue times exp(−|x − c|² / 2σ²), with c the position of the residue and σ = 4 Å; each starting residue is moved to the score-weighted mean of the residues around it until the step is below 0.01 Å or after 500 steps, the points of arrival are taken in order of decreasing score function, and a point is kept as a peak when no kept peak lies within σ of it. [claim:C700] [evidence:E091]
A starting residue belongs to the peak for which the normalised weight exp(−|c − m|² / 2σ²) is the largest (m is the peak), and also to every other peak for which this weight is at least τ = 0.3, so that a residue may belong to more than one candidate. [claim:C701] [evidence:E091]
A candidate of at least 4 residues keeps its 10 highest-scoring residues and is scored by the mean of its 5 highest residue scores; the minimum of 4 residues was chosen by hand and no other value was tried. [claim:C702] [evidence:E071,E091]
The candidates of a protein are ranked by this score, from the highest. [claim:C917] [evidence:E071,E091]
The rank of a candidate is its position in this order, rank 1 being the highest score, with a tie of scores ordered by the larger number of residues and then by the smallest residue number that the candidate holds, and the ranks are counted after the removal of the ATP candidate described below. [claim:C924] [evidence:E071,E091]
P2Rank, the only published predictor in this analysis, keeps its own pockets and their ranks, each cut to the 10 residues with its highest residue scores [32]. [claim:C703] [evidence:E071,E043]
The probe-only baseline uses no neural network: the score of a residue is the largest of its contact frequencies with the three probe fragments of group Q, for the fragments alone (c0) and with ADP (c1). [claim:C704] [evidence:E071]
A candidate matches a reference pocket when the Jaccard index of their residues, after the unknown residues are removed from both, is at least 0.25; the candidate that best matches the ATP core at this threshold, if one does, is removed before the ranks are counted, candidates that hold only unknown residues are removed in the same step, and each candidate and each reference pocket is matched at most once. [claim:C705] [evidence:E071]
The Jaccard index of a candidate and a reference pocket is Equation 15, with <i>A</i> and <i>B</i> their residue sets; the pairs of a candidate and a reference pocket with an index of at least 0.25 are taken in decreasing order of the index, equal indices in the order of the rank of the candidate, and a pair is kept when neither of its two members is in a kept pair, which is how each is matched at most once. [claim:C925] [evidence:E071]
The Top-k hit rate is the share of the 43 kinases in which at least one reference pocket of T1 to T3 is matched among the k highest-ranked candidates; Top-3 is the main value, Top-1, Top-5 and Top-10 are given beside it, and each stratum is also scored over the kinases that have a reference pocket in it. [claim:C706] [evidence:E071]
With <i>Z</i><sub><i>u</i></sub> the reference pockets of T1 to T3 of kinase <i>u</i>, <i>a</i><sub><i>u</i></sub>(<i>r</i>) the candidate kept in a pair with the reference pocket <i>r</i> and <i>ρ</i>(<i>c</i>) the rank of a candidate, the Top-k hit rate is Equation 18, in which the condition is false for a reference pocket without a kept pair and <i>N</i><sub>kin</sub> is the number of kinases, 43. [claim:C926] [evidence:E071]
For a method with one run a 95% interval comes from 1,000 resamples of the sequence clusters (seed 2026), and for the models of this study the mean and standard deviation over the three training seeds are given; no test is run. [claim:C707] [evidence:E071]
σ = 4 Å and τ = 0.3 were set on the 43 kinases and the 114 reference pockets that are reported, with no held-out set, and a grid of σ from 3 to 6 Å with hard assignment or τ = 0.3 shows the sensitivity of the hit rates to them (Supplementary Table S5 and Figure S1); mean-shift was run on both the sequence-cluster and the domain-cluster split, in the comparison of the two splits in Section 3.4. [claim:C708] [evidence:E089,E091]
DeepCoF-MCNN is the model of this analysis; its scores from the domain-cluster folds, and those of ESM2+Probe+MCNN (below), go through the same rules in the comparison of the two splits in Section 3.4, and every other pocket result uses the sequence-cluster folds. [claim:C709] [evidence:E072,E082]
ESM2+Probe+MCNN, which receives the group Q alone, was added as a comparison after the residue-level controls had shown that group Q matters (shuffling it cost the largest part of the gain of the main model in the macro AUPR over clusters, Section 3.2); it goes through the same rules, its pocket results are exploratory, and neither model is said to rank pockets better than the other. [claim:C710] [evidence:E082,E072]
As a check on the use of a predicted structure, the pockets of AURKA were also built on the experimental structure 4J8N (chain A, 3.135 Å, no ligand and no polymer partner; it was the only entry of AURKA for which the RCSB listed no non-polymer group other than water on 2026-12-06, and it carries Asp at position 287, so it is the T287D form and not the wild type). [claim:C711] [evidence:E090]
The scores were left as they are; only the structure used to link the residues and the input of P2Rank 2.5.1 (profile default) were changed, the residues without coordinates were left out of the ranking before the 60 highest-scoring residues were taken, and all 54 residues of the reference pockets have coordinates. [claim:C712] [evidence:E090]
The structure is not among those of the study and its resolution is above the limit of 3.0 Å used for them, an exception written in the rules of the check; the rules were written in a dated file before the model scores were read, with two additions made after the first audit and after the first build of the mutant forms stopped, both before any model score, and the check was run for AURKA only, with mean-shift, whose rules were written in a dated file before the run. [claim:C713] [evidence:E090,E091]

<p align="center"><i>H</i><sub><i>k</i></sub> = (1 / <i>N</i><sub>kin</sub>) Σ<sub><i>u</i></sub> [ ∃ <i>r</i> ∈ <i>Z</i><sub><i>u</i></sub> : <i>ρ</i>( <i>a</i><sub><i>u</i></sub>(<i>r</i>) ) ≤ <i>k</i> ] &emsp;&emsp; (18)</p>

### 2.10 Implementation and computing environment

The embedding and the training were run on one server with an NVIDIA GeForce RTX 4060 Ti GPU of 16 GB in an environment with torch 2.5.1 (CUDA 12.1) [34], transformers 4.48.1 [35], numpy 2.3.4 and scikit-learn 1.7.2 [30], with the model weights read offline, and Boltz-2 was run on the same server in the environment described above. [claim:C103] [evidence:E016,E037,E041]
AURKA is scored by a script that uses the same average-precision function as the other scores. [claim:C183] [evidence:E019,E035]
The ESM-2 embedding of 117 proteins, which include the 44, took 11 s, and the training of one fold of one run took 1 to 10 s. [claim:C714] [evidence:E083,E086]

### 2.11 Held-out check on six long kinases

Six human kinases that Kincore lists with a drug-like ligand of the class Allosteric, and that were left out of the 44 because their sequences are longer than 1,132 residues (1,161 to 1,711), form a separate held-out check: EGFR (P00533), ALK (Q9UM73), IGF1R (P08069), GAK (O14976), BMP2K (Q9NSY1) and CDC42BPB (Q9Y5S2). [claim:C715] [evidence:E087]
They were chosen by two rules written before any model was run on them: none of them has a hit with a sequence identity of at least 0.30 and a coverage of at least 0.8 on both sequences to any of the 44 proteins in the MMseqs2 search of Section 2.2, the only hit of any of the six, that of CDC42BPB, being a mouse protein that is not among the 44, and each has at least one drug-like positive residue. [claim:C716] [evidence:E087]
No residue of these proteins and of no protein linked to them was used for training, early stopping or the choice of any setting, so the models of every fold meet them for the first time. [claim:C717] [evidence:E087]
Four further kinases left out of the 44 were not used, two because they are linked to kinases of the Boltz-2 set of 58 and two because they have no drug-like ligand. [claim:C718] [evidence:E087]
Boltz-2 cannot be run on a 16 GB GPU for these lengths, so each protein was cut to a window of 560 consecutive residues of its UniProt sequence, centred on the middle of the smallest segment that holds the protein kinase domain of UniProt and every positive residue of the Kincore table: residues 584 to 1143 for EGFR, 964 to 1523 for ALK, 808 to 1367 for IGF1R and 1 to 560 for GAK, BMP2K and CDC42BPB. [claim:C719] [evidence:E087]
The windows were centred with the positions of the positive residues of the Kincore table, so the construction of the input of these six proteins used the label, although the models receive only the cut sequence and no position of a positive residue. The input of the models is the cut sequence (ESM-2 embedding, Boltz-2 apo structure, groups S, G and Q, with positions written in the numbering of UniProt), so the two ends of a window lack the context of the whole chain, and a window may cut a larger structure. [claim:C720] [evidence:E087]
The reference pockets and their strata were built by the rules of Section 2.9 from every ligand copy of the structures that Kincore lists for the six accessions, including 102 entries added for this purpose, a pocket counting only when all its residues lie in the window, and the denominators were fixed before any score was read: 6 kinases and 9 reference pockets, 4 in the stratum T1, 2 in T2 and 3 in T3. [claim:C721] [evidence:E087]
Seven of the nine pockets rest on one ligand copy, and the pocket of CDC42BPB has 2 residues, so that a match with a candidate of at least 4 residues is hard for it. [claim:C722] [evidence:E087]
DeepCoF-MCNN and ESM2+Probe+MCNN were trained again on the single label with the settings and the three seeds of the main study, which are not changed, and each cut sequence is scored by the mean of the sigmoid scores of the five models of the five folds, because no checkpoint is stored; these scores are therefore not out-of-fold scores and their values are not set beside Table 8. [claim:C723] [evidence:E087,E088]
P2Rank and the probe-only baselines are those of Section 2.9, run on the cut sequences. [claim:C724] [evidence:E087]
Candidates are built by mean-shift (σ = 4 Å, τ = 0.3), the grouping of the results of the main study, with its rules written in a dated file before the run; the Top-1, Top-3 and Top-10 hit rates are shares of the six kinases and no test and no interval is computed. [claim:C725] [evidence:E087]
Two controls were declared: the out-of-fold scores of the runs made again must equal those stored for the same seeds, and the wild-type sequence of AURKA, run again through the whole chain, must give the stored scores of fold 2. [claim:C726] [evidence:E087]
Declared before the run: no conclusion on the order of the models, and no residue among the 10 highest scores in the 25 positions at either end of a window; no number of candidates per kinase was declared for mean-shift. [claim:C727] [evidence:E087]

## 3 Results

### 3.1 Residue-level measures of the six models and ablation of the multi-scale block

Table 4 gives the six models of Table 3 on the 18,683 scored residues of the 44 proteins (984 positive, 5.27%). [claim:C728] [evidence:E083]

**Table 4. The six models of Table 3 on the single label, 18,683 scored residues of 44 proteins, evaluated by AUPR and AUROC (mean ± standard deviation over three training seeds; the validation AUPR is that of the validation parts of the folds and is not on the same proteins as the test measures; the interval is that of the macro AUPR over clusters, from a bootstrap over the 35 sequence clusters, 1,000 resamples)**

| Model | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC | 95% interval of the macro AUPR over clusters |
|---|---:|---|---|---|---|---|---|
| ESM2+MLP | 86,337 | 0.0658 ± 0.0049 | 0.0869 ± 0.0045 | 0.1104 ± 0.0043 | 0.0874 ± 0.0049 | 0.6627 ± 0.0124 | 0.0649 to 0.1116 |
| ESM2+MCNN | 124,289 | 0.0643 ± 0.0027 | 0.0874 ± 0.0043 | 0.1105 ± 0.0060 | 0.0790 ± 0.0113 | 0.6215 ± 0.0425 | 0.0642 to 0.1180 |
| ESM2+Pairformer+MCNN | 236,227 | 0.0918 ± 0.0096 | 0.1266 ± 0.0100 | 0.1458 ± 0.0087 | 0.1157 ± 0.0180 | 0.7151 ± 0.0431 | 0.0931 to 0.1660 |
| ESM2+Geometry+MCNN | 131,969 | 0.0670 ± 0.0010 | 0.0932 ± 0.0024 | 0.1140 ± 0.0027 | 0.0819 ± 0.0059 | 0.6542 ± 0.0180 | 0.0713 to 0.1207 |
| ESM2+Probe+MCNN | 130,689 | 0.0949 ± 0.0087 | 0.1239 ± 0.0082 | 0.1488 ± 0.0102 | 0.0853 ± 0.0150 | 0.5663 ± 0.0565 | 0.0823 to 0.1751 |
| DeepCoF-MCNN | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 | 0.1053 to 0.1903 |

The macro AUPR over clusters is the primary measure of the residue level, since every cluster counts once whatever its number of residues, and the order of the models depends on the measure. In Table 4 DeepCoF-MCNN had the highest value in four of the five columns, with a macro AUPR over clusters of 0.1455 ± 0.0083 against a random level of 0.0559, which is 2.6 times; in the AUROC ESM2+Pairformer+MCNN was highest, with 0.7151 ± 0.0431 against 0.6776 ± 0.0415. [claim:C729] [evidence:E083]
The 95% interval of the macro AUPR over clusters of DeepCoF-MCNN was 0.105 to 0.190 (bootstrap over the 35 sequence clusters, 1,000 resamples, seed 2026; for each resample the three seeds are scored and averaged), and its difference from ESM2+MCNN was 0.058 (0.036 to 0.083); the same difference was 0.039 (0.022 to 0.058) for ESM2+Pairformer+MCNN, 0.037 (0.009 to 0.075) for ESM2+Probe+MCNN, 0.006 (−0.002 to 0.014) for ESM2+Geometry+MCNN and −0.0005 (−0.010 to 0.009) for ESM2+MLP. [claim:C730] [evidence:E083,E092]
The sequence-only model ESM2+MLP had a macro AUPR over clusters of 0.0869 ± 0.0045 against 0.0559, which is 1.6 times, and an AUROC of 0.6627 ± 0.0124 against 0.4998. [claim:C731] [evidence:E083]
The random level, the mean of 200 draws of uniform random scores, was 0.0559 in the macro AUPR over clusters, 0.0766 in the macro AUPR over proteins, 0.0532 in the micro AUPR and 0.4998 in the AUROC. [claim:C732] [evidence:E083]
ESM2+Probe+MCNN had the second highest macro AUPR over proteins (0.1488 ± 0.0102) and the lowest AUROC of the six models (0.5663 ± 0.0565). [claim:C733] [evidence:E083]
With the labels of the training and validation proteins permuted among their scored residues (seed 2026, one run), the main model had 0.0599 in the macro AUPR over clusters, 0.0805 in the macro AUPR over proteins, 0.0523 in the micro AUPR and 0.5294 in the AUROC, within 0.004 of the random level in the three AUPRs and 0.030 above it in the AUROC, and far below the 0.1455 ± 0.0083 of the macro AUPR over clusters with the true labels. [claim:C734] [evidence:E083]
Figures S2 and S3 show the curves behind the AUROC and the micro AUPR of Table 4: ESM2+MLP, ESM2+MCNN and DeepCoF-MCNN in Figure S2, and ESM2+MCNN with each Boltz-2 group added alone, with DeepCoF-MCNN, in Figure S3. [claim:C927] [evidence:E083]
At a recall of 0.005 the precision of DeepCoF-MCNN was 0.4338, against 0.0395 for ESM2+MLP and 0.0471 for ESM2+MCNN, at a recall of 0.10 it was 0.2374 against 0.1094 and 0.0936, and at a false-positive rate of 0.2 the true-positive rate was 0.4461 against 0.3896 and 0.3642, the share of positive residues being 5.27%. [claim:C928] [evidence:E083]
In Figure S3 the precision at a recall of 0.005 was 0.3253 for ESM2+Pairformer+MCNN and 0.3276 for ESM2+Probe+MCNN, against 0.0314 for ESM2+Geometry+MCNN, 0.0471 for ESM2+MCNN and 0.4338 for DeepCoF-MCNN; the true-positive rate of ESM2+Pairformer+MCNN was above that of DeepCoF-MCNN at every false-positive rate from 0.15 on (0.4804 against 0.4461 at 0.2), as its higher AUROC says, and that of ESM2+Probe+MCNN was below that of ESM2+MCNN at every false-positive rate from 0.15 on (0.3289 against 0.3642 at 0.2). [claim:C929] [evidence:E083]

The multi-scale block of DeepCoF-MCNN was tested in 19 settings: seven sets of windows (2,4,8; 4,8; 4,8,16; 4,8,16,32; 4,8,16,32,64; 8,16,32; 16,32,64) at the block width of 1,280, and four of them (4,8; 4,8,16; 4,8,16,32; 4,8,16,32,64) also at the widths 64, 128 and 256, each trained on the same five folds with the same three seeds and recipe, which makes 57 trained runs of five folds, given in Supplementary Tables S6 to S8 and Figures S4 to S6. [claim:C735] [evidence:E083,E038]
A rule fixed before the comparison decides whether a setting replaces the default: its mean validation AUPR must exceed that of the default by more than the standard deviation of the default over the seeds; the main model was fixed before any model was trained and keeps the windows 4, 8 and 16, so the rule is a check of this choice. [claim:C736] [evidence:E083,E038]
The default, the windows 4, 8 and 16 at the width of 1,280, had a validation AUPR of 0.1161 ± 0.0043 over the seeds. [claim:C737] [evidence:E083,E038]
The rule uses the validation AUPR alone; the test columns are given so that the reader can see them. [claim:C738] [evidence:E038]
The seven sets of windows run at the block width of 1,280 had validation AUPRs from 0.1153 to 0.1224, while the twelve settings at the widths 64, 128 and 256 had 0.0812 to 0.0917, so the width of the block separates the settings and the windows do much less. [claim:C739] [evidence:E083,E038]
The test scores agree with the width: at the default windows the width of 1,280 had a macro AUPR over clusters of 0.1455 ± 0.0083 against 0.1031 to 0.1116 for the three smaller widths. [claim:C740] [evidence:E083]
The rule was passed by one of the 19 settings, the windows 4,8 at the width of 1,280, with a gain of 0.0062 against a standard deviation of 0.0043, and the rule therefore selects that setting. [claim:C741] [evidence:E083,E038]
The default was kept, and this was decided after the test scores of the selected setting had been seen: they are lower than those of the default in the four measures (0.1355 against 0.1455 in the macro AUPR over clusters and 0.6546 against 0.6776 in the AUROC), so they do not argue for changing the main model, and the validation part of a fold holds 6 to 8 proteins, so a gain of 0.0062 in validation AUPR is read as small and not as a ranking. [claim:C742] [evidence:E083,E038]
The macro AUPR over clusters of the default, 0.1455 ± 0.0083, is the highest of the 19 settings (the other 18 had 0.1002 to 0.1401), so it is the best of 19 settings that were run on the same folds and is read with that selection in mind. [claim:C743] [evidence:E083,E038]
No model of the study has the block removed from a network with Boltz-2 groups, so the settings show how the block should be set and the comparison of ESM2+MLP with ESM2+MCNN, which differ also in a layer that reduces the embedding to 64 numbers, is the only measure of what the block adds. [claim:C744] [evidence:E083]

### 3.2 Controls for the Boltz-2 groups

Table 5 gives the controls of the Boltz-2 groups of the main model: each group shuffled across proteins and the three groups shuffled together, with ESM2+MCNN, which has no Boltz-2 input, for comparison. [claim:C745] [evidence:E083]

**Table 5. Controls for the Boltz-2 groups of DeepCoF-MCNN: each group shuffled across proteins and the three shuffled together, with ESM2+MCNN as the model with no Boltz-2 input (mean ± standard deviation over three training seeds; the interval is that of the macro AUPR over clusters, from a bootstrap over the 35 sequence clusters)**

| Model | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC | 95% interval of the macro AUPR over clusters |
|---|---:|---|---|---|---|---|---|
| DeepCoF-MCNN | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 | 0.1053 to 0.1903 |
| DeepCoF-MCNN, S shuffled across proteins | 250,307 | 0.0980 ± 0.0076 | 0.1282 ± 0.0110 | 0.1548 ± 0.0099 | 0.1015 ± 0.0250 | 0.6015 ± 0.0390 | 0.0894 to 0.1764 |
| DeepCoF-MCNN, G shuffled across proteins | 250,307 | 0.1177 ± 0.0064 | 0.1451 ± 0.0088 | 0.1717 ± 0.0042 | 0.1148 ± 0.0178 | 0.6111 ± 0.0252 | 0.1065 to 0.1921 |
| DeepCoF-MCNN, Q shuffled across proteins | 250,307 | 0.0877 ± 0.0066 | 0.1182 ± 0.0029 | 0.1375 ± 0.0076 | 0.1072 ± 0.0211 | 0.6826 ± 0.0923 | 0.0863 to 0.1551 |
| DeepCoF-MCNN, SGQ shuffled across proteins | 250,307 | 0.0658 ± 0.0025 | 0.0866 ± 0.0065 | 0.1085 ± 0.0086 | 0.0692 ± 0.0185 | 0.5711 ± 0.1098 | 0.0657 to 0.1115 |
| ESM2+MCNN | 124,289 | 0.0643 ± 0.0027 | 0.0874 ± 0.0043 | 0.1105 ± 0.0060 | 0.0790 ± 0.0113 | 0.6215 ± 0.0425 | 0.0642 to 0.1180 |

Shuffling the three groups lowered the macro AUPR over clusters of the main model from 0.1455 ± 0.0083 to 0.0866 ± 0.0065, the value of ESM2+MCNN (0.0874 ± 0.0043). [claim:C746] [evidence:E083]
Shuffling group Q lowered it to 0.1182 ± 0.0029, by 0.0273, shuffling group S to 0.1282 ± 0.0110, by 0.0173, and shuffling group G left it at 0.1451 ± 0.0088. [claim:C747] [evidence:E083]
The drop caused by shuffling, as the difference from the main model on the same resamples, was −0.027 (−0.049 to −0.010) for Q, −0.017 (−0.036 to 0.002) for S, −0.0004 (−0.009 to 0.007) for G and −0.059 (−0.087 to −0.033) for the three groups together, so that the interval of the drop for S includes zero. [claim:C748] [evidence:E083,E092]
The permuted-label run had a macro AUPR over clusters of 0.0599 with an interval of 0.042 to 0.083, which includes the random level of 0.0559. [claim:C749] [evidence:E083,E092]
A further variant, ESM2+MCNN with the groups S and Q and without G (five folds, three seeds, same recipe; run after the comparison above and not a model of the study), had a macro AUPR over clusters of 0.1520 ± 0.0093 (0.110 to 0.200) and an AUROC of 0.6751 ± 0.0736, that is 0.0065 above DeepCoF-MCNN (−0.0009 to 0.0144) and 0.0646 above ESM2+MCNN (0.041 to 0.089), so that the groups S and Q alone gave the value of the three groups and group G added nothing that these measures can see. [claim:C750] [evidence:E083,E092]
Figure S7 shows the curves of the controls of Table 5: at a recall of 0.005 the precision of DeepCoF-MCNN was 0.4338 and it was 0.2568 with S shuffled, 0.4173 with G shuffled, 0.2956 with Q shuffled and 0.0490 with the three groups shuffled, against 0.0471 for ESM2+MCNN, and the precision–recall curve of the three groups shuffled stayed within 0.02 of that of ESM2+MCNN at every recall of the grid. [claim:C930] [evidence:E083]
At a false-positive rate of 0.2 the true-positive rate was 0.4461 for DeepCoF-MCNN, 0.3828 with S shuffled, 0.3994 with G shuffled, 0.4529 with Q shuffled, 0.3039 with the three groups shuffled and 0.3642 for ESM2+MCNN, and the ROC curve with Q shuffled lay at or above that of DeepCoF-MCNN from a false-positive rate of 0.2 to 0.7, as its AUROC (0.6826 against 0.6776) says. [claim:C931] [evidence:E083]
A shuffle destroys the information of a group about the protein and at the same time the correspondence of the group with the positions along the chain of that protein, so the controls do not separate these two. [claim:C751] [evidence:E083]

### 3.3 Comparison with published models

Table 6 gives four measures for DeepCoF-MCNN, ESM2+Probe+MCNN and the two published models, LBS-pLM and P2Rank, on the 44 proteins. [claim:C752] [evidence:E083,E044]

**Table 6. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models on the 44 proteins, evaluated by AUPR and AUROC (mean ± standard deviation over three training seeds for the models of this study; one run for each published model; the interval and the difference are those of the macro AUPR over clusters, from a bootstrap over the 35 sequence clusters, the difference being the model minus DeepCoF-MCNN on the same resamples)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC | 95% interval of the macro AUPR over clusters | Model minus DeepCoF-MCNN (95% interval) |
|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | 3 seeds | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 | 0.1053 to 0.1903 | – |
| ESM2+Probe+MCNN | 3 seeds | 0.1239 ± 0.0082 | 0.1488 ± 0.0102 | 0.0853 ± 0.0150 | 0.5663 ± 0.0565 | 0.0823 to 0.1751 | −0.0216 (−0.0445 to 0.0078) |
| LBS-pLM (published) | 1 | 0.0708 | 0.1002 | 0.0782 | 0.6403 | 0.0485 to 0.0969 | −0.0746 (−0.1093 to −0.0416) |
| P2Rank (published, probability) | 1 | 0.0781 | 0.1144 | 0.0691 | 0.5867 | 0.0550 to 0.1031 | −0.0674 (−0.1039 to −0.0360) |

Figure S8 shows the curves of the four models: the ROC curve of DeepCoF-MCNN was above the curves of both published models at 17 of the 18 inner false-positive rates of the grid and its precision–recall curve at 17 of the 18 recall levels, and the curves of ESM2+Probe+MCNN were above both at 10 of 18 and 10 of 18. [claim:C753] [evidence:E083,E080]
Each published model was run once, because it was not trained here and no training seed applies to it, and the scores of LBS-pLM are not out of fold for the proteins that are in its lists (Methods). [claim:C754] [evidence:E044]
The macro AUPR over clusters was 0.0708 for LBS-pLM and 0.0781 for P2Rank, against 0.1455 ± 0.0083 for DeepCoF-MCNN and a random level of 0.0559. [claim:C755] [evidence:E083]
The micro AUPR was 0.0782 for LBS-pLM and 0.0691 for P2Rank, against 0.1310 ± 0.0199 for DeepCoF-MCNN and a random level of 0.0532, and the AUROC was 0.6403 and 0.5867, against 0.6776 ± 0.0415 and a random level of 0.4998. [claim:C756] [evidence:E083]
DeepCoF-MCNN was above LBS-pLM and P2Rank in all four measures, and both published models were above the random level in all four. [claim:C757] [evidence:E083]
The 95% intervals of the macro AUPR over clusters were 0.049 to 0.097 for LBS-pLM and 0.055 to 0.103 for P2Rank, and the difference of DeepCoF-MCNN from them was 0.075 (0.042 to 0.109) and 0.067 (0.036 to 0.104); in the AUROC it was 0.037 (0.005 to 0.119) and 0.091 (0.046 to 0.162), and from ESM2+Probe+MCNN 0.022 (−0.008 to 0.045) in the macro AUPR over clusters and 0.111 (0.043 to 0.142) in the AUROC. [claim:C758] [evidence:E083,E092]
ESM2+Probe+MCNN was above both published models in the two macro AUPRs (0.1239 ± 0.0082 and 0.1488 ± 0.0102) and in the micro AUPR (0.0853 ± 0.0150), but its AUROC, 0.5663 ± 0.0565, was below that of both and 0.0665 above the random level. [claim:C759] [evidence:E083]
Table 7 gives the same measures on the 14 proteins of the 44 whose UniProt accession is in none of the lists of the LBS-pLM repository (Methods): 12 clusters, 5,521 scored residues and 292 positive residues. [claim:C760] [evidence:E083,E044]

**Table 7. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models on the 14 proteins that are in none of the lists of the LBS-pLM repository (mean ± standard deviation over three training seeds for the models of this study; one run for each published model; the interval and the difference are those of the macro AUPR over clusters, from a bootstrap over the 12 clusters of these proteins, the difference being the model minus DeepCoF-MCNN)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC | 95% interval of the macro AUPR over clusters | Model minus DeepCoF-MCNN (95% interval) |
|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | 3 seeds | 0.2051 ± 0.0154 | 0.2116 ± 0.0205 | 0.1767 ± 0.0452 | 0.7505 ± 0.0432 | 0.1249 to 0.2934 | – |
| ESM2+Probe+MCNN | 3 seeds | 0.1464 ± 0.0064 | 0.1587 ± 0.0060 | 0.0940 ± 0.0243 | 0.6010 ± 0.0533 | 0.0767 to 0.2342 | −0.0587 (−0.0878 to −0.0272) |
| LBS-pLM (published) | 1 | 0.0833 | 0.1027 | 0.0836 | 0.6564 | 0.0437 to 0.1311 | −0.1218 (−0.1793 to −0.0592) |
| P2Rank (published, probability) | 1 | 0.0917 | 0.1239 | 0.0780 | 0.6229 | 0.0417 to 0.1458 | −0.1135 (−0.1749 to −0.0493) |

On these 14 proteins the macro AUPR over clusters was 0.0833 for LBS-pLM and 0.0917 for P2Rank, against 0.2051 ± 0.0154 for DeepCoF-MCNN and 0.1464 ± 0.0064 for ESM2+Probe+MCNN, and the AUROC was 0.6564 and 0.6229, against 0.7505 ± 0.0432 and 0.6010 ± 0.0533. [claim:C761] [evidence:E083]
The subset is small, AURKA is one of its 14 proteins, the scores move with a few proteins, and the intervals, from 12 clusters, are wide: 0.125 to 0.293 for DeepCoF-MCNN, whose difference was 0.122 (0.059 to 0.179) from LBS-pLM, 0.114 (0.049 to 0.175) from P2Rank and 0.059 (0.027 to 0.088) from ESM2+Probe+MCNN. [claim:C762] [evidence:E083,E092]
These comparisons with the published models are exploratory: no test is run, each published model has one run, and neither model was trained for the label of this study. [claim:C763] [evidence:E044]

### 3.4 Ranking of distal ligand-binding pockets

Table 8 gives the Top-k hit rates on the 43 kinases with candidates built by mean-shift, Table 9 gives them by stratum and Table 10 compares the sequence-cluster and the domain-cluster folds, with the construction of candidates and the match of Section 2.9. [claim:C764] [evidence:E084,E089,E091]
DeepCoF-MCNN is the model of the analysis; ESM2+Probe+MCNN, the model with group Q alone, was added to the pocket ranking as a comparison once group Q was seen to matter at the residue level, shuffling it having cost the largest part of the gain of the main model in the macro AUPR over clusters (Section 3.2), and it is listed after DeepCoF-MCNN in the tables. [claim:C765] [evidence:E084]
Mean-shift is the grouping of the results of this section; σ and τ were set on the same 43 kinases and 114 reference pockets that are reported, with no held-out set, so the hit rates are not an independent estimate of how well pockets are ranked on other kinases. [claim:C766] [evidence:E084,E089,E091]
On the sequence-cluster split DeepCoF-MCNN placed a reference pocket among its three best candidates for 0.326 ± 0.047 of the 43 kinases and ESM2+Probe+MCNN for 0.202 ± 0.059, against 0.209 for P2Rank and 0.233 and 0.279 for the probe-only baselines without and with ADP (Table 8). [claim:C767] [evidence:E084,E091]

**Table 8. Top-k pocket hit rate on 43 kinases with 114 reference pockets, with candidates of the methods that score residues built by mean-shift (σ = 4 Å, τ = 0.3) (one run for the methods not trained here, or mean ± standard deviation over three training seeds for DeepCoF-MCNN and the added comparison ESM2+Probe+MCNN, which were trained on the sequence-cluster folds; the domain-cluster folds are in Table 10; the interval is the 95% percentile interval of a bootstrap over the sequence clusters of the 43 kinases, 1,000 resamples, and the difference is DeepCoF-MCNN minus the method on the same resamples; candidates per kinase is the mean number built by mean-shift)**

| Method | Runs | Top-1 | Top-3 | Top-5 | Top-10 | Top-3, 95% interval | Top-3, DeepCoF-MCNN minus method (95% interval) | Candidates per kinase |
|---|---:|---|---|---|---|---|---|---|
| P2Rank | 1 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081 to 0.313 | 0.116 (−0.027 to 0.250) | 9.98 |
| Probe-only, fragments alone (c0) | 1 | 0.186 | 0.233 | 0.233 | 0.233 | 0.086 to 0.357 | 0.093 (−0.029 to 0.228) | 1.67 |
| Probe-only, with ADP (c1) | 1 | 0.186 | 0.279 | 0.279 | 0.279 | 0.135 to 0.400 | 0.047 (−0.064 to 0.152) | 2.42 |
| DeepCoF-MCNN | 3 | 0.178 ± 0.027 | 0.326 ± 0.047 | 0.395 ± 0.023 | 0.403 ± 0.013 | 0.198 to 0.429 | – | 5.36 |
| ESM2+Probe+MCNN | 3 | 0.093 ± 0.023 | 0.202 ± 0.059 | 0.310 ± 0.088 | 0.326 ± 0.081 | 0.086 to 0.293 | 0.124 (0.038 to 0.200) | 5.02 |

In Table 8 P2Rank offered 9.98 candidates per kinase, and its hit rate rose from 0.070 at Top-1 to 0.209 at Top-3, 0.256 at Top-5 and 0.372 at Top-10; the overlap of its training data with these proteins was not analysed, and it was run on the structures predicted by Boltz-2, the structures from which the candidates of the other methods are also built, whereas on the experimental structure 4J8N of AURKA its hit moved from Top-10 to Top-3 (Supplementary Table S4), so its hit rates here may be lower than on experimental structures. [claim:C768] [evidence:E084]
Mean-shift offered 5.36 candidates per kinase for DeepCoF-MCNN and 5.02 for ESM2+Probe+MCNN on the sequence-cluster folds, against 9.98 for P2Rank, so that the Top-5 and Top-10 hit rates of the two models are close to their Top-3 hit rates. [claim:C769] [evidence:E091,E092]
When the number of candidates offered is counted (the mean over kinases of the smaller of k and the number of candidates of the kinase), P2Rank offered 4.86 candidates at Top-5 and hit 0.256, against 4.64 and 0.395 for DeepCoF-MCNN, and at Top-10 P2Rank offered 8.09 candidates and hit 0.372, against 5.36 and 0.403 for DeepCoF-MCNN; the Top-10 of P2Rank thus uses about 3 more candidates per kinase than DeepCoF-MCNN. [claim:C770] [evidence:E091,E092]
At Top-1 and Top-3 the hit rates of DeepCoF-MCNN were 0.178 ± 0.027 and 0.326 ± 0.047 and those of ESM2+Probe+MCNN 0.093 ± 0.023 and 0.202 ± 0.059. [claim:C771] [evidence:E084,E091]
Mean-shift depended on the width σ: the Top-10 of DeepCoF-MCNN with τ = 0.3 was 0.403 at σ = 4 Å and 0.318 and 0.178 at 5 and 6 Å, and the hard assignment changed the Top-3 of the two models in opposite directions (Supplementary Table S5). [claim:C772] [evidence:E091]
With τ = 0.3, 5.7% of the residues used by mean-shift belonged to two or more candidates, against 9.2% (88 of 955) of the residues of the reference pockets. [claim:C773] [evidence:E091]
All intervals in this section are 95% percentile intervals of one cluster bootstrap (the clusters of the kinases are resampled with replacement, 1,000 times, seed 2026, the same resamples for every method; for a model trained with three seeds the hit rate is computed per seed and averaged within each resample), and a difference is taken on the same resamples; they describe the sampling of the 43 kinases that were seen, not the choice of σ and τ made on these kinases. [claim:C774] [evidence:E091,E092]
At Top-3 the 95% intervals were 0.198 to 0.429 for DeepCoF-MCNN, 0.081 to 0.313 for P2Rank, 0.086 to 0.357 for the probe-only baseline with the fragments alone and 0.135 to 0.400 for that with ADP, so the Top-3 value of DeepCoF-MCNN, 0.326, lies inside the intervals of the probe-only baselines and above the upper end of that of P2Rank (0.313) by 0.013, which is about half of the 0.023 of one kinase of 43; no test is run, and one of the three seeds (0.279) is below that end. [claim:C775] [evidence:E084,E091,E092]
The difference of Top-3 between DeepCoF-MCNN and the other methods was 0.116 (−0.027 to 0.250) against P2Rank, 0.093 (−0.029 to 0.228) and 0.047 (−0.064 to 0.152) against the probe-only baselines without and with ADP, and 0.124 (0.038 to 0.200) against ESM2+Probe+MCNN. [claim:C776] [evidence:E091,E092]
The three seeds of DeepCoF-MCNN gave Top-3 hit rates of 0.279, 0.372 and 0.326 and those of ESM2+Probe+MCNN 0.256, 0.209 and 0.140, ranges of 0.093 and 0.116 that are of the size of the difference of 0.124 between the means of the two models. [claim:C777] [evidence:E084,E091]
The three highest-ranked candidates matched 10 of the 114 reference pockets for P2Rank, 11 and 12 for the probe-only baseline with the fragments alone and with ADP, and on the sequence-cluster split 16.7 for DeepCoF-MCNN and 10.0 for ESM2+Probe+MCNN (Supplementary Table S3). [claim:C778] [evidence:E084,E091]
The strata of Section 2.9 place a reference pocket by its distance from the core of the ATP pocket, the smallest distance between heavy atoms of the two: T1 is a pocket that shares residues with the core or lies less than 5 Å from it, T2 a pocket 5 Å to less than 10 Å from it, and T3 a pocket 10 Å or more from it, and a pocket with at least half of its residues in the core (stratum T0) is not counted. [claim:C779] [evidence:E070]
In the stratum T1, with 31 kinases, the Top-3 hit rate on the sequence-cluster split was 0.387 for DeepCoF-MCNN and 0.215 for ESM2+Probe+MCNN, against 0.129 for P2Rank and, for the probe-only baselines, 0.161 without ADP and 0.258 with it, and in T2, with 17 kinases, 0.098 for DeepCoF-MCNN and 0.078 for ESM2+Probe+MCNN, against 0.118 for P2Rank and 0.118 and 0.176 for the baselines. [claim:C780] [evidence:E091]
In the stratum T3, with 14 kinases, DeepCoF-MCNN matched a reference pocket of 0.095 of the kinases (3, 0 and 1 kinases in the three seeds) and ESM2+Probe+MCNN of 0.048, against 0.214 for P2Rank (3 kinases) and, for the probe-only baseline with the fragments alone, 0.286, and 0.071 for that with ADP. [claim:C781] [evidence:E084,E091]
The 95% intervals of the Top-3 hit rate of DeepCoF-MCNN were 0.260 to 0.520 in T1, 0.000 to 0.191 in T2 and 0.000 to 0.154 in T3; in T1 its difference was 0.258 (0.123 to 0.404) against P2Rank, 0.226 (0.111 to 0.389) and 0.129 (0.020 to 0.286) against the probe-only baselines without and with ADP, and 0.172 (0.073 to 0.286) against ESM2+Probe+MCNN, and in T2 and T3 the intervals of all these differences include zero or end at zero. [claim:C782] [evidence:E091,E092]
Table 10 compares the two splits for the two models that were trained on both; P2Rank and the probe-only baselines are not trained, so the split does not apply to them. [claim:C783] [evidence:E084,E091]

**Table 9. Top-3 and Top-10 pocket hit rates by distance stratum, with candidates built by mean-shift: T1 (pocket sharing residues with the ATP core or less than 5 Å from it; 58 reference pockets, 31 kinases), T2 (5 Å to less than 10 Å; 23, 17) and T3 (10 Å or more; 33, 14) (one run, or mean over three training seeds)**

| Method | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---|---|---|---|---|
| P2Rank | 0.129 | 0.118 | 0.214 | 0.258 | 0.235 | 0.286 |
| Probe-only, fragments alone (c0) | 0.161 | 0.118 | 0.286 | 0.161 | 0.118 | 0.286 |
| Probe-only, with ADP (c1) | 0.258 | 0.176 | 0.071 | 0.258 | 0.176 | 0.071 |
| DeepCoF-MCNN | 0.387 | 0.098 | 0.095 | 0.473 | 0.157 | 0.119 |
| ESM2+Probe+MCNN | 0.215 | 0.078 | 0.048 | 0.301 | 0.216 | 0.095 |

**Table 10. DeepCoF-MCNN and ESM2+Probe+MCNN trained on the sequence-cluster folds and on the domain-cluster folds, 43 kinases, with candidates built by mean-shift: Top-1, Top-3, Top-5 and Top-10 and Top-3 by stratum (mean ± standard deviation over three training seeds; the interval is the 95% percentile interval of the Top-3 of a bootstrap over the clusters of the 43 kinases)**

| Method | Folds | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | Top-3, 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | sequence clusters | 0.178 ± 0.027 | 0.326 ± 0.047 | 0.395 ± 0.023 | 0.403 ± 0.013 | 0.387 ± 0.085 | 0.098 ± 0.034 | 0.095 ± 0.109 | 0.198 to 0.429 |
| DeepCoF-MCNN | domain clusters | 0.132 ± 0.013 | 0.264 ± 0.048 | 0.318 ± 0.075 | 0.333 ± 0.088 | 0.312 ± 0.081 | 0.059 ± 0.000 | 0.048 ± 0.041 | 0.126 to 0.374 |
| ESM2+Probe+MCNN | sequence clusters | 0.093 ± 0.023 | 0.202 ± 0.059 | 0.310 ± 0.088 | 0.326 ± 0.081 | 0.215 ± 0.049 | 0.078 ± 0.034 | 0.048 ± 0.041 | 0.086 to 0.293 |
| ESM2+Probe+MCNN | domain clusters | 0.171 ± 0.013 | 0.240 ± 0.027 | 0.333 ± 0.036 | 0.372 ± 0.040 | 0.247 ± 0.049 | 0.157 ± 0.068 | 0.095 ± 0.041 | 0.094 to 0.360 |

The Top-3 hit rate of DeepCoF-MCNN was 0.264 ± 0.048 on the domain-cluster folds against 0.326 ± 0.047 on the sequence-cluster folds, and that of ESM2+Probe+MCNN 0.240 ± 0.027 against 0.202 ± 0.059. [claim:C784] [evidence:E084,E091]
At Top-10 the values were 0.333 ± 0.088 against 0.403 ± 0.013 for DeepCoF-MCNN and 0.372 ± 0.040 against 0.326 ± 0.081 for ESM2+Probe+MCNN. [claim:C785] [evidence:E084,E091]
On the domain-cluster folds the 95% intervals of the Top-3 hit rate were 0.126 to 0.374 for DeepCoF-MCNN and 0.094 to 0.360 for ESM2+Probe+MCNN, and the difference between the two was 0.023 (−0.049 to 0.114), against 0.124 (0.038 to 0.200) on the sequence-cluster folds. [claim:C786] [evidence:E091,E092]
The four residue measures were also computed on the domain-cluster folds, with ESM2+MCNN trained on these folds for this purpose (three seeds, same recipe). The macro AUPR over clusters was 0.1092 ± 0.0056 for ESM2+MCNN, 0.1481 ± 0.0069 for ESM2+Probe+MCNN and 0.1426 ± 0.0023 for DeepCoF-MCNN, against a random level of 0.0692 on these clusters, and the AUROC 0.6215 ± 0.0220, 0.6872 ± 0.0097 and 0.7304 ± 0.0072. DeepCoF-MCNN was above ESM2+MCNN by 0.033 (0.014 to 0.058) in the macro AUPR over clusters and by 0.109 (0.067 to 0.161) in the AUROC, and it did not differ from ESM2+Probe+MCNN in the macro AUPR over clusters (−0.006, −0.025 to 0.010), while its AUROC was above that of ESM2+Probe+MCNN by 0.043 (0.0001 to 0.076). [claim:C787] [evidence:E092]
In the stratum T3 the Top-3 hit rate was 0.048 and 0.095 on the domain-cluster folds against 0.095 and 0.048 on the sequence-cluster folds. [claim:C788] [evidence:E084,E091]
The change of split therefore did not move the hit rates of the two models in one direction, and no test is run. [claim:C789] [evidence:E084,E091]
Group Q is built in two conditions, with the fragment alone and with ADP, and the condition with ADP, like the probe-only baseline with ADP, assumes that the ADP occupies the ATP pocket, so this was checked with the rule of Section 2.4. The condition with ADP did largely what it was meant to do: in the probe runs of the 44 proteins the ADP occupied the ATP core in 124 of the 132 runs (123 of 129 for the 43 kinases of the pocket analysis), in 126 at a share of 0.3 and in 108 at 0.7, with a median share of 0.93 and a median coverage of the core of 0.74, and in 41 of the 44 proteins it did so with at least two of the three fragments. [claim:C556] [evidence:E077]
The eight runs below a share of 0.5 lie in four proteins, with the UniProt accessions O60674, Q8NB16, Q9UK32 and Q9HCP0. [claim:C557] [evidence:E077]
The ADP did not keep the fragments away from its neighbourhood: a fragment came within 4.0 Å of the ADP in 150 of the 396 samples and in at least one sample of 74 of the 132 runs, and the contact of the fragment with the ATP core was lower with ADP than without it in 89 of the 132 pairs, by a median of 0.11 (Supplementary Tables S2A and S2B and Figure S9). [claim:C558] [evidence:E077]
The ATP pocket is therefore occupied in most runs of the condition with ADP but not blocked, and the probe-only baseline with ADP is read as a baseline with that pocket largely occupied. [claim:C559] [evidence:E077]

### 3.5 Reproducibility controls and scores of the second-pocket residues in Aurora kinase A

The out-of-fold scores of the run that scores the forms were equal, file for file, to those of the earlier run of the same seed, in all three seeds. [claim:C233] [evidence:E042]
The features of the wild type run again through the whole chain were identical to the stored features of AURKA, with a largest absolute difference of zero in the ESM-2 embedding, in group G, in group Q and in the two arrays of group S. [claim:C234] [evidence:E042]
The scores of the wild type run again differed from the stored scores by less than the 10<sup>-6</sup> that the report prints, and the Jaccard index of the k highest scores was 1.000 at k = 10, 15, 20, 30 and 50, in each of the three seeds. [claim:C235] [evidence:E042]
The chain gave the same features and the same scores when it was run again with the same settings and seed, so a difference below comes from a substitution or from the training seed and not from the chain. [claim:C236] [evidence:E042]
Table 11 gives, for each of the three seeds, the number of residues of the second pocket among the k highest scores of the wild type and the average precision of the 258 scored residues for the second pocket. [claim:C790] [evidence:E085]

**Table 11. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA (258 scored residues) and average precision of the second pocket, for the main model and for ESM2+Probe+MCNN, by training seed**

| Model | Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision |
|---|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 2026 | 4 | 6 | 7 | 7 | 7 | 0.341 |
| DeepCoF-MCNN | 2027 | 4 | 5 | 6 | 6 | 7 | 0.358 |
| DeepCoF-MCNN | 2028 | 6 | 6 | 6 | 6 | 8 | 0.355 |
| ESM2+Probe+MCNN | 2026 | 4 | 4 | 4 | 7 | 8 | 0.223 |
| ESM2+Probe+MCNN | 2027 | 4 | 6 | 8 | 8 | 9 | 0.371 |
| ESM2+Probe+MCNN | 2028 | 2 | 2 | 3 | 3 | 5 | 0.132 |

In Table 11 each row is one model and one training seed, and the column k gives the number of the 14 residues of the second pocket that are among the k residues with the highest scores of the 258 scored residues of the wild type of AURKA. [claim:C791] [evidence:E085]
The number expected by chance in a column is 14 × k / 258, and the average precision is the area under the precision–recall curve of the ranking of the 258 residues, with the 14 residues of the second pocket as the positive ones and 14 / 258 = 0.054 as the random level. [claim:C792] [evidence:E085]
A count above the number expected by chance means that the model puts more residues of the second pocket among its highest scores than a ranking at random would, and all five values of k are reported so that none is chosen after the scores are seen. [claim:C793] [evidence:E085]
The 10 highest scores of DeepCoF-MCNN held 4, 4 and 6 residues of the second pocket in seeds 2026, 2027 and 2028, and the 50 highest held 7, 7 and 8; the numbers expected by chance are 0.54, 0.81, 1.09, 1.63 and 2.71 at k = 10, 15, 20, 30 and 50. [claim:C794] [evidence:E085]
The average precision of the second pocket was 0.341, 0.358 and 0.355 over the three seeds, which is 6.3 to 6.6 times the random level of 0.054. [claim:C795] [evidence:E085]
ESM2+Probe+MCNN held 4, 4 and 2 residues of the second pocket among the 10 highest scores and had an average precision between 0.132 and 0.371, above the main model in one seed (0.371 against 0.358) and below it in the other two. [claim:C796] [evidence:E085]
At k = 20 the second pocket held 0 or 1 residue for ESM2+MLP, ESM2+MCNN and ESM2+Geometry+MCNN in every seed, 1 to 4 for ESM2+Pairformer+MCNN, and none for LBS-pLM and P2Rank at any k. [claim:C797] [evidence:E085]
Table 12 gives, for each seed and each k, how many of the k highest scores are positive residues of the label of this study and the two numbers expected by chance that follow from it. [claim:C798] [evidence:E085]

**Table 12. Positive residues of the label among the k highest scores of the wild type of AURKA, and the residues of the second pocket expected by chance under two nulls, by training seed**

| Seed | k | Residues of the second pocket | Positive residues among the top k | Expected over the 258 scored residues | Expected over the 54 positive residues |
|---|---:|---:|---:|---:|---:|
| 2026 | 10 | 4 | 10 | 0.54 | 2.59 |
| 2026 | 20 | 7 | 15 | 1.09 | 3.89 |
| 2026 | 50 | 7 | 27 | 2.71 | 7.00 |
| 2027 | 10 | 4 | 10 | 0.54 | 2.59 |
| 2027 | 20 | 6 | 18 | 1.09 | 4.67 |
| 2027 | 50 | 7 | 28 | 2.71 | 7.26 |
| 2028 | 10 | 6 | 10 | 0.54 | 2.59 |
| 2028 | 20 | 6 | 16 | 1.09 | 4.15 |
| 2028 | 50 | 8 | 29 | 2.71 | 7.52 |

In Table 12 the last column is the number of residues of the second pocket expected among the positive residues that the k highest scores hold, that is the count of the fourth column multiplied by 14 / 54, and k = 15 and k = 30 are left out of the table only for its width and are in the result file. [claim:C799] [evidence:E085]
The counts of the second pocket were above the first number at k = 10, 20 and 50 in all three seeds, and above the second number at k = 10 and 20 in all three seeds (4, 4 and 6 against 2.59, and 7, 6 and 6 against 3.89 to 4.67), whereas at k = 50 one seed was above it (8 against 7.52), one equal (7 against 7.00) and one below (7 against 7.26). [claim:C800] [evidence:E085]
All 10 highest scores were positive residues of the label in every seed, and the 50 highest held 27, 28 and 29 of them, so the stricter number, 14 k / 54, which would hold if all k highest scores were positive residues, is 2.59 at k = 10 and 12.96 at k = 50 and is not the one the data support. [claim:C801] [evidence:E085]
The area under the ROC curve of the 11 residues that belong to the second pocket only against the 53 residues that belong to the ATP pocket only (the 3 shared residues are left out) was 0.539, 0.624 and 0.557 in the seeds 2026, 2027 and 2028, close to the 0.5 of no preference, so with 11 and 53 residues the scores of DeepCoF-MCNN do not show that it ranks the second pocket above the ATP pocket. [claim:C802] [evidence:E085]
The wild type can also be read at the pocket level with the rules of the pocket analysis; Supplementary Table S1 gives every method and seed on the sequence-cluster split, with mean-shift. [claim:C803] [evidence:E085,E084]
P2Rank offered nine candidates, none of which shares a residue with the second pocket. [claim:C804] [evidence:E085]
With mean-shift ESM2+Probe+MCNN offered 3, 4 and 3 candidates in the three seeds; the first candidate was matched to pocket 3, another reference pocket, in the seeds 2026 and 2027 (Jaccard index 0.50) and the second candidate in 2028 (0.40), a later candidate was matched to pocket 5 in 2026 and 2027, and the highest Jaccard index of a candidate with the second pocket was 0.20, 0.20 and 0.14, so that no candidate of this model was matched to the second pocket. [claim:C805] [evidence:E085,E084]
DeepCoF-MCNN offered 4, 5 and 4 candidates; the first was matched to pocket 3 in the seeds 2026 and 2027 (0.40 and 0.50) and to the second pocket in 2028 (0.33), and the highest Jaccard index of a candidate with the second pocket was 0.26, 0.14 and 0.33. [claim:C806] [evidence:E085,E084]
Of the probe-only baselines, the one with the fragments alone offered two candidates, the first matched to the second pocket (0.33), and the one with ADP offered two, the first matched to pocket 3 (0.40) and reaching the second pocket at 0.26, above the threshold of 0.25, but counted for pocket 3 only. [claim:C807] [evidence:E085,E084]
The second pocket and pocket 3 both lie in stratum T1, next to the ATP site (the second pocket shares no residue with the ATP core and comes as close as 3.6 Å to it), and a candidate is counted for one reference pocket only, so a candidate that overlaps both is counted for one of them; with mean-shift the second pocket was reached at Top-1 by one of three seeds of DeepCoF-MCNN and by the fragment contacts alone, which does not show that the model favours it, and one protein does not rank the methods. [claim:C808] [evidence:E085,E035]
On the experimental structure 4J8N of AURKA, used in place of the structure predicted by Boltz-2 for this one kinase, no method lost a hit at any k with mean-shift (Supplementary Table S4). [claim:C809] [evidence:E090,E091]
P2Rank, whose pockets are found by its own program, matched a reference pocket at Top-3, Top-5 and Top-10 and no longer only at Top-10, with a Jaccard index of 0.60 at rank 2 after the removal of the ATP pocket, and ESM2+Probe+MCNN matched at Top-1 in 3 of its 3 seeds instead of 2 of 3. [claim:C810] [evidence:E090]
DeepCoF-MCNN and the two probe-only baselines already matched at Top-1 on the structure of Boltz-2 with mean-shift (DeepCoF-MCNN in 3 of 3 seeds), so the check leaves them no room to gain. [claim:C811] [evidence:E090]
Each cell is a hit or a miss for one kinase, and the structure is the T287D form at a resolution of 3.135 Å, so the check shows that the result for AURKA does not depend on the structure that Boltz-2 predicts and does not test the 43 kinases. [claim:C812] [evidence:E090]

Figure 3 shows the six reference pockets of AURKA and the three highest-ranked candidate pockets of DeepCoF-MCNN (seed 2026) and of P2Rank on the structure that Boltz-2 predicted without a ligand, and Table S1 gives the candidates of every method and seed. [claim:C813] [evidence:E085,E089]

![Figure 3](figures/figure3_aurka_structure3d.png)

**Figure 3. Reference pockets of Aurora kinase A (AURKA) and the candidate pockets of DeepCoF-MCNN and P2Rank on the Boltz-2 apo structure.** All panels show Aurora kinase A (AURKA, UniProt O14965, human), the case study of Section 3.5. Each sphere is the C-alpha of one residue on the C-alpha trace of the apo structure that Boltz-2 predicted for Aurora kinase A; residues 1 to 115, which have no label, are not drawn. All panels use the same view. (A) The six reference pockets, numbered 2 to 7 as in Table S1 (pocket 6 is tier T2, the others tier T1); a residue that belongs to two pockets carries a small inner dot in the colour of the second pocket. Grey spheres are residues of the ATP pocket that belong to no reference pocket. (B) The three highest-ranked candidate pockets of DeepCoF-MCNN, seed 2026. (C) The three highest-ranked candidate pockets of P2Rank. A candidate is a group of residues built from the residue scores by mean-shift (σ = 4 Å, τ = 0.3) after the candidate that best matches the ATP core, if one reaches a Jaccard index of 0.25 with it, was removed (Section 2.9); its rank is the number in the white circle, and rank 1, 2 and 3 are drawn with a solid, a dashed and a dotted ring around its residues. Light grey spheres are candidate residues that belong to no reference pocket. The line under panels B and C reads, for ranks 1 to 3, "rank: pocket Jaccard", where "pocket" is the reference pocket the candidate is counted for (a candidate is counted for a reference pocket when its Jaccard index with that pocket is at least 0.25, unknown residues removed from both sets), and "Jaccard" is that index; a dash means that the candidate reaches 0.25 with no reference pocket. "Later" gives the first candidate beyond rank 3 that is counted for a reference pocket, with its rank (P2Rank: rank 7, pocket 6, Jaccard 0.30). For example, "1: p3 0.40" means that the top candidate is counted for pocket 3 with a Jaccard index of 0.40. DeepCoF-MCNN seed 2026 is the first of the three seeds and the reference seed of the other AURKA analyses; it was not chosen for its result, and the other two seeds are in Table S1. The co-folding control (Table 13) places a decoy ligand in the second pocket as well, so this figure does not show a binding mechanism. LBS-pLM is not drawn because its candidate pockets were not built in the pocket analysis. [claim:C814] [evidence:E085,E089]

### 3.6 Effect of substitutions in the mutant forms and co-folding of seven ligands with AURKA

In seed 2026, the reference, the median Jaccard index between the k highest scores of a mutant form and of the wild type was 0.818, 0.765, 0.905, 0.818 and 0.869 at k = 10, 15, 20, 30 and 50, against 0.500, 0.539, 0.379, 0.446 and 0.482 between the wild types of different seeds (Figure S10 shows the 16 forms). [claim:C815] [evidence:E085]
The declared condition, that the first median is at least the second, was met at all five values of k with each of the three seeds as the reference, which is 15 of 15 comparisons for the 16 forms. [claim:C816] [evidence:E085]
For the 16 mutant forms in seed 2026, the Jaccard index with the wild type ranged from 0.54 to 1.00 at k = 10, from 0.82 to 1.00 at k = 20 and from 0.72 to 0.92 at k = 50, and the 20 highest scores held 6 to 8 residues of the second pocket (7 for the wild type). [claim:C817] [evidence:E085]
The form with seven substitutions is the only form with a substituted residue in the second pocket (position 203), so the forms do not allow a comparison of substitutions inside and outside the pocket. [claim:C818] [evidence:E085,E035]
Meeting the condition shows that a substitution moves the highest scores less than a change of the training seed does, and it does not show that the scores are right: a model that ignored the substitutions would meet it too. [claim:C819] [evidence:E085]
With the group G of every form computed from 4J8N the condition was met in 15 of 15 comparisons, both with the Boltz-2 confidence of each form kept (A) and with a constant in its place (B), and the Jaccard index between the k highest scores of the wild type under A or B and under the Boltz-2 values of G was 0.82 to 1.00 in the three seeds and at the five values of k. [claim:C820] [evidence:E090]
One structure, with Asp at position 287, gives the coordinates of every form, 10 of the 258 scored residues have none, and the groups S and Q still come from Boltz-2, so this is not a run with the structure of each form; since the group G added 0.0058 to the macro AUPR over clusters (the comparison of ESM2+Geometry+MCNN with ESM2+MCNN in Section 3.1), the result is not read as a model that uses experimental structures better. [claim:C821] [evidence:E090,E083]


Table 13 gives, for each ligand and condition, the share of the contact residues of each of the three samples that lies in the second pocket, the interface confidence (ipTM) and whether the declared rule places the ligand in the second pocket, and Figure S11 draws the same numbers. [claim:C247] [evidence:E042,E040]

**Table 13. Placement of seven ligands in the second pocket of AURKA by Boltz-2: share of the contact residues in the second pocket, in the reference pockets 3 to 7 and in the ATP pocket alone, ipTM and the declared rule (three samples, the ligand alone (c0) and with ADP (c1))**

| Ligand | Role | Condition | Share in the second pocket | Share in the reference pockets 3 to 7 | Share in the ATP pocket alone | ipTM | Placed |
|---|---|---|---|---|---|---|---|
| 5DN | positive | c0 | 1.00, 0.83, 0.83 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.973, 0.968, 0.970 | yes |
| 5DN | positive | c1 | 0.82, 0.91, 1.00 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.971, 0.968, 0.972 | yes |
| T4O | positive | c0 | 0.00, 0.00, 0.00 | 0.12, 0.00, 0.00 | 1.00, 0.87, 0.79 | 0.771, 0.791, 0.654 | no |
| T4O | positive | c1 | 0.83, 0.83, 0.83 | 0.00, 0.08, 0.00 | 0.00, 0.08, 0.08 | 0.951, 0.947, 0.953 | yes |
| JRW | positive | c0 | 0.00, 1.00, 0.57 | 0.17, 0.00, 0.00 | 1.00, 0.00, 0.00 | 0.779, 0.704, 0.735 | yes |
| JRW | positive | c1 | 0.83, 1.00, 0.90 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.945, 0.952, 0.946 | yes |
| A6H | positive | c0 | 0.00, 0.00, 0.00 | 0.17, 0.00, 0.00 | 1.00, 1.00, 0.90 | 0.881, 0.877, 0.850 | no |
| A6H | positive | c1 | 1.00, 0.80, 0.91 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.935, 0.934, 0.931 | yes |
| A5W | positive | c0 | 1.00, 1.00, 0.91 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.908, 0.909, 0.878 | yes |
| A5W | positive | c1 | 0.77, 1.00, 1.00 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.950, 0.926, 0.954 | yes |
| VX6 | negative (ATP cleft) | c0 | 0.00, 0.00, 0.00 | 0.09, 0.05, 0.06 | 0.96, 0.89, 1.00 | 0.973, 0.975, 0.974 | no |
| VX6 | negative (ATP cleft) | c1 | 0.00, 0.00, 0.00 | 0.06, 0.06, 0.11 | 1.00, 1.00, 0.84 | 0.888, 0.749, 0.795 | no |
| IBP | negative (decoy) | c0 | 0.88, 0.88, 0.67 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.885, 0.876, 0.851 | yes |
| IBP | negative (decoy) | c1 | 0.89, 0.82, 0.89 | 0.00, 0.00, 0.00 | 0.00, 0.00, 0.00 | 0.955, 0.941, 0.926 | yes |

In Table 13 each row is one ligand in one condition: c0 is the ligand alone, and c1 is the ligand together with ADP, which Boltz-2 places without any constraint. [claim:C343] [evidence:E042,E040]
The three numbers of a cell are the three samples of Boltz-2: the share of the contact residues of the ligand (heavy atoms within 4.0 Å) that lie in the 14 residues of the second pocket, and the interface confidence of the sample (ipTM). [claim:C344] [evidence:E042,E040]
The column Placed applies the rule of the Methods, a share of at least 0.5 in at least two of the three samples, so a sample with no contact residue in the second pocket does not prevent a ligand from being placed when the other two samples pass; the rule was declared for the ligand alone, and the rows with ADP are given for reference. [claim:C345] [evidence:E042,E040]
Five of the ligands occupy the second pocket in crystal structures, tozasertib is a ligand of the ATP pocket and ibuprofen is a decoy that is not known to bind AURKA. [claim:C346] [evidence:E042,E040]
Given alone, 3 of the 5 ligands of the second pocket (5DN, JRW and A5W) were placed in it, and the other two (T4O and A6H) had no contact residue in the second pocket in any of the three samples. [claim:C248] [evidence:E042,E040]
JRW was placed by two of its three samples, and the other sample had no contact residue in the second pocket. [claim:C249] [evidence:E042,E040]
Together with ADP, all 5 ligands of the second pocket were placed in it, with shares between 0.77 and 1.00. [claim:C250] [evidence:E042,E040]
In the 21 samples of the seven ligands with ADP, the ADP occupied the ATP core in 19; in the other two, both of tozasertib, a ligand of the ATP cleft, the ADP lay 18.8 and 21.1 Å from the ligand, and a ligand came within 4.0 Å of the ADP in one sample only (tozasertib, 3.2 Å), so the ADP sat in the ATP pocket in every sample of the five ligands of the second pocket and of ibuprofen. [claim:C560] [evidence:E077]
Tozasertib, a ligand of the ATP pocket, was not placed in the second pocket in either condition, and none of its contact residues lay in the second pocket. [claim:C251] [evidence:E042,E040]
Ibuprofen was placed in the second pocket in both conditions, with shares of 0.67 to 0.89 and an ipTM of 0.851 to 0.955, within the range of the ligands of the second pocket (0.654 to 0.973). [claim:C252] [evidence:E042,E040]
A negative ligand entered the second pocket, so the check does not separate a ligand known to bind the second pocket from this decoy, which is not known to bind AURKA and was not tested for it. [claim:C253] [evidence:E042,E040]
The two columns that follow the share in the second pocket were added after the first reading, because the second pocket alone is too narrow a target: they give the share of the contact residues in the five other reference pockets of AURKA of the pocket analysis (pockets 3 to 7 of Table S1 and Figure 3, without the residues that they share with the second pocket) and in the 53 residues of the ATP pocket that are not in the second pocket. [claim:C822] [evidence:E093]
No sample had more than 0.17 of its contact residues in pockets 3 to 7, so no ligand was placed in another reference pocket; with the share in pockets 2 to 7 together in place of the share in the second pocket, the Placed column was also the same in all 14 rows. [claim:C823] [evidence:E093]
The seven samples with no contact residue in the second pocket (the three samples of T4O and of A6H alone, and one sample of JRW alone) had 0.79 to 1.00 of their contact residues in the ATP pocket alone and at most 0.17 in pockets 3 to 7, so the ligands that were not placed in the second pocket sat in the ATP pocket and not in another reference pocket. [claim:C824] [evidence:E093]

### 3.7 Held-out check on six long kinases

Table 14 gives the Top-k hit rates on the six kinases of Section 2.11, with 9 reference pockets. [claim:C825] [evidence:E087]

**Table 14. Hit rates of the pocket ranking on six independent long kinases, with candidates built by mean-shift (Top-1, Top-3 and Top-10), with the number of candidates per kinase (share of the 6 kinases with a reference pocket matched among the top k candidates; mean ± SD over three seeds for DeepCoF-MCNN and ESM2+Probe+MCNN, one value for the other methods)**

| Method | Top-1 | Top-3 | Top-10 | Candidates per kinase |
|---|---:|---:|---:|---:|
| P2Rank | 0.000 | 0.000 | 0.167 | 9.0 |
| Probe-only, fragments alone (c0) | 0.167 | 0.167 | 0.167 | 1.2 |
| Probe-only, with ADP (c1) | 0.000 | 0.167 | 0.167 | 2.3 |
| DeepCoF-MCNN | 0.167 ± 0.000 | 0.167 ± 0.000 | 0.167 ± 0.000 | 5.1 ± 0.8 |
| ESM2+Probe+MCNN | 0.167 ± 0.000 | 0.222 ± 0.096 | 0.222 ± 0.096 | 5.7 ± 0.3 |

The controls were met: the out-of-fold scores of the six runs made again equal the stored scores of the same seeds (largest difference 0), and AURKA run again through the whole chain gave the stored scores of fold 2 (largest difference 0, Jaccard index 1.000 for the 10, 20 and 50 highest scores). [claim:C826] [evidence:E087]
Mean-shift gave 5.7 ± 0.3 candidates per kinase for ESM2+Probe+MCNN and 5.1 ± 0.8 for DeepCoF-MCNN, and no number of candidates was declared for it. [claim:C827] [evidence:E087]
By mean-shift the Top-1 hit rate was 0.167 for the two models in every seed, and the Top-3 and Top-10 hit rates were 0.167 ± 0.000 for DeepCoF-MCNN (one of the six kinases in each seed) and 0.222 ± 0.096 for ESM2+Probe+MCNN (1, 1 and 2 kinases in the seeds 2026, 2027 and 2028), against 0.167 for the probe-only baseline with the fragments alone at all three values of k, 0.167 for the one with ADP at Top-3 and Top-10, and 0.000 for P2Rank at Top-3, whose Top-10 value of 0.167 is one kinase, IGF1R, with its pocket at rank 5. [claim:C828] [evidence:E087]
The matches came from three pockets by mean-shift. [claim:C829] [evidence:E087]
By mean-shift the second pocket of GAK, a pocket of the stratum T1, was matched at rank 1 by DeepCoF-MCNN and by ESM2+Probe+MCNN in all three seeds, by the probe-only baseline with the fragments alone (rank 1) and by the one with ADP (rank 2), and a pocket of ALK of the stratum T1 by ESM2+Probe+MCNN in seed 2028 (rank 3). [claim:C830] [evidence:E087]
No method matched in the Top-3 a pocket of EGFR, IGF1R, BMP2K or CDC42BPB by mean-shift, and P2Rank matched the third pocket of IGF1R at rank 5. [claim:C831] [evidence:E087]
In the stratum T3, with three pockets of EGFR, BMP2K and ALK, every method and every model scored 0.000 at every k, whereas on the 43 kinases the Top-3 hit rate in T3 was 0.048 to 0.286 on the sequence-cluster split. [claim:C832] [evidence:E087]
In the strata T1 and T2 the Top-3 hit rates of DeepCoF-MCNN by mean-shift were 0.250 ± 0.000 (4 reference pockets) and 0.000 ± 0.000 (2 reference pockets), and those of ESM2+Probe+MCNN 0.333 ± 0.144 and 0.000 ± 0.000. [claim:C833] [evidence:E087]
None of the 10 highest scores of any model and seed lay in the 25 positions at either end of a window (0 of 60 in each of the six runs, against 0.089 expected if the position did not matter). [claim:C834] [evidence:E087]
These counts are one or two kinases of six, and the differences between DeepCoF-MCNN and ESM2+Probe+MCNN, between the seeds and between the models and the probe-only baseline are within what one kinase and one seed change, so the test supports no order of the methods. [claim:C835] [evidence:E087]

## 4 Discussion

### 4.1 A labelled set, a split and a sequence-only baseline for the distal ligand-binding label

This study contributes a labelled set for the residues that contact a drug-like ligand of the Kincore class Allosteric on human kinases, with 44 proteins, 25,673 residues, 984 positive and 17,699 negative residues and 6,990 unknown residues that are masked, and a split by sequence cluster into five folds in which every protein is scored by a model that saw neither its cluster in training nor in validation. [claim:C836] [evidence:E082]
The label is the set of residues at which a drug-like molecule was seen in a crystal, so the set measures where molecules sit and not where a drug binds [1]. [claim:C837] [evidence:E082,E019]
Of the 25,673 residues, 6,555 were not resolved in any usable structure and 435 more were masked because of a ligand that is not drug-like or a molecule without a Kincore label; they stay in the input and have no score in any measure, so the measures say nothing about them. [claim:C838] [evidence:E082]
On this set a frozen protein language model with a small trained head ranks the residues above the random level: ESM2+MLP had a macro AUPR over clusters of 0.0869 ± 0.0045 against 0.0559, which is 1.6 times the random level, and an AUROC of 0.6627 ± 0.0124 against 0.4998. [claim:C839] [evidence:E083]
Reading the neighbouring residues with the multi-scale block moved the four measures of ESM2+MLP by 0.0001 to 0.0412 in absolute value, each less than the larger standard deviation of the two models over the three seeds, so an effect of that block alone is not shown. [claim:C840] [evidence:E083]

### 4.2 Frozen co-folding features as inputs to a residue-level head

The study contributes a way of giving a co-folding model to a residue-level head without training it: Boltz-2 is run once per protein without any ligand, and three groups of per-residue numbers are stored, the single and pair representations of its trunk (S), the geometry of its predicted apo structure (G) and the contact frequencies of three fixed probe fragments (Q) [11]. [claim:C841] [evidence:E006,E083]
Added to ESM2+MCNN, group S raised the macro AUPR over clusters by 0.0392, group Q by 0.0365 and group G by 0.0058, and the three together by 0.0581, which is less than the sum of the three gains, so the groups overlap in what they carry. [claim:C842] [evidence:E083]
Group Q adds 6,400 parameters to the 124,289 of ESM2+MCNN, 5.1% more, while group S adds 111,938, 90% more, and the two gains are of similar size. [claim:C843] [evidence:E083]
The controls say which part of the gain is information about the protein: shuffling group Q across proteins costs the main model 0.0273 of its 0.0581 over ESM2+MCNN in the macro AUPR over clusters, shuffling group S costs 0.0173, shuffling group G costs nothing, and shuffling the three costs all of it. [claim:C844] [evidence:E083]
The two measures that count the proteins and the pooled measures do not agree for group Q: ESM2+Probe+MCNN had the second highest macro AUPR over proteins but the lowest AUROC of the six models (0.5663 ± 0.0565), and why the contact frequencies of the probe fragments raise the precision at the top of the ranking and not the pooled ranking of all residues was not tested. [claim:C845] [evidence:E083]
The main model was named in the design of the study, before any model was trained, and it is kept: in Table 4 it has the highest value in four of the five columns and ESM2+Pairformer+MCNN is above it in the AUROC, so the choice is not contradicted by the test scores, but its macro AUPR over clusters is the highest of the 19 settings of the multi-scale block and is read as the best of those settings. [claim:C846] [evidence:E083]

### 4.3 The width of the multi-scale block and the choice of its windows

The study also contributes a measured answer to which part of the multi-scale block matters on this set: the width of the block separates the settings and the windows do much less, and the setting that the rule selects does not do better than the default on the test scores (Section 3.1). [claim:C847] [evidence:E083,E038]

### 4.4 Performance relative to published models

Two published predictors of ligand-binding residues were run as they are on the same proteins and scored with the same code, which places the models of this study next to the tools a reader would otherwise use: in the residue-level measures, LBS-pLM and P2Rank were above the random level and below DeepCoF-MCNN in every measure, on the 44 proteins and on the 14 proteins that are in none of the lists of the LBS-pLM repository. [claim:C848] [evidence:E083,E044]
On the 44 proteins the macro AUPR over clusters was 0.0708 for LBS-pLM and 0.0781 for P2Rank against 0.1455 ± 0.0083 for DeepCoF-MCNN, and the AUROC was 0.6403 for LBS-pLM and 0.5867 for P2Rank against 0.6776 ± 0.0415. [claim:C849] [evidence:E083]
These numbers do not say that the published models are weak at the task they were built for: neither was trained for this label, each has one run, the scores of LBS-pLM are not out of fold for 30 of the 44 proteins, and the 14 proteins were matched by accession only, so relatives of a listed protein remain among them. [claim:C850] [evidence:E044,E083]
The scores of the studies described in the Introduction were obtained on another data set and are not compared with the scores of this study [4,5]. [claim:C851] [evidence:E008,E009]

### 4.5 Ranking distal ligand-binding pockets

With the ATP candidate set aside, every method missed the reference pockets in most kinases: on the sequence-cluster split the highest Top-3 hit rate was that of DeepCoF-MCNN, 0.326 ± 0.047, against 0.209 for P2Rank and 0.279 for the probe-only baseline with ADP, and the 95% intervals of the baselines include the value of DeepCoF-MCNN with one exception, that of P2Rank. [claim:C852] [evidence:E084,E091]
By stratum, the Top-3 hit rate of DeepCoF-MCNN was 0.387 for the pockets that share residues with the core of the ATP pocket or lie less than 5 Å from it (stratum T1, 31 kinases), against 0.129 for P2Rank, but 0.098 and 0.095 for the pockets 5 Å to less than 10 Å and 10 Å or more from the core (strata T2 and T3, 17 and 14 kinases), against 0.118 and 0.214 for P2Rank, so its advantage lies in the pockets next to the ATP site and not in the distal ones, and the stratum T3 rests on 14 kinases, each of which counts 0.071. [claim:C853] [evidence:E091]
The two trained models did not clearly rank above the probe contact frequencies, which are also one of their inputs: DeepCoF-MCNN was above both probe-only baselines at Top-3 and ESM2+Probe+MCNN (0.202 ± 0.059) was below both, and the seeds of the two models differed by 0.093 and 0.116 in Top-3, about the 0.124 between their means. [claim:C854] [evidence:E084,E091]
σ and τ were set on the same 43 kinases and 114 reference pockets that are reported, with no held-out set, so the hit rates are not an independent estimate of how well pockets are ranked on other kinases. [claim:C855] [evidence:E089,E091]
In most probe runs the added ADP sat in the ATP pocket, so the probe-only baseline with ADP is read as a baseline in which that pocket is largely occupied and not blocked, since fragments still came within 4.0 Å of the ADP in 150 of 396 samples. [claim:C856] [evidence:E077]
On six longer kinases that had no link to any protein of the training, the models did not rank above the fragment contacts alone either, but for one kinase in one seed: the Top-3 hit rate by mean-shift was 0.167 for DeepCoF-MCNN and 0.222 ± 0.096 for ESM2+Probe+MCNN, as against 0.167 for both probe-only baselines and 0.000 for P2Rank, which with six kinases and nine reference pockets is one kinase of six and no ranking of the methods, and in the stratum farthest from the ATP site no method matched a pocket. [claim:C857] [evidence:E087]
A residue measure and a pocket measure answer different questions, since a model can rank residues above the random level in pooled measures and still offer few candidate regions per kinase, so the residue-level values of the six models are not read as evidence that a model finds distal pockets. [claim:C858] [evidence:E083,E084]
None of these results shows that a method is ready to propose a distal pocket on a new kinase: a reference pocket is a site where a ligand was observed and not a site shown to regulate the kinase, and a candidate that matches none is not shown to be unable to bind a ligand. [claim:C859] [evidence:E084]

### 4.6 Behaviour of the main model on Aurora kinase A

For Aurora kinase A the study contributes a scoring rule that was written before the scores were read, together with its controls: the whole chain of features and scores was reproduced exactly when the wild type was run again, and the number of residues of the second pocket among the k highest scores was above the number expected by chance among the 258 scored residues at all five values of k in all three seeds, the counts running from 4 of the 14 residues at k = 10 to 8 at k = 50. [claim:C860] [evidence:E085]
Read against the second null, which asks how many residues of the second pocket the positive residues among the k highest scores would hold on their own, the counts are above it at k = 10 and k = 20 in all three seeds but at k = 50 only in one seed (8, 7 and 7 against 7.52, 7.00 and 7.26), so the case shows a modest excess of residues of the second pocket among the highest scores and not the several-fold enrichment that the first null suggests, and the excess is not seen at k = 50. [claim:C861] [evidence:E085]
A substitution moved the 20 highest scores less than a change of the training seed did (median Jaccard index 0.905 against 0.379), which is the declared condition and a low bar, because a model that ignored the substitutions would meet it too. [claim:C862] [evidence:E085]
The check with Boltz-2 was declared with an outcome that could fail it, and it failed: 3 of the 5 ligands of the second pocket were placed in it when given alone, tozasertib was not, and ibuprofen, a decoy, was, so the check is shown not to separate a ligand of the second pocket from this decoy and is reported as such instead of being dropped. [claim:C863] [evidence:E040]
The counts of this part look at the residues of the second pocket only, and the one measure that sets them against the residues of the ATP pocket, the area under the ROC curve of 11 residues of the second pocket against 53 of the ATP pocket, was 0.539, 0.624 and 0.557, so they do not show that the model prefers one pocket to the other, and the 36 crystal structures of the second pocket show that ligands are found at its 14 residues without testing the label, which is made from structures of the same kind. [claim:C864] [evidence:E035,E040]
At the pocket level this protein does not clearly favour the main model: with mean-shift on the sequence-cluster split the first candidate of DeepCoF-MCNN was counted for pocket 3 in two seeds and for the second pocket in the third (Jaccard index 0.33), the candidates of ESM2+Probe+MCNN for pocket 3 in all three seeds and never for the second pocket, the first candidate of the probe-only baseline with the fragments alone for the second pocket as well, and none of the nine candidates of P2Rank shared a residue with it; both pockets lie next to the ATP site, a candidate is counted for one reference pocket only, and one protein does not rank the methods. [claim:C865] [evidence:E085,E084]
With mean-shift a candidate of DeepCoF-MCNN matched a reference pocket of AURKA at Top-1 in each of the three seeds (Supplementary Table S4); these were pocket 3, pocket 3 and the second pocket (Supplementary Table S1). [claim:C866] [evidence:E090,E085]
The pocket results of this protein did not depend on the structure predicted by Boltz-2: on the experimental structure 4J8N, which is the T287D form and has no ligand, no method lost a hit, and the 16 mutant forms met the declared condition in 15 of 15 comparisons with the group G computed from it; this is one kinase and one structure, 10 of the 258 scored residues have no coordinates, and the groups S and Q were not recomputed. [claim:C867] [evidence:E090]

### 4.7 Limitations and further measurements

The scores come from one set of three training seeds, the spread over seeds is a standard deviation, the 95% intervals of the results come from a bootstrap over clusters in which the seeds are averaged inside each resample, so that they describe the sampling of the proteins and kinases that were seen and not the choice of the settings made on them, no test is run, and the test parts of the five folds hold 4 to 13 proteins: fold 1 holds 4 proteins and 31 positive residues, and fold 0 is one cluster of 8 proteins with 451 of the 984 positive residues, so a pooled measure rests on a few proteins. [claim:C868] [evidence:E082,E083]
Group Q, which carries the largest measured part of the gain in the controls, is a Monte Carlo estimate from three Boltz-2 samples, so that a frequency of one fragment takes one of four values, and it was computed once with one Boltz-2 seed and one set of three fragments chosen by hand; a second seed or a second set of fragments was not run, so how much of the result they would change is not bounded here, and the further measurement that would bound it is group Q recomputed with a second Boltz-2 seed on a subset of the proteins. [claim:C869] [evidence:E083,E092]
The spread between seeds is large (the AUROC of the main model is 0.6776 ± 0.0415 and that of ESM2+Probe+MCNN 0.5663 ± 0.0565), training stopped at an early epoch in several runs, and the order of the six models in Table 4 is therefore trusted only for the largest differences. [claim:C870] [evidence:E083]
The clusters separate full-length sequences and not kinase domains, so the scores do not speak for kinases of other families, and the longer proteins of the Kincore table were left out because of the memory and the run time of Boltz-2. [claim:C871] [evidence:E072,E026]
The clusters and the folds were made on a larger set of kinases and kept for the 44 proteins, with the validation parts chosen again, so the folds are not the packing that the 44 proteins alone would give. [claim:C872] [evidence:E082]
Boltz-2 and the labels both come from the Protein Data Bank, so a difference caused by the features of Boltz-2 cannot be separated from memorisation, and the groups were added to the network over neighbouring residues only [11]. [claim:C873] [evidence:E006]
Two pairs of the 44 proteins have catalytic domains of at least 50% identity and lie in different folds of the sequence-cluster split, ABL1 with SRC and KIT with FGFR2, so the model that scored one kinase of such a pair had the other in its training or validation part. [claim:C874] [evidence:E072]
The domain-cluster split, which keeps proteins that share a catalytic domain in the same fold, was compared with the sequence-cluster split in Section 3.4 only, and it did not move the pocket hit rates in one direction; at the residue level DeepCoF-MCNN had a macro AUPR over clusters of 0.1426 ± 0.0023 on the domain-cluster folds against 0.1455 ± 0.0083 on the sequence-cluster folds, and ESM2+MCNN 0.1092 against 0.0874, and since the clusters, the random levels (0.0692 and 0.0559) and the training sets of the two splits differ widely, the difference is not assigned to the pairs of proteins that share a domain. [claim:C875] [evidence:E072,E084,E092]
In the stratum of reference pockets farthest from the ATP core (T3, 14 kinases) DeepCoF-MCNN matched a pocket in 3, 0 and 1 and ESM2+Probe+MCNN in 2, 0 and 0 kinases in the three seeds on the sequence-cluster split with mean-shift (0.095 and 0.048). [claim:C876] [evidence:E084,E091]
The minimum of 4 residues of a candidate was chosen by hand and no other value was tried, so the number of candidates and the hit rates of Table 8 may depend on it. [claim:C877] [evidence:E089,E091]
σ and τ were set on the 43 kinases and the 114 reference pockets that are reported, the grid of the width σ was run on the sequence-cluster split only, and its main setting (σ = 4 Å, τ = 0.3) was applied unchanged to the domain-cluster split. [claim:C878] [evidence:E091]
The structures of the probe runs were not kept, so the ADP was checked from its contact frequencies over three samples and not sample by sample. [claim:C879] [evidence:E077]
The publication behind each ligand was not read to separate distal binding from a demonstrated regulatory role. [claim:C880] [evidence:E019]
The held-out check rests on six kinases and nine reference pockets, seven of which come from one ligand copy, on windows of 560 residues cut from the chain and on the mean of the five fold models instead of out-of-fold scores, so it checks that the results are not tied to the 44 proteins but cannot rank the methods. [claim:C881] [evidence:E087]

The next measurements are the two published models trained for the label of this study with the same folds and the same three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C882] [evidence:E044]

## 5 Conclusion

The main result is at the residue level: on 44 human kinases, with 18,683 scored residues, 984 of which contact a drug-like ligand of the Kincore class Allosteric, and 6,990 masked residues, scored out of fold in five sequence-cluster folds with three training seeds, a frozen protein language model reaches a macro AUPR over clusters of 0.0869 ± 0.0045 with a small trained head (ESM2+MLP) and 0.0874 ± 0.0043 with the network over neighbouring residues (ESM2+MCNN), against 0.0559 for random scores, and adding the three groups of frozen Boltz-2 features to that network raises it to 0.1455 ± 0.0083, the highest value of the 19 settings of the multi-scale block and read as the best of them. [claim:C883] [evidence:E082,E083]
A control that gives each protein the features of another protein returns the main model to the level of ESM2+MCNN, the measurable information being in groups S and Q and not in group G, whose shuffle costs nothing, and permuted labels give the random level, but the scores differ much between training seeds. [claim:C884] [evidence:E083]
Two published predictors of ligand-binding residues, run as they are, stay below the main model on the 44 proteins and on the 14 proteins outside the lists of LBS-pLM, which shows that this label is not already covered by these tools applied as released and not that they are weak at their own task; the AUROC of LBS-pLM (0.6403) is not far below that of the main model (0.6776 ± 0.0415), and a like-for-like comparison needs the two models trained on these folds. [claim:C885] [evidence:E083,E044]

At the pocket level, on 43 kinases with 114 reference pockets and candidates built by mean-shift, the Top-3 hit rate on the sequence-cluster split was 0.326 ± 0.047 for DeepCoF-MCNN and 0.202 ± 0.059 for the added comparison ESM2+Probe+MCNN, against 0.209 for P2Rank and 0.279 for the probe-only baseline with ADP, whose 95% intervals contain the value of DeepCoF-MCNN with one exception, that of P2Rank. [claim:C886] [evidence:E084,E089,E091]
On the domain-cluster split, which keeps proteins that share a catalytic domain in one fold, the Top-3 hit rate of DeepCoF-MCNN was 0.264 ± 0.048 and that of ESM2+Probe+MCNN 0.240 ± 0.027, so the two models are not clearly separated there. By stratum, its Top-3 hit rate was 0.387 for the pockets next to the ATP pocket (T1), which are about half of the reference pockets, and 0.098 and 0.095 for the two strata farther from it, where P2Rank had 0.118 and 0.214, and in a held-out check on six longer kinases with nine reference pockets, no linked protein of which was used for training, it was 0.167 for DeepCoF-MCNN and 0.222 for ESM2+Probe+MCNN, against 0.167 for the fragment contacts alone, with no method matching a pocket in the farthest stratum, so that one kinase of six is 0.167 and the check does not order the methods. [claim:C887] [evidence:E084,E087]
Because σ and τ were set on the kinases that are reported, the evaluation does not establish a reliable ranker of distal pockets, and the construction would have to be fixed before it is run on kinases that were not used here. [claim:C888] [evidence:E084]

On Aurora kinase A the residues of the second pocket had scores above chance among the 258 scored residues at all five values of k in all three seeds, and above the second null at k = 10 and 20, while the check with Boltz-2 placed a decoy in the same pocket and so does not separate a ligand of the pocket from it. [claim:C889] [evidence:E085,E040]
At the pocket level, however, with mean-shift the first candidate of the main model on this protein was counted for the second pocket in one seed of three and for a neighbouring reference pocket in the other two, as was the first candidate of the fragment contacts alone for the second pocket, on the sequence-cluster split. [claim:C890] [evidence:E085]

Taken together, frozen Boltz-2 features add information about where drug-like ligands of the class Allosteric bind kinases at the residue level, beyond ESM-2 alone, and the two published predictors applied without retraining rank these residues above random and below the main model, but the evidence does not yet support a reliable ranker of distal kinase pockets: the pocket-level advantage of DeepCoF-MCNN lies within the intervals of simple baselines, is concentrated next to the ATP pocket, was not clearly above the second trained model on the domain-cluster split, and was not seen in the farther strata or on the six held-out kinases. [claim:C891] [evidence:E083,E084,E087]
The next measurements are the two published models trained for this label and a set of decoys fixed before the check with Boltz-2. [claim:C892] [evidence:E044]

## Ethics and consent

This study used only public data on protein sequences and crystal structures [21,24] and published software, and it involved no human participants, animals, human tissue or personal data, so no ethical approval and no consent were needed.

## Data and code availability

The crystal structures, sequences and kinase annotations come from public sources: the Protein Data Bank [21], from whose file server the mmCIF files were downloaded and each recorded with its SHA-256, UniProt [24] and the Kincore tables [1]. The models and programs that were run as they are are public: ESM-2 [12], Boltz-2 version 2.2.1 [11], P2Rank version 2.5.1 [32], the code and the released weights of LBS-pLM [4,5] and MMseqs2 [25]. The labels, the folds, the code, the rules of each analysis (written in dated files before its run) and the result tables that the tables of this paper were made from are in the public repository https://github.com/LocNguyend/DeepCoF-MCNN-kinase-distal-pocket-ranking (first commit 30f267b), with the SHA-256 of the residue-level result files that were copied from the compute server on 4 December 2026 in pocket_ranking/s1_data/s1_server_manifest_2026-12-04.tsv (the later pocket-ranking and interval result files have no recorded hash); the repository leaves out the PDB structure files, which can be downloaded again. The out-of-fold scores of each residue for each model and seed, the stored Boltz-2 features, the per-kinase hit tables and the lists of candidate pockets are on the compute server and are not in the repository, and the environment is described by the versions of Section 2.10 and not by a lock file.

## AI-use disclosure

The text of this manuscript and of its supplementary material was written with Claude (Anthropic), used through Claude Code. Claude was also used to write and run the scripts that build the tables from the result files and that check the numbers of the text against those files, and to organise the files of the project. The experiments were designed and decided by the author, who is responsible for the content of the work.

## References

1. Modi V, Dunbrack RL. Kincore: a web resource for structural classification of protein kinases and their inhibitors. Nucleic Acids Research. 2021. doi:10.1093/nar/gkab920
2. Roskoski R Jr. Classification of small molecule protein kinase inhibitors based upon the structures of their drug-enzyme complexes. Pharmacological Research. 2016. doi:10.1016/j.phrs.2015.10.021
3. Wu P, Clausen MH, Nielsen TE. Allosteric small-molecule kinase inhibitors. Pharmacology & Therapeutics. 2015. doi:10.1016/j.pharmthera.2015.10.002
4. Riedlová K, Škrhák V, Gatlin WG, Ludwick M, Turano L, Novotný M, et al. Predicting and Decoding Allosteric Binding Sites Using Protein Language Models and Structure-Based Machine Learning: An Energy Landscape-Guided Explainable AI Framework. Journal of Chemical Theory and Computation. 2026. doi:10.1021/acs.jctc.6c00427
5. Gatlin W, Ludwick M, Turano L, Foley B, Riedlová K, Škrhák V, et al. Decoding the allosteric grammar of protein kinases: a dual-stream framework integrating protein language models and energy landscape frustration analysis. Protein Science. 2026. doi:10.1002/pro.70714
6. Utgés JS, MacGowan SA, Barton GJ. LIGYSIS-web: a resource for the analysis of protein-ligand binding sites. Nucleic Acids Research. 2025. doi:10.1093/nar/gkaf411
7. Parikh V, Foley B, Gatlin W, Ludwick M, Turano L, Verkhivker GM. Explainable AI reveals the allosteric blind spot in protein-ligand binding predictions. Cell Reports Physical Science. 2026. doi:10.1016/j.xcrp.2026.103448
8. Purnomo J, Sun K, Head-Gordon T. CAFE: a co-folding approach for fragment exploration of allosteric and cryptic binding sites. bioRxiv (preprint). 2026. doi:10.64898/2026.07.19.739466
9. Škrinjar P, Eberhardt J, Studer G, Tauriello G, Schwede T, Durairaj J. Evaluating generalization in protein–ligand cofolding methods. Nature Structural & Molecular Biology. 2026. doi:10.1038/s41594-026-01797-5
10. Portnoi T, Keys AM, DiFrancesco BR, Gruver N. zPocket: better pocket finding with frozen co-folding features. arXiv (preprint). 2026. arXiv:2610.17696
11. Passaro S, Corso G, Wohlwend J, Reveiz M, Thaler S, Somnath VR, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv (preprint). 2025. doi:10.1101/2025.06.14.659707
12. Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023. doi:10.1126/science.ade2574
13. Gazizov A, Lian A, Goverde C, Mou J, Ovchinnikov S, Polizzi NF. AF2BIND: predicting small-molecule binding sites using the pair representation of AlphaFold2. Nature Methods. 2026. doi:10.1038/s41592-026-03011-2
14. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021. doi:10.1038/s41586-021-03819-2
15. Meller A, Ward M, Borowsky J, Kshirsagar M, Lotthammer JM, Oviedo F, et al. Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network. Nature Communications. 2023. doi:10.1038/s41467-023-36699-3
16. Nikonova AS, Astsaturov I, Serebriiskii IG, Dunbrack RL, Golemis EA. Aurora A kinase (AURKA) in normal and pathological cell division. Cellular and Molecular Life Sciences. 2013. doi:10.1007/s00018-012-1073-7
17. Du R, Huang C, Liu K, Li X, Dong Z. Targeting AURKA in Cancer: molecular mechanisms and opportunities for Cancer therapy. Molecular Cancer. 2021. doi:10.1186/s12943-020-01305-3
18. Gustafson WC, Meyerowitz JG, Nekritz EA, Chen J, Benes C, Charron E, et al. Drugging MYCN through an allosteric transition in Aurora kinase A. Cancer Cell. 2014. doi:10.1016/j.ccr.2014.07.015
19. Janeček M, Rossmann M, Sharma P, Emery A, Huggins DJ, Stockwell SR, et al. Allosteric modulation of AURKA kinase activity by a small-molecule inhibitor of its protein-protein interaction with TPX2. Scientific Reports. 2016. doi:10.1038/srep28528
20. Bayliss R, Sardon T, Vernos I, Conti E. Structural basis of Aurora-A activation by TPX2 at the mitotic spindle. Molecular Cell. 2003. doi:10.1016/s1097-2765(03)00392-7
21. Berman HM, Westbrook J, Feng Z, Gilliland G, Bhat TN, Weissig H, et al. The Protein Data Bank. Nucleic Acids Research. 2000. doi:10.1093/nar/28.1.235
22. Smith TF, Waterman MS. Identification of common molecular subsequences. Journal of Molecular Biology. 1981. doi:10.1016/0022-2836(81)90087-5
23. Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proceedings of the National Academy of Sciences. 1992. doi:10.1073/pnas.89.22.10915
24. UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids Research. 2025. doi:10.1093/nar/gkae1010
25. Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature Biotechnology. 2017. doi:10.1038/nbt.3988
26. Loshchilov I, Hutter F. Decoupled weight decay regularization. In: 7th International Conference on Learning Representations (ICLR). 2019. arXiv:1711.05101
27. Shrake A, Rupley JA. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. Journal of Molecular Biology. 1973. doi:10.1016/0022-2836(73)90011-9
28. Hanks SK, Hunter T. Protein kinases 6. The eukaryotic protein kinase superfamily: kinase (catalytic) domain structure and classification. The FASEB Journal. 1995. doi:10.1096/fasebj.9.8.7768349
29. Rogers D, Hahn M. Extended-connectivity fingerprints. Journal of Chemical Information and Modeling. 2010. doi:10.1021/ci100050t
30. Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: machine learning in Python. Journal of Machine Learning Research. 2011;12:2825–2830. arXiv:1201.0490
31. Saito T, Rehmsmeier M. The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. PLOS ONE. 2015. doi:10.1371/journal.pone.0118432
32. Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure. Journal of Cheminformatics. 2018. doi:10.1186/s13321-018-0285-8
33. Jakubec D, Škoda P, Krivák R, Novotný M, Hoksza D. PrankWeb 3: accelerated ligand-binding site predictions for experimental and modelled protein structures. Nucleic Acids Research. 2022. doi:10.1093/nar/gkac389
34. Ansel J, Yang E, He H, Gimelshein N, Jain A, Voznesensky M, et al. PyTorch 2: faster machine learning through dynamic Python bytecode transformation and graph compilation. In: Proceedings of the 29th ACM International Conference on Architectural Support for Programming Languages and Operating Systems (ASPLOS). 2024. doi:10.1145/3620665.3640366
35. Wolf T, Debut L, Sanh V, Chaumond J, Delangue C, Moi A, et al. Transformers: state-of-the-art natural language processing. In: Proceedings of the 2020 Conference on Empirical Methods in Natural Language Processing: System Demonstrations. 2020. doi:10.18653/v1/2020.emnlp-demos.6

## Supplementary material

## Supplementary Table S1. The second pocket of AURKA by method

Supplementary Table S1 gives, for each method and seed on the sequence-cluster split, the candidates for AURKA, the highest Jaccard index of a candidate with the second pocket (unknown residues removed from both), and the reference pocket that a candidate was matched to, with mean-shift. [claim:C893] [evidence:E085,E084]
The candidates of the methods are those of the run of mean-shift on AURKA, and the residues of the second pocket are those of the Methods. [claim:C894] [evidence:E085]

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

Table S3 gives the coverage of the reference pockets with mean-shift, Table S4 the check of AURKA on an experimental structure and Table S5 the sensitivity of mean-shift. [claim:C895] [evidence:E078,E090,E091]
Table S4 is over one kinase and the other two over 43 kinases and 114 reference pockets. [claim:C896] [evidence:E084]
Tables S3 and S5 use the same matching as Table 8. [claim:C897] [evidence:E078]
No test is run. [claim:C898] [evidence:E078]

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

Supplementary Tables S6 to S8 and Figures S4 to S6 give the 19 settings of the multi-scale block of DeepCoF-MCNN that the rule of Section 3.4 compares: seven sets of windows at the block width of 1,280 and four sets of windows at four widths. [claim:C899] [evidence:E083,E038]

The windows are compared in Table S6 and Figure S4, the block widths in Table S7 and Figure S5, and the twelve settings at the smaller widths together with the four sets of windows that were run at every width in Table S8. [claim:C900] [evidence:E083,E038]
Table S6 gives the seven sets of windows at the block width of 1,280, each row being one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues, and the width of 1,280 being the width of the ESM-2 embedding. [claim:C901] [evidence:E083]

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

The validation AUPR of the seven rows ranged from 0.1153 to 0.1224, the highest being the windows 4, 8 and the default having 0.1161 ± 0.0043, a gain of 0.0062 against the standard deviation of 0.0043 of the default. [claim:C902] [evidence:E083,E038]
In the test columns the windows 4, 8 were below the default in the four measures, the macro AUPR over clusters of the seven rows ranged from 0.1350 to 0.1455, and the highest was that of the default, 0.1455 ± 0.0083. [claim:C903] [evidence:E083]
Figure S4 shows the curves behind the AUROC and the micro AUPR of Table S6: at a recall of 0.005 the precision of the seven sets ranged from 0.4338 to 0.7778, the lowest being that of the default, at a recall of 0.10 from 0.2021 to 0.2439, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.4062 to 0.4641. [claim:C904] [evidence:E083]

Table S7 gives the four block widths at the default windows 4, 8 and 16, a width being the number of numbers that the block keeps for each residue, so that a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block. [claim:C905] [evidence:E083]
A smaller width first maps the 1,280 numbers of the embedding to that width with a linear layer, which adds 1,281 parameters for each unit of width and is absent at the width of 1,280, so the width of 256 has more parameters (400,067) than the width of 1,280 (250,307). [claim:C906] [evidence:E083,E066]

**Table S7. Four block widths of the multi-scale block of DeepCoF-MCNN at the default set of windows (4, 8 and 16), evaluated by validation AUPR and the four test measures of Table 4 (mean ± standard deviation over three training seeds)**

| Block width | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |
|---:|---:|---|---|---|---|---|
| 64 | 120,707 | 0.0828 ± 0.0032 | 0.1061 ± 0.0022 | 0.1266 ± 0.0066 | 0.0841 ± 0.0104 | 0.6359 ± 0.0750 |
| 128 | 213,827 | 0.0832 ± 0.0053 | 0.1031 ± 0.0028 | 0.1255 ± 0.0038 | 0.0854 ± 0.0174 | 0.6237 ± 0.0923 |
| 256 | 400,067 | 0.0862 ± 0.0027 | 0.1116 ± 0.0065 | 0.1359 ± 0.0058 | 0.0747 ± 0.0118 | 0.5299 ± 0.0558 |
| 1,280 (default) | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 |

The width of 1,280 had the highest validation AUPR (0.1161 ± 0.0043 against 0.0828 to 0.0862) and the highest macro AUPR over clusters (0.1455 ± 0.0083 against 0.1031 to 0.1116), and the AUROC of the width 256 was 0.5299 ± 0.0558 against 0.6776 ± 0.0415 at the width 1,280. [claim:C907] [evidence:E083]
Figure S5 shows the curves behind the AUROC and the micro AUPR of Table S7: at a recall of 0.005 the precision of the four widths ranged from 0.1350 to 0.4338, at a recall of 0.10 from 0.1049 to 0.2374, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.2822 to 0.4461, the highest value of each being that of the width 1,280. [claim:C908] [evidence:E083]
Table S8 gives the validation AUPR and the macro AUPR over clusters of the four sets of windows that were run at every width, each row being one set of windows and each column one block width; the columns of the width 1,280 hold the values of four rows of Table S6. [claim:C909] [evidence:E083]

**Table S8. Validation AUPR and macro AUPR over clusters of four block widths for each of the four sets of windows that were run at every width (mean ± standard deviation over three training seeds)**

| Windows | Validation AUPR, width 64 | Validation AUPR, width 128 | Validation AUPR, width 256 | Validation AUPR, width 1,280 | Macro AUPR over clusters, width 64 | Macro AUPR over clusters, width 128 | Macro AUPR over clusters, width 256 | Macro AUPR over clusters, width 1,280 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4, 8 | 0.0875 ± 0.0021 | 0.0850 ± 0.0058 | 0.0917 ± 0.0014 | 0.1224 ± 0.0024 | 0.1002 ± 0.0052 | 0.1067 ± 0.0048 | 0.1108 ± 0.0106 | 0.1355 ± 0.0017 |
| 4, 8, 16 (default) | 0.0828 ± 0.0032 | 0.0832 ± 0.0053 | 0.0862 ± 0.0027 | 0.1161 ± 0.0043 | 0.1061 ± 0.0022 | 0.1031 ± 0.0028 | 0.1116 ± 0.0065 | 0.1455 ± 0.0083 |
| 4, 8, 16, 32 | 0.0815 ± 0.0039 | 0.0812 ± 0.0019 | 0.0902 ± 0.0012 | 0.1153 ± 0.0024 | 0.1070 ± 0.0041 | 0.1056 ± 0.0015 | 0.1100 ± 0.0125 | 0.1401 ± 0.0047 |
| 4, 8, 16, 32, 64 | 0.0867 ± 0.0049 | 0.0826 ± 0.0020 | 0.0905 ± 0.0083 | 0.1176 ± 0.0030 | 0.1044 ± 0.0075 | 0.1105 ± 0.0062 | 0.1049 ± 0.0079 | 0.1360 ± 0.0084 |

In each of the four sets of windows the width of 1,280 had the highest validation AUPR and the highest macro AUPR over clusters, and the four validation AUPRs at that width (0.1153 to 0.1224) were above the twelve values at the widths 64, 128 and 256 (0.0812 to 0.0917), as were the macro AUPRs over clusters (0.1355 to 0.1455 against 0.1002 to 0.1116). [claim:C910] [evidence:E083,E038]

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
