# DRAFT — NOT FOR SUBMISSION

This scaffold is intentionally incomplete. Remove this banner only after every local
validator passes and accountable human authors approve the final document.

# Ranking distal ligand-binding pockets of human protein kinases with frozen co-folding and protein language model features, with a closer look at Aurora kinase A

## Abstract

We ask whether, with the ATP pocket set aside, a method ranks a distal pocket of a human protein kinase that held a drug-like ligand among its three best candidates. [claim:C600] [evidence:E082,E084]
A residue is positive when it lies within 4.0 Å of a drug-like ligand that Kincore labels Allosteric and negative when it is resolved in a usable structure and touches no such ligand, and residues of any other kind are masked. [claim:C601] [evidence:E082,E070]
The main model, DeepCoF-MCNN, reads the ESM-2 embedding of each residue, three groups of frozen Boltz-2 features and the residues around it along the chain; it was trained on this single label for 44 kinases (18,683 scored residues, 984 positive) in five sequence-cluster folds with three training seeds, and pockets were scored on 43 kinases with 114 reference pockets. [claim:C602] [evidence:E082,E084]
At the residue level two scores are reported, both averages of the average precision (the area under the precision–recall curve): the macro AUPR over clusters, the mean over the 35 sequence clusters of the mean average precision of the proteins of a cluster, so that every cluster counts once whatever its number of residues, and the micro AUPR, the average precision of all scored residues pooled, in which a protein with many residues weighs more. [claim:C603] [evidence:E083]
The macro AUPR over clusters of DeepCoF-MCNN was 0.1455 ± 0.0083 against 0.0559 for random scores, above LBS-pLM (0.0708) and P2Rank (0.0781), and its micro AUPR was 0.1310 ± 0.0199 against 0.0532 for random scores, 0.0782 for LBS-pLM and 0.0691 for P2Rank; the macro AUPR fell to 0.0599 with permuted labels and to 0.0866 when the Boltz-2 features were shuffled across proteins. [claim:C604] [evidence:E083]
The scores differ much between training seeds, and one fold holds four proteins. [claim:C605] [evidence:E083]
For the pocket ranking, candidates were built from the highest-scoring residues by mean-shift, which the author chose after it and density peaks had both been run: on sequence-cluster folds the Top-3 hit rate of DeepCoF-MCNN was 0.326 ± 0.047, against 0.209 for P2Rank (training overlap not analysed) and 0.279 for Boltz-2 probe contact frequencies with ADP, and 0.326 lies inside the 95% intervals of the two probe-only baselines and above that of P2Rank (0.081 to 0.314). [claim:C606] [evidence:E084,E089,E091]
Mean-shift was chosen after the results of single linkage, the construction declared first, and of density peaks had been seen, and with single linkage DeepCoF-MCNN offered about one candidate per kinase and its Top-3 hit rate was 0.078 ± 0.013; the order of the methods changed with the way candidates were built. [claim:C607] [evidence:E084,E089,E091]
In the stratum farthest from the ATP site DeepCoF-MCNN matched a pocket of 3, 0 and 1 of the 14 kinases in the three seeds, and P2Rank of 3 kinases. [claim:C608] [evidence:E084,E091]
On six longer kinases that no model met in any fold, its Top-3 hit rate by mean-shift was 0.167 ± 0.000, the same as for fragment contacts alone, and no method matched a pocket of the stratum farthest from the ATP site. [claim:C609] [evidence:E087]
In Aurora kinase A, the 10 highest scores of DeepCoF-MCNN held 4, 4 and 6 of the 14 residues of a second pocket in three seeds, against 0.54 expected by chance among the 258 scored residues and 2.59 among their positive residues, but at the pocket level the first candidate of DeepCoF-MCNN was matched to the second pocket in one seed and to a neighbouring pocket in the other two, as was the first candidate of the fragment contacts alone to the second pocket, and with single linkage on sequence folds no candidate was matched to it. [claim:C610] [evidence:E085]
A Boltz-2 co-folding check did not separate second-pocket ligands from a decoy. [claim:C611] [evidence:E040]
When the structure predicted by Boltz-2 was replaced for this one kinase by an experimental structure without a ligand (4J8N, the T287D form), no method lost a hit in the pocket ranking, and the 16 mutant forms met the declared condition in 15 of 15 comparisons with the group G computed from it. [claim:C612] [evidence:E090]
Boltz-2 and the reference ligands share the Protein Data Bank, so memorisation cannot be excluded. [claim:C613] [evidence:E006]

## 1 Introduction

### 1.1 Kinase ligand classes and prediction of their contact residues

Kincore assigns each protein kinase chain in the Protein Data Bank a conformational state and an inhibitor type, which is Type 1, 1.5, 2, 3 or allosteric [1]. [claim:C011] [evidence:E007]
In this study the Kincore label Allosteric is used, and a residue is positive when a heavy atom lies within 4 Å of a heavy atom of such a ligand in at least one structure. [claim:C012] [evidence:E007,E022]
Kincore gives the label Type 3 to a ligand that lies in the back pocket without displacing ATP, with a distance of more than 6 Å from the hinge and at least three contacts in the back pocket, and the label Allosteric to any small molecule in the asymmetric unit whose minimum distances from the hinge and from the Glu(+4) residue of the C-helix are both more than 6.5 Å [1]. [claim:C029] [evidence:E007]
The names of the types are older than these two studies: type I inhibitors bind the active conformation of the kinase, type I.5 and type II inactive conformations, type III inhibitors bind next to the ATP pocket, and type IV inhibitors bind neither the ATP pocket nor the site of the peptide substrate, the last two being the allosteric types [2]. [claim:C401] [evidence:E046]
The reason given for looking outside the ATP pocket is that the ATP pockets of kinases are similar in sequence and in structure, which makes a selective inhibitor of that pocket hard to obtain, so allosteric pockets have been proposed as a way around poor selectivity and drug resistance [3]. [claim:C402] [evidence:E047]

Two studies rename these two labels: the Kincore label Type 3 becomes type III, a proximal allosteric type next to the ATP site, and the Kincore label Allosteric becomes type IV, a distal allosteric type [4,5]. [claim:C014] [evidence:E008,E009]
Both studies take 453 human kinases from Kincore and apply the protein language model ESM-2 (650 million parameters) fine-tuned on ligand-binding residues of the LIGYSIS data set; they report that it ranks residues of ATP-competitive ligands well and residues of allosteric ligands worse, and the first study reports the same contrast for the structure-based method P2Rank [4,5]. [claim:C013] [evidence:E008,E009]
LIGYSIS is a resource of protein–ligand binding sites of proteins of every family, in which a site is defined by aggregating the protein–ligand interfaces of the biological assemblies of one protein, and its web version holds 65,000 sites across 25,000 proteins [6]. [claim:C403] [evidence:E049]
In the first study the AUROC is 0.968, 0.975 and 0.941 for types I, I.5 and II, 0.910 for type III and 0.676 for type IV, and the AUPR is 0.629 to 0.749 for types I, I.5 and II, 0.363 for type III and 0.077 for type IV, with 5.40% positive residues for type III and 3.22% for type IV [4]. [claim:C030] [evidence:E008]
The second study reports the same ordering, with per-structure medians of the AUPR of about 0.36 for type III and about 0.08 for type IV, and of the AUROC of about 0.91 and about 0.68 [5]. [claim:C031] [evidence:E009]
The two studies come from the same group, sharing five of the first six authors [4,5]. [claim:C036] [evidence:E008,E009]
Both studies relate the difference to local energy-landscape frustration, with orthosteric pockets in minimally frustrated regions and allosteric pockets in neutrally frustrated zones, and state that neutral frustration erodes the signals that language models use [4,5]. [claim:C015] [evidence:E008,E009]
The first study states that the link between frustration and prediction performance is a correlation and that the study does not establish causation [4]. [claim:C032] [evidence:E008]

### 1.2 Co-folding models and their frozen features

Co-folding models show a gap of the same direction: a study of AlphaFold3, Protenix, Boltz-2, Chai-1 and DynamicBind on stratified sets of orthosteric and allosteric complexes reports a consistent and substantial performance gap for the allosteric complexes across the architectures [7]. [claim:C016] [evidence:E010]
The authors of CAFE report that co-folding models still show memorisation in which chemically simpler fragments default to canonical orthosteric sites, and they introduce a protocol, illustrated with Boltz-2, that adds a competitive orthosteric blocker (ADP for the kinase family) to divert fragments to non-canonical sites [8]. [claim:C017] [evidence:E011]
An evaluation of four cofolding methods on 2,600 protein–ligand systems released after their training cutoff concludes that these methods largely memorise ligand poses from their training data [9]. [claim:C018] [evidence:E012]

Features of a co-folding model can be used without training it again. [claim:C019] [evidence:E013]
The zPocket study trains pocket-prediction heads on frozen features of co-folding models and reports, on its PocketWatch test set of unseen pockets, an overall per-target area under the precision–recall curve (AUPR) of 0.745, against 0.598 and 0.595 for the strongest baselines retrained on the same split and 0.477 for P2Rank [10]. [claim:C020] [evidence:E013]
Boltz-2 is a co-folding model whose weights, inference code and training code are released under a permissive open licence [11], and ESM-2 is a family of protein language models, scaled up to 15 billion parameters, whose learned representations contain an atomic-resolution picture of protein structure [12]. [claim:C021] [evidence:E006,E014]
AF2BIND trains a logistic regression on the pair representation of AlphaFold2 to predict the residues of a target protein that contact a small-molecule ligand, with the target structure and 20 bait amino acids, which stand in for the ligand, as input [13,14]. [claim:C037] [evidence:E017,E065]
A pocket that is not open in a single structure is the subject of other methods: PocketMiner is a graph neural network that predicts from one structure where a pocket is likely to open in a molecular dynamics simulation, and it reports an AUROC of 0.87 on a set of 39 experimentally confirmed cryptic pockets [15]. [claim:C404] [evidence:E050]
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

AURKA is one of the 44 kinases of this study (UniProt O14965, 403 residues, 54 positive, 204 negative and 145 unknown residues, so that 258 residues are scored); its cluster holds no other protein and it lies in the test part of fold 2. [claim:C614] [evidence:E082,E035]
Grouping the ligand copies of the 200 usable structures of AURKA by the residues they touch gives an ATP pocket of 56 residues and a second pocket of 14 residues, 166 to 206, with 36 ligand copies of at least 15 heavy atoms (the grouping of the pocket analysis, which has no size limit, puts 41 copies in it). [claim:C157] [evidence:E035]
The 36 entries of the second pocket cite 6 primary publications in their headers, and the titles of 4 of these publications name the interaction between AURKA and TPX2 (30 of the 36 entries). [claim:C158] [evidence:E035]
All 14 residues of the second pocket are positive and scored, and so are the 56 residues of the ATP pocket. [claim:C615] [evidence:E082,E085]
The residues of the second pocket are therefore scored by a rule that was written before the scores were made and that fixes the values of k in advance. [claim:C160] [evidence:E035]

### 1.4 Aims and study design

We ask two questions about ligand-binding sites away from the ATP pocket on human protein kinases. [claim:C023] [evidence:E070,E071]
First, with the ATP pocket set aside, does a method place at least one pocket that has held a drug-like ligand of the Kincore class Allosteric among its three highest-ranked candidates for kinases of sequence clusters held out of the training of the models of this study, and how do DeepCoF-MCNN, the probe contact frequencies of Boltz-2 used without a neural network, and P2Rank compare? [claim:C206] [evidence:E071,E072]
Second, for AURKA, a kinase of the 44 that lies in the test part of fold 2 and whose structures hold ligands in a second pocket besides the ATP pocket, does DeepCoF-MCNN give high scores to the residues of the second pocket, and do ligands that Boltz-2 places on AURKA contact these residues? [claim:C208] [evidence:E005,E028,E035]
The main model, DeepCoF-MCNN, is a network over neighbouring residues that receives the ESM-2 embedding and three groups of frozen Boltz-2 features: S, summaries of the single and pair representations computed without a ligand, G, geometry of the predicted apo structure, and Q, contact frequencies of probe ligand fragments. [claim:C207] [evidence:E005,E070]

To answer them we use the crystal structures that Kincore lists with an Allosteric ligand on a human kinase and keep the ligands that are drug-like. [claim:C616] [evidence:E082,E070]
The single label has 984 positive and 17,699 negative residues of 44 kinases in 35 sequence clusters, and 6,990 further residues of these kinases are unknown and masked in training and in every measure. [claim:C617] [evidence:E082]
The clusters are assigned to five folds, every protein is scored once by a model trained on other clusters, and three training seeds are run. [claim:C618] [evidence:E082]
The pocket rules, the declared checks and the three declared comparisons of residue-level scores (C1 to C3) were written before the models of this study were trained on this label, and they were run unchanged, except that the grouping of residues into candidate pockets, which the rules fixed as single linkage, was extended after the results had been seen to two other constructions, density peaks and mean-shift, of which mean-shift is the grouping of the results (Section 2.9). [claim:C619] [evidence:E082,E071,E089,E091]
The rule for the second question concerns AURKA only and is declared in the Methods. [claim:C620] [evidence:E035]
Six kinases that are too long to be run as whole sequences and are not linked to any of the 44 form a separate independent test of the pocket ranking (Section 2.11). [claim:C621] [evidence:E087,E088]
At the residue level we also place two published predictors of ligand-binding residues, the fine-tuned ESM-2 of the two studies above (LBS-pLM) and P2Rank, next to DeepCoF-MCNN as an exploratory comparison. [claim:C622] [evidence:E044]

Boltz-2 was trained on structures from the Protein Data Bank, and our labels come from the same kind of complex, so a change that its features cause cannot be separated from memorisation; we therefore report the scores of the models side by side and test no difference between them. [claim:C026] [evidence:E006,E005]

## 2 Materials and Methods

### 2.1 Data sources and ligand selection

Kincore assigns each ligand in each kinase chain of the Protein Data Bank to a ligand type [1]; we used its tables of human and non-human kinase chains, kept the chains that carry a ligand labelled Allosteric, and kept the proteins whose UniProt accession is listed in the table of human kinases. [claim:C038] [evidence:E007,E021,E019]
A ligand that Kincore labels Type 3, which binds next to the ATP site, is not used, so a residue that touches only a Type 3 ligand is negative. [claim:C116] [evidence:E019,E022]
The 835 entries of the chains that carry a Type 3 or Allosteric ligand in the two tables were downloaded as mmCIF files from the file server of the Protein Data Bank [21], each file was checked for a valid compressed stream and recorded with its SHA-256, and 403 of these entries hold a drug-like ligand of the class Allosteric of one of the 44 proteins. [claim:C039] [evidence:E004,E019,E023]
For each chain the ligand and its type are read from the Ligand and Ligand type columns of the Kincore table, and the atoms of the ligand are the HETATM atoms with the listed component code and residue number in the same chain. [claim:C040] [evidence:E019]
Of the 862 ligand rows with a contact residue, 659 are drug-like, which here means a ligand of 10 to 50 heavy atoms that is neither an ion nor a crystallisation additive (judged by a fixed list of component codes and by the chemical name), and the proteins that have at least one drug-like positive residue, 44 in all, are the proteins of this study. [claim:C623] [evidence:E070,E082]
Kincore labels as Allosteric any small molecule outside the ATP site, so a positive residue means that a drug-like molecule sat there in at least one crystal structure, and a negative residue means that none was seen in a structure in which the residue is resolved. [claim:C624] [evidence:E019,E070]
The label is therefore positional and not functional, so throughout this work the label and the residues it marks are called distal ligand-binding, and the word allosteric is used only for the Kincore class name and for sites whose regulatory role a cited experiment has shown [1]. [claim:C625] [evidence:E019]
The rules of the label were written in a dated file before the label was built and before any model was trained on it. [claim:C626] [evidence:E070,E082]
The study uses the human proteins of at most 1,132 residues, because the run time of the Boltz-2 probe runs on a 16 GB GPU rose steeply with the length of the protein, and the longer proteins of the Kincore table (1,161 to 1,711 residues) are not part of the 44, and six of them form the independent test of Section 2.11. [claim:C627] [evidence:E026,E023]
The cut was made after the lengths and the run times were seen and before any result of a model, and by length and not by label. [claim:C217] [evidence:E026,E023]

### 2.2 Dataset construction and sequence-cluster cross-validation, with a domain-cluster split as a test

A residue of the protein chain is in contact with a ligand when any heavy atom of the residue lies within 4.0 Å of any heavy atom of the ligand, taking the first model of the file, removing hydrogens, keeping for atoms with alternative locations the location of highest occupancy, and numbering residues as the file does. [claim:C628] [evidence:E019,E070]
Each contact residue is mapped to its position in the UniProt sequence of the protein by the alignment that the depositors give in the file, or by a local alignment of the Smith–Waterman kind with the BLOSUM62 substitution matrix and a linear gap penalty of 6 when the identity of the structure with UniProt at the mapped positions is below 0.9 [22,23]. [claim:C629] [evidence:E019,E070]
Every protein has a UniProt sequence, which is the sequence that is scored. [claim:C630] [evidence:E019]
A residue is positive when it lies within 4.0 Å of a drug-like ligand that Kincore labels Allosteric in at least one usable structure, and a structure is usable when its resolution is 3.0 Å or better. [claim:C631] [evidence:E070,E082]
Resolved residues are read from all entries of the accessions of these proteins, and 4,077 of 4,444 entries pass the resolution filter. [claim:C632] [evidence:E070]
A residue is negative when it is resolved in a usable structure and touches no drug-like ligand of the class Allosteric, so a residue that touches only a Type 3 ligand or a ligand of the ATP pocket is negative. [claim:C633] [evidence:E070,E082]
A residue is unknown in three cases: only a ligand of the class Allosteric that is not drug-like lies there, no usable structure resolves it, or, for a residue that would otherwise be negative, a drug-like molecule without a Kincore ligand label contacts it from a site that does not essentially lie in the ATP pocket. [claim:C634] [evidence:E070,E082]
Unknown residues are neither positive nor negative: they stay in the input chain, so that the ESM-2 embedding, the Boltz-2 features and the windows of the convolutions read the whole sequence, but they are left out of the loss, of the weight of the positive class, of the validation AUPR that stops the training and of every measure. [claim:C635] [evidence:E082]
On the 44 proteins (25,673 residues in 35 sequence clusters) 984 residues are positive, 17,699 negative and 6,990 unknown (221, 6,555 and 214 of the three kinds in the order given above), so that 18,683 residues are scored and 5.27% of them are positive. [claim:C636] [evidence:E082]
The 984 positive residues are one fewer than the 985 of the drug-like ligands in Table 1, because residue 24 of P54646 touches a drug-like ligand only in entry 4CFE, whose resolution of 3.023 Å does not pass the filter. [claim:C637] [evidence:E070]
Table 1 gives the entries, ligand rows, proteins and positive residues of the drug-like ligands (part A) and the residue states of the 44 proteins (part B). [claim:C638] [evidence:E082]

**Table 1. Composition of the labelled data: (A) the drug-like ligands; (B) the residue states of the single label**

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

The 44 proteins are all human according to the organism recorded in UniProt [24], 4 of them are longer than 1,022 residues, and the sequence of each is its UniProt sequence. [claim:C639] [evidence:E082]
The 18,683 scored residues are the units that are scored. [claim:C640] [evidence:E082]

Two splits of the 44 proteins into five folds are used, and they answer different questions. [claim:C641] [evidence:E082]
The sequence-cluster split is the main one: it is built on full-length sequences, it was fixed first, and every result that is not marked as domain-cluster comes from it. [claim:C642] [evidence:E082]
The domain-cluster split is used only to test the main split: it tests whether the pocket results hold when proteins that share a catalytic domain are kept in the same fold. [claim:C643] [evidence:E072,E082]
The rule of the main split compares whole proteins, but two kinases can differ much in their tails and regulatory regions and still share a catalytic domain, so a model trained on one of them could meet, among its training proteins, a kinase whose domain resembles that of a test protein. [claim:C644] [evidence:E072]
The domain-cluster split was therefore built as a test of this one, and it is described after the sequence-cluster split, below Table 2. [claim:C645] [evidence:E072,E082]

The 117 sequences of the proteins that Kincore lists with a Type 3 or Allosteric ligand, human and non-human, were searched against each other with MMseqs2 [25] (easy-search, sensitivity 7.5, E-value 1e-3, at most 1,000 target sequences, program version 8cc5ce367b56), and two proteins were linked when a hit between them had a sequence identity of at least 0.30 and a coverage of at least 0.8 on both sequences. [claim:C646] [evidence:E003,E002]
Linked proteins were joined by single linkage, and the 44 proteins fall into 35 clusters, of which 32 hold one protein; the largest holds 8 proteins and 451 (45.8%) of the 984 positives. [claim:C647] [evidence:E082]
The clusters and their assignment to five folds were made once, on the 58 human kinases that the Boltz-2 runs cover, a set that holds the 44 proteins, and they are kept; a link through a protein that is not among the 44 does not join two clusters here. [claim:C648] [evidence:E082,E002]
The clusters were packed into folds without random numbers: clusters were taken in order of decreasing positives and proteins, and each went to the fold with the fewest positives so far, then the fewest proteins. [claim:C649] [evidence:E002,E082]
The cluster of 8 proteins stays whole and forms fold 0 alone, and the other four folds hold 4, 8, 12 and 10 clusters in their test parts (Table 2A). [claim:C650] [evidence:E082]
For each fold used as the test part, the clusters of the other four folds were packed into five bins that balance the number of proteins, the bin whose numbers of proteins and of positives deviate least from 20% of those of the four folds (the sum of the two relative deviations) is the validation part, and the rest is the training part, with the bin chosen again on the 44 proteins. [claim:C651] [evidence:E002,E082]
The validation part of a fold holds 6 to 8 proteins and 93 to 143 positives, and the test part of fold 1 holds 4 proteins and 31 positives, so the early stopping and the scores of that fold rest on a small number of proteins. [claim:C652] [evidence:E082]
In every fold no cluster lies in two parts. [claim:C653] [evidence:E082]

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

The proteins, residues and positive residues of a row are those of its test part, and the validation and training proteins are those used when that fold is the test part. [claim:C654] [evidence:E082]
The domain-cluster split uses the kinase catalytic domain of each protein (UniProt annotation) instead of the full sequence; two proteins are compared by local alignment (Smith–Waterman, BLOSUM62, linear gap penalty of 6), and a pair counts when at least 150 columns are aligned. [claim:C655] [evidence:E072]
A threshold of 30% identity had been written down first, but on catalytic domains it joins the 44 proteins into 2 clusters, from which five folds cannot be formed, so 50% is used. [claim:C656] [evidence:E072]
At 50% identity the 44 proteins fall into 35 clusters, which were packed into five folds by the same rule (Table 2B), and two pairs of proteins that the sequence-cluster split puts in different folds share a catalytic domain at this threshold: ABL1 with SRC (identity 0.510) and KIT with FGFR2 (0.528), which is the leak that the domain-cluster split removes. [claim:C657] [evidence:E072,E082]
DeepCoF-MCNN and ESM2+Probe+MCNN were also trained on the domain-cluster folds, with three seeds each, the same label, settings and seeds, and these runs are scored at the pocket level only, so the domain-cluster split is a robustness check of the pocket ranking and the tables of the residue level come from the sequence-cluster split alone. [claim:C658] [evidence:E082,E072]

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
As a control of the pipeline, the main model was also trained once (seed 2026) with the labels of the training and validation proteins permuted among the scored residues of each protein, and scored against the true labels of the test proteins, which no training step reads. [claim:C659] [evidence:E083,E086]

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
For each residue, condition and fragment the frequency is the share of the three samples in which a heavy atom of the residue lies within 4.0 Å of a heavy atom of the fragment, and the frequencies are summarised over three fragments by their mean and their maximum, which gives four numbers per residue, two conditions times two summaries. [claim:C077] [evidence:E005]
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

The block and its windows were set before the single label was built; on the 984 positives of this label, 92.0% have another positive within 4 residues on either side, against 55.1% expected when each positive keeps its place and the other positives of its protein are placed at random among its scored residues (mean of 200 draws, seed 2026), and 97.9% within 16 residues, against 83.4%, and 60.5% of the 552 runs of consecutive positives hold one residue. [claim:C660] [evidence:E082]
This count does not show that reading the neighbours improves the score; it is the reason for trying the block. [claim:C130] [evidence:E027]
The multi-scale block of the main model is tested in 19 settings that change the set of windows and the width of the block, one at a time, and their design and results are given in Section 3.1. [claim:C661] [evidence:E083,E038]

ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN and ESM2+Probe+MCNN add one Boltz-2 group to ESM2+MCNN, and DeepCoF-MCNN adds all three; ESM2+MCNN is the same network without any Boltz-2 term, so these four models differ from it only in the groups that are switched on. [claim:C081] [evidence:E005,E028]
The groups enter through Equation 8, whose terms of a switched-off group are zero, and the vector <i>h</i><sub><i>i</i></sub> then goes through Equations 5 to 7, 2 and 3. [claim:C082] [evidence:E005]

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

Two controls separate the information in a Boltz-2 group from the inputs and the parameters that the group adds to the network. [claim:C092] [evidence:E005,E066]
In the shuffle control every protein receives the stored feature file of another protein, by a permutation without a fixed point among the proteins that have the group, drawn with the random stream started at 2026; row <i>i</i> of a protein of <i>N</i> residues takes row <i>i</i> modulo <i>M</i> of its donor of <i>M</i> residues, so every number is a stored Boltz-2 number and the distribution of the group is kept while its correspondence with the protein is destroyed. [claim:C416] [evidence:E066,E005]
The control is run on DeepCoF-MCNN four times, with group S shuffled, with group G shuffled, with group Q shuffled and with the three shuffled together. [claim:C418] [evidence:E066]
In the size control ESM2+MCNN is given two more windows, 32 and 64, which brings it to 249,729 parameters against the 250,307 of DeepCoF-MCNN while it reads no Boltz-2 number of any kind. [claim:C419] [evidence:E066,E028]
A shuffle destroys the information of a group about the protein and at the same time the correspondence of the group with the positions along the chain of that protein, so it does not separate these two. [claim:C420] [evidence:E066,E005]
The Boltz-2 groups are added to the network with MCNN only, so the models with a group and without MCNN were not trained and the effect of a group is not measured in the network that scores each residue alone. [claim:C131] [evidence:E028]

### 2.6 Evaluation metrics and declared comparisons

Every model gives a score to each of the 18,683 scored residues, out of fold, and no threshold is chosen, so all measures are threshold-free. [claim:C093] [evidence:E019,E023]
Unknown residues are left out of every measure, of the random level and of the figures. [claim:C662] [evidence:E082]
Macro AUPR over proteins is the mean over the 44 proteins of the average precision of the residues of one protein, and macro AUPR over clusters is the mean over the 35 clusters of the mean over the proteins of a cluster. [claim:C094] [evidence:E019,E023]
Micro AUPR is the average precision of all residues pooled, and AUROC is the area under the receiver-operating-characteristic curve of all residues pooled, with tied scores given their average rank. [claim:C095] [evidence:E019]
Average precision is the step-form area under the precision–recall curve, as in scikit-learn [30], with tied scores treated as one threshold. [claim:C096] [evidence:E019,E062]
The precision–recall curve and the average precision are read before the AUROC because 5.3% of the scored residues are positive: on such a label the visual reading of a ROC plot can be too favourable, while a precision–recall plot shows the share of true positives among the positive predictions [31]. [claim:C407] [evidence:E063,E023]
The unit of a pooled measure is one residue and not one protein, so every residue of every protein counts once and a model can be right about one residue of a protein and wrong about another. [claim:C097] [evidence:E019]
A pooled score is dominated by the proteins with many residues, which is why the macro scores come first. [claim:C098] [evidence:E019]
Three of the five measures are computed on pooled residues, the micro AUPR, the micro AUPR without fold 0 and the AUROC, the second of them on a subset of the same residues, and two are averages over proteins or clusters, so a model that is above another in all five measures is not above it in five independent measures. [claim:C412] [evidence:E019,E023]
The micro scores pool the scores of five models, one per fold, whose scales may differ, so micro AUPR is also given without fold 0. [claim:C099] [evidence:E019,E016]
The random level of a measure is its mean over 200 draws, in each of which every scored residue of the 44 proteins receives a score drawn uniformly at random, with seed 2026. [claim:C192] [evidence:E019,E029]
The figures show the ROC curve and the precision–recall curve of the pooled out-of-fold scores, written at fixed false-positive rates and fixed recall levels, and the curve of a model with three seeds is the mean of its three curves at the same points. [claim:C315] [evidence:E045]
At the residue level no interval is computed and no test is run: models are compared by placing their scores side by side, and the spread between training runs is shown as the standard deviation over three seeds, which are too few to give an interval. [claim:C100] [evidence:E005,E029]
Three comparisons of residue-level scores were declared before the runs, when the ranking of residues by the models was one of the questions of this study, in this order: DeepCoF-MCNN against ESM2+MCNN (C1), and ESM2+Pairformer+MCNN and ESM2+Geometry+MCNN each against ESM2+MCNN (C2 and C3); they are reported with the six models in the Results. A fourth comparison, ESM2+Probe+MCNN against ESM2+MCNN (C4), was added after the residue-level controls had shown that group Q matters (Section 3.2), so it is exploratory and is reported beside the declared ones. [claim:C101] [evidence:E005,E028]
The ranking by ESM2+MLP is set next to the random level of each measure, and no comparison is declared for it. [claim:C102] [evidence:E005,E035]
The question about AURKA is answered by the rule for AURKA, which was written before the scores of AURKA were read. [claim:C209] [evidence:E005,E035]
Every other comparison is exploratory, and no adjustment for the number of comparisons is made because no test is run. [claim:C210] [evidence:E005,E035]
The comparison of ESM2+MCNN with ESM2+MLP changes the network only, and the comparison of DeepCoF-MCNN with ESM2+MLP changes the network and adds the Boltz-2 groups, so the difference of the second is not assigned to either change; both are exploratory. [claim:C132] [evidence:E028]

### 2.7 Published models used for comparison

Two published predictors of ligand-binding residues were scored on the same 44 proteins and with the same measures as the six models, and they were run as they are, so no model of this subsection is trained, tuned or chosen here. [claim:C264] [evidence:E044]
LBS-pLM is the ESM-2 model with 650 million parameters that the two studies of the Introduction fine-tuned on ligand-binding residues of the LIGYSIS data set, and we ran the code and the released weights of its repository with the full UniProt sequence of each protein as input. [claim:C265] [evidence:E008,E009,E044]
A sequence longer than 1,022 residues was read in windows of 1,022 residues with a stride of 511 residues and the score of a residue is the mean over the windows that cover it, because the repository does not say what to do with a longer chain and four of the 44 proteins are longer. [claim:C266] [evidence:E044]
The repository lists the training and validation proteins of its data sets but does not say which file trained the released weights: of the 44 proteins, 10 are in the training list and 5 in the validation list of the filtered LIGYSIS data set and 30 are in the training list of the unfiltered one, 30 in the union, and AURKA is in none of the lists, so the scores of LBS-pLM are not out of fold for these proteins. [claim:C663] [evidence:E044,E083]
To remove this overlap from the comparison, the measures are also computed on the proteins of the 44 whose UniProt accession is in none of the three lists (the training and validation lists of the filtered data set and the training list of the unfiltered one), which are 14 proteins in 12 clusters, with 5,521 scored residues and 292 positive residues; only the accession is compared, so a relative of a listed protein is not removed. [claim:C664] [evidence:E044,E083]

P2Rank is a machine-learning tool that predicts ligand-binding sites from a protein structure; version 2.5.1 with the profile alphafold was run on the apo structures that Boltz-2 predicted for the 44 proteins (the structures of group G, with the confidence of Boltz-2 in the B-factor column), and the score of a residue is the probability column of its residue table. [claim:C268] [evidence:E043,E044]
The profile alphafold is the model that P2Rank offers for a predicted structure, which its web server added for the structures of the AlphaFold model database when no experimental structure is available [33,14]. [claim:C408] [evidence:E064,E065]
P2Rank was trained by its authors on other data, its overlap with the 44 proteins was not analysed, and it reads a predicted structure and not an experimental one. [claim:C269] [evidence:E044]
Neither model was trained for the label of this study, so the comparison shows how a general predictor of ligand-binding residues ranks the residues of this label and not how well it could rank them when trained for it. [claim:C270] [evidence:E044,E005]

### 2.8 Aurora kinase A: pockets, scoring rule, mutant forms and co-folding check

AURKA (UniProt O14965, 403 residues) is studied in detail: it is one of the 44 proteins, its cluster holds no other protein, and it lies in the test part of fold 2, so the model that scores it is trained and validated on other clusters. [claim:C665] [evidence:E025,E035]
Its pockets are defined from the ligands of the 200 usable structures among the 202 entries that the RCSB lists for it, and not only those with an Allosteric ligand, so that the nucleotides of the ATP pocket are included. [claim:C666] [evidence:E035,E036,E019]
A ligand copy is a group of at least 15 heavy atoms that is not part of a polymer chain, and its contact residues are the residues of its chain with a heavy atom within 4.0 Å of it, numbered in the UniProt sequence. [claim:C667] [evidence:E019,E035]
The 284 copies with at least one contact residue were linked in pairs when the Jaccard index of their contact residues is at least 0.5 (Equation 9) and were joined by single linkage into 9 groups, called pockets and numbered by decreasing size. [claim:C668] [evidence:E035,E036]

<p align="center"><i>J</i>(<i>A</i>, <i>B</i>) = |<i>A</i> ∩ <i>B</i>| / |<i>A</i> ∪ <i>B</i>| &emsp;&emsp; (9)</p>

In Equation 9, <i>A</i> and <i>B</i> are the sets of contact residues of two ligand copies. [claim:C669] [evidence:E035]
The ATP pocket is the pocket that holds the most copies of a nucleotide, and the target pocket is the second pocket by size; both rules were fixed before any score of AURKA was read and use no score of any model. [claim:C670] [evidence:E035]
The ATP pocket is pocket 1, with 235 copies, 102 of them nucleotides, and 56 residues, and the target pocket is pocket 2, with 36 copies of 32 ligand codes in 36 entries, 1 of them a nucleotide, and 14 residues. [claim:C671] [evidence:E035,E036]
The two pockets share 3 residues, and each of the other 7 pockets holds 4 copies or fewer. [claim:C672] [evidence:E035,E036]
The label of AURKA is not changed: the models are trained and scored on the single label, and the split of its 54 positive residues by pocket is used only to define the target. [claim:C673] [evidence:E035,E036]
The model is DeepCoF-MCNN with the weights that it has when AURKA is in the test part (fold 2), in each of the three training seeds, and the mutant forms are scored by the same weights and are never used in training. [claim:C674] [evidence:E028,E025,E039]
The 145 unknown residues of AURKA are not ranked and not counted, so the ranking holds the 258 scored residues, among which are all 14 residues of the target pocket and all 56 of the ATP pocket. [claim:C675] [evidence:E085,E082]
For <i>k</i> = 10, 15, 20, 30 and 50, <i>T</i><sub><i>k</i></sub> is the set of the <i>k</i> scored residues with the highest scores, and the precision and the recall of <i>T</i><sub><i>k</i></sub> for the residues <i>R</i> of the target pocket are given by Equations 10 and 11. [claim:C676] [evidence:E035]

<p align="center"><i>P</i><sub><i>k</i></sub> = |<i>T</i><sub><i>k</i></sub> ∩ <i>R</i>| / <i>k</i> &emsp;&emsp; (10)</p>

<p align="center"><i>C</i><sub><i>k</i></sub> = |<i>T</i><sub><i>k</i></sub> ∩ <i>R</i>| / |<i>R</i>| &emsp;&emsp; (11)</p>

In Equations 10 and 11, <i>R</i> is the set of the 14 residues of the target pocket; scores given at random give an expected recall of <i>k</i> / 258 and an expected precision of 14 / 258, and the whole scale of <i>k</i> is reported. [claim:C677] [evidence:E035,E036]
The average precision of the 258 scored residues, with the residues of <i>R</i> as positive, is also given, with 14 / 258 as its random level. [claim:C678] [evidence:E035,E036]
The expectation <i>k</i> × 14 / 258 treats the 258 scored residues as exchangeable, but the 14 residues of <i>R</i> are among the 54 residues of AURKA that the label marks positive and that the model is trained to rank high, so the number of the <i>k</i> highest scores that are positive residues of the label is reported too, with that count multiplied by 14 / 54, which is what the comparison expects once the ranking of the labelled residues is taken as given. [claim:C679] [evidence:E067,E035]
A third measure is the area under the ROC curve of the 11 residues of the second pocket only against the 53 of the ATP pocket only, the 3 shared residues being left out, which is 0.5 when the scores show no preference. [claim:C680] [evidence:E067,E035]

The mutant forms of AURKA are the distinct sets of substitutions that the headers of the 200 usable structures list for their polymer chains, in the numbering of UniProt and kept only when the amino acid replaced is the one of UniProt at that position. [claim:C681] [evidence:E039]
Of the 200 structures, 119 carry no substitution, 65 make 18 distinct mutant forms with 21 distinct substitutions, and 16 have no usable field; 2 substitutions cannot be placed on the UniProt sequence and are not used. [claim:C682] [evidence:E039]
The 16 forms that do not replace Asp274 of the DFG motif were scored, with features made as for the other proteins, and the wild type was run again through the whole chain as a control of the noise of the chain itself. [claim:C683] [evidence:E039,E042,E005]
For each seed and each <i>k</i>, <i>M</i> is the set of the Jaccard indices (Equation 9) between <i>T</i><sub><i>k</i></sub> of each mutant form and <i>T</i><sub><i>k</i></sub> of the wild type of the same seed, and <i>D</i> is the set of the Jaccard indices between <i>T</i><sub><i>k</i></sub> of the wild type of each of the two other seeds and <i>T</i><sub><i>k</i></sub> of the wild type of this seed. [claim:C684] [evidence:E039,E035]
The evaluation passes this part at <i>k</i> when the median of <i>M</i> is at least the median of <i>D</i>, so that a substitution moves the highest scores no more than the training seed does, and no threshold is set; seed 2026 is the declared reference and the other two seeds are shown in the same way. [claim:C685] [evidence:E039,E035]
The 16 forms were scored a second time with the group G of every form computed from the coordinates of the experimental structure 4J8N of AURKA (Section 2.9), either with the Boltz-2 confidence of each form kept in G (condition A) or with a constant in its place, the mean of the wild type (condition B); the residues without coordinates in 4J8N keep the Boltz-2 values of G, and the ESM-2 embeddings, the groups S and Q, the weights and the three seeds are those of the first run. [claim:C686] [evidence:E090]
With the Boltz-2 values of G the new run must give the scores of the 16 forms and of the wild type run again that are already reported in Section 3.6, in the three seeds, and the condition above is applied to conditions A and B in the same way. [claim:C687] [evidence:E090]

A separate check asks whether Boltz-2, run as a co-folding model, places a ligand into the second pocket of AURKA; it is a test of geometric plausibility and not independent evidence, because Boltz-2 is also the source of groups S, G and Q of DeepCoF-MCNN. [claim:C688] [evidence:E040]
Seven ligands were chosen before the run: five occupy the second pocket in crystal structures of four compound campaigns (codes 5DN, T4O, JRW, A6H and A5W), and two are negatives, tozasertib (code VX6), a ligand of the ATP pocket of AURKA, and ibuprofen (code IBP), a decoy that is not known to bind AURKA and was not checked. [claim:C689] [evidence:E040]
Each ligand was given to Boltz-2 with the sequence of AURKA, alone and with ADP as a second ligand, three samples each, and it is placed in the second pocket when at least 0.5 of its contact residues (a heavy atom within 4.0 Å of the ligand) lie in the 14 residues of the second pocket in at least two of the three samples of the first condition, the samples never being chosen by their confidence. [claim:C690] [evidence:E040,E005]
The rule was fixed before the run, no test is run, and if a negative ligand also enters the second pocket the check does not separate the two kinds of ligand. [claim:C691] [evidence:E040]
The 36 structures of the target pocket are used by no model and are not independent of the label, which is made from structures of the same kind, so they show that ligands are found at the 14 residues and do not test the label. [claim:C692] [evidence:E035,E036]

### 2.9 Pocket-level ranking of distal ligand-binding sites at two grouping scales

The main question is answered by ranking three-dimensional pockets instead of residues: for each kinase, whether at least one of the three highest-ranked candidate pockets, with the ATP pocket set aside, matches a pocket in which a drug-like ligand of the Kincore class Allosteric was observed. [claim:C693] [evidence:E071]
The rules for reference pockets and for matching were written in dated files before the reference pockets were built, the rules for predicted pockets before any score file was read for them, and the definitions of the ATP pocket and of the distance strata were corrected once after a check on the labels of AURKA, before any model score was used; these rules, which named single linkage at 8 Å as the main construction of candidates, were run on the scores of the models trained on the single label, and the grouping of residues into candidates was extended afterwards, as described below. [claim:C694] [evidence:E070,E071,E082,E089,E091]

The ligand copies of a protein were grouped into pockets as in Section 2.8 (threshold 0.5, without the limit of 15 heavy atoms), a pocket is a reference pocket when it holds at least one drug-like copy of the class Allosteric, and unknown residues are left out of every overlap between pockets. [claim:C695] [evidence:E070]
The ATP pocket is the pocket with the most nucleotide copies (without a nucleotide, the most copies of the ligand types of the ATP site), and its core is the set of residues that at least 25% of those copies contact. [claim:C696] [evidence:E070]
A reference pocket is placed in one of four strata by the share f of its residues in the ATP core and by the smallest distance d between heavy atoms of the pocket and of the core: T0 when f is at least 0.5; otherwise T1 when f is above 0 or d is below 5 Å; and, with f equal to 0, T2 for d from 5 Å to below 10 Å and T3 for d of 10 Å or more. [claim:C697] [evidence:E070]
This gave 256 pockets, of which 119 are reference pockets (3 in T0, 58 in T1, 23 in T2, 33 in T3 and 2 whose distance could not be measured), and the pocket measures are computed over the 43 kinases that have an ATP pocket and a reference pocket in T1 to T3, with 114 reference pockets. [claim:C698] [evidence:E070]
Of the 44 proteins, 21 have two or more reference pockets; beside the hit rates, the number of distinct reference pockets matched among the k highest-ranked candidates (coverage) and the original rank of the removed ATP candidate are reported. [claim:C699] [evidence:E070,E074]

For a method that scores residues, the 60 highest-scoring residues of a protein are the starting residues of the candidate pockets. [claim:C700] [evidence:E071,E089,E091]
Single linkage at 8 Å, the construction that the rules declared first, links two starting residues when any heavy atoms of the two lie within 8 Å of each other on the apo structure predicted by Boltz-2, and each connected group of at least 4 residues is a candidate. [claim:C701] [evidence:E071]
The starting residues were then grouped by mean-shift, the grouping of the results of the pocket ranking, and also by density peaks, whose values are given in Supplementary Table S25. [claim:C702] [evidence:E071,E089,E091]
In mean-shift, the position of a residue is the mean of the coordinates of its heavy atoms on the same structure, and the score function at a point x is the sum over the starting residues of the score of the residue times exp(−|x − c|² / 2σ²), with c the position of the residue and σ = 4 Å; each starting residue is moved to the score-weighted mean of the residues around it until the step is below 0.01 Å or after 500 steps, the points of arrival are taken in order of decreasing score function, and a point is kept as a peak when no kept peak lies within σ of it. [claim:C703] [evidence:E091]
A starting residue belongs to the peak for which the normalised weight exp(−|c − m|² / 2σ²) is the largest (m is the peak), and also to every other peak for which this weight is at least τ = 0.3, so that a residue may belong to more than one candidate. [claim:C704] [evidence:E091]
In density peaks [34], each starting residue is joined to the nearest starting residue of higher score if the heavy atoms of the two lie within 8 Å of each other on the apo structure predicted by Boltz-2, and otherwise opens a candidate. [claim:C705] [evidence:E071,E089]
In both groupings a candidate of at least 4 residues keeps its 10 highest-scoring residues and is scored by the mean of its 5 highest residue scores; the minimum of 4 residues was chosen by hand and no other value was tried. [claim:C706] [evidence:E071,E089,E091]
P2Rank, the only published predictor in this analysis, keeps its own pockets and their ranks, each cut to the 10 residues with its highest residue scores [32]. [claim:C707] [evidence:E071,E043]
The probe-only baseline uses no neural network: the score of a residue is the largest of its contact frequencies with the three probe fragments of group Q, for the fragments alone (c0) and with ADP (c1). [claim:C708] [evidence:E071]
A candidate matches a reference pocket when the Jaccard index of their residues, after the unknown residues are removed from both, is at least 0.25; the candidate that best matches the ATP core at this threshold, if one does, is removed before the ranks are counted, candidates that hold only unknown residues are removed in the same step, and each candidate and each reference pocket is matched at most once. [claim:C709] [evidence:E071]
The Top-k hit rate is the share of the 43 kinases in which at least one reference pocket of T1 to T3 is matched among the k highest-ranked candidates; Top-3 is the main value, Top-1, Top-5 and Top-10 are given beside it, and each stratum is also scored over the kinases that have a reference pocket in it. [claim:C710] [evidence:E071]
For a method with one run a 95% interval comes from 1,000 resamples of the sequence clusters (seed 2026), and for the models of this study the mean and standard deviation over the three training seeds are given; no test is run. [claim:C711] [evidence:E071]

The rules declared single linkage at 8 Å as the main construction. [claim:C712] [evidence:E071]
With it the two trained models offered 1.1 to 1.2 candidates per kinase, so that Top-1, Top-3, Top-5 and Top-10 were equal or nearly so, whereas density peaks, run as an exploratory check, gave them 3.8 to 4.4. [claim:C713] [evidence:E084,E089]
Density peaks was then made the main construction, and mean-shift was run with a width and an assignment fixed before its run, after a first run of the same setting, against a criterion written before the run for replacing density peaks, which it did not meet; the author then chose mean-shift as the grouping of the results, after the results of both had been seen and because its Top-10 hit rates were higher, which it reaches with more candidates per kinase. [claim:C714] [evidence:E089,E091]
Mean-shift was chosen on the 43 kinases and the 114 reference pockets that had been seen, so its results are not results fixed before the data; a grid of σ from 3 to 6 Å with hard assignment or τ = 0.3 shows its sensitivity (Supplementary Table S23), and single linkage is reported beside it (Supplementary Table S24). [claim:C715] [evidence:E091]
Mean-shift, density peaks and single linkage were run on both the sequence-cluster and the domain-cluster split, in the comparison of the two splits in Section 3.4; peeling was run on the sequence-cluster split alone. [claim:C716] [evidence:E091]

DeepCoF-MCNN is the model of this analysis; its scores from the domain-cluster folds, and those of ESM2+Probe+MCNN (below), go through the same rules in the comparison of the two splits in Section 3.4, and every other pocket result uses the sequence-cluster folds. [claim:C717] [evidence:E072,E082]
ESM2+Probe+MCNN, which receives the group Q alone, was added as a comparison after the residue-level controls had shown that group Q matters (shuffling it cost the largest part of the gain of the main model in the macro AUPR over clusters, Section 3.2); it goes through the same rules, its pocket results are exploratory, and neither model is said to rank pockets better than the other. [claim:C718] [evidence:E082,E072]

The rules also declared checks that each change one setting: 40 and 100 starting residues, Jaccard thresholds of 0.1 and 0.5 for the removal of the ATP candidate and for the match, and the mean instead of the largest contact frequency in the probe-only baseline (Supplementary Tables S10 to S14, summarised in Supplementary Table S24); they were declared for single linkage and were run with it. [claim:C719] [evidence:E071,E074]
After the results under single linkage had been seen, other ways of building and matching candidates were run as exploratory checks, each with its rules written in a dated file before the run. [claim:C720] [evidence:E073,E078]
Candidates were built by the linkage at 8 Å or 5 Å, or by peeling (the highest-scoring unused starting residue takes the unused starting residues within 8 Å of it, a group of at least 4 residues becomes a candidate that keeps its 10 highest-scoring residues, and the step is repeated); a candidate was matched by the Jaccard rule or when the centres of the heavy atoms of the two residue sets lay within 8 Å or 4 Å, and each of the nine combinations of linkage at 8 Å, linkage at 5 Å and peeling with the three matches has a baseline of uniform random residue scores (mean of 20 draws, seed 2026) (Supplementary Tables S1 to S9), and single linkage at 6 Å with the Jaccard match was run beside them (Supplementary Table S18). [claim:C721] [evidence:E073,E078]
A further check kept the unknown residues of the classes A and C (a non-drug-like ligand, and a drug-like molecule without a Kincore label) in the candidates and in the match, leaving out only the unknown residues that no usable structure resolves, with the reference pockets as they are and reduced to the verified residues; like the declared checks it was run with single linkage (Supplementary Table S20). [claim:C722] [evidence:E078]

As a check on the use of a predicted structure, the pockets of AURKA were also built on the experimental structure 4J8N (chain A, 3.135 Å, no ligand and no polymer partner; it was the only entry of AURKA for which the RCSB listed no non-polymer group other than water on 2026-12-06, and it carries Asp at position 287, so it is the T287D form and not the wild type). [claim:C723] [evidence:E090]
The scores were left as they are; only the structure used to link the residues and the input of P2Rank 2.5.1 (profile default) were changed, the residues without coordinates were left out of the ranking before the 60 highest-scoring residues were taken, and all 54 residues of the reference pockets have coordinates. [claim:C724] [evidence:E090]
The structure is not among those of the study and its resolution is above the limit of 3.0 Å used for them, an exception written in the rules of the check; the rules were written in a dated file before the model scores were read, with two additions made after the first audit and after the first build of the mutant forms stopped, both before any model score, and the check was run for AURKA only, with single linkage and density peaks, and mean-shift was added in a second run whose rules were written in a dated file before it. [claim:C725] [evidence:E090,E091]

### 2.10 Implementation and computing environment

The embedding and the training were run on one server with an NVIDIA GeForce RTX 4060 Ti GPU of 16 GB in an environment with torch 2.5.1 (CUDA 12.1) [35], transformers 4.48.1 [36], numpy 2.3.4 and scikit-learn 1.7.2 [30], with the model weights read offline, and Boltz-2 was run on the same server in the environment described above. [claim:C103] [evidence:E016,E037,E041]
AURKA is scored by a script that uses the same average-precision function as the other scores. [claim:C183] [evidence:E019,E035]
The ESM-2 embedding of 117 proteins, which include the 44, took 11 s, and the training of one fold of one run took 1 to 10 s. [claim:C726] [evidence:E083,E086]

### 2.11 Independent test on six long kinases

Six human kinases that Kincore lists with a drug-like ligand of the class Allosteric, and that were left out of the 44 because their sequences are longer than 1,132 residues (1,161 to 1,711), form a separate independent test: EGFR (P00533), ALK (Q9UM73), IGF1R (P08069), GAK (O14976), BMP2K (Q9NSY1) and CDC42BPB (Q9Y5S2). [claim:C727] [evidence:E087]
They were chosen by two rules written before any model was run on them: none of them has a hit with a sequence identity of at least 0.30 and a coverage of at least 0.8 on both sequences to any of the 44 proteins in the MMseqs2 search of Section 2.2, the only hit of any of the six, that of CDC42BPB, being a mouse protein that is not among the 44, and each has at least one drug-like positive residue. [claim:C728] [evidence:E087]
No residue of these proteins and of no protein linked to them was used for training, early stopping or the choice of any setting, so the models of every fold meet them for the first time. [claim:C729] [evidence:E087]
Four further kinases left out of the 44 were not used, two because they are linked to kinases of the Boltz-2 set of 58 and two because they have no drug-like ligand. [claim:C730] [evidence:E087]
Boltz-2 cannot be run on a 16 GB GPU for these lengths, so each protein was cut to a window of 560 consecutive residues of its UniProt sequence, centred on the middle of the smallest segment that holds the protein kinase domain of UniProt and every positive residue of the Kincore table: residues 584 to 1143 for EGFR, 964 to 1523 for ALK, 808 to 1367 for IGF1R and 1 to 560 for GAK, BMP2K and CDC42BPB. [claim:C731] [evidence:E087]
The input of the models is the cut sequence (ESM-2 embedding, Boltz-2 apo structure, groups S, G and Q, with positions written in the numbering of UniProt), so the two ends of a window lack the context of the whole chain, and a window may cut a larger structure. [claim:C732] [evidence:E087]
The reference pockets and their strata were built by the rules of Section 2.9 from every ligand copy of the structures that Kincore lists for the six accessions, including 102 entries added for this purpose, a pocket counting only when all its residues lie in the window, and the denominators were fixed before any score was read: 6 kinases and 9 reference pockets, 4 in the stratum T1, 2 in T2 and 3 in T3. [claim:C733] [evidence:E087]
Seven of the nine pockets rest on one ligand copy, and the pocket of CDC42BPB has 2 residues, so that a match with a candidate of at least 4 residues is hard for it. [claim:C734] [evidence:E087]
DeepCoF-MCNN and ESM2+Probe+MCNN were trained again on the single label with the settings and the three seeds of the main study, which are not changed, and each cut sequence is scored by the mean of the sigmoid scores of the five models of the five folds, because no checkpoint is stored; these scores are therefore not out-of-fold scores and their values are not set beside Table 11. [claim:C735] [evidence:E087,E088]
P2Rank and the probe-only baselines are those of Section 2.9, run on the cut sequences. [claim:C736] [evidence:E087]
Candidates are built by mean-shift (σ = 4 Å, τ = 0.3), the grouping of the results of the main study, by density peaks at 8 Å and by single linkage at 8 Å; the last two were run first, with no main construction among them, because single linkage gave about one candidate per kinase in the main study, and mean-shift was run afterwards with the setting of the main study, its rules being written in a dated file before the run; the Top-1, Top-3 and Top-10 hit rates are shares of the six kinases and no test and no interval is computed. [claim:C737] [evidence:E087]
Two controls were declared: the out-of-fold scores of the runs made again must equal those stored for the same seeds, and the wild-type sequence of AURKA, run again through the whole chain, must give the stored scores of fold 2. [claim:C738] [evidence:E087]
Declared before the run: about one candidate per kinase by single linkage and 3 to 6 by density peaks and none for mean-shift; no conclusion on the order of the models; and no residue among the 10 highest scores in the 25 positions at either end of a window. [claim:C739] [evidence:E087]

## 3 Results

### 3.1 Residue-level measures of the six models and ablation of the multi-scale block

Table 4 gives the six models of Table 3 on the 18,683 scored residues of the 44 proteins (984 positive, 5.27%). [claim:C740] [evidence:E083]

**Table 4. The six models of Table 3 on the single label, 18,683 scored residues of 44 proteins, evaluated by AUPR and AUROC (mean ± standard deviation over three training seeds; the validation AUPR is that of the validation parts of the folds and is not on the same proteins as the test measures)**

| Model | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---|---|---|---|---|---|
| ESM2+MLP | 86,337 | 0.0658 ± 0.0049 | 0.0869 ± 0.0045 | 0.1104 ± 0.0043 | 0.0874 ± 0.0049 | 0.0517 ± 0.0007 | 0.6627 ± 0.0124 |
| ESM2+MCNN | 124,289 | 0.0643 ± 0.0027 | 0.0874 ± 0.0043 | 0.1105 ± 0.0060 | 0.0790 ± 0.0113 | 0.0503 ± 0.0023 | 0.6215 ± 0.0425 |
| ESM2+Pairformer+MCNN | 236,227 | 0.0918 ± 0.0096 | 0.1266 ± 0.0100 | 0.1458 ± 0.0087 | 0.1157 ± 0.0180 | 0.0768 ± 0.0090 | 0.7151 ± 0.0431 |
| ESM2+Geometry+MCNN | 131,969 | 0.0670 ± 0.0010 | 0.0932 ± 0.0024 | 0.1140 ± 0.0027 | 0.0819 ± 0.0059 | 0.0532 ± 0.0028 | 0.6542 ± 0.0180 |
| ESM2+Probe+MCNN | 130,689 | 0.0949 ± 0.0087 | 0.1239 ± 0.0082 | 0.1488 ± 0.0102 | 0.0853 ± 0.0150 | 0.0664 ± 0.0128 | 0.5663 ± 0.0565 |
| DeepCoF-MCNN | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |

In Table 4 DeepCoF-MCNN had the highest value in five of the six columns, with a macro AUPR over clusters of 0.1455 ± 0.0083 against a random level of 0.0559, which is 2.6 times; in the AUROC ESM2+Pairformer+MCNN was highest, with 0.7151 ± 0.0431 against 0.6776 ± 0.0415. [claim:C741] [evidence:E083]
The sequence-only model ESM2+MLP had a macro AUPR over clusters of 0.0869 ± 0.0045 against 0.0559, which is 1.6 times, and an AUROC of 0.6627 ± 0.0124 against 0.4998. [claim:C742] [evidence:E083]
The random level, the mean of 200 draws of uniform random scores, was 0.0559 in the macro AUPR over clusters, 0.0766 in the macro AUPR over proteins, 0.0532 in the micro AUPR, 0.0339 in the micro AUPR without fold 0 and 0.4998 in the AUROC. [claim:C743] [evidence:E083]

The three comparisons declared before the runs, C1 to C3, and the comparison C4 that was added later gave the following differences in the five test measures, in the order macro AUPR over clusters, macro AUPR over proteins, micro AUPR, micro AUPR without fold 0 and AUROC. [claim:C744] [evidence:E083]
C1, DeepCoF-MCNN against ESM2+MCNN: +0.0581, +0.0612, +0.0520, +0.0563 and +0.0561, each larger than the larger standard deviation of the two models. [claim:C745] [evidence:E083]
C2, ESM2+Pairformer+MCNN against ESM2+MCNN: +0.0392, +0.0353, +0.0367, +0.0265 and +0.0936, each larger than the larger standard deviation. [claim:C746] [evidence:E083]
C3, ESM2+Geometry+MCNN against ESM2+MCNN: +0.0058, +0.0035, +0.0029, +0.0029 and +0.0327, larger than the larger standard deviation in the macro AUPR over clusters and in the micro AUPR without fold 0 only. [claim:C747] [evidence:E083]
The fourth comparison, C4, was added after the residue-level controls and is exploratory. [claim:C748] [evidence:E083]
C4, ESM2+Probe+MCNN against ESM2+MCNN: +0.0365, +0.0383, +0.0063, +0.0161 and −0.0552, larger than the larger standard deviation in the two macro AUPRs and in the micro AUPR without fold 0, and negative in the AUROC. [claim:C749] [evidence:E083]
ESM2+Probe+MCNN had the second highest macro AUPR over proteins (0.1488 ± 0.0102) and the lowest AUROC of the six models (0.5663 ± 0.0565). [claim:C750] [evidence:E083]

With the labels of the training and validation proteins permuted among their scored residues (seed 2026, one run), the main model had 0.0599 in the macro AUPR over clusters, 0.0805 in the macro AUPR over proteins, 0.0523 in the micro AUPR, 0.0325 in the micro AUPR without fold 0 and 0.5294 in the AUROC, within 0.004 of the random level in the four AUPRs and 0.030 above it in the AUROC, and far below the 0.1455 ± 0.0083 of the macro AUPR over clusters with the true labels. [claim:C751] [evidence:E083]

The multi-scale block of DeepCoF-MCNN was tested in 19 settings: seven sets of windows (2,4,8; 4,8; 4,8,16; 4,8,16,32; 4,8,16,32,64; 8,16,32; 16,32,64) at the block width of 1,280, and four of them (4,8; 4,8,16; 4,8,16,32; 4,8,16,32,64) also at the widths 64, 128 and 256, each trained on the same five folds with the same three seeds and recipe, which makes 57 trained runs of five folds. [claim:C752] [evidence:E083,E038]
A rule fixed before the comparison decides whether a setting replaces the default: its mean validation AUPR must exceed that of the default by more than the standard deviation of the default over the seeds; the main model was fixed before any model was trained and keeps the windows 4, 8 and 16, so the rule is a check of this choice, and the test scores are not used for it. [claim:C753] [evidence:E083,E038]
The default, the windows 4, 8 and 16 at the width of 1,280, had a validation AUPR of 0.1161 ± 0.0043 over the seeds. [claim:C754] [evidence:E083,E038]
The windows are compared in Table 5 and Figure 1, the block widths in Table 6 and Figure 2, and the twelve settings at the smaller widths together with the four sets of windows that were run at every width in Table 7. [claim:C755] [evidence:E083,E038]

Table 5 gives the seven sets of windows at the block width of 1,280, each row being one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues, and the width of 1,280 being the width of the ESM-2 embedding. [claim:C756] [evidence:E083]

**Table 5. Seven sets of windows of the multi-scale block of DeepCoF-MCNN at the block width of 1,280, evaluated by validation AUPR, its difference from the default and the five test measures of Table 11 (mean ± standard deviation over three training seeds; the difference is that of the means of the seeds before rounding)**

| Windows | Parameters | Validation AUPR | Difference from the default | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---|---:|---|---|---|---|---|
| 4, 8 | 228,547 | 0.1224 ± 0.0024 | +0.0062 | 0.1355 ± 0.0017 | 0.1656 ± 0.0026 | 0.1289 ± 0.0149 | 0.0947 ± 0.0039 | 0.6546 ± 0.0450 |
| 2, 4, 8 | 232,387 | 0.1180 ± 0.0022 | +0.0018 | 0.1384 ± 0.0103 | 0.1678 ± 0.0106 | 0.1259 ± 0.0248 | 0.1084 ± 0.0135 | 0.6577 ± 0.0876 |
| 4, 8, 16 (default) | 250,307 | 0.1161 ± 0.0043 | – | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |
| 8, 16, 32 | 286,147 | 0.1164 ± 0.0019 | +0.0003 | 0.1350 ± 0.0052 | 0.1644 ± 0.0064 | 0.1157 ± 0.0336 | 0.0902 ± 0.0062 | 0.6264 ± 0.0955 |
| 16, 32, 64 | 357,827 | 0.1162 ± 0.0016 | +0.0000 | 0.1400 ± 0.0082 | 0.1672 ± 0.0079 | 0.1254 ± 0.0234 | 0.0919 ± 0.0162 | 0.6427 ± 0.0563 |
| 4, 8, 16, 32 | 292,547 | 0.1153 ± 0.0024 | −0.0008 | 0.1401 ± 0.0047 | 0.1680 ± 0.0054 | 0.1271 ± 0.0289 | 0.1037 ± 0.0034 | 0.6516 ± 0.0859 |
| 4, 8, 16, 32, 64 | 375,747 | 0.1176 ± 0.0030 | +0.0015 | 0.1360 ± 0.0084 | 0.1651 ± 0.0063 | 0.1284 ± 0.0147 | 0.0974 ± 0.0079 | 0.6926 ± 0.0208 |

The validation AUPR of the seven rows ranged from 0.1153 to 0.1224, the highest being the windows 4, 8 and the default having 0.1161 ± 0.0043, a gain of 0.0062 against the standard deviation of 0.0043 of the default. [claim:C757] [evidence:E083,E038]
In the test columns the windows 4, 8 were below the default in the five measures, the macro AUPR over clusters of the seven rows ranged from 0.1350 to 0.1455, and the highest was that of the default, 0.1455 ± 0.0083. [claim:C758] [evidence:E083]

![Figure 1](figures/figure1_mcnn_windows.png)

**Figure 1. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the seven sets of windows of Table 5 on the 44 proteins (mean of the curves of three training seeds; the seven sets differ in colour and in line style; grey dashed line, random level)**

Figure 1 shows the curves behind the AUROC and the micro AUPR of Table 5: at a recall of 0.005 the precision of the seven sets ranged from 0.4338 to 0.7778, the lowest being that of the default, at a recall of 0.10 from 0.2021 to 0.2439, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.4062 to 0.4641. [claim:C759] [evidence:E083]

Table 6 gives the four block widths at the default windows 4, 8 and 16, a width being the number of numbers that the block keeps for each residue, so that a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block. [claim:C760] [evidence:E083]

**Table 6. Four block widths of the multi-scale block of DeepCoF-MCNN at the default set of windows (4, 8 and 16), evaluated by validation AUPR, its difference from the default and the five test measures of Table 11 (mean ± standard deviation over three training seeds; the difference is that of the means of the seeds before rounding)**

| Block width | Parameters | Validation AUPR | Difference from the default | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---:|---:|---|---:|---|---|---|---|---|
| 64 | 120,707 | 0.0828 ± 0.0032 | −0.0333 | 0.1061 ± 0.0022 | 0.1266 ± 0.0066 | 0.0841 ± 0.0104 | 0.0549 ± 0.0013 | 0.6359 ± 0.0750 |
| 128 | 213,827 | 0.0832 ± 0.0053 | −0.0329 | 0.1031 ± 0.0028 | 0.1255 ± 0.0038 | 0.0854 ± 0.0174 | 0.0631 ± 0.0047 | 0.6237 ± 0.0923 |
| 256 | 400,067 | 0.0862 ± 0.0027 | −0.0299 | 0.1116 ± 0.0065 | 0.1359 ± 0.0058 | 0.0747 ± 0.0118 | 0.0594 ± 0.0042 | 0.5299 ± 0.0558 |
| 1,280 (default) | 250,307 | 0.1161 ± 0.0043 | – | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |

The width of 1,280 had the highest validation AUPR (0.1161 ± 0.0043 against 0.0828 to 0.0862) and the highest macro AUPR over clusters (0.1455 ± 0.0083 against 0.1031 to 0.1116), and the AUROC of the width 256 was 0.5299 ± 0.0558 against 0.6776 ± 0.0415 at the width 1,280. [claim:C761] [evidence:E083]

![Figure 2](figures/figure2_mcnn_width.png)

**Figure 2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the four block widths of Table 6 on the 44 proteins (mean of the curves of three training seeds; grey dashed line, random level)**

Figure 2 shows the curves behind the AUROC and the micro AUPR of Table 6: at a recall of 0.005 the precision of the four widths ranged from 0.1350 to 0.4338, at a recall of 0.10 from 0.1049 to 0.2374, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.2822 to 0.4461, the highest value of each being that of the width 1,280. [claim:C762] [evidence:E083]

Table 7 gives the validation AUPR and the macro AUPR over clusters of the four sets of windows that were run at every width, each row being one set of windows and each column one block width; the columns of the width 1,280 hold the values of four rows of Table 5. [claim:C763] [evidence:E083]

**Table 7. Validation AUPR and macro AUPR over clusters of four block widths for each of the four sets of windows that were run at every width (mean ± standard deviation over three training seeds)**

| Windows | Validation AUPR, width 64 | Validation AUPR, width 128 | Validation AUPR, width 256 | Validation AUPR, width 1,280 | Macro AUPR over clusters, width 64 | Macro AUPR over clusters, width 128 | Macro AUPR over clusters, width 256 | Macro AUPR over clusters, width 1,280 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4, 8 | 0.0875 ± 0.0021 | 0.0850 ± 0.0058 | 0.0917 ± 0.0014 | 0.1224 ± 0.0024 | 0.1002 ± 0.0052 | 0.1067 ± 0.0048 | 0.1108 ± 0.0106 | 0.1355 ± 0.0017 |
| 4, 8, 16 (default) | 0.0828 ± 0.0032 | 0.0832 ± 0.0053 | 0.0862 ± 0.0027 | 0.1161 ± 0.0043 | 0.1061 ± 0.0022 | 0.1031 ± 0.0028 | 0.1116 ± 0.0065 | 0.1455 ± 0.0083 |
| 4, 8, 16, 32 | 0.0815 ± 0.0039 | 0.0812 ± 0.0019 | 0.0902 ± 0.0012 | 0.1153 ± 0.0024 | 0.1070 ± 0.0041 | 0.1056 ± 0.0015 | 0.1100 ± 0.0125 | 0.1401 ± 0.0047 |
| 4, 8, 16, 32, 64 | 0.0867 ± 0.0049 | 0.0826 ± 0.0020 | 0.0905 ± 0.0083 | 0.1176 ± 0.0030 | 0.1044 ± 0.0075 | 0.1105 ± 0.0062 | 0.1049 ± 0.0079 | 0.1360 ± 0.0084 |

In each of the four sets of windows the width of 1,280 had the highest validation AUPR and the highest macro AUPR over clusters, and the four validation AUPRs at that width (0.1153 to 0.1224) were above the twelve values at the widths 64, 128 and 256 (0.0812 to 0.0917), as were the macro AUPRs over clusters (0.1355 to 0.1455 against 0.1002 to 0.1116). [claim:C764] [evidence:E083,E038]

The choice between the settings uses the validation AUPR alone; the test columns are given so that the reader can see them, and they are not used for the choice. [claim:C765] [evidence:E038]
The seven sets of windows run at the block width of 1,280 had validation AUPRs from 0.1153 to 0.1224, while the twelve settings at the widths 64, 128 and 256 had 0.0812 to 0.0917, so the width of the block separates the settings and the windows do much less. [claim:C766] [evidence:E083,E038]
The test scores agree with the width: at the default windows the width of 1,280 had a macro AUPR over clusters of 0.1455 ± 0.0083 against 0.1031 to 0.1116 for the three smaller widths. [claim:C767] [evidence:E083]
The rule was passed by one of the 19 settings, the windows 4,8 at the width of 1,280, with a gain of 0.0062 against a standard deviation of 0.0043, and the rule therefore selects that setting. [claim:C768] [evidence:E083,E038]
The test scores of the selected setting are lower than those of the default in the five measures (0.1355 against 0.1455 in the macro AUPR over clusters and 0.6546 against 0.6776 in the AUROC), so they do not argue for changing the main model, and the validation part of a fold holds 6 to 8 proteins, so a gain of 0.0062 in validation AUPR is read as small and not as a ranking. [claim:C769] [evidence:E083,E038]
No model of the study has the block removed from a network with Boltz-2 groups, so the settings show how the block should be set and the comparison of ESM2+MLP with ESM2+MCNN, which differ also in a layer that reduces the embedding to 64 numbers, is the only measure of what the block adds. [claim:C770] [evidence:E083]

### 3.2 Controls for the Boltz-2 groups

Table 8 gives the controls of the Boltz-2 groups of the main model: each group shuffled across proteins, the three groups shuffled together, and an ESM2+MCNN with as many parameters as the main model and no Boltz-2 input. [claim:C771] [evidence:E083]

**Table 8. Controls for the Boltz-2 groups of DeepCoF-MCNN: each group shuffled across proteins, the three shuffled together, and an ESM2+MCNN of the same size with no Boltz-2 input (mean ± standard deviation over three training seeds)**

| Model | Parameters | Validation AUPR | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---|---|---|---|---|---|
| DeepCoF-MCNN | 250,307 | 0.1161 ± 0.0043 | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.1066 ± 0.0081 | 0.6776 ± 0.0415 |
| DeepCoF-MCNN, S shuffled across proteins | 250,307 | 0.0980 ± 0.0076 | 0.1282 ± 0.0110 | 0.1548 ± 0.0099 | 0.1015 ± 0.0250 | 0.0768 ± 0.0114 | 0.6015 ± 0.0390 |
| DeepCoF-MCNN, G shuffled across proteins | 250,307 | 0.1177 ± 0.0064 | 0.1451 ± 0.0088 | 0.1717 ± 0.0042 | 0.1148 ± 0.0178 | 0.0986 ± 0.0074 | 0.6111 ± 0.0252 |
| DeepCoF-MCNN, Q shuffled across proteins | 250,307 | 0.0877 ± 0.0066 | 0.1182 ± 0.0029 | 0.1375 ± 0.0076 | 0.1072 ± 0.0211 | 0.0760 ± 0.0026 | 0.6826 ± 0.0923 |
| DeepCoF-MCNN, SGQ shuffled across proteins | 250,307 | 0.0658 ± 0.0025 | 0.0866 ± 0.0065 | 0.1085 ± 0.0086 | 0.0692 ± 0.0185 | 0.0480 ± 0.0013 | 0.5711 ± 0.1098 |
| ESM2+MCNN | 124,289 | 0.0643 ± 0.0027 | 0.0874 ± 0.0043 | 0.1105 ± 0.0060 | 0.0790 ± 0.0113 | 0.0503 ± 0.0023 | 0.6215 ± 0.0425 |
| ESM2+MCNN, windows 4,8,16,32,64 (size control) | 249,729 | 0.0626 ± 0.0016 | 0.0879 ± 0.0049 | 0.1102 ± 0.0056 | 0.0837 ± 0.0033 | 0.0505 ± 0.0027 | 0.6573 ± 0.0041 |

Shuffling the three groups lowered the macro AUPR over clusters of the main model from 0.1455 ± 0.0083 to 0.0866 ± 0.0065, the value of ESM2+MCNN (0.0874 ± 0.0043). [claim:C772] [evidence:E083]
Shuffling group Q lowered it to 0.1182 ± 0.0029, by 0.0273, shuffling group S to 0.1282 ± 0.0110, by 0.0173, and shuffling group G left it at 0.1451 ± 0.0088. [claim:C773] [evidence:E083]
In the micro AUPR without fold 0 the main model had 0.1066 ± 0.0081, and it fell by 0.0298 when S was shuffled, 0.0306 when Q was shuffled, 0.0080 when G was shuffled and 0.0586 when the three were shuffled. [claim:C774] [evidence:E083]

The size control, an ESM2+MCNN with the windows 4, 8, 16, 32 and 64 and 249,729 parameters, had a macro AUPR over clusters of 0.0879 ± 0.0049, at the level of ESM2+MCNN (0.0874 ± 0.0043) and 0.0576 below the main model, and an AUROC of 0.6573 ± 0.0041 against 0.6215 ± 0.0425. [claim:C775] [evidence:E083]

A shuffle destroys the information of a group about the protein and at the same time the correspondence of the group with the positions along the chain of that protein, so the controls do not separate these two. [claim:C776] [evidence:E083]

### 3.3 Comparison with published models

Table 9 gives four measures for DeepCoF-MCNN, ESM2+Probe+MCNN and the two published models, LBS-pLM and P2Rank, on the 44 proteins. [claim:C777] [evidence:E083,E044]

**Table 9. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models on the 44 proteins, evaluated by AUPR and AUROC (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |
|---|---|---|---|---|---|
| DeepCoF-MCNN | 3 seeds | 0.1455 ± 0.0083 | 0.1717 ± 0.0060 | 0.1310 ± 0.0199 | 0.6776 ± 0.0415 |
| ESM2+Probe+MCNN | 3 seeds | 0.1239 ± 0.0082 | 0.1488 ± 0.0102 | 0.0853 ± 0.0150 | 0.5663 ± 0.0565 |
| LBS-pLM (published) | 1 | 0.0708 | 0.1002 | 0.0782 | 0.6403 |
| P2Rank (published, probability) | 1 | 0.0781 | 0.1144 | 0.0691 | 0.5867 |

![Figure 3](figures/figure3_curves_44.png)

**Figure 3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of DeepCoF-MCNN and ESM2+Probe+MCNN (mean of the curves of three training seeds) and of two published models (one run each) on the 44 proteins (grey dashed line, random level)**

Figure 3 shows the curves of the four models: the ROC curve of DeepCoF-MCNN was above the curves of both published models at 17 of the 18 inner false-positive rates of the grid and its precision–recall curve at 17 of the 18 recall levels, and the curves of ESM2+Probe+MCNN were above both at 10 of 18 and 10 of 18. [claim:C778] [evidence:E083,E080]

Each published model was run once, because it was not trained here and no training seed applies to it, and the scores of LBS-pLM are not out of fold for the proteins that are in its lists (Methods). [claim:C779] [evidence:E044]

The macro AUPR over clusters was 0.0708 for LBS-pLM and 0.0781 for P2Rank, against 0.1455 ± 0.0083 for DeepCoF-MCNN and a random level of 0.0559. [claim:C780] [evidence:E083]
The micro AUPR was 0.0782 for LBS-pLM and 0.0691 for P2Rank, against 0.1310 ± 0.0199 for DeepCoF-MCNN and a random level of 0.0532, and the AUROC was 0.6403 and 0.5867, against 0.6776 ± 0.0415 and a random level of 0.4998. [claim:C781] [evidence:E083]
DeepCoF-MCNN was above LBS-pLM and P2Rank in all four measures, and both published models were above the random level in all four. [claim:C782] [evidence:E083]

ESM2+Probe+MCNN was above both published models in the two macro AUPRs (0.1239 ± 0.0082 and 0.1488 ± 0.0102) and in the micro AUPR (0.0853 ± 0.0150), but its AUROC, 0.5663 ± 0.0565, was below that of both and 0.0665 above the random level. [claim:C783] [evidence:E083]
Table 10 gives the same measures on the 14 proteins of the 44 whose UniProt accession is in none of the lists of the LBS-pLM repository (Methods): 12 clusters, 5,521 scored residues and 292 positive residues. [claim:C784] [evidence:E083,E044]

**Table 10. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models on the 14 proteins that are in none of the lists of the LBS-pLM repository (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |
|---|---|---|---|---|---|
| DeepCoF-MCNN | 3 seeds | 0.2051 ± 0.0154 | 0.2116 ± 0.0205 | 0.1767 ± 0.0452 | 0.7505 ± 0.0432 |
| ESM2+Probe+MCNN | 3 seeds | 0.1464 ± 0.0064 | 0.1587 ± 0.0060 | 0.0940 ± 0.0243 | 0.6010 ± 0.0533 |
| LBS-pLM (published) | 1 | 0.0833 | 0.1027 | 0.0836 | 0.6564 |
| P2Rank (published, probability) | 1 | 0.0917 | 0.1239 | 0.0780 | 0.6229 |

On these 14 proteins the macro AUPR over clusters was 0.0833 for LBS-pLM and 0.0917 for P2Rank, against 0.2051 ± 0.0154 for DeepCoF-MCNN and 0.1464 ± 0.0064 for ESM2+Probe+MCNN, and the AUROC was 0.6564 and 0.6229, against 0.7505 ± 0.0432 and 0.6010 ± 0.0533. [claim:C785] [evidence:E083]
The subset is small, AURKA is one of its 14 proteins, the scores move with a few proteins, and no interval and no test is given. [claim:C786] [evidence:E083]
These comparisons with the published models are exploratory: no test is run, each published model has one run, and neither model was trained for the label of this study. [claim:C787] [evidence:E044]

### 3.4 Ranking of distal ligand-binding pockets

Table 11 gives the Top-k hit rates on the 43 kinases with candidates built by mean-shift, Table 12 gives them by stratum and Table 13 compares the sequence-cluster and the domain-cluster folds, with the construction of candidates and the match of Section 2.9. [claim:C788] [evidence:E084,E089,E091]
DeepCoF-MCNN is the model of the analysis; ESM2+Probe+MCNN, the model with group Q alone, was added to the pocket ranking as a comparison once group Q was seen to matter at the residue level, shuffling it having cost the largest part of the gain of the main model in the macro AUPR over clusters (Section 3.2), and it is listed after DeepCoF-MCNN in the tables. [claim:C789] [evidence:E084]
Mean-shift is the grouping of the results of this section; the author chose it after the tables of single linkage at 8 Å, the construction declared first, and of density peaks had been seen, on the same 43 kinases and 114 reference pockets, so its values are not those of a rule fixed before the results; the values of density peaks are in Supplementary Table S25 and those of single linkage and of the checks declared with it in Supplementary Table S24. [claim:C790] [evidence:E084,E089,E091]
On the sequence-cluster split DeepCoF-MCNN placed a reference pocket among its three best candidates for 0.326 ± 0.047 of the 43 kinases and ESM2+Probe+MCNN for 0.202 ± 0.059, against 0.209 for P2Rank and 0.233 and 0.279 for the probe-only baselines without and with ADP (Table 11). [claim:C791] [evidence:E084,E091]

**Table 11. Top-k pocket hit rate on 43 kinases with 114 reference pockets, with candidates of the methods that score residues built by mean-shift (σ = 4 Å, τ = 0.3) (one run for the methods not trained here, or mean ± standard deviation over three training seeds for DeepCoF-MCNN and the added comparison ESM2+Probe+MCNN, which were trained on the sequence-cluster folds; the domain-cluster folds are in Table 13)**

| Method | Runs | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---:|---|---|---|---|
| P2Rank | 1 | 0.070 | 0.209 | 0.256 | 0.372 |
| Probe-only, fragments alone (c0) | 1 | 0.186 | 0.233 | 0.233 | 0.233 |
| Probe-only, with ADP (c1) | 1 | 0.186 | 0.279 | 0.279 | 0.279 |
| DeepCoF-MCNN | 3 | 0.178 ± 0.027 | 0.326 ± 0.047 | 0.395 ± 0.023 | 0.403 ± 0.013 |
| ESM2+Probe+MCNN | 3 | 0.093 ± 0.023 | 0.202 ± 0.059 | 0.310 ± 0.088 | 0.326 ± 0.081 |

In Table 11 P2Rank offered 10.0 candidates per kinase, and its hit rate rose from 0.070 at Top-1 to 0.209 at Top-3, 0.256 at Top-5 and 0.372 at Top-10; the overlap of its training data with these proteins was not analysed. [claim:C792] [evidence:E084]
The methods that score residues offered 5.02 candidates per kinase by mean-shift (all score sources of the table together), fewer than P2Rank, so that their Top-5 and Top-10 hit rates are close to their Top-3 hit rates. [claim:C793] [evidence:E091]
At Top-1 and Top-3 the hit rates of DeepCoF-MCNN were 0.178 ± 0.027 and 0.326 ± 0.047 and those of ESM2+Probe+MCNN 0.093 ± 0.023 and 0.202 ± 0.059, close to the values of density peaks (0.178 and 0.302 for DeepCoF-MCNN, 0.109 and 0.225 for ESM2+Probe+MCNN; Supplementary Table S25). [claim:C794] [evidence:E084,E091]
From Top-5 mean-shift was higher than density peaks for both models, with a Top-10 of 0.403 ± 0.013 against 0.380 ± 0.036 for DeepCoF-MCNN and of 0.326 ± 0.081 against 0.287 ± 0.059 for ESM2+Probe+MCNN, but it also offered more candidates per kinase (5.02 against 4.30), so the comparison does not separate a better grouping from a longer list. [claim:C795] [evidence:E084,E091]
Mean-shift depended on the width σ: the Top-10 of DeepCoF-MCNN with τ = 0.3 was 0.403 at σ = 4 Å and 0.318 and 0.178 at 5 and 6 Å, below the 0.380 of density peaks, and the hard assignment changed the Top-3 of the two models in opposite directions (Supplementary Table S23). [claim:C796] [evidence:E091]
With τ = 0.3, 5.7% of the residues used by mean-shift belonged to two or more candidates, against 9.2% (88 of 955) of the residues of the reference pockets. [claim:C797] [evidence:E091]
At Top-3 the 95% intervals of the baselines were 0.081 to 0.314 for P2Rank, 0.086 to 0.357 for the probe-only baseline with the fragments alone and 0.135 to 0.400 for that with ADP, so the Top-3 value of DeepCoF-MCNN, 0.326, lies inside the intervals of the probe-only baselines and above the upper end of that of P2Rank (0.314); no test is run. [claim:C798] [evidence:E084,E091]
The three seeds of DeepCoF-MCNN gave Top-3 hit rates of 0.279, 0.372 and 0.326 and those of ESM2+Probe+MCNN 0.256, 0.209 and 0.140, ranges of 0.093 and 0.116 that are of the size of the difference of 0.124 between the means of the two models. [claim:C799] [evidence:E084,E091]
The three highest-ranked candidates matched 10 of the 114 reference pockets for P2Rank, 11 and 12 for the probe-only baseline with the fragments alone and with ADP, and on the sequence-cluster split 16.7 for DeepCoF-MCNN and 10.0 for ESM2+Probe+MCNN (Supplementary Table S19). [claim:C800] [evidence:E084,E091]

**Table 12. Top-3 and Top-10 pocket hit rates by distance stratum, with candidates built by mean-shift: T1 (58 reference pockets, 31 kinases), T2 (23, 17) and T3 (33, 14) (one run, or mean over three training seeds)**

| Method | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---|---|---|---|---|
| P2Rank | 0.129 | 0.118 | 0.214 | 0.258 | 0.235 | 0.286 |
| Probe-only, fragments alone (c0) | 0.161 | 0.118 | 0.286 | 0.161 | 0.118 | 0.286 |
| Probe-only, with ADP (c1) | 0.258 | 0.176 | 0.071 | 0.258 | 0.176 | 0.071 |
| DeepCoF-MCNN | 0.387 | 0.098 | 0.095 | 0.473 | 0.157 | 0.119 |
| ESM2+Probe+MCNN | 0.215 | 0.078 | 0.048 | 0.301 | 0.216 | 0.095 |

In the stratum T1, with 31 kinases, the Top-3 hit rate on the sequence-cluster split was 0.387 for DeepCoF-MCNN and 0.215 for ESM2+Probe+MCNN, against 0.129 for P2Rank and, for the probe-only baselines, 0.161 without ADP and 0.258 with it, and in T2, with 17 kinases, 0.098 for DeepCoF-MCNN and 0.078 for ESM2+Probe+MCNN, against 0.118 for P2Rank and 0.118 and 0.176 for the baselines. [claim:C801] [evidence:E091]
In the stratum T3, with 14 kinases, DeepCoF-MCNN matched a reference pocket of 0.095 of the kinases (3, 0 and 1 kinases in the three seeds) and ESM2+Probe+MCNN of 0.048, against 0.214 for P2Rank (3 kinases) and, for the probe-only baseline with the fragments alone, 0.286, and 0.071 for that with ADP. [claim:C802] [evidence:E084,E091]

Table 13 compares the two splits for the two models that were trained on both; P2Rank and the probe-only baselines are not trained, so the split does not apply to them. [claim:C803] [evidence:E084,E091]

**Table 13. DeepCoF-MCNN and ESM2+Probe+MCNN trained on the sequence-cluster folds and on the domain-cluster folds, 43 kinases, with candidates built by mean-shift: Top-1, Top-3, Top-5 and Top-10 and Top-3 by stratum (mean ± standard deviation over three training seeds)**

| Method | Folds | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 |
|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN | sequence clusters | 0.178 ± 0.027 | 0.326 ± 0.047 | 0.395 ± 0.023 | 0.403 ± 0.013 | 0.387 ± 0.085 | 0.098 ± 0.034 | 0.095 ± 0.109 |
| DeepCoF-MCNN | domain clusters | 0.132 ± 0.013 | 0.264 ± 0.048 | 0.318 ± 0.075 | 0.333 ± 0.088 | 0.312 ± 0.081 | 0.059 ± 0.000 | 0.048 ± 0.041 |
| ESM2+Probe+MCNN | sequence clusters | 0.093 ± 0.023 | 0.202 ± 0.059 | 0.310 ± 0.088 | 0.326 ± 0.081 | 0.215 ± 0.049 | 0.078 ± 0.034 | 0.048 ± 0.041 |
| ESM2+Probe+MCNN | domain clusters | 0.171 ± 0.013 | 0.240 ± 0.027 | 0.333 ± 0.036 | 0.372 ± 0.040 | 0.247 ± 0.049 | 0.157 ± 0.068 | 0.095 ± 0.041 |

The Top-3 hit rate of DeepCoF-MCNN was 0.264 ± 0.048 on the domain-cluster folds against 0.326 ± 0.047 on the sequence-cluster folds, and that of ESM2+Probe+MCNN 0.240 ± 0.027 against 0.202 ± 0.059. [claim:C804] [evidence:E084,E091]
At Top-10 the values were 0.333 ± 0.088 against 0.403 ± 0.013 for DeepCoF-MCNN and 0.372 ± 0.040 against 0.326 ± 0.081 for ESM2+Probe+MCNN. [claim:C805] [evidence:E084,E091]
In the stratum T3 the Top-3 hit rate was 0.048 and 0.095 on the domain-cluster folds against 0.095 and 0.048 on the sequence-cluster folds. [claim:C806] [evidence:E084,E091]
The change of split therefore did not move the hit rates of the two models in one direction, and no test is run; density peaks gave the same pattern (Supplementary Table S25). [claim:C807] [evidence:E084,E091]

Table 14 adds one of the other ways of the Methods, peeling with the same Jaccard match, which gives the methods that score residues longer lists (4.7 to 7.2 candidates per kinase) than mean-shift (1.7 to 5.4). [claim:C808] [evidence:E084,E073,E091]

**Table 14. Candidates built by mean-shift and by peeling and matched by the same Jaccard rule, 43 kinases (one run; mean of three training seeds for DeepCoF-MCNN and ESM2+Probe+MCNN, which were trained on the sequence-cluster folds)**

| Method | Grouping | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | – | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| DeepCoF-MCNN | Mean-shift | 5.4 | 0.178 | 0.326 | 0.395 | 0.403 | 0.095 | 0.119 | 21.7 |
| DeepCoF-MCNN | Peeling | 7.2 | 0.163 | 0.295 | 0.364 | 0.388 | 0.048 | 0.095 | 24.7 |
| ESM2+Probe+MCNN | Mean-shift | 5.0 | 0.093 | 0.202 | 0.310 | 0.326 | 0.048 | 0.095 | 16.0 |
| ESM2+Probe+MCNN | Peeling | 7.0 | 0.124 | 0.202 | 0.279 | 0.318 | 0.071 | 0.119 | 17.3 |
| Probe-only, fragments alone (c0) | Mean-shift | 1.7 | 0.186 | 0.233 | 0.233 | 0.233 | 0.286 | 0.286 | 11.0 |
| Probe-only, fragments alone (c0) | Peeling | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | Mean-shift | 2.4 | 0.186 | 0.279 | 0.279 | 0.279 | 0.071 | 0.071 | 12.0 |
| Probe-only, with ADP (c1) | Peeling | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |

By peeling, on the sequence-cluster split, the probe-only baseline with ADP had the highest Top-3 hit rate of Table 14, 0.349, against 0.295 for DeepCoF-MCNN, 0.209 for P2Rank, 0.202 for ESM2+Probe+MCNN and 0.041 for random residue scores; at Top-10 the values were 0.395, 0.388, 0.372, 0.318 and 0.090; by mean-shift DeepCoF-MCNN had the highest Top-3 hit rate, 0.326, against 0.279 for the baseline with ADP. [claim:C809] [evidence:E084,E091]
In the stratum T3, by peeling, the Top-3 hit rate of DeepCoF-MCNN and of ESM2+Probe+MCNN on the sequence-cluster split was 0.048 and 0.071, against 0.046 for random scores and 0.214 for P2Rank. [claim:C810] [evidence:E084]
Across the nine combinations (Supplementary Tables S1 to S9) on the sequence-cluster split, DeepCoF-MCNN had a higher Top-3 hit rate than the probe-only baseline with ADP in 2 and a lower one in 7, ESM2+Probe+MCNN had a lower one in all 9, and both models were above random residue scores in all 9; against P2Rank, DeepCoF-MCNN was above in 3 and below in 6, and ESM2+Probe+MCNN was below in all 9. [claim:C811] [evidence:E084]
A distance of 8 Å between centres is a lenient match, since with peeling random scores already reached a Top-10 hit rate of 0.390. [claim:C812] [evidence:E084]
The nine combinations use the same data and are not independent, no test is run, and none of them replaces mean-shift, the grouping of Table 11. [claim:C813] [evidence:E073]

The condition with ADP did largely what it was meant to do: in the probe runs of the 44 proteins the ADP occupied the ATP core in 124 of the 132 runs (123 of 129 for the 43 kinases of the pocket analysis), in 126 at a share of 0.3 and in 108 at 0.7, with a median share of 0.93 and a median coverage of the core of 0.74, and in 41 of the 44 proteins it did so with at least two of the three fragments. [claim:C556] [evidence:E077]
The eight runs below a share of 0.5 lie in four proteins, with the UniProt accessions O60674, Q8NB16, Q9UK32 and Q9HCP0. [claim:C557] [evidence:E077]
The ADP did not keep the fragments away from its neighbourhood: a fragment came within 4.0 Å of the ADP in 150 of the 396 samples and in at least one sample of 74 of the 132 runs, and the contact of the fragment with the ATP core was lower with ADP than without it in 89 of the 132 pairs, by a median of 0.11 (Supplementary Table S17). [claim:C558] [evidence:E077]
The ATP pocket is therefore occupied in most runs of the condition with ADP but not blocked, and the probe-only baseline with ADP is read as a baseline with that pocket largely occupied. [claim:C559] [evidence:E077]

### 3.5 Reproducibility controls and scores of the second-pocket residues in Aurora kinase A

The out-of-fold scores of the run that scores the forms were equal, file for file, to those of the earlier run of the same seed, in all three seeds. [claim:C233] [evidence:E042]
The features of the wild type run again through the whole chain were identical to the stored features of AURKA, with a largest absolute difference of zero in the ESM-2 embedding, in group G, in group Q and in the two arrays of group S. [claim:C234] [evidence:E042]
The scores of the wild type run again differed from the stored scores by less than the 10<sup>-6</sup> that the report prints, and the Jaccard index of the k highest scores was 1.000 at k = 10, 15, 20, 30 and 50, in each of the three seeds. [claim:C235] [evidence:E042]
The chain gave the same features and the same scores when it was run again with the same settings and seed, so a difference below comes from a substitution or from the training seed and not from the chain. [claim:C236] [evidence:E042]


Table 15 gives, for each of the three seeds, the number of residues of the second pocket among the k highest scores of the wild type and the average precision of the 258 scored residues for the second pocket. [claim:C814] [evidence:E085]

**Table 15. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA (258 scored residues) and average precision of the second pocket, for the main model and for ESM2+Probe+MCNN, by training seed**

| Model | Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision |
|---|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 2026 | 4 | 6 | 7 | 7 | 7 | 0.341 |
| DeepCoF-MCNN | 2027 | 4 | 5 | 6 | 6 | 7 | 0.358 |
| DeepCoF-MCNN | 2028 | 6 | 6 | 6 | 6 | 8 | 0.355 |
| ESM2+Probe+MCNN | 2026 | 4 | 4 | 4 | 7 | 8 | 0.223 |
| ESM2+Probe+MCNN | 2027 | 4 | 6 | 8 | 8 | 9 | 0.371 |
| ESM2+Probe+MCNN | 2028 | 2 | 2 | 3 | 3 | 5 | 0.132 |

In Table 15 each row is one model and one training seed, and the column k gives the number of the 14 residues of the second pocket that are among the k residues with the highest scores of the 258 scored residues of the wild type of AURKA. [claim:C815] [evidence:E085]
The number expected by chance in a column is 14 × k / 258, and the average precision is the area under the precision–recall curve of the ranking of the 258 residues, with the 14 residues of the second pocket as the positive ones and 14 / 258 = 0.054 as the random level. [claim:C816] [evidence:E085]
A count above the number expected by chance means that the model puts more residues of the second pocket among its highest scores than a ranking at random would, and all five values of k are reported so that none is chosen after the scores are seen. [claim:C817] [evidence:E085]

The 10 highest scores of DeepCoF-MCNN held 4, 4 and 6 residues of the second pocket in seeds 2026, 2027 and 2028, and the 50 highest held 7, 7 and 8; the numbers expected by chance are 0.54, 0.81, 1.09, 1.63 and 2.71 at k = 10, 15, 20, 30 and 50. [claim:C818] [evidence:E085]
The average precision of the second pocket was 0.341, 0.358 and 0.355 over the three seeds, which is 6.3 to 6.6 times the random level of 0.054. [claim:C819] [evidence:E085]
ESM2+Probe+MCNN held 4, 4 and 2 residues of the second pocket among the 10 highest scores and had an average precision between 0.132 and 0.371, above the main model in one seed (0.371 against 0.358) and below it in the other two. [claim:C820] [evidence:E085]

At k = 20 the second pocket held 0 or 1 residue for ESM2+MLP, ESM2+MCNN and ESM2+Geometry+MCNN in every seed, 1 to 4 for ESM2+Pairformer+MCNN, and none for LBS-pLM and P2Rank at any k. [claim:C821] [evidence:E085]
Table 16 gives, for each seed and each k, how many of the k highest scores are positive residues of the label of this study and the two numbers expected by chance that follow from it. [claim:C822] [evidence:E085]

**Table 16. Positive residues of the label among the k highest scores of the wild type of AURKA, and the residues of the second pocket expected by chance under two nulls, by training seed**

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

In Table 16 the last column is the number of residues of the second pocket expected among the positive residues that the k highest scores hold, that is the count of the fourth column multiplied by 14 / 54, and k = 15 and k = 30 are left out of the table only for its width and are in the result file. [claim:C823] [evidence:E085]

The counts of the second pocket were above the first number at k = 10, 20 and 50 in all three seeds, and above the second number at k = 10 and 20 in all three seeds (4, 4 and 6 against 2.59, and 7, 6 and 6 against 3.89 to 4.67), whereas at k = 50 one seed was above it (8 against 7.52), one equal (7 against 7.00) and one below (7 against 7.26). [claim:C824] [evidence:E085]
All 10 highest scores were positive residues of the label in every seed, and the 50 highest held 27, 28 and 29 of them, so the stricter number, 14 k / 54, which would hold if all k highest scores were positive residues, is 2.59 at k = 10 and 12.96 at k = 50 and is not the one the data support. [claim:C825] [evidence:E085]

The area under the ROC curve of the 11 residues that belong to the second pocket only against the 53 residues that belong to the ATP pocket only (the 3 shared residues are left out) was 0.539, 0.624 and 0.557 in the seeds 2026, 2027 and 2028, close to the 0.5 of no preference, so with 11 and 53 residues the scores of DeepCoF-MCNN do not show that it ranks the second pocket above the ATP pocket. [claim:C826] [evidence:E085]

The wild type can also be read at the pocket level with the rules of the pocket analysis; Supplementary Table S16 gives every method and seed on the sequence-cluster split, with mean-shift and with single linkage. [claim:C827] [evidence:E085,E084]
P2Rank offered nine candidates with either grouping, none of which shares a residue with the second pocket. [claim:C828] [evidence:E085]
With mean-shift ESM2+Probe+MCNN offered 3, 4 and 3 candidates in the three seeds; the first candidate was matched to pocket 3, another reference pocket, in the seeds 2026 and 2027 (Jaccard index 0.50) and the second candidate in 2028 (0.40), a later candidate was matched to pocket 5 in 2026 and 2027, and the highest Jaccard index of a candidate with the second pocket was 0.20, 0.20 and 0.14, so that no candidate of this model was matched to the second pocket. [claim:C829] [evidence:E085,E084]
DeepCoF-MCNN offered 4, 5 and 4 candidates; the first was matched to pocket 3 in the seeds 2026 and 2027 (0.40 and 0.50) and to the second pocket in 2028 (0.33), and the highest Jaccard index of a candidate with the second pocket was 0.26, 0.14 and 0.33. [claim:C830] [evidence:E085,E084]
Of the probe-only baselines, the one with the fragments alone offered two candidates, the first matched to the second pocket (0.33), and the one with ADP offered two, the first matched to pocket 3 (0.40) and reaching the second pocket at 0.26, above the threshold of 0.25, but counted for pocket 3 only. [claim:C831] [evidence:E085,E084]
With single linkage each of the two models in every seed and each probe-only baseline offered one candidate, and no candidate of any method was matched to the second pocket; that of DeepCoF-MCNN in 2028 reached it at 0.26 but was counted for pocket 3. [claim:C832] [evidence:E085,E084]
The second pocket and pocket 3 both lie in stratum T1, next to the ATP site (the second pocket shares no residue with the ATP core and comes as close as 3.6 Å to it), and a candidate is counted for one reference pocket only, so a candidate that overlaps both is counted for one of them; with mean-shift the second pocket was reached at Top-1 by one of three seeds of DeepCoF-MCNN and by the fragment contacts alone, which does not show that the model favours it, and one protein does not rank the methods. [claim:C833] [evidence:E085,E035]

On the experimental structure 4J8N of AURKA, used in place of the structure predicted by Boltz-2 for this one kinase, no method lost a hit at any k with mean-shift, density peaks or single linkage (Supplementary Table S22). [claim:C834] [evidence:E090,E091]
P2Rank, whose pockets are found by its own program, matched a reference pocket at Top-3, Top-5 and Top-10 and no longer only at Top-10, with a Jaccard index of 0.60 at rank 2 after the removal of the ATP pocket, and ESM2+Probe+MCNN matched at Top-1 in 3 of its 3 seeds instead of 2 of 3 with mean-shift (1 of 3 with density peaks). [claim:C835] [evidence:E090]
DeepCoF-MCNN and the two probe-only baselines already matched at Top-1 on the structure of Boltz-2 with mean-shift (DeepCoF-MCNN in 3 of 3 seeds, as with density peaks, and in 2 of 3 with single linkage), so the check leaves them no room to gain. [claim:C836] [evidence:E090]
Each cell is a hit or a miss for one kinase, and the structure is the T287D form at a resolution of 3.135 Å, so the check shows that the result for AURKA does not depend on the structure that Boltz-2 predicts and does not test the 43 kinases. [claim:C837] [evidence:E090]

### 3.6 Effect of substitutions in the mutant forms of AURKA

In seed 2026, the reference, the median Jaccard index between the k highest scores of a mutant form and of the wild type was 0.818, 0.765, 0.905, 0.818 and 0.869 at k = 10, 15, 20, 30 and 50, against 0.500, 0.539, 0.379, 0.446 and 0.482 between the wild types of different seeds. [claim:C838] [evidence:E085]
The declared condition, that the first median is at least the second, was met at all five values of k with each of the three seeds as the reference, which is 15 of 15 comparisons for the 16 forms. [claim:C839] [evidence:E085]
For the 16 mutant forms in seed 2026, the Jaccard index with the wild type ranged from 0.54 to 1.00 at k = 10, from 0.82 to 1.00 at k = 20 and from 0.72 to 0.92 at k = 50, and the 20 highest scores held 6 to 8 residues of the second pocket (7 for the wild type). [claim:C840] [evidence:E085]
The form with seven substitutions is the only form with a substituted residue in the second pocket (position 203), so the forms do not allow a comparison of substitutions inside and outside the pocket. [claim:C841] [evidence:E085,E035]
Meeting the condition shows that a substitution moves the highest scores less than a change of the training seed does, and it does not show that the scores are right: a model that ignored the substitutions would meet it too. [claim:C842] [evidence:E085]
With the group G of every form computed from 4J8N the condition was met in 15 of 15 comparisons, both with the Boltz-2 confidence of each form kept (A) and with a constant in its place (B), and the Jaccard index between the k highest scores of the wild type under A or B and under the Boltz-2 values of G was 0.82 to 1.00 in the three seeds and at the five values of k. [claim:C843] [evidence:E090]
One structure, with Asp at position 287, gives the coordinates of every form, 10 of the 258 scored residues have none, and the groups S and Q still come from Boltz-2, so this is not a run with the structure of each form; since the group G added 0.0058 to the macro AUPR over clusters (C3 in Section 3.1), the result is not read as a model that uses experimental structures better. [claim:C844] [evidence:E090,E083]

### 3.7 Co-folding of seven ligands with AURKA

Table 17 gives, for each ligand and condition, the share of the contact residues of each of the three samples that lies in the second pocket, the interface confidence (ipTM) and whether the declared rule places the ligand in the second pocket. [claim:C247] [evidence:E042,E040]

**Table 17. Placement of seven ligands in the second pocket of AURKA by Boltz-2: share of the contact residues in the second pocket, ipTM and the declared rule (three samples, the ligand alone (c0) and with ADP (c1))**

| Ligand | Role | Condition | Share in the second pocket | ipTM | Placed |
|---|---|---|---|---|---|
| 5DN | positive | c0 | 1.00, 0.83, 0.83 | 0.973, 0.968, 0.970 | yes |
| 5DN | positive | c1 | 0.82, 0.91, 1.00 | 0.971, 0.968, 0.972 | yes |
| T4O | positive | c0 | 0.00, 0.00, 0.00 | 0.771, 0.791, 0.654 | no |
| T4O | positive | c1 | 0.83, 0.83, 0.83 | 0.951, 0.947, 0.953 | yes |
| JRW | positive | c0 | 0.00, 1.00, 0.57 | 0.779, 0.704, 0.735 | yes |
| JRW | positive | c1 | 0.83, 1.00, 0.90 | 0.945, 0.952, 0.946 | yes |
| A6H | positive | c0 | 0.00, 0.00, 0.00 | 0.881, 0.877, 0.850 | no |
| A6H | positive | c1 | 1.00, 0.80, 0.91 | 0.935, 0.934, 0.931 | yes |
| A5W | positive | c0 | 1.00, 1.00, 0.91 | 0.908, 0.909, 0.878 | yes |
| A5W | positive | c1 | 0.77, 1.00, 1.00 | 0.950, 0.926, 0.954 | yes |
| VX6 | negative (ATP cleft) | c0 | 0.00, 0.00, 0.00 | 0.973, 0.975, 0.974 | no |
| VX6 | negative (ATP cleft) | c1 | 0.00, 0.00, 0.00 | 0.888, 0.749, 0.795 | no |
| IBP | negative (decoy) | c0 | 0.88, 0.88, 0.67 | 0.885, 0.876, 0.851 | yes |
| IBP | negative (decoy) | c1 | 0.89, 0.82, 0.89 | 0.955, 0.941, 0.926 | yes |

In Table 17 each row is one ligand in one condition: c0 is the ligand alone, and c1 is the ligand together with ADP, which Boltz-2 places without any constraint. [claim:C343] [evidence:E042,E040]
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

### 3.8 Independent test on six long kinases

Table 18 gives the Top-k hit rates on the six kinases of Section 2.11, with 9 reference pockets. [claim:C845] [evidence:E087]

**Table 18. Hit rates of the pocket ranking on six independent long kinases, with candidates built by mean-shift (Top-1, Top-3 and Top-10) and by density peaks and single linkage (Top-3), with the number of candidates per kinase (share of the 6 kinases with a reference pocket matched among the top k candidates; mean ± SD over three seeds for DeepCoF-MCNN and ESM2+Probe+MCNN, one value for the other methods)**

| Method | Mean-shift: Top-1 | Top-3 | Top-10 | Candidates per kinase | Density peaks: Top-3 | Candidates per kinase | Single linkage: Top-3 | Candidates per kinase |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P2Rank | 0.000 | 0.000 | 0.167 | 9.0 | 0.000 | 9.0 | 0.000 | 9.0 |
| Probe-only, fragments alone (c0) | 0.167 | 0.167 | 0.167 | 1.2 | 0.167 | 1.3 | 0.000 | 0.5 |
| Probe-only, with ADP (c1) | 0.000 | 0.167 | 0.167 | 2.3 | 0.000 | 2.3 | 0.000 | 1.3 |
| DeepCoF-MCNN | 0.167 ± 0.000 | 0.167 ± 0.000 | 0.167 ± 0.000 | 5.1 ± 0.8 | 0.167 ± 0.167 | 4.7 ± 0.3 | 0.056 ± 0.096 | 0.9 ± 0.1 |
| ESM2+Probe+MCNN | 0.167 ± 0.000 | 0.222 ± 0.096 | 0.222 ± 0.096 | 5.7 ± 0.3 | 0.167 ± 0.000 | 4.3 ± 0.1 | 0.000 ± 0.000 | 1.0 ± 0.0 |

The controls were met: the out-of-fold scores of the six runs made again equal the stored scores of the same seeds (largest difference 0), and AURKA run again through the whole chain gave the stored scores of fold 2 (largest difference 0, Jaccard index 1.000 for the 10, 20 and 50 highest scores), and density peaks and single linkage made again in the run of mean-shift equalled the stored counts line by line. [claim:C846] [evidence:E087]

Mean-shift gave 5.7 ± 0.3 candidates per kinase for ESM2+Probe+MCNN and 5.1 ± 0.8 for DeepCoF-MCNN, density peaks 4.3 ± 0.1 and 4.7 ± 0.3, and single linkage 1.0 and 0.9, so the ranges declared for density peaks and single linkage held, and none was declared for mean-shift. [claim:C847] [evidence:E087]
By mean-shift the Top-1 hit rate was 0.167 for the two models in every seed, and the Top-3 and Top-10 hit rates were 0.167 ± 0.000 for DeepCoF-MCNN (one of the six kinases in each seed) and 0.222 ± 0.096 for ESM2+Probe+MCNN (1, 1 and 2 kinases in the seeds 2026, 2027 and 2028), against 0.167 for the probe-only baseline with the fragments alone at all three values of k, 0.167 for the one with ADP at Top-3 and Top-10, and 0.000 for P2Rank at Top-3, whose Top-10 value of 0.167 is one kinase, IGF1R, with its pocket at rank 5. [claim:C848] [evidence:E087]
By density peaks the Top-3 hit rate was 0.167 for both models, that is 1, 1 and 1 of the six kinases for ESM2+Probe+MCNN and 2, 0 and 1 for DeepCoF-MCNN in the seeds 2026, 2027 and 2028, and mean-shift changed one kinase in three of the six runs (DeepCoF-MCNN 2026 and 2027 and ESM2+Probe+MCNN 2028). [claim:C849] [evidence:E087]
By single linkage the Top-3 hit rate was 0.056 ± 0.096 for DeepCoF-MCNN, one kinase in one seed, and 0.000 for ESM2+Probe+MCNN and for the baselines. [claim:C850] [evidence:E087]
The matches came from three pockets by mean-shift. [claim:C851] [evidence:E087]

By mean-shift the second pocket of GAK, a pocket of the stratum T1, was matched at rank 1 by DeepCoF-MCNN and by ESM2+Probe+MCNN in all three seeds, by the probe-only baseline with the fragments alone (rank 1) and by the one with ADP (rank 2), and a pocket of ALK of the stratum T1 by ESM2+Probe+MCNN in seed 2028 (rank 3); by density peaks the second pocket of GAK was matched by DeepCoF-MCNN in the seeds 2026 and 2028, by ESM2+Probe+MCNN in the three seeds and by the baseline without ADP, and the pocket of CDC42BPB, with 2 residues, by DeepCoF-MCNN in seed 2026. [claim:C852] [evidence:E087]
No method matched in the Top-3 a pocket of EGFR, IGF1R, BMP2K or CDC42BPB by mean-shift, and P2Rank matched the third pocket of IGF1R at rank 5. [claim:C853] [evidence:E087]
In the stratum T3, with three pockets of EGFR, BMP2K and ALK, every method and every model scored 0.000 at every k and with the three constructions, whereas on the 43 kinases the Top-3 hit rate in T3 was 0.048 to 0.286 on the sequence-cluster split. [claim:C854] [evidence:E087]

In the strata T1 and T2 the Top-3 hit rates of DeepCoF-MCNN by mean-shift were 0.250 ± 0.000 (4 reference pockets) and 0.000 ± 0.000 (2 reference pockets), and those of ESM2+Probe+MCNN 0.333 ± 0.144 and 0.000 ± 0.000; by density peaks they were 0.167 ± 0.144 and 0.167 ± 0.289 for DeepCoF-MCNN and 0.250 ± 0.000 and 0.000 ± 0.000 for ESM2+Probe+MCNN. [claim:C855] [evidence:E087]

None of the 10 highest scores of any model and seed lay in the 25 positions at either end of a window (0 of 60 in each of the six runs, against 0.089 expected if the position did not matter). [claim:C856] [evidence:E087]
These counts are one or two kinases of six, and the differences between DeepCoF-MCNN and ESM2+Probe+MCNN, between the seeds and between the models and the probe-only baseline are within what one kinase and one seed change, so the test supports no order of the methods. [claim:C857] [evidence:E087]

## 4 Discussion

### 4.1 A labelled set, a split and a sequence-only baseline for the distal ligand-binding label

This study contributes a labelled set for the residues that contact a drug-like ligand of the Kincore class Allosteric on human kinases, with 44 proteins, 25,673 residues, 984 positive and 17,699 negative residues and 6,990 unknown residues that are masked, and a split by sequence cluster into five folds in which every protein is scored by a model that saw neither its cluster in training nor in validation. [claim:C858] [evidence:E082]
The label is the set of residues at which a drug-like molecule was seen in a crystal, so the set measures where molecules sit and not where a drug binds [1]. [claim:C859] [evidence:E082,E019]
Of the 25,673 residues, 6,555 were not resolved in any usable structure and 435 more were masked because of a ligand that is not drug-like or a molecule without a Kincore label; they stay in the input and have no score in any measure, so the measures say nothing about them. [claim:C860] [evidence:E082]
On this set a frozen protein language model with a small trained head ranks the residues above the random level: ESM2+MLP had a macro AUPR over clusters of 0.0869 ± 0.0045 against 0.0559, which is 1.6 times the random level, and an AUROC of 0.6627 ± 0.0124 against 0.4998. [claim:C861] [evidence:E083]
Reading the neighbouring residues with the multi-scale block moved the five measures of ESM2+MLP by 0.0001 to 0.0412 in absolute value, each less than the larger standard deviation of the two models over the three seeds, so an effect of that block alone is not shown. [claim:C862] [evidence:E083]

### 4.2 Frozen co-folding features as inputs to a residue-level head

The study contributes a way of giving a co-folding model to a residue-level head without training it: Boltz-2 is run once per protein without any ligand, and three groups of per-residue numbers are stored, the single and pair representations of its trunk (S), the geometry of its predicted apo structure (G) and the contact frequencies of three fixed probe fragments (Q) [11]. [claim:C863] [evidence:E006,E083]
Added to ESM2+MCNN, group S raised the macro AUPR over clusters by 0.0392, group Q by 0.0365 and group G by 0.0058, and the three together by 0.0581, which is less than the sum of the three gains, so the groups overlap in what they carry. [claim:C864] [evidence:E083]
Group Q adds 6,400 parameters to the 124,289 of ESM2+MCNN, 5.1% more, while group S adds 111,938, 90% more, and the two gains are of similar size. [claim:C865] [evidence:E083]

The controls say which part of the gain is information about the protein: shuffling group Q across proteins costs the main model 0.0273 of its 0.0581 over ESM2+MCNN in the macro AUPR over clusters, shuffling group S costs 0.0173, shuffling group G costs nothing, and shuffling the three costs all of it. [claim:C866] [evidence:E083]
The size control bounds what the parameters alone can do: an ESM2+MCNN of 249,729 parameters with no Boltz-2 input stayed at 0.0879 in the macro AUPR over clusters, so the gain of the main model does not come from its size. [claim:C867] [evidence:E083]

The two measures that count the proteins and the pooled measures do not agree for group Q: ESM2+Probe+MCNN had the second highest macro AUPR over proteins but the lowest AUROC of the six models (0.5663 ± 0.0565), and why the contact frequencies of the probe fragments raise the precision at the top of the ranking and not the pooled ranking of all residues was not tested. [claim:C868] [evidence:E083]
The main model was named in the design of the study, before any model was trained, and it is kept: in Table 4 it has the highest value in five of the six columns and ESM2+Pairformer+MCNN is above it in the AUROC, so the choice is not contradicted by the test scores. [claim:C869] [evidence:E083]

### 4.3 The width of the multi-scale block and the choice of its windows

The study also contributes a measured answer to which part of the multi-scale block matters on this set: the width of the block separates the settings and the windows do much less, and the setting that the rule selects does not do better than the default on the test scores (Section 3.1). [claim:C870] [evidence:E083,E038]

### 4.4 Performance relative to published models

Two published predictors of ligand-binding residues were run as they are on the same proteins and scored with the same code, which places the models of this study next to the tools a reader would otherwise use: in the residue-level measures, LBS-pLM and P2Rank were above the random level and below DeepCoF-MCNN in every measure, on the 44 proteins and on the 14 proteins that are in none of the lists of the LBS-pLM repository. [claim:C871] [evidence:E083,E044]
On the 44 proteins the macro AUPR over clusters was 0.0708 for LBS-pLM and 0.0781 for P2Rank against 0.1455 ± 0.0083 for DeepCoF-MCNN, and the AUROC was 0.6403 for LBS-pLM and 0.5867 for P2Rank against 0.6776 ± 0.0415. [claim:C872] [evidence:E083]

These numbers do not say that the published models are weak at the task they were built for: neither was trained for this label, each has one run, the scores of LBS-pLM are not out of fold for 30 of the 44 proteins, and the 14 proteins were matched by accession only, so relatives of a listed protein remain among them. [claim:C873] [evidence:E044,E083]
The scores of the studies described in the Introduction were obtained on another data set and are not compared with the scores of this study [4,5]. [claim:C874] [evidence:E008,E009]

### 4.5 Ranking distal ligand-binding pockets

With the ATP candidate set aside, every method missed the reference pockets in most kinases: on the sequence-cluster split the highest Top-3 hit rate was that of DeepCoF-MCNN, 0.326 ± 0.047, against 0.209 for P2Rank and 0.279 for the probe-only baseline with ADP, and the 95% intervals of the baselines include the value of DeepCoF-MCNN with one exception, that of P2Rank. [claim:C875] [evidence:E084,E091]

The two trained models did not clearly rank above the probe contact frequencies, which are also one of their inputs: DeepCoF-MCNN was above both probe-only baselines at Top-3 and ESM2+Probe+MCNN (0.202 ± 0.059) was below both, and the seeds of the two models differed by 0.093 and 0.116 in Top-3, about the 0.124 between their means. [claim:C876] [evidence:E084,E091]
Changing how candidates are built changed the picture more than changing which model scored the residues: the Top-3 hit rates of DeepCoF-MCNN and ESM2+Probe+MCNN on the sequence-cluster split were 0.078 and 0.070 with single linkage, 0.295 and 0.202 with peeling and 0.326 and 0.202 with mean-shift, while the probe-only baseline with ADP reached 0.163 with single linkage, 0.349 with peeling and 0.279 with mean-shift, and random residue scores reached 0.041 with peeling. [claim:C877] [evidence:E084,E091]
Mean-shift was chosen as the grouping of the results by the author, after the tables of single linkage and of density peaks had been seen, on the same 43 kinases and 114 reference pockets, because its Top-10 hit rates were higher: the Top-1 and Top-3 hit rates of the two are close, mean-shift offers more candidates per kinase, and it falls below density peaks at a width of 5 Å or more, so the choice does not show that mean-shift groups pockets better. [claim:C878] [evidence:E089,E091]
In the nine ways of building and matching candidates DeepCoF-MCNN was below the probe-only baseline with ADP in seven and above it in two, ESM2+Probe+MCNN was below it in all nine, and both were above random residue scores in all nine, so the models carry a signal for the position of reference pockets, but in most of the nine they do not rank above the probe contact frequencies that they receive. [claim:C879] [evidence:E084]

In most probe runs the added ADP sat in the ATP pocket, so the probe-only baseline with ADP is read as a baseline in which that pocket is largely occupied and not blocked, since fragments still came within 4.0 Å of the ADP in 150 of 396 samples. [claim:C880] [evidence:E077]
With single linkage the trained models offered about one candidate per kinase; a possible reason is that their high scores lie in one connected region, and the larger numbers of candidates with single linkage at 6 Å (1.6), with density peaks (4.30) and with mean-shift (5.02) agree with this, but the sizes of the connected groups before they were cut to 10 residues were not measured. [claim:C881] [evidence:E084]

On six longer kinases that had no link to any protein of the training, the models did not rank above the fragment contacts alone either, but for one kinase in one seed: the Top-3 hit rate by mean-shift was 0.167 for DeepCoF-MCNN and 0.222 ± 0.096 for ESM2+Probe+MCNN, as against 0.167 for both probe-only baselines and 0.000 for P2Rank, which with six kinases and nine reference pockets is one kinase of six and no ranking of the methods, and in the stratum farthest from the ATP site no method matched a pocket. [claim:C882] [evidence:E087]

A residue measure and a pocket measure answer different questions, since a model can rank residues above the random level in pooled measures and still offer few candidate regions per kinase, so the residue-level values of the six models are not read as evidence that a model finds distal pockets. [claim:C883] [evidence:E083,E084]
None of these results shows that a method is ready to propose a distal pocket on a new kinase: a reference pocket is a site where a ligand was observed and not a site shown to regulate the kinase, and a candidate that matches none is not shown to be unable to bind a ligand. [claim:C884] [evidence:E084]

### 4.6 Behaviour of the main model on Aurora kinase A

For Aurora kinase A the study contributes a scoring rule that was written before the scores were read, together with its controls: the whole chain of features and scores was reproduced exactly when the wild type was run again, and the number of residues of the second pocket among the k highest scores was above the number expected by chance among the 258 scored residues at all five values of k in all three seeds, the counts running from 4 of the 14 residues at k = 10 to 8 at k = 50. [claim:C885] [evidence:E085]
Read against the second null, which asks how many residues of the second pocket the positive residues among the k highest scores would hold on their own, the counts are above it at k = 10 and k = 20 in all three seeds but at k = 50 only in one seed (8, 7 and 7 against 7.52, 7.00 and 7.26), so the case shows a modest excess of residues of the second pocket among the highest scores and not the several-fold enrichment that the first null suggests, and the excess is not seen at k = 50. [claim:C886] [evidence:E085]
A substitution moved the 20 highest scores less than a change of the training seed did (median Jaccard index 0.905 against 0.379), which is the declared condition and a low bar, because a model that ignored the substitutions would meet it too. [claim:C887] [evidence:E085]

The check with Boltz-2 was declared with an outcome that could fail it, and it failed: 3 of the 5 ligands of the second pocket were placed in it when given alone, tozasertib was not, and ibuprofen, a decoy, was, so the check is shown not to separate a ligand of the second pocket from this decoy and is reported as such instead of being dropped. [claim:C888] [evidence:E040]
The counts of this part look at the residues of the second pocket only, and the one measure that sets them against the residues of the ATP pocket, the area under the ROC curve of 11 residues of the second pocket against 53 of the ATP pocket, was 0.539, 0.624 and 0.557, so they do not show that the model prefers one pocket to the other, and the 36 crystal structures of the second pocket show that ligands are found at its 14 residues without testing the label, which is made from structures of the same kind. [claim:C889] [evidence:E035,E040]

At the pocket level this protein does not clearly favour the main model: with mean-shift on the sequence-cluster split the first candidate of DeepCoF-MCNN was counted for pocket 3 in two seeds and for the second pocket in the third (Jaccard index 0.33), the candidates of ESM2+Probe+MCNN for pocket 3 in all three seeds and never for the second pocket, the first candidate of the probe-only baseline with the fragments alone for the second pocket as well, none of the nine candidates of P2Rank shared a residue with it, and with single linkage no candidate of any method was counted for it; both pockets lie next to the ATP site, a candidate is counted for one reference pocket only, and one protein does not rank the methods. [claim:C890] [evidence:E085,E084]
With mean-shift and with density peaks a candidate of DeepCoF-MCNN matched a reference pocket of AURKA at Top-1 in each of the three seeds (Supplementary Table S22), and with mean-shift these were pocket 3, pocket 3 and the second pocket (Supplementary Table S16). [claim:C891] [evidence:E090,E085]
The pocket results of this protein did not depend on the structure predicted by Boltz-2: on the experimental structure 4J8N, which is the T287D form and has no ligand, no method lost a hit with any of the three groupings, and the 16 mutant forms met the declared condition in 15 of 15 comparisons with the group G computed from it; this is one kinase and one structure, 10 of the 258 scored residues have no coordinates, and the groups S and Q were not recomputed. [claim:C892] [evidence:E090]

### 4.7 Limitations and further measurements

The scores come from one set of three training seeds, their spread is a standard deviation and not an interval, no test is run, and the test parts of the five folds hold 4 to 13 proteins: fold 1 holds 4 proteins and 31 positive residues, and fold 0 is one cluster of 8 proteins with 451 of the 984 positive residues, so a pooled measure rests on a few proteins. [claim:C893] [evidence:E082,E083]
The spread between seeds is large (the AUROC of the main model is 0.6776 ± 0.0415 and that of ESM2+Probe+MCNN 0.5663 ± 0.0565), training stopped at an early epoch in several runs, and the order of the six models in Table 4 is therefore trusted only for the largest differences. [claim:C894] [evidence:E083]

The clusters separate full-length sequences and not kinase domains, so the scores do not speak for kinases of other families, and the longer proteins of the Kincore table were left out because of the memory and the run time of Boltz-2. [claim:C895] [evidence:E072,E026]
The clusters and the folds were made on a larger set of kinases and kept for the 44 proteins, with the validation parts chosen again, so the folds are not the packing that the 44 proteins alone would give. [claim:C896] [evidence:E082]

Boltz-2 and the labels both come from the Protein Data Bank, so a difference caused by the features of Boltz-2 cannot be separated from memorisation, and the groups were added to the network over neighbouring residues only [11]. [claim:C897] [evidence:E006]
Two pairs of the 44 proteins have catalytic domains of at least 50% identity and lie in different folds of the sequence-cluster split, ABL1 with SRC and KIT with FGFR2, so the model that scored one kinase of such a pair had the other in its training or validation part. [claim:C898] [evidence:E072]

The domain-cluster split, which keeps proteins that share a catalytic domain in the same fold, was compared with the sequence-cluster split in Section 3.4 only, and it did not move the pocket hit rates in one direction; the residue-level scores were not computed on domain-cluster folds, and since the training sets of the two splits differ widely, the difference is not assigned to the pairs of proteins that share a domain. [claim:C899] [evidence:E072,E084]
In the stratum of reference pockets farthest from the ATP core (T3, 14 kinases) DeepCoF-MCNN matched a pocket in 3, 0 and 1 and ESM2+Probe+MCNN in 2, 0 and 0 kinases in the three seeds on the sequence-cluster split with mean-shift (0.095 and 0.048), and neither matched any with single linkage. [claim:C900] [evidence:E084,E091]
With single linkage DeepCoF-MCNN and ESM2+Probe+MCNN offered about one candidate pocket per kinase, so that analysis does not measure how they rank pockets beyond the first, and the order of the methods changed with the Jaccard threshold (single linkage) and with the way the candidates were built. [claim:C901] [evidence:E084]
The minimum of 4 residues of a candidate was chosen by hand and no other value was tried, so the number of candidates and the hit rates of Table 11 may depend on it. [claim:C902] [evidence:E089,E091]
Mean-shift was chosen after its results and those of density peaks had been seen on the 43 kinases and the 114 reference pockets, the grid of the width σ was run on the sequence-cluster split only, and its main setting (σ = 4 Å, τ = 0.3) was seen in an earlier run on that split before it was fixed for this report and applied unchanged to the domain-cluster split. [claim:C903] [evidence:E091]

The structures of the probe runs were not kept, so the ADP was checked from its contact frequencies over three samples and not sample by sample. [claim:C904] [evidence:E077]
The publication behind each ligand was not read to separate distal binding from a demonstrated regulatory role. [claim:C905] [evidence:E019]

The independent test rests on six kinases and nine reference pockets, seven of which come from one ligand copy, on windows of 560 residues cut from the chain and on the mean of the five fold models instead of out-of-fold scores, so it checks that the results are not tied to the 44 proteins but cannot rank the methods. [claim:C906] [evidence:E087]

The next measurements are the two published models trained for the label of this study with the same folds and the same three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C907] [evidence:E044]

## 5 Conclusion

We present a labelled set of 44 human kinases, 18,683 scored residues, 984 of which contact a drug-like ligand of the Kincore class Allosteric, with 6,990 masked residues, a split by sequence cluster into five folds, and six models that are scored on it out of fold with three training seeds. [claim:C908] [evidence:E082]
A frozen protein language model with a small trained head reaches a macro AUPR over clusters of 0.0869 ± 0.0045 against 0.0559 for random scores, and adding the three groups of frozen Boltz-2 features to the network over neighbouring residues raises it to 0.1455 ± 0.0083. [claim:C909] [evidence:E083]
A control that gives each protein the features of another protein returns the main model to the level of ESM2+MCNN, groups S and Q carrying the information that the model uses, a model of the same size with no Boltz-2 input does not gain, and permuted labels give the random level, but the scores differ much between training seeds. [claim:C910] [evidence:E083]

In the residue-level measures, two published predictors of ligand-binding residues, run as they are, stay below the main model on the 44 proteins and on the 14 proteins outside the lists of LBS-pLM, which shows that this label is not already covered by these tools and not that they are weak at their own task. [claim:C911] [evidence:E083,E044]

We also evaluate whether distal ligand-binding pockets of human protein kinases can be ranked once the ATP pocket is set aside, on 43 kinases with 114 reference pockets, for P2Rank, the probe contact frequencies of Boltz-2 and DeepCoF-MCNN trained on a single label, with ESM2+Probe+MCNN added as a comparison. [claim:C912] [evidence:E084]
With candidates built by mean-shift, chosen after the results of single linkage and of density peaks had been seen, the Top-3 hit rate on the sequence-cluster split was 0.326 ± 0.047 for DeepCoF-MCNN and 0.202 ± 0.059 for the added comparison ESM2+Probe+MCNN, against 0.209 for P2Rank and 0.279 for the probe-only baseline with ADP, whose 95% intervals contain the value of DeepCoF-MCNN with one exception, that of P2Rank. [claim:C913] [evidence:E084,E089,E091]
With single linkage, the construction declared first, the two models offered about one candidate per kinase and their Top-3 hit rates were 0.078 and 0.070, below both probe-only baselines, and the order of the methods changed with the matching threshold and with the way the candidates were built, so the evaluation does not establish a reliable ranker of distal pockets. [claim:C914] [evidence:E084]
With peeling the two models offered 7.0 to 7.2 candidates per kinase and Top-3 hit rates of 0.202 and 0.295 on sequence-cluster folds, above the 0.041 of random scores; because the grouping was extended after the results were seen, the construction would have to be declared before it is run on kinases that were not used here. [claim:C915] [evidence:E084]
On six longer kinases held out from training the Top-3 hit rate by mean-shift was 0.167 for DeepCoF-MCNN and 0.222 for ESM2+Probe+MCNN, against 0.167 for the fragment contacts alone, and no method matched a pocket in the farthest stratum. [claim:C916] [evidence:E087]

On Aurora kinase A the residues of the second pocket had scores above chance among the 258 scored residues at all five values of k in all three seeds, and above the second null at k = 10 and 20, while the check with Boltz-2 placed a decoy in the same pocket and so does not separate a ligand of the pocket from it. [claim:C917] [evidence:E085,E040]

At the pocket level, however, with mean-shift the first candidate of the main model on this protein was counted for the second pocket in one seed of three and for a neighbouring reference pocket in the other two, as was the first candidate of the fragment contacts alone for the second pocket, and with single linkage no candidate was counted for the second pocket, on the sequence-cluster split. [claim:C918] [evidence:E085]

The next measurements are the two published models trained for this label and a set of decoys fixed before the check with Boltz-2. [claim:C919] [evidence:E044]

## Funding

This research received no external funding.

## Competing interests

The author declares no competing interests.

## Ethics and consent

This study used only public data on protein sequences and crystal structures [21,24] and published software, and it involved no human participants, animals, human tissue or personal data, so no ethical approval and no consent were needed.

## Data and code availability

The crystal structures, sequences and kinase annotations come from public sources: the Protein Data Bank [21], from whose file server the mmCIF files were downloaded and each recorded with its SHA-256, UniProt [24] and the Kincore tables [1]. The models and programs that were run as they are are public: ESM-2 [12], Boltz-2 version 2.2.1 [11], P2Rank version 2.5.1 [32], the code and the released weights of LBS-pLM [4,5] and MMseqs2 [25]. The labels, the folds, the scores of the models and the code that produced the tables of this paper are in the public repository https://github.com/LocNguyend/DeepCoF-MCNN-kinase-distal-pocket-ranking (first commit 30f267b), with the rules of each analysis written in dated files before its run; the repository leaves out the PDB structure files, which can be downloaded again.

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
30. Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: machine learning in Python. Journal of Machine Learning Research. 2011;12:2825–2830.
31. Saito T, Rehmsmeier M. The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. PLOS ONE. 2015. doi:10.1371/journal.pone.0118432
32. Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure. Journal of Cheminformatics. 2018. doi:10.1186/s13321-018-0285-8
33. Jakubec D, Škoda P, Krivák R, Novotný M, Hoksza D. PrankWeb 3: accelerated ligand-binding site predictions for experimental and modelled protein structures. Nucleic Acids Research. 2022. doi:10.1093/nar/gkac389
34. Rodriguez A, Laio A. Clustering by fast search and find of density peaks. Science. 2014;344(6191):1492–1496. doi:10.1126/science.1242072
35. Ansel J, Yang E, He H, Gimelshein N, Jain A, Voznesensky M, et al. PyTorch 2: faster machine learning through dynamic Python bytecode transformation and graph compilation. In: Proceedings of the 29th ACM International Conference on Architectural Support for Programming Languages and Operating Systems (ASPLOS). 2024. doi:10.1145/3620665.3640366
36. Wolf T, Debut L, Sanh V, Chaumond J, Delangue C, Moi A, et al. Transformers: state-of-the-art natural language processing. In: Proceedings of the 2020 Conference on Empirical Methods in Natural Language Processing: System Demonstrations. 2020. doi:10.18653/v1/2020.emnlp-demos.6

## Supplementary material

## Supplementary Tables S1 to S9. Other ways of building and matching candidate pockets

These nine combinations are an exploratory check whose rules are in the Methods (pocket-level ranking); they were written in a dated file before the run. [claim:C920] [evidence:E073]
All are over 43 kinases and 114 reference pockets. [claim:C921] [evidence:E084]
Rows of DeepCoF-MCNN and ESM2+Probe+MCNN are means over three training seeds, and the row of random residue scores is the mean of 20 draws. [claim:C922] [evidence:E084]
The removal of the ATP candidate is the same in all nine. [claim:C923] [evidence:E073]
The random scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, which keeps its own pockets. [claim:C924] [evidence:E073]
No test is run. [claim:C925] [evidence:E073]

**Table S1. Candidates by single linkage at 8 Å (the construction declared first); match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.143 | 0.143 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.062 | 0.070 | 0.070 | 0.070 | 0.000 | 0.000 | 3.0 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.054 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| Random residue scores | not used | 2.5 | 0.000 | 0.002 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the construction declared first); match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.186 | 0.186 | 0.186 | 0.186 | 0.143 | 0.143 | 8.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.233 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.124 | 0.147 | 0.147 | 0.147 | 0.048 | 0.048 | 6.3 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.186 | 0.194 | 0.194 | 0.194 | 0.000 | 0.000 | 9.0 |
| Random residue scores | not used | 2.5 | 0.065 | 0.124 | 0.141 | 0.144 | 0.054 | 0.071 | 6.5 |

**Table S3. Candidates by single linkage at 8 Å (the construction declared first); match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.093 | 0.093 | 0.093 | 0.093 | 0.071 | 0.071 | 4.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.093 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.016 | 0.023 | 0.023 | 0.023 | 0.024 | 0.024 | 1.0 |
| DeepCoF-MCNN | sequence clusters | 1.1 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| Random residue scores | not used | 2.5 | 0.007 | 0.016 | 0.020 | 0.020 | 0.011 | 0.014 | 0.8 |

**Table S4. Candidates by single linkage at 5 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.143 | 0.143 | 7.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.163 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.070 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.3 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.116 | 0.155 | 0.163 | 0.163 | 0.024 | 0.024 | 8.0 |
| Random residue scores | not used | 3.2 | 0.014 | 0.035 | 0.045 | 0.048 | 0.046 | 0.064 | 2.1 |

**Table S5. Candidates by single linkage at 5 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.256 | 0.279 | 0.279 | 0.279 | 0.286 | 0.286 | 12.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.209 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.140 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.7 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.163 | 0.287 | 0.287 | 0.287 | 0.071 | 0.071 | 14.3 |
| Random residue scores | not used | 3.2 | 0.076 | 0.187 | 0.224 | 0.227 | 0.121 | 0.171 | 12.4 |

**Table S6. Candidates by single linkage at 5 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.116 | 0.140 | 0.140 | 0.140 | 0.071 | 0.071 | 6.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.016 | 0.047 | 0.047 | 0.047 | 0.048 | 0.048 | 2.0 |
| DeepCoF-MCNN | sequence clusters | 1.9 | 0.031 | 0.062 | 0.062 | 0.062 | 0.024 | 0.024 | 2.7 |
| Random residue scores | not used | 3.2 | 0.012 | 0.036 | 0.045 | 0.045 | 0.025 | 0.032 | 2.0 |

**Table S7. Candidates by peeling at 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.124 | 0.202 | 0.279 | 0.318 | 0.071 | 0.119 | 17.3 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.163 | 0.295 | 0.364 | 0.388 | 0.048 | 0.095 | 24.7 |
| Random residue scores | not used | 6.5 | 0.014 | 0.041 | 0.066 | 0.090 | 0.046 | 0.125 | 4.5 |

**Table S8. Candidates by peeling at 8 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.163 | 0.302 | 0.372 | 0.395 | 0.286 | 0.357 | 23.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.442 | 0.465 | 0.488 | 0.071 | 0.143 | 30.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.140 | 0.318 | 0.450 | 0.581 | 0.048 | 0.238 | 39.7 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.202 | 0.465 | 0.620 | 0.674 | 0.095 | 0.333 | 50.3 |
| Random residue scores | not used | 6.5 | 0.066 | 0.198 | 0.309 | 0.390 | 0.139 | 0.311 | 24.6 |

**Table S9. Candidates by peeling at 8 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.116 | 0.163 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.093 | 0.209 | 0.279 | 0.302 | 0.071 | 0.071 | 13.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.0 | 0.047 | 0.085 | 0.147 | 0.194 | 0.024 | 0.119 | 9.3 |
| DeepCoF-MCNN | sequence clusters | 7.2 | 0.039 | 0.140 | 0.248 | 0.318 | 0.048 | 0.048 | 15.3 |
| Random residue scores | not used | 6.5 | 0.012 | 0.030 | 0.059 | 0.086 | 0.025 | 0.086 | 4.0 |

## Supplementary Tables S10 to S14. Checks declared with the pocket rules

Each check changes one setting of the rules with single linkage at 8 Å, the construction declared first (Methods, pocket-level ranking). [claim:C926] [evidence:E071,E074]
All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). [claim:C927] [evidence:E084]
Rows of DeepCoF-MCNN and ESM2+Probe+MCNN are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. [claim:C928] [evidence:E084]
A Jaccard threshold applies both to the removal of the ATP candidate and to the match. [claim:C929] [evidence:E071]
No random baseline was declared for these checks, and no test is run. [claim:C930] [evidence:E071]

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.8 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.4 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.4 | 0.085 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | 0.147 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.062 ± 0.036 | 0.093 ± 0.070 | 0.093 ± 0.070 | 0.093 ± 0.070 | – |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 1 | 0.5 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.2 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | 0.054 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | – |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 9.8 | 0.093 | 0.326 | 0.465 | 0.698 | 0.189–0.457 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.140 | 0.140 | 0.140 | 0.140 | 0.028–0.245 |
| Probe-only, with ADP (c1) | not used | 1 | 1.1 | 0.209 | 0.233 | 0.233 | 0.233 | 0.083–0.365 |
| DeepCoF-MCNN | sequence clusters | 3 | 0.9 | 0.240 ± 0.059 | 0.256 ± 0.047 | 0.256 ± 0.047 | 0.256 ± 0.047 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 0.8 | 0.186 ± 0.062 | 0.194 ± 0.067 | 0.194 ± 0.067 | 0.194 ± 0.067 | – |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.5 | 0.000 | 0.070 | 0.093 | 0.140 | 0.000–0.143 |
| Probe-only, fragments alone (c0) | not used | 1 | 1.5 | 0.000 | 0.023 | 0.023 | 0.023 | 0.000–0.086 |
| Probe-only, with ADP (c1) | not used | 1 | 1.7 | 0.070 | 0.093 | 0.093 | 0.093 | 0.000–0.173 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.2 | 0.008 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.3 | 0.016 ± 0.013 | 0.023 ± 0.023 | 0.023 ± 0.023 | 0.023 ± 0.023 | – |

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

## Supplementary Table S16. The second pocket of AURKA by method

Supplementary Table S16 gives, for each method and seed on the sequence-cluster split, the candidates for AURKA, the highest Jaccard index of a candidate with the second pocket (unknown residues removed from both), and the reference pocket that a candidate was matched to, with mean-shift and with single linkage at 8 Å. [claim:C931] [evidence:E085,E084]
The candidates of the methods are those of the pocket tables of the server (c1_pockets) for single linkage and those of the run of mean-shift on AURKA for mean-shift, and the residues of the second pocket are those of the Methods. [claim:C932] [evidence:E085]

**Table S16. The second pocket of AURKA among the candidate pockets of each method with mean-shift and with single linkage at 8 Å (a candidate is matched to one reference pocket only; the rank is that of the candidate with the highest Jaccard index with the second pocket)**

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
| Single linkage | P2Rank | – | 9 | 0.00 | – | pocket 6 (candidate 7, 0.30) |
| Single linkage | Probe-only, fragments alone (c0) | – | 1 | 0.20 | 1 | none |
| Single linkage | Probe-only, with ADP (c1) | – | 1 | 0.26 | 1 | pocket 3 (0.40) |
| Single linkage | ESM2+Probe+MCNN | 2026 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| Single linkage | ESM2+Probe+MCNN | 2027 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| Single linkage | ESM2+Probe+MCNN | 2028 | 1 | 0.09 | 1 | none |
| Single linkage | DeepCoF-MCNN | 2026 | 1 | 0.20 | 1 | pocket 3 (0.50) |
| Single linkage | DeepCoF-MCNN | 2027 | 1 | 0.20 | 1 | none |
| Single linkage | DeepCoF-MCNN | 2028 | 1 | 0.26 | 1 | pocket 3 (0.33) |

## Supplementary Table S17. The ADP of the condition with ADP

**Table S17. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**

| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 124 | 126 | 108 | 41 of 44 | 0.93 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 123 | 125 | 107 | 41 of 43 | 0.93 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | – | 0.93 | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |


## Supplementary Tables S18 to S23. Other constructions of candidates, mean-shift in detail and AURKA on an experimental structure

Tables S18 and S20 are checks that change one setting of the rules with single linkage at 8 Å, and their rules were written in a dated file before the run (Methods, pocket-level ranking); Table S19 gives the coverage with mean-shift and with density peaks, Table S21 the table of single linkage, Table S22 the check of AURKA on an experimental structure and Table S23 the sensitivity of mean-shift, and Table S25 the values of density peaks. [claim:C933] [evidence:E078,E081,E090,E091]
All are over 43 kinases and 114 reference pockets. [claim:C934] [evidence:E084]
Tables S18 to S23 use the same matching as Table 11; in Table S20 the first column is single linkage at 8 Å, and the other two columns keep the unknown residues of the classes A and C in the candidates and in the match, with the reference pockets as they are (first) or reduced to their verified residues (second). [claim:C935] [evidence:E078]
No test is run. [claim:C936] [evidence:E078]

**Table S18. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.028–0.288 |
| Probe-only, with ADP (c1) | not used | 1 | 1.6 | 0.140 | 0.186 | 0.186 | 0.186 | 0.057–0.294 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.6 | 0.078 ± 0.027 | 0.116 ± 0.047 | 0.116 ± 0.047 | 0.116 ± 0.047 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.6 | 0.070 ± 0.047 | 0.116 ± 0.081 | 0.116 ± 0.081 | 0.116 ± 0.081 | – |

**Table S19. Reference pockets matched among the three and the ten highest-ranked candidates (of 114), with candidates built by density peaks and by mean-shift on the sequence-cluster split (one run, or mean over three training seeds)**

| Method | Split | Density peaks, Top-3 | Density peaks, Top-10 | Mean-shift, Top-3 | Mean-shift, Top-10 |
|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 17.0 | 10.0 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 10.0 | 10.0 | 11.0 | 11.0 |
| Probe-only, with ADP (c1) | not used | 11.0 | 12.0 | 12.0 | 12.0 |
| DeepCoF-MCNN | sequence clusters | 14.3 | 19.3 | 16.7 | 21.7 |
| ESM2+Probe+MCNN | sequence clusters | 10.3 | 13.7 | 10.0 | 16.0 |

**Table S20. Top-3 hit rate with single linkage at 8 Å when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**

| Method | Split | Single linkage at 8 Å | Unknown residues of classes A and C kept, reference pockets as they are | Unknown residues of classes A and C kept, reference pockets reduced to verified residues |
|---|---|---|---|---|
| P2Rank | not used | 0.209 | 0.209 | 0.209 |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 |
| DeepCoF-MCNN | sequence clusters | 0.078 ± 0.013 | 0.070 ± 0.023 | 0.070 ± 0.023 |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 |

**Table S21. Top-k pocket hit rate on 43 kinases with candidates built by single linkage at 8 Å, the construction declared first (one run with its 95% cluster-bootstrap interval of Top-3, or mean ± standard deviation over three training seeds)**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | 95% interval of Top-3 |
|---|---|---:|---:|---|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.081–0.314 |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.000–0.215 |
| Probe-only, with ADP (c1) | not used | 1 | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.029–0.269 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.1 | 0.054 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | – |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.062 ± 0.036 | 0.070 ± 0.047 | 0.070 ± 0.047 | 0.070 ± 0.047 | – |
| DeepCoF-MCNN | domain clusters | 3 | 1.1 | 0.085 ± 0.013 | 0.093 ± 0.023 | 0.093 ± 0.023 | 0.093 ± 0.023 | – |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.2 | 0.140 ± 0.000 | 0.155 ± 0.013 | 0.155 ± 0.013 | 0.155 ± 0.013 | – |

**Table S22. Hits on AURKA, one kinase, with the structure predicted by Boltz-2 and with the experimental structure 4J8N (the T287D form), with candidates built by mean-shift, by density peaks and by single linkage: for each method four digits, the hits at Top-1, Top-3, Top-5 and Top-10, as 0 or 1 for P2Rank and the probe-only baselines and as the number of the three seeds that hit for the two models; the left value of each cell is on the structure of Boltz-2 and the right value on 4J8N**

| Method | Mean-shift | Density peaks | Single linkage |
|---|---|---|---|
| P2Rank | 0001 / 0111 | 0001 / 0111 | 0001 / 0111 |
| Probe-only, fragments alone (c0) | 1111 / 1111 | 1111 / 1111 | 0000 / 0000 |
| Probe-only, with ADP (c1) | 1111 / 1111 | 1111 / 1111 | 1111 / 1111 |
| ESM2+Probe+MCNN | 2333 / 3333 | 1222 / 3333 | 2222 / 2222 |
| DeepCoF-MCNN | 3333 / 3333 | 3333 / 3333 | 2222 / 2222 |

**Table S23. Top-3 and Top-10 hit rates of DeepCoF-MCNN and ESM2+Probe+MCNN with candidates built by mean-shift at widths σ of 3 to 6 Å, with hard assignment or with τ = 0.3, beside density peaks (mean over three training seeds, sequence-cluster split)**

|  | Density peaks | σ = 3 Å, hard | σ = 3 Å, τ = 0.3 | σ = 4 Å, hard | σ = 4 Å, τ = 0.3 | σ = 5 Å, hard | σ = 5 Å, τ = 0.3 | σ = 6 Å, hard | σ = 6 Å, τ = 0.3 |
|---|---|---|---|---|---|---|---|---|---|
| DeepCoF-MCNN Top-3 | 0.302 | 0.256 | 0.271 | 0.310 | 0.326 | 0.287 | 0.279 | 0.186 | 0.163 |
| DeepCoF-MCNN Top-10 | 0.380 | 0.341 | 0.380 | 0.395 | 0.403 | 0.310 | 0.318 | 0.202 | 0.178 |
| ESM2+Probe+MCNN Top-3 | 0.225 | 0.178 | 0.186 | 0.209 | 0.202 | 0.186 | 0.194 | 0.163 | 0.171 |
| ESM2+Probe+MCNN Top-10 | 0.287 | 0.287 | 0.302 | 0.318 | 0.326 | 0.209 | 0.217 | 0.163 | 0.171 |

## Supplementary Tables S24 and S25. Single linkage at 8 Å, the construction declared first, and the checks declared with it, and density peaks at 8 Å

Supplementary Table S24 gives the Top-3 hit rate of the methods on the 43 kinases with candidates built by single linkage at 8 Å, the construction declared first, and under the checks that the rules declared with it, each check changing one setting. [claim:C937] [evidence:E084]
The checks were declared and run for single linkage only, and they were not run with density peaks or with mean-shift. [claim:C938] [evidence:E071,E084]

**Table S24. Top-3 pocket hit rate with candidates built by single linkage at 8 Å (first column) and under the checks declared with it, 43 kinases, each other column changing one setting of it (one run, or mean ± standard deviation over three training seeds; –, not applicable)**

| Method | Split | Single linkage at 8 Å | 40 starting residues | 100 starting residues | Jaccard 0.1 | Jaccard 0.5 | Mean contact frequency |
|---|---|---|---|---|---|---|---|
| P2Rank | not used | 0.209 | – | – | 0.326 | 0.070 | – |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 | 0.140 | 0.023 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 | 0.233 | 0.093 | 0.209 |
| DeepCoF-MCNN | sequence clusters | 0.078 ± 0.013 | 0.147 ± 0.013 | 0.054 ± 0.013 | 0.256 ± 0.047 | 0.023 ± 0.023 | – |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.047 | 0.093 ± 0.070 | 0.062 ± 0.036 | 0.194 ± 0.067 | 0.023 ± 0.023 | – |

Supplementary Table S25 gives the values of density peaks at 8 Å, the construction that was the main one before mean-shift was chosen, on both splits and with the number of candidates per kinase. [claim:C939] [evidence:E084,E089]

**Table S25. Top-k pocket hit rate and Top-3 by stratum with candidates built by density peaks at 8 Å, 43 kinases (one run, or mean ± standard deviation over three training seeds; the domain-cluster folds only for the two models trained on them)**

| Method | Folds | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 |
|---|---|---:|---|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.129 | 0.118 | 0.214 |
| Probe-only, fragments alone (c0) | not used | 1.6 | 0.209 | 0.233 | 0.233 | 0.233 | 0.194 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 2.5 | 0.186 | 0.256 | 0.256 | 0.256 | 0.226 | 0.176 | 0.071 |
| DeepCoF-MCNN | sequence clusters | 4.4 | 0.178 ± 0.013 | 0.302 ± 0.000 | 0.380 ± 0.036 | 0.380 ± 0.036 | 0.323 ± 0.056 | 0.098 ± 0.034 | 0.095 ± 0.109 |
| DeepCoF-MCNN | domain clusters | 4.0 | 0.101 ± 0.013 | 0.264 ± 0.036 | 0.310 ± 0.036 | 0.310 ± 0.036 | 0.269 ± 0.049 | 0.078 ± 0.034 | 0.119 ± 0.041 |
| ESM2+Probe+MCNN | sequence clusters | 3.8 | 0.109 ± 0.036 | 0.225 ± 0.054 | 0.271 ± 0.048 | 0.287 ± 0.059 | 0.226 ± 0.032 | 0.118 ± 0.059 | 0.048 ± 0.082 |
| ESM2+Probe+MCNN | domain clusters | 4.3 | 0.163 ± 0.000 | 0.256 ± 0.023 | 0.287 ± 0.036 | 0.287 ± 0.036 | 0.280 ± 0.019 | 0.098 ± 0.068 | 0.071 ± 0.000 |

With single linkage the two models offered 1.1 to 1.2 candidates per kinase and the probe-only baselines 0.7 and 1.5, and the Top-3 hit rate on the sequence-cluster split was 0.078 ± 0.013 for DeepCoF-MCNN and 0.070 ± 0.047 for ESM2+Probe+MCNN, below the 0.163 and 0.116 of the probe-only baselines with and without ADP and the 0.209 of P2Rank, and on the domain-cluster split 0.093 ± 0.023 and 0.155 ± 0.013 (Supplementary Table S21). [claim:C940] [evidence:E084]
With 40 starting residues the Top-3 hit rate of DeepCoF-MCNN rose to 0.147 ± 0.013 and that of ESM2+Probe+MCNN to 0.093 ± 0.070 on the sequence-cluster split, and with 100 starting residues the two values were 0.054 ± 0.013 and 0.062 ± 0.036, so the number of starting residues moved the hit rate of DeepCoF-MCNN by up to 0.093. [claim:C941] [evidence:E084]
With the mean contact frequency, the Top-3 hit rate of the probe-only baseline with ADP rose from 0.163 to 0.209, the value of P2Rank, and that of the baseline with the fragments alone stayed at 0.116. [claim:C942] [evidence:E084]
The Jaccard threshold changed both the values and the order of the methods: on the sequence-cluster split the Top-3 hit rate at 0.1 was 0.326 for P2Rank, 0.256 ± 0.047 for DeepCoF-MCNN, 0.233 for the probe-only baseline with ADP, 0.194 ± 0.067 for ESM2+Probe+MCNN and 0.140 for the baseline with the fragments alone, and at 0.5 it was 0.093 for the baseline with ADP, 0.070 for P2Rank, 0.023 for the baseline with the fragments alone and 0.023 ± 0.023 for each model. [claim:C943] [evidence:E084]
With single linkage the three highest-ranked candidates matched 10 of the 114 reference pockets for P2Rank, 5 and 7 for the probe-only baselines with the fragments alone and with ADP, and 3.3 ± 0.6 for DeepCoF-MCNN and 3.0 ± 2.0 for ESM2+Probe+MCNN on the sequence-cluster split (Supplementary Table S15). [claim:C944] [evidence:E084,E091]

Linkage at 5 Å raised the number of candidates per kinase of DeepCoF-MCNN and ESM2+Probe+MCNN only to 1.8 and 1.9, against 4.7 to 7.2 with peeling (Supplementary Table S4). [claim:C945] [evidence:E084]
Single linkage at 6 Å instead of 8 Å gave DeepCoF-MCNN and ESM2+Probe+MCNN 1.6 candidates per kinase, Top-3 hit rates on the sequence-cluster split of 0.116 ± 0.047 for DeepCoF-MCNN and 0.116 ± 0.081 for ESM2+Probe+MCNN (Supplementary Table S18). [claim:C946] [evidence:E084]

With single linkage, keeping the unknown residues of the classes A and C in the candidates and in the match left the Top-3 hit rate of P2Rank, of the two probe-only baselines and of ESM2+Probe+MCNN unchanged and lowered that of DeepCoF-MCNN from 0.078 to 0.070 (Supplementary Table S20). [claim:C947] [evidence:E084,E078]
Reducing the reference pockets to their verified residues changed no value. [claim:C948] [evidence:E084,E078]
