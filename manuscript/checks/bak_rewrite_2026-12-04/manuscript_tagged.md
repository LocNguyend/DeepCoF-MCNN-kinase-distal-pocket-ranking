# DRAFT — NOT FOR SUBMISSION

This scaffold is intentionally incomplete. Remove this banner only after every local
validator passes and accountable human authors approve the final document.

# Ranking distal ligand-binding pockets of human protein kinases with frozen co-folding and protein language model features, with a closer look at Aurora kinase A

## Abstract

We ask whether, with the ATP pocket set aside, a method ranks a distal pocket of a human protein kinase that held a drug-like ligand among its three best candidates. [claim:C526] [evidence:E070,E071]
Our two models were trained on 58 kinases in five sequence-cluster folds; pockets were scored on 43 kinases with 114 reference pockets from Kincore Allosteric ligands, a question made primary after residue-level results were known. [claim:C527] [evidence:E023,E070]
On sequence-cluster folds the Top-3 hit rate was 0.209 for P2Rank (training overlap not analysed), 0.163 and 0.116 for Boltz-2 probe contact frequencies with and without ADP, 0.101 ± 0.036 for ESM2+Probe+MCNN and 0.085 ± 0.013 for the main model, DeepCoF-MCNN (three seeds). [claim:C528] [evidence:E071,E043]
Under the declared rules both trained models offered about one candidate per kinase and matched no pocket 10 Å or more from the ATP site; method order changed with the matching threshold. [claim:C529] [evidence:E071,E074]
On domain-cluster folds the declared Top-3 hit rates were lower (0.062 and 0.039); with density peaks, a later check, they were 0.217 and 0.163 on domain-cluster folds and 0.248 and 0.233 on sequence-cluster folds. [claim:C530] [evidence:E072,E073,E078,E081]
In Aurora kinase A, the 10 highest scores of DeepCoF-MCNN held 5, 4 and 2 of the 14 residues of a second pocket in three seeds, against 0.35 expected by chance among all residues and 2.30, 2.07 and 1.61 among their labelled positives, but on sequence folds its single candidate counted for a neighbouring pocket in all three seeds. [claim:C531] [evidence:E035,E076]
A Boltz-2 co-folding check did not separate second-pocket ligands from a decoy. [claim:C532] [evidence:E035]
Boltz-2 and the reference ligands share the Protein Data Bank, so memorisation cannot be excluded. [claim:C533] [evidence:E006]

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
The models of references 2 and 3 were trained on LIGYSIS and tested on the Kincore kinases, whereas ours are trained and tested on the kinase residues of the Kincore class Allosteric, from 58 human proteins, on clusters that do not overlap. [claim:C033] [evidence:E008,E009,E005,E023]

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

AURKA is one of the 58 kinases of this study (UniProt O14965, 403 residues, 61 positive residues); its cluster holds no other protein and it lies in the test part of fold 2. [claim:C156] [evidence:E035,E025,E023]
Grouping the ligand copies of the 200 usable structures of AURKA by the residues they touch gives an ATP pocket of 56 residues and a second pocket of 14 residues, 166 to 206, with 36 ligand copies of at least 15 heavy atoms (the grouping of the pocket analysis, which has no size limit, puts 41 copies in it). [claim:C157] [evidence:E035]
The 36 entries of the second pocket cite 6 primary publications in their headers, and the titles of 4 of these publications name the interaction between AURKA and TPX2 (30 of the 36 entries). [claim:C158] [evidence:E035]
The label of AURKA mixes pockets: 10 of its 61 positive residues (143, 144, 162, 164, 174, 177, 181, 274, 276, 277) touch only ligands that lie next to the ATP pocket (pocket 3 of the pocket analysis), and all 14 residues of the second pocket are positive. [claim:C159] [evidence:E035]
The residues of the second pocket are therefore scored by a rule that was written before the scores were made and that fixes the values of k in advance. [claim:C160] [evidence:E035]

### 1.4 Aims and study design

We ask two questions about ligand-binding sites away from the ATP pocket on human protein kinases. [claim:C023] [evidence:E070,E071]
First, with the ATP pocket set aside, does a method place at least one pocket that has held a drug-like ligand of the Kincore class Allosteric among its three highest-ranked candidates for kinases of sequence clusters held out of the training of the models of this study, and how do DeepCoF-MCNN, ESM2+Probe+MCNN, the probe contact frequencies of Boltz-2 used without a neural network, and P2Rank compare? [claim:C206] [evidence:E071,E072]
Second, for AURKA, a kinase of the 58 that lies in the test part of fold 2 and whose structures hold ligands in a second pocket besides the ATP pocket, does DeepCoF-MCNN give high scores to the residues of the second pocket, and do ligands that Boltz-2 places on AURKA contact these residues? [claim:C208] [evidence:E005,E028,E035]
The main model, DeepCoF-MCNN, is a network over neighbouring residues that receives the ESM-2 embedding and three groups of frozen Boltz-2 features: S, summaries of the single and pair representations computed without a ligand, G, geometry of the predicted apo structure, and Q, contact frequencies of probe ligand fragments; ESM2+Probe+MCNN receives the group Q alone. [claim:C207] [evidence:E005,E070]

To answer them we use the crystal structures that Kincore lists with an Allosteric ligand on a human kinase, 445 of which give contact residues, merged by protein into 58 kinases with 35,188 residues, of which 1,295 (3.7%) are positive. [claim:C024] [evidence:E022,E023]
The 58 proteins fall into 45 sequence clusters, the clusters are assigned to five folds, every protein is scored once by a model trained on other clusters, and three training seeds are run. [claim:C025] [evidence:E025,E005,E029]
This pocket question was made the main one after the residue-level results of the six models of this study had been obtained, so it was not declared before those results were seen; its rules were written before any pocket-level result was computed (Methods). [claim:C035] [evidence:E071]
The rule for the second question concerns AURKA only and is declared in the Methods. [claim:C161] [evidence:E035]
The models are trained on labels of single residues, and the comparison of the six models on the 58 proteins with that label, with the four comparisons declared before the runs, is given in the Supplementary material; at the residue level we also place two published predictors of ligand-binding residues, the fine-tuned ESM-2 of the two studies above (LBS-pLM) and P2Rank, next to DeepCoF-MCNN and ESM2+Probe+MCNN as an exploratory comparison. [claim:C271] [evidence:E044]

Boltz-2 was trained on structures from the Protein Data Bank, and our labels come from the same kind of complex, so a change that its features cause cannot be separated from memorisation; we therefore report the scores of the models side by side and test no difference between them. [claim:C026] [evidence:E006,E005]

## 2 Materials and Methods

### 2.1 Data sources and ligand selection

Kincore assigns each ligand in each kinase chain of the Protein Data Bank to a ligand type [1]; we used its tables of human and non-human kinase chains, kept the chains that carry a ligand labelled Allosteric, and kept the proteins whose UniProt accession is listed in the table of human kinases. [claim:C038] [evidence:E007,E021,E019]
A ligand that Kincore labels Type 3, which binds next to the ATP site, is not used, so a residue that touches only a Type 3 ligand is negative. [claim:C116] [evidence:E019,E022]
The 835 entries of the chains that carry a Type 3 or Allosteric ligand in the two tables were downloaded as mmCIF files from the file server of the Protein Data Bank [21], each file was checked for a valid compressed stream and recorded with its SHA-256, and 447 of these entries hold an Allosteric ligand of one of the 58 proteins. [claim:C039] [evidence:E004,E019,E023]
For each chain the ligand and its type are read from the Ligand and Ligand type columns of the Kincore table, and the atoms of the ligand are the HETATM atoms with the listed component code and residue number in the same chain. [claim:C040] [evidence:E019]
Two labels are built from these ligands: the binary label, with which every model was trained and with which the residue-level results of Tables 10 to 15 and of Supplementary Tables S16 to S20 were obtained, and a label with five residue states, which is used only to score predictions, in the pocket analysis and in Tables 8 and 9. [claim:C511] [evidence:E022,E070]
In the first of the two labels, the binary label, no ligand is excluded, so ions and crystallisation additives are kept, and because Kincore labels as Allosteric any small molecule outside the ATP site, a positive residue means that some molecule sat there in the crystal, and a negative residue means only that none was seen. [claim:C041] [evidence:E007,E019]
The label is therefore positional and not functional, so throughout this work the label and the residues it marks are called distal ligand-binding, and the word allosteric is used only for the Kincore class name and for sites whose regulatory role a cited experiment has shown. [claim:C450] [evidence:E007]
Of the 862 ligand rows with a contact residue, 659 are drug-like, which here means a ligand of 10 to 50 heavy atoms that is neither an ion nor a crystallisation additive (judged by a fixed list of component codes and by the chemical name), and 14 of the 58 proteins have no such ligand, so their positive residues come only from ions, additives or molecules of other sizes. [claim:C117] [evidence:E023]
Of the 68 human proteins of the Kincore table, the 58 of at most 1,132 residues are used, because the run time of the Boltz-2 probe runs on a 16 GB GPU rose steeply with the length of the protein; the 10 proteins of 1,161 to 1,711 residues (13,569 residues, 178 positive residues) are not run. [claim:C122] [evidence:E026,E023]
The cut was made after the lengths and the run times were seen and before any result of a model, and by length and not by label. [claim:C217] [evidence:E026,E023]

### 2.2 Dataset construction and sequence-cluster cross-validation

A residue of the protein chain is positive for a ligand when any heavy atom of the residue lies within 4.0 Å of any heavy atom of the ligand, taking the first model of the file, removing hydrogens, keeping for atoms with alternative locations the location of highest occupancy, and numbering residues as the file does. [claim:C042] [evidence:E019]
Of the 447 entries, 445 give at least one contact residue, with 862 ligand rows in all; in one entry the listed ligand was not found and in one entry no residue lay within 4.0 Å. [claim:C043] [evidence:E023,E019]
Each contact residue is mapped to its position in the UniProt sequence of the protein by the alignment that the depositors give in the file, or by a local alignment of the Smith–Waterman kind with the BLOSUM62 substitution matrix and a linear gap penalty of 6 when the identity of the structure with UniProt at the mapped positions is below 0.9 [22,23]. [claim:C044] [evidence:E015,E019,E055,E056]
Of 6,502 contact residues, 8 (0.12%) could not be mapped and no chain was dropped, the alignment in the file was used for 563 of the 583 chains and a local alignment for the other 20, and every protein has a UniProt sequence, which is the sequence that is scored. [claim:C045] [evidence:E022,E023]
In the binary label a position of a protein is positive when it is a contact residue of an Allosteric ligand in at least one chain of at least one entry. [claim:C046] [evidence:E022,E019]
Part A of Table 1 gives the entries, ligand rows, proteins and positive residues of all ligands, of the drug-like ligands and of the other ligands, and part B sets the binary label beside the five-state label described below. [claim:C047] [evidence:E023,E070]

**Table 1. Composition of the labelled data: (A) the binary label by kind of ligand; (B) the binary label beside the five-state label**

| A. Ligands | Entries | Ligand rows | Proteins | Positive residues |
|---|---:|---:|---:|---:|
| All ligands (the label) | 445 | 862 | 58 | 1,295 |
| Drug-like ligands | 403 | 659 | 44 | 985 |
| Other ligands | 81 | 203 | 21 | 310 |

| B. Quantity | Binary label (all ligands) | Five-state label |
|---|---:|---:|
| Proteins | 58 | 44 |
| Sequence clusters | 45 | 35 |
| Residues of these proteins | 35,188 | 25,673 |
| Positive residues | 1,295 | 984 |
| Negative residues | 33,893 | 17,699 |
| Unknown: only a ligand that is not drug-like | not used | 221 |
| Unknown: not resolved in a usable structure | not used | 6,555 |
| Unknown: drug-like molecule without a Kincore ligand label | not used | 214 |
| Residues that are scored | 35,188 | 18,683 |
| Positive share of the scored residues | 3.68% | 5.27% |

An entry can carry ligands of both kinds, which is why the entries of the two kinds add up to more than 445, and 310 of the 1,295 positive residues touch only ligands that are not drug-like. [claim:C048] [evidence:E023]
The 58 proteins are all human according to the organism recorded in UniProt [24] (checked for the 68 human proteins of the Kincore table, of which these are 58), 4 of them are longer than 1,022 residues, and the sequence of each is its UniProt sequence. [claim:C049] [evidence:E024,E023]
The 35,188 residues of the 58 proteins are the units that are scored with the binary label. [claim:C050] [evidence:E022,E023]

The five-state label is defined on the residues of the 44 proteins that have a drug-like positive residue, with the filter of drug-like ligands of Table 1; its rules were written in a dated file before it was built and after the residue-level results of the binary label had been obtained, and no model was trained with it. [claim:C453] [evidence:E070]
A residue is positive when it lies within 4.0 Å of a drug-like ligand that Kincore labels Allosteric, and it is unknown when only a ligand of that class that is not drug-like lies there, when no usable structure of the protein resolves it, or, for a residue that would otherwise be negative, when a drug-like molecule without a Kincore ligand label contacts it from a site that does not essentially lie in the ATP pocket; every other residue is negative. [claim:C454] [evidence:E070]
A structure is usable when its resolution is 3.0 Å or better; resolved residues are read from the 835 entries above and from 3,609 further entries, downloaded mostly to cover all entries of the accessions of these proteins, and 4,077 of the 4,444 entries pass this filter. [claim:C455] [evidence:E070]
On the 44 proteins (25,673 residues in 35 sequence clusters) 984 residues are positive, 17,699 negative and 6,990 unknown (221, 6,555 and 214 of the three kinds in the order given above), and unknown residues are left out of every measure computed with this label. [claim:C456] [evidence:E070]
The 984 positive residues are one fewer than the 985 of the drug-like ligands in Table 1, because residue 24 of P54646 touches a drug-like ligand only in entry 4CFE, whose resolution of 3.023 Å does not pass the filter. [claim:C575] [evidence:E070,E023]
The rule for the molecules without a label and the resolution filter were added after a first run of the pocket table, whose hit rates are the same with and without them. [claim:C457] [evidence:E070,E071]

The 117 sequences of the proteins that Kincore lists with a Type 3 or Allosteric ligand, human and non-human, were searched against each other with MMseqs2 [25] (easy-search, sensitivity 7.5, E-value 1e-3, at most 1,000 target sequences, program version 8cc5ce367b56), and two of the 58 proteins of this study were linked when a hit between them had a sequence identity of at least 0.30 and a coverage of at least 0.8 on both sequences. [claim:C051] [evidence:E003,E019,E025]
Linked proteins were joined by single linkage into 45 clusters, of which 39 hold one protein; the largest holds 9 proteins and 524 (40.5%) of the 1,295 positives. [claim:C052] [evidence:E025,E003,E023]
A link through a protein that is not among the 58 is not used, so two proteins lie in one cluster only when a chain of hits among the 58 joins them. [claim:C119] [evidence:E025,E019]
The clusters were packed into five folds without random numbers: clusters were taken in order of decreasing positives and proteins, and each went to the fold with the fewest positives so far, then the fewest proteins. [claim:C053] [evidence:E025,E019]
The cluster of 9 proteins stays whole and forms fold 0 alone, and the other four folds hold 6, 12, 13 and 13 clusters in their test parts (Table 2). [claim:C054] [evidence:E025,E023]
For each fold used as the test part, the clusters of the other four folds were packed into five bins that balance the number of proteins, the bin whose numbers of proteins and of positives deviate least from 20% of those of the four folds (the sum of the two relative deviations) is the validation part, and the rest is the training part (Table 2). [claim:C055] [evidence:E019,E025,E023]
The validation part of a fold holds 8 to 10 proteins and 140 to 284 positives, so the early stopping rests on a small number of proteins. [claim:C121] [evidence:E025,E023]
In every fold no cluster lies in two parts. [claim:C056] [evidence:E025,E023]

**Table 2. Composition of the five folds by clusters, proteins, residues and positive residues (positive rate is the positive residues divided by the residues)**

| Fold | Clusters | Proteins | Residues | Positive residues | Positive rate | Validation proteins | Training proteins |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 9 | 3,375 | 524 | 0.155 | 10 | 39 |
| 1 | 6 | 7 | 4,946 | 193 | 0.039 | 10 | 41 |
| 2 | 12 | 13 | 7,517 | 193 | 0.026 | 9 | 36 |
| 3 | 13 | 14 | 7,967 | 193 | 0.024 | 8 | 36 |
| 4 | 13 | 15 | 11,383 | 192 | 0.017 | 8 | 35 |
| All | 45 | 58 | 35,188 | 1,295 | 0.037 | | |

The proteins, residues and positive residues of a row are those of its test part, and the validation and training proteins are those used when that fold is the test part. [claim:C057] [evidence:E025,E023]
The rule separates full-length sequences and not kinase domains: among the 117 proteins, 109 had a relative over a kinase domain (identity of at least 0.30 over an alignment of at least 150 residues) in a different cluster, this was not recounted for the 58 proteins, and the folds therefore do not separate kinase families. [claim:C058] [evidence:E003]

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
The loss is the binary cross-entropy of Equation 4, averaged over the <i>n</i> residues of a batch of eight proteins, which are padded to the length of the longest protein of the batch, the padded positions not being scored. [claim:C064] [evidence:E019]

<p align="center"><i>L</i> = −(1 / <i>n</i>) Σ<sub><i>i</i></sub> [ <i>w</i><sub>+</sub> <i>y</i><sub><i>i</i></sub> ln <i>p</i><sub><i>i</i></sub> + (1 − <i>y</i><sub><i>i</i></sub>) ln(1 − <i>p</i><sub><i>i</i></sub>) ] &emsp;&emsp; (4)</p>

In Equation 4, <i>y</i><sub><i>i</i></sub> is 1 for a positive residue and 0 otherwise, and <i>w</i><sub>+</sub> is the number of negative residues divided by the number of positive residues in the training part of the fold. [claim:C065] [evidence:E019]
The weights were trained with AdamW [26] (learning rate 1e-3, weight decay 1e-2) for at most 100 epochs, the order of the training proteins was shuffled in every epoch, and training stopped when the AUPR on the validation proteins had not improved for 10 epochs. [claim:C066] [evidence:E019]
The weights of the epoch with the best validation AUPR scored the test proteins of the fold, so every protein is scored once, by a model that saw neither its cluster in training nor its cluster in validation. [claim:C067] [evidence:E019]
A training seed was set at the start of each fold, and every model was trained with three seeds (2026, 2027 and 2028), so the spread between training runs is measured by the standard deviation of a score over the three seeds. [claim:C068] [evidence:E019,E016,E029]

### 2.4 Frozen Boltz-2 features and their combination with ESM-2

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
The check compared each fragment with the 626 distinct ligand codes of the labels of the earlier version of the study (Type 3 and Allosteric ligands of 117 proteins, which include the ligands of the present label) that have a structure, with Morgan fingerprints of radius 2 and 2,048 bits [29]: the largest Tanimoto similarity was 0.462 for indole, 0.364 for 3-hydroxypyridine and 0.240 for 4-methylpiperidine, and the fragment is contained as a substructure in 45, 1 and 17 of the 626 ligands. [claim:C144] [evidence:E030]
43 of the 669 ligand codes have no structure in the folder used and were not checked, no threshold of similarity was set, no other set of fragments was tried, and the effect of the choice of fragments on group Q was not measured. [claim:C145] [evidence:E030]

Boltz-2 version 2.2.1 was run in its own environment (Python 3.11.7, torch 2.5.1 with CUDA 12.1, numpy 1.26.4) on one GPU with 16 GB, with the weights read from a local copy and the optimised kernels switched off. [claim:C187] [evidence:E037,E020]
Every input holds the full UniProt sequence of one protein as a single chain with an empty multiple sequence alignment, so that Boltz-2 reads the sequence only, and the numbers of recycling and of sampling steps are the defaults of the program, 3 and 200, and were not set. [claim:C188] [evidence:E041,E037]
For groups S and G one structure sample was drawn with seed 2026 and the representations of the Pairformer were written, and for group Q three samples were drawn with seed 2026 for each of the three fragments in each of the two conditions. [claim:C189] [evidence:E037]
The apo runs gave group S for all 58 proteins and took 3.7 hours in total, from 92 s for 298 residues to 817 s for 1,132 residues. [claim:C202] [evidence:E041]
Group G has no value for three proteins (P49759, Q13873 and Q8NB16), because no anchor of the ATP pocket was found in their sequences, and for 6 of the other 55 only the aspartate anchor was found; the three carry the missing-feature flag. [claim:C203] [evidence:E041]
The probe runs gave group Q for all 58 proteins (348 inputs) and took 46.7 hours in total; the calls for the two longest proteins took 5.8 and 6.0 hours, the second at the limit of six hours, and its input with the fragment 4-methylpiperidine and ADP was repeated. [claim:C204] [evidence:E041]

### 2.5 Network architecture and model variants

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
The block and its windows were chosen after the positive residues had been counted along the chain: 92.6% of the 1,295 positives have another positive within 4 residues on either side, against 57.5% expected when each positive keeps its place and the other positives of its protein are placed at random, and 97.8% within 16 residues, against 80.1%; 60.5% of the 699 runs of consecutive positives hold one residue, and the groups of positives that lie less than 5 residues apart have a median width of 3 residues and a 90th percentile of 11 residues. [claim:C129] [evidence:E027]
This count does not show that reading the neighbours improves the score; it is the reason for trying the block. [claim:C130] [evidence:E027]
The windows 4, 8 and 16 with no projection were set before any model was trained. [claim:C190] [evidence:E038]
Nineteen settings of DeepCoF-MCNN (two to five windows and a block width of 64, 128, 256 or 1,280) were compared on the validation AUPR over the three seeds, by a rule fixed before the comparison: a setting replaces the default only when its mean validation AUPR exceeds that of the default by more than the standard deviation of the default over the seeds, and no test score is read for this choice. [claim:C226] [evidence:E038]
The default had a mean validation AUPR of 0.1466 with a standard deviation of 0.0153 over the seeds, the highest mean was 0.1477 for the windows 4,8 with the width 1280, a gain of 0.0011, and 0 of the 19 settings passed the rule, so the default was kept. [claim:C191] [evidence:E038]

ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN and ESM2+Probe+MCNN add one Boltz-2 group to ESM2+MCNN, and DeepCoF-MCNN adds all three; ESM2+MCNN is the same network without any Boltz-2 term, so these four models differ from it only in the groups that are switched on. [claim:C081] [evidence:E005,E028]
The groups enter through Equation 8, whose terms of a switched-off group are zero, and the vector <i>h</i><sub><i>i</i></sub> then goes through Equations 5 to 7, 2 and 3. [claim:C082] [evidence:E005]

<p align="center"><i>h</i><sub><i>i</i></sub> = <i>a</i><sub><i>i</i></sub> + <i>g</i><sub>1,<i>i</i></sub> <i>U</i><sub>1</sub> <i>s̃</i><sub><i>i</i></sub> + <i>g</i><sub>2,<i>i</i></sub> <i>U</i><sub>2</sub> <i>z̃</i><sub><i>i</i></sub> + <i>W</i><sub>G</sub> <i>γ</i><sub><i>i</i></sub> + <i>W</i><sub>Q</sub> <i>q</i><sub><i>i</i></sub> &emsp;&emsp; (8)</p>

In Equation 8, <i>a</i><sub><i>i</i></sub> = LayerNorm(<i>x</i><sub><i>i</i></sub>) has 1,280 numbers, <i>s̃</i><sub><i>i</i></sub> = LayerNorm(<i>V</i><sub>1</sub> <i>s</i><sub><i>i</i></sub>) and <i>z̃</i><sub><i>i</i></sub> = LayerNorm(<i>V</i><sub>2</sub> <i>ζ</i><sub><i>i</i></sub>) are 32 numbers each, where <i>s</i><sub><i>i</i></sub> is the single representation and <i>ζ</i><sub><i>i</i></sub> the summary of the pair representation of group S, <i>U</i><sub>1</sub> and <i>U</i><sub>2</sub> (1,280 × 32) lift them to 1,280 numbers, and the two gates (<i>g</i><sub>1,<i>i</i></sub>, <i>g</i><sub>2,<i>i</i></sub>) are the sigmoid of a linear map of the concatenation of <i>a</i><sub><i>i</i></sub>, <i>s̃</i><sub><i>i</i></sub> and <i>z̃</i><sub><i>i</i></sub>. [claim:C083] [evidence:E005]
S enters through two gated terms, one for <i>s</i> and one for the summary of <i>z</i>, because Boltz-2 gives these two kinds of output, one for residues and one for pairs of residues. [claim:C115] [evidence:E005]
The geometry vector <i>γ</i><sub><i>i</i></sub> of group G (five numbers) and the four numbers <i>q</i><sub><i>i</i></sub> of group Q each pass through one linear map to 1,280 numbers, <i>W</i><sub>G</sub> and <i>W</i><sub>Q</sub>, without a gate, and all maps are learned together with the layers of ESM2+MCNN. [claim:C084] [evidence:E005,E038]
During training the Boltz-2 terms of a whole protein are set to zero with probability 0.2, so that the network does not depend on them for every protein. [claim:C086] [evidence:E005,E019]

Table 3 lists the six models; the main model, which has the network over neighbouring residues and all three Boltz-2 groups, is called DeepCoF-MCNN (DeepCoF stands for deep learning combined with a co-folding model, here Boltz-2), and each other model is named by its inputs in the order in which they enter: the ESM-2 embedding, the Boltz-2 group (Pairformer for group S, Geometry for G and Probe for Q) and the network over neighbouring residues (MCNN). [claim:C091] [evidence:E005,E028]

**Table 3. Configuration of the six models compared in this study**

| Model | Input from ESM-2 | Network over neighbouring residues | Boltz-2 groups | Treatment of the groups | Parameters |
|---|---|---|---|---|---:|
| ESM2+MLP | frozen embedding, 1,280 numbers | none, each residue alone | none | not applicable | 86,337 |
| ESM2+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | none | not applicable | 124,289 |
| ESM2+Pairformer+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | S | the numbers of the group, two gated terms | 236,227 |
| ESM2+Geometry+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | G | the numbers of the group, one linear map | 131,969 |
| ESM2+Probe+MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | Q | the numbers of the group, one linear map | 130,689 |
| DeepCoF-MCNN | frozen embedding, 1,280 numbers | multi-scale depthwise convolutions, windows 4, 8 and 16 | S, G and Q | the numbers of the groups, two gated terms (S) and one linear map each (G and Q) | 250,307 |

In Table 3 the column of the Boltz-2 groups lists the groups that are switched on in a model, and the number of parameters, which grows from 86,337 for ESM2+MLP to 250,307 for DeepCoF-MCNN, is the number of weights that are trained. [claim:C316] [evidence:E028,E005]

Two controls separate the information in a Boltz-2 group from the inputs and the parameters that the group adds to the network. [claim:C092] [evidence:E005,E066]
In the shuffle control every protein receives the stored feature file of another protein, by a permutation without a fixed point among the proteins that have the group, drawn with the random stream started at 2026; row <i>i</i> of a protein of <i>N</i> residues takes row <i>i</i> modulo <i>M</i> of its donor of <i>M</i> residues, so every number is a stored Boltz-2 number and the distribution of the group is kept while its correspondence with the protein is destroyed. [claim:C416] [evidence:E066,E005]
A protein without the file of a group stays without it, so the proteins whose Boltz-2 terms are switched off are the same ones as in the run that is controlled, and the embeddings, the labels, the folds, the seeds and the training recipe are unchanged. [claim:C417] [evidence:E066,E005]
The control is run on DeepCoF-MCNN four times, with group S shuffled, with group G shuffled, with group Q shuffled and with the three shuffled together. [claim:C418] [evidence:E066]
In the size control ESM2+MCNN is given two more windows, 32 and 64, which brings it to 249,729 parameters against the 250,307 of DeepCoF-MCNN while it reads no Boltz-2 number of any kind. [claim:C419] [evidence:E066,E028]
A shuffle destroys the information of a group about the protein and at the same time the correspondence of the group with the positions along the chain of that protein, so it does not separate these two. [claim:C420] [evidence:E066,E005]
The Boltz-2 groups are added to the network with MCNN only, so the models with a group and without MCNN were not trained and the effect of a group is not measured in the network that scores each residue alone. [claim:C131] [evidence:E028]

### 2.6 Evaluation metrics and declared comparisons

Every model gives a score to each of the 35,188 residues, out of fold, and no threshold is chosen, so all measures are threshold-free. [claim:C093] [evidence:E019,E023]
Macro AUPR over proteins is the mean over the 58 proteins of the average precision of the residues of one protein, and macro AUPR over clusters is the mean over the 45 clusters of the mean over the proteins of a cluster. [claim:C094] [evidence:E019,E023]
Micro AUPR is the average precision of all residues pooled, and AUROC is the area under the receiver-operating-characteristic curve of all residues pooled, with tied scores given their average rank. [claim:C095] [evidence:E019]
Average precision is the step-form area under the precision–recall curve, as in scikit-learn [30], with tied scores treated as one threshold. [claim:C096] [evidence:E019,E062]
The precision–recall curve and the average precision are read before the AUROC because 3.7% of the residues are positive: on such a label the visual reading of a ROC plot can be too favourable, while a precision–recall plot shows the share of true positives among the positive predictions [31]. [claim:C407] [evidence:E063,E023]
The unit of a pooled measure is one residue and not one protein, so every residue of every protein counts once and a model can be right about one residue of a protein and wrong about another. [claim:C097] [evidence:E019]
A pooled score is dominated by the proteins with many residues, which is why the macro scores come first. [claim:C098] [evidence:E019]
Three of the five measures are computed on pooled residues, the micro AUPR, the micro AUPR without fold 0 and the AUROC, the second of them on a subset of the same residues, and two are averages over proteins or clusters, so a model that is above another in all five measures is not above it in five independent measures. [claim:C412] [evidence:E019,E023]
The micro scores pool the scores of five models, one per fold, whose scales may differ, so micro AUPR is also given without fold 0. [claim:C099] [evidence:E019,E016]
The random level of a measure is its mean over 200 draws, in each of which every residue of the 58 proteins receives a score drawn uniformly at random, with seed 2026. [claim:C192] [evidence:E019,E029]
The figures show the ROC curve and the precision–recall curve of the pooled out-of-fold scores, written at fixed false-positive rates and fixed recall levels, and the curve of a model with three seeds is the mean of its three curves at the same points. [claim:C315] [evidence:E045]
No interval is computed and no test is run: models are compared by placing their scores side by side, and the spread between training runs is shown as the standard deviation over three seeds, which are too few to give an interval. [claim:C100] [evidence:E005,E029]
Four comparisons of residue-level scores were declared before the runs, when the ranking of residues by the six models was one of the questions of this study, in this order: DeepCoF-MCNN against ESM2+MCNN (C1), and ESM2+Pairformer+MCNN, ESM2+Geometry+MCNN and ESM2+Probe+MCNN each against ESM2+MCNN (C2 to C4); they are reported with the six models in the Supplementary material. [claim:C101] [evidence:E005,E028]
The ranking by ESM2+MLP is set next to the random level of each measure, and no comparison is declared for it. [claim:C102] [evidence:E005,E035]
The question about AURKA is answered by the rule for AURKA, which was written before the scores of AURKA were read. [claim:C209] [evidence:E005,E035]
Every other comparison is exploratory, and no adjustment for the number of comparisons is made because no test is run. [claim:C210] [evidence:E005,E035]
The comparison of ESM2+MCNN with ESM2+MLP changes the network only, and the comparison of DeepCoF-MCNN with ESM2+MLP changes the network and adds the Boltz-2 groups, so the difference of the second is not assigned to either change; both are exploratory. [claim:C132] [evidence:E028]

### 2.7 Published models used for comparison

Two published predictors of ligand-binding residues were scored on the same 58 proteins and with the same measures as the six models, and they were run as they are, so no model of this subsection is trained, tuned or chosen here. [claim:C264] [evidence:E044]
LBS-pLM is the ESM-2 model with 650 million parameters that the two studies of the Introduction fine-tuned on ligand-binding residues of the LIGYSIS data set, and we ran the code and the released weights of its repository with the full UniProt sequence of each protein as input. [claim:C265] [evidence:E008,E009,E044]
A sequence longer than 1,022 residues was read in windows of 1,022 residues with a stride of 511 residues and the score of a residue is the mean over the windows that cover it, because the repository does not say what to do with a longer chain and four of the 58 proteins are longer. [claim:C266] [evidence:E044]
The repository lists the training and validation proteins of its data sets but does not say which file trained the released weights: 22 of the 58 proteins are in the training or validation list of the filtered LIGYSIS data set and 39 are in the training list of the unfiltered one, and AURKA is in none of the lists, so the scores of LBS-pLM are not out of fold for these proteins. [claim:C267] [evidence:E044]
To remove this overlap from the comparison, the measures are also computed on the proteins of the 58 whose UniProt accession is in none of the three lists (the training and validation lists of the filtered data set and the training list of the unfiltered one), which are 19 proteins in 16 clusters, with 516 positive residues; only the accession is compared, so a relative of a listed protein is not removed. [claim:C282] [evidence:E044]

P2Rank is a machine-learning tool that predicts ligand-binding sites from a protein structure; version 2.5.1 with the profile alphafold was run on the apo structures that Boltz-2 predicted for the 58 proteins (the structures of group G, with the confidence of Boltz-2 in the B-factor column), and the score of a residue is the probability column of its residue table. [claim:C268] [evidence:E043,E044]
The profile alphafold is the model that P2Rank offers for a predicted structure, which its web server added for the structures of the AlphaFold model database when no experimental structure is available [33,14]. [claim:C408] [evidence:E064,E065]
P2Rank was trained by its authors on other data, its overlap with the 58 proteins was not analysed, and it reads a predicted structure and not an experimental one. [claim:C269] [evidence:E044]
Neither model was trained for the label of this study, so the comparison shows how a general predictor of ligand-binding residues ranks the residues of this label and not how well it could rank them when trained for it. [claim:C270] [evidence:E044,E005]

### 2.8 Pockets, scoring rule and mutant forms of Aurora kinase A

AURKA (UniProt O14965, 403 residues) is the protein that is studied in detail here: it is one of the 58 proteins, its cluster holds no other protein, and it lies in the test part of fold 2, so the model that scores it is trained and validated on other clusters. [claim:C162] [evidence:E025,E035]
All 202 entries that the RCSB lists for O14965 were downloaded as mmCIF files, and not only the entries that Kincore lists with an Allosteric ligand, because the pockets are defined from every ligand of AURKA, including the nucleotides of the ATP pocket. [claim:C163] [evidence:E035,E036]
A chain was used when the alignment given in the file maps it to O14965, at least 30 of its residues were compared and at least 0.9 of them have the amino acid of UniProt at the mapped position, as for the labels; 200 of the 202 entries gave a usable structure and 0 chains were dropped for low identity. [claim:C164] [evidence:E019,E036]

A ligand copy is a group of at least 15 heavy atoms, hydrogens removed and the first model only, that is not a part of a polymer chain of the file, so modified amino acids are not ligands; its contact residues are the residues of the same chain that have a heavy atom within 4.0 Å of a heavy atom of the copy, numbered in the UniProt sequence. [claim:C165] [evidence:E019,E035]
The 284 copies with at least one contact residue were linked in pairs when the Jaccard index of their contact residues is at least 0.5 (Equation 9) and were joined by single linkage into 9 groups, called pockets and numbered by decreasing size. [claim:C166] [evidence:E035,E036]

<p align="center"><i>J</i>(<i>A</i>, <i>B</i>) = |<i>A</i> ∩ <i>B</i>| / |<i>A</i> ∪ <i>B</i>| &emsp;&emsp; (9)</p>

In Equation 9, <i>A</i> and <i>B</i> are the sets of contact residues of two ligand copies and |<i>A</i>| is the number of residues of a set; the index is 1 for two identical sets and 0 for two sets with no residue in common. [claim:C167] [evidence:E035]
The ATP pocket is the pocket that holds the most copies of a nucleotide (ACP, AD9, ADN, ADP, AGS, AMP, ANP, APC, APR, ATP, ATR, GDP, GNP, GSP or GTP), and the target pocket is the second pocket by size; the two rules were fixed in the scripts before any score of AURKA was read and use no score of any model. [claim:C168] [evidence:E035]
The ATP pocket is pocket 1, with 235 copies, 102 of them nucleotides, and 56 residues, and the target pocket is pocket 2, with 36 copies of 32 ligand codes in 36 entries, 1 of them a nucleotide, and 14 residues. [claim:C169] [evidence:E035,E036]
The two pockets share 3 residues, and each of the other 7 pockets holds 4 copies or fewer. [claim:C218] [evidence:E035,E036]
At a threshold of 0.3, used for the first grouping of AURKA, the two largest pockets had the same numbers of copies, ligand codes and residues and the same range of residues, and the third and fourth pockets differed. [claim:C170] [evidence:E036]
The label of AURKA is not changed: the models are trained and scored on the label of the 58 proteins, and the split of its 61 positive residues by pocket is used only to define the target. [claim:C171] [evidence:E035,E036]
Of the 61, 39 residues touch only pockets other than the ATP pocket, 10 only the ATP pocket, 6 both, and 6 none of the pockets. [claim:C213] [evidence:E035,E036]

The model used here is DeepCoF-MCNN, in the weights that it has when AURKA is in the test part (fold 2), the evaluation uses the scores that this model gives to the residues of AURKA in each of the three training seeds, and the mutant forms are scored by the same weights and are never used in training. [claim:C172] [evidence:E028,E025,E039]
For each of five values of <i>k</i>, 10, 15, 20, 30 and 50, <i>T</i><sub><i>k</i></sub> is the set of the <i>k</i> residues with the highest scores, with tied scores ordered by the smaller position, and the precision and the recall of <i>T</i><sub><i>k</i></sub> for the residues <i>R</i> of the target pocket are given by Equations 10 and 11. [claim:C173] [evidence:E035]

<p align="center"><i>P</i><sub><i>k</i></sub> = |<i>T</i><sub><i>k</i></sub> ∩ <i>R</i>| / <i>k</i> &emsp;&emsp; (10)</p>

<p align="center"><i>C</i><sub><i>k</i></sub> = |<i>T</i><sub><i>k</i></sub> ∩ <i>R</i>| / |<i>R</i>| &emsp;&emsp; (11)</p>

In Equations 10 and 11, <i>R</i> is the set of the 14 residues of the target pocket, <i>P</i><sub><i>k</i></sub> is the precision and <i>C</i><sub><i>k</i></sub> the recall; scores given at random give an expected recall of <i>k</i> / 403 and an expected precision of 14 / 403, and the whole scale of <i>k</i> is reported, not one value chosen after the scores are seen. [claim:C174] [evidence:E035,E036]
The average precision of the 403 residues, with the residues of <i>R</i> as positive, is also given, with 14 / 403 as its random level, and it is computed as the other average precisions of this study. [claim:C175] [evidence:E035,E036]
The expectation <i>k</i> × 14 / 403 treats the 403 residues as exchangeable, but the model is trained to rank high the 61 residues of AURKA that the label of this study marks positive, and the 14 residues of <i>R</i> are among those 61, so the number of the <i>k</i> highest scores that are positive residues of the label is reported as well, together with that count multiplied by 14 / 61, which is what the same comparison expects once the ranking of the labelled residues is taken as given. [claim:C434] [evidence:E067,E035]

The mutant forms of AURKA are the distinct sets of substitutions that the headers of the 200 usable structures list for their polymer chains, translated into the numbering of UniProt and kept only when the amino acid replaced is the one of UniProt at that position. [claim:C177] [evidence:E039]
Of the 200 structures, 119 carry no substitution, 65 carry substitutions that make 18 distinct mutant forms with 21 distinct substitutions, and 16 have a field that gives no substitution; 2 substitutions written in a header cannot be placed on the UniProt sequence and are not used. [claim:C220] [evidence:E039]
The sequence of a form is the sequence of UniProt with its substitutions, the wild-type letter of each substitution being checked, and it is read in full (403 residues) although the structures cover only part of it. [claim:C178] [evidence:E039,E005]
Its features are made by the same code and the same settings as for the 58 proteins (ESM-2 embedding, the apo run for groups S and G, the probe runs for group Q, empty alignment, seed 2026), and the wild type is run again through the whole chain as a control. [claim:C221] [evidence:E039,E005]
For each seed, and for each <i>k</i>, <i>M</i> is the set of the Jaccard indices (Equation 9) between <i>T</i><sub><i>k</i></sub> of each mutant form and <i>T</i><sub><i>k</i></sub> of the wild type of the same seed, and <i>D</i> is the set of the Jaccard indices between <i>T</i><sub><i>k</i></sub> of the wild type of each of the two other seeds and <i>T</i><sub><i>k</i></sub> of the wild type of this seed. [claim:C179] [evidence:E039,E035]
The evaluation passes this part at <i>k</i> when the median of <i>M</i> is at least the median of <i>D</i>, so that a substitution moves the highest scores no more than the training seed does, and no threshold is set. [claim:C222] [evidence:E039,E035]
Seed 2026 is the declared reference and the other two seeds are shown in the same way. [claim:C223] [evidence:E039,E035]
The 16 mutant forms that do not replace Asp274 of the DFG motif were scored, together with the wild type run again. [claim:C254] [evidence:E042]
The features of the form with seven substitutions failed in the first run because the path of a file written by Boltz-2 was longer than the 260 characters that Windows allows, failed again for the apo structure in a second run with shorter paths, and were made again with still shorter paths, the same code, the same settings and the same seed. [claim:C255] [evidence:E042]
Two controls are read before the scores of AURKA are read: the out-of-fold scores of the run that scores the forms must equal, file for file, those of the earlier run of the same seed, and the wild type run again through the whole chain is compared with the stored scores of AURKA, which measures the noise of the chain itself. [claim:C193] [evidence:E039]

A separate check asks whether Boltz-2, run as a co-folding model, places a ligand into the second pocket of AURKA; it is a test of geometric plausibility and not independent evidence, because Boltz-2 is also the source of groups S, G and Q of DeepCoF-MCNN. [claim:C194] [evidence:E040]
Seven ligands were chosen before the run. [claim:C195] [evidence:E040]
Five occupy the second pocket in crystal structures of four compound campaigns (codes 5DN, T4O, JRW, A6H and A5W, with 21, 33, 23, 16 and 20 heavy atoms), and two are negatives: tozasertib (code VX6, 33 heavy atoms), a ligand of the ATP pocket of AURKA, and ibuprofen (code IBP, 15 heavy atoms), a decoy of the size of A6H that is not known to bind AURKA, which was not checked. [claim:C224] [evidence:E040]
The SMILES are those of the Chemical Component Dictionary of the RCSB, except that ibuprofen is written without stereochemistry because the field of the dictionary is empty for its code. [claim:C196] [evidence:E040]
Each ligand was given to Boltz-2 with the full UniProt sequence of AURKA (403 residues), an empty alignment, seed 2026 and three samples, in two conditions: the ligand alone, and the ligand together with ADP as a second ligand, which Boltz-2 places without any constraint. [claim:C197] [evidence:E040,E005]
The 14 inputs went into one call, and no pocket and no contact constraint was given. [claim:C225] [evidence:E040,E005]
For each sample the contact residues of the ligand are the residues of the protein with a heavy atom within 4.0 Å of a heavy atom of the ligand, and the share taken from them is the share that lies in the 14 residues of the second pocket. [claim:C198] [evidence:E040]
A ligand is placed in the second pocket when the first share is at least 0.5 in at least two of the three samples of the first condition; samples are never chosen by their confidence, and the interface confidence scores of Boltz-2 are only reported. [claim:C199] [evidence:E040]
The rule was fixed before the run, five positives and two negatives are described and not compared, no test is run, and if a negative ligand also enters the second pocket the check does not separate the two kinds of ligand and is reported so. [claim:C200] [evidence:E040]
The residues are not merged into sites: the target pocket has a gap of 15 residues in the chain, between residues 183 and 199, so merging by distance along the chain would split it, and merging by distance in space needs a reference structure and a threshold, so this evaluation does not report which site the model ranks first. [claim:C180] [evidence:E035,E036]

The 36 structures of the target pocket are used by no model, and they are not independent of the label, which is made from structures of the same kind: they show that ligands are found at the 14 residues, and they do not test the label. [claim:C181] [evidence:E035,E036]
The rule was written before the scores were read; AURKA is one protein, so there is no interval and no test. [claim:C182] [evidence:E035]

### 2.9 Pocket-level ranking of distal ligand-binding sites

The main question is answered by ranking three-dimensional pockets instead of residues: for each kinase, whether at least one of the three highest-ranked candidate pockets, with the ATP pocket set aside, matches a pocket in which a drug-like ligand of the Kincore class Allosteric was observed. [claim:C451] [evidence:E071]
This analysis was added after the residue-level results of this study had been obtained; its rules for reference pockets and for matching were written in dated files before the reference pockets were built, its rules for predicted pockets before any score file was read for it, and the definitions of the ATP pocket and of the distance strata were corrected once after a check on the labels of AURKA, before any model score was used. [claim:C452] [evidence:E070,E071]

The pocket analysis uses the five-state label (Table 1), and unknown residues are left out of every overlap between pockets. [claim:C512] [evidence:E070]
The ligand copies of a protein were grouped into pockets by single linkage on the Jaccard index of their contact residues in UniProt numbering, with a threshold of 0.5, and a pocket is a reference pocket when it holds at least one drug-like copy of the class Allosteric. [claim:C459] [evidence:E070]
The ATP pocket is the pocket with the most nucleotide copies, or without a nucleotide the pocket with the most copies of the ligand types of the ATP site, and its core is the set of residues that at least 25% of its nucleotide copies contact (of its copies of those ligand types when it holds no nucleotide). [claim:C460] [evidence:E070]
Each reference pocket was placed in one of four strata by the share f of its residues that lie in the ATP core and by the smallest distance d between heavy atoms of the pocket and of the core on one experimental structure: T0 when f is at least 0.5; otherwise T1 when f is above 0 or d is below 5 Å; and, with f equal to 0, T2 for d from 5 Å to below 10 Å and T3 for d of 10 Å or more. [claim:C461] [evidence:E070]
This gave 256 pockets, of which 119 are reference pockets (3 in T0, 58 in T1, 23 in T2, 33 in T3 and 2 whose distance could not be measured), and the pocket measures are computed over the 43 kinases that have an ATP pocket and a reference pocket in T1 to T3, with 114 reference pockets. [claim:C462] [evidence:E070]
Of the 44 proteins, 21 have two or more reference pockets; beside the hit rates, the number of distinct reference pockets matched among the k highest-ranked candidates (coverage) and the original rank of the removed ATP candidate are reported. [claim:C502] [evidence:E070,E074]
The resolution filter acts on the residue states and not on the ligand copies from which the reference pockets are built; applied to those copies it would remove none of the reference pockets, would take ligand copies away from two of them, and would remove one residue from one of them. [claim:C458] [evidence:E070]

For a method that scores residues, the 60 highest-scoring residues of a protein were linked when any of their heavy atoms lay within 8 Å of each other on the apo structure predicted by Boltz-2, and each connected group of at least 4 residues is a candidate pocket. [claim:C463] [evidence:E071]
A candidate keeps its 10 highest-scoring residues, its score is the mean of its 5 highest residue scores, and the candidates of a protein are ranked by this score. [claim:C464] [evidence:E071]
P2Rank, the only published predictor in this analysis, keeps its own pockets and their ranks, each cut to the 10 residues with its highest residue scores. [claim:C465] [evidence:E071,E043]
The probe-only baseline uses no neural network: the score of a residue is the largest of its contact frequencies with the three probe fragments of group Q, taken separately for the fragments alone (c0) and with ADP (c1); all three fragments were available for every protein in both conditions. [claim:C466] [evidence:E071]
A candidate matches a reference pocket when the Jaccard index of their residues, after the unknown residues are removed from both, is at least 0.25; the candidate that best matches the ATP core at this threshold, if one does, is removed before the ranks are counted, and each candidate and each reference pocket is matched at most once. [claim:C467] [evidence:E071]
The Top-k hit rate is the share of the 43 kinases in which at least one reference pocket of T1 to T3 is matched among the k highest-ranked candidates; Top-3 is the main value, Top-1, Top-5 and Top-10 are given beside it, and each stratum is also scored over the kinases that have a reference pocket in it. [claim:C468] [evidence:E071]
For a method with one run a 95% interval comes from 1,000 resamples of the sequence clusters (seed 2026), and for the two models of this study the mean and standard deviation over the three training seeds are given; no test is run and neither model is said to rank pockets better than the other. [claim:C469] [evidence:E071]
The rules also declared checks that each change one setting: 40 and 100 starting residues for the methods that score residues, Jaccard thresholds of 0.1 and 0.5 for every method, applied both to the removal of the ATP candidate and to the match, and the mean instead of the largest contact frequency in the probe-only baseline. [claim:C470] [evidence:E071,E074]
Part of these checks had first been run for one seed or one method only; they were completed afterwards for every method and seed that they cover and for the three sets of stored scores, with this scope written down before the run, and they are given in Supplementary Tables S10 to S14. [claim:C501] [evidence:E074]

Because the clusters of the split were built on full sequences, they were checked on the kinase catalytic domains (UniProt annotation) by local alignment (Smith–Waterman, BLOSUM62, linear gap penalty of 6), counting pairs with at least 150 aligned columns. [claim:C471] [evidence:E072]
A threshold of 30% identity had been written down first, but on catalytic domains it joins the 44 proteins into 2 clusters, from which five folds cannot be formed, so 50% is reported. [claim:C472] [evidence:E072]
At 50% identity five pairs among the 58 proteins lie in different folds, two of them among the 44 proteins: ABL1 with SRC (identity 0.510) and KIT with FGFR2 (0.528). [claim:C473] [evidence:E072]
As a robustness check added after the pocket results of this split had been seen, DeepCoF-MCNN and ESM2+Probe+MCNN were trained again, with three seeds each, on folds built by the same packing rule from domain clusters at 50% identity (47 clusters of the 58 proteins, 259 positive residues in each fold and no such pair across folds), with the labels, settings and seeds unchanged. [claim:C474] [evidence:E072]
As a control the same code and GPU trained the six runs again on the sequence clusters: five reproduced the stored scores in every residue, and ESM2+Probe+MCNN of seed 2026 did not (largest difference 0.255), which leaves the hit rates, strata and numbers of matched pockets of Tables 4 and 5 unchanged, changes the rank of the ATP pocket in one kinase and raises the Top-3 hit rate of that run from 0.163 to 0.186 both with 40 starting residues and with a Jaccard threshold of 0.1. [claim:C475] [evidence:E072,E074]
The two splits differ in much more than these pairs: for the same test protein their training sets have on average a Jaccard index of 0.48, so a difference between the splits cannot be assigned to the pairs. [claim:C476] [evidence:E072]

After all the results above had been seen, other ways of building and of matching candidates were run as an exploratory check, with their rules written in a dated file before the run. [claim:C477] [evidence:E073]
Candidates were built by the linkage above, by the same linkage at 5 Å, or by peeling: the highest-scoring unused starting residue takes the unused starting residues within 8 Å of it, a group of at least 4 residues becomes a candidate that keeps its 10 highest-scoring residues, only these are marked as used, and the step is repeated, a residue whose group is too small no longer starting a group but remaining available to others. [claim:C478] [evidence:E073]
A candidate was matched by the Jaccard rule above or when the centres of the heavy atoms of the two residue sets lay within 8 Å or within 4 Å, and the removal of the ATP candidate was left unchanged. [claim:C479] [evidence:E073]
Each of the nine combinations has a baseline of uniform random residue scores passed through the same steps (mean of 20 draws, seed 2026), and all nine are given in Supplementary Tables S1 to S9. [claim:C480] [evidence:E073]

A candidate that holds only unknown residues cannot match a reference pocket, and such candidates are removed from the list in the same step as the ATP candidate, before the ranks are counted; the first version of the code did not do this, which was found afterwards, and all pocket results were computed again with the corrected code, which changed the numbers of candidates, the Top-5 hit rate of P2Rank and, in a few of the exploratory ways of the paragraph above, the Top-k hit rate of a model by one kinase in a run, and by two kinases in one run, and no Top-k hit rate of the two models under the rules of Table 4. [claim:C563] [evidence:E071]

Two further checks of the construction of candidates were run after the results above had been seen, each changing one setting, with its rules written in a dated file before the run: single linkage at 6 Å instead of 8 Å, and density peaks [34], in which each starting residue is joined to the nearest starting residue of higher score if that lies within 8 Å and otherwise opens a candidate, so that two groups that have their own maxima of the score are no longer merged by a chain of residues. [claim:C564] [evidence:E078]
The rules of Table 4, single linkage at 8 Å, stay the main rules, and both checks are given in Supplementary Tables S23 and S24. [claim:C565] [evidence:E078]
A third check kept the unknown residues of the classes A and C, that is the residues of a non-drug-like ligand and of a drug-like molecule without a Kincore label, in the candidates and in the match beside the positive residues, and left out only the unknown residues of the class that no usable structure resolves, on both sides; Table 4 leaves the unknown residues of all classes out of both sets, and the check was run with the reference pockets as they are and with them reduced to the verified residues, with this scope written before the run (Supplementary Table S25). [claim:C566] [evidence:E078]

### 2.10 Implementation and computing environment

The embedding and the training were run on one server with an NVIDIA GeForce RTX 4060 Ti GPU of 16 GB in an environment with torch 2.5.1 (CUDA 12.1) [35], transformers 4.48.1 [36], numpy 2.3.4 and scikit-learn 1.7.2 [30], with the model weights read offline, and Boltz-2 was run on the same server in the environment described above. [claim:C103] [evidence:E016,E037,E041]
AURKA is scored by a script that uses the same average-precision function as the other scores. [claim:C183] [evidence:E019,E035]
The ESM-2 embedding of 117 proteins, which include the 58, took 11 s, and the training of the five folds of one seed (2026) took 5.6 s for ESM2+MLP, 10.7 s for ESM2+MCNN, 22.1 s for ESM2+Pairformer+MCNN, 13.5 s for ESM2+Geometry+MCNN, 162.7 s for ESM2+Probe+MCNN and 24.3 s for DeepCoF-MCNN. [claim:C205] [evidence:E041]

## 3 Results

### 3.1 Ranking of distal ligand-binding pockets

Table 4 gives the Top-k hit rates on the 43 kinases under the rules of the Methods, and Table 5 gives them by stratum. [claim:C481] [evidence:E071,E072]

**Table 4. Top-k pocket hit rate on 43 kinases with 114 reference pockets (one run with its 95% cluster-bootstrap interval, or mean ± standard deviation over three training seeds)**

| Method | Split | Runs | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 |
|---|---|---:|---:|---|---|---|---|
| P2Rank | not used | 1 | 10.0 | 0.070 [0.000–0.143] | 0.209 [0.081–0.314] | 0.256 [0.128–0.368] | 0.372 [0.216–0.512] |
| Probe-only, fragments alone (c0) | not used | 1 | 0.7 | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] | 0.116 [0.000–0.215] |
| Probe-only, with ADP (c1) | not used | 1 | 1.5 | 0.140 [0.026–0.246] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] | 0.163 [0.029–0.269] |
| ESM2+Probe+MCNN | sequence clusters | 3 | 1.2 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.101 ± 0.036 |
| DeepCoF-MCNN | sequence clusters | 3 | 1.2 | 0.070 ± 0.000 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 |
| ESM2+Probe+MCNN | domain clusters | 3 | 1.1 | 0.039 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 |
| DeepCoF-MCNN | domain clusters | 3 | 1.2 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.039 ± 0.013 |

In Table 4 P2Rank offered 10.0 candidates per kinase, and its hit rate rose from 0.070 at Top-1 to 0.209 at Top-3, 0.256 at Top-5 and 0.372 at Top-10; the overlap of its training data with these proteins was not analysed. [claim:C482] [evidence:E071]
The methods that score residues offered only 0.7 to 1.5 candidates per kinase, so their Top-3, Top-5 and Top-10 hit rates are equal or nearly so and do not show how they would rank a longer list. [claim:C483] [evidence:E071,E072]
On the sequence-cluster split the Top-3 hit rate was 0.101 ± 0.036 for ESM2+Probe+MCNN and 0.085 ± 0.013 for DeepCoF-MCNN, below the values of the probe-only baseline with ADP (0.163) and with the fragments alone (0.116). [claim:C484] [evidence:E071]
On the domain-cluster split the two values were 0.062 ± 0.036 and 0.039 ± 0.013. [claim:C485] [evidence:E072]

**Table 5. Top-3 and Top-10 pocket hit rates by distance stratum: T1 (58 reference pockets, 31 kinases), T2 (23, 17) and T3 (33, 14) (one run, or mean ± standard deviation over three training seeds)**

| Method | Split | T1 Top-3 | T1 Top-10 | T2 Top-3 | T2 Top-10 | T3 Top-3 | T3 Top-10 |
|---|---|---|---|---|---|---|---|
| P2Rank | not used | 0.129 | 0.258 | 0.118 | 0.235 | 0.214 | 0.286 |
| Probe-only, fragments alone (c0) | not used | 0.032 | 0.032 | 0.118 | 0.118 | 0.143 | 0.143 |
| Probe-only, with ADP (c1) | not used | 0.097 | 0.097 | 0.176 | 0.176 | 0.071 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 0.075 ± 0.019 | 0.075 ± 0.019 | 0.118 ± 0.059 | 0.118 ± 0.059 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | sequence clusters | 0.075 ± 0.019 | 0.075 ± 0.019 | 0.078 ± 0.034 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| ESM2+Probe+MCNN | domain clusters | 0.043 ± 0.037 | 0.043 ± 0.037 | 0.078 ± 0.034 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | domain clusters | 0.032 ± 0.000 | 0.032 ± 0.000 | 0.000 ± 0.000 | 0.000 ± 0.000 | 0.071 ± 0.000 | 0.071 ± 0.000 |

In the stratum T3, with 14 kinases, neither model matched a reference pocket at any k on the sequence-cluster split, whereas on the domain-cluster split DeepCoF-MCNN matched one in 1 of the 14 kinases at Top-3 with each of the three seeds and ESM2+Probe+MCNN matched none; P2Rank had a Top-3 hit rate of 0.214 in this stratum. [claim:C487] [evidence:E071,E072]
On the sequence-cluster split the centre of the highest-ranked candidate of the two models lay on average 9.8 to 11.2 Å from the centre of the ATP core (range over the two models and three seeds), against 21.5 Å for the reference pockets. [claim:C488] [evidence:E071]
With the stored scores of the sequence-cluster split, the four kinases of the two pairs across folds were not matched at Top-3 by P2Rank or by seed 2026 of either model, while the probe-only baseline with ADP matched one of them; without these four, the Top-3 hit rate rose from 0.209 to 0.231 for P2Rank and from 0.093 to 0.103 for that seed of each model. [claim:C489] [evidence:E072]

Table 6 gives the Top-3 hit rate under the declared checks of the Methods, and Supplementary Tables S10 to S14 give every cutoff and stratum. [claim:C503] [evidence:E074]

**Table 6. Top-3 pocket hit rate under the declared checks, 43 kinases, each column changing one setting (one run, or mean ± standard deviation over three training seeds; –, not applicable)**

| Method | Split | Rules of Table 4 | 40 starting residues | 100 starting residues | Jaccard 0.1 | Jaccard 0.5 | Probe mean |
|---|---|---|---|---|---|---|---|
| P2Rank | not used | 0.209 | – | – | 0.326 | 0.070 | – |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 | 0.140 | 0.023 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.163 | 0.163 | 0.163 | 0.233 | 0.093 | 0.209 |
| ESM2+Probe+MCNN | sequence clusters | 0.101 ± 0.036 | 0.147 ± 0.027 | 0.078 ± 0.013 | 0.225 ± 0.059 | 0.023 ± 0.000 | – |
| DeepCoF-MCNN | sequence clusters | 0.085 ± 0.013 | 0.093 ± 0.023 | 0.070 ± 0.000 | 0.240 ± 0.027 | 0.000 ± 0.000 | – |
| ESM2+Probe+MCNN | sequence clusters, retrained | 0.101 ± 0.036 | 0.155 ± 0.036 | 0.078 ± 0.013 | 0.233 ± 0.047 | 0.023 ± 0.000 | – |
| DeepCoF-MCNN | sequence clusters, retrained | 0.085 ± 0.013 | 0.093 ± 0.023 | 0.070 ± 0.000 | 0.240 ± 0.027 | 0.000 ± 0.000 | – |
| ESM2+Probe+MCNN | domain clusters | 0.062 ± 0.036 | 0.085 ± 0.036 | 0.047 ± 0.040 | 0.240 ± 0.013 | 0.023 ± 0.000 | – |
| DeepCoF-MCNN | domain clusters | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.016 ± 0.013 | 0.186 ± 0.000 | 0.000 ± 0.000 | – |

With 40 and with 100 starting residues both models stayed below the probe-only baseline with ADP (0.163) on the sequence-cluster split. [claim:C504] [evidence:E074]
With the mean contact frequency, the Top-3 hit rate of the probe-only baseline with ADP rose from 0.163 to 0.209, the value of P2Rank, and that of the baseline with the fragments alone stayed at 0.116. [claim:C505] [evidence:E074]
The Jaccard threshold changed both the values and the order of the methods: on the sequence-cluster split the Top-3 hit rate at 0.1 was 0.326 for P2Rank, 0.240 ± 0.027 for DeepCoF-MCNN, 0.233 for the probe-only baseline with ADP, 0.225 ± 0.059 for ESM2+Probe+MCNN and 0.140 for the baseline with the fragments alone, and at 0.5 it was 0.093 for the baseline with ADP, 0.070 for P2Rank, 0.023 for the baseline with the fragments alone and for ESM2+Probe+MCNN, and 0.000 for DeepCoF-MCNN. [claim:C506] [evidence:E074]
On the domain-cluster split the Top-3 hit rate of DeepCoF-MCNN was below that of the control with 40 and with 100 starting residues and at a threshold of 0.1, and both were 0.000 at 0.5; that of ESM2+Probe+MCNN was below the control with 40 and with 100 starting residues, was 0.240 against 0.233 at 0.1 and equalled it at 0.5. [claim:C507] [evidence:E074]
In the stratum T3 on the sequence-cluster split, the only match by a model in these checks was by DeepCoF-MCNN of seed 2026 at a threshold of 0.1. [claim:C508] [evidence:E074]

Under the rules of Table 4, the three highest-ranked candidates matched 10 of the 114 reference pockets for P2Rank, 5 and 7 for the probe-only baseline with the fragments alone and with ADP, and on the sequence-cluster split 3 to 6 for ESM2+Probe+MCNN and 3 to 4 for DeepCoF-MCNN over the three seeds (Supplementary Table S15 gives every k). [claim:C509] [evidence:E071,E074]
A candidate matching the ATP core was found and removed in 31 of the 43 kinases for P2Rank (at original rank 1 in 22), in 37 for the probe-only baseline with the fragments alone (37) and in 8 for that with ADP (7), and in no more than 2 for any run of either model. [claim:C510] [evidence:E071,E074]

Table 7 gives one of the other ways of the Methods, peeling with the same Jaccard match, which was chosen for the main text after its results had been seen because it is the way that gives every method a list long enough for Top-3, Top-5 and Top-10 to differ. [claim:C490] [evidence:E073]

**Table 7. Exploratory check added after the other results: candidates built by peeling and matched by the same Jaccard rule, 43 kinases (one run; mean ± standard deviation over three training seeds; mean of 20 draws for random scores)**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.109 ± 0.013 | 0.248 ± 0.013 | 0.333 ± 0.059 | 0.349 ± 0.084 | 0.000 ± 0.000 | 0.071 ± 0.000 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.124 ± 0.027 | 0.217 ± 0.048 | 0.279 ± 0.047 | 0.326 ± 0.047 | 0.024 ± 0.041 | 0.048 ± 0.041 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.147 ± 0.013 | 0.271 ± 0.036 | 0.295 ± 0.027 | 0.349 ± 0.023 | 0.095 ± 0.041 | 0.095 ± 0.041 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.070 ± 0.000 | 0.209 ± 0.040 | 0.271 ± 0.013 | 0.333 ± 0.013 | 0.071 ± 0.071 | 0.167 ± 0.082 |
| Random residue scores | not used | 6.5 | 0.014 | 0.041 | 0.066 | 0.090 | 0.046 | 0.125 |

With peeling the methods that score residues offered 4.7 to 7.5 candidates per kinase (Table 7), whereas linkage at 5 Å raised the number for the two models only to between 1.9 and 2.1. [claim:C491] [evidence:E073]
On the sequence-cluster split the probe-only baseline with ADP had the highest Top-3 hit rate of Table 7, 0.349, against 0.248 ± 0.013 for ESM2+Probe+MCNN, 0.217 ± 0.048 for DeepCoF-MCNN, 0.209 for P2Rank and 0.041 for random residue scores. [claim:C492] [evidence:E073]
The control trained again on the same split gave a Top-3 of 0.256 and a Top-10 of 0.326 for ESM2+Probe+MCNN, and for DeepCoF-MCNN the values of the stored scores. [claim:C493] [evidence:E073]
On the domain-cluster split the Top-3 hit rates of the two models were 0.271 ± 0.036 and 0.209 ± 0.040. [claim:C494] [evidence:E073]
The random scores pass through the same construction of candidates as the methods that score residues, so they are not a matched baseline for P2Rank, which keeps its own pockets. [claim:C495] [evidence:E073]

Across the nine combinations (Supplementary Tables S1 to S9) on the sequence-cluster split, the probe-only baseline with ADP had a higher Top-3 hit rate than DeepCoF-MCNN in eight and than ESM2+Probe+MCNN in eight, and the same hit rate as each of them in the ninth. [claim:C496] [evidence:E073]
From the control to the domain-cluster split, the Top-3 hit rate of DeepCoF-MCNN fell in five combinations, rose in three and was unchanged in one, and that of ESM2+Probe+MCNN fell in four, rose in three and was unchanged in two, so the lower values of the domain-cluster split in Table 4 do not hold for every way of measuring. [claim:C497] [evidence:E073]
In T3 on the sequence-cluster split the Top-3 hit rate of DeepCoF-MCNN was above that of random scores in one of the nine combinations and that of ESM2+Probe+MCNN in none. [claim:C498] [evidence:E073]
A distance of 8 Å between centres is a lenient match, since with peeling random scores already reached a Top-10 hit rate of 0.390. [claim:C499] [evidence:E073]
The nine combinations use the same data and are not independent, no test is run, and none of them replaces the rules behind Table 4. [claim:C500] [evidence:E073]

Single linkage at 6 Å instead of 8 Å gave the two models 1.6 to 1.9 candidates per kinase on the sequence-cluster split, a Top-3 hit rate of 0.124 ± 0.013 for ESM2+Probe+MCNN and 0.085 ± 0.013 for DeepCoF-MCNN (at 8 Å 0.101 ± 0.036 and 0.085 ± 0.013) and no match in the stratum T3; on the domain-cluster split the two values were 0.062 ± 0.027 and 0.070 ± 0.023 (at 8 Å 0.062 ± 0.036 and 0.039 ± 0.013; Supplementary Table S23). [claim:C567] [evidence:E078]
When candidates were built by density peaks the two models offered 4.5 to 5.0 candidates per kinase, still fewer than the 10.0 of P2Rank, and their Top-3 hit rates on the sequence-cluster split were 0.248 ± 0.071 for ESM2+Probe+MCNN and 0.233 ± 0.040 for DeepCoF-MCNN, against 0.209 for P2Rank and 0.233 and 0.256 for the two probe-only baselines (Supplementary Table S24). [claim:C568] [evidence:E078]
The three seeds of ESM2+Probe+MCNN gave 0.186, 0.233 and 0.326, the intervals of single seeds overlap that of P2Rank, and in the stratum T3 the Top-3 hit rate was 0.000 for DeepCoF-MCNN in all three seeds and 0.071 ± 0.071 for ESM2+Probe+MCNN, with one and two of the 14 kinases matched in two seeds. [claim:C569] [evidence:E078]
On the domain-cluster split density peaks gave 4.8 candidates per kinase to both models and Top-3 hit rates of 0.217 ± 0.027 for ESM2+Probe+MCNN and 0.163 ± 0.047 for DeepCoF-MCNN, against 0.062 ± 0.036 and 0.039 ± 0.013 with single linkage on the same split and against 0.248 ± 0.071 and 0.233 ± 0.040 with density peaks on the sequence-cluster split (Supplementary Table S24). [claim:C577] [evidence:E081,E072]
In the stratum T3 the Top-3 hit rate on the domain-cluster split was 0.071 ± 0.000 for ESM2+Probe+MCNN and 0.119 ± 0.041 for DeepCoF-MCNN, the reverse order of the sequence-cluster split (0.071 ± 0.071 and 0.000 ± 0.000), and no order of the two models is concluded. [claim:C578] [evidence:E081,E078]
Density peaks were run after the results of Table 4 had been seen, so these values, on both splits, are a check of the construction of candidates and not a result of the main analysis, and no test is run. [claim:C570] [evidence:E078]

Keeping the unknown residues of the classes A and C in the candidates and in the match, with the reference pockets unchanged, left the Top-3 hit rate of P2Rank and of the two probe-only baselines unchanged and, on the sequence-cluster split, that of ESM2+Probe+MCNN; it lowered that of DeepCoF-MCNN from 0.085 to 0.078, and on the domain-cluster split it lowered that of ESM2+Probe+MCNN from 0.062 to 0.054 and left that of DeepCoF-MCNN at 0.039 (Supplementary Table S25). [claim:C571] [evidence:E078]
Reducing the reference pockets to their verified residues, which treats an unknown residue of a candidate as a wrong one, gave the same Top-1, Top-3, Top-5 and Top-10 hit rates in every row; among the residues of the 119 reference pockets only 7 of 1,049 were unknown, and seed 2026 of each model had 3 or 4 candidates with such a residue among its 52 to 54. [claim:C572] [evidence:E078]

The condition with ADP did largely what it was meant to do: in the probe runs of the 44 proteins the ADP occupied the ATP core in 124 of the 132 runs (123 of 129 for the 43 kinases of the pocket analysis), in 126 at a share of 0.3 and in 108 at 0.7, with a median share of 0.93 and a median coverage of the core of 0.74, and in 41 of the 44 proteins it did so with at least two of the three fragments. [claim:C556] [evidence:E077]
The eight runs below a share of 0.5 lie in four proteins, with the UniProt accessions O60674, Q8NB16, Q9UK32 and Q9HCP0. [claim:C557] [evidence:E077]
The ADP did not keep the fragments away from its neighbourhood: a fragment came within 4.0 Å of the ADP in 150 of the 396 samples and in at least one sample of 74 of the 132 runs, and the contact of the fragment with the ATP core was lower with ADP than without it in 89 of the 132 pairs, by a median of 0.11 (Supplementary Table S22). [claim:C558] [evidence:E077]
The ATP pocket is therefore occupied in most runs of the condition with ADP but not blocked, and the probe-only baseline with ADP is read as a baseline with that pocket largely occupied. [claim:C559] [evidence:E077]

### 3.2 Residue-level measures with the five-state label

Table 8 scores the stored predictions of the six models of Table 3 again with the five-state label, on 18,683 residues of 44 proteins with 984 positives (5.27%), and Table 9 does the same for the two published models beside DeepCoF-MCNN and ESM2+Probe+MCNN. [claim:C513] [evidence:E075]
Nothing was trained again, and the same run of the code with the binary label returns the values of Supplementary Table S16 and Table 10. [claim:C514] [evidence:E075]

**Table 8. The six models of Supplementary Table S16 scored with the five-state label on 18,683 residues of 44 proteins (mean ± standard deviation over three training seeds)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| ESM2+MLP | 3 seeds | 0.0932 ± 0.0038 | 0.1145 ± 0.0036 | 0.0795 ± 0.0027 | 0.0527 ± 0.0034 | 0.6440 ± 0.0324 |
| ESM2+MCNN | 3 seeds | 0.0928 ± 0.0019 | 0.1156 ± 0.0022 | 0.0790 ± 0.0022 | 0.0522 ± 0.0006 | 0.6543 ± 0.0059 |
| ESM2+Pairformer+MCNN | 3 seeds | 0.1076 ± 0.0058 | 0.1276 ± 0.0047 | 0.1093 ± 0.0070 | 0.0640 ± 0.0061 | 0.7113 ± 0.0113 |
| ESM2+Geometry+MCNN | 3 seeds | 0.0985 ± 0.0038 | 0.1191 ± 0.0042 | 0.0847 ± 0.0142 | 0.0531 ± 0.0003 | 0.6780 ± 0.0348 |
| ESM2+Probe+MCNN | 3 seeds | 0.1479 ± 0.0110 | 0.1661 ± 0.0074 | 0.1165 ± 0.0118 | 0.0872 ± 0.0046 | 0.7110 ± 0.0198 |
| DeepCoF-MCNN | 3 seeds | 0.1265 ± 0.0061 | 0.1477 ± 0.0062 | 0.1077 ± 0.0044 | 0.0783 ± 0.0055 | 0.7026 ± 0.0107 |

**Table 9. DeepCoF-MCNN, ESM2+Probe+MCNN and two published models scored with the five-state label on the same residues (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 3 seeds | 0.1265 ± 0.0061 | 0.1477 ± 0.0062 | 0.1077 ± 0.0044 | 0.0783 ± 0.0055 | 0.7026 ± 0.0107 |
| ESM2+Probe+MCNN | 3 seeds | 0.1479 ± 0.0110 | 0.1661 ± 0.0074 | 0.1165 ± 0.0118 | 0.0872 ± 0.0046 | 0.7110 ± 0.0198 |
| LBS-pLM (published) | 1 | 0.0708 | 0.1002 | 0.0782 | 0.0501 | 0.6403 |
| P2Rank (published) | 1 | 0.0781 | 0.1144 | 0.0691 | 0.0460 | 0.5867 |

Tables 8 and 9 cannot be compared value by value with Supplementary Table S16 and Table 10, because the proteins, the scored residues, the positives and so the random level differ: the random level is 0.0559 in the macro AUPR over clusters, 0.0766 in the macro AUPR over proteins, 0.0532 in the micro AUPR, 0.0339 in the micro AUPR without fold 0 and 0.4998 in the AUROC, against 0.0434, 0.0604, 0.0372, 0.0246 and 0.5006 with the binary label. [claim:C515] [evidence:E075]
The AUROC was lower with the five-state label than with the binary label for each of the six models and the two published models; for DeepCoF-MCNN it was 0.7026 against 0.7631 as the mean over three seeds, and 0.7010 against 0.7650 for the seed of 2026 alone. [claim:C516] [evidence:E075]
In the macro AUPR over clusters the order of the six models was that of Supplementary Table S16 except that ESM2+MLP and ESM2+MCNN changed places (0.0932 and 0.0928), and DeepCoF-MCNN (0.1265) stayed above LBS-pLM (0.0708) and P2Rank (0.0781). [claim:C517] [evidence:E075]
With the five-state label on the domain-cluster split, the macro AUPR over clusters was 0.1138 for DeepCoF-MCNN and 0.1297 for ESM2+Probe+MCNN against 0.1265 and 0.1479 on the sequence-cluster split, and the AUROC was 0.7264 and 0.7050 against 0.7026 and 0.7110, so the two measures did not move together for DeepCoF-MCNN (means over three seeds). [claim:C518] [evidence:E072,E075]

![Figure 1](figures/figure_five_state_44.png)

**Figure 1. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of DeepCoF-MCNN and ESM2+Probe+MCNN (mean of the curves of three training seeds) and of two published models (one run each), scored with the five-state label on the 44 proteins, 18,683 residues and 984 positive residues of Table 9 (grey dashed line, random level)**

Figure 1 shows the curves of the four models: the ROC curve of DeepCoF-MCNN was above the curves of both published models at 17 of the 18 inner false-positive rates of the grid, and its precision–recall curve at 17 of the 18 recall levels, whereas the curves of ESM2+Probe+MCNN were above both published models at all 18 false-positive rates and at all 18 recall levels. [claim:C576] [evidence:E080]

### 3.3 Comparison with published models

Table 10 gives the five measures of Supplementary Table S16 for DeepCoF-MCNN, the main model, for ESM2+Probe+MCNN, the model of Supplementary Table S16 with the highest score in these measures, and for the two published models, LBS-pLM and P2Rank, on the 58 proteins. [claim:C275] [evidence:E029,E044]

**Table 10. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 3 seeds | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |
| ESM2+Probe+MCNN | 3 seeds | 0.1323 ± 0.0075 | 0.1444 ± 0.0045 | 0.0991 ± 0.0095 | 0.0704 ± 0.0026 | 0.7791 ± 0.0100 |
| LBS-pLM (published) | 1 | 0.0785 | 0.0979 | 0.0728 | 0.0488 | 0.7270 |
| P2Rank (published) | 1 | 0.0759 | 0.1007 | 0.0506 | 0.0360 | 0.5920 |

In Table 10 the rows of DeepCoF-MCNN and of ESM2+Probe+MCNN are the rows of Supplementary Table S16, each published model has one run, and the five measures are those of Supplementary Table S16. [claim:C336] [evidence:E029,E044]

![Figure 2](figures/figure4_published_58.png)

**Figure 2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of DeepCoF-MCNN (mean of the curves of three training seeds) and of two published models (one run each) on the 58 proteins (grey dashed line, random level)**

Figure 2 shows the curves of the three models on the 58 proteins: the ROC curve of DeepCoF-MCNN was above the curves of both published models at 12 of the 18 inner false-positive rates of the grid, and its precision–recall curve at 15 of the 18 recall levels. [claim:C337] [evidence:E045]

Each published model was run once, because it was not trained here and no training seed applies to it, and the scores of LBS-pLM are not out of fold for the proteins that are in its lists (Methods). [claim:C258] [evidence:E044]
The macro AUPR over clusters was 0.0785 for LBS-pLM and 0.0759 for P2Rank, against 0.1176 ± 0.0053 for DeepCoF-MCNN and a random level of 0.0434. [claim:C259] [evidence:E029,E044]
The micro AUPR was 0.0728 for LBS-pLM and 0.0506 for P2Rank, against 0.0941 ± 0.0073 for DeepCoF-MCNN and a random level of 0.0372. [claim:C260] [evidence:E029,E044]
The AUROC was 0.7270 for LBS-pLM and 0.5920 for P2Rank, against 0.7631 ± 0.0116 for DeepCoF-MCNN and a random level of 0.5006. [claim:C261] [evidence:E029,E044]
DeepCoF-MCNN and ESM2+Probe+MCNN were above LBS-pLM and P2Rank in all five measures, and both published models were above the random level in all five. [claim:C262] [evidence:E029,E044]

Table 11 gives the same measures for the same four models, without the micro AUPR without fold 0, on the 19 proteins of the 58 that are in none of the lists of the LBS-pLM repository (Methods). [claim:C276] [evidence:E044]

**Table 11. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models evaluated by AUPR and AUROC on the 19 proteins that are in none of the lists of the LBS-pLM repository (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | AUROC |
|---|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 3 seeds | 0.1431 ± 0.0078 | 0.1513 ± 0.0069 | 0.1201 ± 0.0087 | 0.7646 ± 0.0161 |
| ESM2+Probe+MCNN | 3 seeds | 0.1561 ± 0.0047 | 0.1653 ± 0.0033 | 0.1270 ± 0.0065 | 0.7972 ± 0.0145 |
| LBS-pLM (published) | 1 | 0.0871 | 0.1024 | 0.0922 | 0.7325 |
| P2Rank (published) | 1 | 0.0879 | 0.1127 | 0.0706 | 0.6223 |

In Table 11 the measures are computed on the residues of the 19 proteins only, with the same definitions as in Supplementary Table S16, and the macro AUPR over clusters is the mean over the 16 clusters of these proteins. [claim:C338] [evidence:E044,E019,E025]
The micro AUPR without fold 0 is not given for this subset although 4 of the 19 proteins lie in fold 0 and hold 172 of the 516 positive residues, so Table 11 has four measures where Table 10 has five. [claim:C410] [evidence:E044]

![Figure 3](figures/figure5_published_19.png)

**Figure 3. ROC curve (A) and precision–recall curve (B) of the pooled scores of DeepCoF-MCNN (mean of the curves of three training seeds) and of two published models (one run each) on the 19 proteins that are in none of the lists of the LBS-pLM repository (grey dashed line, random level)**

Figure 3 shows the curves on the 19 proteins: the ROC curve of DeepCoF-MCNN was above the curves of both published models at 12 of the 18 inner false-positive rates of the grid, and its precision–recall curve at 16 of the 18 recall levels. [claim:C339] [evidence:E045]

The random level of the four measures on these 19 proteins is 0.0603, 0.0703, 0.0482 and 0.4991. [claim:C277] [evidence:E044]
The macro AUPR over clusters was 0.0871 for LBS-pLM and 0.0879 for P2Rank, against 0.1431 ± 0.0078 for DeepCoF-MCNN. [claim:C278] [evidence:E044]
The micro AUPR was 0.0922 for LBS-pLM and 0.0706 for P2Rank, against 0.1201 ± 0.0087 for DeepCoF-MCNN, and the AUROC was 0.7325 and 0.6223, against 0.7646 ± 0.0161. [claim:C279] [evidence:E044]
DeepCoF-MCNN and ESM2+Probe+MCNN were above LBS-pLM and P2Rank in all four measures on these 19 proteins, and both published models were above the random level in all four. [claim:C280] [evidence:E044]
On these 19 proteins ESM2+Probe+MCNN was again above the main model, by 0.0130 in the macro AUPR over clusters, 0.0140 in the macro AUPR over proteins, 0.0069 in the micro AUPR and 0.0326 in the AUROC. [claim:C428] [evidence:E044]
These comparisons with the published models are exploratory: no test is run, each published model has one run, the 19 proteins are few, and neither model was trained for the label of this study. [claim:C272] [evidence:E044,E005]

### 3.4 The comparison on the drug-like part of the label

The label of this study counts every ligand that Kincore marks Allosteric, so Table 12 repeats the comparison of the six models on the drug-like part of it. [claim:C441] [evidence:E069,E023]
Both halves of Table 12 use the same 44 proteins, the ones that have at least one drug-like positive residue, in 35 clusters and 25,673 residues, so the two halves differ in the label and not in the set of proteins; the full label gives these proteins 1,207 positive residues and the drug-like label 985. [claim:C442] [evidence:E069,E023]
The scores are the stored out-of-fold scores of the same runs as Supplementary Table S16, scored again against the other label, so no model was trained for this table. [claim:C443] [evidence:E069]

**Table 12. Comparison of the six models on the 44 proteins that have a drug-like positive residue, under the full label and under the drug-like label, evaluated by AUPR and AUROC (mean ± standard deviation over three training seeds)**

| Model | Label | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---|---:|---:|---:|---:|---:|
| ESM2+MLP | full | 0.1003 ± 0.0033 | 0.1235 ± 0.0035 | 0.0890 ± 0.0041 | 0.0613 ± 0.0046 | 0.7114 ± 0.0455 |
| ESM2+MLP | drug-like | 0.0849 ± 0.0031 | 0.1066 ± 0.0028 | 0.0735 ± 0.0022 | 0.0484 ± 0.0043 | 0.7013 ± 0.0500 |
| ESM2+MCNN | full | 0.0997 ± 0.0017 | 0.1249 ± 0.0021 | 0.0925 ± 0.0025 | 0.0645 ± 0.0008 | 0.7297 ± 0.0051 |
| ESM2+MCNN | drug-like | 0.0855 ± 0.0017 | 0.1083 ± 0.0018 | 0.0729 ± 0.0027 | 0.0476 ± 0.0007 | 0.7132 ± 0.0067 |
| ESM2+Pairformer+MCNN | full | 0.1151 ± 0.0048 | 0.1373 ± 0.0037 | 0.1281 ± 0.0008 | 0.0818 ± 0.0037 | 0.7760 ± 0.0008 |
| ESM2+Pairformer+MCNN | drug-like | 0.0982 ± 0.0045 | 0.1186 ± 0.0037 | 0.1031 ± 0.0074 | 0.0591 ± 0.0064 | 0.7595 ± 0.0104 |
| ESM2+Geometry+MCNN | full | 0.1091 ± 0.0035 | 0.1315 ± 0.0037 | 0.1003 ± 0.0165 | 0.0672 ± 0.0026 | 0.7608 ± 0.0254 |
| ESM2+Geometry+MCNN | drug-like | 0.0937 ± 0.0037 | 0.1137 ± 0.0039 | 0.0808 ± 0.0134 | 0.0501 ± 0.0007 | 0.7478 ± 0.0243 |
| ESM2+Probe+MCNN | full | 0.1546 ± 0.0102 | 0.1746 ± 0.0067 | 0.1275 ± 0.0089 | 0.0938 ± 0.0080 | 0.7804 ± 0.0070 |
| ESM2+Probe+MCNN | drug-like | 0.1408 ± 0.0097 | 0.1587 ± 0.0065 | 0.1119 ± 0.0118 | 0.0839 ± 0.0045 | 0.7755 ± 0.0167 |
| DeepCoF-MCNN | full | 0.1304 ± 0.0071 | 0.1538 ± 0.0063 | 0.1145 ± 0.0071 | 0.0802 ± 0.0034 | 0.7460 ± 0.0138 |
| DeepCoF-MCNN | drug-like | 0.1161 ± 0.0068 | 0.1378 ± 0.0067 | 0.1028 ± 0.0038 | 0.0742 ± 0.0055 | 0.7585 ± 0.0123 |
| random scores (mean of 200 draws) | full | 0.0504 | 0.0730 | 0.0473 | 0.0309 | 0.4995 |
| random scores (mean of 200 draws) | drug-like | 0.0410 | 0.0618 | 0.0387 | 0.0240 | 0.4998 |

In Table 12 the positive rate is 0.0470 under the full label and 0.0384 under the drug-like label, which is why the random level of every AUPR is lower in the drug-like half. [claim:C444] [evidence:E069]
Every model has lower AUPRs under the drug-like label, and so has the random level: the macro AUPR over clusters of DeepCoF-MCNN is 0.1304 ± 0.0071 against a random level of 0.0504 under the full label and 0.1161 ± 0.0068 against 0.0410 under the drug-like label, that is 2.6 and 2.8 times the random level. [claim:C445] [evidence:E069]
The order of the six models in the macro AUPR over clusters is the same under both labels except for ESM2+MLP and ESM2+MCNN, which stand 0.0006 apart under each label and change places, and the distance of DeepCoF-MCNN from ESM2+MCNN is the same as well, 0.0307 under the full label and 0.0306 under the drug-like label. [claim:C446] [evidence:E069]
Of the 60 differences between two models, in the five measures, that are larger than the standard deviations of the two models under the full label, none changes its direction when the ligands that are not drug-like are left out and 54 are still larger than those standard deviations; five of the six that are not, and all three that change by more than a factor of two, are in the pooled measures (the micro AUPR, the micro AUPR without fold 0 and the AUROC), and in the two macro AUPRs only the difference of ESM2+Pairformer+MCNN from ESM2+Geometry+MCNN in the macro AUPR over clusters falls below the standard deviations, from 0.0060 to 0.0045. [claim:C447] [evidence:E069]

### 3.5 Reproducibility controls for Aurora kinase A

The out-of-fold scores of the run that scores the forms were equal, file for file, to those of the earlier run of the same seed, in all three seeds. [claim:C233] [evidence:E042]
The features of the wild type run again through the whole chain were identical to the stored features of AURKA, with a largest absolute difference of zero in the ESM-2 embedding, in group G, in group Q and in the two arrays of group S. [claim:C234] [evidence:E042]
The scores of the wild type run again differed from the stored scores by less than the 10<sup>-6</sup> that the report prints, and the Jaccard index of the k highest scores was 1.000 at k = 10, 15, 20, 30 and 50, in each of the three seeds. [claim:C235] [evidence:E042]
The chain gave the same features and the same scores when it was run again with the same settings and seed, so a difference below comes from a substitution or from the training seed and not from the chain. [claim:C236] [evidence:E042]

### 3.6 Scores of the second-pocket residues in wild-type AURKA

Table 13 gives, for each of the three seeds, the number of residues of the second pocket among the k highest scores of the wild type and the average precision of the 403 residues for the second pocket. [claim:C237] [evidence:E042]

**Table 13. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA and average precision of the second pocket, for the main model and for ESM2+Probe+MCNN, by training seed**

| Model | Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision |
|---|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 2026 | 5 | 6 | 6 | 7 | 7 | 0.346 |
| DeepCoF-MCNN | 2027 | 4 | 4 | 5 | 8 | 9 | 0.255 |
| DeepCoF-MCNN | 2028 | 2 | 5 | 5 | 7 | 8 | 0.214 |
| ESM2+Probe+MCNN | 2026 | 6 | 7 | 8 | 8 | 8 | 0.367 |
| ESM2+Probe+MCNN | 2027 | 7 | 7 | 8 | 8 | 9 | 0.439 |
| ESM2+Probe+MCNN | 2028 | 5 | 6 | 6 | 9 | 9 | 0.322 |

In Table 13 each row is one model and one training seed, and the column k gives the number of the 14 residues of the second pocket that are among the k residues with the highest scores of the 403 residues of the wild type of AURKA. [claim:C340] [evidence:E042,E035,E068]
The number expected by chance in a column is 14 × k / 403, and the average precision is the area under the precision–recall curve of the ranking of the 403 residues, with the 14 residues of the second pocket as the positive ones. [claim:C341] [evidence:E042,E035]
A count above the number expected by chance means that the model puts more residues of the second pocket among its highest scores than a ranking at random would, and all five values of k are reported so that none is chosen after the scores are seen. [claim:C342] [evidence:E042,E035]

The 10 highest scores held 5, 4 and 2 residues of the second pocket in seeds 2026, 2027 and 2028, and the 50 highest held 7, 9 and 8. [claim:C238] [evidence:E042]
The numbers of these residues expected by chance are 0.35, 0.52, 0.69, 1.04 and 1.74 at k = 10, 15, 20, 30 and 50, and the random level of the average precision is 0.035. [claim:C283] [evidence:E042]
The average precision of the second pocket was between 0.214 and 0.346 over the three seeds, which is 6 to 10 times the random level of 0.035. [claim:C239] [evidence:E042]
ESM2+Probe+MCNN, which is above the main model in Supplementary Table S16, in Table 10 and in Table 11, is above it here as well, with 6, 7 and 5 residues of the second pocket among the 10 highest scores and an average precision between 0.322 and 0.439; the scores of the other four models are in the result file. [claim:C429] [evidence:E068]

Table 14 gives, for each seed and each k, how many of the k highest scores are positive residues of the label of this study and the two numbers expected by chance that follow from it. [claim:C430] [evidence:E067]

**Table 14. Positive residues of the label among the k highest scores of the wild type of AURKA, and the residues of the second pocket expected by chance under two nulls, by training seed**

| Seed | k | Residues of the second pocket | Positive residues of the label | Expected over the 403 residues | Expected over the 61 positive residues |
|---|---:|---:|---:|---:|---:|
| 2026 | 10 | 5 | 10 | 0.35 | 2.30 |
| 2026 | 20 | 6 | 14 | 0.69 | 3.21 |
| 2026 | 50 | 7 | 25 | 1.74 | 5.74 |
| 2027 | 10 | 4 | 9 | 0.35 | 2.07 |
| 2027 | 20 | 5 | 13 | 0.69 | 2.98 |
| 2027 | 50 | 9 | 26 | 1.74 | 5.97 |
| 2028 | 10 | 2 | 7 | 0.35 | 1.61 |
| 2028 | 20 | 5 | 14 | 0.69 | 3.21 |
| 2028 | 50 | 8 | 26 | 1.74 | 5.97 |

In Table 14 the last column is the number of residues of the second pocket expected among the positive residues that the k highest scores hold, that is the count of the fourth column multiplied by 14 / 61, and k = 15 and k = 30 are left out of the table only for its width and are in the result file. [claim:C431] [evidence:E067,E035]
The counts of the second pocket were above both numbers at k = 10, 20 and 50 in all three seeds, but the margin over the second null is far smaller than over the first: at k = 50 the counts were 7, 9 and 8 against 5.74, 5.97 and 5.97, where the first null is 1.74. [claim:C432] [evidence:E067]
If instead all k highest scores were positive residues of the label, the expectation would be 14 k / 61, that is 2.30 at k = 10 and 11.48 at k = 50; the 50 highest scores hold 25 or 26 positive residues and not 50, so that stricter number is not the one the data support. [claim:C433] [evidence:E067]

The wild type can also be read at the pocket level with the rules of the pocket analysis, a reading added after the residue-level results of AURKA had been seen; the rule written before its scores were read is the residue rule above. [claim:C544] [evidence:E076]
Figure 4 shows the candidates of DeepCoF-MCNN and ESM2+Probe+MCNN of seed 2026 and of P2Rank on the apo structure, and Supplementary Table S21 gives every method and seed. [claim:C545] [evidence:E076]
No candidate of any method matched the ATP core of AURKA at a Jaccard index of 0.25, so none was removed and each rank given here is also the rank among all predicted candidates, the ATP site included. [claim:C546] [evidence:E076]

**Figure 4. Candidate pockets on the apo structure that Boltz-2 predicted for AURKA (Cα trace) for DeepCoF-MCNN and ESM2+Probe+MCNN of seed 2026 on the sequence-cluster split and for P2Rank (white, core of the known ATP pocket; dark orange rings, the second pocket, labelled pocket 2; pale orange rings, pocket 3; numbers, ranks among all predicted candidates; green, a candidate matched to a reference pocket; blue, a candidate not matched; pale dotted backbone, pLDDT below 50; circles that overlap in this projection need not be shared residues)**

![Figure 4](figures/figure_aurka_pockets.png)

P2Rank offered nine candidates, none of which shares a residue with the second pocket. [claim:C547] [evidence:E076]
On the sequence-cluster split ESM2+Probe+MCNN had the second pocket matched at rank 1 in the seeds of 2026 and 2027 (Jaccard index of its one candidate 0.33 and 0.41); in the seed of 2028 its first candidate reached the second pocket (0.26) but was matched to pocket 3, another reference pocket of 11 residues (0.40), and its second candidate did not reach it. [claim:C548] [evidence:E076]
The one candidate of DeepCoF-MCNN was matched to pocket 3 in all three seeds (0.40 each); its Jaccard index with the second pocket was 0.26, 0.20 and 0.09, so it reached the threshold for the second pocket in one seed and, as a candidate is matched to one reference pocket only, was never counted for it. [claim:C549] [evidence:E076]
Each probe-only baseline offered one candidate: with ADP it reached the second pocket (0.26) and was matched to pocket 3, and with the fragments alone it matched no reference pocket. [claim:C550] [evidence:E076]
On the domain-cluster split the second pocket was matched, at rank 1, in one of the three seeds of ESM2+Probe+MCNN (0.26) and in none of DeepCoF-MCNN, and the control trained again on the sequence clusters gave the same candidates for AURKA as the stored scores. [claim:C551] [evidence:E076]
The second pocket and pocket 3 both lie in stratum T1, next to the ATP site (the second pocket shares no residue with the ATP core and comes as close as 3.6 Å to it), and a rank of 1 among one candidate says that the single region a model proposes overlaps the pocket, not that the model ranked it above other regions. [claim:C552] [evidence:E076,E070]

### 3.7 Effect of substitutions in the mutant forms of AURKA

In seed 2026, the reference, the median Jaccard index between the k highest scores of a mutant form and of the wild type was 0.667, 0.765, 0.861, 0.818 and 0.852 at k = 10, 15, 20, 30 and 50, against 0.429, 0.623, 0.603, 0.538 and 0.494 between the wild types of different seeds. [claim:C242] [evidence:E042]
The declared condition, that the first median is at least the second, was met at all five values of k with each of the three seeds as the reference, which is 15 of 15 comparisons for the 16 forms. [claim:C243] [evidence:E042]
For the 16 mutant forms in seed 2026, the Jaccard index with the wild type ranged from 0.54 to 1.00 at k = 10, from 0.74 to 0.90 at k = 20 and from 0.69 to 0.92 at k = 50, and the 20 highest scores held 6 to 8 residues of the second pocket (6 for the wild type). [claim:C244] [evidence:E042]
The form with seven substitutions is the only form with a substituted residue in the second pocket (position 203), so the forms do not allow a comparison of substitutions inside and outside the pocket. [claim:C245] [evidence:E042]
Meeting the condition shows that a substitution moves the highest scores less than a change of the training seed does, and it does not show that the scores are right: a model that ignored the substitutions would meet it too. [claim:C246] [evidence:E042]

### 3.8 Co-folding of seven ligands with AURKA

Table 15 gives, for each ligand and condition, the share of the contact residues of each of the three samples that lies in the second pocket, the interface confidence (ipTM) and whether the declared rule places the ligand in the second pocket. [claim:C247] [evidence:E042,E040]

**Table 15. Placement of seven ligands in the second pocket of AURKA by Boltz-2: share of the contact residues in the second pocket, ipTM and the declared rule (three samples, the ligand alone (c0) and with ADP (c1))**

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

In Table 15 each row is one ligand in one condition: c0 is the ligand alone, and c1 is the ligand together with ADP, which Boltz-2 places without any constraint. [claim:C343] [evidence:E042,E040]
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

## 4 Discussion

### 4.1 Ranking distal ligand-binding pockets

With the ATP candidate set aside, every method missed the reference pockets in most kinases: under the declared rules the highest Top-3 hit rate was that of P2Rank, 0.209, with a 95% interval of 0.081 to 0.314, which overlaps the intervals of both probe-only baselines. [claim:C534] [evidence:E071]
The two trained models did not rank clearly above the probe contact frequencies, which are also one of their inputs: under the declared rules their Top-3 hit rates were below both probe-only baselines on the sequence-cluster split, and in the nine exploratory ways of building and matching candidates the probe-only baseline with ADP was above DeepCoF-MCNN in eight and level with it in one, although at the declared Jaccard threshold of 0.1 DeepCoF-MCNN was above it by a small margin; no test is run. [claim:C535] [evidence:E071,E073,E074]
Changing how candidates are built changed the picture more than changing which model scored the residues: with density peaks the two models offered 4.5 to 5.0 candidates per kinase and Top-3 hit rates of 0.248 and 0.233, above the 0.209 of P2Rank, but the intervals of single seeds overlap that of P2Rank, the probe-only baseline with ADP reached 0.256, and the construction was run after the results of the declared rules had been seen, so it is not taken as a result of the main analysis. [claim:C573] [evidence:E078]
On the domain-cluster split density peaks raised the Top-3 hit rates from 0.062 and 0.039 to 0.217 and 0.163, and these stayed below the 0.248 and 0.233 of the sequence-cluster split, so the lower hit rates on the domain-cluster split were seen with both ways of building candidates. [claim:C579] [evidence:E081,E078]
In most probe runs the added ADP sat in the ATP pocket, so the probe-only baseline with ADP is read as a baseline in which that pocket is largely occupied and not blocked, since fragments still came within 4.0 Å of the ADP in 150 of 396 samples. [claim:C561] [evidence:E077]
Under the declared rules the trained models offer about one candidate per kinase; a possible reason is that their high scores lie in one connected region, and the larger numbers of candidates with single linkage at 6 Å (1.6 to 1.9) and with density peaks (4.5 to 5.0) agree with this, but the sizes of the connected groups before they are cut to 10 residues were not measured. [claim:C536] [evidence:E071]
On the sequence-cluster split the highest-ranked candidates of the two models lay about 10 Å from the centre of the ATP core, nearer than the reference pockets, which lay 21.5 Å from it on average; this agrees with the lack of matches in the farthest stratum and does not show its cause. [claim:C537] [evidence:E071]
A residue measure and a pocket measure answer different questions, since a model can rank residues above the random level in pooled measures and still offer a single region per kinase, so the residue-level values of the six models are not read as evidence that a model finds distal pockets. [claim:C538] [evidence:E071,E075]
None of these results shows that a method is ready to propose a distal pocket on a new kinase: a reference pocket is a site where a ligand was observed and not a site shown to regulate the kinase, and a candidate that matches none is not shown to be unable to bind a ligand. [claim:C539] [evidence:E070]

### 4.2 A labelled set, a split and a sequence-only baseline for the distal ligand-binding label

This study contributes a labelled set for the residues that contact a ligand of the Kincore class Allosteric on human kinases, with 58 proteins, 35,188 residues and 1,295 positive residues, and a split by sequence cluster into five folds in which every protein is scored by a model that saw neither its cluster in training nor in validation. [claim:C372] [evidence:E022,E023,E025]
The label is the set of residues at which some molecule was seen in a crystal: 310 of the 1,295 positive residues touch only ligands that are not drug-like, and 14 of the 58 proteins have no drug-like ligand at all, so the set measures where molecules sit and not where a drug binds. [claim:C373] [evidence:E023,E007]
What the models learn does not rest on those residues: scored against the drug-like label on the 44 proteins that have one, the six models keep their order, except for the two that stand 0.0006 apart, and their distance from the random level, and the distance between DeepCoF-MCNN and ESM2+MCNN is 0.0306 against 0.0307 under the full label (Table 12). [claim:C449] [evidence:E069]

On this set a frozen protein language model with a small trained head ranks the residues above the random level in all five measures, with a macro AUPR over clusters of 0.0861 ± 0.0033 against 0.0434, which is 2.0 times the random level, and an AUROC of 0.7014 ± 0.0512 against 0.5006. [claim:C374] [evidence:E029]
Reading the neighbouring residues with the multi-scale block moved these five measures by 0.0001 to 0.0148, less in each measure than the larger standard deviation of the two models over the three seeds, so an effect of that block alone is not shown. [claim:C375] [evidence:E029,E028]

### 4.3 Frozen co-folding features as inputs to a residue-level head

The study contributes a way of giving a co-folding model to a residue-level head without training it: Boltz-2 is run once per protein without any ligand, and three groups of per-residue numbers are stored, the single and pair representations of its trunk (S), the geometry of its predicted apo structure (G) and the contact frequencies of three fixed probe fragments (Q). [claim:C376] [evidence:E005,E006]
Each of the four models that add a group was above ESM2+MCNN in all five measures, and the difference was larger than the larger standard deviation of the two models in all five measures for the groups S and Q and for the three together, and in three of the five measures for the group G. [claim:C377] [evidence:E029,E028]

The largest gain belongs to the cheapest group: group Q adds 6,400 parameters to the 124,289 of ESM2+MCNN, 5.1% more, and raises the macro AUPR over clusters by 0.0450 (from 0.0873 ± 0.0034 to 0.1323 ± 0.0075), while group S adds 111,938 parameters, 90% more, for a gain of 0.0142. [claim:C378] [evidence:E029,E028]
The ranking of the four models by the macro AUPR over clusters is therefore not their ranking by size, and the two controls say which part of it is information: shuffling group Q across proteins costs the main model 0.0236 of its 0.0303 over ESM2+MCNN, shuffling the three groups costs 0.0255, and shuffling group S or group G costs nothing at all. [claim:C379] [evidence:E066,E029]
The group that survives its control is the one that is cheapest in parameters, and the two groups that do not survive it are the two that are built from the trunk and from the predicted structure of Boltz-2 rather than from a ligand placed in the protein. [claim:C435] [evidence:E066,E028]
The size control bounds what the parameters alone can do: an ESM2+MCNN of 249,729 parameters with no Boltz-2 input reaches a third of the distance between ESM2+MCNN and the main model in the macro AUPR over clusters and nearly all of it in the AUROC, so a claim about a group has to be read against that model and not against ESM2+MCNN. [claim:C436] [evidence:E066,E029]
Shuffling group S or group G raised the micro AUPR and the AUROC above the model that is controlled, which says that these two groups, as they are wired here, cost the pooled measures something rather than adding to them. [claim:C437] [evidence:E066]
The three groups together were not the highest of the six models in any of the five measures, the highest being ESM2+Probe+MCNN in the two macro AUPRs and in the micro AUPR without fold 0 and ESM2+Pairformer+MCNN in the micro AUPR and the AUROC. [claim:C380] [evidence:E029]
ESM2+Probe+MCNN is above the main model in all five measures of Supplementary Table S16, in the four measures of Table 11 and in the AURKA counts of Table 13, and the controls explain why: the probe group is the only group whose information the main model uses. [claim:C438] [evidence:E029,E044,E068,E066]
The main model was named in the design of the study, before any model was trained, and it is kept, because choosing the main model now from the test scores would be a choice made on the test set; the model with the probe group alone is therefore reported beside it wherever the main model is reported. [claim:C439] [evidence:E028,E005]

### 4.4 The width of the multi-scale block and the choice of its windows

The study also contributes a measured answer to which part of the multi-scale block matters on this set: the seven sets of windows that were run at the block width of 1,280 differ in validation AUPR by 0.0070, less than the standard deviation of the default over the three seeds (0.0153), while the width of the block separates the settings, the four values at the width of 1,280 (0.1407 to 0.1477) lying above the twelve values at the widths 64, 128 and 256 (0.1095 to 0.1202) and being the highest of their set of windows in all four sets. [claim:C381] [evidence:E038]
The test scores agree with this ordering in one measure and not in the other: at the default set of windows the width of 1,280 has the highest test macro AUPR over clusters of the four widths (0.1176 ± 0.0053 against 0.1013 to 0.1049) and the third test micro AUPR (0.0941 ± 0.0073 against 0.0854 to 0.1022). [claim:C411] [evidence:E038,E029]
The validation part of a fold holds 8 to 10 proteins, so a difference of 0.0070 in validation AUPR between settings is read here as no difference and not as a ranking. [claim:C413] [evidence:E038,E025]
The choice between the settings used the validation AUPR by a rule fixed before the comparison, no setting passed it and the default was kept, so the setting of the main model was not chosen on a test score. [claim:C382] [evidence:E038]

### 4.5 Performance relative to published models

Two published predictors of ligand-binding residues were run as they are on the same proteins and scored with the same code, which places the models of this study next to the tools a reader would otherwise use: in the residue-level measures with the binary label, LBS-pLM and P2Rank were above the random level and below DeepCoF-MCNN in every measure, on the 58 proteins and on the 19 proteins that are in none of the lists of the LBS-pLM repository. [claim:C383] [evidence:E029,E044]
On the 58 proteins the macro AUPR over clusters was 0.0785 for LBS-pLM and 0.0759 for P2Rank against 0.1176 ± 0.0053 for DeepCoF-MCNN, and the AUROC was 0.5920 for P2Rank, the lowest of the models reported here. [claim:C384] [evidence:E029,E044]

These numbers do not say that the published models are weak at the task they were built for: neither was trained for this label, each has one run, the scores of LBS-pLM are not out of fold for 22 of the 58 proteins, and the 19 proteins were matched by accession only, so relatives of a listed protein remain among them. [claim:C385] [evidence:E044]
The scores of the studies described in the Introduction were obtained on another data set and are not compared with the scores of this study. [claim:C386] [evidence:E008,E009]

### 4.6 Behaviour of the main model on Aurora kinase A

For Aurora kinase A the study contributes a scoring rule that was written before the scores were read, together with its controls: the whole chain of features and scores was reproduced exactly when the wild type was run again, and the number of residues of the second pocket among the k highest scores was above the number expected by chance at all five values of k in all three seeds, the counts running from 2 of the 14 residues at k = 10 to 9 at k = 50. [claim:C387] [evidence:E042,E035]
Read against the second null, which asks how many residues of the second pocket the positive residues among the k highest scores would hold on their own, the same counts are above it but by much less, 7, 9 and 8 against 5.74, 5.97 and 5.97 at k = 50, so the case shows a preference for the second pocket among the residues the model ranks high and not the many-fold enrichment that the first null suggests. [claim:C440] [evidence:E067]
A substitution moved the 20 highest scores less than a change of the training seed did (median Jaccard index 0.861 against 0.603), which is the declared condition and a low bar, because a model that ignored the substitutions would meet it too. [claim:C388] [evidence:E042]

The check with Boltz-2 was declared with an outcome that could fail it, and it failed: 3 of the 5 ligands of the second pocket were placed in it when given alone, tozasertib was not, and ibuprofen, a decoy, was, so the check is shown not to separate a ligand of the second pocket from this decoy and is reported as such instead of being dropped. [claim:C389] [evidence:E042,E040]
The measures of this part count the residues of the second pocket only and do not compare them with the residues of the ATP pocket, so they do not show that the model prefers one pocket to the other, and the 36 crystal structures of the second pocket show that ligands are found at its 14 residues without testing the label, which is made from structures of the same kind. [claim:C390] [evidence:E035,E036,E040]

At the pocket level this protein does not favour the main model: on the sequence-cluster split its single candidate was counted for pocket 3 in all three seeds, that of ESM2+Probe+MCNN was counted for the second pocket in two of the three, and none of the nine candidates of P2Rank shared a residue with it; both pockets lie next to the ATP site, and one protein does not rank the methods. [claim:C553] [evidence:E076]

### 4.7 Limitations and further measurements

The scores come from one set of three training seeds, their spread is a standard deviation and not an interval, no test is run, and the test parts of the five folds hold 7 to 15 proteins. [claim:C391] [evidence:E029,E025]
The clusters separate full-length sequences and not kinase domains, so the scores do not speak for kinases of other families, and the 10 proteins of 1,161 to 1,711 residues were left out because of the memory and the run time of Boltz-2. [claim:C392] [evidence:E003,E026]
Boltz-2 and the labels both come from the Protein Data Bank, so a difference caused by the features of Boltz-2 cannot be separated from memorisation, and the groups were added to the network over neighbouring residues only. [claim:C393] [evidence:E006,E028]

A check on the kinase catalytic domains, made after the residue-level results with the binary label, found pairs of at least 50% identity in different folds: five pairs among the 58 proteins and two among the 44, ABL1 with SRC and KIT with FGFR2, so the model that scored one kinase of such a pair had the other in its training or validation part. [claim:C519] [evidence:E072]
Trained again on domain clusters, the two models had lower Top-3 pocket hit rates under the rules of Table 4, but not under every way of building and matching candidates, and since the training sets of the two splits differ widely this neither shows nor excludes an effect of those pairs; the residue-level results with the binary label were not computed again on domain clusters. [claim:C520] [evidence:E072,E073,E074]
With the same stored scores the AUROC of DeepCoF-MCNN was 0.7026 with the five-state label against 0.7631 with the binary label (means over three seeds); the two differ in their proteins, their positives and the residues that are left out, most of which (6,555 of 6,990 on the 44 proteins) were not resolved in any usable structure, and that such residues are easy negatives which raise the value with the binary label is a possible explanation that was not tested. [claim:C521] [evidence:E075,E070]
In the stratum of reference pockets farthest from the ATP core (T3, 14 kinases) neither model matched any pocket on the sequence-cluster split under the rules of Table 4. [claim:C522] [evidence:E071,E074]
Under those rules the two models offer about one candidate pocket per kinase, so the pocket analysis does not measure how they rank pockets beyond the first, and the order of the methods changes with the Jaccard threshold and with the way the candidates are built. [claim:C523] [evidence:E071,E074]
The pocket analysis was added after the residue-level results, and the domain-cluster split, the choice of Table 7 and the checks with linkage at 6 Å, density peaks and unknown residues were made after pocket results had been seen, so these choices were made with results in view. [claim:C524] [evidence:E071,E072,E073,E078]
Because the pocket question was made the main one after the residue-level results had been seen, it does not carry the weight of a question declared before any result. [claim:C540] [evidence:E071]
The structures of the probe runs were not kept, so the ADP was checked from its contact frequencies over three samples and not sample by sample. [claim:C562] [evidence:E077]
The publication behind each ligand was not read to separate distal binding from a demonstrated regulatory role. [claim:C525] [evidence:E070]

The next measurements are the two published models trained for the label of this study with the same folds and the same three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C394] [evidence:E005,E044]

## 5 Conclusion

We evaluate whether distal ligand-binding pockets of human protein kinases can be ranked once the ATP pocket is set aside, on 43 kinases with 114 reference pockets, for P2Rank, the probe contact frequencies of Boltz-2 and two trained models. [claim:C541] [evidence:E070,E071]
Under the declared rules the Top-3 hit rate was highest for P2Rank, at 0.209, and the two trained models, at 0.101 and 0.085 on the sequence-cluster split, were below both probe-only baselines; they offered about one candidate per kinase and the order of the methods changed with the matching threshold and with the way the candidates were built, so the evaluation does not establish a reliable ranker of distal pockets. [claim:C542] [evidence:E071,E074,E078]
Candidates built by density peaks, a check run after these results, gave the two models 4.5 to 5.0 candidates per kinase and Top-3 hit rates of 0.248 and 0.233 on sequence-cluster folds and 0.217 and 0.163 on domain-cluster folds, so the single candidate of the declared rules may limit the evaluation, and the construction would have to be declared before it is run on kinases that were not used here. [claim:C574] [evidence:E078]

We also present a labelled set of 58 human kinases, 35,188 residues and 1,295 residues that contact a ligand of the Kincore class Allosteric, a split by sequence cluster into five folds, and six models that are scored on it out of fold with three training seeds. [claim:C395] [evidence:E022,E023,E025,E029]
A frozen protein language model with a small trained head reaches a macro AUPR over clusters of 0.0861 ± 0.0033 against 0.0434 for random scores, and adding frozen Boltz-2 features to the network over neighbouring residues raises all five measures, by 0.0450 in the macro AUPR over clusters for the contact frequencies of probe fragments, the group that adds the fewest parameters. [claim:C396] [evidence:E029,E028]
A control that gives each protein the features of another protein shows that of the three groups only the probe group carries information that the model uses, and a model of the same size with no Boltz-2 input reaches a third of the distance in the macro AUPR over clusters and nearly all of it in the AUROC. [claim:C397] [evidence:E066,E029]

In the residue-level measures with the binary label, two published predictors of ligand-binding residues, run as they are, stay below the main model in every measure on the 58 proteins and on the 19 proteins outside the lists of LBS-pLM, which shows that this label is not already covered by these tools and not that they are weak at their own task. [claim:C398] [evidence:E029,E044]
On Aurora kinase A the residues of the second pocket had scores above chance at all five values of k in all three seeds, while the check with Boltz-2 placed a decoy in the same pocket and so does not separate a ligand of the pocket from it. [claim:C399] [evidence:E042,E040]

At the pocket level, however, the single candidate of the main model on this protein was counted for a neighbouring reference pocket and not for the second pocket in all three seeds on the sequence-cluster split. [claim:C554] [evidence:E076]

The next measurements are the two published models trained for this label and a set of decoys fixed before the check with Boltz-2. [claim:C400] [evidence:E005,E044]

## Author contributions

[[TODO: insert only the human-approved statement generated from the validated CRediT record]]

## Funding

[[TODO: insert a verified funding statement or a verified not-applicable statement]]

## Competing interests

[[TODO: insert a verified disclosure or a verified not-applicable statement]]

## Ethics and consent

[[TODO: insert only verified approvals, identifiers, consent language, or a verified not-applicable statement]]

## Data and code availability

[[TODO: state actual access conditions, repositories, persistent identifiers and limits]]

## AI-use disclosure

[[TODO: the authors decide the disclosure according to the target journal's policy]]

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

These nine combinations are an exploratory check that was added after the results of the main text had been seen; the rules are in the Methods (pocket-level ranking). All are over 43 kinases and 114 reference pockets. Rows of the two models are means over three training seeds, and the row of random residue scores is the mean of 20 draws. The removal of the ATP candidate is the same in all nine. The random scores pass through the same candidate construction as the methods that score residues and are not a matched baseline for P2Rank, which keeps its own pockets. No test is run.

**Table S1. Candidates by single linkage at 8 Å (the rule of the Methods); match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.143 | 0.143 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.070 | 0.101 | 0.101 | 0.101 | 0.000 | 0.000 | 4.3 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.070 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.2 | 0.070 | 0.101 | 0.101 | 0.101 | 0.000 | 0.000 | 4.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.070 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.071 | 0.071 | 2.0 |
| Random residue scores | not used | 2.5 | 0.000 | 0.002 | 0.003 | 0.003 | 0.004 | 0.004 | 0.1 |

**Table S2. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.186 | 0.186 | 0.186 | 0.186 | 0.143 | 0.143 | 8.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.233 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.093 | 0.124 | 0.124 | 0.124 | 0.000 | 0.000 | 5.3 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.085 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.2 | 0.101 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 5.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.085 | 0.116 | 0.116 | 0.116 | 0.024 | 0.024 | 5.0 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.132 | 0.171 | 0.171 | 0.171 | 0.000 | 0.000 | 7.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.132 | 0.163 | 0.163 | 0.163 | 0.071 | 0.071 | 7.3 |
| Random residue scores | not used | 2.5 | 0.065 | 0.124 | 0.141 | 0.144 | 0.054 | 0.071 | 6.5 |

**Table S3. Candidates by single linkage at 8 Å (the rule of the Methods); match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.093 | 0.093 | 0.093 | 0.093 | 0.071 | 0.071 | 4.0 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.093 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters | 1.2 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.024 | 0.024 | 1.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.2 | 0.039 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.023 | 0.039 | 0.039 | 0.039 | 0.024 | 0.024 | 1.7 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.023 | 0.062 | 0.062 | 0.062 | 0.000 | 0.000 | 2.7 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.008 | 0.023 | 0.023 | 0.023 | 0.071 | 0.071 | 1.3 |
| Random residue scores | not used | 2.5 | 0.007 | 0.016 | 0.020 | 0.020 | 0.011 | 0.014 | 0.8 |

**Table S4. Candidates by single linkage at 5 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.163 | 0.163 | 0.143 | 0.143 | 7.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.163 | 0.209 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.1 | 0.070 | 0.132 | 0.132 | 0.132 | 0.000 | 0.000 | 5.7 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.070 | 0.116 | 0.116 | 0.116 | 0.000 | 0.000 | 5.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.1 | 0.070 | 0.140 | 0.147 | 0.147 | 0.000 | 0.000 | 6.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.070 | 0.116 | 0.116 | 0.116 | 0.000 | 0.000 | 5.0 |
| ESM2+Probe+MCNN | domain clusters | 2.0 | 0.047 | 0.070 | 0.070 | 0.070 | 0.000 | 0.000 | 3.0 |
| DeepCoF-MCNN | domain clusters | 1.9 | 0.039 | 0.101 | 0.116 | 0.116 | 0.119 | 0.119 | 5.3 |
| Random residue scores | not used | 3.2 | 0.014 | 0.035 | 0.045 | 0.048 | 0.046 | 0.064 | 2.1 |

**Table S5. Candidates by single linkage at 5 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.256 | 0.279 | 0.279 | 0.279 | 0.286 | 0.286 | 12.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.209 | 0.256 | 0.256 | 0.256 | 0.071 | 0.071 | 11.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.1 | 0.132 | 0.217 | 0.225 | 0.225 | 0.000 | 0.000 | 11.3 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.132 | 0.256 | 0.256 | 0.256 | 0.048 | 0.048 | 12.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.1 | 0.132 | 0.217 | 0.233 | 0.233 | 0.000 | 0.000 | 11.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.132 | 0.256 | 0.256 | 0.256 | 0.048 | 0.048 | 12.0 |
| ESM2+Probe+MCNN | domain clusters | 2.0 | 0.163 | 0.225 | 0.225 | 0.225 | 0.024 | 0.048 | 12.3 |
| DeepCoF-MCNN | domain clusters | 1.9 | 0.171 | 0.279 | 0.295 | 0.295 | 0.119 | 0.119 | 13.3 |
| Random residue scores | not used | 3.2 | 0.076 | 0.187 | 0.224 | 0.227 | 0.121 | 0.171 | 12.4 |

**Table S6. Candidates by single linkage at 5 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.116 | 0.116 | 0.116 | 0.116 | 0.071 | 0.071 | 5.0 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.116 | 0.140 | 0.140 | 0.140 | 0.071 | 0.071 | 6.0 |
| ESM2+Probe+MCNN | sequence clusters | 2.1 | 0.054 | 0.093 | 0.093 | 0.093 | 0.000 | 0.000 | 4.0 |
| DeepCoF-MCNN | sequence clusters | 2.1 | 0.047 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 2.1 | 0.054 | 0.085 | 0.093 | 0.093 | 0.000 | 0.000 | 4.0 |
| DeepCoF-MCNN | sequence clusters, retrained | 2.1 | 0.047 | 0.078 | 0.078 | 0.078 | 0.000 | 0.000 | 3.3 |
| ESM2+Probe+MCNN | domain clusters | 2.0 | 0.047 | 0.085 | 0.085 | 0.085 | 0.000 | 0.000 | 3.7 |
| DeepCoF-MCNN | domain clusters | 1.9 | 0.031 | 0.078 | 0.085 | 0.085 | 0.119 | 0.119 | 4.0 |
| Random residue scores | not used | 3.2 | 0.012 | 0.036 | 0.045 | 0.045 | 0.025 | 0.032 | 2.0 |

**Table S7. Candidates by peeling at 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.214 | 0.286 | 17.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.140 | 0.233 | 0.256 | 0.279 | 0.143 | 0.214 | 14.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.349 | 0.395 | 0.395 | 0.071 | 0.071 | 20.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.109 | 0.248 | 0.333 | 0.349 | 0.000 | 0.071 | 17.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.124 | 0.217 | 0.279 | 0.326 | 0.024 | 0.048 | 17.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.4 | 0.116 | 0.256 | 0.302 | 0.326 | 0.000 | 0.071 | 17.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.124 | 0.217 | 0.279 | 0.326 | 0.024 | 0.048 | 17.0 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.147 | 0.271 | 0.295 | 0.349 | 0.095 | 0.095 | 19.7 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.070 | 0.209 | 0.271 | 0.333 | 0.071 | 0.167 | 18.3 |
| Random residue scores | not used | 6.5 | 0.014 | 0.041 | 0.066 | 0.090 | 0.046 | 0.125 | 4.5 |

**Table S8. Candidates by peeling at 8 Å; match by centres within 8 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.116 | 0.326 | 0.419 | 0.558 | 0.214 | 0.357 | 30.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.163 | 0.302 | 0.372 | 0.395 | 0.286 | 0.357 | 23.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.186 | 0.442 | 0.465 | 0.488 | 0.071 | 0.143 | 30.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.163 | 0.442 | 0.550 | 0.612 | 0.000 | 0.190 | 40.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.186 | 0.372 | 0.527 | 0.651 | 0.024 | 0.167 | 40.7 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.4 | 0.178 | 0.457 | 0.550 | 0.620 | 0.000 | 0.167 | 40.7 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.186 | 0.372 | 0.527 | 0.651 | 0.024 | 0.167 | 40.7 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.225 | 0.411 | 0.504 | 0.605 | 0.119 | 0.167 | 44.0 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.124 | 0.403 | 0.488 | 0.620 | 0.190 | 0.333 | 42.7 |
| Random residue scores | not used | 6.5 | 0.066 | 0.198 | 0.309 | 0.390 | 0.139 | 0.311 | 24.6 |

**Table S9. Candidates by peeling at 8 Å; match by centres within 4 Å**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T3 Top-3 | T3 Top-10 | Reference pockets matched at Top-10 (of 114) |
|---|---|---:|---|---|---|---|---|---|---:|
| P2Rank | not used | 10.0 | 0.070 | 0.116 | 0.163 | 0.186 | 0.143 | 0.214 | 8.0 |
| Probe-only, fragments alone (c0) | not used | 4.7 | 0.116 | 0.163 | 0.209 | 0.209 | 0.071 | 0.071 | 9.0 |
| Probe-only, with ADP (c1) | not used | 5.7 | 0.093 | 0.209 | 0.279 | 0.302 | 0.071 | 0.071 | 13.0 |
| ESM2+Probe+MCNN | sequence clusters | 7.3 | 0.078 | 0.171 | 0.233 | 0.248 | 0.000 | 0.071 | 11.7 |
| DeepCoF-MCNN | sequence clusters | 7.4 | 0.047 | 0.093 | 0.124 | 0.163 | 0.000 | 0.024 | 7.3 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 7.4 | 0.093 | 0.178 | 0.217 | 0.240 | 0.000 | 0.071 | 11.3 |
| DeepCoF-MCNN | sequence clusters, retrained | 7.4 | 0.047 | 0.093 | 0.124 | 0.163 | 0.000 | 0.024 | 7.3 |
| ESM2+Probe+MCNN | domain clusters | 7.4 | 0.070 | 0.132 | 0.163 | 0.217 | 0.048 | 0.048 | 11.0 |
| DeepCoF-MCNN | domain clusters | 7.5 | 0.023 | 0.070 | 0.132 | 0.140 | 0.095 | 0.143 | 6.3 |
| Random residue scores | not used | 6.5 | 0.012 | 0.030 | 0.059 | 0.086 | 0.025 | 0.086 | 4.0 |

## Supplementary Tables S10 to S14. Checks declared with the pocket rules

Each check changes one setting of the rules of Table 4 (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets (T1 58 in 31 kinases, T2 23 in 17, T3 33 in 14). Rows of the two models are means over three training seeds; the interval of a method with one run is its 95% cluster-bootstrap interval. A Jaccard threshold applies both to the removal of the ATP candidate and to the match. No random baseline was declared for these checks. No test is run.

**Table S10. Hit rates with 40 starting residues**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.8 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.4 | 0.140 | 0.163 | 0.029–0.269 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.070 | 0.147 | – | 0.147 | 0.147 | 0.108 | 0.176 | 0.000 | 0.108 | 0.176 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.4 | 0.070 | 0.093 | – | 0.093 | 0.093 | 0.086 | 0.078 | 0.000 | 0.086 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.070 | 0.155 | – | 0.155 | 0.155 | 0.118 | 0.176 | 0.000 | 0.118 | 0.176 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.4 | 0.070 | 0.093 | – | 0.093 | 0.093 | 0.086 | 0.078 | 0.000 | 0.086 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.3 | 0.047 | 0.085 | – | 0.085 | 0.085 | 0.065 | 0.098 | 0.000 | 0.065 | 0.098 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.4 | 0.023 | 0.039 | – | 0.039 | 0.039 | 0.043 | 0.000 | 0.048 | 0.043 | 0.000 | 0.048 |

**Table S11. Hit rates with 100 starting residues**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.5 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.2 | 0.140 | 0.163 | 0.029–0.269 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.097 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.1 | 0.078 | 0.078 | – | 0.078 | 0.078 | 0.065 | 0.078 | 0.000 | 0.065 | 0.078 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.0 | 0.070 | 0.070 | – | 0.070 | 0.070 | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.1 | 0.078 | 0.078 | – | 0.078 | 0.078 | 0.065 | 0.078 | 0.000 | 0.065 | 0.078 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.0 | 0.070 | 0.070 | – | 0.070 | 0.070 | 0.065 | 0.059 | 0.000 | 0.065 | 0.059 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.039 | 0.047 | – | 0.047 | 0.047 | 0.043 | 0.039 | 0.000 | 0.043 | 0.039 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.1 | 0.016 | 0.016 | – | 0.016 | 0.016 | 0.022 | 0.000 | 0.000 | 0.022 | 0.000 | 0.000 |

**Table S12. Hit rates with Jaccard threshold of 0.1**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 9.8 | 0.093 | 0.326 | 0.189–0.457 | 0.465 | 0.698 | 0.323 | 0.118 | 0.286 | 0.710 | 0.353 | 0.429 |
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.140 | 0.140 | 0.028–0.245 | 0.140 | 0.140 | 0.032 | 0.118 | 0.214 | 0.032 | 0.118 | 0.214 |
| Probe-only, with ADP (c1) | not used | 1.1 | 0.209 | 0.233 | 0.083–0.365 | 0.233 | 0.233 | 0.194 | 0.176 | 0.071 | 0.194 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 0.9 | 0.202 | 0.225 | – | 0.225 | 0.225 | 0.226 | 0.157 | 0.000 | 0.226 | 0.157 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.0 | 0.217 | 0.240 | – | 0.240 | 0.240 | 0.247 | 0.137 | 0.024 | 0.247 | 0.137 | 0.024 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 0.9 | 0.209 | 0.233 | – | 0.233 | 0.233 | 0.237 | 0.157 | 0.000 | 0.237 | 0.157 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.0 | 0.217 | 0.240 | – | 0.240 | 0.240 | 0.247 | 0.137 | 0.024 | 0.247 | 0.137 | 0.024 |
| ESM2+Probe+MCNN | domain clusters | 0.8 | 0.202 | 0.240 | – | 0.240 | 0.240 | 0.183 | 0.176 | 0.119 | 0.183 | 0.176 | 0.119 |
| DeepCoF-MCNN | domain clusters | 0.9 | 0.155 | 0.186 | – | 0.186 | 0.186 | 0.161 | 0.078 | 0.167 | 0.161 | 0.078 | 0.167 |

**Table S13. Hit rates with Jaccard threshold of 0.5**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 10.5 | 0.000 | 0.070 | 0.000–0.143 | 0.093 | 0.140 | 0.000 | 0.059 | 0.143 | 0.065 | 0.059 | 0.214 |
| Probe-only, fragments alone (c0) | not used | 1.5 | 0.000 | 0.023 | 0.000–0.086 | 0.023 | 0.023 | 0.000 | 0.059 | 0.000 | 0.000 | 0.059 | 0.000 |
| Probe-only, with ADP (c1) | not used | 1.7 | 0.070 | 0.093 | 0.000–0.173 | 0.093 | 0.093 | 0.032 | 0.118 | 0.071 | 0.032 | 0.118 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.3 | 0.008 | 0.023 | – | 0.023 | 0.023 | 0.011 | 0.039 | 0.000 | 0.011 | 0.039 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.3 | 0.008 | 0.023 | – | 0.023 | 0.023 | 0.011 | 0.039 | 0.000 | 0.011 | 0.039 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.1 | 0.000 | 0.023 | – | 0.023 | 0.023 | 0.000 | 0.059 | 0.000 | 0.000 | 0.059 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.2 | 0.000 | 0.000 | – | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

**Table S14. Hit rates with mean contact frequency in the probe-only baseline**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|
| Probe-only, fragments alone (c0) | not used | 0.7 | 0.116 | 0.116 | 0.000–0.215 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.032 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.5 | 0.163 | 0.209 | 0.086–0.326 | 0.209 | 0.209 | 0.161 | 0.176 | 0.071 | 0.161 | 0.176 | 0.071 |

## Supplementary Table S15. Coverage and the removed ATP candidate under the rules of Table 4

**Table S15. Distinct reference pockets matched among the k highest-ranked candidates (of 114), and the kinases (of 43) in which a candidate matching the ATP core was removed (means over three training seeds for the two models)**

| Method | Split | Top-1 | Top-3 | Top-5 | Top-10 | ATP candidate removed | Of which at original rank 1 |
|---|---|---:|---:|---:|---:|---:|---:|
| P2Rank | not used | 3 | 10 | 12 | 17 | 31 | 22 |
| Probe-only, fragments alone (c0) | not used | 5 | 5 | 5 | 5 | 37 | 37 |
| Probe-only, with ADP (c1) | not used | 6 | 7 | 7 | 7 | 8 | 7 |
| ESM2+Probe+MCNN | sequence clusters | 3.0 | 4.3 | 4.3 | 4.3 | 0.7 | 0.7 |
| DeepCoF-MCNN | sequence clusters | 3.0 | 3.7 | 3.7 | 3.7 | 1.0 | 1.0 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 3.0 | 4.3 | 4.3 | 4.3 | 1.0 | 1.0 |
| DeepCoF-MCNN | sequence clusters, retrained | 3.0 | 3.7 | 3.7 | 3.7 | 1.0 | 1.0 |
| ESM2+Probe+MCNN | domain clusters | 1.7 | 2.7 | 2.7 | 2.7 | 0.3 | 0.3 |
| DeepCoF-MCNN | domain clusters | 1.0 | 2.0 | 2.0 | 2.0 | 0.3 | 0.3 |

## Supplementary results 1. Comparison of the six models on the 58 proteins with the binary label

Supplementary Table S16 gives the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC of the six models on the 58 proteins. [claim:C257] [evidence:E029]
The random level of these five measures is 0.0434, 0.0604, 0.0372, 0.0246 and 0.5006. [claim:C273] [evidence:E029]
The scores are test scores: every protein is scored once, out of fold, by the model of the fold whose test part holds it, and the validation proteins of a fold are used only to stop the training. [claim:C274] [evidence:E019,E025,E029]
ESM2+MLP was above the random level in all five measures, with a macro AUPR over clusters of 0.0861 ± 0.0033 against 0.0434. [claim:C317] [evidence:E029,E005]

**Table S16. Comparison of the six models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**

| Model | Runs | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| ESM2+MLP | 3 seeds | 0.0861 ± 0.0033 | 0.1036 ± 0.0039 | 0.0697 ± 0.0026 | 0.0484 ± 0.0039 | 0.7014 ± 0.0512 |
| ESM2+MCNN | 3 seeds | 0.0873 ± 0.0034 | 0.1049 ± 0.0033 | 0.0698 ± 0.0018 | 0.0487 ± 0.0008 | 0.7162 ± 0.0056 |
| ESM2+Pairformer+MCNN | 3 seeds | 0.1015 ± 0.0047 | 0.1175 ± 0.0044 | 0.1021 ± 0.0034 | 0.0627 ± 0.0053 | 0.7798 ± 0.0069 |
| ESM2+Geometry+MCNN | 3 seeds | 0.0924 ± 0.0032 | 0.1078 ± 0.0024 | 0.0804 ± 0.0133 | 0.0533 ± 0.0010 | 0.7599 ± 0.0221 |
| ESM2+Probe+MCNN | 3 seeds | 0.1323 ± 0.0075 | 0.1444 ± 0.0045 | 0.0991 ± 0.0095 | 0.0704 ± 0.0026 | 0.7791 ± 0.0100 |
| DeepCoF-MCNN | 3 seeds | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |

In Supplementary Table S16 each row is one model of Table 3, and each cell is the mean ± standard deviation of the score over the three training seeds. [claim:C318] [evidence:E029,E019,E023,E025]
The macro AUPR over clusters is the mean over the 45 clusters of the mean AUPR of the proteins of a cluster, and the macro AUPR over proteins is the mean over the 58 proteins of the AUPR of a protein, so in both a cluster or a protein has the same weight whatever its length. [claim:C319] [evidence:E029,E019,E023,E025]
The micro AUPR and the AUROC pool the 35,188 residues of the 58 proteins, so a residue has the same weight, and the long proteins and the proteins with many positive residues count more. [claim:C320] [evidence:E029,E019,E023,E025]
The macro and the micro scores differ although the label has one class, because the proteins differ in length and in the share of positive residues, which is 0.155 in fold 0 and 0.017 in fold 4 (Table 2). [claim:C321] [evidence:E029,E019,E023,E025]
The micro AUPR without fold 0 leaves out the 9 proteins of fold 0, which hold 524 of the 1,295 positive residues (40.5%). [claim:C322] [evidence:E029,E019,E023,E025]

![Figure S1](figures/figure1_models.png)

**Figure S1. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold scores of the six models on the 58 proteins (mean of the curves of the three training seeds; grey dashed line, random level)**

Supplementary Figure S1 shows the ROC curve (A) and the precision–recall curve (B) of the pooled out-of-fold scores of the six models, which are the curves behind the AUROC and the micro AUPR of Supplementary Table S16. [claim:C323] [evidence:E029,E045]
At a recall of 0.005 the precision was 0.2760 for ESM2+Probe+MCNN, 0.0937 for DeepCoF-MCNN and 0.0674 for ESM2+MLP, and at a false-positive rate of 0.2 the true-positive rate was 0.6533 for ESM2+Pairformer+MCNN, 0.5704 for DeepCoF-MCNN and 0.4293 for ESM2+MLP. [claim:C324] [evidence:E045]
A recall of 0.005 rests on about 6 of the 1,295 positive residues, so the precision is also given at a recall of 0.10, which rests on about 130: there it was 0.1237 for ESM2+Probe+MCNN, 0.1098 for DeepCoF-MCNN and 0.0804 for ESM2+MLP. [claim:C409] [evidence:E045,E023]

In comparison C1, DeepCoF-MCNN was above ESM2+MCNN by 0.0303, 0.0285, 0.0243, 0.0152 and 0.0469 in the macro AUPR over clusters, the macro AUPR over proteins, the micro AUPR, the micro AUPR without fold 0 and the AUROC, and the difference was larger than the larger standard deviation of the two models in all five measures. [claim:C325] [evidence:E029,E028]
In comparison C2, ESM2+Pairformer+MCNN was above ESM2+MCNN by 0.0142, 0.0126, 0.0323, 0.0140 and 0.0636 in the same five measures, and the difference was larger than the larger standard deviation of the two models in all five measures. [claim:C326] [evidence:E029,E028]
In comparison C3, ESM2+Geometry+MCNN was above ESM2+MCNN by 0.0051, 0.0029, 0.0106, 0.0046 and 0.0437 in the same five measures, and the difference was larger than the larger standard deviation of the two models in three of the five measures. [claim:C327] [evidence:E029,E028]
In comparison C4, ESM2+Probe+MCNN was above ESM2+MCNN by 0.0450, 0.0395, 0.0293, 0.0217 and 0.0629 in the same five measures, and the difference was larger than the larger standard deviation of the two models in all five measures. [claim:C328] [evidence:E029,E028]
ESM2+Probe+MCNN was also above DeepCoF-MCNN, the main model, in all five measures, by 0.0147, 0.0110, 0.0050, 0.0065 and 0.0160; the main model was named in the design of the study before any model was trained and is not chosen again here. [claim:C427] [evidence:E029,E028]

Supplementary Table S17 gives the five measures of the two controls of the Methods, with DeepCoF-MCNN and ESM2+MCNN of Supplementary Table S16 repeated so that each control can be read against the model it controls. [claim:C421] [evidence:E066,E029]

**Table S17. Controls for the Boltz-2 groups of DeepCoF-MCNN on the 58 proteins: each group shuffled across proteins, the three shuffled together, and an ESM2+MCNN of the same size with no Boltz-2 input (mean ± standard deviation over three training seeds)**

| Model | Parameters | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 250,307 | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |
| DeepCoF-MCNN, group S shuffled | 250,307 | 0.1175 ± 0.0048 | 0.1318 ± 0.0038 | 0.1093 ± 0.0015 | 0.0605 ± 0.0016 | 0.7880 ± 0.0090 |
| DeepCoF-MCNN, group G shuffled | 250,307 | 0.1192 ± 0.0061 | 0.1414 ± 0.0074 | 0.1151 ± 0.0077 | 0.0721 ± 0.0012 | 0.7722 ± 0.0086 |
| DeepCoF-MCNN, group Q shuffled | 250,307 | 0.0940 ± 0.0036 | 0.1131 ± 0.0047 | 0.0841 ± 0.0088 | 0.0570 ± 0.0017 | 0.7480 ± 0.0099 |
| DeepCoF-MCNN, three groups shuffled | 250,307 | 0.0921 ± 0.0068 | 0.1104 ± 0.0046 | 0.0828 ± 0.0174 | 0.0501 ± 0.0048 | 0.7314 ± 0.0406 |
| ESM2+MCNN | 124,289 | 0.0873 ± 0.0034 | 0.1049 ± 0.0033 | 0.0698 ± 0.0018 | 0.0487 ± 0.0008 | 0.7162 ± 0.0056 |
| ESM2+MCNN, windows 4, 8, 16, 32 and 64 | 249,729 | 0.0971 ± 0.0100 | 0.1130 ± 0.0087 | 0.0845 ± 0.0095 | 0.0511 ± 0.0018 | 0.7622 ± 0.0254 |

In Supplementary Table S17 every row has the same folds, the same three seeds and the same recipe as Supplementary Table S16, the first row is the main model itself, the four rows below it are that model with the named group or groups replaced by the features of another protein, and the last row is a model with no Boltz-2 input at all. [claim:C422] [evidence:E066,E028]
Shuffling group Q lowered the macro AUPR over clusters of DeepCoF-MCNN from 0.1176 ± 0.0053 to 0.0940 ± 0.0036 and shuffling the three groups together lowered it to 0.0921 ± 0.0068, while shuffling group S left it at 0.1175 ± 0.0048 and shuffling group G at 0.1192 ± 0.0061. [claim:C423] [evidence:E066]
The two shuffles that cost nothing in that measure raised the two pooled measures instead: the micro AUPR was 0.1093 ± 0.0015 with group S shuffled and 0.1151 ± 0.0077 with group G shuffled, against 0.0941 ± 0.0073 of the model that is controlled, and the AUROC was 0.7880 ± 0.0090 with group S shuffled against 0.7631 ± 0.0116. [claim:C424] [evidence:E066]
The ESM2+MCNN of 249,729 parameters with no Boltz-2 input was above the ESM2+MCNN of 124,289 parameters in all five measures and reached 0.0971 ± 0.0100 in the macro AUPR over clusters and 0.7622 ± 0.0254 in the AUROC. [claim:C425] [evidence:E066,E029]
Of the 0.0303 by which DeepCoF-MCNN is above ESM2+MCNN in the macro AUPR over clusters, 0.0098 is reached by that model without any Boltz-2 input, and the difference between it and DeepCoF-MCNN is 0.0009 in the AUROC, which is smaller than its own standard deviation of 0.0254, and 0.0096 in the micro AUPR, which is about the size of its own standard deviation of 0.0095. [claim:C426] [evidence:E066,E029]

## Supplementary results 2. Comparison of the settings of the multi-scale block

Supplementary Table S18 gives the seven sets of windows of the multi-scale convolutional block of DeepCoF-MCNN that were run at the block width of 1,280, with the number of parameters, the validation AUPR that was used for the choice of the setting and the test scores next to it. [claim:C347] [evidence:E038]

**Table S18. Comparison of seven sets of windows of the multi-scale convolutional block of DeepCoF-MCNN, at the block width of 1,280, evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**

| Windows | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |
|---|---:|---:|---:|---:|---:|
| 4, 8 | 228,547 | 0.1477 ± 0.0072 | 0.1161 ± 0.0262 | 0.1157 ± 0.0036 | 0.7781 ± 0.0042 |
| 2, 4, 8 | 232,387 | 0.1444 ± 0.0100 | 0.1269 ± 0.0137 | 0.1218 ± 0.0069 | 0.7862 ± 0.0057 |
| 4, 8, 16 (default) | 250,307 | 0.1466 ± 0.0153 | 0.0941 ± 0.0073 | 0.1176 ± 0.0053 | 0.7631 ± 0.0116 |
| 8, 16, 32 | 286,147 | 0.1462 ± 0.0095 | 0.1252 ± 0.0073 | 0.1148 ± 0.0043 | 0.7822 ± 0.0061 |
| 16, 32, 64 | 357,827 | 0.1407 ± 0.0083 | 0.1144 ± 0.0247 | 0.1186 ± 0.0035 | 0.7780 ± 0.0214 |
| 4, 8, 16, 32 | 292,547 | 0.1407 ± 0.0085 | 0.1361 ± 0.0066 | 0.1228 ± 0.0055 | 0.7817 ± 0.0103 |
| 4, 8, 16, 32, 64 | 375,747 | 0.1450 ± 0.0097 | 0.1023 ± 0.0130 | 0.1172 ± 0.0045 | 0.7749 ± 0.0208 |

In Supplementary Table S18 each row is one set of windows, a window being the number of consecutive residues that one convolution of the block reads, so that the set 4, 8, 16 holds three convolutions that read 4, 8 and 16 residues; the block width is held at 1,280, the width of the ESM-2 embedding. [claim:C348] [evidence:E038,E028]
The validation AUPR of a row is the average precision of the validation proteins of a fold, averaged over the five folds and over the three seeds, and the three test columns are the scores of the 58 proteins out of fold; the test columns were not used for the choice of the setting. [claim:C349] [evidence:E038,E019]
The number of parameters grows with the number and the size of the windows, from 228,547 to 375,747. [claim:C350] [evidence:E038]
The validation AUPR of the seven sets ranged from 0.1407 to 0.1477, the highest belonging to the windows 4 and 8 (0.1477 ± 0.0072) and the default, the windows 4, 8 and 16, reaching 0.1466 ± 0.0153; the seven values differ by less than the standard deviation of the default over the three seeds, and by the rule of the Methods the default was kept. [claim:C351] [evidence:E038]
The test micro AUPR of the seven sets ranged from 0.0941 to 0.1361, and the default had the lowest of the seven values (0.0941 ± 0.0073). [claim:C352] [evidence:E038]

![Figure S2](figures/figure2_mcnn_windows.png)

**Figure S2. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the seven sets of windows of Supplementary Table S18 on the 58 proteins (mean of the curves of the three training seeds; the seven sets differ in colour and in line style; grey dashed line, random level)**

Supplementary Figure S2 shows the curves behind the test AUROC and the test micro AUPR of Supplementary Table S18: at a recall of 0.005 the precision of the seven sets ranged from 0.0867 to 0.3352, at a recall of 0.10 from 0.1098 to 0.2287, the lowest of the seven belonging to the default set, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.5704 to 0.6402. [claim:C353] [evidence:E038,E045]

Supplementary Table S19 gives the four block widths that were run at the default set of windows, 4, 8 and 16, with the same columns as Supplementary Table S18. [claim:C363] [evidence:E038]

**Table S19. Comparison of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, at the default set of windows (4, 8 and 16), evaluated by validation AUPR and by test AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds)**

| Block width | Parameters | Validation AUPR | Test micro AUPR | Test macro AUPR over clusters | Test AUROC |
|---:|---:|---:|---:|---:|---:|
| 64 | 120,707 | 0.1168 ± 0.0028 | 0.1022 ± 0.0172 | 0.1017 ± 0.0049 | 0.7623 ± 0.0212 |
| 128 | 213,827 | 0.1113 ± 0.0011 | 0.0854 ± 0.0102 | 0.1013 ± 0.0047 | 0.7504 ± 0.0604 |
| 256 | 400,067 | 0.1095 ± 0.0063 | 0.0952 ± 0.0053 | 0.1049 ± 0.0033 | 0.7739 ± 0.0208 |
| 1,280 (default) | 250,307 | 0.1466 ± 0.0153 | 0.0941 ± 0.0073 | 0.1176 ± 0.0053 | 0.7631 ± 0.0116 |

In Supplementary Table S19 each row is one block width, which is the number of numbers that the block keeps for each residue, so a width of 1,280 keeps the width of the ESM-2 embedding and a smaller width reads the embedding through a narrower block. [claim:C364] [evidence:E038,E028]
The number of parameters is not ordered by the width (120,707 at the width 64, 213,827 at 128, 400,067 at 256 and 250,307 at 1,280), because a width below 1,280 adds a linear map from the 1,280 numbers of the embedding to the width of the block, which the width of 1,280 does not need. [claim:C365] [evidence:E038,E028]
The width of 1,280 had the highest validation AUPR of the four (0.1466 ± 0.0153 against 0.1095 to 0.1168), while the test micro AUPR of the four widths ranged from 0.0854 to 0.1022 and the width of 1,280 reached 0.0941 ± 0.0073. [claim:C366] [evidence:E038]

![Figure S3](figures/figure3_mcnn_width.png)

**Figure S3. ROC curve (A) and precision–recall curve (B) of the pooled out-of-fold test scores of the four block widths of Supplementary Table S19 on the 58 proteins (mean of the curves of the three training seeds; grey dashed line, random level)**

Supplementary Figure S3 shows the curves behind the test AUROC and the test micro AUPR of Supplementary Table S19: at a recall of 0.005 the precision of the four widths ranged from 0.0937 to 0.1947, at a recall of 0.10 from 0.0925 to 0.1476, and at a false-positive rate of 0.2 the true-positive rate ranged from 0.5362 to 0.5704. [claim:C367] [evidence:E038,E045]

Supplementary Table S20 repeats the four widths for each of the four sets of windows that were run at every width, with the validation AUPR alone, which is the measure that the choice of the setting used. [claim:C368] [evidence:E038]

**Table S20. Validation AUPR of four block widths of the multi-scale convolutional block of DeepCoF-MCNN, for each of the four sets of windows run at every width (mean ± standard deviation over three training seeds)**

| Windows | Width 64 | Width 128 | Width 256 | Width 1,280 |
|---|---:|---:|---:|---:|
| 4, 8 | 0.1168 ± 0.0046 | 0.1202 ± 0.0025 | 0.1129 ± 0.0060 | 0.1477 ± 0.0072 |
| 4, 8, 16 (default) | 0.1168 ± 0.0028 | 0.1113 ± 0.0011 | 0.1095 ± 0.0063 | 0.1466 ± 0.0153 |
| 4, 8, 16, 32 | 0.1174 ± 0.0074 | 0.1165 ± 0.0019 | 0.1164 ± 0.0060 | 0.1407 ± 0.0085 |
| 4, 8, 16, 32, 64 | 0.1170 ± 0.0071 | 0.1109 ± 0.0037 | 0.1125 ± 0.0079 | 0.1450 ± 0.0097 |

In Supplementary Table S20 each row is one set of windows and each column one block width, and a cell is the validation AUPR of that setting; the four values of the column of the width 1,280 are the four rows of Supplementary Table S18 that carry these sets of windows. [claim:C369] [evidence:E038]
In each of the four sets of windows the width of 1,280 had the highest validation AUPR, and the four values at that width (0.1407 to 0.1477) were above the twelve values at the widths 64, 128 and 256 (0.1095 to 0.1202). [claim:C370] [evidence:E038]
The test scores of the twelve settings with a width below 1,280 are in the result file of this comparison and are not repeated here, because the choice of the setting used the validation AUPR alone. [claim:C371] [evidence:E038]

## Supplementary Table S21. The second pocket of AURKA by method

**Table S21. The second pocket of AURKA among the candidate pockets of each method under the rules of Table 4 (a candidate is matched to one reference pocket only; –, none)**

| Method | Split | Seed | Candidates | Rank of the candidate counted for the second pocket | Highest Jaccard index with the second pocket | Rank of that candidate | Reference pocket it is matched to |
|---|---|---|---:|---:|---:|---:|---|
| P2Rank | not used | – | 9 | – | 0.00 | – | – |
| Probe-only, fragments alone (c0) | not used | – | 1 | – | 0.20 | 1 | – |
| Probe-only, with ADP (c1) | not used | – | 1 | – | 0.26 | 1 | pocket 3 |
| ESM2+Probe+MCNN | sequence clusters | 2026 | 1 | 1 | 0.33 | 1 | second pocket |
| ESM2+Probe+MCNN | sequence clusters | 2027 | 1 | 1 | 0.41 | 1 | second pocket |
| ESM2+Probe+MCNN | sequence clusters | 2028 | 2 | – | 0.26 | 1 | pocket 3 |
| DeepCoF-MCNN | sequence clusters | 2026 | 1 | – | 0.26 | 1 | pocket 3 |
| DeepCoF-MCNN | sequence clusters | 2027 | 1 | – | 0.20 | 1 | pocket 3 |
| DeepCoF-MCNN | sequence clusters | 2028 | 1 | – | 0.09 | 1 | pocket 3 |
| ESM2+Probe+MCNN | domain clusters | 2026 | 1 | – | 0.20 | 1 | – |
| ESM2+Probe+MCNN | domain clusters | 2027 | 1 | 1 | 0.26 | 1 | second pocket |
| ESM2+Probe+MCNN | domain clusters | 2028 | 1 | – | 0.21 | 1 | pocket 3 |
| DeepCoF-MCNN | domain clusters | 2026 | 1 | – | 0.04 | 1 | – |
| DeepCoF-MCNN | domain clusters | 2027 | 1 | – | 0.00 | – | – |
| DeepCoF-MCNN | domain clusters | 2028 | 1 | – | 0.04 | 1 | pocket 3 |

## Supplementary Table S22. The ADP of the condition with ADP

**Table S22. Whether the ADP of the condition with ADP sat in the ATP pocket, in the probe runs and in the co-folding of AURKA (footprint of the ADP: residues that touch it in at least two of three samples for a probe run, residues within 4 Å for a co-folding sample; ATP core of the pocket analysis)**

| Set | Runs or samples | ADP in the ATP core, share ≥ 0.5 | at 0.3 | at 0.7 | Proteins with ≥ 2 of 3 fragments | Median share | Median coverage of the core | Fragment within 4 Å of ADP (samples) | Pairs with lower core contact with ADP | Median difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Probe runs, 44 proteins | 132 | 124 | 126 | 108 | 41 of 44 | 0.93 | 0.74 | 150 of 396 | 89 of 132 | -0.11 |
| Probe runs, 43 kinases of the pocket analysis | 129 | 123 | 125 | 107 | 41 of 43 | 0.93 | 0.74 | 146 of 387 | 89 of 129 | -0.13 |
| Co-folding of AURKA with seven ligands, condition c1 | 21 | 19 | 19 | 18 | – | 0.93 | 0.79 | ligand within 4 Å of ADP: 1 of 21 | – | – |

## Supplementary Tables S23 to S25. Checks of the construction of candidates run after the main results

These three checks were run after the results of Table 4 had been seen; each changes one setting of the rules of Table 4 and its rules were written in a dated file before the run (Methods, pocket-level ranking). All are over 43 kinases and 114 reference pockets. Table S23 and Table S24 use the same matching as Table 4; in Table S25 'positive only' is the rule of Table 4, 'positive and unknown' keeps the unknown residues of the classes A and C in the candidates and in the match with the reference pockets as they are, and 'reference verified only' keeps them in the candidates but reduces the reference pockets to their verified residues; in both, the unknown residues of the class that no usable structure resolves are left out of both sets. No test is run.

**Table S23. Candidates by single linkage at 6 Å instead of 8 Å; match by Jaccard index of at least 0.25**

| Method | Split | Candidates per kinase | Top-1 | Top-3 | Top-3 interval | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T1 Top-10 | T2 Top-10 | T3 Top-10 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 10.0 | 0.070 | 0.209 | 0.081–0.314 | 0.256 | 0.372 | 0.129 | 0.118 | 0.214 | 0.258 | 0.235 | 0.286 |
| Probe-only, fragments alone (c0) | not used | 0.9 | 0.163 | 0.163 | 0.028–0.288 | 0.163 | 0.163 | 0.097 | 0.118 | 0.143 | 0.097 | 0.118 | 0.143 |
| Probe-only, with ADP (c1) | not used | 1.6 | 0.140 | 0.186 | 0.057–0.294 | 0.186 | 0.186 | 0.129 | 0.176 | 0.071 | 0.129 | 0.176 | 0.071 |
| ESM2+Probe+MCNN | sequence clusters | 1.8 | 0.070 | 0.124 | – | 0.124 | 0.124 | 0.118 | 0.098 | 0.000 | 0.118 | 0.098 | 0.000 |
| DeepCoF-MCNN | sequence clusters | 1.7 | 0.070 | 0.085 | – | 0.085 | 0.085 | 0.075 | 0.078 | 0.000 | 0.075 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | sequence clusters, retrained | 1.8 | 0.070 | 0.140 | – | 0.140 | 0.140 | 0.129 | 0.118 | 0.000 | 0.129 | 0.118 | 0.000 |
| DeepCoF-MCNN | sequence clusters, retrained | 1.7 | 0.070 | 0.085 | – | 0.085 | 0.085 | 0.075 | 0.078 | 0.000 | 0.075 | 0.078 | 0.000 |
| ESM2+Probe+MCNN | domain clusters | 1.7 | 0.039 | 0.062 | – | 0.062 | 0.062 | 0.054 | 0.078 | 0.000 | 0.054 | 0.078 | 0.000 |
| DeepCoF-MCNN | domain clusters | 1.7 | 0.039 | 0.070 | – | 0.070 | 0.070 | 0.054 | 0.039 | 0.071 | 0.054 | 0.039 | 0.071 |

**Table S24. Candidates by density peaks at 8 Å beside single linkage at 8 Å, sequence-cluster and domain-cluster splits (probe-only baselines: one run; models: mean ± standard deviation over three training seeds; P2Rank keeps its own pockets)**

| Method | Candidates built by | Split | Candidates per kinase | Top-1 | Top-3 | Top-5 | Top-10 | T1 Top-3 | T2 Top-3 | T3 Top-3 | T3 Top-10 |
|---|---|---|---:|---|---|---|---|---|---|---|---|
| P2Rank | own pockets, not rebuilt | not used | 10.0 | 0.070 | 0.209 | 0.256 | 0.372 | 0.129 | 0.118 | 0.214 | 0.286 |
| Probe-only, fragments alone (c0) | single linkage at 8 Å (Table 4) | not used | 0.7 | 0.116 | 0.116 | 0.116 | 0.116 | 0.032 | 0.118 | 0.143 | 0.143 |
| Probe-only, fragments alone (c0) | density peaks at 8 Å | not used | 1.6 | 0.209 | 0.233 | 0.233 | 0.233 | 0.194 | 0.118 | 0.143 | 0.143 |
| Probe-only, with ADP (c1) | single linkage at 8 Å (Table 4) | not used | 1.5 | 0.140 | 0.163 | 0.163 | 0.163 | 0.097 | 0.176 | 0.071 | 0.071 |
| Probe-only, with ADP (c1) | density peaks at 8 Å | not used | 2.5 | 0.186 | 0.256 | 0.256 | 0.256 | 0.226 | 0.176 | 0.071 | 0.071 |
| ESM2+Probe+MCNN | single linkage at 8 Å (Table 4) | sequence clusters | 1.2 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.075 ± 0.019 | 0.118 ± 0.059 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| ESM2+Probe+MCNN | density peaks at 8 Å | sequence clusters | 4.6 | 0.101 ± 0.013 | 0.248 ± 0.071 | 0.302 ± 0.040 | 0.310 ± 0.036 | 0.247 ± 0.067 | 0.118 ± 0.000 | 0.071 ± 0.071 | 0.095 ± 0.109 |
| DeepCoF-MCNN | single linkage at 8 Å (Table 4) | sequence clusters | 1.2 | 0.070 ± 0.000 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.075 ± 0.019 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| DeepCoF-MCNN | density peaks at 8 Å | sequence clusters | 4.9 | 0.101 ± 0.013 | 0.233 ± 0.040 | 0.271 ± 0.036 | 0.279 ± 0.047 | 0.280 ± 0.074 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.024 ± 0.041 |
| ESM2+Probe+MCNN | single linkage at 8 Å (Table 4) | domain clusters | 1.1 | 0.039 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.043 ± 0.037 | 0.078 ± 0.034 | 0.000 ± 0.000 | 0.000 ± 0.000 |
| ESM2+Probe+MCNN | density peaks at 8 Å | domain clusters | 4.8 | 0.101 ± 0.013 | 0.217 ± 0.027 | 0.240 ± 0.027 | 0.248 ± 0.036 | 0.194 ± 0.056 | 0.137 ± 0.034 | 0.071 ± 0.000 | 0.119 ± 0.041 |
| DeepCoF-MCNN | single linkage at 8 Å (Table 4) | domain clusters | 1.2 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.032 ± 0.000 | 0.000 ± 0.000 | 0.071 ± 0.000 | 0.071 ± 0.000 |
| DeepCoF-MCNN | density peaks at 8 Å | domain clusters | 4.8 | 0.031 ± 0.013 | 0.163 ± 0.047 | 0.194 ± 0.048 | 0.217 ± 0.036 | 0.151 ± 0.099 | 0.039 ± 0.034 | 0.119 ± 0.041 | 0.167 ± 0.041 |

**Table S25. Hit rates when the unknown residues of the classes A and C are kept in the candidates and in the match, 43 kinases (one run; mean ± standard deviation over three training seeds)**

| Method | Split | Top-1, positive only | Top-3, positive only | Top-10, positive only | Top-1, positive and unknown | Top-3, positive and unknown | Top-10, positive and unknown | Top-1, reference verified only | Top-3, reference verified only | Top-10, reference verified only |
|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank | not used | 0.070 | 0.209 | 0.372 | 0.070 | 0.209 | 0.372 | 0.070 | 0.209 | 0.372 |
| Probe-only, fragments alone (c0) | not used | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 | 0.116 |
| Probe-only, with ADP (c1) | not used | 0.140 | 0.163 | 0.163 | 0.140 | 0.163 | 0.163 | 0.140 | 0.163 | 0.163 |
| ESM2+Probe+MCNN | sequence clusters | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 | 0.070 ± 0.000 | 0.101 ± 0.036 | 0.101 ± 0.036 |
| DeepCoF-MCNN | sequence clusters | 0.070 ± 0.000 | 0.085 ± 0.013 | 0.085 ± 0.013 | 0.062 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 | 0.062 ± 0.013 | 0.078 ± 0.013 | 0.078 ± 0.013 |
| ESM2+Probe+MCNN | domain clusters | 0.039 ± 0.036 | 0.062 ± 0.036 | 0.062 ± 0.036 | 0.031 ± 0.027 | 0.054 ± 0.027 | 0.054 ± 0.027 | 0.031 ± 0.027 | 0.054 ± 0.027 | 0.054 ± 0.027 |
| DeepCoF-MCNN | domain clusters | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 | 0.023 ± 0.000 | 0.039 ± 0.013 | 0.039 ± 0.013 |
