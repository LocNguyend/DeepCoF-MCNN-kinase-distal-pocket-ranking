External model 1, run as it is (no training here): the fine-tuned ESM2-650M of Riedlova et al. (LBS-pLM), scored on the 58 proteins with the scoring script of the project (tools/e1_score_typeIV58.py). 2026-11-28.
Transcribed from the server file experiments/results/e1_scores_typeIV58_2026-11-28_ext_LBS-pLM.md (the other three rows are the seed-2026 scores of the project's own models, read from their prediction files; they are not the three-seed means of the manuscript).

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| ESM2+MLP (seed 2026) | 0.0879 | 0.1075 | 0.0725 | 0.7390 | 0.2355 | 0.0739 | 0.0568 | 0.0582 | 0.0337 | 0.0529 |
| ESM2+MCNN (seed 2026) | 0.0846 | 0.1026 | 0.0715 | 0.7217 | 0.2234 | 0.0642 | 0.0600 | 0.0555 | 0.0341 | 0.0482 |
| DeepCoF-MCNN (seed 2026) | 0.1158 | 0.1298 | 0.0900 | 0.7650 | 0.2371 | 0.1246 | 0.1033 | 0.0894 | 0.0345 | 0.0648 |
| LBS-pLM (as it is) | 0.0785 | 0.0979 | 0.0728 | 0.7270 | 0.2139 | 0.0710 | 0.0588 | 0.0568 | 0.0299 | 0.0488 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

How the model was run (tools/ext_lbsplm_predict.py, server, GPU shared with a Boltz-2 run):
- code: github.com/skrhakv/LBS-pLM (cloned 2026-11-28), utility file finetuning_utils.py of github.com/skrhakv/cryptic-finetuning (reviewed: constants and four nn.Module classes; no file, network or process call);
- weights: LBS-pLM-model.pt, 1,313,672,562 bytes, from the storage named in the paper (owncloud.cesnet.cz); loaded with a restricted unpickler (torch, transformers, tokenizers, numpy, collections and the classes of finetuning_utils only);
- input: the full UniProt sequences of the 58 proteins; a sequence longer than 1022 residues is read in windows of 1022 residues with a stride of 511 and the score of a residue is the mean over the windows that cover it (the repository does not say what to do with longer chains; four of the 58 are longer);
- output: experiments/pred/ext_LBS-pLM.tsv on the server (35,188 residues, sha256 prefix 8724a47a3817ac88 as printed by the scoring script).

Overlap of the 58 proteins with the training data of this model (by UniProt accession, from the files of the repository; the repository does not say which file trained the released weights):
- data/filtered-LIGYSIS/train.txt: 14 of the 58 (P21802, P22607, P27448, P29320, P33981, P49759, Q06187, Q08345, Q13627, Q13873, Q6PHR2, Q8NB16, Q9HCP0, Q9UK32);
- data/filtered-LIGYSIS/validation.txt: 8 of the 58 (O00311, O14757, O15530, O75582, P00519, P07332, P07333, P15056); train and validation together (full-train.txt): 22;
- data/unfiltered-LIGYSIS/train.txt: 39 of the 58;
- AURKA (O14965) is in none of the files.
So the scores above are not out of fold for the proteins listed; the scores on the proteins that are in none of the files have not been computed.


External model 2, run as it is: P2Rank 2.5.1, profile alphafold, on the Boltz-2 apo structures of the 58 proteins (experiments/apo/structures; the structure of group G; B-factor column holds pLDDT 0 to 100), Java 17 runtime Eclipse Temurin 17.0.21.1 (jre, saved in external/jre17 on the server, not installed). 20 s for the 58 structures.
Per-residue score: the column probability (and, as a check, the column score) of the residue table; converted by tools/ext_p2rank_to_pred.py; scored by tools/e1_score_typeIV58.py (server file experiments/results via external/score_p2rank.log).

| model | macro AUPR by cluster | macro AUPR by protein | micro AUPR | AUROC | micro AUPR fold 0 | micro AUPR fold 1 | micro AUPR fold 2 | micro AUPR fold 3 | micro AUPR fold 4 | micro AUPR without fold 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| P2Rank (probability) | 0.0759 | 0.1007 | 0.0506 | 0.5920 | 0.2184 | 0.0551 | 0.0458 | 0.0503 | 0.0174 | 0.0360 |
| P2Rank (score) | 0.0787 | 0.1029 | 0.0507 | 0.5919 | 0.2186 | 0.0551 | 0.0458 | 0.0504 | 0.0173 | 0.0360 |
| random scores (mean of 200 draws) | 0.0434 | 0.0604 | 0.0372 | 0.5006 | 0.1575 | 0.0410 | 0.0269 | 0.0251 | 0.0177 | 0.0246 |

P2Rank was trained by its authors on other data and has no training overlap analysis here; it was run on predicted apo structures, not on the experimental structures of the earlier study.
Neither external model is in the manuscript yet.
