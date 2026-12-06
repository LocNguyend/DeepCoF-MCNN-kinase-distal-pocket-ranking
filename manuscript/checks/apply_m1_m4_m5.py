"""Writes the results of M4 (the two controls of the Boltz-2 groups) and M5 (the second null of the AURKA case) into the manuscript,
and answers M1 of review_q2/review_report.md the way the author decided on 2026-11-30: DeepCoF-MCNN stays the main model, because it
was fixed in 16_model_design_mcnn.md on 2026-11-26 before any training, and ESM2+Probe+MCNN is shown beside it everywhere the main
model is shown (Tables 9 and 10 and the AURKA table), with numbers that were already measured.

Two tables are inserted, so the tables after them move: old 5 to 8 become 6 to 9, old 9 becomes 10, old 10 becomes 11 and old 11
becomes 13; the new table of the controls is Table 5 and the new table of the AURKA nulls is Table 12.

Sources added to source_manifest.json: E066 (control scores), E067 (AURKA nulls), E068 (AURKA part A of the six models).

Run once: python -X utf8 checks/apply_m1_m4_m5.py   (from the folder manuscript)
"""
import csv, hashlib, json, pathlib, re, shutil

MS = pathlib.Path(__file__).resolve().parent.parent
TAG, CSVF, MAN = MS / "manuscript_tagged.md", MS / "claims.csv", MS / "source_manifest.json"
BAK = MS / "checks" / "bak_apply_m1_m4_m5"
BAK.mkdir(exist_ok=True)
for f in (TAG, CSVF, MAN):
    shutil.copy2(f, BAK / f.name)

CLAIM = re.compile(r"\[claim:(C[0-9]{3,8})\]")
EVID = re.compile(r"\[evidence:((?:E[0-9]{3,8})(?:,E[0-9]{3,8})*)\]")
CITE = re.compile(r"\[@(E[0-9]{3,8})\]")
hash_line = lambda l: hashlib.sha256(" ".join(CITE.sub("", EVID.sub("", CLAIM.sub("", l))).split()).encode("utf-8")).hexdigest()

# ----- the two new tables, written with a token so that the renumbering below does not touch them -----
CTRL = "@@CTRL@@"
NULL = "@@NULL@@"

CONTROL_BLOCK = f"""
{CTRL} gives the five measures of the two controls of the Methods, with DeepCoF-MCNN and ESM2+MCNN of Table 4 repeated so that each control can be read against the model it controls. [claim:C421] [evidence:E066,E029]

**{CTRL}. Controls for the Boltz-2 groups of DeepCoF-MCNN on the 58 proteins: each group shuffled across proteins, the three shuffled together, and an ESM2+MCNN of the same size with no Boltz-2 input (mean ± standard deviation over three training seeds)**

| Model | Parameters | Macro AUPR over clusters | Macro AUPR over proteins | Micro AUPR | Micro AUPR without fold 0 | AUROC |
|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 250,307 | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |
| DeepCoF-MCNN, group S shuffled | 250,307 | 0.1175 ± 0.0048 | 0.1318 ± 0.0038 | 0.1093 ± 0.0015 | 0.0605 ± 0.0016 | 0.7880 ± 0.0090 |
| DeepCoF-MCNN, group G shuffled | 250,307 | 0.1192 ± 0.0061 | 0.1414 ± 0.0074 | 0.1151 ± 0.0077 | 0.0721 ± 0.0012 | 0.7722 ± 0.0086 |
| DeepCoF-MCNN, group Q shuffled | 250,307 | 0.0940 ± 0.0036 | 0.1131 ± 0.0047 | 0.0841 ± 0.0088 | 0.0570 ± 0.0017 | 0.7480 ± 0.0099 |
| DeepCoF-MCNN, three groups shuffled | 250,307 | 0.0921 ± 0.0068 | 0.1104 ± 0.0046 | 0.0828 ± 0.0174 | 0.0501 ± 0.0048 | 0.7314 ± 0.0406 |
| ESM2+MCNN | 124,289 | 0.0873 ± 0.0034 | 0.1049 ± 0.0033 | 0.0698 ± 0.0018 | 0.0487 ± 0.0008 | 0.7162 ± 0.0056 |
| ESM2+MCNN, windows 4, 8, 16, 32 and 64 | 249,729 | 0.0971 ± 0.0100 | 0.1130 ± 0.0087 | 0.0845 ± 0.0095 | 0.0511 ± 0.0018 | 0.7622 ± 0.0254 |

In {CTRL} every row has the same folds, the same three seeds and the same recipe as Table 4, the five rows with 250,307 parameters are the main model with the named group or groups replaced by the features of another protein, and the last row is a model with no Boltz-2 input at all. [claim:C422] [evidence:E066,E028]
Shuffling group Q lowered the macro AUPR over clusters of DeepCoF-MCNN from 0.1176 ± 0.0053 to 0.0940 ± 0.0036 and shuffling the three groups together lowered it to 0.0921 ± 0.0068, while shuffling group S left it at 0.1175 ± 0.0048 and shuffling group G at 0.1192 ± 0.0061. [claim:C423] [evidence:E066]
The two shuffles that cost nothing in that measure raised the two pooled measures instead: the micro AUPR was 0.1093 ± 0.0015 with group S shuffled and 0.1151 ± 0.0077 with group G shuffled, against 0.0941 ± 0.0073 of the model that is controlled, and the AUROC was 0.7880 ± 0.0090 with group S shuffled against 0.7631 ± 0.0116. [claim:C424] [evidence:E066]
The ESM2+MCNN of 249,729 parameters with no Boltz-2 input was above the ESM2+MCNN of 124,289 parameters in all five measures and reached 0.0971 ± 0.0100 in the macro AUPR over clusters and 0.7622 ± 0.0254 in the AUROC. [claim:C425] [evidence:E066,E029]
Of the 0.0303 by which DeepCoF-MCNN is above ESM2+MCNN in the macro AUPR over clusters, 0.0098 is reached by that model without any Boltz-2 input, and in the AUROC and in the micro AUPR the difference between it and DeepCoF-MCNN, 0.0009 and 0.0096, is smaller than its own standard deviation. [claim:C426] [evidence:E066,E029]
"""

NULL_BLOCK = f"""
{NULL} gives, for each seed and each k, how many of the k highest scores are positive residues of the label of this study and the two numbers expected by chance that follow from it. [claim:C430] [evidence:E067]

**{NULL}. Positive residues of the label among the k highest scores of the wild type of AURKA, and the residues of the second pocket expected by chance under two nulls, by training seed**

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

In {NULL} the last column is the number of residues of the second pocket expected among the positive residues that the k highest scores hold, that is the count of the fourth column multiplied by 14 / 61, and k = 15 and k = 30 are left out of the table only for its width and are in the result file. [claim:C431] [evidence:E067,E035]
The counts of the second pocket were above both numbers at k = 10, 20 and 50 in all three seeds, but the margin over the second null is far smaller than over the first: at k = 50 the counts were 7, 9 and 8 against 5.74, 5.97 and 5.97, where the first null is 1.74. [claim:C432] [evidence:E067]
If instead all k highest scores were positive residues of the label, the expectation would be 14 k / 61, that is 2.30 at k = 10 and 11.48 at k = 50; the 50 highest scores hold 25 or 26 positive residues and not 50, so that stricter number is not the one the data support. [claim:C433] [evidence:E067]
"""

EDITS = [
    # ---------- Abstract ----------
    ("""In Aurora kinase A (AURKA), a kinase with a second ligand pocket of 14 residues, the 10 highest scores of three training seeds held 5, 4 and 2 of these residues, against 0.35 expected by chance. [claim:C227] [evidence:E042]""",
     """In Aurora kinase A (AURKA), a kinase with a second ligand pocket of 14 residues, the 10 highest scores of three training seeds held 5, 4 and 2 of these residues, against 0.35 expected if all 403 residues were exchangeable and 2.30, 2.07 and 1.61 expected among the positive residues of the label that those 10 scores in fact hold. [claim:C227] [evidence:E042,E067]"""),
    ("""Frozen Boltz-2 features raised the scores of ESM2+MCNN, but the data do not show that the information in a group is the cause. [claim:C310] [evidence:E029,E028,E005]""",
     """Frozen Boltz-2 features raised the scores of ESM2+MCNN, and a control that gives each protein the stored features of another protein shows which group carries the information: the macro AUPR over clusters fell from 0.1176 ± 0.0053 to 0.0940 ± 0.0036 when the probe group was shuffled and stayed within 0.0020 when the pairformer group or the geometry group was shuffled. [claim:C310] [evidence:E066,E029]
An ESM2+MCNN of the same size with no Boltz-2 input reached 0.0971 ± 0.0100 in that measure and the same AUROC as the main model, so part of the difference between the models is the number of parameters. [claim:C414] [evidence:E066]
The model with the probe group alone was above the main model in all five measures; the main model was fixed before the runs and is not chosen again on the test scores. [claim:C415] [evidence:E029,E028]"""),
    # ---------- Methods 2.5: the two controls, declared ----------
    ("""No control replaces a group by noise or shuffles it, and no model enlarges ESM2+MCNN to the size of ESM2+Pairformer+MCNN without Boltz-2 information, so a difference between two models could come from the added inputs and parameters and not from the information in a group. [claim:C092] [evidence:E005]""",
     """Two controls separate the information in a Boltz-2 group from the inputs and the parameters that the group adds to the network. [claim:C092] [evidence:E005,E066]
In the shuffle control every protein receives the stored feature file of another protein, by a permutation without a fixed point among the proteins that have the group, drawn with the random stream started at 2026; row <i>i</i> of a protein of <i>N</i> residues takes row <i>i</i> modulo <i>M</i> of its donor of <i>M</i> residues, so every number is a stored Boltz-2 number and the distribution of the group is kept while its correspondence with the protein is destroyed. [claim:C416] [evidence:E066,E005]
A protein without the file of a group stays without it, so the proteins whose Boltz-2 terms are switched off are the same ones as in the run that is controlled, and the embeddings, the labels, the folds, the seeds and the training recipe are unchanged. [claim:C417] [evidence:E066,E005]
The control is run on DeepCoF-MCNN four times, with group S shuffled, with group G shuffled, with group Q shuffled and with the three shuffled together. [claim:C418] [evidence:E066]
In the size control ESM2+MCNN is given two more windows, 32 and 64, which brings it to 249,729 parameters against the 250,307 of DeepCoF-MCNN while it reads no Boltz-2 number of any kind. [claim:C419] [evidence:E066,E028]
A shuffle destroys the information of a group about the protein and at the same time the correspondence of the group with the positions along the chain of that protein, so it does not separate these two. [claim:C420] [evidence:E066,E005]"""),
    # ---------- Results 3.1: the control table ----------
    ("""In comparison C4, ESM2+Probe+MCNN was above ESM2+MCNN by 0.0450, 0.0395, 0.0293, 0.0217 and 0.0629 in the same five measures, and the difference was larger than the larger standard deviation of the two models in all five measures. [claim:C328] [evidence:E029,E028]
""",
     """In comparison C4, ESM2+Probe+MCNN was above ESM2+MCNN by 0.0450, 0.0395, 0.0293, 0.0217 and 0.0629 in the same five measures, and the difference was larger than the larger standard deviation of the two models in all five measures. [claim:C328] [evidence:E029,E028]
ESM2+Probe+MCNN was also above DeepCoF-MCNN, the main model, in all five measures, by 0.0147, 0.0110, 0.0050, 0.0065 and 0.0160; the main model was named in the design of the study before any model was trained and is not chosen again here. [claim:C427] [evidence:E029,E028]
""" + CONTROL_BLOCK),
    # ---------- Results 3.3: the one-group model beside the main model ----------
    ("""Table 8 gives the five measures of Table 4 for DeepCoF-MCNN, the main model, and for the two published models, LBS-pLM and P2Rank, on the 58 proteins. [claim:C275] [evidence:E029,E044]""",
     """Table 8 gives the five measures of Table 4 for DeepCoF-MCNN, the main model, for ESM2+Probe+MCNN, the model of Table 4 with the highest score in these measures, and for the two published models, LBS-pLM and P2Rank, on the 58 proteins. [claim:C275] [evidence:E029,E044]"""),
    ("""**Table 8. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds for DeepCoF-MCNN; one run for each published model)**""",
     """**Table 8. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models evaluated by AUPR and AUROC on the 58 proteins (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**"""),
    ("""| DeepCoF-MCNN | 3 seeds | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |
| LBS-pLM (published) | 1 | 0.0785 | 0.0979 | 0.0728 | 0.0488 | 0.7270 |""",
     """| DeepCoF-MCNN | 3 seeds | 0.1176 ± 0.0053 | 0.1334 ± 0.0042 | 0.0941 ± 0.0073 | 0.0639 ± 0.0011 | 0.7631 ± 0.0116 |
| ESM2+Probe+MCNN | 3 seeds | 0.1323 ± 0.0075 | 0.1444 ± 0.0045 | 0.0991 ± 0.0095 | 0.0704 ± 0.0026 | 0.7791 ± 0.0100 |
| LBS-pLM (published) | 1 | 0.0785 | 0.0979 | 0.0728 | 0.0488 | 0.7270 |"""),
    ("""In Table 8 the row of DeepCoF-MCNN is the row of Table 4, each published model has one run, and the five measures are those of Table 4. [claim:C336] [evidence:E029,E044]""",
     """In Table 8 the rows of DeepCoF-MCNN and of ESM2+Probe+MCNN are the rows of Table 4, each published model has one run, and the five measures are those of Table 4. [claim:C336] [evidence:E029,E044]"""),
    ("""DeepCoF-MCNN was above LBS-pLM and P2Rank in all five measures, and both published models were above the random level in all five. [claim:C262] [evidence:E029,E044]""",
     """DeepCoF-MCNN and ESM2+Probe+MCNN were above LBS-pLM and P2Rank in all five measures, and both published models were above the random level in all five. [claim:C262] [evidence:E029,E044]"""),
    ("""Table 9 gives the same measures, without the micro AUPR without fold 0, on the 19 proteins of the 58 that are in none of the lists of the LBS-pLM repository (Methods). [claim:C276] [evidence:E044]""",
     """Table 9 gives the same measures for the same four models, without the micro AUPR without fold 0, on the 19 proteins of the 58 that are in none of the lists of the LBS-pLM repository (Methods). [claim:C276] [evidence:E044]"""),
    ("""**Table 9. Comparison of DeepCoF-MCNN with two published models evaluated by AUPR and AUROC on the 19 proteins that are in none of the lists of the LBS-pLM repository (mean ± standard deviation over three training seeds for DeepCoF-MCNN; one run for each published model)**""",
     """**Table 9. Comparison of DeepCoF-MCNN and ESM2+Probe+MCNN with two published models evaluated by AUPR and AUROC on the 19 proteins that are in none of the lists of the LBS-pLM repository (mean ± standard deviation over three training seeds for the models of this study; one run for each published model)**"""),
    ("""| DeepCoF-MCNN | 3 seeds | 0.1431 ± 0.0078 | 0.1513 ± 0.0069 | 0.1201 ± 0.0087 | 0.7646 ± 0.0161 |
| LBS-pLM (published) | 1 | 0.0871 | 0.1024 | 0.0922 | 0.7325 |""",
     """| DeepCoF-MCNN | 3 seeds | 0.1431 ± 0.0078 | 0.1513 ± 0.0069 | 0.1201 ± 0.0087 | 0.7646 ± 0.0161 |
| ESM2+Probe+MCNN | 3 seeds | 0.1561 ± 0.0047 | 0.1653 ± 0.0033 | 0.1270 ± 0.0065 | 0.7972 ± 0.0145 |
| LBS-pLM (published) | 1 | 0.0871 | 0.1024 | 0.0922 | 0.7325 |"""),
    ("""DeepCoF-MCNN was above LBS-pLM and P2Rank in all four measures on these 19 proteins, and both published models were above the random level in all four. [claim:C280] [evidence:E044]""",
     """DeepCoF-MCNN and ESM2+Probe+MCNN were above LBS-pLM and P2Rank in all four measures on these 19 proteins, and both published models were above the random level in all four. [claim:C280] [evidence:E044]
On these 19 proteins ESM2+Probe+MCNN was again above the main model, by 0.0130 in the macro AUPR over clusters, 0.0140 in the macro AUPR over proteins, 0.0069 in the micro AUPR and 0.0326 in the AUROC. [claim:C428] [evidence:E044]"""),
    # ---------- Results 3.5: the one-group model on AURKA, then the second null ----------
    ("""**Table 10. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA and average precision of the second pocket, by training seed**

| Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision |
|---|---:|---:|---:|---:|---:|---:|
| 2026 | 5 | 6 | 6 | 7 | 7 | 0.346 |
| 2027 | 4 | 4 | 5 | 8 | 9 | 0.255 |
| 2028 | 2 | 5 | 5 | 7 | 8 | 0.214 |""",
     """**Table 10. Residues of the second pocket (14 residues) among the k highest scores of the wild type of AURKA and average precision of the second pocket, for the main model and for ESM2+Probe+MCNN, by training seed**

| Model | Seed | k = 10 | k = 15 | k = 20 | k = 30 | k = 50 | Average precision |
|---|---|---:|---:|---:|---:|---:|---:|
| DeepCoF-MCNN | 2026 | 5 | 6 | 6 | 7 | 7 | 0.346 |
| DeepCoF-MCNN | 2027 | 4 | 4 | 5 | 8 | 9 | 0.255 |
| DeepCoF-MCNN | 2028 | 2 | 5 | 5 | 7 | 8 | 0.214 |
| ESM2+Probe+MCNN | 2026 | 6 | 7 | 8 | 8 | 8 | 0.367 |
| ESM2+Probe+MCNN | 2027 | 7 | 7 | 8 | 8 | 9 | 0.439 |
| ESM2+Probe+MCNN | 2028 | 5 | 6 | 6 | 9 | 9 | 0.322 |"""),
    ("""In Table 10 each row is one training seed, and the column k gives the number of the 14 residues of the second pocket that are among the k residues with the highest scores of the 403 residues of the wild type of AURKA. [claim:C340] [evidence:E042,E035]""",
     """In Table 10 each row is one model and one training seed, and the column k gives the number of the 14 residues of the second pocket that are among the k residues with the highest scores of the 403 residues of the wild type of AURKA. [claim:C340] [evidence:E042,E035,E068]"""),
    ("""The average precision of the second pocket was between 0.214 and 0.346 over the three seeds, which is 6 to 10 times the random level of 0.035. [claim:C239] [evidence:E042]
""",
     """The average precision of the second pocket was between 0.214 and 0.346 over the three seeds, which is 6 to 10 times the random level of 0.035. [claim:C239] [evidence:E042]
ESM2+Probe+MCNN, which is above the main model in Table 4, in Table 8 and in Table 9, is above it here as well, with 6, 7 and 5 residues of the second pocket among the 10 highest scores and an average precision between 0.322 and 0.439; the scores of the other four models are in the result file. [claim:C429] [evidence:E068]
""" + NULL_BLOCK),
    # ---------- Methods 2.8: the second null, declared with the first ----------
    ("""The average precision of the 403 residues, with the residues of <i>R</i> as positive, is also given, with 14 / 403 as its random level, and it is computed as the other average precisions of this study. [claim:C175] [evidence:E035,E036]""",
     """The average precision of the 403 residues, with the residues of <i>R</i> as positive, is also given, with 14 / 403 as its random level, and it is computed as the other average precisions of this study. [claim:C175] [evidence:E035,E036]
The expectation <i>k</i> × 14 / 403 treats the 403 residues as exchangeable, but the model is trained to rank high the 61 residues of AURKA that the label of this study marks positive, and the 14 residues of <i>R</i> are among those 61, so the number of the <i>k</i> highest scores that are positive residues of the label is reported as well, together with that count multiplied by 14 / 61, which is what the same comparison expects once the ranking of the labelled residues is taken as given. [claim:C434] [evidence:E067,E035]"""),
    # ---------- Discussion 4.2 ----------
    ("""The ranking of the four models by the macro AUPR over clusters is therefore not their ranking by size, which is a measured fact about these four models and not a control: no model replaces a group by noise and no model enlarges ESM2+MCNN without adding information, so the data do not show that the information in a group is what raises the score. [claim:C379] [evidence:E029,E005,E028]""",
     """The ranking of the four models by the macro AUPR over clusters is therefore not their ranking by size, and the two controls say which part of it is information: shuffling group Q across proteins costs the main model 0.0236 of its 0.0303 over ESM2+MCNN, shuffling the three groups costs 0.0255, and shuffling group S or group G costs nothing at all. [claim:C379] [evidence:E066,E029]
The group that survives its control is the one that is cheapest in parameters, and the two groups that do not survive it are the two that are built from the trunk and from the predicted structure of Boltz-2 rather than from a ligand placed in the protein. [claim:C435] [evidence:E066,E028]
The size control bounds what the parameters alone can do: an ESM2+MCNN of 249,729 parameters with no Boltz-2 input reaches a third of the distance between ESM2+MCNN and the main model in the macro AUPR over clusters and all of it in the AUROC, so a claim about a group has to be read against that model and not against ESM2+MCNN. [claim:C436] [evidence:E066,E029]
Shuffling group S or group G raised the micro AUPR and the AUROC above the model that is controlled, which says that these two groups, as they are wired here, cost the pooled measures something rather than adding to them. [claim:C437] [evidence:E066]"""),
    ("""The three groups together were not the highest of the six models in any of the five measures, the highest being ESM2+Probe+MCNN in the two macro AUPRs and in the micro AUPR without fold 0 and ESM2+Pairformer+MCNN in the micro AUPR and the AUROC. [claim:C380] [evidence:E029]""",
     """The three groups together were not the highest of the six models in any of the five measures, the highest being ESM2+Probe+MCNN in the two macro AUPRs and in the micro AUPR without fold 0 and ESM2+Pairformer+MCNN in the micro AUPR and the AUROC. [claim:C380] [evidence:E029]
ESM2+Probe+MCNN is above the main model in all five measures of Table 4, in the four measures of Table 9 and in the AURKA counts of Table 10, and the controls explain why: the probe group is the only group whose information the main model uses. [claim:C438] [evidence:E029,E044,E068,E066]
The main model was named in the design of the study, before any model was trained, and it is kept, because choosing the main model now from the test scores would be a choice made on the test set; the model with the probe group alone is therefore reported beside it wherever the main model is reported. [claim:C439] [evidence:E028,E005]"""),
    # ---------- Discussion 4.5 ----------
    ("""For Aurora kinase A the study contributes a scoring rule that was written before the scores were read, together with its controls: the whole chain of features and scores was reproduced exactly when the wild type was run again, and the number of residues of the second pocket among the k highest scores was above the number expected by chance at all five values of k in all three seeds, the counts running from 2 of the 14 residues at k = 10 to 9 at k = 50. [claim:C387] [evidence:E042,E035]""",
     """For Aurora kinase A the study contributes a scoring rule that was written before the scores were read, together with its controls: the whole chain of features and scores was reproduced exactly when the wild type was run again, and the number of residues of the second pocket among the k highest scores was above the number expected by chance at all five values of k in all three seeds, the counts running from 2 of the 14 residues at k = 10 to 9 at k = 50. [claim:C387] [evidence:E042,E035]
Read against the second null, which asks how many residues of the second pocket the positive residues among the k highest scores would hold on their own, the same counts are above it but by much less, 7, 9 and 8 against 5.74, 5.97 and 5.97 at k = 50, so the case shows a preference for the second pocket among the residues the model ranks high and not the many-fold enrichment that the first null suggests. [claim:C440] [evidence:E067]"""),
    # ---------- Discussion 4.6 and Conclusion: the two controls are no longer future work ----------
    ("""The next measurements are a control that replaces each Boltz-2 group by noise or shuffles it across proteins, an ESM2+MCNN enlarged to the size of ESM2+Pairformer+MCNN, the two published models trained for the label of this study with the same folds and the same three seeds, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C394] [evidence:E005,E044]""",
     """The next measurements are an interval for the four declared comparisons that is drawn over the 45 clusters rather than over three seeds, the two published models trained for the label of this study with the same folds and the same three seeds, the five measures recomputed on the drug-like part of the label, and a set of decoy ligands for the check with Boltz-2 that is fixed before the run. [claim:C394] [evidence:E005,E044]"""),
    ("""No control replaces a group by noise, so the data do not show that the information in a group, and not the added parameters, raises the score. [claim:C397] [evidence:E005,E028]""",
     """A control that gives each protein the features of another protein shows that of the three groups only the probe group carries information that the model uses, and a model of the same size with no Boltz-2 input reaches a third of the distance in the macro AUPR over clusters and all of it in the AUROC. [claim:C397] [evidence:E066,E029]"""),
    ("""The next measurements are the noise and size controls of the Boltz-2 groups, the two published models trained for this label, and a set of decoys fixed before the check with Boltz-2. [claim:C400] [evidence:E005,E044]""",
     """The next measurements are an interval drawn over the clusters, the two published models trained for this label, the measures on the drug-like part of the label, and a set of decoys fixed before the check with Boltz-2. [claim:C400] [evidence:E005,E044]"""),
]

NEW_CLAIMS = {
    "C414": ("Abstract", "numeric", "E066", "descriptive"),
    "C415": ("Abstract", "numeric", "E029;E028", "descriptive"),
    "C416": ("Methods", "method", "E066;E005", "not_applicable"),
    "C417": ("Methods", "method", "E066;E005", "not_applicable"),
    "C418": ("Methods", "method", "E066", "not_applicable"),
    "C419": ("Methods", "method", "E066;E028", "not_applicable"),
    "C420": ("Methods", "method", "E066;E005", "not_applicable"),
    "C421": ("Results", "numeric", "E066;E029", "descriptive"),
    "C422": ("Results", "numeric", "E066;E028", "descriptive"),
    "C423": ("Results", "numeric", "E066", "descriptive"),
    "C424": ("Results", "numeric", "E066", "descriptive"),
    "C425": ("Results", "numeric", "E066;E029", "descriptive"),
    "C426": ("Results", "numeric", "E066;E029", "descriptive"),
    "C427": ("Results", "numeric", "E029;E028", "descriptive"),
    "C428": ("Results", "numeric", "E044", "descriptive"),
    "C429": ("Results", "numeric", "E068", "descriptive"),
    "C430": ("Results", "numeric", "E067", "descriptive"),
    "C431": ("Results", "numeric", "E067;E035", "descriptive"),
    "C432": ("Results", "numeric", "E067", "descriptive"),
    "C433": ("Results", "numeric", "E067", "descriptive"),
    "C434": ("Methods", "method", "E067;E035", "not_applicable"),
    "C435": ("Discussion", "interpretive", "E066;E028", "exploratory"),
    "C436": ("Discussion", "numeric", "E066;E029", "descriptive"),
    "C437": ("Discussion", "interpretive", "E066", "exploratory"),
    "C438": ("Discussion", "numeric", "E029;E044;E068;E066", "descriptive"),
    "C439": ("Discussion", "method", "E028;E005", "not_applicable"),
    "C440": ("Discussion", "numeric", "E067", "descriptive"),
}

NEW_SOURCES = [
    ("E066", "Project test scores of the two controls of the Boltz-2 groups on the 58 proteins: each group shuffled across proteins, the three shuffled together, and an ESM2+MCNN of the same size with no Boltz-2 input, three training seeds (2026, 2027, 2028)",
     "boltz_direction/experiments/results/: m4_controls_summary_2026-11-30.md (sha256 73f22c6876cb874098c6376cd5fe532dc3825e2f64dd418bed0ff3bb11660298); "
     "e1_scores_typeIV58_2026-11-30_m4_seed2026.md (sha256 b0b5b3c5fb668a2aaaa47bb7d35b36e9dec110c45be567ac11f5373190e7f7f6); "
     "e1_scores_typeIV58_2026-11-30_m4_seed2027.md (sha256 fbe12d7c0935d0b10d59c8074b550ad04a98e56548ec132cfe6593b2ec7b62f5); "
     "e1_scores_typeIV58_2026-11-30_m4_seed2028.md (sha256 f3bf0d55f0d3eaec098ef9ec60c3b53848b1d215849e232a066701b3900a23d6); "
     "tools/m4_shuffle_features.py, tools/m4_run.py, tools/e0_train_typeIV.py, tools/e1_score_typeIV58.py, tools/e2_summary.py; the per-seed files carry the sha256 of every prediction file and record that every average precision and AUROC equals scikit-learn; 20_ke_hoach_m4_m5.md"),
    ("E067", "Project counts of the AURKA case under the second null: positive residues of the label among the k highest scores of the wild type and the two expected numbers, three training seeds",
     "boltz_direction/experiments/results/aurka_m5_null_2026-11-30.txt (sha256 8a5ef1a5c96f4e900649c22d6155468fa6062dca54702dbafa238cff48196500); "
     "tools/m5_null_aurka.py, tools/case_score.py, tools/c6_score_case.py; read from the stored out-of-fold scores experiments/pred/caseSGQ-s{2026,2027,2028}.tsv, with no model run"),
    ("E068", "Project scores of the six models of this study and of the two published models on the AURKA case, part A only (residues of the second pocket among the k highest scores and average precision)",
     "boltz_direction/experiments/results/aurka_model_compare_2026-11-29.txt (sha256 482d3cc5e3279518a20cbfe64474996df1ec34260415f3eb86d2e6d600fe61a3); "
     "tools/case_compare_models.py, tools/c6_score_case.py; 17_mutation_pocket_test.md section 5l"),
]

# ----- the manuscript -----
s = TAG.read_bytes().decode("utf-8")
crlf = "\r\n" in s
s = s.replace("\r\n", "\n")
for old, new in EDITS:
    assert s.count(old) == 1, ("not found once: " + old[:90])
    s = s.replace(old, new, 1)

# two tables are inserted, so the tables that follow move up; the new tables carry a token and are not touched here
MOVE = {11: 13, 10: 11, 9: 10, 8: 9, 7: 8, 6: 7, 5: 6}
s = re.sub(r"\bTable (\d+)\b", lambda m: "Table {{%s}}" % m.group(1) if int(m.group(1)) in MOVE else m.group(0), s)
for old, new in MOVE.items():
    s = s.replace("Table {{%d}}" % old, "Table %d" % new)
assert "{{" not in s, s[s.index("{{") - 100:s.index("{{") + 40]
s = s.replace(CTRL, "Table 5").replace(NULL, "Table 12")
seen = []
for n in re.findall(r"\*\*Table (\d+)\.", s):
    seen.append(int(n))
assert seen == list(range(1, 14)), seen
TAG.write_bytes((s.replace("\n", "\r\n") if crlf else s).encode("utf-8"))

# ----- claims.csv -----
raw = CSVF.read_bytes().decode("utf-8-sig")
nl = "\r\n" if "\r\n" in raw else "\n"
rows = list(csv.DictReader(raw.splitlines()))
fields = list(rows[0].keys())
for cid, (sec, kind, ev, intent) in NEW_CLAIMS.items():
    assert not any(r["claim_id"] == cid for r in rows), cid
    rows.append({"claim_id": cid, "section": sec, "claim_kind": kind, "claim_text_sha256": "",
                 "evidence_ids": ev, "verification_status": "unverified", "uncertainty": "not_estimated",
                 "analysis_intent": intent})
newhash = {}
for l in s.split("\n"):
    ids = CLAIM.findall(l)
    if len(ids) == 1:
        newhash[ids[0]] = hash_line(l)
missing = [r["claim_id"] for r in rows if r["claim_id"] not in newhash]
assert not missing, missing
changed = []
for r in rows:
    h = newhash[r["claim_id"]]
    if h != r["claim_text_sha256"]:
        r["claim_text_sha256"] = h
        changed.append(r["claim_id"])
rows.sort(key=lambda r: int(r["claim_id"][1:]))
with CSVF.open("w", encoding="utf-8", newline=nl) as f:
    w = csv.DictWriter(f, fieldnames=fields, lineterminator=nl)
    w.writeheader()
    w.writerows(rows)

# ----- source_manifest.json -----
man = json.loads(MAN.read_text(encoding="utf-8"))
have = {x["evidence_id"] for x in man["sources"]}
for eid, title, locator in NEW_SOURCES:
    assert eid not in have, eid
    man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": eid,
                           "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                           "locator": locator, "source_type": "other", "title": title,
                           "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""},
                           "year": None})
MAN.write_text(json.dumps(man, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")

print("edits:", len(EDITS), "| claims:", len(rows), "| hashes written:", len(changed), "| sources:", len(man["sources"]))
